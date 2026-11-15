#!/usr/bin/env python3
"""Task M3-9: the reference script's own critical point and envelope points for V026 (methane / n-butane 0.5 / 0.5,
k_ij 0.0133, PR), independent of the engine (VALIDATION V026, DECISIONS D79).

Not part of the engine. Plain Python on top of cubic_reference.py (its PR, mixing rule, roots and fugacities).

- Critical point of a binary: at the critical point (dln f1/dx1)_T,P = 0 and (d2 ln f1/dx1^2)_T,P = 0 on the single
  root (Gibbs form in T, P, x; the engine uses the Helmholtz form in T, V, n of Heidemann and Khalil). The
  derivatives are 5-point central differences in x1 (h = 1e-3, truncation O(h^4)); the two equations are solved in
  (T, ln P) by Newton with a numerical Jacobian.
- Bubble and dew pressures at a given T by successive substitution on K = phi^L / phi^V with the pressure update of
  the summation equation; the start pressure picks the branch (two dew pressures between the critical temperature
  and the cricondentherm).

Run from the repository root:  python3 -I validation/reference/m39_critical_envelope.py
Writes validation/cases/m3/V026-reference-*.json (the engine's targets flash.envelope and flash.t_vf).
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cubic_reference as ref  # noqa: E402

COMPS = ["methane", "nbutane"]
KIJ = [[0.0, 0.0133], [0.0133, 0.0]]
Z = [0.5, 0.5]
EOS = "PR"
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "validation", "cases", "m3")


def ln_f1(x1, t, p):
    x = [x1, 1.0 - x1]
    ph = ref.phase(EOS, COMPS, x, t, p, "g", KIJ)
    return math.log(x1 * p) + ph["lnphi"][0]


def conditions(t, p, h=1e-3):
    x1 = Z[0]
    f = [ln_f1(x1 + k * h, t, p) for k in (-2, -1, 0, 1, 2)]
    d1 = (f[0] - 8 * f[1] + 8 * f[3] - f[4]) / (12 * h)
    d2 = (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / (12 * h * h)
    return d1, d2


def critical_point(t0, p0):
    t, lp = t0, math.log(p0)
    for _ in range(60):
        f = conditions(t, math.exp(lp))
        dt, dl = 1e-4 * t, 1e-5
        ft = conditions(t + dt, math.exp(lp))
        fl = conditions(t, math.exp(lp + dl))
        j = [[(ft[0] - f[0]) / dt, (fl[0] - f[0]) / dl], [(ft[1] - f[1]) / dt, (fl[1] - f[1]) / dl]]
        det = j[0][0] * j[1][1] - j[0][1] * j[1][0]
        st = (-f[0] * j[1][1] + f[1] * j[0][1]) / det
        sl = (-j[0][0] * f[1] + j[1][0] * f[0]) / det
        scale = min(1.0, 5.0 / max(abs(st), 1e-300), 0.05 / max(abs(sl), 1e-300))
        t += scale * st
        lp += scale * sl
        if abs(st) < 1e-9 * t and abs(sl) < 1e-11:
            break
    return t, math.exp(lp)


def saturation_p(t, p0, kind):
    """Bubble (kind 'bubble') or dew ('dew') pressure at t by successive substitution, from p0."""
    p = p0
    k = [ref.C[c][1] / p * math.exp(5.373 * (1 + ref.C[c][2]) * (1 - ref.C[c][0] / t)) for c in COMPS]
    for _ in range(200000):
        if kind == "bubble":
            x = Z
            y = [ki * xi for ki, xi in zip(k, x)]
            s = sum(y)
            y = [v / s for v in y]
        else:
            y = Z
            x = [yi / ki for ki, yi in zip(k, y)]
            s = sum(x)
            x = [v / s for v in x]
        fl = ref.phase(EOS, COMPS, x, t, p, "l", KIJ)
        fv = ref.phase(EOS, COMPS, y, t, p, "v", KIJ)
        k = [math.exp(a - b) for a, b in zip(fl["lnphi"], fv["lnphi"])]
        if kind == "bubble":
            s = sum(ki * xi for ki, xi in zip(k, x))
            p_new = p * s
        else:
            s = sum(yi / ki for ki, yi in zip(k, y))
            p_new = p / s
        if max(abs(math.log(ki)) for ki in k) < 1e-4:
            raise RuntimeError(f"trivial solution at {t} K")
        if abs(p_new / p - 1) < 1e-14 and abs(s - 1) < 1e-13:
            return p_new
        p = p_new
    raise RuntimeError(f"no convergence at {t} K ({kind})")


def main():
    tc, pc = critical_point(370.0, 9.5e6)
    d1, d2 = conditions(tc, pc)
    print(f"critical point: {tc:.6f} K, {pc:.3f} Pa (residuals {d1:.1e}, {d2:.1e})")
    points = [(250.0, "bubble", 6e6), (300.0, "bubble", 8e6), (340.0, "bubble", 1.0e7), (300.0, "dew", 2e5),
              (360.0, "dew", 2e6), (380.0, "dew", 5e6)]
    # The upper dew pressure at 380 K (6 K from the critical point) collapses to the trivial solution under
    # successive substitution; it is not used. The engine's upper dew points are checked against the PT flash
    # (crates/flash/tests/envelope.rs).
    sat = []
    for t, kind, p0 in points:
        p = saturation_p(t, p0, kind)
        sat.append((t, kind, p))
        print(f"{kind:6s} {t:.2f} K: {p:.4f} Pa")
    comps = [{"name": n, "tc": ref.C[c][0], "pc": ref.C[c][1], "omega": ref.C[c][2], "molarMass": ref.C[c][3] * 1e3}
             for n, c in [("Methane", "methane"), ("N-butane", "nbutane")]]
    model = {"eos": "PR", "kij": [[0, 1, 0.0133]]}
    src = "validation/reference/m39_critical_envelope.py (task M3-9; Gibbs-form critical conditions, successive substitution)"

    def check(path, value, tol, reason):
        return {"path": path, "expected": value, "tol": {"rel": tol}, "tier": "exact", "blocking": True,
                "source": src, "tolReason": reason}

    case = {"id": "V026", "part": "critical point against the reference script",
            "title": "Methane / n-butane 0.5 / 0.5, k_ij 0.0133, PR: the critical point by the reference script's Gibbs-form "
                     "conditions against the engine's envelope and Heidemann-Khalil",
            "milestone": 3, "target": "flash.envelope",
            "input": {"model": model, "components": comps, "composition": Z},
            "checks": [check("hk.t", tc, 1e-6, "two formulations of the same criticality conditions; the reference's "
                                                "finite differences limit it to about 1e-7"),
                       check("hk.p", pc, 1e-5, "as above (the pressure is more sensitive)"),
                       check("critical.t", tc, 1e-6, "the envelope's interpolated critical point, as above"),
                       check("critical.p", pc, 1e-5, "as above")]}
    with open(os.path.join(OUT, "V026-reference-critical-point.json"), "w", encoding="utf-8") as fh:
        json.dump(case, fh, indent=2)
        fh.write("\n")
    for k, (t, kind, p) in enumerate(sat):
        vf = 0.0 if kind == "bubble" else 1.0
        case = {"id": "V026", "part": f"{kind} pressure at {t} K against the reference script",
                "title": f"Methane / n-butane 0.5 / 0.5, k_ij 0.0133, PR: {kind} pressure at {t} K (a point of the envelope)",
                "milestone": 3, "target": "flash.t_vf",
                "input": {"model": model, "components": comps, "composition": Z, "state": {"t": t, "p": p}, "vf": vf},
                "checks": []}
        # The primary solution (D11): the only bubble pressure; at a T with two dew pressures, the lower.
        case["checks"].append(check("p", p, 1e-9, "the same equations converged by two methods"))
        with open(os.path.join(OUT, f"V026-reference-{kind}-{int(t)}-{k}.json"), "w", encoding="utf-8") as fh:
            json.dump(case, fh, indent=2)
            fh.write("\n")


if __name__ == "__main__":
    main()
