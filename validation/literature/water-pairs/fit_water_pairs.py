"""M4-7 (D130): fit the water-pair k_ij with the engine and test them out-of-sample, under the owner's rulings.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Standard library only. The engine evaluates every point (`cargo build --release -p fs-validation --bin
eval-water-pairs`: database constants, PR1980 water alpha, its two-phase PT flash, bubble points); this script only
searches k and computes the statistics. Run from the repository root:
    python validation/literature/water-pairs/fit_water_pairs.py [--out results.json]

Rulings (owner, 2026-11-19; D130):
- Objective (Q1): hydrocarbon and gas pairs, the water content of the non-aqueous phase, least squares in ln value
  (as D90); polar pairs, ln P on the isothermal fit sets (bubble P). Unsolved point: penalty 1 per point.
- Splits (Q2): the `role` column of `fit_points.csv` (see `make_fit_points.py`).
- Standard (Q3), fixed before the fits:
  - SDS-81 water in hydrocarbon: out-of-sample AAD <= max(2 x fit AAD, 5 %) and <= 20 %;
  - gas pairs (CO2, N2, H2S): out-of-sample AAD <= max(2 x fit AAD, 5 %) and <= 10 %;
  - polar pairs: out-of-sample bubble T AAD <= 1.0 K and vapour water fraction AAD <= 0.02 (where y is given);
  - `lofo` pairs: the pooled leave-one-reference-out AAD against the fit AAD of all references, same limits as
    SDS-81;
  - `single` pairs (ruling 2): fitted to their own data; the consistency test is the C5-C10 n-alkane trend: the
    value must lie within 0.025 of the range of the adopted n-hexane, n-heptane, n-octane and n-decane k_ij
    (constant form). Note "fitted at <T range> only".
- A failure of the constant k goes to the two forms k0 + k1 T and k0 + k2 / T (same test; of the forms that pass,
  the lower fit objective). A second failure goes on the CPA list (no CPA is built).
Pairs the owner ruled out (Q4): cyclopentane, methylcyclopentane, methylcyclohexane, neopentane, n-tetradecane,
n-eicosane (no accepted water-side data), and n-hexadecane (fails the trend test): reported, not adopted.
"""

import csv
import json
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
EXE = os.path.join(ROOT, "target", "release", "eval-water-pairs" + (".exe" if os.name == "nt" else ""))
GAS = ("Carbon dioxide", "Nitrogen", "Hydrogen sulfide")
POLAR = ("Methanol", "Ethanol", "Sulfolane", "Monoethanolamine", "Methyl diethanolamine")
NOT_IN_DB = ("Triethylene glycol",)
NOT_ADOPTED = {
    "N-hexadecane": "fails the C5-C10 trend test (owner's ruling Q4)",
}
TREND = ("N-hexane", "N-heptane", "N-octane", "N-decane")
TREND_TOL = 0.025
D90_METHANE = 0.4977


def load():
    with open(os.path.join(HERE, "fit_points.csv"), encoding="utf-8") as f:
        pts = [r for r in csv.DictReader(f) if r["pair"] not in NOT_IN_DB and r["role"] != "excluded"]
    for i, p in enumerate(pts):
        p["i"] = i
        p["T"] = float(p["T_K"])
        p["v"] = float(p["value"])
    return pts


class Engine:
    """Batches parameter sets through `eval-water-pairs`."""

    def __init__(self, pts):
        self.pts = pts
        self.dir = tempfile.mkdtemp(prefix="m4-7-")
        self.points = os.path.join(self.dir, "points.csv")
        with open(self.points, "w", encoding="utf-8", newline="\n") as f:
            f.write("pair,kind,T_K,P_Pa,x_w\n")
            for p in pts:
                f.write(f"{p['pair']},{p['kind']},{p['T_K']},{p['P_Pa']},{p['x_w']}\n")

    def run(self, pair, params):
        """params: list of (k0, k1, k2). Returns one dict point-index -> model value (None) per parameter set."""
        par = os.path.join(self.dir, "par.csv")
        out = os.path.join(self.dir, "out.csv")
        with open(par, "w", encoding="utf-8", newline="\n") as f:
            f.write("id,pair,k0,k1,k2\n")
            for n, k in enumerate(params):
                f.write(f"{n},{pair},{k[0]!r},{k[1]!r},{k[2]!r}\n")
        subprocess.run([EXE, self.points, par, out], check=True)
        res = [dict() for _ in params]
        with open(out, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                v = float(r["model"]) if r["model"] else None
                res[int(r["id"])][int(r["point"])] = v if v is not None and v > 0 else None
        return res


def resid(p, m):
    """ln(model / measured); bubble T in kelvin; vapour water fraction absolute."""
    if m is None:
        return None
    if p["kind"] == "bubble_t":
        return m - p["v"]
    if p["kind"] in ("y_w_t", "y_w_p"):
        return m - p["v"]
    return math.log(m / p["v"])


def objective_points(pair, pts, roles):
    out = [p for p in pts if p["pair"] == pair and p["role"] in roles]
    if pair in POLAR:
        out = [p for p in out if p["kind"] == "bubble_p"]
    return out


def objective(sel, model):
    s = 0.0
    for p in sel:
        r = resid(p, model.get(p["i"]))
        s += 1.0 if r is None else r * r
    return s / max(len(sel), 1)


def stats(sel, model):
    """n, solved, AAD, bias (relative % for compositions and P, K for bubble T, absolute for y)."""
    ds = []
    for p in sel:
        r = resid(p, model.get(p["i"]))
        if r is None:
            continue
        ds.append(r if p["kind"] in ("bubble_t", "y_w_t", "y_w_p") else 100.0 * (math.exp(r) - 1.0))
    n = max(len(ds), 1)
    return {
        "n": len(sel),
        "solved": len(ds),
        "aad": sum(abs(d) for d in ds) / n,
        "bias": sum(ds) / n,
        "worst": max(ds, key=abs) if ds else 0.0,
    }


def form_params(form, a, b, tref):
    """k(T) = a + b (g(T) - g(tref)) as (k0, k1, k2); g = T or 1 / T."""
    if form == "const":
        return (a, 0.0, 0.0)
    if form == "k1T":
        return (a - b * tref, b, 0.0)
    return (a - b / tref, 0.0, b)


def fit_const(eng, pair, sel):
    grid = [-0.6 + 0.01 * i for i in range(171)]
    res = eng.run(pair, [(k, 0.0, 0.0) for k in grid])
    objs = [objective(sel, m) for m in res]
    j = min(range(len(grid)), key=objs.__getitem__)
    fine = [grid[j] - 0.012 + 0.0005 * i for i in range(49)]
    res = eng.run(pair, [(k, 0.0, 0.0) for k in fine])
    objs = [objective(sel, m) for m in res]
    j = min(range(1, len(fine) - 1), key=objs.__getitem__)
    f0, f1, f2 = objs[j - 1], objs[j], objs[j + 1]
    den = f0 - 2.0 * f1 + f2
    k = fine[j] + (0.5 * 0.0005 * (f0 - f2) / den if den > 0 else 0.0)
    return round(k, 4)


def fit_two(eng, pair, sel, form, tref, k_const):
    """Nelder-Mead in (a, c), k(T) = a + c (g(T) - g(tref)) / span, g = T or 1 / T, span = the range of g over the
    fit set, started at the constant fit (c = 0), so the result is never worse than the constant. `None` when the
    fit set has one temperature (the second parameter is not identifiable)."""
    ts = [p["T"] for p in sel]
    span = (max(ts) - min(ts)) if form == "k1T" else abs(1.0 / min(ts) - 1.0 / max(ts))
    if span < 1e-12:
        return None

    def par(x):
        return form_params(form, x[0], x[1] / span, tref)

    cache = {}

    def f(x):
        key = (round(x[0], 12), round(x[1], 12))
        if key not in cache:
            cache[key] = objective(sel, eng.run(pair, [par(x)])[0])
        return cache[key]

    simplex = [[k_const, 0.0], [k_const + 0.02, 0.0], [k_const, 0.05]]
    vals = [f(x) for x in simplex]
    for _ in range(300):
        order = sorted(range(3), key=vals.__getitem__)
        simplex = [simplex[i] for i in order]
        vals = [vals[i] for i in order]
        size = max(abs(simplex[i][j] - simplex[0][j]) for i in (1, 2) for j in (0, 1))
        if size < 1e-6:
            break
        c = [(simplex[0][j] + simplex[1][j]) / 2.0 for j in (0, 1)]
        xr = [c[j] + (c[j] - simplex[2][j]) for j in (0, 1)]
        fr = f(xr)
        if fr < vals[0]:
            xe = [c[j] + 2.0 * (c[j] - simplex[2][j]) for j in (0, 1)]
            fe = f(xe)
            simplex[2], vals[2] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[1]:
            simplex[2], vals[2] = xr, fr
        else:
            xc = [c[j] + 0.5 * (simplex[2][j] - c[j]) for j in (0, 1)]
            fc = f(xc)
            if fc < vals[2]:
                simplex[2], vals[2] = xc, fc
            else:
                for i in (1, 2):
                    simplex[i] = [simplex[0][j] + 0.5 * (simplex[i][j] - simplex[0][j]) for j in (0, 1)]
                    vals[i] = f(simplex[i])
    best = simplex[min(range(3), key=vals.__getitem__)]
    k = par(best)
    return (round(k[0], 5), float(f"{k[1]:.6g}"), float(f"{k[2]:.6g}"))


def limits(pair):
    if pair in GAS:
        return 10.0
    return 20.0


def judge(pair, fit_s, oos_s):
    """Pass or fail on the out-of-sample statistics."""
    if pair in POLAR:
        ok = True
        why = []
        for kind, lim in (("bubble_t", 1.0), ("y_w_p", 0.02)):
            s = oos_s.get(kind)
            if s:
                ok &= s["solved"] == s["n"] and s["aad"] <= lim
                why.append(f"{kind} {s['aad']:.3g} ({s['solved']}/{s['n']}; limit {lim})")
        return ok, "; ".join(why)
    lim = max(2.0 * fit_s["aad"], 5.0)
    o = oos_s["aad"]
    ok = o <= min(lim, limits(pair)) and oos_s["solved"] == oos_s["n"]
    return ok, f"out-of-sample AAD {o:.2f} % (limit min(max(2 x {fit_s['aad']:.2f}, 5), {limits(pair):.0f}) %)"


def by_kind(sel, model):
    kinds = {}
    for p in sel:
        kinds.setdefault(p["kind"], []).append(p)
    return {k: stats(v, model) for k, v in kinds.items()}


def main():
    out_path = None
    if "--out" in sys.argv:
        out_path = sys.argv[sys.argv.index("--out") + 1]
    pts = load()
    eng = Engine(pts)
    pairs = sorted({p["pair"] for p in pts})
    results = {}
    for pair in pairs:
        pp = [p for p in pts if p["pair"] == pair]
        roles = {p["role"] for p in pp}
        if not roles & {"fit", "lofo", "single"}:
            if pair == "Methane":
                m = eng.run(pair, [(D90_METHANE, 0.0, 0.0)])[0]
                sel = [p for p in pp if p["role"] == "d90_check"]
                results[pair] = {"kind": "d90_check", "k": D90_METHANE, "check": stats(sel, m)}
            continue
        r = {"pair": pair}
        if "lofo" in roles:
            sel = objective_points(pair, pts, {"lofo"})
            refs = sorted({p["ref"] for p in sel})
            pooled = {}
            per_ref = {}
            for ref in refs:
                train = [p for p in sel if p["ref"] != ref]
                test = [p for p in sel if p["ref"] == ref]
                k = fit_const(eng, pair, train)
                m = eng.run(pair, [(k, 0.0, 0.0)])[0]
                per_ref[ref] = {"k": k, "test": stats(test, m)}
                pooled.update({p["i"]: m.get(p["i"]) for p in test})
            k = fit_const(eng, pair, sel)
            m = eng.run(pair, [(k, 0.0, 0.0)])[0]
            fit_s = stats(sel, m)
            oos_s = stats(sel, pooled)
            ok, why = judge(pair, fit_s, oos_s)
            r.update({"split": "lofo", "form": "const", "k": [k, 0.0, 0.0], "fit": fit_s, "oos": oos_s,
                      "per_ref": per_ref, "pass": ok, "why": why})
        elif "single" in roles:
            sel = objective_points(pair, pts, {"single"})
            k = fit_const(eng, pair, sel)
            m = eng.run(pair, [(k, 0.0, 0.0)])[0]
            ts = sorted({p["T"] for p in sel})
            r.update({"split": "single", "form": "const", "k": [k, 0.0, 0.0], "fit": stats(sel, m),
                      "T_range": [ts[0], ts[-1]], "pass": None, "why": "consistency test after the trend pairs"})
        else:
            sel = objective_points(pair, pts, {"fit"})
            oos = [p for p in pp if p["role"] == "oos"]
            tref = sum(p["T"] for p in sel) / len(sel)
            tried = []
            k = fit_const(eng, pair, sel)
            m = eng.run(pair, [(k, 0.0, 0.0)])[0]
            fit_s, oos_s = stats(sel, m), (by_kind(oos, m) if pair in POLAR else stats(oos, m))
            ok, why = judge(pair, fit_s, oos_s)
            tried.append({"form": "const", "k": [k, 0.0, 0.0], "fit": fit_s, "oos": oos_s, "pass": ok, "why": why,
                          "obj": objective(sel, m)})
            if not ok:
                for form in ("k1T", "k2overT"):
                    kk = fit_two(eng, pair, sel, form, tref, k)
                    if kk is None:
                        tried.append({"form": form, "k": None, "pass": False, "obj": None,
                                      "why": "fit set at one temperature: k(T) not identifiable"})
                        continue
                    m2 = eng.run(pair, [kk])[0]
                    f2, o2 = stats(sel, m2), (by_kind(oos, m2) if pair in POLAR else stats(oos, m2))
                    ok2, why2 = judge(pair, f2, o2)
                    tried.append({"form": form, "k": list(kk), "fit": f2, "oos": o2, "pass": ok2, "why": why2,
                                  "obj": objective(sel, m2)})
            passing = [t for t in tried if t["pass"]]
            tried_ok = [t for t in tried if t["k"] is not None]
            chosen = min(passing, key=lambda t: t["obj"]) if passing else tried_ok[0]
            r.update({"split": "fit/oos", "tried": tried, "form": chosen["form"], "k": chosen["k"],
                      "fit": chosen["fit"], "oos": chosen["oos"], "pass": bool(passing),
                      "why": chosen["why"], "cpa_list": not passing})
            if pair in POLAR:
                fit_all = [p for p in pp if p["role"] == "fit"]
                mc = eng.run(pair, [tuple(chosen["k"])])[0]
                r["fit_by_kind"] = by_kind(fit_all, mc)
        # The aqueous side, report only (Q1).
        rep = [p for p in pp if p["role"] == "report"]
        if rep:
            m = eng.run(pair, [tuple(r["k"])])[0]
            sets = {}
            for p in rep:
                sets.setdefault(p["set"], []).append(p)
            r["report"] = {s: stats(v, m) for s, v in sets.items()}
        results[pair] = r
    # Consistency test for the single pairs (ruling 2).
    trend = [results[p]["k"][0] for p in TREND if p in results and results[p].get("pass")
             and results[p]["form"] == "const"]
    band = (min(trend) - TREND_TOL, max(trend) + TREND_TOL) if trend else None
    for pair, r in results.items():
        if r.get("split") == "single":
            k = r["k"][0]
            ok = band is not None and band[0] <= k <= band[1]
            r["pass"] = ok
            r["why"] = (f"C5-C10 trend band {band[0]:.4f} to {band[1]:.4f}" if band else "no trend pairs adopted")
        if pair in NOT_ADOPTED:
            r["adopted"] = False
            r["note"] = NOT_ADOPTED[pair]
        elif "pass" in r:
            r["adopted"] = bool(r["pass"])
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump({"trend_band": band, "pairs": results}, f, indent=1)
    for pair, r in results.items():
        if r.get("kind") == "d90_check":
            c = r["check"]
            print(f"{pair:22s} D90 k {r['k']} on Rigby: AAD {c['aad']:.2f} %, bias {c['bias']:+.2f} %")
            continue
        k = r["k"]
        f, o = r["fit"], r.get("oos")
        os_ = ""
        if isinstance(o, dict) and "aad" in o:
            os_ = f"oos AAD {o['aad']:.2f} ({o['solved']}/{o['n']})"
        elif isinstance(o, dict):
            os_ = "oos " + ", ".join(f"{kk} {v['aad']:.3g} ({v['solved']}/{v['n']})" for kk, v in o.items())
        print(f"{pair:22s} {r['split']:7s} {r['form']:7s} k {k[0]:+.4f} {k[1]:+.3e} {k[2]:+.3f} "
              f"fit AAD {f['aad']:.2f} ({f['solved']}/{f['n']}) {os_} "
              f"{'PASS' if r.get('pass') else 'FAIL'} adopted={r.get('adopted')} [{r['why']}]")


if __name__ == "__main__":
    main()
