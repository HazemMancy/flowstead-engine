#!/usr/bin/env python3
"""Task H-1: analysis of HYSYS batch 1 (validation/hysys/2026-11-13-batch1/points.csv).

Not part of the engine. Peng-Robinson from cubic_reference.py with HYSYS's own constants as inputs, compared with
HYSYS's displayed values. Standard library only.   Run: python3 -I hysys_batch1_analysis.py
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cubic_reference as c  # noqa: E402

R = c.R
PTS = os.path.join(HERE, "..", "hysys", "2026-11-13-batch1", "points.csv")
rows = list(csv.DictReader(open(PTS, encoding="utf-8")))
COMPS = ["Methane", "Ethane", "Propane", "H2O", "Nitrogen", "CO2"]


def const(comp, prop):
    for r in rows:
        if r["Request"] == "R1" and r["Component"] == comp and r["Property"] == prop:
            return float(r["HYSYS value"])
    raise KeyError((comp, prop))


K = {}
for cn in COMPS:
    K[cn] = dict(mw=const(cn, "Molecular weight"), tc=const(cn, "Critical temperature") + 273.15,
                 pc=const(cn, "Critical pressure") * 1e3, w=const(cn, "Acentricity"),
                 hf=const(cn, "Heat of formation (25 C)"), off=const(cn, "Enthalpy Basis Offset"),
                 a=[const(cn, "Ideal gas enthalpy coefficient " + x) for x in "abcdef"])
    c.C[cn] = (K[cn]["tc"], K[cn]["pc"], K[cn]["w"], K[cn]["mw"] * 1e-3)
KIJ = {}
for r in rows:
    if r["Request"] == "R2":
        a, b = r["Component"].split(" / ")
        KIJ[(a, b)] = KIJ[(b, a)] = float(r["HYSYS value"])


def h_ig(cn, T):      # kJ/kgmole = J/mol
    k = K[cn]
    return sum(ai * T ** i for i, ai in enumerate(k["a"])) * k["mw"] + k["off"]


def cp_ig(cn, T):
    k = K[cn]
    return sum(i * ai * T ** (i - 1) for i, ai in enumerate(k["a"]) if i) * k["mw"]


def s_poly(cn, T):    # indefinite integral of cp/T, no constant
    a = K[cn]["a"]
    return (a[1] * math.log(T) + 2 * a[2] * T + 1.5 * a[3] * T ** 2 + 4 / 3 * a[4] * T ** 3 + 1.25 * a[5] * T ** 4) * K[cn]["mw"]


def sweep(req, comp, state=None):
    out = {}
    for r in rows:
        if r["Request"] == req and r["Component"].lower() == comp.lower() and r["File"].endswith("sweep.csv") \
                and (state is None or r["Stream / where"].endswith(state)):
            out.setdefault(float(r["T [C]"]), {})[r["Property"]] = float(r["HYSYS value"])
    return dict(sorted(out.items()))


def part1():
    print("== 1. Ideal gas at 1 kPa: HYSYS minus (polynomial + PR departure) ==")
    for cn in COMPS:
        sw = sweep("R3", cn)
        dh = ds = dcp = 0.0
        consts = []
        for tC, v in sw.items():
            T = tC + 273.15
            q = c.phase("PR", [cn], [1.0], T, 1000.0, "v")
            dh = max(dh, abs(v["Molar Enthalpy"] - (h_ig(cn, T) + q["hres"])))
            dcp = max(dcp, abs(v["Molar Heat Capacity"] - (cp_ig(cn, T) + q["cpres"])))
            # entropy constant: S - S_poly(T) - Sres + R ln(P/kPa), P = 1 kPa
            consts.append(v["Molar Entropy"] - s_poly(cn, T) - q["sres"] + R * math.log(1.0))
        mean = sum(consts) / len(consts)
        spread = max(consts) - min(consts)
        print(f"  {cn:9s} states {len(sw):3d}  max|dH| {dh:8.4f} kJ/kgmole  max|dCp| {dcp:9.6f}  "
              f"entropy constant {mean:10.5f} (spread {spread:.5f})  /MW = {mean / K[cn]['mw']:.6f}  "
              f"exp(const/R) = {math.exp(mean / R):.5f}")


def s_ig(cn, T, P):   # HYSYS ideal-gas entropy as found in part 1: g = 1 kJ/(kg K), reference pressure 1 kPa
    return s_poly(cn, T) + K[cn]["mw"] * 1.0 - R * math.log(P / 1000.0)


def filled(req, comp, tC, prop, P=None, where=None):
    for r in rows:
        if r["Request"] == req and r["Component"] == comp and r["File"] == "batch1-filled.csv" and r["Property"] == prop \
                and r["T [C]"] not in ("",) and float(r["T [C]"]) == tC \
                and (P is None or float(r["P [kPa]"]) == P) and (where is None or where in r["Stream / where"]):
            return float(r["HYSYS value"])
    raise KeyError((req, comp, tC, prop, P))


def part2():
    print("== 2. Methane at 25 C: PR departure with HYSYS constants (R4) ==")
    T = 298.15
    for P in (6.895, 100.0, 1000.0):
        q = c.phase("PR", ["Methane"], [1.0], T, P * 1e3, "v")
        h = h_ig("Methane", T) + q["hres"]
        s = s_ig("Methane", T, P * 1e3) + q["sres"]
        H, S = filled("R4", "Methane", 25, "Molar enthalpy", P), filled("R4", "Methane", 25, "Molar entropy", P)
        print(f"  P={P:8.3f} kPa  H calc {h:14.4f} HYSYS {H:14.4f} diff {h - H:+.4f}   S calc {s:11.6f} HYSYS {S:11.6f} diff {s - S:+.6f}")


# ---- water alpha function as recovered in part 3 ----
A80, B80 = 1.0085677, 0.82154     # Peng and Robinson (1980), for Tr < 0.85
M_HI = 0.87865                    # fitted to HYSYS above Tr = 0.85 (part 3); PR76 m(0.3440) would be 0.87324
_orig_pure_ab = c.pure_ab
_alpha_override = {}


def water_ab(eos, comp, T):
    if comp != "H2O":
        return _orig_pure_ab(eos, comp, T)
    d1, d2, Oa, Ob, mf = c.EOS[eos]
    Tc, Pc, w, _ = c.C[comp]
    ac = Oa * c.R ** 2 * Tc ** 2 / Pc
    b = Ob * c.R * Tc / Pc
    if "alpha" in _alpha_override:
        return ac * _alpha_override["alpha"], 0.0, 0.0, b
    A, B = (A80, B80) if T / Tc < 0.85 else (1.0, M_HI)
    sq = math.sqrt(T / Tc)
    sv = A + B * (1 - sq)
    return ac * sv * sv, -ac * B * sv / math.sqrt(T * Tc), ac * B * (A + B) / (2 * T * math.sqrt(T * Tc)), b


def part3():
    print("== 3. Water: sqrt(alpha) backed out of HYSYS saturation pressures (PR, HYSYS Tc, Pc) ==")
    Tc = c.C["H2O"][0]
    w = c.C["H2O"][2]
    m76 = 0.37464 + 1.54226 * w - 0.26992 * w * w
    sw = sweep("R5", "h2o", "= 0")
    c.pure_ab = water_ab
    lo_res, hi_m = [], []
    for tC, v in sw.items():
        T, P = tC + 273.15, v["Pressure"] * 1e3
        lo, hi = 0.8, 2.0
        for _ in range(80):
            _alpha_override["alpha"] = 0.5 * (lo + hi)
            l = c.phase("PR", ["H2O"], [1.0], T, P, "l")
            g = c.phase("PR", ["H2O"], [1.0], T, P, "v")
            if abs(l["Z"] - g["Z"]) < 1e-12:
                if l["Z"] > 0.3:
                    lo = _alpha_override["alpha"]
                else:
                    hi = _alpha_override["alpha"]
            elif l["lnphi"][0] < g["lnphi"][0]:
                hi = _alpha_override["alpha"]
            else:
                lo = _alpha_override["alpha"]
        sa = math.sqrt(0.5 * (lo + hi))
        x = 1 - math.sqrt(T / Tc)
        if T / Tc < 0.85:
            lo_res.append(sa - (A80 + B80 * x))
        else:
            hi_m.append((tC, (sa - 1) / x))
    _alpha_override.clear()
    c.pure_ab = _orig_pure_ab
    print(f"  Tr < 0.85 ({len(lo_res)} points, 25 to 275 C): sqrt(alpha) - [1.0085677 + 0.82154 (1 - sqrt(Tr))] between "
          f"{min(lo_res):+.2e} and {max(lo_res):+.2e}")
    print("  Tr > 0.85: m = (sqrt(alpha) - 1)/(1 - sqrt(Tr)):", ", ".join(f"{t:.0f} C {m:.5f}" for t, m in hi_m),
          f"; PR76 m(omega = {w}) = {m76:.5f}")
    sqc = math.sqrt(0.85)
    a_lo, a_hi = A80 + B80 * (1 - sqc), 1 + M_HI * (1 - sqc)
    print(f"  switch at Tr = 0.85 = {0.85 * Tc - 273.15:.2f} C: sqrt(alpha) {a_lo:.6f} -> {a_hi:.6f}; step in a = {100 * ((a_hi / a_lo) ** 2 - 1):+.2f} %")


def part4():
    print("== 4. Water saturation with the recovered alpha: calc minus HYSYS (worst over each range) ==")
    c.pure_ab = water_ab
    Tc = c.C["H2O"][0]
    for label, sel in (("Tr < 0.85", lambda T: T / Tc < 0.85), ("Tr > 0.85", lambda T: T / Tc >= 0.85)):
        worst = {}
        for st, kind in (("= 0", "l"), ("= 1", "v")):
            for tC, v in sweep("R5", "h2o", st).items():
                T = tC + 273.15
                if not sel(T):
                    continue
                P, l, g = c.psat("PR", "H2O", T)
                q = l if kind == "l" else g
                d = {"P rel": P / (v["Pressure"] * 1e3) - 1,
                     "H": h_ig("H2O", T) + q["hres"] - v["Molar Enthalpy"],
                     "S": s_ig("H2O", T, P) + q["sres"] - v["Molar Entropy"],
                     "Cp": cp_ig("H2O", T) + q["cpres"] - v["Molar Heat Capacity"]}
                if kind == "v":
                    d["rhoV rel"] = K["H2O"]["mw"] * 1e-3 / q["v"] / v["Mass Density"] - 1
                for k, x in d.items():
                    key = (kind, k)
                    if abs(x) > abs(worst.get(key, 0.0)):
                        worst[key] = x
        print(f"  {label}: " + "; ".join(f"{k[0]} {k[1]} {x:+.2e}" for k, x in sorted(worst.items())))
    c.pure_ab = _orig_pure_ab


def costald_sat(comps, x, T):
    """Saturated liquid molar volume, m3/kgmole, Hankinson and Thomson (1979), with HYSYS's V* and omega_SRK."""
    vs = [const(cn, "COSTALD volume") for cn in comps]
    ws = [const(cn, "COSTALD (SRK) acentricity") for cn in comps]
    tcs = [K[cn]["tc"] for cn in comps]
    vm = 0.25 * (sum(xi * v for xi, v in zip(x, vs)) + 3 * sum(xi * v ** (2 / 3) for xi, v in zip(x, vs))
                 * sum(xi * v ** (1 / 3) for xi, v in zip(x, vs)))
    tcm = sum(xi * xj * math.sqrt(vi * ti * vj * tj) for xi, vi, ti in zip(x, vs, tcs)
              for xj, vj, tj in zip(x, vs, tcs)) / vm
    wm = sum(xi * w for xi, w in zip(x, ws))
    tr = T / tcm
    u = 1 - tr
    vr0 = 1 - 1.52816 * u ** (1 / 3) + 1.43907 * u ** (2 / 3) - 0.81446 * u + 0.190454 * u ** (4 / 3)
    vrd = (-0.296123 + 0.386914 * tr - 0.0427258 * tr * tr - 0.0480645 * tr ** 3) / (tr - 1.00001)
    return vm * vr0 * (1 - wm * vrd), tr


def part5():
    print("== 5. V024: C1/C2/C3 0.80/0.15/0.05, 233.15 K, 3000 kPa, HYSYS Tc, Pc, omega, kij ==")
    comps, z, T, P = ["Methane", "Ethane", "Propane"], [0.80, 0.15, 0.05], 233.15, 3.0e6
    kij = [[0.0 if a == b else KIJ[(a, b)] for b in comps] for a in comps]
    beta, x, y, fl, fv = c.flash_pt("PR", comps, z, T, P, kij)
    ref = {"beta": 0.9458, "y": [0.8295, 0.1382, 0.0323], "x": [0.2852, 0.3551, 0.3597]}
    print(f"  vapour fraction {beta:.6f} (HYSYS {ref['beta']})")
    print("  y", [round(v, 5) for v in y], "HYSYS", ref["y"])
    print("  x", [round(v, 5) for v in x], "HYSYS", ref["x"])
    for tag, comp, q, hys in (("vapour", y, fv, dict(M=18.89, rhom=1.959, rho=37.00, H=-80870, S=147.9, Cp=48.03)),
                              ("liquid", x, fl, dict(M=31.11, rhom=15.15, rho=471.3, H=-105000, S=104.6, Cp=86.63))):
        M = sum(a * K[cn]["mw"] for a, cn in zip(comp, comps))
        h = sum(a * h_ig(cn, T) for a, cn in zip(comp, comps)) + q["hres"]
        s = sum(a * (s_ig(cn, T, P) - R * math.log(a)) for a, cn in zip(comp, comps)) + q["sres"]
        cp = sum(a * cp_ig(cn, T) for a, cn in zip(comp, comps)) + q["cpres"]
        print(f"  {tag}: M {M:.3f} ({hys['M']})  EOS molar density {1e-3 / q['v']:.4f} ({hys['rhom']})  EOS mass density "
              f"{M * 1e-3 / q['v']:.3f} ({hys['rho']})  H {h:.1f} ({hys['H']})  S {s:.3f} ({hys['S']})  Cp {cp:.3f} ({hys['Cp']})")
    v, tr = costald_sat(comps, x, T)
    Ml = sum(a * K[cn]["mw"] for a, cn in zip(x, comps))
    print(f"  liquid, COSTALD saturated (no pressure correction): {Ml / v:.2f} kg/m3 at Trm = {tr:.3f} (HYSYS 471.3)")
    print("== 6. V006 (b): pure streams at 25 C, 101.3 kPa ==")
    q = c.phase("PR", ["Methane"], [1.0], 298.15, 101.3e3, "v")
    print(f"  methane vapour: H {h_ig('Methane', 298.15) + q['hres']:.1f} (HYSYS -74920)  S "
          f"{s_ig('Methane', 298.15, 101.3e3) + q['sres']:.3f} (HYSYS 183.5)")
    c.pure_ab = water_ab
    q = c.phase("PR", ["H2O"], [1.0], 298.15, 101.3e3, "l")
    print(f"  water liquid:   H {h_ig('H2O', 298.15) + q['hres']:.1f} (HYSYS -286200)  S "
          f"{s_ig('H2O', 298.15, 101.3e3) + q['sres']:.3f} (HYSYS 53.70)")
    c.pure_ab = _orig_pure_ab
    print("== 7. Water liquid density: COSTALD saturated with HYSYS V*, omega_SRK against the VF = 0 sweep ==")
    for tC in (25, 100, 200, 275, 280, 300):
        v, tr = costald_sat(["H2O"], [1.0], tC + 273.15)
        print(f"  {tC:3d} C: {K['H2O']['mw'] / v:9.3f} kg/m3 (HYSYS {sweep('R5', 'h2o', '= 0')[float(tC)]['Mass Density']:.3f})")
    print("== 8. HYSYS constants against the reference-equation values used in VALIDATION section 2 ==")
    ours = {"Methane": (190.564, 4599200, 0.01142), "Ethane": (305.322, 4872200, 0.0995), "Propane": (369.89, 4251200, 0.1521),
            "H2O": (647.096, 22064000, 0.3443), "Nitrogen": (126.192, 3395800, 0.0372), "CO2": (304.1282, 7377300, 0.22394)}
    for cn, (tc, pc, w) in ours.items():
        k = K[cn]
        print(f"  {cn:9s} Tc {k['tc']:.3f} vs {tc} ({k['tc'] - tc:+.3f} K)  Pc {k['pc'] / 1e3:.1f} vs {pc / 1e3:.1f} kPa "
              f"({100 * (k['pc'] / pc - 1):+.2f} %)  omega {k['w']:.5f} vs {w} ({k['w'] - w:+.5f})")


def part9():
    print("== 9. Entropy datum implied by part 1, and the Gibbs-energy coefficients ==")
    third = {"Methane": 186.25, "Ethane": 229.6, "Propane": 270.3, "H2O": 188.83, "Nitrogen": 191.61, "CO2": 213.79}
    for cn in COMPS:
        s1 = s_ig(cn, 298.15, 1.0e3)
        s100 = s_ig(cn, 298.15, 1.0e5)
        try:
            g = [const(cn, f"Ideal-gas Gibbs free energy coefficient {x}: G = a + bT + cT^2 + dT^3 + eT^4, G kJ/kgmole, "
                           "T K, valid 25 to 426.85 C") for x in "abc"]
            gf = g[0] + g[1] * 298.15 + g[2] * 298.15 ** 2
            sf = (K[cn]["hf"] - gf) / 298.15
            gtxt = f"Gf(298.15) {gf:11.1f}  (Hf - Gf)/T {sf:8.3f}"
        except KeyError:
            gtxt = ""
        print(f"  {cn:9s} s_ig(25 C, 1 kPa) {s1:10.5f}  at 100 kPa {s100:10.5f}  third-law at 1 bar (from memory) "
              f"{third[cn]:7.2f}  difference {s100 - third[cn]:+8.2f}   {gtxt}")
    print("== 10. Water above Tr = 0.85: effect of m = 0.87865 (HYSYS) against PR76 m(omega) on saturation pressure ==")
    global M_HI
    c.pure_ab = water_ab
    keep = M_HI
    w = c.C["H2O"][2]
    for tC in (280, 300):
        out = []
        for m in (keep, 0.37464 + 1.54226 * w - 0.26992 * w * w):
            M_HI = m
            out.append(c.psat("PR", "H2O", tC + 273.15)[0] / 1e3)
        print(f"  {tC} C: {out[0]:.2f} kPa with 0.87865, {out[1]:.2f} kPa with m(omega) ({100 * (out[1] / out[0] - 1):+.2f} %)")
    M_HI = keep
    c.pure_ab = _orig_pure_ab


if __name__ == "__main__":
    c.R = R = 8.31432   # the gas constant that reproduces HYSYS's pressure dependence (part 2)
    part1()
    part2()
    part3()
    part4()
    part5()
    part9()
