#!/usr/bin/env python3
"""Task M5-2 / D144: writes the liquid-viscosity cases V057 (Lohrenz-Bray-Clark) and V058 (Pedersen corresponding
states) under validation/cases/m5/.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:  python3 -I validation/reference/m5_2_liquid_viscosity.py

Printed values are transcribed from the page images of the owner's copies (values only), cited per check:
[JST62] Jossi, Stiel, Thodos, AIChE J. 8 (1962) 59-63, p. 61 table of Eq. 8; [HMH75] Hanley, McCarty, Haynes,
Cryogenics 15 (1975) 413-417, Appendix A and Table 3; [PCS24] Pedersen, Christensen, Shaikh, Phase Behavior of
Petroleum Reservoir Fluids, 3rd ed. (2024), Tables 10.4 to 10.7; [P84] Pedersen et al., Chem. Eng. Sci. 39 (1984),
Tables 1 and 2 (the stated deviations used as report-only bands). Pure-fluid references: CoolProp 8.0.0 (MIT,
pinned, D13, D141 Q7, D144 Q10). Rulings: D144 Q8 (tolerances), Q10 (data sets and labels).
"""
import json
import os

import CoolProp
import CoolProp.CoolProp as CP

COOLPROP = "8.0.0"
assert CoolProp.__version__ == COOLPROP, CoolProp.__version__

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m5")
SCRIPT = "validation/reference/m5_2_liquid_viscosity.py"


def check(path, expected, tol, tier, blocking, source, reason):
    return {"path": path, "expected": expected, "tol": tol, "tier": tier, "blocking": blocking, "source": source,
            "tolReason": reason}


def write(name, case):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="\n") as f:
        json.dump(case, f, indent=2)
        f.write("\n")


def rs(x):
    """Rust's shortest round-trip form of a float as `{}` prints it (integers without '.0')."""
    r = repr(float(x))
    return r[:-2] if r.endswith(".0") else r


def vp(t, p):
    return f"viscosity(T {rs(t)} K, P {rs(p)} Pa)"


# ---- V057 (a): [JST62] Eq. 8 table, blocking at one unit of the last printed digit (D144 Q8). ----
JST = [(0.10, 2.24, 2), (0.20, 4.12, 2), (0.35, 8.13, 2), (0.50, 13.7, 1), (0.70, 23.8, 1), (1.00, 44.5, 1),
       (1.25, 66.2, 1), (1.50, 92.0, 1), (1.75, 125, 0), (2.00, 172, 0), (2.25, 252, 0), (2.50, 408, 0),
       (2.75, 750, 0), (3.00, 1570, -1)]
write("V057-lbc-jst62-polynomial.json", {
    "id": "V057", "part": "a, JST62 Eq. 8",
    "title": "LBC reduced-density polynomial (a4 = -0.040758, D144 Q1) against the table of Jossi, Stiel and Thodos "
             "1962 Eq. 8, (mu - mu*) xi x 1e5",
    "milestone": 5, "target": "transport.lbc_residual",
    "input": {"rhoR": [r for r, _, _ in JST]},
    "checks": [check(f"residual_x1e5({rs(r)})", float(v), {"abs": 10.0 ** (-d)}, "exact", True,
                     "JST62 p. 61 table, column Equation (8)",
                     "one unit of the last printed digit (D144 Q8)") for r, v, d in JST],
})

# ---- Pure liquids against CoolProp 8.0.0 (V057 b, V058 b), report-only (D144 Q10). ----
PURE = [("n-hexane", "n-Hexane", 0.069, "P84 Table 2 method 4 AAD for n-C6, 6.9 %"),
        ("n-heptane", "n-Heptane", 0.040, "P84 Table 2 method 4 AAD for n-C7, 4.0 %"),
        ("n-decane", "n-Decane", 0.081, "P84 Table 2 lists no n-C10; n-C11 method 4 AAD, 8.1 %"),
        ("toluene", "Toluene", 0.127, "P84 Table 2 method 4 AAD for toluene, 12.7 %")]
TS = [280.0, 300.0, 340.0, 380.0, 400.0]
PS = [10.0e6, 50.0e6]


def pure_points(fluid):
    pts = []
    for t in TS:
        psat = CP.PropsSI("P", "T", t, "Q", 0, fluid)
        # Saturated liquid: CoolProp's saturation pressure, rounded up to the next 1 Pa (liquid side).
        p = float(int(psat) + 1)
        pts.append((t, p, CP.PropsSI("V", "T", t, "Q", 0, fluid), "saturated"))
        for p in PS:
            pts.append((t, p, CP.PropsSI("V", "T", t, "P", p, fluid), "compressed"))
    return pts


for name, fluid, aad, aad_reason in PURE:
    pts = pure_points(fluid)
    for cid, part, method, tol, reason in [
        ("V057", "b, ", "lbc", 0.16, "report-only (D144 Q10); band: LBC64 abstract, 16 % AAD on 260 oils"),
        ("V058", "b, ", "pedersenCs", aad, f"report-only (D144 Q10); band: {aad_reason}"),
    ]:
        write(f"{cid}-{'lbc' if method == 'lbc' else 'pedersen'}-pure-{name}.json", {
            "id": cid, "part": f"{part}{name}",
            "title": f"{'LBC' if method == 'lbc' else 'Pedersen CS'} liquid viscosity of {name}, mPa s, 280 to 400 K, "
                     f"saturated and 10, 50 MPa, against CoolProp {COOLPROP} (out-of-sample, report-only)",
            "milestone": 5, "target": "transport.liquid_viscosity",
            "input": {"method": method, "components": [{"name": name}], "composition": [1.0],
                      "points": [[t, p] for t, p, _, _ in pts]},
            "checks": [check(vp(t, p), v * 1e3, {"rel": tol}, "accuracy", False,
                             f"CoolProp {COOLPROP} {fluid} ({kind}), {SCRIPT}", reason) for t, p, v, kind in pts],
        })

# ---- V058 (a): methane reference. ----
HMH = [(95, 27.789, 1792), (100, 27.367, 1563), (105, 26.934, 1377), (110, 26.491, 1223), (115, 26.035, 1094),
       (120, 25.566, 984), (125, 25.081, 889), (130, 24.578, 807), (135, 24.055, 734), (140, 23.508, 669),
       (145, 22.932, 611), (150, 22.322, 558), (155, 21.672, 509), (160, 20.971, 464), (165, 20.206, 421),
       (170, 19.356, 380), (175, 18.386, 340), (180, 17.226, 300), (185, 15.690, 256), (190, 12.485, 187)]
STATES = [(120.0, 3.0e6), (150.0, 10.0e6), (200.0, 10.0e6), (300.0, 10.0e6)]
checks = [check("bwr_pc_atm", 45.387, {"rel": 1e-3}, "exact", True,
                "HMH75 Appendix A, Pc of methane at Tc 190.55 K and 10.15 mol/L",
                "1e-3 (D144 Q8): the BWR of PCS24 Table 10.2 at the critical point")]
for t, r, v in HMH:
    path = f"viscosity_uP(T {rs(t)} K, rho {rs(r)} mol/L)"
    checks.append(check(path, float(v), {"rel": 0.02}, "accuracy", False, "HMH75 p. 415 Table 3",
                        "report-only (D144 Q8): a smooth -2.0 % to 0.0 % trend, cause not found; band: HMH75's "
                        "stated 2 % uncertainty"))
    cp = CP.PropsSI("V", "T", t, "Dmolar", r * 1000.0, "Methane") * 1e7
    checks.append(check(path, cp, {"rel": 0.02}, "accuracy", False,
                        f"CoolProp {COOLPROP} Methane at the HMH75 Table 3 state, {SCRIPT}",
                        "report-only (D144 Q8): which of HMH75's table and the engine is off"))
for t, p in STATES:
    checks.append(check(f"db_methane_rel(T {rs(t)} K, P {rs(p)} Pa)", 0.0, {"abs": 1e-2}, "identity", False,
                        "D144 Q6: Pedersen CS on the database methane against the reference correlation",
                        "report-only (D144 Q6): the difference the database critical constants make"))
write("V058-pedersen-methane-reference.json", {
    "id": "V058", "part": "a, methane reference",
    "title": "Methane reference of Pedersen CS: BWR critical point; HMH75 Eq. 1 at the HMH75 Table 3 states (against "
             "the table and CoolProp); database methane against the reference",
    "milestone": 5, "target": "transport.methane_reference",
    "input": {"densities": [[float(t), r] for t, r, _ in HMH], "states": [[t, p] for t, p in STATES]},
    "checks": checks,
})

# ---- V058 (c): PCS24 Tables 10.4 to 10.7, single-phase points (P at or above saturation), report-only. ----
DEF = [("nitrogen", "N2"), ("carbon dioxide", "CO2"), ("methane", "C1"), ("ethane", "C2"), ("propane", "C3"),
       ("isobutane", "iC4"), ("n-butane", "nC4"), ("isopentane", "iC5"), ("n-pentane", "nC5"), ("n-hexane", "C6")]
FLUIDS = [
    ("10.4", "hthp-gas-condensate", 140.0,
     [0.34, 3.59, 67.42, 9.02, 4.31, 0.93, 1.71, 0.74, 0.85, 1.38],
     [("C7", 1.50, 109.6, 0.6912), ("C8", 1.69, 120.2, 0.7255), ("C9", 1.14, 129.5, 0.7454),
      ("C10", 0.80, 135.3, 0.7864), ("C11+", 4.58, 236.2, 0.8398)],
     [(1035.2, 0.1052), (966.3, 0.0999), (894.0, 0.0943), (828.4, 0.0891), (759.4, 0.0837), (690.5, 0.0783),
      (621.5, 0.0729), (552.6, 0.0674), (483.6, 0.0619), (414.7, 0.0563), (396.4, 0.0547)],
     "possibly in-sample (PF87 development data)"),
    ("10.5", "oil-164C", 164.0,
     [0.69, 3.14, 52.81, 8.87, 6.28, 1.06, 2.48, 0.87, 1.17, 1.45],
     [("C7", 2.40, 91.7, 0.741), ("C8", 2.67, 104.7, 0.767), ("C9", 1.83, 119.2, 0.787), ("C10", 1.77, 134.0, 0.790),
      ("C11", 1.19, 148.0, 0.796), ("C12", 1.16, 161.0, 0.811), ("C13", 1.01, 172.0, 0.826),
      ("C14", 1.04, 190.0, 0.837), ("C15", 0.89, 204.0, 0.844), ("C16", 0.73, 217.0, 0.854),
      ("C17", 0.63, 233.0, 0.843), ("C18", 0.71, 248.0, 0.848), ("C19", 0.59, 264.0, 0.859),
      ("C20+", 4.57, 425.0, 0.909)],
     [(466.0, 0.237), (427.5, 0.222), (405.0, 0.211), (387.0, 0.200), (365.5, 0.195), (353.0, 0.190),
      (330.1, 0.180)],
     "possibly in-sample (PF87 development data)"),
    ("10.6", "oil-100C-westvik-1997", 100.0,
     [0.291, 0.481, 17.813, 1.454, 2.914, 1.146, 2.750, 1.769, 2.425, 3.949],
     [("C7", 4.976, 96.2, 0.7123), ("C8", 5.467, 109.7, 0.7393), ("C9", 4.387, 123.8, 0.7583),
      ("C10+", 50.178, 348.6, 0.8982)],
     [(304.0, 2.468), (266.6, 2.380), (231.0, 2.277), (221.0, 2.230), (141.0, 2.144), (111.0, 2.092), (81.0, 2.010),
      (61.5, 1.866)],
     "out-of-sample (Westvik 1997, after PF87)"),
]


def p84_band(v):
    """[P84] Table 1, method 4 AAD by measured viscosity range (report-only band)."""
    if v < 0.5:
        return 0.046, "P84 Table 1 method 4 AAD below 0.5 cP, 4.6 %"
    if v < 1.0:
        return 0.048, "P84 Table 1 method 4 AAD 0.5 to 1.0 cP, 4.8 %"
    if v < 2.0:
        return 0.065, "P84 Table 1 method 4 AAD 1.0 to 2.0 cP, 6.5 %"
    return 0.039, "P84 Table 1 method 4 AAD above 2.0 cP, 3.9 %"


for table, slug, tc, light, plus, data, label in FLUIDS:
    comps = [{"name": n} for n, _ in DEF] + [{"name": n, "molarMass": m, "rho15": r * 1000.0} for n, _, m, r in plus]
    z = light + [x for _, x, _, _ in plus]
    t = tc + 273.15
    pts = [(t, p * 1e5, v) for p, v in data]
    write(f"V058-pedersen-pcs24-table-{table.replace('.', '-')}-{slug}.json", {
        "id": "V058", "part": f"c, PCS24 Table {table}",
        "title": f"Pedersen CS against PCS24 Table 10.7 measured viscosities (mPa s) of the Table {table} fluid at "
                 f"{tc:g} C, single-phase points at and above saturation; {label}; report-only. Composition as "
                 f"printed (mol %), C7+ fractions by Pedersen Eqs. 5.1 to 5.5 (PR set), no plus-fraction split; "
                 f"C6 as n-hexane",
        "milestone": 5, "target": "transport.liquid_viscosity",
        "input": {"method": "pedersenCs", "components": comps, "composition": z,
                  "points": [[t, p] for t, p, _ in pts]},
        "checks": [check(vp(t, p), v, {"rel": p84_band(v)[0]}, "accuracy", False,
                         f"PCS24 Table 10.7 (Table {table} column), {label}",
                         f"report-only (D144 Q10); band: {p84_band(v)[1]}") for t, p, v in pts],
    })

print(f"CoolProp {CoolProp.__version__}: cases written to {OUT}")
