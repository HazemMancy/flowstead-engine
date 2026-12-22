#!/usr/bin/env python3
"""Generate the flash case files of milestone 3: V021, V022 (pure saturation), V023, V025 (PT flash, exact) and
V024 run 1 (the same flash as V023 against HYSYS, with HYSYS's own constants as inputs).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:  python3 -I validation/reference/m3_flash_cases.py

Exact values: docs/VALIDATION.md section 5, produced by validation/reference/cubic_reference.py (constants of that
script, repeated here as case inputs). Accuracy values: the reference equations via CoolProp 8.0.0, as recorded
in VALIDATION V021 and V022. V024: inputs (molecular weight, Tc, Pc, acentricity, ideal-gas enthalpy polynomial,
Enthalpy Basis Offset, k_ij) are read from validation/hysys/2026-11-13-batch1/points.csv, nothing typed; the
expected values are the owner's four-figure readout of 2026-11-13 recorded in VALIDATION section 8.2.
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
POINTS = os.path.join(ROOT, "validation", "hysys", "2026-11-13-batch1", "points.csv")
OUT = os.path.join(ROOT, "validation", "cases", "m3")
REF = "validation/reference/cubic_reference.py (VALIDATION section 5)"

C = {  # the constants of cubic_reference.py: Tc K, Pc Pa, omega, M kg/kmol
    "Methane": (190.564, 4.5992e6, 0.01142, 16.0428),
    "Ethane": (305.322, 4.8722e6, 0.0995, 30.069),
    "Propane": (369.89, 4.2512e6, 0.1521, 44.0956),
    "Carbon dioxide": (304.1282, 7.3773e6, 0.22394, 44.0098),
    "N-butane": (425.125, 3.796e6, 0.201, 58.1222),
    "Nitrogen": (126.192, 3.3958e6, 0.0372, 28.0134),
    "N-decane": (617.7, 2.103e6, 0.4884, 142.2817),
}


def comp(name):
    tc, pc, w, m = C[name]
    return {"name": name, "tc": tc, "pc": pc, "omega": w, "molarMass": m}


def exact(path, value, tol, rel=False, reason="same model and constants, two implementations; digits as printed"):
    return {"path": path, "expected": value, "tol": {"rel" if rel else "abs": tol}, "tier": "exact", "blocking": True,
            "source": REF, "tolReason": reason}


def accuracy(path, value, rel, source, reason):
    return {"path": path, "expected": value, "tol": {"rel": rel}, "tier": "accuracy", "blocking": True,
            "source": source, "tolReason": reason}


def write(name, case):
    fn = os.path.join(OUT, name)
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(case, fh, indent=2)
        fh.write("\n")
    print(fn, len(case["checks"]))


def saturation():
    lemmon = "Lemmon, McLinden, Wagner (2009) via CoolProp 8.0.0 (VALIDATION V021)"
    span = "Span and Wagner (1996) via CoolProp 8.0.0 (VALIDATION V022)"
    cases = [
        ("V021", "Propane", 300.0, "PR", (997429.80, 0.0346656705, 0.8152489356, 14760.229, 508.654, 21.628775),
         [accuracy("p_sat", 997682.62, 5e-3, lemmon, "PR vapour pressure of a nonpolar fluid: 0.5 %"),
          accuracy("h_vap", 14659.56, 1.5e-2, lemmon, "PR heat of vaporisation: 1.5 %"),
          accuracy("density_l", 489.447, 5e-2, lemmon, "untranslated cubic liquid density: 5 %"),
          accuracy("density_v", 21.62953, 5e-3, lemmon, "saturated vapour density: 0.5 %")]),
        ("V021", "Propane", 300.0, "SRK", (1008665.23, 0.0397789354, 0.8233180334, 14852.860, None, None),
         [accuracy("p_sat", 997682.62, 1.5e-2, lemmon, "SRK vapour pressure: 1.5 %")]),
        ("V022", "Carbon dioxide", 280.0, "PR", (4159668.87, 0.0923353189, 0.6412266315, None, None, None),
         [accuracy("p_sat", 4160739.12, 5e-3, span, "PR vapour pressure: 0.5 %")]),
        ("V022", "Carbon dioxide", 280.0, "SRK", (4198958.08, 0.1053630538, 0.6577303834, None, None, None),
         [accuracy("p_sat", 4160739.12, 1.5e-2, span, "SRK vapour pressure: 1.5 %")]),
    ]
    for vid, name, t, eos, (ps, zl, zv, hv, rl, rv), acc in cases:
        checks = [exact("p_sat", ps, 1e-8, rel=True), exact("z_l", zl, 1e-9), exact("z_v", zv, 1e-9),
                  exact("fugacity_residual", 0.0, 1e-12, reason="convergence criterion of THERMO-DESIGN 8.6")]
        if hv is not None:
            checks.append(exact("h_vap", hv, 1e-3))
        if rl is not None:
            checks += [exact("density_l", rl, 1e-3), exact("density_v", rv, 1e-6)]
        write(f"{vid}-saturation-{name.lower().replace(' ', '-')}-{eos.lower()}.json",
              {"id": vid, "part": f"saturation, {eos}", "title": f"{eos}, {name} saturation at {t:g} K",
               "milestone": 3, "target": "flash.pure_saturation",
               "input": {"model": {"eos": eos, "kij": []}, "components": [comp(name)], "t": t},
               "checks": checks + acc})


def flashes():
    names = ["Methane", "Ethane", "Propane"]
    v023 = {
        "PR": (0.9442913843, (0.2903986154, 0.3540123110, 0.3555890736), (0.8300640122, 0.1379642623, 0.0319717255),
               (0.0951734073, 0.7884913127)),
        "SRK": (0.9430299887, (0.2837608890, 0.3559070934, 0.3603320176), (0.8311868640, 0.1375608098, 0.0312523263),
                None),
    }
    for eos, (beta, x, y, zz) in v023.items():
        checks = [exact("n_phases", 2, 0.0, reason="a count"), exact("beta", beta, 1e-8)]
        checks += [exact(f"x[{i}]", v, 1e-8) for i, v in enumerate(x)]
        checks += [exact(f"y[{i}]", v, 1e-8) for i, v in enumerate(y)]
        if zz:
            checks += [exact("z_l", zz[0], 1e-8), exact("z_v", zz[1], 1e-8)]
        checks.append(exact("fugacity_residual", 0.0, 1e-10, reason="convergence criterion of THERMO-DESIGN 8.2"))
        write(f"V023-flash-{eos.lower()}.json",
              {"id": "V023", "part": f"flash, {eos}",
               "title": f"{eos}, C1 / C2 / C3 0.80 / 0.15 / 0.05, 233.15 K, 3.0 MPa, k_ij = 0: PT flash",
               "milestone": 3, "target": "flash.pt",
               "input": {"model": {"eos": eos, "kij": []}, "components": [comp(n) for n in names],
                         "composition": [0.8, 0.15, 0.05], "state": {"t": 233.15, "p": 3.0e6}},
               "checks": checks})
        write(f"V023-flash-{eos.lower()}-300k.json",
              {"id": "V023", "part": f"flash, {eos}, 300 K",
               "title": f"{eos}, the same feed at 300 K, 3.0 MPa: one phase, vapour",
               "milestone": 3, "target": "flash.pt",
               "input": {"model": {"eos": eos, "kij": []}, "components": [comp(n) for n in names],
                         "composition": [0.8, 0.15, 0.05], "state": {"t": 300.0, "p": 3.0e6}},
               "checks": [exact("n_phases", 1, 0.0, reason="a count"), exact("vapour", 1, 0.0, reason="a label"),
                          exact("z", 0.9029077521 if eos == "PR" else 0.9191000740, 1e-9)]})
    checks = [exact("n_phases", 2, 0.0, reason="a count"), exact("beta", 0.3135562462, 1e-8)]
    for path, vals in (("x", (0.3281055643, 0.6718944357)), ("y", (0.8763148179, 0.1236851821)),
                       ("ln_phi_l", (0.8774311377, -2.7547056962)), ("ln_phi_v", (-0.1049588708, -1.0623439412))):
        checks += [exact(f"{path}[{i}]", v, 1e-8) for i, v in enumerate(vals)]
    checks.append({"path": "fugacity_residual", "expected": 0.0, "tol": {"abs": 1e-10}, "tier": "identity", "blocking": True,
                   "source": "identity: equal fugacities in both phases (VALIDATION V025)",
                   "tolReason": "convergence criterion of THERMO-DESIGN 8.2"})
    write("V025-methane-butane.json",
          {"id": "V025", "title": "PR, methane / n-butane 0.5 / 0.5, k_ij 0.0133, 310.93 K, 6.895 MPa: PT flash",
           "milestone": 3, "target": "flash.pt",
           "input": {"model": {"eos": "PR", "kij": [[0, 1, 0.0133]]}, "components": [comp("Methane"), comp("N-butane")],
                     "composition": [0.5, 0.5], "state": {"t": 310.93, "p": 6.895e6}},
           "checks": checks})


def v024():
    rows = list(csv.DictReader(open(POINTS, encoding="utf-8")))
    hnames = ["Methane", "Ethane", "Propane", "H2O"]
    ours = {"Methane": "Methane", "Ethane": "Ethane", "Propane": "Propane", "H2O": "Water"}
    const, kij = {}, {}
    for r in rows:
        if r["Request"] == "R1" and r["File"] == "batch1-filled.csv":
            const.setdefault(r["Component"], {})[r["Property"]] = r["HYSYS value"]
        elif r["Request"] == "R2":
            a, b = r["Component"].split(" / ")
            kij[(a, b)] = float(r["HYSYS value"])
    comps, ig, costald = [], [], []
    for h in hnames:
        k = const[h]
        c = {"name": ours[h], "tc": float(k["Critical temperature"]) + 273.15, "pc": float(k["Critical pressure"]) * 1e3,
             "omega": float(k["Acentricity"]), "molarMass": float(k["Molecular weight"])}
        if h == "H2O":
            c["water"] = True
        comps.append(c)
        g = {x: float(k["Ideal gas enthalpy coefficient " + x]) for x in "abcdef"}
        g["g"] = float(k["Entropy coefficient g (if shown)"])
        g["offset"] = float(k["Enthalpy Basis Offset"])
        ig.append(g)
        costald.append({"vstar": float(k["COSTALD volume"]), "omegaSrk": float(k["COSTALD (SRK) acentricity"])})
    pairs = []
    for i, a in enumerate(hnames):
        for j in range(i + 1, len(hnames)):
            b = hnames[j]
            pairs.append([i, j, kij[(a, b)] if (a, b) in kij else kij[(b, a)]])
    src = "HYSYS V15, owner, 2026-11-13 (VALIDATION 8.2)"
    why = "one unit in the last digit HYSYS displayed"

    def h(path, value, tol):
        return {"path": path, "expected": value, "tol": {"abs": tol}, "tier": "black-box", "blocking": True,
                "source": src, "tolReason": why}

    checks = [h("beta", 0.9458, 1e-4), h("liquid_fraction", 0.0542, 1e-4),
              h("y[0]", 0.8295, 1e-4), h("y[1]", 0.1382, 1e-4), h("y[2]", 0.0323, 1e-4),
              h("x[0]", 0.2852, 1e-4), h("x[1]", 0.3551, 1e-4), h("x[2]", 0.3597, 1e-4),
              h("molar_mass_v", 18.89, 0.01), h("molar_mass_l", 31.11, 0.01),
              h("molar_density_v", 1959.0, 1.0), h("density_v", 37.00, 0.01),
              h("h_v", -80870.0, 10.0), h("h_l", -105000.0, 100.0), h("s_v", 147.9, 0.1), h("s_l", 104.6, 0.1),
              h("cp_v", 48.03, 0.01), h("cp_l", 86.63, 0.01),
              h("molar_mass", 19.55, 0.01), h("h", -82180.0, 10.0), h("s", 145.6, 0.1), h("cp", 50.12, 0.01),
              # task M3-7: liquid by COSTALD with HYSYS's V* and omega_SRK, and the stream (THERMO-DESIGN 4.2)
              h("density_costald_sat_l", 471.3, 0.1), h("molar_density_costald_sat_l", 15150.0, 10.0),
              # default COSTALD (D65): the equilibrium liquid is at its bubble pressure, so no pressure correction
              h("density_costald_l", 471.3, 0.1), h("molar_density_costald_l", 15150.0, 10.0),
              # the Thomson et al. 1982 option, with its generalized Ps: 1.1 % above HYSYS here (D64, D65)
              dict(h("density_thomson_l", 471.3, 0.1), blocking=False,
                   tolReason=why + "; Thomson 1982 option with its generalized saturation pressure (D64, D65)"),
              h("density", 40.20, 0.01), h("molar_density", 2056.0, 1.0)]
    write("V024-run1-hysys-flash.json",
          {"id": "V024", "part": "run 1",
           "title": "PR with HYSYS's constants and k_ij, C1 / C2 / C3 0.80 / 0.15 / 0.05 (H2O at zero), -40 C, 3000 kPa, "
                    "against HYSYS: phase split and phase properties",
           "milestone": 3, "target": "flash.pt",
           "input": {"model": {"eos": "PR", "kij": pairs, "waterAlpha": "PR1980_HYSYS"}, "components": comps,
                     "composition": [0.8, 0.15, 0.05, 0.0], "state": {"t": 233.15, "p": 3.0e6}, "hysysIdealGas": ig,
                     "costald": costald},
           "checks": checks})

    # Run 2 (D31, D45): the engine's database (literature constants, COSTALD Table 6, HYSYS-compatible basis)
    # through the stream-property layer (task M3-7); HYSYS's k_ij (R2) as case input. Reported, not blocking,
    # until the owner sets its tolerance.
    def r2(path, value, tol):
        return {"path": path, "expected": value, "tol": {"abs": tol}, "tier": "black-box", "blocking": False,
                "source": src, "tolReason": why + "; run 2 tolerance not set yet (D45)"}

    checks2 = [r2("fraction_v", 0.9458, 1e-4), r2("fraction_l", 0.0542, 1e-4),
               r2("y[0]", 0.8295, 1e-4), r2("y[1]", 0.1382, 1e-4), r2("y[2]", 0.0323, 1e-4),
               r2("x[0]", 0.2852, 1e-4), r2("x[1]", 0.3551, 1e-4), r2("x[2]", 0.3597, 1e-4),
               r2("molar_mass_v", 18.89, 0.01), r2("molar_mass_l", 31.11, 0.01),
               r2("molar_density_v", 1959.0, 1.0), r2("molar_density_l", 15150.0, 10.0),
               r2("density_v", 37.00, 0.01), r2("density_l", 471.3, 0.1),
               r2("h_v", -80870.0, 10.0), r2("h_l", -105000.0, 100.0), r2("s_v", 147.9, 0.1), r2("s_l", 104.6, 0.1),
               r2("cp_v", 48.03, 0.01), r2("cp_l", 86.63, 0.01),
               r2("mass_fraction_v", 0.9137, 1e-4), r2("volume_fraction_v", 0.9926, 1e-4),
               r2("stream.molar_mass", 19.55, 0.01), r2("stream.molar_density", 2056.0, 1.0),
               r2("stream.density", 40.20, 0.01), r2("stream.h", -82180.0, 10.0), r2("stream.s", 145.6, 0.1),
               r2("stream.cp", 50.12, 0.01)]
    write("V024-run2-database-stream.json",
          {"id": "V024", "part": "run 2",
           "title": "PR with the engine's database and HYSYS's k_ij, C1 / C2 / C3 0.80 / 0.15 / 0.05 (H2O at zero), "
                    "-40 C, 3000 kPa, stream properties against HYSYS",
           "milestone": 3, "target": "flash.stream",
           "input": {"model": {"eos": "PR", "kij": pairs},
                     "components": [{"name": ours[h]} for h in hnames],
                     "composition": [0.8, 0.15, 0.05, 0.0], "state": {"t": 233.15, "p": 3.0e6}},
           "checks": checks2})


def v029():
    """V029 (VALIDATION, task M3-4): dew temperatures at 2.0 MPa of V018's lean gas with traces of n-decane, PR,
    k_ij = 0; the reference script's dew_t (bisection with a converged incipient liquid at each T)."""
    names = ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane", "N-decane"]
    z0 = [0.01, 0.02, 0.88, 0.06, 0.03]
    rows = [(0.0, 219.984484, None, None), (1e-6, 236.025610, 0.38188688, 1.827e-6),
            (1e-5, 256.965470, 0.62283977, 6.539e-6), (1e-4, 286.102110, 0.77116497, 3.913e-5)]
    for dec, t, x10, liq in rows:
        z = [v * (1 - dec) for v in z0] + [dec]
        tag = "0" if dec == 0 else f"{dec:.0e}".replace("-0", "-")
        checks = [exact("t", t, 1e-4, reason="dew temperature as printed by the reference script (6 decimals)")]
        if x10 is not None:
            checks.append(exact("x[5]", x10, 1e-6, reason="first-drop n-decane as printed (8 decimals)"))
        write(f"V029-dew-decane-{tag}.json",
              {"id": "V029", "part": f"dew point, n-decane {dec:g}",
               "title": f"Lean gas of V018 with {dec:g} n-decane, PR, 2.0 MPa: dew temperature (flash at vapour fraction 1)",
               "milestone": 3, "target": "flash.p_vf",
               "input": {"model": {"eos": "PR", "kij": []}, "components": [comp(n) for n in names], "composition": z,
                         "state": {"t": 250.0, "p": 2.0e6}, "vf": 1.0},
               "checks": checks})
        if liq is not None:
            write(f"V029-below-dew-decane-{tag}.json",
                  {"id": "V029", "part": f"5 K below the dew point, n-decane {dec:g}",
                   "title": f"The same gas 5 K below its dew point: the PT flash returns the tiny liquid amount",
                   "milestone": 3, "target": "flash.pt",
                   "input": {"model": {"eos": "PR", "kij": []}, "components": [comp(n) for n in names],
                             "composition": z, "state": {"t": t - 5.0, "p": 2.0e6}},
                   "checks": [exact("n_phases", 2, 0.0, reason="a count"),
                              exact("liquid_fraction", liq, 0.01, rel=True,
                                    reason="1 % relative: the reference prints 4 figures")]})


def ident(path, value, tol, reason):
    return {"path": path, "expected": value, "tol": {"abs": tol}, "tier": "identity", "blocking": True,
            "source": "THERMO-DESIGN 8.5 (round trip of the engine's own PT and PH / PS flashes)", "tolReason": reason}


def v027_v028():
    """V027 (identity): PH and PS round trips at the PT-flash states listed, database constants and basis, PR.
    V028 (benchmark 05): the lean gas of V018 from 313.15 K, 7.0 MPa through a valve to 2.0 MPa."""
    fluids = [
        ("c1-c2-c3", ["Methane", "Ethane", "Propane"], [0.8, 0.15, 0.05], [],
         [(233.15, 3.0e6), (200.0, 1.0e6), (300.0, 7.0e6), (160.0, 3.0e6)]),
        ("c1-nc4", ["Methane", "N-butane"], [0.5, 0.5], [[0, 1, 0.0133]],
         [(310.93, 6.895e6), (300.0, 3.0e6), (420.0, 7.0e6), (260.0, 1.0e5)]),
        ("lean-gas", ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane"], [0.01, 0.02, 0.88, 0.06, 0.03], [],
         [(313.15, 7.0e6), (200.0, 3.0e6), (160.0, 1.0e6), (120.0, 1.0e5)]),
    ]
    for tag, names, z, kij, states in fluids:
        for target in ("flash.ph", "flash.ps"):
            for k, (t, p) in enumerate(states):
                write(f"V027-{target.split('.')[1]}-{tag}-{k}.json",
                      {"id": "V027", "part": f"{target}, {tag}, {t} K, {p:g} Pa",
                       "title": f"{target.split('.')[1].upper()} round trip: the PT flash's "
                                f"{'enthalpy' if target == 'flash.ph' else 'entropy'} at {t} K, {p:g} Pa back to "
                                f"the same state",
                       "milestone": 3, "target": target,
                       "input": {"model": {"eos": "PR", "kij": kij}, "components": [{"name": n} for n in names],
                                 "composition": z, "from": {"t": t, "p": p}, "p": p},
                       "checks": [ident("dt", 0.0, 1e-6, "V027: temperature back within 1e-6 K"),
                                  ident("dvf", 0.0, 1e-8, "V027: phase fractions back within 1e-8")]})
    names = ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane"]
    write("V028-jt-valve.json",
          {"id": "V028", "part": "PH flash of the valve outlet",
           "title": "Lean gas of V018, 313.15 K, 7.0 MPa, isenthalpic to 2.0 MPa (Flowstead benchmark 05), PR, k_ij = 0",
           "milestone": 3, "target": "flash.ph",
           "input": {"model": {"eos": "PR", "kij": []}, "components": [{"name": n} for n in names],
                     "composition": [0.01, 0.02, 0.88, 0.06, 0.03], "from": {"t": 313.15, "p": 7.0e6}, "p": 2.0e6},
           "checks": [ident("d_spec", 0.0, 1e-6, "V028: outlet molar enthalpy equals the inlet's within 1e-6 J/mol"),
                      accuracy("t", 290.1517, 3.0 / 290.1517, "GERG-2008 mixture model, CoolProp 8.0.0",
                               "3 K: PR over-predicts the Joule-Thomson coefficient of lean gas by about 10 % (V009)"),
                      {"path": "t", "expected": 288.0347, "tol": {"abs": 0.5}, "tier": "black-box", "blocking": False,
                       "source": "DWSIM-recorded benchmark 05 (engine 0.2.0, 2026-11-09)",
                       "tolReason": "different k_ij and ideal-gas Cp sources"}]})


def m35():
    """M3-5 (THERMO-DESIGN 10): V026's critical point (envelope against Heidemann-Khalil, 0.05 K and 0.5 kPa) and
    V040, the envelopes of the V018, V023 and V025 fluids end to end, and Heidemann-Khalil at the pure-component limit
    (the EOS reproduces its own Tc and Pc)."""
    def crit_checks(name):
        return [ident("complete", 1.0, 0.0, f"{name}: traced from 0.1 MPa through the critical point back to 0.1 MPa"),
                ident("n_critical", 1.0, 0.0, f"{name}: one critical point on the line"),
                ident("hk.n", 1.0, 0.0, f"{name}: Heidemann-Khalil finds one critical point at positive pressure"),
                ident("d_critical.t", 0.0, 0.05, "THERMO-DESIGN 10: envelope and Heidemann-Khalil within 0.05 K"),
                ident("d_critical.p", 0.0, 500.0, "THERMO-DESIGN 10: envelope and Heidemann-Khalil within 0.5 kPa"),
                ident("critical.heidemann_khalil", 1.0, 0.0, "D161: the critical point reported is Heidemann-Khalil's"),
                ident("d_crossing.t", 0.0, 0.05, "THERMO-DESIGN 10, D161: the traced crossing within 0.05 K of it"),
                ident("d_crossing.p", 0.0, 500.0, "THERMO-DESIGN 10, D161: the traced crossing within 0.5 kPa of it")]
    write("V026-critical-point.json",
          {"id": "V026", "part": "critical point by the envelope and by Heidemann-Khalil",
           "title": "Methane / n-butane 0.5 / 0.5, k_ij 0.0133, PR: the critical point two ways",
           "milestone": 3, "target": "flash.envelope",
           "input": {"model": {"eos": "PR", "kij": [[0, 1, 0.0133]]}, "components": [comp("Methane"), comp("N-butane")],
                     "composition": [0.5, 0.5]},
           "checks": crit_checks("C1/nC4")})
    for tag, names, z in [("v018-lean-gas", ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane"],
                           [0.01, 0.02, 0.88, 0.06, 0.03]),
                          ("v023-c1-c2-c3", ["Methane", "Ethane", "Propane"], [0.8, 0.15, 0.05])]:
        write(f"V040-envelope-{tag}.json",
              {"id": "V040", "part": f"envelope, {tag}",
               "title": f"Phase envelope of the {tag} fluid, PR, k_ij = 0: end to end, critical point two ways",
               "milestone": 3, "target": "flash.envelope",
               "input": {"model": {"eos": "PR", "kij": []}, "components": [comp(n) for n in names], "composition": z},
               "checks": crit_checks(tag)})
    for name in ["Propane", "Methane", "Carbon dioxide"]:
        tc, pc, _, _ = C[name]
        write(f"V040-heidemann-khalil-pure-{name.lower().replace(' ', '-')}.json",
              {"id": "V040", "part": f"Heidemann-Khalil, pure {name}",
               "title": f"Heidemann-Khalil for pure {name}: the EOS's own Tc and Pc",
               "milestone": 3, "target": "flash.envelope",
               "input": {"model": {"eos": "PR", "kij": []}, "components": [comp(name)], "composition": [1.0]},
               "checks": [exact("hk.t", tc, 1e-12, rel=True, reason="a pure cubic's critical point is its Tc (exact)"),
                          exact("hk.p", pc, 1e-10, rel=True, reason="a pure cubic's critical point is its Pc (exact)")]})


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    saturation()
    flashes()
    v024()
    v029()
    v027_v028()
    m35()
