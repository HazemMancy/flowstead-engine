#!/usr/bin/env python3
"""Validation case files for milestone 4 (task M4-0 step 1, D90): V042, the water content of methane, ethane, propane
and n-butane in equilibrium with liquid water.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Input: validation/literature/water-content/water_content_data.csv (owner's transcription of Olds 1942, Reamer 1943,
Kobayashi and Katz 1953, Reamer 1952; the excluded row left out). Checks against the owner session's own fit
(digest 2026-11-16 v2, WATER-KIJ-NOTES.md: an independent implementation, Python, CoolProp constants): the k_ij
within 0.003 (the owner's ruling), the AAD of y_water within 0.01 and its bias within 0.05 percentage points (the
notes print two decimals; the bias moves with the rounding of k). Every point must give two phases.

V030 (task M4-1): the three-phase separator of benchmark 04.

V047, V048 (task M4-3, D111): the water dew-T round trip over the V042 points; HYSYS R13 parts 1 and 2.

V044 (task M4-4; D97, D98): hydrate formation against Deaton and Frost 1946 and HYSYS R13 Part 3.

V050 (task M4-6, D125): IAPWS-IF97 against the verification tables of IAPWS R7-97(2012).

Run from the repository root: python3 -I validation/tools/make_cases_m4.py
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DATA = os.path.join(ROOT, "validation", "literature", "water-content", "water_content_data.csv")
OUT = os.path.join(ROOT, "validation", "cases", "m4")

# Owner session (WATER-KIJ-NOTES.md, "Engine alpha, fitted k" column): k, AAD %, bias %.
OWNER = {
    "methane": (0.4977, 2.56, -0.66, "Olds, Sage and Lacey 1942, Table II"),
    "ethane": (0.4888, 4.89, 0.14, "Reamer, Olds, Sage and Lacey 1943, Table II"),
    "propane": (0.5339, 5.20, 0.89, "Kobayashi and Katz 1953, Table V"),
    "n-butane": (0.5380, 8.87, 0.07, "Reamer, Sage and Lacey 1952, Table I"),
}
SOURCE = "owner session fit, digest 2026-11-16 v2 (water-kij/WATER-KIJ-NOTES.md, fit_kij.py)"


def check(path, expected, tol, tier, reason):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": tier, "blocking": True,
            "source": SOURCE, "tolReason": reason}


def main():
    rows = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if "excluded" not in r["note"]]
    os.makedirs(OUT, exist_ok=True)
    for system, (k, aad, bias, paper) in OWNER.items():
        pts = [[float(r["T_K"]), float(r["P_kPa"]) * 1e3, float(r["y_water"])] for r in rows if r["system"] == system]
        case = {
            "id": "V042",
            "part": system,
            "title": f"Water content of {system} in equilibrium with liquid water ({paper}): the engine's PR with the "
                     f"database k_ij, {len(pts)} points",
            "milestone": 4,
            "target": "flash.water_content",
            "input": {"system": system, "points": pts},
            "checks": [
                check("k_ij", k, 0.003, "accuracy", "owner's ruling: the engine's fit within 0.003 of the owner's"),
                check("aad", aad, 0.01, "accuracy", "the owner's notes print two decimals"),
                check("bias", bias, 0.05, "accuracy", "the owner's notes print two decimals, and shipping k to four "
                      "decimals moves the bias by up to 0.013 (n-butane: 0.5380 against the fitted 0.537951)"),
                {"path": "solved", "expected": float(len(pts)), "tol": {"abs": 0.0}, "tier": "identity",
                 "blocking": True, "source": "every point of the data gives two phases",
                 "tolReason": "a count"},
            ],
        }
        name = f"V042-water-content-{system}.json"
        with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as fh:
            json.dump(case, fh, indent=2)
            fh.write("\n")
        print(f"{name}: {len(pts)} points")


# V043 (D96): independent low-temperature water contents, not used in the fit (owner's digest 2026-11-16 v4,
# WATER-KIJ-NOTES.md, last section): set name -> (system, source in lowT_data.csv, row filter, owner AAD %, owner
# bias %). Chapoy 2003: only the rows near 1 MPa; the rows above 5 MPa are excluded (their enhancement factor
# y P / Psat is 0.52 to 0.99 at 283 to 298 K, where above 1 is expected: they look low; excluded, not proven wrong).
LOWT = os.path.join(ROOT, "validation", "literature", "water-content", "lowT_data.csv")
LOWT_SETS = {
    "mohammadi-2004-methane": ("methane", "Mohammadi 2004 Table 8", lambda p: True, 1.73, -1.12),
    "mohammadi-2004-ethane": ("ethane", "Mohammadi 2004 Table 9", lambda p: True, 3.73, -3.27),
    "chapoy-2003-methane-1mpa": ("methane", "Chapoy 2003 Table 4", lambda p: p < 5.0, None, -4.4),
}
LOWT_SOURCE = "owner session, digest 2026-11-16 v4 (water-kij/WATER-KIJ-NOTES.md, lowT_check.py)"


def lowt():
    rows = list(csv.DictReader(open(LOWT, encoding="utf-8")))
    for part, (system, source, keep, aad, bias) in LOWT_SETS.items():
        pts = [[float(r["T_K"]), float(r["P_MPa"]) * 1e6, float(r["y_water"])]
               for r in rows if r["source"] == source and keep(float(r["P_MPa"]))]
        checks = [{"path": "solved", "expected": float(len(pts)), "tol": {"abs": 0.0}, "tier": "identity",
                   "blocking": True, "source": "every point gives two phases", "tolReason": "a count"}]
        if aad is not None:
            checks.append({"path": "aad", "expected": aad, "tol": {"abs": 0.01}, "tier": "accuracy", "blocking": True,
                           "source": LOWT_SOURCE, "tolReason": "the owner's notes print two decimals"})
        checks.append({"path": "bias", "expected": bias, "tol": {"abs": 0.01 if aad is not None else 0.05},
                       "tier": "accuracy", "blocking": True, "source": LOWT_SOURCE,
                       "tolReason": "the owner's notes print two decimals" if aad is not None
                       else "the owner's notes print one decimal (-4.4 % mean)"})
        case = {"id": "V043", "part": part,
                "title": f"Water content of {system} at low temperature, {source} ({len(pts)} points, not used in the "
                         f"k_ij fit): the engine's PR with the database k_ij",
                "milestone": 4, "target": "flash.water_content", "input": {"system": system, "points": pts},
                "checks": checks}
        name = f"V043-water-content-{part}.json"
        with open(os.path.join(OUT, name), "w", encoding="utf-8", newline=chr(10)) as fh:
            json.dump(case, fh, indent=2)
            fh.write(chr(10))
        print(f"{name}: {len(pts)} points")


# V030 (task M4-1; VALIDATION V030, Flowstead benchmark 04): the three-phase separator. PR with the database constants
# and k_ij (hydrocarbon pairs from the database, water pairs D90: methane 0.4977, propane 0.5339, n-hexane 0.5).
V030_KIJ = [[0, 1, 0.006901728108873351], [0, 2, 0.023757239200022373], [1, 2, 0.005214190873300106],
            [0, 3, 0.4977], [1, 3, 0.5339], [2, 3, 0.5]]


def v030():
    def c(path, expected, tol, tier, blocking, source, reason):
        return {"path": path, "expected": expected, "tol": tol, "tier": tier, "blocking": blocking,
                "source": source, "tolReason": reason}
    design = "VALIDATION V030 (identity)"
    case = {
        "id": "V030", "part": "PR, database k_ij",
        "title": "Three-phase separator: methane 0.5, propane 0.1, n-hexane 0.2, water 0.2 at 313.15 K, 2.0 MPa, PR "
                 "with the database constants and k_ij (D90 water pairs)",
        "milestone": 4, "target": "flash.pt",
        "input": {
            "model": {"eos": "PR", "kij": V030_KIJ},
            "components": [{"name": n} for n in ["Methane", "Propane", "N-hexane", "Water"]],
            "composition": [0.5, 0.1, 0.2, 0.2],
            "state": {"t": 313.15, "p": 2.0e6},
        },
        "checks": [
            c("n_phases", 3, {"abs": 0.0}, "identity", True, design, "a count"),
            c("balance", 0.0, {"abs": 1e-10}, "identity", True, design, "component balance on every compound"),
            c("fugacity_residual", 0.0, {"abs": 1e-9}, "identity", True, design,
              "equal fugacities of every compound in the three phases"),
            c("aqueous_water", 0.9975, {"abs": 0.0025}, "identity", True, design,
              "the aqueous phase is at least 99.5 mol % water"),
            c("y_water", 0.00369, {"rel": 0.10}, "accuracy", True,
              "hand calculation: Raoult with P_sat,w(313.15 K) = 7384.9 Pa (IAPWS-95) over 2.0 MPa",
              "ideal estimate; the EOS value depends on the water-hydrocarbon k_ij"),
            c("beta", 0.55824, {"abs": 0.01}, "black-box", False, "DWSIM-recorded vapour fraction (benchmark 04)",
              "black-box, not blocking (VALIDATION V030)"),
        ],
    }
    name = "V030-three-phase-separator.json"
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline=chr(10)) as fh:
        json.dump(case, fh, indent=2)
        fh.write(chr(10))
    print(name)


# V047 (task M4-3, D111; D95 validation): the V042 dew-T round trip. Identity: the dew T at the flash's own saturated
# water fraction returns T within 1e-6 K (the dew solver's tolerance is 1e-9 K, the flash's 1e-10 in ln f). The dew T
# at the measured water fraction against the measured T (t_aad, t_bias, t_worst) is printed, not checked: the
# points are the k_ij fit's own, so it is consistency, not validation (owner's ruling D112: printed only until M4-7).
def v047():
    rows = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if "excluded" not in r["note"]]
    design = "THERMO-DESIGN 9 (water dew point, validation), D95, D111"
    for system, (_, _, _, paper) in OWNER.items():
        pts = [[float(r["T_K"]), float(r["P_kPa"]) * 1e3, float(r["y_water"])] for r in rows if r["system"] == system]
        n = float(len(pts))
        case = {
            "id": "V047", "part": system,
            "title": f"Water dew-T round trip over V042's {system} points ({paper}, {len(pts)} points): the dew T at the "
                     f"flash's saturated water fraction returns T",
            "milestone": 4, "target": "flash.water_dew_round_trip",
            "input": {"system": system, "points": pts},
            "checks": [
                {"path": "identity_solved", "expected": n, "tol": {"abs": 0.0}, "tier": "identity", "blocking": True,
                 "source": design, "tolReason": "a count: every point has a flash water fraction and a dew T"},
                {"path": "identity_max", "expected": 0.0, "tol": {"abs": 1e-6}, "tier": "identity", "blocking": True,
                 "source": design, "tolReason": "dew T solved to 1e-9 K from a flash converged to 1e-10 in ln f"},
                {"path": "solved", "expected": n, "tol": {"abs": 0.0}, "tier": "identity", "blocking": True,
                 "source": design, "tolReason": "a count: every measured water fraction has a dew T"},
            ],
        }
        name = f"V047-water-dew-round-trip-{system}.json"
        with open(os.path.join(OUT, name), "w", encoding="utf-8", newline=chr(10)) as fh:
            json.dump(case, fh, indent=2)
            fh.write(chr(10))
        print(f"{name}: {len(pts)} points")


# V048 (task M4-3, D111; D102: R13 used from M4-3): HYSYS R13 parts 1 and 2, gases a and s; a test reference only
# (D25). Owner's ruling D112: gas a blocking, dew T within 1 K and water content within 3 %; gas s report-only until
# M4-7 (the CO2 / H2S k_ij), with placeholder tolerances. Gas v is not a case: HYSYS reported its hydrocarbon dew
# point there, not a water dew point (D102).
R13 = os.path.join(ROOT, "validation", "hysys", "2026-11-16-R12-R13", "raw", "R12-R13-readout.csv")
R13_NAMES = {"N2": "Nitrogen", "CO2": "Carbon dioxide", "H2S": "Hydrogen sulfide", "C1": "Methane", "C2": "Ethane",
             "C3": "Propane", "nC6": "N-hexane", "H2O": "Water"}
R13_DRY = {"a": {"N2": 0.01, "CO2": 0.02, "C1": 0.88, "C2": 0.06, "C3": 0.03},
           "s": {"N2": 0.01, "CO2": 0.10, "H2S": 0.05, "C1": 0.762062, "C2": 0.051959, "C3": 0.025979}}
R13_SOURCE = "HYSYS V15, owner, R13 (validation/hysys/2026-11-16-R12-R13, D102)"
R13_RULE = {"a": (True, 1.0, 0.03, "owner's ruling D112: gas a blocking, dew T within 1 K, content within 3 %"),
            "s": (False, 0.01, 0.001, "owner's ruling D112: gas s report-only until M4-7 (CO2 / H2S k_ij); "
                                      "placeholder tolerance")}


def v048():
    rows = list(csv.DictReader(open(R13, encoding="utf-8")))
    for gas in ("a", "s"):
        blocking, tol_t, tol_y, reason = R13_RULE[gas]
        keys = list(R13_DRY[gas]) + ["H2O"]
        comps = [R13_NAMES[k] for k in keys]
        # Part 1: wet compositions as HYSYS was given them (the CSV's composition column).
        pts, checks = [], []
        for r in rows:
            if r["part"] != "R13-1" or r["gas"] != gas or r["read_this"] != "water dew temperature":
                continue
            f = r["composition_mole_fractions"].split()
            comp = {f[i]: float(f[i + 1]) for i in range(0, len(f), 2)}
            pts.append({"z": [comp[k] for k in keys], "p": float(r["P_kPa_given"]) * 1e3})
            checks.append({"path": f"t_dew[{len(pts) - 1}]", "expected": float(r["value_8_sig_figs"]) + 273.15,
                           "tol": {"abs": tol_t}, "tier": "black-box", "blocking": blocking,
                           "source": f"{R13_SOURCE}, {r['case']}", "tolReason": reason})
        case = {"id": "V048", "part": f"part 1, gas {gas}",
                "title": f"Water dew T of R13 gas {gas} at 100, 300, 1000 ppm and 1 to 10 MPa against HYSYS: PR with the "
                         f"database k_ij, rigorous (W1)",
                "milestone": 4, "target": "flash.water_dew_t",
                "input": {"components": comps, "points": pts}, "checks": checks}
        write(f"V048-hysys-water-dew-t-gas-{gas}.json", case)
        # Part 2: saturated water fraction of the dry gas.
        pts, checks = [], []
        for r in rows:
            if r["part"] != "R13-2" or r["gas"] != gas or r["read_this"] != "water mole fraction":
                continue
            pts.append([float(r["T_C_given"]) + 273.15, float(r["P_kPa_given"]) * 1e3])
            checks.append({"path": f"y[{len(pts) - 1}]", "expected": float(r["value_8_sig_figs"]), "tol": {"rel": tol_y},
                           "tier": "black-box", "blocking": blocking, "source": f"{R13_SOURCE}, {r['case']}",
                           "tolReason": reason})
        case = {"id": "V048", "part": f"part 2, gas {gas}",
                "title": f"Saturated water mole fraction of R13 gas {gas} at 10, 25, 40 C and 1 to 10 MPa against HYSYS: "
                         f"PR with the database k_ij, rigorous (W1)",
                "milestone": 4, "target": "flash.water_content_sat",
                "input": {"components": comps, "dry": [R13_DRY[gas][k] for k in keys[:-1]] + [0.0], "points": pts},
                "checks": checks}
        write(f"V048-hysys-water-content-gas-{gas}.json", case)


# V049 (R15, D119): HYSYS's water content of its saturated gas (mixer + separator, validation/hysys/2026-11-18-R15). A
# test reference only (D25). Part 1: the engine's units from HYSYS's own y and water molar mass 18.0151 (blocking,
# 1e-4 relative). Parts 2 and 3: the engine's saturated y of dry gas a / s at HYSYS's T and P, rigorous and free
# water, report-only (gas a against V048's 3 %, gas s until M4-7). HYSYS's dry gas is R13's (D102).
R15_SOURCE = "HYSYS V15, owner, R15 (validation/hysys/2026-11-18-R15, D119)"
R15_MW = 18.0151
# state: (gas, T C, P kPa, y_H2O, WC mg/STD_m3, lb/MMSCF or None)
R15_GAS = [("a", 22.3810000, 1000.0, 2.77732946e-3, 2116.09485, 131.855478),
           ("a", 24.5587335, 7000.0, 5.97619560e-4, 455.336571, 28.3723678),
           ("s", 22.3517764, 1000.0, 2.81942549e-3, 2148.16854, 133.854014),
           ("s", 24.5273838, 7000.0, 6.82853556e-4, 520.277812, 32.4189059)]
R15_NM3 = [2232.25972, 480.332668, 2266.09411, 548.838915]  # HYSYS's mg/Nm3 tooltip, the 4 gas states only
R15_AQ = [(0.999902291, 761842.670), (0.999529056, 761558.295), (0.998776535, 760984.936), (0.994421296, 757666.606)]


def v049():
    ys = [g[3] for g in R15_GAS] + [a[0] for a in R15_AQ]
    checks = []
    tol = {"rel": 1e-4}
    why = "owner's task R15: the engine's units within 1e-4 relative of HYSYS's (actual 1.7e-5 mg, 6e-5 lb)"
    for i, g in enumerate(R15_GAS):
        checks.append({"path": f"mg_per_sm3[{i}]", "expected": g[4], "tol": tol, "tier": "black-box", "blocking": True,
                       "source": f"{R15_SOURCE}, SatGas state {i + 1}", "tolReason": why})
        checks.append({"path": f"lb_per_mmscf[{i}]", "expected": g[5], "tol": tol, "tier": "black-box",
                       "blocking": True, "source": f"{R15_SOURCE}, SatGas state {i + 1}", "tolReason": why})
    for i, a in enumerate(R15_AQ):
        checks.append({"path": f"mg_per_sm3[{4 + i}]", "expected": a[1], "tol": tol, "tier": "black-box",
                       "blocking": True, "source": f"{R15_SOURCE}, aqueous phase state {i + 1}", "tolReason": why})
    write("V049-hysys-water-content-units.json",
          {"id": "V049", "part": "part 1, units",
           "title": "Engine mg/Sm3 and lb/MMscf from HYSYS R15's own water mole fractions (wet-gas basis, water 18.0151) "
                    "against HYSYS's water content",
           "milestone": 4, "target": "flash.water_content_units", "input": {"mw": R15_MW, "y": ys}, "checks": checks})
    write("V049-hysys-water-content-nm3.json",
          {"id": "V049", "part": "part 4, mg/Nm3",
           "title": "Engine mg/Nm3 (normal conditions, 0 C and 101.325 kPa, DIN 1343) from HYSYS R15's own water mole "
                    "fractions (wet-gas basis, water 18.0151) against HYSYS's mg/Nm3 (4 gas states)",
           "milestone": 4, "target": "flash.water_content_nm3",
           "input": {"mw": R15_MW, "y": [g[3] for g in R15_GAS]},
           "checks": [{"path": f"mg_per_nm3[{i}]", "expected": v, "tol": {"rel": 1e-4}, "tier": "black-box",
                       "blocking": True, "source": f"{R15_SOURCE}, SatGas state {i + 1}, mg/Nm3 tooltip",
                       "tolReason": "owner's ruling D121: within 1e-4 relative of HYSYS (actual about 1.3e-6)"}
                      for i, v in enumerate(R15_NM3)]})
    why = "report-only (owner's task R15): V048's 3 % for gas a; gas s until M4-7 (CO2 / H2S k_ij)"
    for gas in ("a", "s"):
        keys = list(R13_DRY[gas]) + ["H2O"]
        pts = [g for g in R15_GAS if g[0] == gas]
        for mode in ("rigorous", "free_water"):
            case = {"id": "V049", "part": f"part 2, gas {gas}, {mode}",
                    "title": f"Saturated water mole fraction of R13 gas {gas} at HYSYS R15's T and P (mixer + separator "
                             f"vapour) against HYSYS: PR with the database k_ij, {mode}",
                    "milestone": 4, "target": "flash.water_content_sat",
                    "input": {"components": [R13_NAMES[k] for k in keys], "waterHandling": mode,
                              "dry": [R13_DRY[gas][k] for k in keys[:-1]] + [0.0],
                              "points": [[g[1] + 273.15, g[2] * 1e3] for g in pts]},
                    "checks": [{"path": f"y[{i}]", "expected": g[3], "tol": {"rel": 0.03}, "tier": "black-box",
                                "blocking": False, "source": f"{R15_SOURCE}, SatGas {g[1]} C {g[2]:g} kPa",
                                "tolReason": why} for i, g in enumerate(pts)]}
            write(f"V049-hysys-water-content-r15-gas-{gas}-{mode.replace('_', '-')}.json", case)


# V044 (task M4-4; THERMO-DESIGN 9 "Hydrate design", D97, D98). Deaton and Frost 1946 (the owner's transcription,
# validation/literature/hydrate/deaton_frost_1946.csv). Blocking (D98, fixed before any engine run): the hydrate-pressure
# AAD of methane, ethane and propane, liquid-water and ice branches, each within 2.0 percentage points of the owner
# session's [MSR88] result (HYDRATE-NOTES.md, munck_check.py). Methane and propane pure, as in the session; ethane at its
# Table 1 composition, against the session's method rerun at that composition (owner's ruling, D122:
# validation/reference/hydrate_ethane_reference.py, SRK; the D98 tolerance stays). Free-water mode for the pure gases
# (the session neglected hydrocarbon solubility, ln a_w = 0), CO2 rigorous; the mode is named in each point (D122). The 4 Table 5 propane
# rows above 32 F (second, unanalysed cylinder) are reported apart. CO2 and the methane binaries are reported, not judged.
# A consistency check, not independent validation: [MSR88] fitted data that include Deaton and Frost.
DF = os.path.join(ROOT, "validation", "literature", "hydrate", "deaton_frost_1946.csv")
DF_SOURCE = "owner session, digest 2026-11-16 v5 (hydrate/HYDRATE-NOTES.md, munck_check.py), D98"
DF_SOURCE_ETHANE = ("the owner session's method rerun at 97.1 % ethane, SRK (validation/reference/"
                    "hydrate_ethane_reference.py; owner's ruling D122)")
DF_REASON = ("D98: within 2.0 percentage points of the owner session's [MSR88] AAD (the gas-fugacity-model effect), "
             "fixed before any engine run")
# system -> (components, dry, owner AAD % liquid, ice)
DF_PURE = {
    "methane": (["Methane", "Water"], [1.0, 0.0], 2.3, 3.7),
    "ethane": (["Methane", "Ethane", "Propane", "Water"], [0.008, 0.971, 0.021, 0.0], 4.29, 5.25),
    "propane": (["Propane", "Water"], [1.0, 0.0], 1.3, 5.0),
}
DF_BINARY = {"methane-ethane": "Ethane", "methane-propane": "Propane", "methane-isobutane": "Isobutane",
             "methane-n-butane": "N-butane"}
IDENT = "THERMO-DESIGN 9 (hydrate design, validation), D97, D98"


def df_point(r, mode, dry=None):
    t = float(r["T_K"])
    # The data's water label agrees with the engine's reference (ice below 273.15 K).
    assert (r["water"] == "ice") == (t < 273.15), r
    pt = {"t": t, "p": float(r["P_kPa"]) * 1e3, "waterHandling": mode}
    if dry is not None:
        pt["dry"] = dry
    return pt


def identity_checks(n):
    return [{"path": "solved", "expected": float(n), "tol": {"abs": 0.0}, "tier": "identity", "blocking": True,
             "source": IDENT, "tolReason": "a count: every point has a formation pressure"},
            {"path": "residual_max", "expected": 0.0, "tol": {"abs": 1e-9}, "tier": "identity", "blocking": True,
             "source": IDENT, "tolReason": "THERMO-DESIGN 9: mu_w^beta = mu_w^H at every result, 1e-9 in RT"}]


def v044():
    rows = list(csv.DictReader(open(DF, encoding="utf-8")))
    for system, (comps, dry, aad_l, aad_i) in DF_PURE.items():
        sel = [r for r in rows if r["system"] == system]
        main = [r for r in sel if not ("second propane" in r["note"] and r["water"] == "liquid")]
        pts = [df_point(r, "free_water") for r in main]
        checks = identity_checks(len(pts))
        src = DF_SOURCE_ETHANE if system == "ethane" else DF_SOURCE
        for ref, aad in (("liquid", aad_l), ("ice", aad_i)):
            checks.append({"path": f"aad_{ref}", "expected": aad, "tol": {"abs": 2.0}, "tier": "accuracy",
                           "blocking": True, "source": src, "tolReason": DF_REASON})
        write(f"V044-hydrate-deaton-frost-{system}.json",
              {"id": "V044", "part": f"Deaton and Frost, {system}",
               "title": f"Hydrate formation pressure of {system} against Deaton and Frost 1946 (Tables 2 and 5, "
                        f"{len(pts)} points): [MSR88] with PR fugacities, free water",
               "milestone": 4, "target": "flash.hydrate_p",
               "input": {"components": comps, "dry": dry, "points": pts},
               "checks": checks})
        flagged = [r for r in sel if r not in main]
        if flagged:
            pts = [df_point(r, "free_water") for r in flagged]
            write(f"V044-hydrate-deaton-frost-{system}-flagged.json",
                  {"id": "V044", "part": f"Deaton and Frost, {system}, flagged rows",
                   "title": f"Hydrate formation pressure of {system}: the {len(pts)} Table 5 rows above 32 F (second, "
                            "unanalysed cylinder, flagged; reported, not judged)",
                   "milestone": 4, "target": "flash.hydrate_p",
                   "input": {"components": comps, "dry": dry, "points": pts},
                   "checks": identity_checks(len(pts))})
    sel = [r for r in rows if r["system"] == "carbon dioxide"]
    write("V044-hydrate-deaton-frost-carbon-dioxide.json",
          {"id": "V044", "part": "Deaton and Frost, carbon dioxide",
           "title": f"Hydrate formation pressure of carbon dioxide against Deaton and Frost 1946 (Table 2, {len(sel)} "
                    "points): reported, not judged (D98); rigorous, CO2 dissolves",
           "milestone": 4, "target": "flash.hydrate_p",
           "input": {"components": ["Carbon dioxide", "Water"], "dry": [1.0, 0.0],
                     "points": [df_point(r, "rigorous") for r in sel]},
           "checks": identity_checks(len(sel))})
    for system, other in DF_BINARY.items():
        sel = [r for r in rows if r["system"] == system]
        pts = []
        for r in sel:
            x = float(r["composition"].split("%")[0].split()[-1]) / 100.0
            pts.append(df_point(r, "free_water", [1.0 - x, x, 0.0]))
        write(f"V044-hydrate-deaton-frost-{system}.json",
              {"id": "V044", "part": f"Deaton and Frost, {system}",
               "title": f"Hydrate formation pressure of {system} against Deaton and Frost 1946 (Table 2, {len(pts)} "
                        "points): reported, not judged (D98); free water",
               "milestone": 4, "target": "flash.hydrate_p",
               "input": {"components": ["Methane", other, "Water"], "points": pts},
               "checks": identity_checks(len(pts))})
    write("V044-hydrate-branch-identity.json",
          {"id": "V044", "part": "branch identity",
           "title": "[MSR88] liquid and ice references at 0 C differ by the volume term alone (D98: dmu0(ice) = "
                    "dmu0(liq)); the footnote's dmu0(ice) = 0 fails it",
           "milestone": 4, "target": "flash.hydrate_branch",
           "input": {"p": [0.0, 1e6, 3e6, 1e7, 3e7]},
           "checks": [{"path": "step_max", "expected": 0.0, "tol": {"abs": 1e-12}, "tier": "identity",
                       "blocking": True, "source": IDENT, "tolReason": "rounding of the reference terms (order 1)"}]})
    # R13 Part 3: HYSYS's hydrate formation T (Ng-Robinson, "Type II"). Report-only with no tolerance (owner's ruling,
    # D122): engine - HYSYS in K per point (`dt[i]`, printed); only HYSYS's structure is checked, report-only.
    r13 = list(csv.DictReader(open(R13, encoding="utf-8")))
    for gas in ("a", "s"):
        keys = list(R13_DRY[gas]) + ["H2O"]
        pts, checks = [], []
        for r in r13:
            if r["part"] != "R13-3" or r["gas"] != gas:
                continue
            if r["read_this"] == "hydrate formation temperature":
                pts.append([float(r["P_kPa_given"]) * 1e3, float(r["value_8_sig_figs"]) + 273.15])
            elif r["read_this"] == "hydrate type (sI or sII)":
                assert r["value_8_sig_figs"] == "Type II", r
                checks.append({"path": f"structure[{len(pts) - 1}]", "expected": 2.0, "tol": {"abs": 0.0},
                               "tier": "black-box", "blocking": False, "source": f"{R13_SOURCE}, {r['case']}",
                               "tolReason": "report-only (D25, D122): HYSYS reports Type II"})
        write(f"V044-hysys-r13-hydrate-gas-{gas}.json",
              {"id": "V044", "part": f"R13 part 3, gas {gas}",
               "title": f"Hydrate formation T of R13 gas {gas} (water-saturated) at 1, 3, 7, 10 MPa against HYSYS: "
                        "[MSR88] with PR, rigorous; dt = engine - HYSYS (K), report-only, no tolerance (D122); HYSYS "
                        "uses Ng-Robinson, the engine [MSR88]",
               "milestone": 4, "target": "flash.hydrate_t",
               "input": {"components": [R13_NAMES[k] for k in keys], "waterHandling": "rigorous",
                         "dry": [R13_DRY[gas][k] for k in keys[:-1]] + [0.0], "points": pts},
               "checks": checks})

# V044 natural gases (D123 step 2, D124): Deaton and Frost 1946 gases A to L (validation/literature/hydrate/
# deaton_frost_1946_natural_gases.csv, transcribed from the owner's screenshots and spot-checked by the owner). Engine
# formation T at each measured P against the measured T, rigorous. "Butane and heavier" as n-butane, re-run as
# isobutane (sensitivity, owner's ruling D123). Gas L as ruled (butane and heavier 1.8, no propane) and as the column
# alignment reads (propane 1.8), both report-only (D124). No accuracy check until the owner sets a tolerance: identity
# checks only; dt per point and per gas printed.
DFN = os.path.join(ROOT, "validation", "literature", "hydrate", "deaton_frost_1946_natural_gases.csv")
DFN_KEYS = {"N2": "Nitrogen", "CO2": "Carbon dioxide", "H2S": "Hydrogen sulfide", "CH4": "Methane", "C2H6": "Ethane",
            "C3H8": "Propane"}


def v044_natural():
    rows = list(csv.DictReader(open(DFN, encoding="utf-8")))

    def analysis(r, l_alt=False):
        a = {k: float(v) for k, v in (x.rsplit(" ", 1) for x in r["composition"].split(", "))}
        if l_alt:
            assert a.get("C4+") == 1.8 and "C3H8" not in a, a
            a["C3H8"], a["C4+"] = a.pop("C4+"), 0.0
        return a

    for c4 in ("N-butane", "Isobutane"):
        comps = list(DFN_KEYS.values()) + [c4, "Water"]
        keys = list(DFN_KEYS) + ["C4+"]
        for label, sel, alt in (("gases A to K", [r for r in rows if r["system"] != "natural gas L"], False),
                                ("gas L, butane and heavier 1.8", [r for r in rows if r["system"] == "natural gas L"],
                                 False),
                                ("gas L, propane 1.8 (alignment reading)",
                                 [r for r in rows if r["system"] == "natural gas L"], True)):
            if alt and c4 == "Isobutane":
                continue  # no butane and heavier in this reading
            pts = []
            for r in sel:
                a = analysis(r, alt)
                tot = sum(a.values())
                pts.append({"group": r["system"].split()[-1], "p": float(r["P_kPa"]) * 1e3, "t": float(r["T_K"]),
                            "dry": [a.get(k, 0.0) / tot for k in keys] + [0.0], "waterHandling": "rigorous"})
            slug = label.split(",")[0].replace(" ", "-").lower() + ("-propane" if alt else "")
            lump = "" if alt else f"; butane and heavier as {c4.lower()}"
            # D127's 22 checks moved to the R16 case (V044-hysys-r16-natural-gases-a-to-k-n-butane.json, D136), where
            # the judged point set is computed with HYSYS's gap.
            tol_checks = []
            name = f"natural-{slug}-reading" if alt else f"natural-{slug}-{c4.lower()}"
            write(f"V044-hydrate-deaton-frost-{name}.json",
                  {"id": "V044", "part": f"Deaton and Frost natural {label}{lump}",
                   "title": f"Hydrate formation T of Deaton and Frost 1946 natural {label} (Tables 1 and 2, {len(pts)} "
                            f"points){lump}: [MSR88] with PR, rigorous; dt = engine - measured (K), report-only until "
                            "the owner sets a tolerance (D124)",
                   "milestone": 4, "target": "flash.hydrate_t_data",
                   "input": {"components": comps, "points": pts},
                   "checks": identity_checks(len(pts)) + tol_checks})

# V044 R16 (D136): HYSYS's hydrate formation T (Ng & Robinson, "Assume Free Water"; validation/hysys/2026-11-20-R16)
# at the measured Deaton and Frost points, beside the engine's: per point dt (engine - measured), dt_hysys (HYSYS -
# measured) and gap (engine - HYSYS), K. Report-only (D123, D25): no accuracy check. The engine runs as in D124
# (rigorous, PR with the database k_ij). HYSYS gave no T at 17 n-butane points ("Ice Forms First"): those points carry
# no `hysys` value. HYSYS's type is checked report-only (Type II, or Type I where it says so).
R16 = os.path.join(ROOT, "validation", "hysys", "2026-11-20-R16", "raw", "R16-readout.csv")
R16_SOURCE = "HYSYS V15, owner, R16 (validation/hysys/2026-11-20-R16, D136)"


def r16_rows():
    """case -> {"p": kPa, "t": K or None, "type": text, "part": ...}."""
    out = {}
    for r in csv.DictReader(open(R16, encoding="utf-8")):
        if not r["case"]:
            continue
        c = out.setdefault(r["case"], {"part": r["part"], "p": float(r["P_kPa_given"])})
        v = r["value_8_sig_figs"]
        if r["read_this"] == "hydrate formation temperature":
            c["t"] = None if v == "<empty>" else float(v) + 273.15
        elif r["read_this"] == "hydrate type (sI or sII)":
            c["type"] = v
        else:
            assert v == "Ng & Robinson", r
    return out


# Owner's rulings (D136): the "Ice Forms First" points stay judged against the data (ruling 1), with no HYSYS value
# and no gap (rulings 2, 3); at four of them the engine is below 0 C, and they stay judged (D136 ruling 4), F, G and I
# are known failures of D127's 1.0 K, and gas E has no judged point.
R16_SUBZERO = {("F", 765.32), ("G", 758.42), ("I", 792.9), ("J", 882.53)}
R16_SUBZERO_NOTE = "engine puts hydrate below the ice point where the data have liquid water (measured 0.56 C)"
R16_KNOWN_FAILURES = {"F", "G", "I"}
R16_NO_POINTS = {"E"}
D127_SOURCE = "Deaton and Frost 1946 Tables 1 and 2 (natural gases), D124"
D127_REASON = ("owner's ruling D127: 1.0 K ([MSR88] RMS 0.66 K over 489 points, p. 2665, plus the known sII warm bias up "
               "to 1.2 K, D123); expected 0 on the judged points: the D123 lumping rule (|isobutane - n-butane| <= "
               "|engine - HYSYS|), and every HYSYS ice-first point (D136)")


def d127_checks(groups):
    out = []
    for g in groups:
        for stat in ("aad", "bias"):
            c = {"path": f"dtj_{stat}[{g}]", "expected": 0.0, "tol": {"abs": 1.0}, "tier": "accuracy",
                 "blocking": True, "source": D127_SOURCE, "tolReason": D127_REASON}
            if g in R16_KNOWN_FAILURES:
                c["status"] = "known-failure"
                c["tolReason"] += ("; KNOWN FAILURE (owner's ruling D136): fails on its sub-zero ice-first point(s), "
                                   "no engine change")
            elif g in R16_NO_POINTS:
                c["status"], c["expected"] = "no-points", None
                c["tolReason"] += ("; NO JUDGED POINTS (owner's ruling D136): the lumping rule leaves none; not a "
                                   "pass")
            out.append(c)
    return out


def r16_case(name, part, title, comps, pts, hys, extra=None, alt=None):
    checks = identity_checks(len(pts)) + (extra or [])
    for i, h in enumerate(hys):
        if h["type"] in ("Type I", "Type II"):
            checks.append({"path": f"structure[{i}]", "expected": 1.0 if h["type"] == "Type I" else 2.0,
                           "tol": {"abs": 0.0}, "tier": "black-box", "blocking": False,
                           "source": f"{R16_SOURCE}, {h['case']}",
                           "tolReason": f"report-only (D25, D136): HYSYS reports {h['type']}"})
        else:
            assert h["type"] == "Ice Forms First" and h["t"] is None, h
    write(f"V044-hysys-r16-{name}.json",
          {"id": "V044", "part": f"R16, {part}",
           "title": f"Hydrate formation T of {title} ({len(pts)} points) against the data and HYSYS (R16): [MSR88] "
                    "with PR, rigorous; dt = engine - measured, dt_hysys = HYSYS - measured, gap = engine - HYSYS "
                    "(K); report-only (D123, D136); HYSYS uses Ng-Robinson, the engine [MSR88]",
           "milestone": 4, "target": "flash.hydrate_t_data",
           "input": dict({"components": comps}, **({"altComponents": alt} if alt else {}), points=pts),
           "checks": checks})


def v044_r16():
    hy = r16_rows()
    for k, v in hy.items():
        v["case"] = k
    # Part 1: methane-propane (Deaton and Frost 1946 Table 2 p. 15), each R16 pressure matched to its stored row.
    rows = [r for r in csv.DictReader(open(DF, encoding="utf-8")) if r["system"] == "methane-propane"]
    pts, hys = [], []
    for k, h in hy.items():
        if h["part"] != "R16-1":
            continue
        x = k.split("-")[3]
        m = [r for r in rows if float(r["P_kPa"]) == h["p"] and f"propane {x} %" in r["composition"]]
        # 799.79 kPa at 28.8 % is printed twice (identical rows): R16 asked it once.
        assert len(m) == 1 or (len(m) == 2 and m[0] == m[1]), (k, m)
        pts.append({"group": f"propane {x} %", "p": h["p"] * 1e3, "t": float(m[0]["T_K"]),
                    "dry": [1.0 - float(x) / 100.0, float(x) / 100.0, 0.0], "waterHandling": "rigorous",
                    "hysys": h["t"]})
        hys.append(h)
    assert len(pts) == 24
    r16_case("methane-propane", "part 1, methane-propane", "Deaton and Frost 1946 methane-propane",
             ["Methane", "Propane", "Water"], pts, hys)
    # Part 2: gases A to L, the D124 points and compositions, matched by gas and pressure.
    nat = list(csv.DictReader(open(DFN, encoding="utf-8")))
    keys = list(DFN_KEYS) + ["C4+"]
    tag = {"N-butane": "nC4", "Isobutane": "iC4"}
    for c4, label, gases, alt in (("N-butane", "gases A to K", "ABCDEFGHIJK", False),
                                  ("Isobutane", "gases A to K", "ABCDEFGHIJK", False),
                                  ("N-butane", "gas L", "L", False), ("Isobutane", "gas L", "L", False),
                                  ("N-butane", "gas L, propane 1.8 (alignment reading)", "L", True)):
        part = "R16-2-Lalt" if alt else f"R16-2-{tag[c4]}"
        judged = c4 == "N-butane" and gases == "ABCDEFGHIJK"
        pts, hys = [], []
        for r in nat:
            g = r["system"].split()[-1]
            if g not in gases:
                continue
            a = {k: float(v) for k, v in (x.rsplit(" ", 1) for x in r["composition"].split(", "))}
            if alt:
                a["C3H8"], a["C4+"] = a.pop("C4+"), 0.0
            tot = sum(a.values())
            m = [h for h in hy.values() if h["part"] == part and h["case"].split("-")[2] == g
                 and h["p"] == float(r["P_kPa"])]
            assert len(m) == 1, (r, m)
            pt = {"group": g, "p": float(r["P_kPa"]) * 1e3, "t": float(r["T_K"]),
                  "dry": [a.get(k, 0.0) / tot for k in keys] + [0.0], "waterHandling": "rigorous",
                  "hysys": m[0]["t"]}
            if m[0]["t"] is None:
                pt["note"] = "HYSYS: Ice Forms First (no value); no gap (HYSYS ice-first)"
                if (g, float(r["P_kPa"])) in R16_SUBZERO:
                    pt["note"] += "; " + R16_SUBZERO_NOTE
            if judged:
                pt["altDry"] = pt["dry"]
            pts.append(pt)
            hys.append(m[0])
        lump = "" if alt else f"; butane and heavier as {c4.lower()}"
        slug = label.split(",")[0].replace(" ", "-").lower() + ("-propane-reading" if alt else f"-{c4.lower()}")
        comps = list(DFN_KEYS.values()) + [c4, "Water"]
        if judged:
            assert sum(1 for p in pts if p["hysys"] is None) == 14
            assert sum(1 for p in pts if "below the ice point" in p.get("note", "")) == 4
        r16_case(f"natural-{slug}", f"Deaton and Frost natural {label}{lump}" + ("; D127's checks" if judged else ""),
                 f"Deaton and Frost 1946 natural {label}{lump}", comps, pts, hys,
                 d127_checks("ABCDEFGHIJK") if judged else None,
                 list(DFN_KEYS.values()) + ["Isobutane", "Water"] if judged else None)
    ice = sum(1 for h in hy.values() if h["part"] == "R16-2-nC4" and h["t"] is None)
    assert ice == 17, ice  # nC4: 80 of 97 with a value
    n = sum(1 for h in hy.values() if h["part"].startswith("R16-2"))
    assert n == 97 * 2 + 9, n


# V050 (task M4-6, D125). IAPWS R7-97(2012) (validation/literature/iapws-if97/IF97-Rev.pdf): the verification values of
# Tables 5, 7, 9, 15, 18, 24 and 29 and of the B23 and B2bc lines as printed, (mantissa, exponent) in the release's
# units (MPa, kJ/kg, kJ/(kg K), m3/kg, m/s). Each is met to the printed digits: half a unit of the last printed digit.
IF97_PROPS = (("v", 1.0), ("h", 1e3), ("u", 1e3), ("s", 1e3), ("cp", 1e3), ("w", 1.0))
IF97_BASIC = {
    # equation: (table, [(T K, p MPa, [(m, e) of v, h, u, s, cp, w])])
    "region1": (5, [
        (300.0, 3.0, [("0.100215168", -2), ("0.115331273", 3), ("0.112324818", 3), ("0.392294792", 0),
                      ("0.417301218", 1), ("0.150773921", 4)]),
        (300.0, 80.0, [("0.971180894", -3), ("0.184142828", 3), ("0.106448356", 3), ("0.368563852", 0),
                       ("0.401008987", 1), ("0.163469054", 4)]),
        (500.0, 3.0, [("0.120241800", -2), ("0.975542239", 3), ("0.971934985", 3), ("0.258041912", 1),
                      ("0.465580682", 1), ("0.124071337", 4)])]),
    "region2": (15, [
        (300.0, 0.0035, [("0.394913866", 2), ("0.254991145", 4), ("0.241169160", 4), ("0.852238967", 1),
                         ("0.191300162", 1), ("0.427920172", 3)]),
        (700.0, 0.0035, [("0.923015898", 2), ("0.333568375", 4), ("0.301262819", 4), ("0.101749996", 2),
                         ("0.208141274", 1), ("0.644289068", 3)]),
        (700.0, 30.0, [("0.542946619", -2), ("0.263149474", 4), ("0.246861076", 4), ("0.517540298", 1),
                       ("0.103505092", 2), ("0.480386523", 3)])]),
    "metastable": (18, [
        (450.0, 1.0, [("0.192516540", 0), ("0.276881115", 4), ("0.257629461", 4), ("0.656660377", 1),
                      ("0.276349265", 1), ("0.498408101", 3)]),
        (440.0, 1.0, [("0.186212297", 0), ("0.274015123", 4), ("0.255393894", 4), ("0.650218759", 1),
                      ("0.298166443", 1), ("0.489363295", 3)]),
        (450.0, 1.5, [("0.121685206", 0), ("0.272134539", 4), ("0.253881758", 4), ("0.629170440", 1),
                      ("0.362795578", 1), ("0.481941819", 3)])]),
}
IF97_BACKWARD = {
    # equation: (table, unit of x, [(p MPa, x, (m, e) of T K)])
    "t_ph1": (7, 1e3, [(3.0, 500.0, ("0.391798509", 3)), (80.0, 500.0, ("0.378108626", 3)),
                       (80.0, 1500.0, ("0.611041229", 3))]),
    "t_ps1": (9, 1e3, [(3.0, 0.5, ("0.307842258", 3)), (80.0, 0.5, ("0.309979785", 3)),
                       (80.0, 3.0, ("0.565899909", 3))]),
    "t_ph2": (24, 1e3, [(0.001, 3000.0, ("0.534433241", 3)), (3.0, 3000.0, ("0.575373370", 3)),
                        (3.0, 4000.0, ("0.101077577", 4)), (5.0, 3500.0, ("0.801299102", 3)),
                        (5.0, 4000.0, ("0.101531583", 4)), (25.0, 3500.0, ("0.875279054", 3)),
                        (40.0, 2700.0, ("0.743056411", 3)), (60.0, 2700.0, ("0.791137067", 3)),
                        (60.0, 3200.0, ("0.882756860", 3))]),
    "t_ps2": (29, 1e3, [(0.1, 7.5, ("0.399517097", 3)), (0.1, 8.0, ("0.514127081", 3)),
                        (2.5, 8.0, ("0.103984917", 4)), (8.0, 6.0, ("0.600484040", 3)),
                        (8.0, 7.5, ("0.106495556", 4)), (90.0, 6.0, ("0.103801126", 4)),
                        (20.0, 5.75, ("0.697992849", 3)), (80.0, 5.25, ("0.854011484", 3)),
                        (80.0, 5.75, ("0.949017998", 3))]),
}


def printed_check(path, m, e, unit, digits, source):
    """The printed m x 10^e (release unit times `unit`), to half a unit of its last printed digit."""
    tol = 0.5 * 10.0 ** (e - digits) * unit * (1 + 1e-6)
    return {"path": path, "expected": float(f"{m}e{e}") * unit, "tol": {"abs": tol}, "tier": "exact",
            "blocking": True, "source": source, "tolReason": f"{digits} printed digits: half a unit of the last"}


def v050():
    inp, checks = {}, []
    for eq, (table, rows) in IF97_BASIC.items():
        inp[eq] = [[t, p * 1e6] for t, p, _ in rows]
        for i, (_, _, vals) in enumerate(rows):
            for (key, unit), (m, e) in zip(IF97_PROPS, vals):
                checks.append(printed_check(f"{eq}[{i}].{key}", m, e, unit, 9, f"IAPWS R7-97(2012), Table {table}"))
    for eq, (table, unit, rows) in IF97_BACKWARD.items():
        inp[eq] = [[p * 1e6, x * unit] for p, x, _ in rows]
        for i, (_, _, (m, e)) in enumerate(rows):
            checks.append(printed_check(f"{eq}[{i}]", m, e, 1.0, 9, f"IAPWS R7-97(2012), Table {table}"))
    # Section 4: T = 0.623 150 000e3 K, p = 0.165 291 643e2 MPa. Section 6.3: p = 0.100 000 000e3 MPa,
    # h = 0.351 600 432 3e4 kJ/kg (ten digits).
    inp.update({"b23_p": [623.15], "b23_t": [16.5291643e6], "b2bc_p": [3516.004323e3], "b2bc_h": [100e6]})
    checks += [
        printed_check("b23_p[0]", "0.165291643", 2, 1e6, 9, "IAPWS R7-97(2012), section 4"),
        printed_check("b23_t[0]", "0.623150000", 3, 1.0, 9, "IAPWS R7-97(2012), section 4"),
        printed_check("b2bc_p[0]", "0.100000000", 3, 1e6, 9, "IAPWS R7-97(2012), section 6.3"),
        printed_check("b2bc_h[0]", "0.3516004323", 4, 1e3, 10, "IAPWS R7-97(2012), section 6.3"),
    ]
    write("V050-iapws-if97-verification-tables.json",
          {"id": "V050", "title": "IAPWS-IF97 Regions 1 and 2, the metastable vapour, the backward equations and the "
                                  "B23 and B2bc lines against the verification values of IAPWS R7-97(2012)",
           "milestone": 4, "target": "thermo.if97", "input": inp, "checks": checks})


# V051 (task M4-13, D132): Ng and Robinson 1985 (validation/literature/hydrate/inhibited/ng_robinson_1985_methanol.csv,
# D129), methanol 5 to 20 wt %. Engine formation T at the printed P and wt % (the methanol mass fraction of the
# solution, owner's ruling D132 Q1), rigorous, against the printed T. Owner's ruling D132 Q3, set before any run: per
# (gas, wt %) group with methanol, |bias| <= 1.0 K and AAD <= 1.0 K; the 0 wt % rows are report-only (the uninhibited
# baseline). 7 of 12 groups failed (the D130 k_ij's water activity), so methanol stays refused and the case is
# report-only, the checks non-blocking (owner's ruling D132 R2-Q1 (a)); it runs the report-only entry point. The region (LW-H-V or LW-H-L) is the engine's (D129 ruling 1), reported per point.
NG = os.path.join(ROOT, "validation", "literature", "hydrate", "inhibited", "ng_robinson_1985_methanol.csv")
NG_GASES = {"CH4": "Methane", "C2H6": "Ethane", "C3H8": "Propane", "CO2": "Carbon dioxide", "H2S": "Hydrogen sulfide"}
NG_SOURCE = "Ng and Robinson, Fluid Phase Equilib. 21 (1985) 145-155, Tables 1-3, pp. 148-150 (D129)"
NG_REASON = ("owner's ruling D132 Q3: 1.0 K, as D127 ([MSR88] RMS 0.66 K over 489 points, p. 2665; data T +-0.1 C); "
             "a failing group whose gas's 0 wt % baseline shows the same bias within 0.5 K is recorded as a base-model "
             "failure ([MSR88] / water k_ij), not a methanol failure; non-blocking: methanol refused, case report-only "
             "(D132 R2-Q1 (a))")


def v051():
    rows = list(csv.DictReader(open(NG, encoding="utf-8")))
    for gas, name in NG_GASES.items():
        sel = [r for r in rows if r["gas"] == gas]
        pts = [{"group": f"{gas} {float(r['methanol_wt_pct']):.2f} wt %", "p": float(r["P_MPa"]) * 1e6,
                "t": float(r["T_C"]) + 273.15, "methanol": float(r["methanol_wt_pct"]) / 100.0} for r in sel]
        checks = identity_checks(len(pts))
        for g in sorted({p["group"] for p in pts}):
            if g.endswith(" 0.00 wt %"):
                continue
            for stat in ("aad", "bias"):
                checks.append({"path": f"dt_{stat}[{g}]", "expected": 0.0, "tol": {"abs": 1.0}, "tier": "accuracy",
                               "blocking": False, "source": NG_SOURCE, "tolReason": NG_REASON})
        n_m = sum(1 for p in pts if p["methanol"] > 0)
        write(f"V051-hydrate-methanol-ng-robinson-{name.lower().replace(' ', '-')}.json",
              {"id": "V051", "part": f"Ng and Robinson 1985, {name}",
               "title": f"Hydrate formation T of {name} with methanol against Ng and Robinson 1985 ({n_m} methanol "
                        f"points, {len(pts) - n_m} at 0 wt %, report-only): [MSR88] with PR, rigorous, methanol in "
                        "the EOS aqueous phase; report-only, methanol refused (D132); dt = engine - measured (K)",
               "milestone": 4, "target": "flash.hydrate_t_methanol",
               "input": {"components": [name, "Methanol", "Water"], "former": 0, "points": pts},
               "checks": checks})


def write(name, case):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline=chr(10)) as fh:
        json.dump(case, fh, indent=2)
        fh.write(chr(10))
    print(f"{name}: {len(case['checks'])} checks")


if __name__ == "__main__":
    main()
    lowt()
    v030()
    v047()
    v048()
    v049()
    v044()
    v044_natural()
    v044_r16()
    v050()
    v051()
