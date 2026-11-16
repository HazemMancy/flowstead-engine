#!/usr/bin/env python3
"""Validation case files for milestone 4 (task M4-0 step 1, D90): V042, the water content of methane, ethane, propane
and n-butane in equilibrium with liquid water.

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

Input: validation/literature/water-content/water_content_data.csv (owner's transcription of Olds 1942, Reamer 1943,
Kobayashi and Katz 1953, Reamer 1952; the excluded row left out). Checks against the owner session's own fit
(digest 2026-11-16 v2, WATER-KIJ-NOTES.md: an independent implementation, Python, CoolProp constants): the k_ij
within 0.003 (the owner's ruling), the AAD of y_water within 0.01 and its bias within 0.05 percentage points (the
notes print two decimals; the bias moves with the rounding of k). Every point must give two phases.

V030 (task M4-1): the three-phase separator of benchmark 04.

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


if __name__ == "__main__":
    main()
    lowt()
    v030()
