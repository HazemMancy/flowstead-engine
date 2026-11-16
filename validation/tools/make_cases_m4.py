#!/usr/bin/env python3
"""Validation case files for milestone 4 (task M4-0 step 1, D90): V042, the water content of methane, ethane, propane
and n-butane in equilibrium with liquid water.

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

Input: validation/literature/water-content/water_content_data.csv (owner's transcription of Olds 1942, Reamer 1943,
Kobayashi and Katz 1953, Reamer 1952; the excluded row left out). Checks against the owner session's own fit
(digest 2026-11-16 v2, WATER-KIJ-NOTES.md: an independent implementation, Python, CoolProp constants): the k_ij
within 0.003 (the owner's ruling), the AAD of y_water within 0.01 and its bias within 0.05 percentage points (the
notes print two decimals; the bias moves with the rounding of k). Every point must give two phases.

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


if __name__ == "__main__":
    main()
