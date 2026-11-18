#!/usr/bin/env python3
"""Validation case V046 (D106): pure water at 10 kPa against HYSYS (R14), liquid 25 to 46.00 C and vapour 46.01 to
290 C.

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

Input: the owner's HYSYS export as received, validation/hysys/2026-11-18-R14/raw/pure_water_10kpa.csv (25 to 290 C in
0.01 K steps, 26501 cases; pressure 10 kPa per the owner, not in the file; -32767 is HYSYS's empty value and is
dropped, as are the Maximum / Minimum rows). HYSYS's water constants, ideal-gas polynomial and offset from V033, alpha
PR1980_HYSYS, as V045. HYSYS's phase changes between 46.00 C (liquid) and 46.01 C (vapour): the points up to 46.00 C
are evaluated on the liquid root, the rest on the vapour root. Test reference only (D25).

Thinned for the hash suite: every 0.5 C from 25 to 290 C, plus the 46.00 / 46.01 C pair. A thinned temperature with
an empty HYSYS value is left out (none at present).

Checks: h[k] within 1.0 kJ/kgmole of HYSYS, black-box, NOT blocking, report-only until the owner rules a tolerance
(D106). h_delta_min / h_delta_max / h_delta_span (engine - HYSYS) are reported per part, without a check.

Run from the repository root: python3 -I validation/reference/hysys_r14_cases.py
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
RAW = os.path.join(ROOT, "validation", "hysys", "2026-11-18-R14", "raw", "pure_water_10kpa.csv")
V033 = os.path.join(ROOT, "validation", "cases", "m2", "V033-run1-water.json")
OUT = os.path.join(ROOT, "validation", "cases", "m4")
P = 1e4  # Pa (owner: 10 kPa)
EMPTY = -32767.0
LAST_LIQUID = 46.00  # C, HYSYS's last liquid point


def main():
    data, empty = {}, 0
    for r in csv.reader(open(RAW, encoding="utf-8")):
        if r and r[0].startswith("Case"):
            t, h = float(r[1]), float(r[2])
            if h == EMPTY:
                empty += 1
            else:
                data[round(t, 2)] = h
    keep = sorted(t for t in data if round(t * 100) % 50 == 0 or t in (46.00, 46.01))
    left_out = [round(25 + 0.5 * i, 2) for i in range(531) if round(25 + 0.5 * i, 2) not in data]
    base = json.load(open(V033, encoding="utf-8"))["input"]
    for part, sel, phase in (("liquid", [t for t in keep if t <= LAST_LIQUID], "liquid"),
                             ("vapour", [t for t in keep if t > LAST_LIQUID], "vapour")):
        lo, hi = sel[0], sel[-1]
        case = {
            "id": "V046",
            "part": f"{part}, 10 kPa",
            "title": f"Pure water at 10 kPa, {part}, {lo:.2f} to {hi:.2f} C ({len(sel)} points of R14): PR with HYSYS's "
                     "constants and polynomial, alpha PR1980_HYSYS; report-only",
            "milestone": 4,
            "target": "thermo.hysys_pure_grid",
            "input": {
                "model": base["model"],
                "components": base["components"],
                "hysysIdealGas": base["hysysIdealGas"],
                "points": [{"t": round(t + 273.15, 10), "p": P, "phase": phase} for t in sel],
                "hysysH": [data[t] for t in sel],
            },
            "checks": [
                {"path": f"h[{k}]", "expected": data[t], "tol": {"abs": 1.0}, "tier": "black-box", "blocking": False,
                 "source": "HYSYS V15, owner, R14 (pure_water_10kpa.csv)",
                 "tolReason": "provisional and not blocking: report-only until the owner rules a tolerance (D106)"}
                for k, t in enumerate(sel)
            ],
        }
        name = f"V046-hysys-water-10kpa-{part}.json"
        with open(os.path.join(OUT, name), "w", encoding="utf-8", newline=chr(10)) as fh:
            json.dump(case, fh, indent=2)
            fh.write(chr(10))
        print(f"{name}: {len(sel)} points, {lo:.2f} to {hi:.2f} C")
    print(f"R14: {len(data)} usable, {empty} empty (dropped); thinned temperatures left out as empty: {left_out}")


if __name__ == "__main__":
    main()
