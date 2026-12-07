#!/usr/bin/env python3
"""Validation case V046 (D106): pure water at 10 kPa against HYSYS (R14), liquid 25 to 46.00 C and vapour 46.01 to
290 C.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Input: the owner's HYSYS export as received, validation/hysys/2026-11-18-R14/raw/pure_water_10kpa.csv (25 to 290 C in
0.01 K steps, 26501 cases; pressure 10 kPa per the owner, not in the file; -32767 is HYSYS's empty value and is
dropped, as are the Maximum / Minimum rows). HYSYS's water constants, ideal-gas polynomial and offset from V033, alpha
PR1980_HYSYS, as V045. HYSYS's phase changes between 46.00 C (liquid) and 46.01 C (vapour): the points up to 46.00 C
are evaluated on the liquid root, the rest on the vapour root. Test reference only (D25).

Thinned for the hash suite: every 0.5 C from 25 to 290 C, plus the 46.00 / 46.01 C pair. A thinned temperature with
an empty HYSYS value is left out (none at present).

Checks (D107; the owner left the tolerance to [Opus], 2026-11-18), black-box, blocking, in V045's form: an absolute
bound on engine - HYSYS at every point and a bound on its span (h_delta_span) per part.
- Vapour: |delta| <= 0.001 kJ/kgmole (one unit of HYSYS's last printed digit) and span <= 0.002. Over all 24122
  usable R14 vapour points delta is -0.00046 to +0.00066: the ideal gas, offset and reference equal HYSYS's.
- Liquid: |delta| <= 1.5 kJ/kgmole and span <= 0.01. Over all 2060 usable R14 liquid points delta is -1.3726 to
  -1.3686, a HYSYS-side offset no PR a(T) consistent with HYSYS's own Psat reproduces
  (validation/reference/hysys_water_consistency.py, D107).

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
    # (absolute bound, span bound, reason), kJ/kgmole (D107)
    tols = {
        "liquid": (1.5, 0.01, "the HYSYS-side liquid offset is -1.3726 to -1.3686 over all 2060 R14 liquid points; no PR "
                   "a(T) consistent with HYSYS's own Psat reproduces it (D107)"),
        "vapour": (0.001, 0.002, "one unit of HYSYS's last printed digit; delta is -0.00046 to +0.00066 over all 24122 "
                   "R14 vapour points (D107)"),
    }
    for part, sel, phase in (("liquid", [t for t in keep if t <= LAST_LIQUID], "liquid"),
                             ("vapour", [t for t in keep if t > LAST_LIQUID], "vapour")):
        tol, span, why = tols[part]
        lo, hi = sel[0], sel[-1]
        case = {
            "id": "V046",
            "part": f"{part}, 10 kPa",
            "title": f"Pure water at 10 kPa, {part}, {lo:.2f} to {hi:.2f} C ({len(sel)} points of R14): PR with HYSYS's "
                     "constants and polynomial, alpha PR1980_HYSYS",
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
                {"path": f"h[{k}]", "expected": data[t], "tol": {"abs": tol}, "tier": "black-box", "blocking": True,
                 "source": "HYSYS V15, owner, R14 (pure_water_10kpa.csv)", "tolReason": why}
                for k, t in enumerate(sel)
            ] + [
                {"path": "h_delta_span", "expected": span / 2, "tol": {"abs": span / 2}, "tier": "black-box",
                 "blocking": True, "source": "HYSYS V15, owner, R14 (pure_water_10kpa.csv)",
                 "tolReason": f"max(engine - HYSYS) - min(engine - HYSYS) <= {span} kJ/kgmole over the part (D107)"},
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
