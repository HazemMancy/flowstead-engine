#!/usr/bin/env python3
"""Validation case V045 (D104): HYSYS's water alpha switch, pure water at 20,000 kPa (R12, R12b, R12c).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Inputs: the owner's HYSYS readouts as received (validation/hysys/2026-11-16-R12-R13/raw/R12-R13-readout.csv, the
R12-1 rows; validation/hysys/2026-11-18-R12b-R12c/raw/pure_water_R12b.csv and pure_water_R12c.csv), and HYSYS's
water constants, ideal-gas polynomial and offset from case V033 (validation/cases/m2/V033-run1-water.json), with
the HYSYS-parity alpha PR1980_HYSYS (switch at sqrt(Tr) = 0.922, D104). Every point is liquid. Test reference only
(D25).

Checks (owner's ruling, D106), black-box, blocking: h[k] against HYSYS within 1.0 kJ/kgmole at every point, and the
shape check h_delta_span = max(engine - HYSYS) - min(engine - HYSYS) <= 0.3 kJ/kgmole over all points. Away from the
switch the engine is 0.45 to 0.62 kJ/kgmole below HYSYS (D102; split by R14 in D106), so HYSYS's displayed digits
cannot set the tolerance; a point on the wrong side of the switch is about 488 kJ/kgmole off.

Run from the repository root: python3 -I validation/reference/hysys_r12_cases.py
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
R12 = os.path.join(ROOT, "validation", "hysys", "2026-11-16-R12-R13", "raw", "R12-R13-readout.csv")
RAW = os.path.join(ROOT, "validation", "hysys", "2026-11-18-R12b-R12c", "raw")
V033 = os.path.join(ROOT, "validation", "cases", "m2", "V033-run1-water.json")
OUT = os.path.join(ROOT, "validation", "cases", "m4", "V045-hysys-water-switch.json")
P = 20e6  # Pa; every readout is at 20,000 kPa


def grid(name):
    """(T in C, H in kJ/kgmole) of the Case rows of an R12b / R12c sheet; checks the pressure column."""
    out = []
    for r in csv.reader(open(os.path.join(RAW, name), encoding="utf-8")):
        if r and r[0].startswith("Case"):
            assert float(r[3]) == 20000.0, r
            out.append((float(r[1]), float(r[2])))
    return out


def main():
    points = {}
    for r in csv.DictReader(open(R12, encoding="utf-8")):
        if r["part"] == "R12-1":
            assert float(r["P_kPa_given"]) == 20000.0, r
            points[float(r["T_C_given"])] = (float(r["value_8_sig_figs"]), "R12 (R12-R13-readout.csv)")
    for name, label in (("pure_water_R12b.csv", "R12b"), ("pure_water_R12c.csv", "R12c")):
        for t, h in grid(name):
            if t in points:
                # R12 has 8 significant figures, R12b and R12c one more: they agree within R12's last digit, and
                # the longer value is kept.
                assert abs(points[t][0] - h) <= 0.0051, (t, points[t], h)
                if points[t][1].startswith("R12 "):
                    points[t] = (h, f"{label} ({name})")
            else:
                points[t] = (h, f"{label} ({name})")
    base = json.load(open(V033, encoding="utf-8"))["input"]
    ts = sorted(points)
    case = {
        "id": "V045",
        "part": "R12, R12b, R12c",
        "title": f"HYSYS's water alpha switch: pure water at 20,000 kPa, {len(ts)} temperatures 267 to 287 C, PR with "
                 "HYSYS's constants and polynomial, alpha PR1980_HYSYS (switch at sqrt(Tr) = 0.922)",
        "milestone": 4,
        "target": "thermo.hysys_pure_grid",
        "input": {
            "model": base["model"],
            "components": base["components"],
            "hysysIdealGas": base["hysysIdealGas"],
            "points": [{"t": round(t + 273.15, 10), "p": P, "phase": "liquid"} for t in ts],
            "hysysH": [points[t][0] for t in ts],
        },
        "checks": [
            {"path": f"h[{k}]", "expected": points[t][0], "tol": {"abs": 1.0}, "tier": "black-box",
             "blocking": True, "source": f"HYSYS V15, owner, {points[t][1]}",
             "tolReason": "owner's ruling (D106): |engine - HYSYS| <= 1.0 kJ/kgmole at every point; a point on the "
                          "wrong side of the switch is about 488 off"}
            for k, t in enumerate(ts)
        ] + [
            {"path": "h_delta_span", "expected": 0.15, "tol": {"abs": 0.15}, "tier": "black-box", "blocking": True,
             "source": "HYSYS V15, owner (R12, R12b, R12c)",
             "tolReason": "owner's ruling (D106): max(engine - HYSYS) - min(engine - HYSYS) <= 0.3 kJ/kgmole over "
                          "the 194 points (0.17 at the ruling)"},
        ],
    }
    with open(OUT, "w", encoding="utf-8", newline=chr(10)) as fh:
        json.dump(case, fh, indent=2)
        fh.write(chr(10))
    print(f"{os.path.relpath(OUT, ROOT)}: {len(ts)} points")


if __name__ == "__main__":
    main()
