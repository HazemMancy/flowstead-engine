#!/usr/bin/env python3
"""Validation case files of D177: the API's D86 example, the D1160 start, and V079 (solvents and traces through the API).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

- V062: API Technical Data Book, Procedure 3A1.1, worked example (TDB-3 ballot draft, p. 14), and its Figure 3A2.1 (p. 16).
- V079: which states have a viscosity and a conductivity. A count is not an accuracy claim; the limits' evidence is in DECISIONS D177.

Run from the repository root: python3 -I validation/tools/make_cases_d177.py
"""
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))


def c_of(f):
    return (f - 32.0) / 1.8


def check(path, expected, tol, tier, source, why):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": tier, "blocking": True, "source": source, "tolReason": why}


def write(folder, name, case):
    with open(os.path.join(ROOT, "validation", "cases", folder, name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(case, fh, indent=1, ensure_ascii=False)
        fh.write("\n")


def interconvert(part, title, inp, checks):
    return {"id": "V062", "part": part, "title": title, "milestone": 5, "target": "assay.interconvert", "input": inp, "checks": checks}


D86 = {0: 330, 10: 350, 30: 380, 50: 404, 70: 433, 90: 469, 100: 520}
PRINTED = {10: 316.5, 30: 372.6, 50: 411.2, 70: 451.2, 90: 496.7}
ENDS = {0: 316.5 - 7.4012 * 20**0.60244, 100: 496.7 + 0.11798 * 51**1.6606}
SRC = "API Technical Data Book, Procedure 3A1.1, TDB-3 ballot draft, p. 14 (example) and p. 11 (constants)"
write("m5a", "V062-d86-tbp-api-example.json", interconvert(
    "D86 to TBP, the API's example", "D86 to TBP for the worked example of API Procedure 3A1.1, with ends (D177)",
    {"kind": "d86", "pointsC": [[float(p), c_of(t)] for p, t in D86.items()], "d86Method": "daubert1994"},
    [check(f"t_c({p} %)", c_of(t), 0.1, "exact", SRC, "printed to 0.1 F, constants to four digits") for p, t in PRINTED.items()]
    + [check(f"t_c({p} %)", c_of(t), 0.1, "exact", SRC + "; the end's D86 is this case's, its TBP by the printed equation",
             "constants to four digits") for p, t in ENDS.items()]))

# D1160(10 %) = 200 C; the 0 % point 80 F below: the chart's 0-10 % line reads 108 F.
pts = [[0.0, 200.0 - 80 / 1.8], [10.0, 200.0], [30.0, 230.0], [50.0, 255.0]]


def f12(x):
    return 0.3 + 1.2775 * x - 5.539e-3 * x**2 + 2.7486e-5 * x**3


start = 255.0 - f12(25.0) - f12(30.0) - 108 / 1.8
write("m5a", "V062-d1160-start-api-chart.json", interconvert(
    "D1160 to TBP at 10 mmHg, the 0 % point", "The 0 % point of D1160 at 10 mmHg against the API's chart (D177)",
    {"kind": "d1160", "pointsC": pts, "stage": "tbp10mmhg"},
    [check("t_c(0 %)", start, 2 / 1.8, "accuracy", "API Technical Data Book, Figure 3A2.1, TDB-3 ballot draft, p. 16: 80 F of D1160 is 108 F "
           "of TBP; below 50 % by Riazi Eq. 3.34", "the chart is read to about 2 F")]))

COMPOUNDS = ["Methane", "Ethane", "Propane", "N-hexane", "Water", "Hydrogen sulfide", "Helium", "Carbon dioxide", "Nitrogen", "Methanol",
             "Monoethanolamine"]
GAS = {"Methane": 0.92, "Ethane": 0.05, "Propane": 0.03}
OIL = {"Propane": 0.3, "N-hexane": 0.7}


def mix(base, **trace):
    names = {"h2s": "Hydrogen sulfide", "water": "Water", "he": "Helium", "co2": "Carbon dioxide", "n2": "Nitrogen"}
    t = {names[k]: v for k, v in trace.items()}
    s = sum(t.values())
    z = {k: v * (1 - s) for k, v in base.items()} | t
    return [z.get(c, 0.0) for c in COMPOUNDS]


def of(**z):
    names = {"water": "Water", "meoh": "Methanol", "mea": "Monoethanolamine"}
    return [{names[k]: v for k, v in z.items()}.get(c, 0.0) for c in COMPOUNDS]


SETS = {
    "traces": ("traces keep the conductivity of a gas and of a liquid", {
        "gas": mix(GAS), "gas + 100 ppm H2S": mix(GAS, h2s=1e-4), "gas + 200 ppm water": mix(GAS, water=2e-4),
        "gas + 5 % H2S": mix(GAS, h2s=0.049), "liquid": mix(OIL), "liquid + 200 ppm He": mix(OIL, he=2e-4),
        "liquid + 1 % N2": mix(OIL, n2=0.01), "liquid + 1 % CO2": mix(OIL, co2=0.01), "liquid + 1 % H2S": mix(OIL, h2s=0.01)},
        lambda g: (330.0, 3e6) if g.startswith("gas") else (300.0, 1.5e7), (9, 9)),
    "above-the-trace": ("above the limits the conductivity is refused, the viscosity stays", {
        "gas + 6 % H2S": mix(GAS, h2s=0.06), "liquid + 21 % CO2": mix(OIL, co2=0.21)},
        lambda g: (330.0, 3e6) if g.startswith("gas") else (300.0, 1.5e7), (2, 0)),
    "solvents": ("solvents and their solutions have a viscosity (D179) and no conductivity, water with 0.9 mass % of them has both", {
        "methanol": of(meoh=1.0), "monoethanolamine": of(mea=1.0), "15 % amine": of(water=0.85, mea=0.15),
        "40 % methanol": of(water=0.6, meoh=0.4), "0.9 mass % methanol": of(water=0.99492, meoh=0.00508)},
        lambda g: (298.15, 5e5), (5, 1)),
}
for part, (title, gases, state, (nv, nk)) in SETS.items():
    points = [[g, *state(g), None, None] for g in gases]
    write("m5", f"V079-{part}.json", {
        "id": "V079", "part": part, "title": f"Solvents and traces through the API: {title} (D177)", "milestone": 5,
        "target": "transport.dense_fluid",
        "input": {"package": "pr", "compounds": COMPOUNDS, "gases": gases, "points": points},
        "checks": [check(f"n_{k}", float(n), 0.0, "identity", "DECISIONS D177, the limits and their evidence", "a count")
                   for k, n in (("viscosity", nv), ("conductivity", nk))]})
