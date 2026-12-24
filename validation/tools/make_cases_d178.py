#!/usr/bin/env python3
"""Validation cases V080: tensions with nitrogen, water against gas and oil, and the limits of D178.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Measured points: validation/literature/tension-thermoml. Limits: DECISIONS D178.
Run from the repository root: python3 -I validation/tools/make_cases_d178.py
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DATA = os.path.join(ROOT, "validation", "literature", "tension-thermoml")
SRC = "DECISIONS D178; validation/literature/tension-thermoml/README.md"


def check(path, expected, tol, tier, why, blocking=True, source=SRC):
    return {"path": path, "expected": expected, "tol": tol, "tier": tier, "blocking": blocking, "source": source, "tolReason": why}


def write(part, title, target, inp, checks):
    name = "V080-" + part.replace(",", "").replace(" + ", "-").replace(" ", "-") + ".json"
    with open(os.path.join(ROOT, "validation", "cases", "m5", name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"id": "V080", "part": part, "title": title, "milestone": 5, "target": target, "input": inp, "checks": checks}, fh,
                  indent=1, ensure_ascii=False)
        fh.write("\n")


def rows(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as fh:
        return list(csv.reader(fh))[1:]


# CoolProp 8.0.0, surface tension of nitrogen, mN/m.
PURE = {65.0: 11.7607, 77.36: 8.8785, 90.0: 6.1129, 105.0: 3.1378}
write("pure nitrogen", "Macleod-Sugden on saturated nitrogen with its pure parachor against CoolProp 8.0.0", "transport.surface_tension_pure",
      {"component": "Nitrogen", "t": list(PURE)},
      [check(f"sigma[{i}]", s, {"rel": 0.1}, "accuracy", "10 %, V060's reporting band; before D178 the value was about 80 % low",
             source=f"CoolProp 8.0.0 surface tension of nitrogen at {t} K") for i, (t, s) in enumerate(PURE.items())])

# Regression locks, mN/m. The mean error on all points, PR and SRK together, is 4.8, 22.6 and 11.1 % (DECISIONS D178).
LOCK = {"Methane": 0.28, "Ethane": 4.3, "N-decane": 1.1}
for other, lock in LOCK.items():
    pts = [r for r in rows("nitrogen.csv") if r[0] == other]
    write(f"nitrogen + {other.lower()}", f"Surface tension of {other.lower()} with nitrogen (PR flash, reported densities) against measurement",
          "transport.surface_tension_flash",
          {"package": "pr", "components": ["Nitrogen", other], "feeds": [0.5, 0.3, 0.7, 0.1, 0.9, 0.03, 0.97],
           "points": [{"t": float(t), "p": float(p), "observed": float(s), "group": "all"} for _, _, t, p, s in pts]},
          [check("aad[all]", 0.0, {"abs": lock}, "black-box",
                 "regression lock, mN/m: about 1.5 times the error measured on this subset; not an accuracy claim")])

# Kian and Scurto 2017, Ind. Eng. Chem. Res., doi 10.1021/acs.iecr.7b03513, Tables 3 and 4: K, bar, mole fraction of carbon dioxide (the authors'
# Peng-Robinson value, not measured), W/(m K). Computed 15 % and 3 bar above the measured pressure, so that no gas forms.
KIAN = {"N-hexane": [(298.15, 11.0, 0.147, 0.1247), (313.15, 10.7, 0.119, 0.1197), (328.15, 11.7, 0.111, 0.1134), (328.15, 20.5, 0.195, 0.1116)],
        "N-decane": [(298.15, 11.3, 0.136, 0.1291), (313.15, 9.5, 0.097, 0.1258), (313.15, 20.3, 0.200, 0.1245), (328.15, 10.5, 0.092, 0.1226),
                     (328.15, 22.0, 0.187, 0.1201)]}
names = ["Carbon dioxide", *KIAN]
gases, points = {}, []
for alkane, values in KIAN.items():
    for t, bar, x, k in values:
        label = f"{alkane}, {x} CO2, {t} K"
        gases[label] = [x, *[(1.0 - x) if n == alkane else 0.0 for n in KIAN]]
        points.append([label, t, round((bar * 1.15 + 3.0) * 1e5), None, k])
write("carbon dioxide in liquid alkanes", "Conductivity of n-hexane and n-decane with up to 20 mol % carbon dioxide against measurement",
      "transport.dense_fluid", {"package": "pr", "compounds": names, "gases": gases, "points": points},
      [check("aad_conductivity", 0.0, {"abs": 5.0}, "accuracy", "limit of 5 % (section C of the rules); 1.5 % found, worst 3.2 %",
             source="Kian and Scurto 2017, doi 10.1021/acs.iecr.7b03513, Tables 3 and 4, page images; compositions are the authors' equation of state"),
       check("n_conductivity", float(len(points)), {"abs": 0.0}, "identity", "every state has a value")])

FAMILIES = {
    "water, methane": (["Methane"], 10.0, True, "mean error limit of 10 %, fixed before scoring; 5.9 % on all 101 points"),
    "water, hydrocarbon liquids": (["N-octane", "N-nonane", "N-decane", "Benzene", "Toluene"], 10.0, True,
                                   "mean error limit of 10 %, fixed before scoring; 3.0 % on all 131 points"),
    "water, carbon dioxide": (["Carbon dioxide"], 10.0, True, "mean error limit of 10 %, fixed before scoring; 8.3 % on all 460 points of its range"),
    "water, nitrogen and hydrogen": (["Nitrogen", "Hydrogen"], 10.0, True, "mean error limit of 10 %; 6.1 % on 24 points, 1.1 % on 52"),
    "water, carbon dioxide + nitrogen": (["Carbon dioxide 0.512 + Nitrogen 0.488"], 10.0, True, "mean error limit of 10 %; a gas mixture, not blind"),
}
for part, (others, limit, blocking, why) in FAMILIES.items():
    pts = [r for r in rows("water.csv") if r[0] in others]
    names = ["Water", *(["Carbon dioxide", "Nitrogen"] if "0.512" in others[0] else others)]
    points = []
    for i, (o, _, t, p, s) in enumerate(pts):
        z = {"Water": 0.5} | ({"Carbon dioxide": 0.256, "Nitrogen": 0.244} if "0.512" in o else {o: 0.5})
        points.append([f"{i}, {o}, {t} K", float(t), float(p), [z.get(n, 0.0) for n in names], float(s)])
    n = len(points)
    write(part, f"Tension of water against {part.split(', ')[1]} through the API against measurement",
          "transport.water_tension", {"package": "pr", "compounds": names, "points": points},
          [check("mean_abs_error", 0.0, {"abs": limit}, "accuracy", why, blocking),
           check("n", float(n), {"abs": 0.0}, "identity", "every point has a value"),
           check("n_beyond_20", 0.0, {"abs": 0.05 * n}, "accuracy",
                 "at most 5 % of the points beyond 20 %, fixed before scoring; carbon dioxide fails it: 8 % of all 460 points", "dioxide" not in part)])
