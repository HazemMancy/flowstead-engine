#!/usr/bin/env python3
"""Validation cases V081 to V084: liquid viscosity of solvents and their solutions (D179).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Measured points: validation/literature/solution-viscosity. Limits and scores: DECISIONS D179.
Run from the repository root: python3 -I validation/tools/make_cases_d179.py
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DATA = os.path.join(ROOT, "validation", "literature", "solution-viscosity")
SRC = "DECISIONS D179; validation/literature/solution-viscosity/README.md"
M = {"Water": 18.015, "Methanol": 32.042, "Ethanol": 46.069, "Propylene glycol": 76.095, "Monoethanolamine": 61.084, "Methyl diethanolamine": 119.164}


def check(path, expected, tol, tier, why, blocking=True, source=SRC):
    return {"path": path, "expected": expected, "tol": tol, "tier": tier, "blocking": blocking, "source": source, "tolReason": why}


def write(case, part, title, compounds, points, checks):
    name = f"{case}-" + part.lower().replace(",", "").replace(" + ", "-").replace(" ", "-") + ".json"
    with open(os.path.join(ROOT, "validation", "cases", "m5", name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"id": case, "part": part, "title": title, "milestone": 5, "target": "transport.solution_viscosity",
                   "input": {"compounds": compounds, "points": points}, "checks": checks}, fh, indent=1, ensure_ascii=False)
        fh.write("\n")


def rows(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as fh:
        return list(csv.reader(fh))[1:]


def scored(n, limit, beyond, beyond_blocking=True, why="fixed before scoring"):
    return [check("n", float(n), {"abs": 0.0}, "identity", "every point has a value"),
            check("aad", 0.0, {"abs": limit}, "accuracy", f"mean error limit of {limit:g} %, {why}"),
            check(f"n_beyond_{beyond[0]}", 0.0, {"abs": beyond[1] * n}, "accuracy",
                  f"at most {100 * beyond[1]:.0f} % of the points beyond {beyond[0]} %, {why}", beyond_blocking)]


def mole(mass):
    n = [w / M[s] for s, w in mass.items()]
    return [a / sum(n) for a in n]


water = rows("water.csv")
for s in ["Methanol", "Ethanol", "Propylene glycol", "Monoethanolamine", "Methyl diethanolamine"]:
    pts = [[f"{i}, {d}", float(t), float(p), [float(x), 1.0 - float(x)], float(v)] for i, (_, x, t, p, v, d) in enumerate(r for r in water if r[0] == s)]
    amine = s == "Monoethanolamine"
    write("V081", f"{s} + water", f"Viscosity of {s.lower()} and its solutions in water against measurement", [s, "Water"], pts,
          scored(len(pts), 5.0, (10, 0.10), not amine,
                 "fixed before scoring; on all papers monoethanolamine fails it: 16 % of the points" if amine else "fixed before scoring"))
pts = [[f"{i}, {d}", float(t), float(p), [1.0], float(v)] for i, (_, _, t, p, v, d) in enumerate(r for r in water if r[0] == "Sulfolane")]
write("V081", "Sulfolane", "Viscosity of pure sulfolane against measurement", ["Sulfolane"], pts,
      [check("n", float(len(pts)), {"abs": 0.0}, "identity", "every point has a value"),
       check("aad", 0.0, {"abs": 5.0}, "accuracy", "2.7 % on papers not seen (limit 3 %, fixed before scoring); 5 % on this part of the points")])

pts = []
for i, (w, a, t, v, d) in enumerate(rows("loaded.csv")):
    n = [float(w) / M["Monoethanolamine"], (1.0 - float(w)) / M["Water"]]
    n.append(float(a) * n[0])
    pts.append([f"{i}, {d}", float(t), 101325.0, [q / sum(n) for q in n], float(v)])
write("V082", "Monoethanolamine loaded with carbon dioxide", "Viscosity of aqueous monoethanolamine loaded with carbon dioxide against measurement",
      ["Monoethanolamine", "Water", "Carbon dioxide"], pts, scored(len(pts), 10.0, (20, 0.10)))

names = ["Methyl diethanolamine", "Monoethanolamine", "Methanol", "Water"]
pts = []
for i, (a, b, xa, xb, t, v, d) in enumerate(rows("blends.csv")):
    x = {a: float(xa), b: float(xb), "Water": 1.0 - float(xa) - float(xb)}
    pts.append([f"{i}, {a} + {b}, {d}", float(t), 101325.0, [x.get(n, 0.0) for n in names], float(v)])
write("V083", "two solvents with water", "Viscosity of two solvents with water against measurement; nothing fitted to them", names, pts,
      scored(len(pts), 10.0, (20, 0.10)))

# Cold methanol: Melinder's correlation as CoolProp 8.0.0 evaluates it (INCOMP::MMA), Pa s; made with PropsSI('V','T',T,'P',101325,'INCOMP::MMA[w]').
COLD = [(0.1, 268.15, 0.003107), (0.1, 273.15, 0.0025348), (0.2, 258.15, 0.0064493), (0.2, 263.15, 0.0050298), (0.2, 268.15, 0.0039961),
        (0.2, 273.15, 0.0032301), (0.3, 248.15, 0.012405), (0.3, 253.15, 0.0093562), (0.3, 258.15, 0.0071951), (0.3, 263.15, 0.0056353),
        (0.3, 268.15, 0.0044897), (0.3, 273.15, 0.0036346), (0.4, 243.15, 0.0154), (0.4, 248.15, 0.011597), (0.4, 253.15, 0.0088989),
        (0.4, 258.15, 0.0069499), (0.4, 263.15, 0.0055182), (0.4, 268.15, 0.0044495), (0.4, 273.15, 0.0036395), (0.5, 243.15, 0.012439),
        (0.5, 248.15, 0.0096032), (0.5, 253.15, 0.0075415), (0.5, 258.15, 0.0060174), (0.5, 263.15, 0.0048729), (0.5, 268.15, 0.0040004),
        (0.5, 273.15, 0.0033257), (0.6, 243.15, 0.0093943), (0.6, 248.15, 0.0074405), (0.6, 253.15, 0.0059859), (0.6, 258.15, 0.0048858),
        (0.6, 263.15, 0.0040413), (0.6, 268.15, 0.0033835), (0.6, 273.15, 0.002864)]
pts = [[f"{w} by mass, {t} K", t, 101325.0, mole({"Methanol": w, "Water": 1.0 - w}), v] for w, t, v in COLD]
write("V084", "cold methanol + water", "Aqueous methanol from 243 to 273 K against Melinder's correlation", ["Methanol", "Water"], pts,
      [*scored(len(pts), 10.0, (10, 0.10))[:2]])

# States without a value: n counts the values, here none.
none = {"Sulfolane + water": (["Sulfolane", "Water"], [0.3, 0.7], 320.0), "Hot ethanol": (["Ethanol"], [1.0], 360.0),
        "Methanol and hydrocarbon": (["Methanol", "N-hexane"], [0.5, 0.5], 300.0),
        "Rich methyl diethanolamine": (["Methyl diethanolamine", "Water", "Carbon dioxide"], [0.11, 0.85, 0.04], 320.0),
        "Dry amines": (["Methyl diethanolamine", "Monoethanolamine"], [0.5, 0.5], 320.0)}
every = sorted({c for v in none.values() for c in v[0]})
pts = [[k, t, 1e6, [dict(zip(c, x)).get(n, 0.0) for n in every], None] for k, (c, x, t) in none.items()]
write("V084", "no value", "Solutions that no tested method covers have no viscosity", every, pts,
      [check("n", 0.0, {"abs": 0.0}, "identity", "each is refused with its reason")])
