#!/usr/bin/env python3
"""Validation cases V085 to V093: ethylene, diethylene, triethylene and propylene glycol (D180).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Measured points: validation/literature/glycols. Limits, scores and failed limits: DECISIONS D180. A limit set beforehand that is met is a
blocking check. A failed one stays in the case as a check that does not block and shows as failed; a second check, "regression", holds the
error where it was when the case was made.
Run from the repository root: python3 -I validation/tools/make_cases_d180.py
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DATA = os.path.join(ROOT, "validation", "literature", "glycols")
SRC = "DECISIONS D180; validation/literature/glycols/README.md"
MEG, DEG, TEG, PG = "Ethylene glycol", "Diethylene glycol", "Triethylene glycol", "Propylene glycol"
CHOUIREB = "10.1021/acs.jced.7b00945"
UNIT = {"bubble_t": "K", "bubble_y": "mole fraction", "water_activity": "activity"}


def rows(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def check(path, expected, tol, tier, why, blocking=True):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": tier, "blocking": blocking, "source": SRC, "tolReason": why}


def write(case, part, title, target, inp, checks):
    name = f"{case}-" + part.lower().replace(",", "").replace(" ", "-") + ".json"
    with open(os.path.join(ROOT, "validation", "cases", "m5", name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"id": case, "part": part, "title": title, "milestone": 5, "target": target, "input": inp, "checks": checks}, fh, indent=1, ensure_ascii=False)
        fh.write("\n")


def scored(case, part, title, kind, compounds, points, aad=None, worst=None, regression=None, note=""):
    """aad, worst: (limit set beforehand, met). regression: (aad, worst) kept."""
    unit = UNIT.get(kind, "%")
    checks = [check("n", float(len(points)), 0.0, "identity", "every point has a value")]
    for path, lim in (("aad", aad), ("worst", worst)):
        if lim:
            checks.append(check(path, 0.0, lim[0], "accuracy", f"limit of {lim[0]:g} {unit} set before scoring" + ("" if lim[1] else ": FAILED, recorded as failed") + note, lim[1]))
    for path, v in zip(("aad", "worst"), regression or ()):
        checks.append(check(path, 0.0, v, "accuracy", f"regression: the error may not grow beyond {v:g} {unit}{note}"))
    write(case, part, title, "flash.glycols", {"kind": kind, "compounds": compounds, "points": points}, checks)


def no_split(case, part, compounds, title):
    write(case, part, title, "flash.glycols", {"kind": "false_splits", "compounds": compounds},
          [check("n_split", 0.0, 0.0, "identity", "miscible in reality: 864 states from 250 to 480 K, 1 to 100 bar")])


def label(i, r, key="doi"):
    return f"{i}, {r[key]}"


# V085: pure compounds.
vp, hv = rows("vapour-pressure.csv"), rows("heat-of-vaporisation.csv")
for g, short, a, reg in ((MEG, "MEG", (5.0, False), (21.0, 50.0)), (DEG, "DEG", (5.0, True), (4.0, 10.0)), (TEG, "TEG", (5.0, True), (4.5, 20.0))):
    pts = [[label(i, r, "source"), float(r["t_k"]), 0.0, 1.0, float(r["p_pa"])] for i, r in enumerate(vp) if r["compound"] == g and float(r["p_pa"]) >= 1e3]
    scored("V085", f"vapour pressure {short}", f"Vapour pressure of {g.lower()} from 1 kPa against measurement", "vapour_pressure", [g], pts, a, None, reg)
pts = [[label(i, r, "source"), float(r["t_k"]), 0.0, 1.0, float(r["p_pa"])] for i, r in enumerate(vp) if r["compound"] == TEG and float(r["p_pa"]) < 1e3]
scored("V085", "vapour pressure TEG below 1 kPa", "Vapour pressure of triethylene glycol below 1 kPa against measurement", "vapour_pressure", [TEG], pts, (20.0, False), None, (90.0, 170.0))
for g, short in ((DEG, "DEG"), (TEG, "TEG")):
    pts = [[f"{i}, Steele et al. 2002", float(r["t_k"]), 0.0, 1.0, 1e3 * float(r["h_kj_per_mol"])] for i, r in enumerate(hv) if r["compound"] == g]
    scored("V085", f"heat of vaporisation {short}", f"Heat of vaporisation of {g.lower()} against calorimetry", "heat_of_vaporisation", [g], pts, (5.0, True))

# V086 to V089: with water.
vle = rows("water-vle.csv")
act = rows("water-activity.csv")


def bubble(case, part, g, keep, title, aad, reg=None, y=None, note=""):
    r_ = [r for r in vle if r["glycol"] == g and keep(r)]
    pts = [[label(i, r), float(r["t_k"]), float(r["p_pa"]), float(r["x_water"]), float(r["t_k"])] for i, r in enumerate(r_)]
    scored(case, part, title, "bubble_t", ["Water", g], pts, aad, None, reg, note)
    if y:
        pts = [[label(i, r), float(r["t_k"]), float(r["p_pa"]), float(r["x_water"]), float(r["y_water"])] for i, r in enumerate(r_) if r["y_water"]]
        scored(case, part.replace("bubble temperature", "vapour"), title.replace("Bubble temperature", "Vapour composition"), "bubble_y", ["Water", g], pts, y)


def activity(case, part, g, keep, title, aad, reg=None):
    pts = [[label(i, r, "source"), float(r["t_k"]), 1e5, float(r["x_water"]), float(r["a_water"])] for i, r in enumerate(act) if r["glycol"] == g and keep(r)]
    scored(case, part, title, "water_activity", ["Water", g], pts, aad, None, reg)


bubble("V086", "MEG bubble temperature", MEG, lambda r: r["doi"] != "10.1021/je0342522", "Bubble temperature of water + ethylene glycol, three papers the k_ij was not fitted to", (1.0, True), y=(0.02, True))
activity("V086", "MEG water activity", MEG, lambda r: True, "Water activity over ethylene glycol at 298.15 K, not fitted", (0.02, True))
no_split("V086", "MEG one liquid", ["Water", MEG], "Water + ethylene glycol is one liquid")
bubble("V087", "DEG bubble temperature", DEG, lambda r: float(r["p_pa"]) > 6e4, "Bubble temperature of water + diethylene glycol at 70 and 100 kPa; fitted at 50 kPa, one paper", (1.0, True))
no_split("V087", "DEG one liquid", ["Water", DEG], "Water + diethylene glycol is one liquid")
bubble("V088", "TEG bubble temperature", TEG, lambda r: float(r["x_water"]) > 0.3, "Bubble temperature of water + triethylene glycol: Chouireb (fitted) and Aniya above 30 mol % water", (1.0, False), (1.5, 11.0), y=(0.02, True))
activity("V088", "TEG infinite dilution", TEG, lambda r: float(r["x_water"]) == 0.0, "Activity coefficient of water at infinite dilution in triethylene glycol", None, (0.1, 0.23))
with open(os.path.join(ROOT, "validation", "literature", "water-pairs", "herskowitz1984_teg_water_isopiestic.csv"), encoding="utf-8") as fh:
    hk = list(csv.DictReader(line for line in fh if not line.startswith("#")))
pts = [[f"{i}, Herskowitz and Gottlieb 1984", float(r["T_K"]), 1e5, float(r["x_water"]), float(r["a_water"])] for i, r in enumerate(hk)]
scored("V088", "TEG water activity", "Water activity over triethylene glycol at 298 and 333 K, not fitted", "water_activity", ["Water", TEG], pts, (0.02, False), None, (0.06, 0.12))
no_split("V088", "TEG one liquid", ["Water", TEG], "Water + triethylene glycol is one liquid")
activity("V089", "propylene glycol water activity", PG, lambda r: r["t_k"] == "298.15", "Water activity over propylene glycol at 298.15 K, not fitted", (0.02, True))
activity("V089", "propylene glycol freezing", PG, lambda r: r["t_k"] != "298.15", "Water activity over propylene glycol from freezing points, not fitted", (0.02, True))
no_split("V089", "propylene glycol one liquid", ["Water", PG], "Water + propylene glycol is one liquid")

# V091: liquid heat capacity.
cp = rows("liquid-heat-capacity.csv")
for g, short, pure, mix in ((MEG, "MEG", ((5.0, True), None), ((5.0, False), (7.0, 16.0))), (DEG, "DEG", ((5.0, True), None), ((5.0, True), None)),
                            (TEG, "TEG", ((5.0, False), (11.0, 12.5)), ((5.0, False), (10.5, 14.0)))):
    for part, sel, lim in (("", lambda x: x == 1.0, pure), (" with water", lambda x: 0.001 < x < 0.999, mix)):
        r_ = [r for r in cp if r["glycol"] == g and sel(float(r["x_glycol"]))]
        pts = [[label(i, r), float(r["t_k"]), 1e5, float(r["x_glycol"]), float(r["cp"])] for i, r in enumerate(r_)]
        scored("V091", f"heat capacity {short}{part}", f"Liquid heat capacity of {g.lower()}{part} against measurement", "liquid_cp", [g] + (["Water"] if part else []), pts, lim[0], None, lim[1])

# V092: gases.
sol = rows("gas-solubility.csv")
for g, gas, lim, reg in ((MEG, "Methane", (15.0, True), None), (MEG, "Hydrogen sulfide", (15.0, True), None), (MEG, "Carbon dioxide", None, (18.5, 63.0)), (MEG, "Ethane", None, (26.0, 65.0)), (DEG, "Ethane", None, (22.0, 65.0)),
                         (TEG, "Carbon dioxide", (15.0, True), None), (TEG, "Hydrogen sulfide", (15.0, True), None), (PG, "Methane", (15.0, True), None),
                         (PG, "Hydrogen sulfide", (15.0, True), None), (PG, "Carbon dioxide", None, (17.0, 66.0))):
    r_ = [r for r in sol if r["glycol"] == g and r["gas"] == gas]
    pts = [[label(i, r), float(r["t_k"]), float(r["p_pa"]), 0.5, float(r["x_gas"])] for i, r in enumerate(r_)]
    scored("V092", f"{gas} in {g}", f"Solubility of {gas.lower()} in {g.lower()} against measurement", "solubility", [gas, g], pts, lim, None, reg,
           "; the k_ij was fitted to these points" if lim else "; k_ij fitted to these points and shipped below the 15 % standard on unseen data (coordinator's ruling after the scores)")
pts = [[label(i, r), float(r["t_k"]), float(r["p_pa"]), float(r["x_water"]), float(r["y_water"])] for i, r in enumerate(rows("water-in-methane.csv"))]
scored("V092", "water in methane above aqueous MEG", "Water content of methane above aqueous ethylene glycol, nothing fitted", "water_in_gas", ["Methane", "Water", MEG], pts, (10.0, False), None, (12.5, 45.0))

# V093: viscosity.
visc = rows("viscosity.csv")
for g, short in ((MEG, "MEG"), (DEG, "DEG")):
    pts = [[label(i, r), float(r["t_k"]), 101325.0, [float(r["x_glycol"]), 1.0 - float(r["x_glycol"])], float(r["viscosity_pa_s"])] for i, r in enumerate(v for v in visc if v["glycol"] == g)]
    write("V093", f"viscosity {short}", f"Viscosity of {g.lower()} and its solutions in water against measurement", "transport.solution_viscosity",
          {"compounds": [g, "Water"], "points": pts},
          [check("n", float(len(pts)), 0.0, "identity", "every point has a value"), check("aad", 0.0, 5.0, "accuracy", "limit of 5 % set before scoring (D179)"),
           check("n_beyond_10", 0.0, 0.1 * len(pts), "accuracy", "at most 10 % of the points beyond 10 % (D179)")])
