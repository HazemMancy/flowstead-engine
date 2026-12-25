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


GAS = {"R": ("real gas", [0.00899, 0.02517, 0.9174, 0.04265, 5.03e-3, 4.74e-4, 1.92e-4, 3.5e-5, 2.8e-5, 3.8e-5]),
       "S": ("synthetic gas", [0.12, 0.1, 0.6084, 0.12, 0.05, 5e-4, 5e-4, 3e-4, 2e-4, 1e-4])}
IN_GAS = ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane", "Isobutane", "N-butane", "Isopentane", "N-pentane", "N-hexane"]


def dried(part, title, kind, column, gases, water, limits, regression, note=""):
    """Qvistgaard et al. 2023. gases: one gas, its composition is the case's; water: mass % from, to."""
    r_ = [r for r in rows("dried-gas.csv") if r["gas"] == gases and r[column] and water[0] < float(r["w_water"]) <= water[1]]
    pts = [[f"{r['gas']}{r['exp']}, 10.1016/j.fluid.2022.113660", round(float(r["t_c"]) + 273.15, 2), 1e5 * float(r["p_bar"]), float(r["w_water"]), float(r[column])] for r in r_]
    checks = [check("n", float(len(pts)), 0.0, "identity", "every point has a value")]
    if limits:
        checks.append(check("aad", 0.0, limits[0], "accuracy", f"limit of {limits[0]:g} % set before scoring" + ("" if limits[1] else ": FAILED, recorded as failed") + note, limits[1]))
    for path, v in zip(("aad", "worst"), regression):
        checks.append(check(path, 0.0, v, "accuracy", f"regression: the error may not grow beyond {v:g} %{note}"))
    write("V088", f"dried {part}", title, "flash.glycols", {"kind": kind, "compounds": [*IN_GAS, "Water", TEG], "gas": GAS[gases][1], "points": pts}, checks)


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
for gas, all_, lean in (("R", (9.0, 25.0), (19.0, 25.0)), ("S", (11.5, 34.0), (29.5, 34.0))):
    name = GAS[gas][0]
    dried(f"{name} water", f"Water in a natural gas over triethylene glycol ({name})", "dried_gas_water", "water_ppm", gas, (0.0, 9.0), (10.0, gas == "R"), all_, "; the two gases together 9.2 %; the k_ij of water was fitted to six sources, this one among them")
    dried(f"{name} water, 1 mass %", f"Water in a natural gas over triethylene glycol with 1 mass % water ({name}): too dry", "dried_gas_water", "water_ppm", gas, (0.0, 1.5), None, lean)
    dried(f"{name} dissolved", f"Natural gas dissolved in triethylene glycol ({name}, " + ("fitted)" if gas == "R" else "not fitted)"), "dried_gas_dissolved", "x_gas", gas, (0.0, 9.0), (15.0, True), ())
bubble("V088", "TEG bubble temperature", TEG, lambda r: float(r["x_water"]) > 0.3, "Bubble temperature of water + triethylene glycol: Chouireb and Aniya above 30 mol % water, both fitted", (1.0, False), (1.9, 14.5), y=(0.02, True))
activity("V088", "TEG infinite dilution", TEG, lambda r: float(r["x_water"]) == 0.0, "Activity coefficient of water at infinite dilution in triethylene glycol, fitted", None, (0.065, 0.17))
with open(os.path.join(ROOT, "validation", "literature", "water-pairs", "herskowitz1984_teg_water_isopiestic.csv"), encoding="utf-8") as fh:
    hk = list(csv.DictReader(line for line in fh if not line.startswith("#")))
pts = [[f"{i}, Herskowitz and Gottlieb 1984", float(r["T_K"]), 1e5, float(r["x_water"]), float(r["a_water"])] for i, r in enumerate(hk)]
scored("V088", "TEG water activity", "Water activity over triethylene glycol at 298 and 333 K, fitted", "water_activity", ["Water", TEG], pts, (0.02, False), None, (0.025, 0.053))
no_split("V088", "TEG one liquid", ["Water", TEG], "Water + triethylene glycol is one liquid")
activity("V089", "propylene glycol water activity", PG, lambda r: r["t_k"] == "298.15", "Water activity over propylene glycol at 298.15 K, not fitted", (0.02, True))
activity("V089", "propylene glycol freezing", PG, lambda r: r["t_k"] != "298.15", "Water activity over propylene glycol from freezing points, not fitted", (0.02, True))
no_split("V089", "propylene glycol one liquid", ["Water", PG], "Water + propylene glycol is one liquid")

# V090: density.
dens = rows("density.csv")
for g, short, pure, mix in ((MEG, "MEG", (2.0, None), (2.0, 4.0)), (DEG, "DEG", (2.0, None), (2.0, 4.0)), (TEG, "TEG", (2.0, None), (2.0, 4.0))):
    for part, sel, lim in (("", lambda r: float(r["x_glycol"]) == 1.0 and float(r["p_pa"]) <= 2e5, (1.0, None)), (" to 1000 bar", lambda r: float(r["x_glycol"]) == 1.0 and float(r["p_pa"]) > 2e5, pure),
                           (" with water", lambda r: float(r["x_glycol"]) < 1.0, mix)):
        r_ = [r for r in dens if r["glycol"] == g and sel(r)]
        pts = [[label(i, r), float(r["t_k"]), float(r["p_pa"]), float(r["x_glycol"]), float(r["rho"])] for i, r in enumerate(r_)]
        scored("V090", f"density {short}{part}", f"Density of {g.lower()}{part} against measurement", "liquid_density", [g] + (["Water"] if part == " with water" else []), pts, (lim[0], True), (lim[1], True) if lim[1] else None)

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
