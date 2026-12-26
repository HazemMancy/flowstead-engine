"""Writes the cases V220 and V221 (DECISIONS D233): the equation of state a request to `solve` gets. The limits were fixed before the
first run. Run from anywhere: python validation/reference/d233_cases.py

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import csv, json, pathlib

W = pathlib.Path(__file__).resolve().parents[2]
DATA = W / "validation/literature/glycols"
DEG = "Diethylene glycol"


def rows(name):
    with open(DATA / name, encoding="utf8") as f:
        return [r for r in csv.DictReader(l for l in f if not l.startswith("#")) if r.get("glycol", r.get("compound")) == DEG]


def write(name, id_, part, title, target, inp, checks):
    d = {"id": id_, "part": part, "title": title, "milestone": 6, "target": target, "input": inp, "checks": checks}
    text = json.dumps(d, indent=1, ensure_ascii=False) + "\n"
    (W / "validation/cases/m6" / f"{name}.json").write_text(text, encoding="utf8", newline="\n")


def check(path, expected, tol, tier, source, why):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": tier, "blocking": True, "source": source, "tolReason": why}


def flowsheet(package, compounds, streams):
    # The enthalpy basis is named: a missing one will mean another basis (milestone 6).
    return {"schemaVersion": 1, "propertyPackage": package, "compounds": compounds, "enthalpyBasis": "formation", "saturationFor": [],
            "connections": [], "objects": [{"id": i, "type": "material_stream", "composition": dict(zip(compounds, z)),
                                            "specs": {k: {"si": v} for k, v in s.items()}} for i, z, s in streams]}


def boiling(name, part, title, points, compounds, limit, why):
    streams = [(f"b{k}", z, {"pressure": p, "vapourFraction": 0.0, "molarFlow": 1.0}) for k, (t, p, z, _) in enumerate(points)]
    checks = [check(f"objects.b{k}.properties.temperature", t, limit, "accuracy", "measured, " + src, why) for k, (t, _, _, src) in enumerate(points)]
    write(name, "V220", part, title, "api.solve", {"flowsheet": flowsheet("Peng-Robinson (PR)", compounds, streams)}, checks)


pure = [(float(r["t_k"]), float(r["p_pa"]), [1.0], r["source"]) for r in rows("vapour-pressure.csv") if float(r["p_pa"]) >= 1e3]
boiling("V220-deg-boiling-point", "a, pure", "Boiling points of diethylene glycol through a request to solve", pure, [DEG], 2.5,
        "10 % in the vapour pressure, V085's limit for its worst point; without its alpha constant the engine is 6 K off at 3 kPa")
wet = [r for r in rows("water-vle.csv") if float(r["p_pa"]) > 6e4]
wet = [wet[round(k * (len(wet) - 1) / 5)] for k in range(6)]
wet = [(float(r["t_k"]), float(r["p_pa"]), [float(r["x_water"]), 1 - float(r["x_water"])], r["doi"]) for r in wet]
boiling("V220-deg-water-bubble-point", "b, with water", "Bubble points of water + diethylene glycol through a request to solve", wet, ["Water", DEG], 2.0,
        "twice V087's limit for the mean of the paper's points; six of them, evenly spaced")

SOURCE = "thermodynamic identity of an equilibrium, by the equation of state of the request; docs/THERMO-DESIGN.md 7 and 9"
for name, part, title, package, feed, t, p in [
    ("V221-oil-gas-water", "a, water", "Oil, sour gas and water: three phases through a request to solve", "Peng-Robinson (PR)",
     {"Water": 0.41, "Hydrogen sulfide": 0.05, "Nitrogen": 0.015, "Ethane": 0.025, "N-decane": 0.49, "N-hexadecane": 0.01}, 331.0, 2.0e5),
    ("V221-carbon-dioxide-oil-water", "b, carbon dioxide", "Carbon dioxide, heavy oil and water: three phases", "Peng-Robinson (PR)",
     {"Water": 0.56, "Carbon dioxide": 0.38, "N-hexadecane": 0.06}, 341.0, 1.2e5),
    ("V221-hydrogen-sulfide-oil-water", "c, hydrogen sulfide", "Hydrogen sulfide, heavy oil and water: three phases", "SRK",
     {"Water": 0.485, "Nitrogen": 0.005, "Hydrogen sulfide": 0.27, "N-hexadecane": 0.24}, 416.0, 2.8e6),
]:
    fs = flowsheet(package, list(feed), [("s", list(feed.values()), {"temperature": t, "pressure": p, "molarFlow": 1.0})])
    write(name, "V221", part, title, "api.equilibrium", {"flowsheet": fs}, [
        check("phases", 3, 0, "identity", SOURCE, "a gas, an oil and liquid water; without the trial phase of pure water the water is missed"),
        check("balance", 0, 1e-12, "identity", SOURCE, "rounding"),
        check("ln_f", 0, 1e-9, "identity", SOURCE, "equal fugacity after every flash, docs/PACKAGES-DESIGN.md 7"),
        check("below_two_phases", 1, 0, "identity", SOURCE, "the Gibbs energy must be below that of the best two-phase state"),
        check("tm", 0, 1e-9, "identity", SOURCE, "no further phase lowers the Gibbs energy"),
    ])
