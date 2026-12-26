"""Writes the cases V220, V221 (DECISIONS D233), V222 and V223 (D234): what a request to `solve` gets from the equation of state. The limits
were fixed before the first run, but for the compositions of V222 (d). Run from anywhere: python validation/reference/d233_cases.py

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

# D234: an oil in a liquid rich in glycol or methanol.
WHY = {"phases": "without a trial phase of the oil one phase is missed"}
for name, part, title, package, feed, t, p, n in [
    ("V222-oil-in-triethylene-glycol", "a, triethylene glycol", "Two per cent of oil in triethylene glycol is a liquid of its own", "Peng-Robinson (PR)",
     {"Triethylene glycol": 0.978, "Methane": 0.007, "N-hexadecane": 0.015}, 291.66, 2.66e6, 2),
    ("V222-oil-in-methanol", "b, methanol", "Oil in methanol with glycol and acid gases", "SRK",
     {"Methanol": 0.869, "N-decane": 0.008, "Ethylene glycol": 0.104, "Hydrogen sulfide": 0.004, "Carbon dioxide": 0.015}, 276.29, 1.71e5, 2),
    ("V222-gas-over-glycol", "c, gas and oil over glycol", "Nitrogen and propane over ethylene glycol: three phases", "SRK",
     {"Ethylene glycol": 0.7, "Nitrogen": 0.135, "Propane": 0.165}, 316.19, 6.477e6, 3),
]:
    fs = flowsheet(package, list(feed), [("s", list(feed.values()), {"temperature": t, "pressure": p, "molarFlow": 1.0})])
    write(name, "V222", part, title, "api.equilibrium", {"flowsheet": fs}, [
        check("phases", n, 0, "identity", SOURCE, WHY["phases"]),
        check("balance", 0, 1e-12, "identity", SOURCE, "rounding"),
        check("ln_f", 0, 1e-9, "identity", SOURCE, "equal fugacity after every flash, docs/PACKAGES-DESIGN.md 7"),
        check("tm", 0, 1e-9, "identity", SOURCE, "no further phase lowers the Gibbs energy"),
    ])
measured = [(283.15, 0.0014), (303.15, 0.0018), (323.15, 0.0023)]
streams = [(f"m{k}", [0.5, 0.5], {"temperature": t, "pressure": 1.01e5, "molarFlow": 1.0}) for k, (t, _) in enumerate(measured)]
checks = []
for k, (_, x) in enumerate(measured):
    c = check(f"objects.m{k}.phases.liquid2.composition.N-hexane", x, 0.6 * x, "accuracy", "measured, 10.1021/je900295u (NIST/TRC ThermoML Archive)",
              "report only: the tolerance was set after the values were known (36 % low to 48 % high). That there is a second liquid is the point")
    c["blocking"] = False
    checks.append(c)
write("V222-measured-glycol-hexane", "V222", "d, measured", "n-Hexane dissolved in ethylene glycol beside liquid n-hexane, 1 atm", "api.solve",
      {"flowsheet": flowsheet("Peng-Robinson (PR)", ["Ethylene glycol", "N-hexane"], streams)}, checks)

# D234 (c): flashes that ended in an error, "did not converge in 50 iterations" (a to d) or "invalid K-value: inf" (e).
crudes = json.loads((W / "validation/reference/d234_crudes.json").read_text(encoding="utf8"))
for name, part, title, crude, share, rest, t, p, n in [
    ("V223-glycol-light-crude", "a, light crude in 10 cuts", "Triethylene glycol and light crude, half each", "light crude 10", 0.5, {"Triethylene glycol": 1.0}, 360.0, 7e6, 2),
    ("V223-glycol-light-crude-40", "b, light crude in 40 cuts", "Triethylene glycol and light crude in 40 cuts, half each", "light crude 40", 0.5, {"Triethylene glycol": 1.0}, 360.0, 7e6, 2),
    ("V223-glycol-crude", "c, crude in 20 cuts", "Triethylene glycol and crude, half each", "crude 20", 0.5, {"Triethylene glycol": 1.0}, 360.0, 7e6, 2),
    ("V223-diethylene-glycol-crude", "d, diethylene glycol", "Diethylene glycol and crude, half each", "crude 10", 0.5, {DEG: 1.0}, 400.0, 1e6, 2),
    ("V223-water-methane-crude", "e, water and gas", "Water, methane and light crude: three phases", "light crude 10", 0.1, {"Water": 0.7, "Methane": 0.3}, 360.0, 7e6, 3),
]:
    cuts = [dict(zip(crudes["columns"], c)) for c in crudes["crudes"][crude]]
    total = sum(c["moleFraction"] for c in cuts)
    feed = {k: (1 - share) * v for k, v in rest.items()} | {c["name"]: share * c["moleFraction"] / total for c in cuts}
    fs = flowsheet("Peng-Robinson (PR)", list(feed), [("s", list(feed.values()), {"temperature": t, "pressure": p, "molarFlow": 1.0})])
    fs["hypotheticals"] = [{k: v for k, v in c.items() if k != "moleFraction"} for c in cuts]
    write(name, "V223", part, title, "api.equilibrium", {"flowsheet": fs}, [
        check("phases", n, 0, "identity", SOURCE, "the flash ended in an error before"),
        check("balance", 0, 1e-12, "identity", SOURCE, "rounding"),
        check("ln_f", 0, 1e-9, "identity", SOURCE, "equal fugacity after every flash, docs/PACKAGES-DESIGN.md 7"),
        check("tm", 0, 1e-9, "identity", SOURCE, "no further phase lowers the Gibbs energy"),
    ])
