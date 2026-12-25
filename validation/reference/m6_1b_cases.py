"""Writes the cases of task M6-1B, V103 and V104 (DECISIONS D192). The numbers of `fluid.recorded_bits` are those of main 283bdee, the last
state before the fluid interface: they were taken from an unchanged build of it, not from this one.

    python validation/reference/m6_1b_cases.py requests FILE      the requests, one line "solve<TAB>flowsheet" each
    python validation/reference/m6_1b_cases.py cases FILE         FILE: the answers of 283bdee, one line "index<TAB>document" each

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import json, pathlib, struct, sys

W = pathlib.Path(__file__).resolve().parents[2]
D = "docs/DECISIONS.md D192"


def si(**k):
    return {a: {"si": b} for a, b in k.items()}


def stream(i, z=None, **k):
    return {"id": i, "type": "material_stream", "specs": si(**k), **({"composition": z} if z else {})}


def valve(i, **k):
    return {"id": i, "type": "valve", "specs": si(**k)}


def sheet(package, z, feeds, valves=(), **options):
    """feeds: (id, specs). valves: (inlet, valve, specs, outlet)."""
    objects = [stream(i, z, **k) for i, k in feeds]
    connections = []
    for a, v, k, b in valves:
        objects += [valve(v, **k), stream(b)]
        connections += [{"fromObject": a, "toObject": v}, {"fromObject": v, "toObject": b}]
    return {"propertyPackage": package, "compounds": list(z), "objects": objects, "connections": connections, **options}


WATER = {"Water": 1.0}
WET = {"Methane": 0.4, "N-hexane": 0.3, "Water": 0.3}
GAS = {"Methane": 0.8, "Ethane": 0.1, "Propane": 0.07, "Water": 0.03}
OIL = {"Methane": 0.3, "Propane": 0.3, "C20*": 0.4}
HYPO = [{"name": "C20*", "normalBoilingPoint": 617.0, "specificGravity": 0.79}]
CHAIN = [("s", "v1", {"outletPressure": 2e6}, "a"), ("a", "v2", {"pressureDrop": 1.5e6}, "b")]

STEAM = [
    ("five specifications", sheet("IF97", WATER, [
        ("pt", dict(pressure=5e6, temperature=300.0, molarFlow=2.0)), ("pvf", dict(pressure=1e6, vapourFraction=0.3, massFlow=2.0)),
        ("tvf", dict(temperature=400.0, vapourFraction=1.0)), ("ph", dict(pressure=3e6, massEnthalpy=2.9e6, molarFlow=1.0)),
        ("ps", dict(pressure=1e5, massEntropy=5000.0))])),
    ("valves", sheet("Steam Tables (IAPWS-IF97)", WATER, [("s", dict(pressure=5e6, temperature=520.0, massFlow=3.0))], CHAIN)),
    ("valve on superheated steam", sheet("IF97", WATER, [("s", dict(pressure=8e6, temperature=750.0, molarFlow=100.0))],
                                         [("s", "v", {"outletPressure": 101325.0}, "o")])),
]
EOS = [
    ("PR, three phases, five specifications", sheet("PR", WET, [
        ("pt", dict(pressure=2e6, temperature=300.0, molarFlow=2.0)), ("pvf", dict(pressure=1e6, vapourFraction=0.6, massFlow=2.0)),
        ("tvf", dict(temperature=350.0, vapourFraction=1.0)), ("ph", dict(pressure=2e6, massEnthalpy=-4.0e6, molarFlow=1.0)),
        ("ps", dict(pressure=2e6, massEntropy=2500.0))], enthalpyBasis="formation")),
    ("PR, valves", sheet("PR", GAS, [("s", dict(pressure=7e6, temperature=300.0, molarFlow=3.0))], CHAIN)),
    ("PR, free water", sheet("PR", GAS, [("s", dict(pressure=7e6, temperature=300.0, massFlow=3.0))], CHAIN, waterHandling="free_water")),
    ("SRK, a hypothetical", sheet("SRK", OIL, [("s", dict(pressure=6e6, temperature=330.0, molarFlow=3.0))], CHAIN[:1], hypotheticals=HYPO)),
    ("PR78, volume shift", sheet("PR78", OIL, [("s", dict(pressure=6e6, temperature=330.0))], CHAIN[:1], hypotheticals=HYPO,
                                 volumeShift="pedersen", liquidDensity="eos")),
    ("PR, no heat capacity", sheet("PR", {"Methane": 0.9, "Sulfolane": 0.1},
                                   [("s", dict(pressure=6e6, temperature=300.0, molarFlow=1.0))], CHAIN[:1])),
]
REQUESTS = [("V103", STEAM), ("V104", EOS)]


def bits(x):
    return struct.pack(">d", float(x)).hex()


def numbers(result):
    out = {}
    for i, o in result["objects"].items():
        out.update({f"{i}.{k}": bits(v) for k, v in o["properties"].items()})
        for n, ph in (o.get("phases") or {}).items():
            out.update({f"{i}.{n}.{k}": bits(v) for k, v in ph["properties"].items()})
            out.update({f"{i}.{n}.x.{k}": bits(v) for k, v in ph["composition"].items()})
    return dict(sorted(out.items()))


def check(path, expected, source, why, **tol):
    return {"path": path, "expected": expected, "tol": tol, "tier": "identity", "blocking": True, "source": source, "tolReason": why}


def write(name, case, part, title, target, inp, checks):
    doc = {"id": case, "part": part, "title": title, "milestone": 6, "target": target, "input": inp, "checks": checks}
    (W / f"validation/cases/m6/{name}.json").write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf8", newline="\n")


def valve_checks(jt):
    limit = "limit fixed before the first run (D192)"
    source = "identity of an isenthalpic valve, docs/M6-DESIGN.md 5.3, 7.6"
    out = [check("mass", 0, source, "the flow is copied", abs=0),
           check("energy", 0, source, "twice what a PH flash may legally leave; " + limit, abs=2e-7),
           check("zero_drop", 0, source, limit, abs=1e-6), check("series_t", 0, source, limit, abs=1e-6),
           check("series_vf", 0, source, limit, abs=1e-8), check("zero_flow", 0, source, "nothing is divided by the flow", abs=0)]
    if jt:
        out += [check("joule_thomson", 0, "the Joule-Thomson coefficient of the equation of state, THERMO-DESIGN 4", limit, abs=1e-3),
                check("joule_thomson_states", jt, D, "count", abs=0)]
    return out


def main():
    what, file = sys.argv[1:]
    flat = [(c, n, f) for c, l in REQUESTS for n, f in l]
    if what == "requests":
        pathlib.Path(file).write_text("".join("solve\t" + json.dumps(f) + "\n" for _, _, f in flat), encoding="utf8", newline="\n")
        return
    answers = {}
    for line in pathlib.Path(file).read_text(encoding="utf8").splitlines():
        i, _, doc = line.partition("\t")
        answers[int(i)] = json.loads(doc)["result"]
    for case, of in (("V103", "IF97"), ("V104", "the cubic packages")):
        requests, checks = [], []
        for i, (c, n, f) in enumerate(flat):
            if c != case:
                continue
            b = numbers(answers[i])
            requests.append({"name": n, "flowsheet": f, "status": answers[i]["status"], "bits": b})
            checks += [check(f"numbers[{n}]", len(b), "main 283bdee", "count", abs=0),
                       check(f"moved[{n}]", 0, "main 283bdee", "no number may move, not in the last bit (docs/M6-DESIGN.md 3.5)", abs=0),
                       check(f"new[{n}]", 0, "main 283bdee", "count", abs=0)]
        write(f"{case}-recorded-bits", case, "a, recorded bits", f"{of} through `Fluid`: every number of a solve as before the interface",
              "fluid.recorded_bits", {"requests": requests}, checks)
    direct = [check("moved", 0, "the same state by fs-flash or fs-thermo directly", "the interface calculates nothing of its own", abs=0)]
    steam = {"flowsheet": {"propertyPackage": "IF97", "compounds": ["Water"]}, "z": [1.0], "states": [
        ["liquid", "pt", 5e6, 300.0], ["vapour", "pt", 1e6, 600.0], ["bubble point", "pvf", 1e6, 0.0], ["wet steam", "pvf", 1e6, 0.4],
        ["wet steam at T", "tvf", 400.0, 0.7], ["by enthalpy", "ph", 3e6, 2.9e6], ["wet by enthalpy", "ph", 3e6, 1.5e6], ["by entropy", "ps", 1e5, 5000.0]]}
    write("V103-direct-calls", "V103", "b, direct calls", "IF97 through `Fluid` and by its own functions", "fluid.against_direct_calls", steam, direct)
    hot = {**steam, "states": [["water", "pt", 5e6, 430.0], ["hot water", "pt", 5e6, 530.0], ["steam", "pt", 5e6, 700.0], ["wet steam", "pvf", 5e6, 0.8]]}
    write("V103-valve", "V103", "c, valve", "The valve on water and steam: balances and limiting cases", "fluid.valve", hot, valve_checks(0))
    wet = lambda **k: {"flowsheet": {"propertyPackage": "PR", "compounds": list(WET), **k}, "z": list(WET.values()), "states": [
        ["three phases", "pt", 2e6, 300.0], ["gas", "pt", 1e5, 400.0], ["by vapour fraction", "pvf", 1e6, 0.6], ["dew point at T", "tvf", 350.0, 1.0],
        ["by enthalpy", "ph", 2e6, -1.2e5], ["by entropy", "ps", 2e6, 120.0]]}
    write("V104-direct-calls", "V104", "b, direct calls", "Peng-Robinson through `Fluid` and by the flashes themselves", "fluid.against_direct_calls", wet(), direct)
    write("V104-direct-calls-free-water", "V104", "b, direct calls, free water", "The same with free water", "fluid.against_direct_calls",
          wet(waterHandling="free_water"), direct)
    gas = {"flowsheet": {"propertyPackage": "PR", "compounds": ["Methane", "Ethane", "Propane"]}, "z": [0.9, 0.07, 0.03], "states": [
        ["pipeline gas", "pt", 7e6, 313.15], ["nearly ideal gas", "pt", 1e4, 300.0], ["cold gas", "pt", 5e6, 250.0], ["liquid", "pt", 6e6, 150.0],
        ["two phases", "pvf", 3e6, 0.5]]}
    write("V104-valve", "V104", "c, valve", "The valve on natural gas and its liquid: balances, limiting cases, Joule-Thomson coefficient", "fluid.valve", gas, valve_checks(4))


main()
