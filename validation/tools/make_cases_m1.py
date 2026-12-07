#!/usr/bin/env python3
"""Write the milestone-1 case files validation/cases/m1/*.json (task M1-8).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:  python3 -I validation/tools/make_cases_m1.py

Every number is copied from docs/VALIDATION.md section 5 (V002 to V007) or read from
reference/flowstead/shared/units/test-vectors.json (V001). Edit the numbers in VALIDATION.md first, then here.
"""
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m1")
VECTORS = "reference/flowstead/shared/units/test-vectors.json"


def check(path, expected, tier, source, tol_reason, rel=None, abs_=None, blocking=True):
    tol = {}
    if rel is not None:
        tol["rel"] = rel
    if abs_ is not None:
        tol["abs"] = abs_
    return {"path": path, "expected": expected, "tol": tol, "tier": tier, "blocking": blocking, "source": source,
            "tolReason": tol_reason}


def write(name, case):
    with open(os.path.join(OUT, name), "w", encoding="utf-8") as fh:
        json.dump(case, fh, indent=2)
        fh.write("\n")


def fmt_t(t):
    """The runner labels points with Rust's shortest float form: 200.0 -> 200, 298.15 -> 298.15."""
    return repr(float(t)).removesuffix(".0")


def v001():
    vec = json.load(open(os.path.join(ROOT, VECTORS), encoding="utf-8"))
    tol = vec["relativeTolerance"]
    conv, checks = [], []
    for i, v in enumerate(vec["vectors"]):
        c = {"quantity": v["quantity"], "unit": v["unit"], "value": v["value"], "si": v["si"]}
        if "patmPa" in v:
            c["patmPa"] = v["patmPa"]
        conv.append(c)
        for path, e in ((f"si[{i}]", v["si"]), (f"back[{i}]", v["value"])):
            # A zero reference cannot carry a relative band: 1e-12 absolute, as the units crate's own test.
            checks.append(check(path, e, "exact", f"{VECTORS} ({v['value']} {v['unit']})",
                                "the file's own relative tolerance" + ("; 1e-12 absolute at zero" if e == 0 else ""),
                                rel=tol, abs_=1e-12 if e == 0 else None))
    write("V001-unit-conversions.json", {"id": "V001", "title": "Unit conversions, both directions, Flowstead's shared vectors",
                                         "milestone": 1, "target": "units.conversions", "input": {"conversions": conv},
                                         "checks": checks})


CP_SOURCE = {
    "Methane": "Setzmann and Wagner (1991) ideal part, reference EOS via CoolProp 8.0.0",
    "Carbon dioxide": "Span and Wagner (1996), reference EOS via CoolProp 8.0.0",
    "Nitrogen": "Span et al. (2000), reference EOS via CoolProp 8.0.0",
    "Propane": "Lemmon, McLinden and Wagner (2009), reference EOS via CoolProp 8.0.0",
    "Water": "IAPWS-95, reference EOS via CoolProp 8.0.0",
}
FIT = "the database Cp is a NASA Glenn fit: 1 % for fitted forms (VALIDATION V004)"


def cp_case(fname, vid, title, comp, pts, extra=()):
    checks = [check(f"cp({fmt_t(t)} K)", v, "accuracy", CP_SOURCE[comp], FIT, rel=1e-2) for t, v in pts]
    checks += list(extra)
    case = {"id": vid}
    if vid == "V004":
        case["part"] = comp.lower()
    ts = [t for t, _ in pts] + [float(c["path"][3:-3]) for c in extra]
    case.update({"title": title, "milestone": 1, "target": "components.cp_ig",
                 "input": {"component": comp, "t": ts}, "checks": checks})
    write(fname, case)


def main():
    os.makedirs(OUT, exist_ok=True)
    for old in os.listdir(OUT):
        if old.endswith(".json"):
            os.remove(os.path.join(OUT, old))
    v001()
    methane_1000 = check("cp(1000 K)", 72.8045, "accuracy",
                         "Setzmann and Wagner (1991) extrapolated beyond 625 K; JANAF 71.79, NASA Glenn 73.68",
                         "outside the reference equation's range: sources disagree by 2.6 % (V002 amendment)",
                         rel=1e-2, blocking=False)
    cp_case("V002-cp-methane.json", "V002", "Ideal-gas Cp of methane", "Methane",
            [(200.0, 33.5130), (298.15, 35.7085), (500.0, 46.5068)], extra=[methane_1000])
    cp_case("V003-cp-carbon-dioxide.json", "V003", "Ideal-gas Cp of carbon dioxide", "Carbon dioxide",
            [(220.0, 33.3460), (298.15, 37.1408), (500.0, 44.6321), (1000.0, 54.3126)])
    cp_case("V004-cp-nitrogen.json", "V004", "Ideal-gas Cp of nitrogen", "Nitrogen",
            [(200.0, 29.1075), (298.15, 29.1253), (600.0, 30.1091), (1000.0, 32.7000)])
    cp_case("V004-cp-propane.json", "V004", "Ideal-gas Cp of propane", "Propane", [(298.15, 73.3362), (500.0, 112.1712)])
    cp_case("V004-cp-water.json", "V004", "Ideal-gas Cp of water", "Water",
            [(298.15, 33.5873), (500.0, 35.2263), (1000.0, 41.2673)])

    gl = "64-point Gauss-Legendre quadrature of cp and cp/T, split at NASA range boundaries"
    write("V005-cp-integrals.json", {
        "id": "V005", "title": "Ideal-gas enthalpy and entropy integrals of every database compound", "milestone": 1,
        "target": "components.cp_integrals", "input": {"steps": 20, "from": 298.15},
        "checks": [check(p, 0.0, "identity", gl, "analytic integral of the same function; error relative to the "
                         "integral of |integrand|", abs_=1e-10) for p in ("h_integral worst", "s_integral worst")]})

    ident = "the database values (data/compounds/*.toml)"
    write("V006a-reference-state.json", {
        "id": "V006", "part": "a", "title": "Ideal gas at 298.15 K and the datum pressure: h and s equal the database values",
        "milestone": 1, "target": "thermo.ideal_reference_identity", "input": {},
        "checks": [check(p, 0.0, "identity", ident, "exact by construction (1e-12 relative)", abs_=1e-12) for p in (
            "h literature worst rel", "s literature worst rel", "h hysys worst rel", "s hysys worst rel",
            "h zero-basis worst abs", "s zero-basis worst abs")]})

    hy = "HYSYS V15, owner, 2026-11-13 (VALIDATION 8.1)"
    last = "one unit in the last digit HYSYS displayed"
    # Run 1: HYSYS's critical constants and molar mass as inputs (batch1-filled.csv rows 8 to 11, 53 to 56),
    # blocking at display precision. Run 2: the engine's database (D31: literature constants ship); reported, not
    # blocking, until the owner sets its tolerance (D45; V024 run 2 has its own, D31).
    hysys_constants = {
        "Methane": {"tc": -82.450995 + 273.15, "pc": 4640680.2, "omega": 0.011498400, "molarMass": 16.042900},
        "Water": {"tc": 374.14901 + 273.15, "pc": 22120000.0, "omega": 0.34400001, "molarMass": 18.015100},
    }
    for comp, rows in (
        ("Methane", [("h", -74920.0, 10.0), ("h_mass", -4670e3, 1e3), ("s", 183.5, 0.1), ("s_mass", 11440.0, 10.0)]),
        ("Water", [("h", -286200.0, 100.0), ("h_mass", -15890e3, 10e3), ("s", 53.70, 0.01), ("s_mass", 2981.0, 1.0)])):
        state = "vapour" if comp == "Methane" else "liquid"
        for run, blocking, extra in ((1, True, hysys_constants[comp]), (2, False, {})):
            how = "HYSYS's constants" if run == 1 else "the engine's database"
            write(f"V006b-run{run}-hysys-{comp.lower()}.json", {
                "id": "V006", "part": f"b, run {run}, {comp.lower()}",
                "title": f"{comp} {state} at 25 C, 101.3 kPa, Peng-Robinson with {how}, against HYSYS (SI)",
                "milestone": 1, "target": "thermo.phase_props",
                "input": {"model": {"eos": "PR"}, "components": [dict({"name": comp}, **extra)], "composition": [1.0],
                          "state": {"t": 298.15, "p": 101300.0}},
                "checks": [check(p, v, "black-box", hy, last + ("" if run == 1 else "; run 2 tolerance not set yet (D45)"),
                                 abs_=a, blocking=blocking) for p, v, a in rows]})

    rel = "IAPWS R7-97(2012), Table 35"
    write("V007-water-saturation.json", {
        "id": "V007", "title": "Water saturation pressure and temperature, IAPWS-IF97 Region 4", "milestone": 1,
        "target": "components.vapour_pressure",
        "input": {"component": "Water", "t": [300.0, 500.0, 600.0], "p": [1e5, 1e6, 1e7]},
        "checks": [check(f"psat({fmt_t(t)} K)", p, "exact", rel, "9 printed digits", rel=1e-8)
                   for t, p in ((300.0, 3536.58941), (500.0, 2638897.76), (600.0, 12344314.6))]
        + [check(f"tsat({p} Pa)", t, "exact", "IAPWS R7-97(2012), Table 36", "9 printed digits", rel=1e-8)
           for p, t in ((100000, 372.755919), (1000000, 453.035632), (10000000, 584.149488))]})
    print(f"case files written to {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
