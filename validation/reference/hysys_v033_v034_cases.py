#!/usr/bin/env python3
"""Generate validation/cases/m2/V033-*.json and V034-*.json from the owner's HYSYS batch-1 readout.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:  python3 -I validation/reference/hysys_v033_v034_cases.py

Inputs: validation/hysys/2026-11-13-batch1/points.csv (R1 constants, R3 sweeps at 1 kPa). Nothing is typed here.
Each case runs in "HYSYS inputs" mode (VALIDATION section 5, cases from batch 1): HYSYS's molecular weight, Tc, Pc,
acentricity, ideal-gas enthalpy polynomial, entropy coefficient and Enthalpy Basis Offset as inputs. Tolerance
(VALIDATION 8.4 / section 5): the larger of 1e-7 relative and one unit in the eighth significant figure, plus
2e-5 of the part proportional to R; at 1 kPa that part is the PR departure, below 0.2 J/mol, so it adds at most
4e-6 and is included as that bound.
"""
import csv
import json
import math
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
POINTS = os.path.join(ROOT, "validation", "hysys", "2026-11-13-batch1", "points.csv")
OUT = os.path.join(ROOT, "validation", "cases", "m2")
NAMES = {"Methane": "Methane", "Ethane": "Ethane", "Propane": "Propane", "H2O": "Water", "Nitrogen": "Nitrogen",
         "CO2": "Carbon dioxide"}
COEF = {"Ideal gas enthalpy coefficient " + k: k for k in "abcdef"}
COEF["Entropy coefficient g (if shown)"] = "g"
R_PART_BOUND = 4e-6
# Nitrogen (D55): enthalpy, Cp and entropy all differ from HYSYS by the same factor, 3.7e-7 of the mass-basis part:
# HYSYS evaluates the nitrogen correlation with a molecular weight of about 28.01299, not the 28.013000 it
# displays. The input stays as displayed; for this compound the band adds 5e-7 of the mass-basis part (MW times
# the polynomial's H, Cp or s at that temperature), the part the factor acts on.
MASS_REL = {"Nitrogen": 5e-7}
REASON = {"Nitrogen": "8 displayed figures; HYSYS's nitrogen correlation implies MW 28.01299, 3.7e-7 below the displayed "
                      "28.013000 (D55); plus 2e-5 of the PR departure"}


def mass_part(ig, mw, path, t):
    """MW times HYSYS's mass-basis H, Cp or s (without -R ln P) at T in K."""
    a, b, c, d, e, f, g = (ig[k] for k in "abcdefg")
    if path == "h":
        return mw * (a + b * t + c * t**2 + d * t**3 + e * t**4 + f * t**5)
    if path == "cp":
        return mw * (b + 2 * c * t + 3 * d * t**2 + 4 * e * t**3 + 5 * f * t**4)
    return mw * (b * math.log(t) + 2 * c * t + 1.5 * d * t**2 + 4 / 3 * e * t**3 + 1.25 * f * t**4 + g)


def tol(v, name, mass):
    unit8 = 10.0 ** (math.floor(math.log10(abs(v))) - 7) if v != 0 else 1e-7
    return max(1e-7 * abs(v), unit8) + MASS_REL.get(name, 0.0) * abs(mass) + R_PART_BOUND


def main():
    rows = list(csv.DictReader(open(POINTS, encoding="utf-8")))
    const, sweep = {}, {}
    for r in rows:
        c = r["Component"]
        if r["Request"] == "R1":
            const.setdefault(c, {})[r["Property"]] = r["HYSYS value"]
        elif r["Request"] == "R3":
            key = (float(r["T [C]"]), float(r["P [kPa]"]))
            # Sweep files say "Molar Enthalpy", "Molar Heat Capacity"; the filled sheet "Molar enthalpy", "Molar heat
            # capacity (Cp)" for the same states (identical values, VALIDATION 8.4 item 1). Keep the sweep rows.
            prop = {"molar enthalpy": "h", "molar entropy": "s", "molar heat capacity": "cp",
                    "molar heat capacity (cp)": "cp"}[r["Property"].lower()]
            slot = sweep.setdefault(c, {}).setdefault(key, {})
            if prop not in slot or r["File"] != "batch1-filled.csv":
                slot[prop] = (float(r["HYSYS value"]), r["File"], r["Row"])
    for hname, name in NAMES.items():
        k = const[hname]
        ig = {v: float(k[p]) for p, v in COEF.items()}
        ig["offset"] = float(k["Enthalpy Basis Offset"])
        comp = {"name": name, "tc": float(k["Critical temperature"]) + 273.15, "pc": float(k["Critical pressure"]) * 1e3,
                "omega": float(k["Acentricity"]), "molarMass": float(k["Molecular weight"])}
        model = {"eos": "PR", "kij": []}
        if name == "Water":
            comp["water"] = True
            model["waterAlpha"] = "PR1980_HYSYS"
        states = sorted(sweep[hname])
        inp = {"model": model, "components": [comp], "states": [{"t": t + 273.15, "p": p * 1e3} for t, p in states],
               "hysysIdealGas": ig}
        for vid, props in (("V033", (("h", "h"), ("cp", "cp"))), ("V034", (("s", "s"),))):
            checks = []
            for i, key in enumerate(states):
                for path, prop in props:
                    v, f, row = sweep[hname][key][prop]
                    checks.append({"path": f"{path}[{i}]", "expected": v, "tol": {"abs": tol(v, name, mass_part(ig, comp["molarMass"], path, key[0] + 273.15))}, "tier": "black-box",
                                   "blocking": True,
                                   "source": f"HYSYS V15, owner, 2026-11-13, batch 1 {f} row {row} ({key[0]:g} C, {key[1]:g} kPa)",
                                   "tolReason": REASON.get(name, "8 displayed figures, typed inputs exact; plus 2e-5 of the PR departure (VALIDATION 8.4)")})
            what = "ideal-gas enthalpy and Cp" if vid == "V033" else "ideal-gas entropy (HYSYS datum, VALIDATION 8.5)"
            case = {"id": vid, "part": f"run 1, {name.lower()}",
                    "title": f"PR with HYSYS's constants and correlation, {name}, 1 kPa, {len(states)} temperatures: {what}",
                    "milestone": 2, "target": "thermo.hysys_ideal_gas", "input": inp, "checks": checks}
            fn = os.path.join(OUT, f"{vid}-run1-{name.lower().replace(' ', '-')}.json")
            with open(fn, "w", encoding="utf-8") as fh:
                json.dump(case, fh, indent=2)
                fh.write("\n")
            print(fn, len(checks))


if __name__ == "__main__":
    main()
