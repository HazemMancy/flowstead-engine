#!/usr/bin/env python3
"""Write the fill-in sheet of HYSYS batch 2: requests R7, R8 and R10 in one sheet with no value asked twice
(DECISIONS D37 item 4, D57, D58).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root, after data/tools/build_components.py:

    python3 -I data/tools/hysys_panel.py

Inputs:  data/tools/hysys_panel.csv        the panel: about 30 compounds across the families, chosen by hand
         data/components.sources.json      dq_flags: compounds the automatic checks flag (added to the panel)
         validation/hysys/2026-11-13-batch1/points.csv   values the owner has already sent (not asked again)
Outputs: docs/hysys/batch2.csv and .tsv    one row per value to read, in the layout of docs/hysys/batch1.csv

Rows: R10 for the panel compounds (all component-view fields and the 25 C, 1 kPa vapour stream); for every other
compound of the engine's database, R7 (heat of formation) and R8 (the same vapour stream: the entropy datum).
Values batch 1 already holds are left out.

HYSYS values are test references for parity only (D25); none becomes an engine constant.
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
TOOLS = os.path.join(ROOT, "data", "tools")
OUT = os.path.join(ROOT, "docs", "hysys")

# The fields of R1 and R6 (docs/HYSYS_REQUESTS.md) with the units batch 1 used, plus the extras the owner sent
# from the same tabs that the engine compares (COSTALD, Rackett, dipole).
FIELDS = [
    ("Molecular weight", "kg/kgmole"),
    ("Critical temperature", "C"),
    ("Critical pressure", "kPa"),
    ("Critical volume", "m3/kgmole"),
    ("Acentricity", "-"),
    ("Normal boiling point", "C"),
    ("Heat of formation (25 C)", "kJ/kgmole"),
    ("Ideal Liq Density", "kg/m3"),
    ("Ideal gas enthalpy coefficient a", "as shown"),
    ("Ideal gas enthalpy coefficient b", "as shown"),
    ("Ideal gas enthalpy coefficient c", "as shown"),
    ("Ideal gas enthalpy coefficient d", "as shown"),
    ("Ideal gas enthalpy coefficient e", "as shown"),
    ("Ideal gas enthalpy coefficient f", "as shown"),
    ("Entropy coefficient g (if shown)", "as shown"),
    ("Units of the enthalpy correlation (H and T)", "text"),
    ("Correlation minimum temperature", "C"),
    ("Correlation maximum temperature", "C"),
    ("COSTALD volume", "m3/kgmole"),
    ("COSTALD (SRK) acentricity", "-"),
    ("Rackett parameter Zra", "-"),
    ("Dipole moment", "Debye"),
]
HEADER = ["Request", "Component", "T [C]", "P [kPa]", "Stream / where", "Property", "Unit", "HYSYS value"]


def json_names(compound_dir):
    """Names of the compounds in the engine's database (the `name` line of each generated TOML file)."""
    out = []
    for f in os.listdir(compound_dir):
        if f.endswith(".toml"):
            for line in open(os.path.join(compound_dir, f), encoding="utf-8"):
                if line.startswith("name = "):
                    out.append(json.loads(line[len("name = "):]))
                    break
    return out


def main():
    panel = list(csv.DictReader(open(os.path.join(TOOLS, "hysys_panel.csv"), encoding="utf-8")))
    ident = {r["name"]: r for r in csv.DictReader(open(os.path.join(TOOLS, "component_list.csv"), encoding="utf-8"))}
    manifest = json.load(open(os.path.join(ROOT, "data", "components.sources.json"), encoding="utf-8"))
    names = [p["name"] for p in panel]
    database = sorted(json_names(os.path.join(ROOT, "data", "compounds")))
    for f in manifest.get("dq_flags", []):
        if f["compound"] not in names:
            names.append(f["compound"])  # every flagged compound joins the panel
    unknown = [n for n in names if n not in ident]
    if unknown:
        raise SystemExit(f"not in component_list.csv: {unknown}")
    have = set()
    for r in csv.DictReader(open(os.path.join(ROOT, "validation", "hysys", "2026-11-13-batch1", "points.csv"), encoding="utf-8")):
        if r["File"] == "batch1-filled.csv" and r["HYSYS value"].strip():
            have.add((r["Component"], r["Property"]))
    rows, complete, seen = [], [], set()
    stream = (("Molar enthalpy", "kJ/kgmole"), ("Molar entropy", "kJ/kgmole-C"), ("Molar heat capacity (Cp)", "kJ/kgmole-C"))
    where = "pure stream, vapour (if HYSYS shows liquid: the lowest pressure at which it shows vapour, in the P column)"

    def add(req, hname, t, p, place, prop, unit):
        if (hname, prop) in have or (hname, prop) in seen:
            return False
        seen.add((hname, prop))
        rows.append([req, hname, t, p, place, prop, unit, ""])
        return True

    for n in names:
        hname = ident[n]["hysys_name"] or n
        added = [add("R10", hname, "", "", "component view", p, u) for p, u in FIELDS]
        added += [add("R10", hname, "25", "1.000", where, p, u) for p, u in stream]
        if not any(added):
            complete.append(n)
    others = [n for n in database if n not in names]
    for n in others:
        hname = ident[n]["hysys_name"] or n
        add("R7", hname, "", "", "component view", "Heat of formation (25 C)", "kJ/kgmole")
        for p, u in stream:
            add("R8", hname, "25", "1.000", where, p, u)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "batch2.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\r\n")
        w.writerow(HEADER)
        w.writerows(rows)
    with open(os.path.join(OUT, "batch2.tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\r\n")
        w.writerow(HEADER)
        w.writerows(rows)
    count = {r: sum(1 for x in rows if x[0] == r) for r in ("R7", "R8", "R10")}
    print(f"batch 2: {len(rows)} rows (R10 {count['R10']}, R7 {count['R7']}, R8 {count['R8']}); panel {len(names)} compounds "
          f"({len(names) - len(panel)} added by the flags), R7/R8 for {len(others)} more; "
          f"already complete from batch 1: {', '.join(complete) or 'none'}")


if __name__ == "__main__":
    main()
