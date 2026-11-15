#!/usr/bin/env python3
"""Write the fill-in sheet of HYSYS request R10, the parity panel (DECISIONS D37 item 4, task DQ-4).

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

Run from the repository root, after data/tools/build_components.py:

    python3 -I data/tools/hysys_panel.py

Inputs:  data/tools/hysys_panel.csv        the panel: about 30 compounds across the families, chosen by hand
         data/components.sources.json      dq_flags: compounds the automatic checks flag (added to the panel)
         validation/hysys/2026-11-13-batch1/points.csv   values the owner has already sent (not asked again)
Outputs: docs/hysys/batch2-R10.csv and .tsv one row per value to read, in the layout of docs/hysys/batch1.csv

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


def main():
    panel = list(csv.DictReader(open(os.path.join(TOOLS, "hysys_panel.csv"), encoding="utf-8")))
    ident = {r["name"]: r for r in csv.DictReader(open(os.path.join(TOOLS, "component_list.csv"), encoding="utf-8"))}
    manifest = json.load(open(os.path.join(ROOT, "data", "components.sources.json"), encoding="utf-8"))
    names = [p["name"] for p in panel]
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
    rows, complete = [], []
    for n in names:
        hname = ident[n]["hysys_name"] or n
        todo = [(p, u) for p, u in FIELDS if (hname, p) not in have]
        if not todo:
            complete.append(n)
        for p, u in todo:
            rows.append(["R10", hname, "", "", "component view", p, u, ""])
        # Ideal-gas probe for the entropy datum (R8 for this compound): one vapour stream at 25 C, 1.000 kPa.
        if (hname, "Molar entropy") not in have:
            for p, u in (("Molar enthalpy", "kJ/kgmole"), ("Molar entropy", "kJ/kgmole-C"), ("Molar heat capacity (Cp)", "kJ/kgmole-C")):
                rows.append(["R10", hname, "25", "1.000", "pure stream, vapour (lowest pressure HYSYS reports vapour if not)", p, u, ""])
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "batch2-R10.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\r\n")
        w.writerow(HEADER)
        w.writerows(rows)
    with open(os.path.join(OUT, "batch2-R10.tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\r\n")
        w.writerow(HEADER)
        w.writerows(rows)
    print(f"R10: {len(names)} compounds ({len(names) - len(panel)} added by the flags), {len(rows)} rows; "
          f"already complete from batch 1: {', '.join(complete) or 'none'}")


if __name__ == "__main__":
    main()
