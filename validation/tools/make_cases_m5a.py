#!/usr/bin/env python3
"""Validation case files for milestone 5A, plus-fraction characterisation (task M5A-3, D152).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Pedersen, Christensen and Shaikh (2024) [PCS24], read from the page images of the owner's copy and transcribed to
validation/fluids/ (README there). These are the book's own calculated tables, so the cases are consistency checks
(tier exact): the engine must reproduce every printed value within one unit of its last printed digit (D152 Q-B2;
the book's own rounding is not exact at the half-unit level, e.g. the same lump's Tc printed 668.3 and 668.4 in
Table 5.12). Printed misprints are excluded, each with its reason (README).

V065: the split of the Table 5.4 fluid against Table 5.8 (pp. 139-140), SRK, C_max 80, Table 2.3 molar masses to
C45 then Eq. 5.22 (D152 Q-B1).
V066: lumping into three equal-weight C7+ groups against Table 5.9 (p. 141).
V067: the gas of Table 5.11 and the oil of Table 3.6, each split and lumped into three, against the characterised
columns of Table 5.12 (p. 145); their weave in equal molar amounts against the weaved columns; and the identities
of mixing (Eqs. 5.41-5.43) and weaving.

Run from the repository root: python3 -I validation/tools/make_cases_m5a.py
"""
import csv
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m5a")
FLUIDS = os.path.join(ROOT, "validation", "fluids")
BOOK = "Pedersen, Christensen and Shaikh (2024)"
TOL = "one unit of the last printed digit (D152 Q-B2): the book rounds its own computed values, not always exactly"

DB = {"N2": "Nitrogen", "CO2": "Carbon dioxide", "C1": "Methane", "C2": "Ethane", "C3": "Propane",
      "iC4": "Isobutane", "nC4": "N-butane", "iC5": "Isopentane", "nC5": "N-pentane", "C6": "N-hexane"}


def rows(name):
    with open(os.path.join(FLUIDS, name), encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def unit(text):
    """One unit of the last printed digit of a number as printed."""
    t = text.strip().lstrip("-")
    if "." not in t:
        return 1.0
    return 10.0 ** -len(t.split(".")[1])


def fluid(table, name, fraction=None):
    """A fluid of validation/fluids/<table> in the target's input form."""
    defined, scns, plus = [], [], None
    for r in rows(table):
        c = r["component"]
        if c in DB:
            defined.append([DB[c], float(r["mol_percent"])])
        elif c.endswith("+"):
            plus = {"n": int(c[1:-1]), "amount": float(r["mol_percent"]),
                    "molarMass": float(r["molar_mass_g_per_mol"]), "rho15": float(r["density_g_per_cm3_15C"])}
        else:
            scns.append({"n": int(c[1:]), "amount": float(r["mol_percent"]),
                         "molarMass": float(r["molar_mass_g_per_mol"]),
                         "rho15": float(r["density_g_per_cm3_15C"])})
    f = {"name": name, "defined": defined, "scns": scns, "plus": plus}
    if fraction is not None:
        f["fraction"] = fraction
    return f


def check(path, printed, source, reason=TOL, tier="exact"):
    return {"path": path, "expected": float(printed), "tol": {"abs": unit(printed)}, "tier": tier,
            "blocking": True, "source": source, "tolReason": reason}


def write(name, case):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(case, fh, indent=2)
        fh.write("\n")


def base_input(fluids, groups=None, blend=None):
    inp = {"fluids": fluids, "cMax": 80, "molarMass": "table-2.3-then-eq-5.22", "eos": "srk"}
    if groups is not None:
        inp["groups"] = groups
    if blend is not None:
        inp["blend"] = blend
    return inp


def v065():
    src = f"{BOOK} Table 5.8"
    checks = []
    excluded = []
    for r in rows("pedersen-2024-table-5.8.csv"):
        c = r["component"]
        if c in DB:
            continue
        n = int(c[1:])
        page = r["page"]
        s = f"{src}, p. {page}"
        if n >= 20:
            if "mol%" in r["note"]:
                excluded.append(f"{c} mol% {r['mol_percent']} ({r['note']})")
            else:
                checks.append(check(f"{c}.molPercent", r["mol_percent"], s))
            checks.append(check(f"{c}.molarMass", r["molar_mass_g_per_mol"], s))
            checks.append(check(f"{c}.rho15", r["density_g_per_cm3_15C"], s))
        checks.append(check(f"{c}.tcC", r["tc_C"], s))
        checks.append(check(f"{c}.pcBar", r["pc_bar"], s))
        checks.append(check(f"{c}.omega", r["acentric_factor"], s))
    write("V065-pedersen-split-table-5.8.json", {
        "id": "V065",
        "title": "Pedersen plus-fraction split of the Table 5.4 gas condensate (C20+ to C80, SRK) against Table 5.8: "
                 "mol %, M, density, Tc, Pc, omega within one unit of the last printed digit. Excluded misprints: "
                 + "; ".join(excluded),
        "milestone": 5,
        "target": "characterisation.fluid",
        "input": base_input([fluid("pedersen-2024-table-5.4.csv", "table-5.4")]),
        "checks": checks,
    })


def v066():
    src = f"{BOOK} Table 5.9, p. 141"
    checks = []
    for r in rows("pedersen-2024-table-5.9.csv"):
        c = r["component"]
        name = DB.get(c, c)
        checks.append(check(f"{name}.weightPercent", r["weight_percent"], src))
        if c in DB:
            continue
        checks.append(check(f"{name}.molPercent", r["mol_percent"], src))
        checks.append(check(f"{name}.tcK", r["tc_K"], src))
        checks.append(check(f"{name}.pcBar", r["pc_bar"], src))
        checks.append(check(f"{name}.omega", r["acentric_factor"], src))
    write("V066-pedersen-lumping-table-5.9.json", {
        "id": "V066",
        "title": "Equal-weight lumping of the characterised Table 5.4 fluid into three C7+ groups against Table 5.9: "
                 "mol %, weight %, Tc, Pc, omega (Eqs. 5.29-5.31; weight % of the defined compounds with the "
                 "engine's molar masses)",
        "milestone": 5,
        "target": "characterisation.fluid",
        "input": base_input([fluid("pedersen-2024-table-5.4.csv", "table-5.4")], groups=3),
        "checks": checks,
    })


# Table 5.12 rows -> engine names. The gas's heaviest lump is printed "C12-C42"; with C_max 80 the engine's lump is
# C12-C80 (C_max 42 gives the same numbers to the printed digits).
GAS = {"C7-C8(gas)": "C7-C8", "C9-C11(gas)": "C9-C11", "C12-C42(gas)": "C12-C80"}
OIL = {"C7-C13(oil)": "C7-C13", "C14-C26(oil)": "C14-C26", "C27-C80(oil)": "C27-C80"}
# The oil's omega column is printed three rows high: its values stand on the gas-lump rows.
OIL_OMEGA = {"C7-C13(oil)": "C7-C8(gas)", "C14-C26(oil)": "C9-C11(gas)", "C27-C80(oil)": "C12-C42(gas)"}


def v067():
    t = {r["component"]: r for r in rows("pedersen-2024-table-5.12.csv")}
    src = f"{BOOK} Table 5.12, p. 145"
    note_omega = "; the oil's omega column is printed three rows high (read from the row three above)"
    for label, table, cols, names in (("gas", "pedersen-2024-table-5.11.csv", "gas", GAS),
                                      ("oil", "pedersen-2024-table-3.6.csv", "oil", OIL)):
        checks = []
        for c, r in t.items():
            if c in DB:
                checks.append(check(f"{DB[c]}.molPercent", r[f"{cols}_mol_percent"], src))
            elif c in names:
                e = names[c]
                checks.append(check(f"{e}.molPercent", r[f"{cols}_mol_percent"], src))
                checks.append(check(f"{e}.tcK", r[f"{cols}_tc_K"], src))
                checks.append(check(f"{e}.pcBar", r[f"{cols}_pc_bar"], src))
                if cols == "oil":
                    checks.append(check(f"{e}.omega", t[OIL_OMEGA[c]]["oil_omega"], src + note_omega))
                else:
                    checks.append(check(f"{e}.omega", r["gas_omega"], src))
        source_table = "Table 5.11, p. 144" if label == "gas" else "Table 3.6, p. 56"
        write(f"V067-pedersen-{label}-table-5.12.json", {
            "id": "V067",
            "part": f"{label}, characterised and lumped",
            "title": f"The {label} of {BOOK} {source_table}, split (SRK, C_max 80) and lumped into three, against "
                     "the characterised columns of Table 5.12",
            "milestone": 5,
            "target": "characterisation.fluid",
            "input": base_input([fluid(table, label)], groups=3),
            "checks": checks,
        })
    checks = []
    for c, r in t.items():
        if c in DB:
            checks.append(check(f"{DB[c]}.molPercent", r["weaved_mol_percent"], src))
            continue
        e = (f"{GAS[c]} [gas]" if c in GAS else f"{OIL[c]} [oil]")
        checks.append(check(f"{e}.molPercent", r["weaved_mol_percent"], src))
        checks.append(check(f"{e}.tcK", r["weaved_tc_K"], src))
        checks.append(check(f"{e}.pcBar", r["weaved_pc_bar"], src))
        checks.append(check(f"{e}.omega", r["weaved_omega"], src))
    fluids = [fluid("pedersen-2024-table-5.11.csv", "gas", 0.5), fluid("pedersen-2024-table-3.6.csv", "oil", 0.5)]
    write("V067-pedersen-weave-table-5.12.json", {
        "id": "V067",
        "part": "weave",
        "title": "Gas of Table 5.11 weaved with oil of Table 3.6 in equal molar amounts, three C7+ pseudo-components "
                 "each, against the weaved columns of Table 5.12",
        "milestone": 5,
        "target": "characterisation.fluid",
        "input": base_input(fluids, groups=3, blend="weave"),
        "checks": checks,
    })
    ident = "identity of the construction; rounding only"
    write("V067-blend-identities.json", {
        "id": "V067",
        "part": "identities",
        "title": "Mixing (Eqs. 5.41-5.43) and weaving identities on the Table 5.11 gas and Table 3.6 oil: weave = "
                 "fractions times each fluid's own pseudo-components; a fluid mixed with itself is itself; mixed "
                 "and weaved blends carry the same mass per mole; mixing conserves the moles of every SCN",
        "milestone": 5,
        "target": "characterisation.blend_identities",
        "input": base_input(fluids, groups=3),
        "checks": [
            {"path": p, "expected": 0.0, "tol": {"abs": a}, "tier": "identity", "blocking": True,
             "source": "Pedersen et al. (2024) section 5.5, p. 144-145", "tolReason": ident}
            for p, a in (("weave.maxDeviation", 1e-14), ("selfMix.maxDeviation", 1e-12),
                         ("mixVsWeave.molarMassRelative", 1e-13), ("mix.scnMolesConserved", 1e-15))
        ],
    })


if __name__ == "__main__":
    v065()
    v066()
    v067()
