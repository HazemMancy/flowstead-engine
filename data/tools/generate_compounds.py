#!/usr/bin/env python3
"""Generate data/compounds/*.toml and data/SOURCES.toml from data/components.csv (task M1-5), plus the owner
exceptions of DECISIONS D26, D27, D31 from the HYSYS batch-1 readout, and write docs/DATA_COVERAGE.md.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root, after data/tools/build_components.py:

    python3 -I data/tools/generate_compounds.py

The generated files are checked by crates/components/build.rs on the next cargo build (DECISIONS D34): a value
without an allowed source fails the build. Nothing is typed in here: every number comes from components.csv or
from the owner's batch-1 files (water's vapour-pressure equation is named here; its coefficients are in
crates/components/src/vp.rs).
"""
import csv
import json
import math
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DATA = os.path.join(ROOT, "data")
BATCH1 = os.path.join(ROOT, "validation", "hysys", "2026-11-13-batch1")
BATCH2 = os.path.join(ROOT, "validation", "hysys", "2026-11-15-batch2")

# The owner exceptions, by property: (compound names, how the value is obtained). Must match OWNER_EXCEPTIONS in
# crates/components/build/datafile.rs; the build refuses anything else.
EXC_DENSITY = ["Methane", "Ethylene", "Nitrogen", "Oxygen", "Argon", "Hydrogen", "Helium", "Carbon monoxide"]
EXC_BATCH1 = ["Methane", "Ethane", "Propane", "Water", "Nitrogen", "Carbon dioxide"]

REQUIRED = [("molar_mass", "mw_kg_per_kmol", "kg/kmol"), ("tc", "tc_K", "K"), ("pc", "pc_Pa", "Pa"), ("omega", "omega", "-")]
OPTIONAL = [("vc", "vc_m3_per_mol", "m3/mol"), ("tb", "tb_K", "K"), ("tm", "tm_K", "K"), ("hf_ig_298", "hf_ig_298_J_per_mol", "J/mol"),
            ("s_ig_298", "s_ig_298_1bar_J_per_mol_K", "J/mol/K")]


# Literature values the open sources lack (Q12; owner's digest of 2026-11-15, DECISIONS D76): the papers' Tc, Pc and
# Vc (data/literature/critical-constants.csv), acentric factors from their vapour-pressure equations
# (data/literature/acentric-factors.csv, data/tools/q12_omega.py) and molar masses from the formula
# (data/q12_molar_mass.csv, data/tools/q12_molar_mass.py). They fill only empty cells.
LIT = os.path.join(DATA, "literature")
PAPERS = {
    "ambrose-tsonopoulos-1995": "Ambrose, D., Tsonopoulos, C. Vapor-liquid critical properties of elements and compounds. 2. Normal alkanes. J. Chem. Eng. Data 40 (1995) 531-546",
    "tsonopoulos-ambrose-1996": "Tsonopoulos, C., Ambrose, D. Vapor-liquid critical properties of elements and compounds. 6. Unsaturated aliphatic hydrocarbons. J. Chem. Eng. Data 41 (1996) 645-656",
    "daubert-1996": "Daubert, T. E. Vapor-liquid critical properties of elements and compounds. 5. Branched alkanes and cycloalkanes. J. Chem. Eng. Data 41 (1996) 365-372",
    "kudchadker-ambrose-tsonopoulos-2001": "Kudchadker, A. P., Ambrose, D., Tsonopoulos, C. Vapor-liquid critical properties of elements and compounds. 7. Oxygen compounds other than alkanols and cycloalkanols. J. Chem. Eng. Data 46 (2001) 457-479",
    "tsonopoulos-ambrose-2001": "Tsonopoulos, C., Ambrose, D. Vapor-liquid critical properties of elements and compounds. 8. Organic sulfur, silicon, and tin compounds (C + H + S, Si, and Sn). J. Chem. Eng. Data 46 (2001) 480-485",
    "vonniederhausern-wilson-giles-2006": "VonNiederhausern, D. M., Wilson, G. M., Giles, N. F. Critical point and vapor pressure measurements for 17 compounds by a low residence time flow method. J. Chem. Eng. Data 51 (2006) 1990-1995",
    "steele-chirico-knipmeyer-nguyen-1997": "Steele, W. V., Chirico, R. D., Knipmeyer, S. E., Nguyen, A. Vapor pressure, heat capacity, and density along the saturation line: measurements for ... sulfolane ... J. Chem. Eng. Data 42 (1997) 1021-1036",
    "herrig-2018": "Herrig, S. New Helmholtz-energy equations of state for pure fluids and CCS-relevant mixtures. Dissertation, Ruhr-Universitat Bochum, 2018 (open access, hss-opus.ub.ruhr-uni-bochum.de, docId 6284), Table 5.6; Tc measured by Teja and Rosenthal (1991)",
    "ambrose-walton-1989": "Ambrose, D., Walton, J. Vapour pressures up to their critical temperatures of normal alkanes and 1-alkanols. Pure Appl. Chem. 61 (1989) 1395-1403, Table 1",
    "scott-et-al-1945": "Scott, R. B., Meyers, C. H., Rands, R. D., Brickwedde, F. G., Bekkedahl, N. Thermodynamic properties of 1,3-butadiene in the solid, liquid, and vapor states. J. Res. Natl. Bur. Stand. 35 (1945) 39-85 (RP1661), Eq. 4; US government work",
    "willingham-et-al-1945": "Willingham, C. B., Taylor, W. J., Pignocco, J. M., Rossini, F. D. Vapor pressures and boiling points of some paraffin, alkylcyclopentane, alkylcyclohexane, and alkylbenzene hydrocarbons. J. Res. Natl. Bur. Stand. 35 (1945) 219-244 (RP1670), Table 3; US government work",
    "seshadri-viswanath-kuloor-1968": "Seshadri, D. N., Viswanath, D. S., Kuloor, N. R. Thermodynamic properties of carbon disulphide. J. Indian Inst. Sci. 50(4) (1968) 295",
}


def literature():
    """name -> {column: (value, source id, note, grade)} for the empty cells the literature fills."""
    out = {}
    for r in csv.DictReader(open(os.path.join(LIT, "critical-constants.csv"), encoding="utf-8")):
        where = f"{r['where']}; owner's transcription, 2026-11-15 (D76)"
        def u(k, unit):
            if r[k] == "ESTIMATED":
                return "; estimated by the authors"
            return f"; uncertainty +/-{r[k]} {unit}" if r[k] else ""
        cells = {"tc_K": (float(r["tc_K"]), r["source_id"], where + u("u_tc_K", "K"), r["grade"]),
                 "pc_Pa": (float(r["pc_MPa"]) * 1e6, r["source_id"], where + u("u_pc_MPa", "MPa"), r["grade"])}
        if r["vc_cm3_per_mol"]:
            cells["vc_m3_per_mol"] = (float(r["vc_cm3_per_mol"]) * 1e-6, r["source_id"], where, r["grade"])
        out[r["name"]] = cells
    for r in csv.DictReader(open(os.path.join(LIT, "acentric-factors.csv"), encoding="utf-8")):
        out.setdefault(r["name"], {})["omega"] = (float(r["omega"]), r["source_id"], r["note"] + " (data/tools/q12_omega.py; D76)", r["grade"])
    for r in csv.DictReader(open(os.path.join(DATA, "q12_molar_mass.csv"), encoding="utf-8")):
        if r["name"] in out and r["formula"]:
            # The formula only (Wikidata identifies it from the CAS number); the molar mass is computed from it with
            # the CIAAW table below, as for every compound (D78).
            out[r["name"]]["formula"] = r["formula"]
            out[r["name"]]["formula_source"] = r["formula_source"]
    return out


def nist_tb_agreements():
    """Compounds whose Tb agrees with the NIST WebBook (NIST SRD 69) within the check's tolerance, from the
    cross-source table of data/components_check.md (DQ-1, D57): name -> the table's row."""
    out = {}
    for line in open(os.path.join(DATA, "components_check.md"), encoding="utf-8"):
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) >= 7 and cells[1] == "tb" and cells[2] == "NIST WebBook":
            diff, tol = float(cells[5].split()[0]), float(cells[6])
            if abs(diff) <= tol:
                out[cells[0]] = f"{cells[4]} K, difference {cells[5]}, tolerance {cells[6]} K"
    return out


def regrade_tb(row, nist_tb):
    """D81 (owner's ruling 3 on the grades): Wikidata is not a confirming source. A reference-equation Tb is
    'single source' with the label "reference equation" in its note, and 'verified' (cross-checked) only where a
    cited paper or NIST SRD agrees."""
    src = row["tb_K_source"]
    if not row["tb_K"] or not (src.startswith("CoolProp") or src.startswith("IAPWS")):
        return
    label = "reference equation (CoolProp 8.0.0)" if src.startswith("CoolProp") else "reference equation (IAPWS-95)"
    if row["name"] in nist_tb:
        row["tb_K_grade"] = "verified"
        why = f"cross-checked: NIST WebBook (NIST SRD 69) Tboil {nist_tb[row['name']]}"
    else:
        row["tb_K_grade"] = SINGLE
        why = "no cited paper or NIST SRD value to cross-check (Wikidata is not a confirming source, D81)"
    if "; graded:" not in src:
        row["tb_K_source"] = f"{src}; graded: {label}, {why}"


def overrides():
    """name -> {column: (value, source id, note, grade)}: values the owner ruled to replace a source's (D81; e.g.
    propylene glycol's measured critical point in place of its reference equation's). Unlike the overlay above,
    these replace a filled cell."""
    out = {}
    for r in csv.DictReader(open(os.path.join(LIT, "critical-overrides.csv"), encoding="utf-8")):
        col = r["column"]
        # A row with no value adds its note to the cell's provenance (a cross-check, D86); a Cp column keeps its
        # text (form, range, coefficients); the rest are numbers.
        if r["value"] == "":
            value = None
        elif col.startswith("cp_"):
            value = r["value"]
        else:
            value = float(r["value"])
        out.setdefault(r["name"], {})[col] = (value, r["source_id"], r["note"], r["grade"])
    return out


def tiers(comp_dir, written, rows):
    """DATA_COVERAGE sections of the owner's rulings on D81: the incomplete tier, the compounds with only HYSYS's
    heat of formation and entropy (refused on the literature reference set), and where each Tb comes from. Read
    back from the compound files just written, so the lists are those the engine's build sees."""
    def sections(name):
        fname = "".join(ch if ch.isalnum() else "-" for ch in name.lower()).strip("-") + ".toml"
        text = open(os.path.join(comp_dir, fname), encoding="utf-8").read()
        return {line.strip("[]") for line in text.splitlines() if line.startswith("[")}, text
    incomplete, hysys_only, tb_rows = [], [], []
    for name in written:
        sec, text = sections(name)
        if "cp_ig" not in sec:
            incomplete.append((name, "ideal-gas heat capacity"))
        elif not ({"hf_ig_298", "hf_ig_298_hysys"} & sec):
            incomplete.append((name, "ideal-gas heat of formation"))
        elif not ({"s_ig_298", "s_ig_datum_hysys"} & sec):
            incomplete.append((name, "ideal-gas entropy at 298.15 K"))
        missing_lit = [k for k, lit in (("Hf", "hf_ig_298"), ("S", "s_ig_298")) if lit not in sec]
        if "cp_ig" in sec and missing_lit:
            hysys_only.append((name, " and ".join(missing_lit)))
        if "tb" in sec:
            src = text.split("[tb]", 1)[1].split('source = "', 1)[1].split('"', 1)[0]
            tb_rows.append((name, src))
    by_name = {r["name"]: r for r in rows}
    no_tb = [(n, by_name[n]["tb_K_source"]) for n in written if n not in dict(tb_rows)]
    doc = ["", "## Incomplete tier (D81, owner's ruling 1)", "",
           "TP flashes and VLE only. Enthalpy, entropy, PH, PS and energy balances are refused, naming the compound and "
           "the missing property; never a zero or a default. Not offered in the app's component picker "
           "(`Database::picker`). A `solve` stream fixed by T and P or by a vapour fraction reports T, P, vapour "
           "fraction and density, with H, S and Cp as `missingData` reasons (ruling B).", "",
           "| Compound | Missing |", "|---|---|"]
    doc += [f"| {n} | {m} |" for n, m in incomplete]
    doc += ["", "## Literature reference set: HYSYS values only (D81, owner's ruling A)", "",
            "These compounds have HYSYS's heat of formation and entropy datum (owner exceptions, D27, D66), which the "
            "default HYSYS-parity basis uses, but no class A value. On `ReferenceSet::Literature` they are refused, "
            "naming the value and that it is available on the default basis. Class A sources are proposed in D81 for "
            "the owner's approval; nothing ships before it.", "",
            "| Compound | No class A value for |", "|---|---|"]
    doc += [f"| {n} | {m} |" for n, m in hysys_only]
    doc += ["", "## Normal boiling points (D81, owner's ruling 3)", "",
            "Wikidata may identify a formula or a CAS number and point to a paper, never supply a value. Every Tb comes "
            "from a reference equation of state (computed) or a primary paper.", "",
            "| Source of Tb | Compounds |", "|---|---|"]
    by_src = {}
    for n, src in tb_rows:
        by_src.setdefault(src, []).append(n)
    doc += [f"| {src} | {', '.join(ns)} |" for src, ns in sorted(by_src.items())]
    doc += ["", "No Tb (none citable, or no normal boiling point):", ""]
    doc += [f"- {n}: {why}" for n, why in no_tb]
    return doc


# Molar mass (DATA_SOURCES section 3, class A): computed from the formula with the IUPAC standard atomic weights,
# CIAAW abridged table 2024 (based on "Atomic Weights 2021", Prohaska et al., Pure Appl. Chem. 94 (2022) 573-600, with
# the 2024 revisions; data/atomic_weights/ciaaw-abridged-2024.csv, read from ciaaw.org on 2026-11-15). The value a
# fluid source gives stays in data/components.csv for the cross-check (D78).
CIAAW_CSV = os.path.join(DATA, "atomic_weights", "ciaaw-abridged-2024.csv")


def ciaaw():
    return {r["symbol"]: float(r["abridged_standard_atomic_weight"]) for r in csv.DictReader(open(CIAAW_CSV, encoding="utf-8"))}


def formula_mass(formula, w):
    import re
    if not formula or not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", formula):
        return None
    total = 0.0
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        if el not in w:
            return None
        total += w[el] * (int(n) if n else 1)
    return total


def source_id(text):
    if text.startswith("CIAAW:"):
        return "ciaaw-2024"
    if text.startswith("LIT:"):
        return text.split(":", 2)[1]
    for prefix, sid in (("NASA Glenn", "nasa-glenn-thermo-inp"), ("CoolProp", "coolprop"), ("IAPWS", "iapws-95"),
                        ("Wikidata", "wikidata")):
        if text.startswith(prefix):
            return sid
    raise SystemExit(f"no source id for '{text}'")


HT79_CSV = os.path.join(DATA, "liquid_density", "hankinson-thomson-1979-table6.csv")
# Not taken from Table 6: hydrogen and helium were correlated with temperature-dependent critical constants
# (Prausnitz and Chueh), which the engine does not use (DECISIONS D51).
# The glycols: Table 6 is 8 to 19 % off their measured densities (D180); V* comes from one density (density.rs).
HT79_SKIP = ["Hydrogen", "Helium", "Ethylene glycol", "Diethylene glycol", "Triethylene glycol"]
# Chung association factor kappa (D141 Q9: the published table only; D143): Chung et al. (1988) Table I, transcribed
# from the page image (the same values as Chung et al. 1984, Table I).
CHUNG_KAPPA_CSV = os.path.join(DATA, "transport", "chung-1988-table1-kappa.csv")
# Gas-phase dipole moments (D153): Nelson, Lide and Maryott, NSRDS-NBS 10 (1967), section 7 table, transcribed from
# the page images. Values in debye with the report's accuracy class; class S is zero by symmetry. Compounds the report
# lacks, or gives only as a bound or a questionable (Q) value, have no dipole (D153 Q-D1 to Q-D3).
NSRDS_DIPOLE_CSV = os.path.join(DATA, "transport", "nsrds-nbs10-dipoles.csv")
NSRDS_CLASS = {"A": "+-1 % (+-0.01 D below 1 D)", "B": "+-2 % (+-0.02 D below 1 D)", "C": "+-5 % (+-0.05 D below 1 D)",
               "D": "+-10 % (+-0.10 D below 1 D)", "S": "zero by molecular symmetry"}
# Water: the paper fits V* and the acentric factor together for COSTALD (p. 658); Table 6 prints the SRK value.
HT79_WATER = (43.5669e-3, -0.65445)


def ht79_table():
    """Hankinson and Thomson (1979) Table 6 by lower-case compound name."""
    return {r["compound"].lower(): r for r in csv.DictReader(open(HT79_CSV, encoding="utf-8"))}


def q(s):
    return json.dumps(s, ensure_ascii=True)


def f(x):
    return repr(float(x))


def hysys_readout():
    """batch1-filled.csv values by (HYSYS component name, property)."""
    rows = list(csv.DictReader(open(os.path.join(BATCH1, "points.csv"), encoding="utf-8")))
    out = {}
    for r in rows:
        if r["File"] == "batch1-filled.csv":
            out[(r["Component"], r["Property"])] = (r["HYSYS value"], int(r["Row"]))
    return out


def hysys_entropy_datum(hy, name):
    """s_ig(298.15 K, 1 kPa) as HYSYS computes it (VALIDATION 8.5, DECISIONS D28):
    MW [b ln T + 2 c T + (3/2) d T^2 + (4/3) e T^3 + (5/4) f T^4 + g], coefficients of the readout's mass-enthalpy
    polynomial (kJ/kg, T in K), g its entropy coefficient."""
    k = {x: float(hy[(name, f"Ideal gas enthalpy coefficient {x}")][0]) for x in "bcdef"}
    g = float(hy[(name, "Entropy coefficient g (if shown)")][0])
    mw = float(hy[(name, "Molecular weight")][0])
    T = 298.15
    return mw * (k["b"] * math.log(T) + 2 * k["c"] * T + 1.5 * k["d"] * T ** 2 + 4 / 3 * k["e"] * T ** 3
                 + 1.25 * k["f"] * T ** 4 + g)


def r7_values():
    """HYSYS batch 2 R7 (owner's ruling D66 item 4), by CAS: heat of formation (kJ/kgmole) and the D31 entropy
    datum from R7's polynomial by the D28 formula (as hysys_entropy_datum). The R7 entry of each compound is the
    one whose CAS (the checklist's, else HYSYS's) is the compound's; R134a's older duplicate entry (1112-F-C2) has
    no CAS and is not used. R134a and SO2 have stale Enthalpy Basis Offset cells (D62); neither value here uses
    the offset."""
    summary = list(csv.DictReader(open(os.path.join(BATCH2, "raw", "batch2-R7-components.csv"), encoding="utf-8")))
    cas_of = {r["HYSYS name"]: (r["CAS (Fable list)"] or r["CAS (HYSYS)"]) for r in summary}
    vals = {}
    for r in csv.DictReader(open(os.path.join(BATCH2, "raw", "hysys-archive-batch2.csv"), encoding="utf-8")):
        name, tab, field = r["Component (HYSYS name)"], r["Tab"], r["Field"]
        d = vals.setdefault(name, {})
        if tab == "Critical" and field == "Molecular Weight":
            d["mw"] = float(r["Value"])
        elif field == "Heat of Form (25 C) [kJ/kgmole]":
            d["hf"] = r["Value"]
            d["hf_row"] = r["#"]
        elif tab.startswith("TDep IdealH") and field.startswith("coeff ") and field[-1] in "bcdefg":
            d[field[-1]] = float(r["Value"])
    out = {}
    T = 298.15
    for name, d in vals.items():
        cas = cas_of.get(name, "")
        if not cas or not all(k in d for k in ("mw", "hf", "b", "c", "d", "e", "f", "g")):
            continue
        datum = d["mw"] * (d["b"] * math.log(T) + 2 * d["c"] * T + 1.5 * d["d"] * T ** 2 + 4 / 3 * d["e"] * T ** 3
                           + 1.25 * d["f"] * T ** 4 + d["g"])
        out[cas] = {"hysys_name": name, "hf": d["hf"], "hf_row": d["hf_row"], "datum": datum}
    return out


def chung_kappa_table():
    """Compound name (lower case) -> (kappa, where)."""
    return {r["compound"].lower(): (float(r["kappa"]), r["where"])
            for r in csv.DictReader(open(CHUNG_KAPPA_CSV, encoding="utf-8"))}


def nsrds_dipole_table():
    """CAS -> (debye, note). The class letter is followed by i where the report flags conformers (p. 2)."""
    out = {}
    for r in csv.DictReader(open(NSRDS_DIPOLE_CSV, encoding="utf-8")):
        cls = r["class"]
        acc = NSRDS_CLASS[cls[0]] + ("; i: possible conformers" if cls.endswith("i") else "")
        note = (f"NSRDS-NBS 10 (1967) p. {r['page']}, section 7 table, row {r['row']} ({r['formula']}, {r['nsrds_name']}); "
                f"accuracy class {cls}: {acc}")
        out[r["cas"]] = (float(r["debye"]), note)
    return out


def sources_toml(manifest):
    s = manifest["sources"]
    nasa, cp = s["nasa"], s["coolprop"]
    entries = [
        ("nasa-glenn-thermo-inp", f"McBride, B. J., Zehe, M. J., Gordon, S. NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species. NASA TP-2002-211556 (2002); thermo.inp of NASA CEA as updated in the repository",
         "dataset", "A", nasa["licence"], f"{nasa['repository']} {nasa['path']}, commit {nasa['commit']} ({nasa['commit_date']})", manifest["run"][:10], nasa["repository"]),
        ("coolprop", "Bell, I. H., Wronski, J., Quoilin, S., Lemort, V. Ind. Eng. Chem. Res. 53 (2014) 2498-2508, and the reference equation of state of each fluid (named in each value's note)",
         "software", "A", "MIT", f"CoolProp {cp['version']} (pip package)", manifest["run"][:10], "http://www.coolprop.org"),
        ("iapws-95", "IAPWS R6-95(2018), Revised Release on the IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance; Wagner, W., Pruss, A., J. Phys. Chem. Ref. Data 31 (2002) 387-535",
         "release", "A", "IAPWS releases are free to use with citation", f"evaluated with CoolProp {cp['version']} (MIT)", manifest["run"][:10], "http://www.iapws.org/relguide/IAPWS-95.html"),
        ("iapws-if97", "IAPWS R7-97(2012), Revised Release on the IAPWS Industrial Formulation 1997 for the Thermodynamic Properties of Water and Steam; Wagner, W. et al., J. Eng. Gas Turbines Power 122 (2000) 150-182",
         "release", "A", "IAPWS releases are free to use with citation", "equations and coefficients typed from the release (section 8, Table 34)", "2026-11-13", "http://www.iapws.org/relguide/IF97-Rev.html"),
        ("wikidata", "Wikidata, the free knowledge base (query.wikidata.org); the item of each value is named in its note",
         "dataset", "A", "CC0 1.0", "Wikidata SPARQL endpoint", manifest["run"][:10], "https://www.wikidata.org"),
        ("hankinson-thomson-1979", "Hankinson, R. W., Thomson, G. H. A new correlation for saturated densities of liquids and their mixtures. AIChE J. 25 (1979) 653-663, Table 6 (characteristic volume, SRK acentric factor, Rackett compressibility)",
         "journal", "A", "published values, cited (DATA_SOURCES section 5: correlations and their parameters from the journal article)",
         "data/liquid_density/hankinson-thomson-1979-table6.csv, transcribed by the owner from the article, 2026-11-14", "2026-11-14", "https://doi.org/10.1002/aic.690250412"),
        ("chung-1988", "Chung, T. H., Ajlan, M., Lee, L. L., Starling, K. E. Generalized multiparameter correlation for nonpolar and polar fluid transport properties. Ind. Eng. Chem. Res. 27 (1988) 671-679, Table I (association factor kappa)",
         "journal", "A", "published values, cited (DATA_SOURCES section 5: correlations and their parameters from the journal article)",
         "data/transport/chung-1988-table1-kappa.csv, transcribed from the page image (M5-1, D143), 2026-11-25", "2026-11-25", ""),
        ("nsrds-nbs-10", "Nelson, R. D., Lide, D. R., Maryott, A. A. Selected Values of Electric Dipole Moments for Molecules in the Gas Phase. NSRDS-NBS 10, National Bureau of Standards (1967), section 7 (table of selected dipole moments)",
         "release", "A", "US Government work, public domain in the US; values cited (the report is not stored)",
         "data/transport/nsrds-nbs10-dipoles.csv, transcribed from the page images (D153), 2026-12-09", "2026-12-09", ""),
        ("owner-hysys-v15-batch1", "HYSYS V15 readout, batch 1: Aspen HYSYS V15 (41.0.0.842) values read by the owner, 2026-11-13 (validation/hysys/2026-11-13-batch1)",
         "owner-readout", "owner-exception", "owner-approved exception, DECISIONS D26, D27, D31; only the pairs the build whitelists",
         "validation/hysys/2026-11-13-batch1/raw/batch1-filled.csv", "2026-11-13", ""),
        ("owner-hysys-v15-batch2", "HYSYS V15 readout, batch 2 (R7): Aspen HYSYS V15 component views read by the owner, 2026-11-15 (validation/hysys/2026-11-15-batch2); entropy datums derived from the R7 coefficients (D66), checked against R8",
         "owner-readout", "owner-exception", "owner-approved exception, DECISIONS D27, D31, D66 item 4; only the pairs the build whitelists",
         "validation/hysys/2026-11-15-batch2/raw/hysys-archive-batch2.csv", "2026-11-15", ""),
    ]
    for sid, cit in PAPERS.items():
        entries.append((sid, cit, "journal", "A", "published values, cited (DATA_SOURCES section 5); the paper is not stored",
                        "data/literature/, transcribed by the owner from the paper, 2026-11-15", "2026-11-15", ""))
    # D149 (critical-constants audit, 2026-12-08): IUPAC Part 4, and the n-eicosane Vc estimate from Part 2's series.
    entries.append(("gude-teja-1995", "Gude, M., Teja, A. S. Vapor-liquid critical properties of elements and compounds. 4. Aliphatic alkanols. J. Chem. Eng. Data 40 (1995) 1025-1036, Table 1 (p. 1027)",
                    "journal", "A", "published values, cited (DATA_SOURCES section 5); the paper is not stored",
                    "data/literature/critical-overrides.csv, transcribed from the page image (task D149), 2026-12-08", "2026-12-08", "https://doi.org/10.1021/je00021a001"))
    entries.append(("at95-vc-extrapolation-d149", "Estimate: quadratic in the carbon number fitted to the Vc of n-octane to n-hexadecane in Ambrose, D., Tsonopoulos, C., J. Chem. Eng. Data 40 (1995) 531-546, Table 1 (p. 532), evaluated at n = 20 (data/tools/d149_constants.py; out-of-sample n-C17 +0.40 %, n-C18 -0.70 %)",
                    "journal", "A", "derived by the engine from published values, cited (DATA_SOURCES section 5)",
                    "data/tools/d149_constants.py (task D149), 2026-12-08", "2026-12-08", ""))
    entries.append(("ciaaw-2024", "IUPAC Commission on Isotopic Abundances and Atomic Weights (CIAAW): Abridged Standard Atomic Weights 2024, based on Prohaska, T. et al., Standard atomic weights of the elements 2021 (IUPAC Technical Report), Pure Appl. Chem. 94 (2022) 573-600, with the 2024 revisions; molar masses computed from the formula",
                    "dataset", "A", "published values, free to use with citation", "data/atomic_weights/ciaaw-abridged-2024.csv, read from https://www.ciaaw.org/abridged-atomic-weights.htm", "2026-11-15", "https://www.ciaaw.org"))
    # Transport-property sources of task M5-4 (D145), as that task wrote them.
    entries.append(('quayle-1953', 'Quayle, O. R. The parachors of organic compounds. Chem. Rev. 53 (1953) 439-589: Table 2 (atomic and structural constants, p. 443), Table 6 (n-alkanes observed at 20 C, p. 453), Table 26 (catalogue, pp. 490-577)',
                    'journal', 'A', 'published values, cited (DATA_SOURCES section 5); the paper is not stored',
                    "data/transport/parachor.toml, transcribed from the page images of the owner's copy, 2026-11-25 (task M5-4, D145)", '2026-11-25', 'https://doi.org/10.1021/cr60166a003'))
    entries.append(('pedersen-2024', 'Pedersen, K. S., Christensen, P. L., Shaikh, J. A. Phase Behavior of Petroleum Reservoir Fluids, 3rd ed., CRC Press (2024): Table 10.19 (parachors, p. 306, from Poling et al. 2000) and Eq. 10.85 (parachor of a C7+ component, p. 305)',
                    'book', 'A', "published values, cited (DATA_SOURCES section 5); the owner's copy (D69), not stored",
                    "data/transport/parachor.toml, transcribed from the page images of the owner's copy, 2026-11-25 (task M5-4, D145)", '2026-11-25', ''))
    entries.append(('weinaug-katz-1943', 'Weinaug, C. F., Katz, D. L. Surface tensions of methane-propane mixtures. Ind. Eng. Chem. 35 (1943) 239-246: parachor list (p. 245) and Table I (p. 241)',
                    'journal', 'A', 'published values, cited (DATA_SOURCES section 5); the paper is not stored',
                    "data/transport/parachor.toml and validation/literature/weinaug-katz-1943/, transcribed from the page images of the owner's copy, 2026-11-25 (task M5-4, D145)", '2026-11-25', 'https://doi.org/10.1021/ie50398a028'))
    # Petroleum characterisation (tasks M5A-1, D151, and M5A-3, D152).
    entries.append(('riazi-2005', 'Riazi, M. R. Characterization and Properties of Petroleum Fractions, ASTM Manual MNL50, ASTM International (2005): section 3.2.2, Tables 3.2-3.5, 3.7, 3.9, 3.11 and Eqs. 3.13-3.38 (pp. 101-110); Eq. 2.13 (Watson K, p. 35), Eqs. 3.3-3.5 (average boiling points, pp. 100-101) and Example 3.8 (p. 113) for the bulk Watson K (task M5A-3, D152); Table 2.1 (SG of light ends and hydrocarbons, 1 atm temperature of CO2, pp. 38-40; tasks M5A-2, M5A-5), Table 2.6 and Eqs. 2.42, 2.49 (n-alkane Tb and carbon number, pp. 51, 55), Eq. 2.51 (MW, p. 55), Eqs. 2.114-2.115 (refractive index, p. 66), Table 2.16 (correlation ranges, p. 83), Eqs. 3.50, 3.72, 3.77-3.78 and Example 3.16 (PNA, pp. 122-126) and Table 4.3 (crude assays, pp. 157-159) for cutting (task M5A-2, D154)',
                    'book', 'A', "published correlation constants, cited (DATA_SOURCES section 5); the owner's copy, not stored",
                    "data/petroleum/riazi-2005-table-3.*.csv and validation/literature/riazi-2005/, transcribed from the page images of the owner's copy, 2026-12-08 (task M5A-1, D151)", '2026-12-08', ''))
    entries.append(('api-tdb-3-draft', 'API Technical Data Book, Chapter 3 (petroleum fraction distillation interconversions), committee ballot draft TDB-3_e1 (2025): Procedures 3A1.1 (pp. 11-15), 3A3.1 (retired) and 3A3.4 (pp. 18, 31-33), 3A3.2 (p. 23), Figure 3A2.1 (p. 16) (task D177)',
                    'book', 'A', "published correlation constants, cited (DATA_SOURCES section 5); a draft not yet approved by the API; the owner's copy, not stored",
                    "witness for data/petroleum/riazi-2005-table-3.7, 3.9 and 3.11, read from the page images of the owner's copy, 2026-12-24 (D177)", '2026-12-24', ''))
    entries.append(('whitson-brule-2000', 'Whitson, C. H. and Brule, M. R. Phase Behavior, SPE Monograph 20, Society of Petroleum Engineers (2000): Eqs. 9.26 and 9.27 (tension of water against hydrocarbons, chapter 9) (task D178)',
                    'book', 'A', "published correlation constants, cited (DATA_SOURCES section 5); the owner's copy, not stored",
                    "crates/transport/src/water_interface.rs, transcribed from the page image of the owner's copy, 2026-12-24 (D178)", '2026-12-24', ''))
    entries.append(('firoozabadi-ramey-1988', 'Firoozabadi, A. and Ramey, H. J. Surface tension of water-hydrocarbon systems at reservoir conditions. J. Can. Pet. Technol. 27(3) (1988) 41-48: Fig. 9 (p. 46) and its magnified parts, Figs. 6 to 8 (pp. 44, 45) (task D178)',
                    'journal', 'A', "published correlation, cited (DATA_SOURCES section 5); the owner's copy, not stored",
                    "crates/transport/src/water_interface.rs, 25 points of the curve traced from the page images of the owner's copy, 2026-12-24 (D178)", '2026-12-24', ''))
    entries.append(('cui-li-2021', 'Cui, Z. and Li, H. Toward accurate density and interfacial tension modeling for carbon dioxide/water mixtures. Pet. Sci. 18 (2021) 509-529, doi 10.1007/s12182-020-00526-x: Eqs. 50 and 51 and Table 13, the correlation of Hebach et al. 2002 with its original coefficients (task D178)',
                    'journal', 'A', "published correlation constants, cited (DATA_SOURCES section 5); open access, CC BY 4.0",
                    "crates/transport/src/water_interface.rs, transcribed from the page image, 2026-12-24 (D178)", '2026-12-24', ''))
    # Viscosity of solvents and their solutions (task D179).
    entries.append(('nist-thermoml-archive', 'NIST/TRC ThermoML Archive (2020-09-30), National Institute of Standards and Technology, doi 10.18434/mds2-2422; the paper of each point by its DOI in validation/literature/solution-viscosity/',
                    'dataset', 'A', 'published measured values, collected by a US Government agency; subsets with the DOI of each paper',
                    "data/transport/solution-viscosity.csv, the project's own regression of these points, and validation/literature/solution-viscosity/, 2026-12-24 (D179)", '2026-12-24', 'https://doi.org/10.18434/mds2-2422'))
    entries.append(('karunarathne-2020', 'Karunarathne, S. S., Eimer, D. A., Oi, L. E. Fluids 5 (2020) 13, doi 10.3390/fluids5010013: Tables 7 and 9, form of Eq. 13; Appl. Sci. 10 (2020) 3196, doi 10.3390/app10093196: Table A5 (task D179)',
                    'journal', 'A', 'published measured values, cited (DATA_SOURCES section 5); open access, CC BY 4.0',
                    "data/transport/solution-viscosity.csv (part of the regression) and validation/literature/solution-viscosity/, transcribed from the page images, 2026-12-24 (D179)", '2026-12-24', 'https://doi.org/10.3390/fluids5010013'))
    # Ethylene, diethylene and triethylene glycol (task D180).
    entries.append(('nikitin-2018', 'Nikitin, E. D. et al. Critical temperatures and pressures of diethylene and triethylene glycol by pulse heating. Fluid Phase Equilib. (2018), doi 10.1016/j.fluid.2018.05.011',
                    'journal', 'A', 'published measured values, cited (DATA_SOURCES section 5); the paper is not stored',
                    'data/literature/critical-overrides.csv, from the NIST/TRC ThermoML Archive (doi 10.18434/mds2-2422) (D180)', '2026-12-24', 'https://doi.org/10.1016/j.fluid.2018.05.011'))
    entries.append(('d180-glycol-vapour-pressure', 'Wagner equations of the project fitted to measured vapour pressures of the glycols (validation/literature/glycols/vapour-pressure.csv, each point with its source; most from the NIST/TRC ThermoML Archive, doi 10.18434/mds2-2422)',
                    'dataset', 'A', 'derived by the engine from published values, cited (DATA_SOURCES section 5)',
                    'data/tools/d180_glycols.py (task D180)', '2026-12-24', 'https://doi.org/10.18434/mds2-2422'))
    entries.append(('chao-et-al-1986', 'Chao, J., Hall, K. R., Marsh, K. N., Wilhoit, R. C. Thermodynamic properties of key organic oxygen compounds in the carbon range C1 to C4. Part 2. Ideal gas properties. J. Phys. Chem. Ref. Data 15 (1986) 1369-1436, Table 11 (p. 1387)',
                    'journal', 'A', 'published values, cited (DATA_SOURCES section 5); open at srd.nist.gov, not stored',
                    'data/tools/d180_glycols.py, transcribed from the page image (D180)', '2026-12-24', 'https://doi.org/10.1063/1.555769'))
    entries.append(('d180-glycol-cp-additivity', 'Estimate: ideal-gas Cp of ethylene glycol (Chao et al. 1986) plus one or two times that of diethyl ether (Thol 2014) minus ethane (Buecker and Wagner 2006), both from CoolProp 8.0.0',
                    'dataset', 'A', 'derived by the engine from published values, cited (DATA_SOURCES section 5)',
                    'data/tools/d180_glycols.py (task D180)', '2026-12-24', ''))
    # Constants of the cubic-plus-association equation (task D185).
    entries.append(('kontogeorgis-1999', 'Kontogeorgis, G. M., Yakoumis, I. V., Meijer, H., Hendriks, E., Moorwood, T. Multicomponent phase equilibrium calculations for water-methanol-alkane mixtures. Fluid Phase Equilib. 158-160 (1999) 201-209, Table 1',
                    'journal', 'A', 'published values, cited (DATA_SOURCES section 5); the paper is not stored',
                    "data/cpa/compounds.csv, transcribed from the page images of the owner's copy, 2026-12-25 (D182, D185)", '2026-12-25', 'https://doi.org/10.1016/S0378-3812(99)00060-6'))
    entries.append(('derawi-2003', 'Derawi, S. O., Michelsen, M. L., Kontogeorgis, G. M., Stenby, E. H. Application of the CPA equation of state to glycol/hydrocarbons liquid-liquid equilibria. Fluid Phase Equilib. 209 (2003) 163-184, Table 5',
                    'journal', 'A', 'published values, cited (DATA_SOURCES section 5); the paper is not stored',
                    "data/cpa/compounds.csv, transcribed from the page images of the owner's copy, 2026-12-25 (D182, D185)", '2026-12-25', 'https://doi.org/10.1016/S0378-3812(03)00056-6'))
    entries.append(('d185-cpa', 'Choices and regressions of the project for the CPA equation: which compounds have a bonding site, and the constants of ethanol and monoethanolamine, fitted to their vapour pressure and liquid density',
                    'dataset', 'A', 'derived by the engine from published values, cited (DATA_SOURCES section 5)',
                    'data/cpa/compounds.csv (tasks D181 and D185)', '2026-12-25', ''))
    # Density of phases with pseudo-components (task D164).
    entries.append(('nistir-6659', 'Bruno, T. J., Huber, M., Laesecke, A., Lemmon, E. W., et al. Thermodynamic, Transport, and Chemical Properties of "Reference" JP-8. NISTIR 6659, National Institute of Standards and Technology: Tables 13 and 15 (distillation), 20-24 (compressed-liquid density)',
                    'book', 'A', 'US government report; measured values, cited (DATA_SOURCES section 5); the report is not stored',
                    "validation/literature/nistir-6659/, 100 points checked against the page images, 2026-12-22 (task D164)", '2026-12-22', 'https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nistir6659.pdf'))
    entries.append(('eccc-crude-oil-database', 'Environment and Climate Change Canada, Environment Canada Crude Oil and Petroleum Product Database (2021), as collected in the NOAA ADIOS oil database',
                    'dataset', 'A', 'Open Government Licence - Canada, with attribution',
                    "validation/literature/eccc-crude-oils/, densities and distillation of 53 oils, 2026-12-22 (task D164)", '2026-12-22', 'https://open.canada.ca/data/en/dataset/53c38f91-35c8-49a6-a437-b311703db8c5'))
    entries.append(('riazi-daubert-1980', 'Riazi, M. R., Daubert, T. E. Prediction of the composition of petroleum fractions. Ind. Eng. Chem. Process Des. Dev. 19 (1980) 289-294: Tables II and III (measured PNA of petroleum fractions, pp. 291-292)',
                    'journal', 'A', 'published values, cited (DATA_SOURCES section 5); the paper is not stored',
                    "validation/literature/riazi-daubert-1980/, transcribed from the page images of the owner's copy, 2026-12-09 (task M5A-2, D154 Q-E9)", '2026-12-09', ''))
    entries.append(('tsonopoulos-ambrose-1995', 'Tsonopoulos, C., Ambrose, D. Vapor-liquid critical properties of elements and compounds. 3. Aromatic hydrocarbons. J. Chem. Eng. Data 40 (1995) 547-558: Table 1 (p. 548)',
                    'journal', 'A', 'published values, cited (DATA_SOURCES section 5); the paper is not stored',
                    "crates/components/tests/assay_residue_method.rs (naphthalene, 1-methylnaphthalene, diphenylmethane Tc, Pc), transcribed from the page images of the owner's copy, 2026-12-09 (task M5A-2, D154 Q-E3)", '2026-12-09', ''))
    entries.append(('pedersen-2024-characterisation', 'Pedersen, K. S., Christensen, P. L., Shaikh, J. A. Phase Behavior of Petroleum Reservoir Fluids, 3rd ed., CRC Press (2024): Table 2.3 (SCN boiling ranges, Tb, density and molar mass, C6-C45, p. 27, from Katz and Firoozabadi 1978), Table 5.6 (generalized SCN densities, C6-C29, p. 135); section 5.1.3-5.5, Eqs. 5.10-5.12, 5.20-5.22, 5.29-5.31, 5.41-5.43 (pp. 131-145)',
                    'book', 'A', "published values, cited (DATA_SOURCES section 5); the owner's copy (D69), not stored",
                    "data/petroleum/pcs24-table-2.3-katz-firoozabadi.csv and data/petroleum/pcs24-table-5.6-generalized-densities.csv, transcribed from the page images of the owner's copy, 2026-12-08 (task M5A-3, D152)", '2026-12-08', ''))
    out = ["# Generated by data/tools/generate_compounds.py from data/components.sources.json. Do not edit.",
           "# Licence classes and rules: docs/DATA_SOURCES.md; checked by crates/components/build.rs (DECISIONS D34).", ""]
    for sid, cit, kind, cls, lic, obtained, accessed, url in entries:
        out += [f"[sources.{sid}]", f"citation = {q(cit)}", f"kind = {q(kind)}", f"licence_class = {q(cls)}",
                f"licence = {q(lic)}", f"obtained = {q(obtained)}", f"accessed = {q(accessed)}"]
        if url:
            out.append(f"url = {q(url)}")
        out.append("")
    return "\n".join(out)


SINGLE = "single source"


def value_table(key, value, unit, sid, note, grade):
    """One sourced value. grade: verified / single source / estimated (DECISIONS D37; data/components_check.md)."""
    return [f"[{key}]", f"value = {f(value)}", f"unit = {q(unit)}", f"source = {q(sid)}", f"grade = {q(grade)}", f"note = {q(note)}", ""]


def cp_table(row):
    form = row["cp_form"]
    sid = source_id(row["cp_coefficients_source"])
    coeffs = json.loads(row["cp_coefficients"])
    out = ["[cp_ig]", f"form = {q(form)}", f"r = {f(row['cp_gas_constant_J_per_mol_K'])}"]
    if form == "nasa9":
        out += [f"t_min = {f(coeffs[0]['tmin'])}", f"t_max = {f(coeffs[-1]['tmax'])}", "ranges = ["]
        for r in coeffs:
            out.append(f"  {{ t_min = {f(r['tmin'])}, t_max = {f(r['tmax'])}, a = [{', '.join(f(x) for x in r['a'])}], "
                       f"b = [{', '.join(f(x) for x in r['b'])}] }},")
        out.append("]")
    elif form == "sum":
        tmin, tmax = row["cp_range_K"].split("-")
        out += [f"t_min = {f(tmin)}", f"t_max = {f(tmax)}", f"c0 = {f(coeffs['c0'])}",
                "power = [" + ", ".join(f"[{f(c)}, {f(e)}]" for c, e in coeffs["power"]) + "]",
                "planck = [" + ", ".join(f"[{f(v)}, {f(u)}]" for v, u in coeffs["planck"]) + "]"]
    else:
        raise SystemExit(f"unknown cp form {form}")
    if row.get("cp_strict_range") == "true":
        out.append("strict_range = true")
    note = row["cp_coefficients_source"]
    if note.startswith("LIT:"):
        note = note.split(":", 2)[2]
    out += [f"source = {q(sid)}", f"grade = {q(row['cp_coefficients_grade'])}", f"note = {q(note)}", ""]
    return out


CPA_CSV = os.path.join(DATA, "cpa", "compounds.csv")
CPA_SET = [("b", "b_L_per_mol"), ("a0", "a0_bar_L2_per_mol2"), ("c1", "c1"), ("tc", "tc_K"),
           ("energy", "energy_bar_L_per_mol"), ("beta", "beta")]


def cpa_table():
    """data/cpa/compounds.csv by name (D185). Scheme "none": no [cpa] table, CPA refuses the compound."""
    out = {}
    for r in csv.DictReader(open(CPA_CSV, encoding="utf-8")):
        if r["name"] in out:
            raise SystemExit(f"{CPA_CSV}: {r['name']} twice")
        there = [bool(r[c]) for _, c in CPA_SET]
        if any(there) != all(there) or all(there) != (r["scheme"] in ("4C", "2B")):
            raise SystemExit(f"{CPA_CSV}: {r['name']}: schemes 4C and 2B need all six constants, the others none")
        out[r["name"]] = r
    return out


def cpa_lines(r):
    if r["scheme"] == "none":
        return []
    out = ["[cpa]", f"scheme = {q(r['scheme'])}"]
    if r["b_L_per_mol"]:
        out += [f"{k} = {f(r[c])}" for k, c in CPA_SET]
    return out + [f"source = {q(r['source_id'])}", f"grade = {q(SINGLE)}", f"note = {q(r['note'])}", ""]


def main():
    rows = list(csv.DictReader(open(os.path.join(DATA, "components.csv"), encoding="utf-8")))
    ident = {r["name"]: r for r in csv.DictReader(open(os.path.join(DATA, "tools", "component_list.csv"), encoding="utf-8"))}
    manifest = json.load(open(os.path.join(DATA, "components.sources.json"), encoding="utf-8"))
    hy = hysys_readout()
    ht79 = ht79_table()

    comp_dir = os.path.join(DATA, "compounds")
    for old in os.listdir(comp_dir):
        if old.endswith(".toml"):
            os.remove(os.path.join(comp_dir, old))
    with open(os.path.join(DATA, "SOURCES.toml"), "w", encoding="utf-8") as fh:
        fh.write(sources_toml(manifest))

    written, gaps = [], []
    r7, batch2_names = r7_values(), []
    props = [p[0] for p in REQUIRED + OPTIONAL] + ["hf_ig_298_hysys", "s_ig_datum_hysys", "std_liquid_density", "costald_vstar",
                                                     "costald_omega", "z_ra", "chung_kappa", "dipole", "cp_ig", "vapour_pressure"]
    coverage = {}
    lit = literature()
    kappa = chung_kappa_table()
    dipoles = nsrds_dipole_table()
    cpa = cpa_table()
    nist_tb = nist_tb_agreements()
    weights = ciaaw()
    mw_changes = []
    for row in rows:
        name = row["name"]
        idn = ident[name]
        for col, cell in lit.get(name, {}).items():
            if col in ("formula", "formula_source"):
                if not row["formula"] or (col == "formula_source" and row[col].startswith("none")):
                    row[col] = cell
                continue
            if not row[col]:
                v, sid, note, grade = cell
                row[col] = repr(v)
                row[col + "_source"] = f"LIT:{sid}:{note}"
                row[col + "_grade"] = grade
        regrade_tb(row, nist_tb)
        for col, cell in overrides().get(name, {}).items():
            v, sid, note, grade = cell
            if v is None:
                row[col + "_source"] = f"{row[col + '_source']}; {note}"
                continue
            row[col] = v if isinstance(v, str) else repr(v)
            row[col + "_source"] = f"LIT:{sid}:{note}"
            if col in ("cp_coefficients", "mw_kg_per_kmol", "tc_K", "pc_Pa", "vc_m3_per_mol", "omega", "tb_K") or                     col + "_grade" in row:
                row[col + "_grade"] = grade
        m = formula_mass(row["formula"], weights)
        if m is not None:
            old = row["mw_kg_per_kmol"]
            row_src_lit = row["mw_kg_per_kmol_source"].startswith("LIT:")
            if old and not row_src_lit:
                mw_changes.append((name, float(old), m, row["mw_kg_per_kmol_source"]))
            formula_from = row["formula_source"]
            row["mw_kg_per_kmol"] = repr(round(m, 6))
            row["mw_kg_per_kmol_source"] = (f"CIAAW:computed from the formula {row['formula']} with the IUPAC abridged "
                                            f"standard atomic weights (CIAAW 2024); formula from {formula_from}")
            # Verified when an independent fluid source agrees within the build's molar-mass check (0.05 %, D57).
            agrees = old and not row_src_lit and abs(m / float(old) - 1) < 5e-4
            row["mw_kg_per_kmol_grade"] = "verified" if agrees else SINGLE
        missing = [(key, row[col + "_source"]) for key, col, _ in REQUIRED if not row[col]]
        if name in lit:
            # Tc and Pc from the literature (D76); only the acentric factor is missing: no vapour-pressure source yet.
            missing = [(k, "the critical-properties review gives no acentric factor; it needs a vapour-pressure source "
                           "at Tr = 0.7, for the owner to choose (D76, docs/Q12_CHECKLIST.md)" if k == "omega" else w)
                       for k, w in missing]
        cov = {}
        if missing:
            gaps.append((name, row["cas"], missing))
            coverage[name] = None
            continue
        lines = [f"# {name}. Generated by data/tools/generate_compounds.py from data/components.csv. Do not edit.",
                 f"name = {q(name)}", f"cas = {q(row['cas'])}", f"formula = {q(row['formula'])}",
                 f"aliases = [{', '.join(q(a) for a in idn['aliases'].split(';') if a)}]", f"family = {q(idn['family'])}", ""]
        for key, col, unit in REQUIRED + OPTIONAL:
            if row[col]:
                sid = source_id(row[col + "_source"])
                note = row[col + "_source"]
                if note.startswith("LIT:"):
                    note = note.split(":", 2)[2]
                elif note.startswith("CIAAW:"):
                    note = note[len("CIAAW:"):]
                lines += value_table(key, row[col], unit, sid, note, row[col + "_grade"])
                cov[key] = sid
            else:
                cov[key] = "-"
        hname = idn["hysys_name"]
        if name in EXC_BATCH1:
            hf, r_ = hy[(hname, "Heat of formation (25 C)")]
            lines += value_table("hf_ig_298_hysys", hf, "kJ/kgmole", "owner-hysys-v15-batch1",
                                 f"HYSYS parity value (D27), batch1-filled.csv row {r_}", SINGLE)
            lines += value_table("s_ig_datum_hysys", hysys_entropy_datum(hy, hname), "J/mol/K", "owner-hysys-v15-batch1",
                                 "HYSYS entropy datum s_ig(298.15 K, 1 kPa), computed from the readout's enthalpy polynomial and "
                                 "entropy coefficient (D28, D31; VALIDATION 8.5)", SINGLE)
            cov["hf_ig_298_hysys"] = cov["s_ig_datum_hysys"] = "owner"
        elif row["cas"] in r7:
            v = r7[row["cas"]]
            lines += value_table("hf_ig_298_hysys", v["hf"], "kJ/kgmole", "owner-hysys-v15-batch2",
                                 f"HYSYS parity value (D27, D66), HYSYS V15 readout, batch 2 (R7), {v['hysys_name']}, "
                                 f"hysys-archive-batch2.csv row {v['hf_row']}", SINGLE)
            lines += value_table("s_ig_datum_hysys", v["datum"], "J/mol/K", "owner-hysys-v15-batch2",
                                 f"HYSYS entropy datum s_ig(298.15 K, 1 kPa), derived from HYSYS V15 batch 2 R7 "
                                 f"coefficients of {v['hysys_name']} by the D28 formula (D66), checked against R8", SINGLE)
            cov["hf_ig_298_hysys"] = cov["s_ig_datum_hysys"] = "owner"
            batch2_names.append(name)
        else:
            cov["hf_ig_298_hysys"] = cov["s_ig_datum_hysys"] = "-"
        if name in EXC_DENSITY:
            rho, r_ = hy[(hname, "Ideal Liq Density")]
            lines += value_table("std_liquid_density", rho, "kg/m3", "owner-hysys-v15-batch1",
                                 f"convention: no liquid exists at 60 F (D26), batch1-filled.csv row {r_}", SINGLE)
            cov["std_liquid_density"] = "owner"
        else:
            cov["std_liquid_density"] = "-"
        t6 = None if name in HT79_SKIP else ht79.get(name.lower())
        cov["costald_vstar"] = cov["costald_omega"] = cov["z_ra"] = "-"
        if t6:
            where = f"Hankinson and Thomson (1979) Table 6, p. {t6['page']}" + (f"; {t6['note']}" if t6["note"] else "")
            vstar, w_c = t6["vstar_L_per_mol"], t6["omega_srk"]
            if name == "Water":
                vstar, w_c = HT79_WATER
                where = ("Hankinson and Thomson (1979) p. 658: V* and the acentric factor fitted together for water "
                         "(Table 6 prints V* 0.04357 and the SRK acentric factor 0.3852)")
            lines += value_table("costald_vstar", vstar, "L/mol", "hankinson-thomson-1979", where, SINGLE)
            lines += value_table("costald_omega", w_c, "-", "hankinson-thomson-1979", where, SINGLE)
            cov["costald_vstar"] = cov["costald_omega"] = "hankinson-thomson-1979"
            if t6["z_ra"]:
                lines += value_table("z_ra", t6["z_ra"], "-", "hankinson-thomson-1979", where, SINGLE)
                cov["z_ra"] = "hankinson-thomson-1979"
        kap = kappa.get(name.lower())
        if kap:
            lines += value_table("chung_kappa", kap[0], "-", "chung-1988", kap[1], SINGLE)
            cov["chung_kappa"] = "chung-1988"
        else:
            cov["chung_kappa"] = "-"
        dip = dipoles.get(row["cas"])
        if dip:
            lines += value_table("dipole", dip[0], "debye", "nsrds-nbs-10", dip[1], SINGLE)
            cov["dipole"] = "nsrds-nbs-10"
        else:
            cov["dipole"] = "-"
        if row["cp_form"]:
            lines += cp_table(row)
            cov["cp_ig"] = f"{source_id(row['cp_coefficients_source'])} ({row['cp_form']})"
        else:
            cov["cp_ig"] = "-"
        if name == "Water":
            # The vapour-pressure equation of water is IAPWS-IF97 Region 4 (DATA_SOURCES section 3, task M1-7); its
            # coefficients are in crates/components/src/vp.rs, checked against the release's tables (V007).
            lines += ["[vapour_pressure]", f"form = {q('iapws-if97-region4')}", f"source = {q('iapws-if97')}", f"grade = {q(SINGLE)}",
                      f"note = {q('IAPWS R7-97(2012) Region 4, equations 30 and 31; valid 273.15 K to 647.096 K')}", ""]
            cov["vapour_pressure"] = "iapws-if97 (Region 4)"
        else:
            cov["vapour_pressure"] = "-"
        if name not in cpa:
            raise SystemExit(f"{CPA_CSV}: no row for {name} (scheme none if CPA has no constants for it)")
        lines += cpa_lines(cpa[name])
        fname = "".join(ch if ch.isalnum() else "-" for ch in name.lower()).strip("-") + ".toml"
        with open(os.path.join(comp_dir, fname), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines))
        written.append(name)
        coverage[name] = cov

    unused = sorted(set(dipoles) - {r["cas"] for r in rows if coverage.get(r["name"])})
    if unused:
        raise SystemExit(f"{NSRDS_DIPOLE_CSV}: CAS not in the database: {unused}")
    short = {"nasa-glenn-thermo-inp": "NASA", "coolprop": "CoolProp", "iapws-95": "IAPWS", "iapws-if97": "IF97", "wikidata": "Wikidata", "hankinson-thomson-1979": "HT79", "chung-1988": "C88", "nsrds-nbs-10": "NBS10", "owner": "owner", "-": "-"}
    doc = ["# Data coverage", "",
           "Generated by `data/tools/generate_compounds.py`; do not edit. Which properties each compound of the first",
           "database has, and from which source (docs/DATA_SOURCES.md sections 4 and 8; owner exceptions: DECISIONS D26,",
           "D27, D31). \"-\": no allowed source had it; the reason is in `data/components.csv`.", "",
           f"Run of the data: {manifest['run']}. {len(written)} of {len(rows)} compounds are in the engine's database; "
           f"{len(gaps)} lack a required constant (molar mass, Tc, Pc or acentric factor) and are listed below.", "",
           "| Compound | " + " | ".join(props) + " |", "|---|" + "---|" * len(props)]
    for name in [r["name"] for r in rows]:
        cov = coverage[name]
        if cov is None:
            continue
        cells = []
        for p in props:
            v = cov.get(p, "-")
            base = v.split(" (")[0]
            cells.append(short.get(base, base) + (" (" + v.split(" (")[1] if " (" in v else ""))
        doc.append(f"| {name} | " + " | ".join(cells) + " |")
    doc += ["", "## Not in the database: missing required constants", "",
            "Reported to the owner (DATA_SOURCES section 4). None is filled from a paid source.", "",
            "| Compound | CAS | Missing | Why |", "|---|---|---|---|"]
    for name, cas, missing in gaps:
        reasons = sorted({w for _, w in missing})
        doc.append(f"| {name} | {cas} | {', '.join(k for k, _ in missing)} | {'; '.join(reasons)} |")
    pg = next(r for r in rows if r["name"] == "Propylene glycol")
    pg_tc, pg_pc = float(pg["tc_K"]), float(pg["pc_Pa"])
    r7_omega = {r["CAS (HYSYS)"]: r["Acentricity"] for r in csv.DictReader(
        open(os.path.join(BATCH2, "raw", "batch2-R7-components.csv"), encoding="utf-8"))}
    lit_omega = {r["cas"]: r for r in csv.DictReader(open(os.path.join(LIT, "acentric-factors.csv"), encoding="utf-8"))}
    in_db = [r["name"] for r in csv.DictReader(open(os.path.join(LIT, "critical-constants.csv"), encoding="utf-8"))
             if r["name"] in written]
    doc += ["", "## Q12: literature critical constants (D76, D77)", "",
            "From the owner's digests of 2026-11-15 (`data/literature/`; papers cited in data/SOURCES.toml, not stored): "
            f"17 of the 18 Q12 gaps have Tc and Pc; {len(in_db)} are in the database (they also have an acentric factor "
            "from a paper's vapour-pressure data, or Herrig's set for monoethanolamine). Waiting for an acentric factor "
            "from a citable source: acetylene, methanethiol, ethanethiol, EG, DEG, TEG. No Estimated (Lee-Kesler) value "
            "is shipped: the owner's ruling needs a cited class A normal boiling point, and none is available (acetylene "
            "sublimes at 1 atm; Wikidata has none for TEG, and its values for the thiols, EG and DEG are taken from CRC "
            "handbooks, which are paid sources). Diethanolamine: no critical constants. The literature values ship; "
            "HYSYS's are test inputs only (owner's ruling).", "",
            "| Compound | Tc, K | Pc, MPa | omega | Grade | Source | HYSYS (R7) Tc, K / Pc, MPa / omega |",
            "|---|---|---|---|---|---|---|"]
    for r in csv.DictReader(open(os.path.join(LIT, "critical-constants.csv"), encoding="utf-8")):
        om = lit_omega.get(r["cas"], {}).get("omega", "none yet")
        doc.append(f"| {r['name']} | {r['tc_K']} | {r['pc_MPa']} | {om} | {r['grade']} | {r['source_id']}, {r['where']} | "
                   f"{r['hysys_tc_K']} / {r['hysys_pc_MPa']} / {r7_omega.get(r['cas'], '-')} |")
    pg = next(r for r in rows if r["name"] == "Propylene glycol")
    pg_tc, pg_pc = float(pg["tc_K"]), float(pg["pc_Pa"])
    doc += ["", "Differences from HYSYS recorded by the owner's rulings (D76, D77): TEG Pc 1.419 (HYSYS) against 3.3 MPa; "
            "MDEA Tc 677 against 741.9 K and acentric factor 0.997 against 0.628; sulfolane 818.6 K / 5.29 MPa against "
            "855 K / 7.29 MPa; n-hexadecane Tc 6 K lower in HYSYS; n-eicosane Pc 8 % higher in HYSYS; ethylene glycol "
            "18 K / 19 % lower in HYSYS; monoethanolamine Tc 612 against 671.4 K, Pc 4.45 against 8.125 MPa, acentric "
            "factor 0.797 against 0.573; the alkane acentric factors are 0.005 to 0.047 higher in HYSYS (n-C16 the "
            "largest).",
            f"Propylene glycol (in the database from CoolProp, Eisenbach 2021: {pg_tc:.1f} K, {pg_pc / 1e6:.3f} MPa): HYSYS Tc "
            f"625 K; measured 676.4 K, 5.941 MPa (VonNiederhausern et al. 2000, owner's digest); the database's Pc is "
            f"{100 * (pg_pc / 5.941e6 - 1):.0f} % above the measurement, reported to the owner (D76).", ""]
    doc += tiers(comp_dir, written, rows)
    with open(os.path.join(ROOT, "docs", "DATA_COVERAGE.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(doc) + "\n")
    print(f"{len(written)} compound files written, {len(gaps)} gaps; docs/DATA_COVERAGE.md")
    worst = sorted(mw_changes, key=lambda c: -abs(c[2] / c[1] - 1))[:8]
    for name, old, new, src in worst:
        print(f"  molar mass {name}: {old:.6f} -> {new:.6f} ({1e6 * (new / old - 1):+.1f} ppm; was {src[:40]})")
    print("batch 2 owner exceptions (hf_ig_298_hysys, s_ig_datum_hysys; OWNER_EXCEPTIONS in datafile.rs):", batch2_names)


if __name__ == "__main__":
    main()
