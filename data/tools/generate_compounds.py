#!/usr/bin/env python3
"""Generate data/compounds/*.toml and data/SOURCES.toml from data/components.csv (task M1-5), plus the owner
exceptions of DECISIONS D26, D27, D31 from the HYSYS batch-1 readout, and write docs/DATA_COVERAGE.md.

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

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

# The owner exceptions, by property: (compound names, how the value is obtained). Must match OWNER_EXCEPTIONS in
# crates/components/build/datafile.rs; the build refuses anything else.
EXC_DENSITY = ["Methane", "Ethylene", "Nitrogen", "Oxygen", "Argon", "Hydrogen", "Helium", "Carbon monoxide"]
EXC_BATCH1 = ["Methane", "Ethane", "Propane", "Water", "Nitrogen", "Carbon dioxide"]

REQUIRED = [("molar_mass", "mw_kg_per_kmol", "kg/kmol"), ("tc", "tc_K", "K"), ("pc", "pc_Pa", "Pa"), ("omega", "omega", "-")]
OPTIONAL = [("vc", "vc_m3_per_mol", "m3/mol"), ("tb", "tb_K", "K"), ("hf_ig_298", "hf_ig_298_J_per_mol", "J/mol"),
            ("s_ig_298", "s_ig_298_1bar_J_per_mol_K", "J/mol/K")]


def source_id(text):
    for prefix, sid in (("NASA Glenn", "nasa-glenn-thermo-inp"), ("CoolProp", "coolprop"), ("IAPWS", "iapws-95"),
                        ("Wikidata", "wikidata")):
        if text.startswith(prefix):
            return sid
    raise SystemExit(f"no source id for '{text}'")


HT79_CSV = os.path.join(DATA, "liquid_density", "hankinson-thomson-1979-table6.csv")
# Not taken from Table 6: hydrogen and helium were correlated with temperature-dependent critical constants
# (Prausnitz and Chueh), which the engine does not use (DECISIONS D51).
HT79_SKIP = ["Hydrogen", "Helium"]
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
        ("owner-hysys-v15-batch1", "HYSYS V15 readout, batch 1: Aspen HYSYS V15 (41.0.0.842) values read by the owner, 2026-11-13 (validation/hysys/2026-11-13-batch1)",
         "owner-readout", "owner-exception", "owner-approved exception, DECISIONS D26, D27, D31; only the pairs the build whitelists",
         "validation/hysys/2026-11-13-batch1/raw/batch1-filled.csv", "2026-11-13", ""),
    ]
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
    out += [f"source = {q(sid)}", f"grade = {q(row['cp_coefficients_grade'])}", f"note = {q(row['cp_coefficients_source'])}", ""]
    return out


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
    props = [p[0] for p in REQUIRED + OPTIONAL] + ["hf_ig_298_hysys", "s_ig_datum_hysys", "std_liquid_density", "costald_vstar",
                                                     "costald_omega", "z_ra", "cp_ig", "vapour_pressure"]
    coverage = {}
    for row in rows:
        name = row["name"]
        idn = ident[name]
        missing = [(key, row[col + "_source"]) for key, col, _ in REQUIRED if not row[col]]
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
                lines += value_table(key, row[col], unit, sid, row[col + "_source"], row[col + "_grade"])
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
        fname = "".join(ch if ch.isalnum() else "-" for ch in name.lower()).strip("-") + ".toml"
        with open(os.path.join(comp_dir, fname), "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines))
        written.append(name)
        coverage[name] = cov

    short = {"nasa-glenn-thermo-inp": "NASA", "coolprop": "CoolProp", "iapws-95": "IAPWS", "iapws-if97": "IF97", "wikidata": "Wikidata", "hankinson-thomson-1979": "HT79", "owner": "owner", "-": "-"}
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
    with open(os.path.join(ROOT, "docs", "DATA_COVERAGE.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(doc) + "\n")
    print(f"{len(written)} compound files written, {len(gaps)} gaps; docs/DATA_COVERAGE.md")


if __name__ == "__main__":
    main()
