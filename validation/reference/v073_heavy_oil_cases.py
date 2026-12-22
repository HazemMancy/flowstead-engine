"""Cases V073 (D162): liquid viscosity of characterised petroleum fluids against measured oils.

Reads the transcriptions in validation/literature and the curve inputs of V069 and V058; writes validation/cases/m5/V073-*.json.
The regression locks are the engine's own values: run once without --locks, then
`fs-validate --dump FILE` and `python v073_heavy_oil_cases.py --locks FILE`.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import csv, json, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LIT, CASES = ROOT / "validation/literature", ROOT / "validation/cases"
NAMES = {"N2": "nitrogen", "CO2": "carbon dioxide", "C1": "methane", "C2": "ethane", "C3": "propane", "iC4": "isobutane",
         "nC4": "n-butane", "iC5": "isopentane", "nC5": "n-pentane", "C6": "n-hexane"}
ATM = 101325.0


def rows(p):
    with open(LIT / p, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def kelvin(v, unit):
    return round(v + 273.15, 6) if unit == "C" else round((v - 32.0) / 1.8 + 273.15, 6)


def centistokes(sus, t=310.927778):
    """Riazi 2005 p. 23 Eqs. 1.17, 1.18, inverted; t in K."""
    eq = sus / (1 + 1.098e-4 * (t - 311.0)) if abs(t - 310.927778) > 0.01 else sus
    f = lambda v: 4.6324 * v + (1 + 0.03264 * v) / ((3930.2 + 262.7 * v + 23.97 * v**2 + 1.646 * v**3) * 1e-5) - eq
    a, b = 0.5, 1e6
    for _ in range(200):
        m = (a * b) ** 0.5
        a, b = (m, b) if f(m) < 0 else (a, m)
    return a


def characterise(name, defined, scns, plus, package="srk"):
    return {"characterizeFluid": {"propertyPackage": package, "fluids": [{
        "name": name, "defined": [{"compound": c, "amount": a} for c, a in defined if a > 0],
        "carbonNumbers": [dict(zip(("carbonNumber", "amount", "molecularWeight", "density15c"), s)) for s in scns],
        "plus": dict(zip(("carbonNumber", "amount", "molecularWeight", "density15c"), plus))}]}}


def crude_assay(c, cuts=None):
    total = sum(c["yields"]) + (c["residue"][0] if c["residue"] else 0.0)
    points, cum = ([{"percent": 0.0, "value": c["startK"]}] if c.get("startK") else []), 0.0
    for t, y in zip(c["endsK"], c["yields"]):
        cum += y
        points.append({"percent": 100.0 * cum / total, "value": t})
    a = {"name": c["name"], "curveType": "tbp", "basis": "volume", "points": points, "bulkSpecificGravity": c["bulkSg"],
         **({"cutTemperatures": cuts} if cuts else {"cuts": 10})}
    if c["residue"]:
        a["residueSpecificGravity"] = c["residue"][1]
    if c.get("startLightEnd"):
        a.update(lightEnds={c["startLightEnd"]: 0.01}, lightEndsBasis="volume", startAtLightEnds=True)
    return {"assay": a}


def build():
    out = []
    t1, t2 = rows("lindeloff-2004/lindeloff-2004-table-1.csv"), rows("lindeloff-2004/lindeloff-2004-table-2.csv")
    for o in range(1, 9):
        v = {r["component"]: float(r[f"oil_{o}"]) for r in t1}
        fluid = characterise(f"oil {o}", [(NAMES[k], v[k]) for k in NAMES], [],
                             (7, v["C7+"], v["M_C7+_g_per_mol"], round(v["rho_C7+_g_per_cm3"] * 1000, 6)))
        pts = [(kelvin(float(r["t_c"]), "C"), round(float(r["p_bar"]) * 1e5, 3), float(r["viscosity_mpa_s"]))
               for r in t2 if r["oil"] == str(o)]
        out.append((f"lindeloff-oil-{o}", f"Lindeloff et al. 2004 oil {o} (Table 1), measured viscosities of Table 2; the "
                    "model's development data, not out-of-sample; oil phase taken as the heavier phase of the flash (D163)",
                    fluid, "srk", False, pts, "L04 Table 2 p. 50 (development data)"))
    crudes = {c["name"]: c for c in json.loads((CASES / "m5a/V069-table-4.3-crude-assays.json").read_text("utf-8"))
              ["input"]["crudes"]}
    api = lambda a: 141.5 / (131.5 + a)
    crudes["Pennington"] = dict(name="Pennington", startLightEnd="n-butane", endsK=[kelvin(f, "F") for f in (200, 300, 470, 650)],
                                yields=[7.4, 14.7, 18.0, 31.7], residue=[26.7, api(21.8)], bulkSg=api(36.6), wholeSg=None)
    weak = {"Kuwait Export": "; 46 vol % is one residue cut of estimated molar mass",
            "Fereidoon": "; 50 vol % is one residue cut of estimated molar mass",
            "Boscan": "; 83 vol % is one residue cut of estimated molar mass",
            "Brent Blend": "; the printed 20 C (6.07 cSt) and 30 C (14.673 cSt) values contradict each other: 30 C computed, not compared",
            "Pennington": "; no yield printed for 300 to 340 F, given to the kerosene"}
    data = {}
    for r in rows("riazi-2005/riazi-2005-table-4.3-whole-crude-viscosity.csv"):
        data.setdefault(r["crude"], []).append(r)
    for name, rs in data.items():
        c, pts = crudes[name], []
        for r in rs:
            nu = float(r["viscosity"]) if r["unit"] == "cSt" else centistokes(float(r["viscosity"]))
            # Density as the SG at 60 F times water's 999.02 kg/m3: thermal expansion to the test temperature under 2 %.
            mu = None if r["note"].endswith("not compared") else nu * (c.get("wholeSg") or c["bulkSg"]) * 0.99902
            pts.append((kelvin(float(r["t"]), r["t_unit"]), ATM, mu))
        out.append((f"riazi-{name.lower().replace(' ', '-')}", f"{name} crude (Riazi 2005 Table 4.3, {rs[0]['where']}) as one liquid, 10 cuts" +
                    weak.get(name, ""), crude_assay(c), "pr", True, pts, f"Riazi 2005 Table 4.3 {rs[0]['where']}"))
    sg = {("Brent Blend", 350): 0.9285 / 0.99902, ("Brent Blend", 550): 0.9876 / 0.99902, ("Pennington", 650): api(21.8),
          ("Arabian Light", 650): 0.9561, ("Arabian Light", 761): 0.9714, ("Arabian Light", 878): 0.9889, ("Arabian Light", 1049): 1.0217,
          ("Fereidoon", 650): api(13.6), ("Hondo Monterey", 650): 1.0082, ("Hondo Monterey", 761): 1.0198,
          ("Hondo Monterey", 878): 1.0317, ("Hondo Monterey", 1049): 1.0489, ("Boscan", 650): api(6.10)}
    res = {}
    for r in rows("riazi-2005/riazi-2005-table-4.3-residue-viscosity.csv"):
        res.setdefault((r["crude"], int(r["range_start"]), r["range_unit"]), []).append(r)
    for (name, start, unit), rs in res.items():
        c, t0 = crudes[name], kelvin(start, unit)
        cuts = c.get("cutsK") or c["endsK"][:-1]
        fine = [660.0, 710.0, 770.0, 800.0, 870.0, 920.0, 980.0, 1030.0]
        cuts = sorted(set(cuts) | {t for t in fine if t < c["endsK"][-1] - 5})
        pts = []
        for r in rs:
            t, v = kelvin(float(r["t"]), r["t_unit"]), float(r["viscosity"])
            nu = centistokes(v, t) if r["unit"] == "SUS" else v
            pts.append((t, ATM, v * 100.0 if r["unit"] == "P" else nu * sg[name, start] * 0.99902))
        out.append((f"residue-{name.lower().replace(' ', '-')}-{start}", f"Residue of {name} boiling above {start} {unit} (Riazi 2005 Table 4.3): the "
                    "correlation beyond its range, not a value the engine gives where it is refused", crude_assay(c, cuts), "pr", True, pts,
                    f"Riazi 2005 Table 4.3 {rs[0]['where']}", round(t0 - 0.01, 6)))
    f = {r["component"]: r for r in rows("pedersen-2024/pedersen-2024-table-11.16.csv")}
    scn = [(n, float(r["mol_percent"]), float(r["molar_mass_g_per_mol"]), round(float(r["density_g_per_cm3"]) * 1000, 6))
           for n, r in ((7, f["C7"]), (8, f["C8"]), (9, f["C9"]), (10, f["C10+"]))]
    out.append(("pcs24-table-11-17", "Stable oil of PCS24 Table 11.16 above its wax appearance temperature; by the model's "
                "authors, none of the 35 oils of the base equation (Ronningsen 1993 Table I)", characterise("table 11.16", [(NAMES[k], float(r["mol_percent"])) for k, r in f.items()
                if k in NAMES], scn[:3], scn[3]), "srk", True,
                [(kelvin(float(r["t_c"]), "C"), ATM, float(r["viscosity_cp"])) for r in rows("pedersen-2024/pedersen-2024-table-11.17-above-wat.csv")],
                "PCS24 Table 11.17 p. 332"))
    w = json.loads(next((CASES / "m5").glob("V058-*westvik*.json")).read_text("utf-8"))
    defined, scn = [], []
    for c, x in zip(w["input"]["components"], w["input"]["composition"]):
        if "molarMass" in c:
            scn.append((int(re.match(r"C(\d+)", c["name"]).group(1)), x, c["molarMass"], round(c["rho15"], 6)))
        else:
            defined.append((c["name"], x))
    out.append(("pcs24-table-10-6", "Oil of PCS24 Table 10.6 (Westvik 1997) at 100 C with the plus fraction split; at and above "
                "saturation, as one liquid", characterise("table 10.6", defined, scn[:-1], scn[-1]), "srk", True,
                [(t, p, c["expected"]) for (t, p), c in zip(w["input"]["points"], w["checks"])], "PCS24 Table 10.7 p. 290 (Westvik 1997)"))
    curve = {}
    for r in rows("eccc-2021/eccc-2021-distillation.csv"):
        curve.setdefault(r["record"], []).append({"percent": float(r["cumulative_mass_percent"]), "value": float(r["t_k"])})
    eccc = {}
    for r in rows("eccc-2021/eccc-2021-crudes.csv"):
        eccc.setdefault(r["record"], []).append(r)
    for i, rs in eccc.items():
        out.append((f"eccc-{i.lower()}", f"{rs[0]['name']} crude ({rs[0]['distillation_method']}) of the Environment and Climate Change Canada database, 2021; "
                    "curve entered as TBP by mass, ends by Riazi Eq. 3.35; 15 C, below the base equation's data",
                    {"assay": {"name": i, "curveType": "tbp", "basis": "mass", "points": curve[i], "cuts": 10, "methods": {"ends": "riazi"},
                               "bulkSpecificGravity": float(rs[0]["density_15c_kg_per_m3"]) / 1000}}, "pr", True,
                    [(float(r["t_k"]), ATM, float(r["viscosity_mpa_s"])) for r in rs], f"ECCC 2021, record {i}"))
    out.append(("hondo-hysys", "Hondo crude at 300 K and 350 K beside Aspen HYSYS V15 (a program, not a measurement; its bulk molar mass 276)",
                crude_assay(crudes["Hondo Monterey"]), "pr", True, [(300.0, ATM, 44.21855096), (350.0, 2e5, 11.28903406)],
                "HYSYS V15, run 2026-12-22 (r17a_hondo.json)"))
    return out


def main():
    locks = {}
    if "--locks" in sys.argv:
        for line in open(sys.argv[sys.argv.index("--locks") + 1], encoding="utf-8"):
            m = re.match(r"V073 \((.+?)\) \| \S+ \| (.+) = (\S+)$", line.rstrip("\n"))
            if m:
                locks[m.group(1), m.group(2)] = m.group(3)
    forms = ("pedersen2024", "lindeloff2004")

    def lock(part, keys, checks):
        for k in keys:
            v = locks.get((part, k))
            if v is not None:
                checks.append({"path": k, "expected": float(v), "tol": {"rel": 1e-6, "abs": 1e-9}, "tier": "identity", "blocking": True,
                               "source": "the engine's own value (D162)", "tolReason": "regression lock, not an accuracy claim"})

    def write(part, title, target, inp, checks):
        case = {"id": "V073", "part": part, "title": title, "milestone": 5, "target": target, "input": inp, "checks": checks}
        (CASES / f"m5/V073-{part}.json").write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8", newline="\n")

    for part, title, fluid, package, single, pts, source, *residue in build():
        hysys = part == "hondo-hysys"
        checks = []
        for t, p, mu in pts:
            at = re.sub(r"(\d)\.0( K| Pa)", r"\1\2", f"T {t} K, P {p} Pa")
            for form in forms:
                if mu is not None:
                    low = mu < 20 and not hysys and not residue
                    checks.append({"path": f"{'ratio' if low else 'factor'}({form}, {at})", "expected": 1.0, "tol": {"abs": 0.25 if low else 2.0},
                                   "tier": "black-box" if hysys else "accuracy", "blocking": False, "source": source,
                                   "tolReason": "report-only (D162 Q7); band: the claim of L04 p. 50, " +
                                   ("within 25 % below 20 mPa s" if low else "within a factor of 2 to 3 above 20 mPa s")})
                lock(part, [f"viscosity({form}, {at})", f"heavy_only({form}, {at})"], checks)
            lock(part, [f"{k}({at})" for k in ("t0", "cs_weight", "refused", "mn", "pseudo_watson_k", "default_gives_a_value")], checks)
        inp = {"fluid": fluid, "package": package, "singleLiquid": single, **({"residueFrom": residue[0]} if residue else {}),
               "points": [{"t": t, "p": p, **({"measured": mu} if mu is not None else {})} for t, p, mu in pts]}
        write(part, title, "transport.heavy_oil_viscosity", inp, checks)

    oils1, oils6 = [], {}
    for r in rows("ronningsen-1993/ronningsen-1993-table-1.csv"):
        if r["oil"] != "35":
            oils1.append({"name": r["oil"], "mw": float(r["mw"]), "rho15": round(float(r["rho15_g_per_cm3"]) * 1000, 6),
                          "points": [[t + 273.15, float(r[f"mu_{t}c"])] for t in (40, 50, 60, 70, 80) if r[f"mu_{t}c"]]})
    for r in rows("ronningsen-1993/ronningsen-1993-table-6.csv"):
        if r["newtonian"] == "yes":
            o = oils6.setdefault(r["oil"], {"name": r["oil"], "mw": float(r["mw"]), "rho15": round(float(r["rho15_g_per_cm3"]) * 1000, 6), "points": []})
            o["points"].append([float(r["t_c"]) + 273.15, float(r["mu_measured"])])
    for part, oils, title in (
            ("ronningsen-table-1", oils1, "Ronningsen 1993 Table I, 34 stabilised oils: consistency with the base equation's own fitting set, not out-of-sample; "
             "oil 35 left out (printed MW 198 contradicts Figs. 1 and 3)"),
            ("ronningsen-table-6", list(oils6.values()), "Ronningsen 1993 Table VI, oils 36 to 38, outside the fit of the base equation; Newtonian points only")):
        checks = []
        for form in forms:
            checks.append({"path": f"rms_factor({form})", "expected": 1.0, "tol": {"abs": 0.36}, "tier": "accuracy", "blocking": False,
                           "source": "Ronningsen 1993", "tolReason": "report-only (D162); band: the largest deviation of the base equation, 36 %"})
            lock(part, [f"{k}({form})" for k in ("rms_factor", "bias_factor", "worst_factor", "min_m_over_mn", "max_m_over_mn")], checks)
        write(part, title + "; each characterised as one C7+ fraction of its molar mass and density", "transport.heavy_oil_stabilised",
              {"package": "srk", "oils": oils}, checks)
    print("written")


if __name__ == "__main__":
    main()
