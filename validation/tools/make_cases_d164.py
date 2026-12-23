"""Writes the D164 validation cases: V074, the density of phases with pseudo-components.

Run from the repository root: python validation/tools/make_cases_d164.py
The limits on measured data are locks at 1.5 times the value first measured (MEASURED below): they guard against a change and
claim no accuracy.
"""

import csv
import json
import math
import pathlib

OUT = pathlib.Path("validation/cases/m5a")
NIST = pathlib.Path("validation/literature/nistir-6659")
ECCC = pathlib.Path("validation/literature/eccc-crude-oils")
C0 = 273.15

# First run of each comparison, 2026-12-22 (D164).
MEASURED = json.loads(pathlib.Path("validation/tools/d164_measured.json").read_text(encoding="utf-8"))


def rows(p):
    return list(csv.DictReader(p.open(encoding="utf-8")))


def api_mw(tb, sg):
    """Riazi (2005) Eq. 2.51."""
    return (42.965 * math.exp(2.097e-4 * tb - 7.78712 * sg + 2.08476e-3 * tb * sg) * tb**1.26007 * sg**4.98308)


def check(path, tol, reason, source, tier="accuracy", expected=0.0, blocking=True):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": tier, "blocking": blocking, "source": source,
            "tolReason": reason}


def lock(path, source):
    v = MEASURED[path]
    return check(path, float(f"{1.5 * v:.3g}"), f"regression lock, 1.5 x the measured {v:.3g}; no accuracy claim", source)


def write(slug, part, title, inp, checks):
    case = {"id": "V074", "part": part, "title": title, "milestone": 5, "target": "density.pseudo", "input": inp,
            "checks": checks}
    (OUT / f"V074-{slug}.json").write_text(json.dumps(case, indent=1) + "\n", encoding="utf-8", newline="\n")


def errors(fluids, source):
    out = []
    for f in fluids:
        n = len(f.get("density", [])) + len(f.get("zFactor", []))
        out += [lock(f"aad_pct({f['name']})", source), lock(f"max_pct({f['name']})", source),
                check(f"n({f['name']})", 0.0, "every point compared", source, "identity", float(n))]
    return out


HONDO = [(0, 293.15), (15.1245, 448.15), (30.1190, 568.15), (36.2809, 616.483), (61.3084, 838.15), (100, 1088.706)]
KEROSENE = [(0, 420.0), (10, 440.0), (30, 465.0), (50, 485.0), (70, 505.0), (90, 530.0), (100, 545.0)]


def assay(points, sg, basis="volume"):
    return {"name": "a", "points": [{"percent": p, "value": t} for p, t in points], "basis": basis,
            "bulkSpecificGravity": sg, "cuts": 10}


def v067_oil():
    c = json.loads((OUT / "V068-lumping-v067-oil-pr.json").read_text(encoding="utf-8"))
    return c["input"]["unlumped"]["characterizeFluid"]


def condensate():
    """Pedersen et al. (2024) Table 3.8, p. 58 (page image)."""
    defined = [("nitrogen", 0.60), ("carbon dioxide", 3.34), ("methane", 74.16), ("ethane", 7.90), ("propane", 4.15),
               ("isobutane", 0.71), ("n-butane", 1.44), ("isopentane", 0.53), ("n-pentane", 0.66), ("n-hexane", 0.81)]
    scn = [(7, 1.20, 91, 746), (8, 1.15, 104, 770), (9, 0.63, 119, 788), (10, 0.50, 133, 795), (11, 0.29, 144, 790),
           (12, 0.27, 155, 802), (13, 0.28, 168, 814), (14, 0.22, 181, 824), (15, 0.17, 195, 833), (16, 0.15, 204, 836),
           (17, 0.14, 224, 837), (18, 0.09, 234, 839), (19, 0.13, 248, 844)]
    return {"fluids": [{"name": "c", "defined": [{"compound": n, "amount": a} for n, a in defined],
                        "carbonNumbers": [{"carbonNumber": n, "amount": a, "molecularWeight": m, "density15c": r}
                                          for n, a, m, r in scn],
                        "plus": {"carbonNumber": 20, "amount": 0.47, "molecularWeight": 362, "density15c": 877}}]}


def main():
    own = "D164: an assay's bulk SG is its input"
    fl = [{"name": f"{n} {p}", "package": p, "assay": assay(c, sg)} for n, c, sg in
          [("Hondo", HONDO, 0.9377), ("kerosene", KEROSENE, 0.80)] for p in ("PR", "PR78", "SRK")]
    write("given-sg", "given SG", "An assay's liquid at 60 F and 1 atm has the SG it was given (Hondo, Riazi (2005) Table 4.3; "
          "synthetic kerosene)", {"fluids": fl},
          [check(f"sg_dev({f['name']})", 1e-6, "exact anchor (coordinator's limit)", own, "identity") for f in fl])

    samples = {r["sample"]: r for r in rows(NIST / "nistir-6659-samples.csv")}
    pts = rows(NIST / "nistir-6659-compressed-density-subset.csv")
    fl = []
    for n, s in samples.items():
        tb, r15 = float(s["t_50pct_head_c"]) + C0, float(s["rho_15c_0.101mpa_kg_m3"])
        fl.append({"name": n, "package": "PR", "single": {"tbK": tb, "molarMass": api_mw(tb, r15 / 1000), "rho15": r15},
                   "density": [[float(p["t_k"]), float(p["p_mpa"]), float(p["density_kg_m3"])] for p in pts if p["sample"] == n]})
    src = "NISTIR 6659 (Bruno, Huber, Laesecke, Lemmon et al.), Tables 13, 15, 20-24"
    write("jet-fuels", "jet fuels", "Three Jet A samples, a JP-8 and the synthetic S-8, each as one pseudo-component from its 50 % "
          "point and its density at 15 C, against measured density, 270 to 470 K, to 40 MPa", {"fluids": fl}, errors(fl, src))

    oil = [[370.65, p / 10, d * 1000] for p, d in [(351.4, 0.670), (323.2, 0.667), (301.5, 0.664), (275.9, 0.660),
                                                   (250.1, 0.656), (226.1, 0.652), (205.9, 0.649), (200.0, 0.645)]]
    z = [[428.15, p / 10, v] for p, v in [(597.1, 1.3729), (577.8, 1.3450), (560.9, 1.3208), (540.5, 1.2902), (519.5, 1.2596),
                                          (495.1, 1.2244), (479.8, 1.2027), (462.7, 1.1779), (449.9, 1.1589), (434.8, 1.1367),
                                          (412.0, 1.1043), (393.0, 1.0793), (388.0, 1.0740)]]
    fl = []
    for p in ("PR", "SRK"):
        fl.append({"name": f"live oil, Table 3.13, {p}", "package": p,
                   "characterizeFluid": {**v067_oil(), "propertyPackage": p, "groups": 6}, "density": oil})
        fl.append({"name": f"gas condensate, Table 3.9, {p}", "package": p,
                   "characterizeFluid": {**condensate(), "propertyPackage": p, "groups": 6}, "zFactor": z})
    src = "Pedersen, Christensen and Shaikh (2024), Tables 3.6 and 3.13 (pp. 56, 64), 3.8 and 3.9 (pp. 58-59), page images"
    write("reservoir-fluids", "reservoir fluids", "A live oil at 97.5 C and 200 to 351 bar, and a gas condensate at 155 C above its "
          "dew point (388 to 597 bar), against measured densities and Z-factors", {"fluids": fl}, errors(fl, src))

    sg = 750.7 / 999.016
    tb = (11.9 * sg) ** 3 / 1.8
    f_k = lambda f: (f - 32) / 1.8 + C0  # noqa: E731
    psi = 6.894757293168361e-3
    fl = [{"name": "naphtha", "package": "PR", "single": {"tbK": tb, "molarMass": api_mw(tb, sg), "sg": sg},
           "density": [[f_k(362), 72 * psi, 593.1], [f_k(500), 390 * psi, 494.8]]}]
    write("naphtha", "naphtha", "A naphtha of 0.7507 g/ml at 60 F and Watson K 11.9 at 362 F and 500 F (reduced temperature 0.79 and "
          "0.92), measured", {"fluids": fl}, errors(fl, "API Technical Data Book (1966), Procedure 6A3.2, p. 6-42, page image"))

    den, cut = rows(ECCC / "eccc-density.csv"), rows(ECCC / "eccc-distillation.csv")
    fl = []
    for oid in dict.fromkeys(r["oil_id"] for r in den):
        d = [r for r in den if r["oil_id"] == oid]
        r15 = float(next(r for r in d if float(r["t_c"]) == 15.0)["density_kg_m3"])
        c = [(float(r["cumulative_mass_pct"]), float(r["t_c"]) + C0) for r in cut if r["oil_id"] == oid]
        end = 1088.706 if c[-1][1] < 1038.706 else c[-1][1] + 100
        o = next(r for r in d if float(r["t_c"]) != 15.0)
        fl.append({"name": oid, "package": "PR", "datum15c": True,
                   "assay": assay([(0.0, 293.15), *c, (100.0, end)], r15 / 1000, "mass"),
                   "density": [[float(o["t_c"]) + C0, 0.101325, float(o["density_kg_m3"])]]})
    src = "Environment and Climate Change Canada, Crude Oil and Petroleum Product Database (2021), Open Government Licence - Canada"
    g = "Canadian crudes"
    write("canadian-crudes", "Canadian crudes", "53 crude oils and bitumen blends from their distillation and density at 15 C, against "
          "their measured density at 0 C (one at 5 C)", {"fluids": fl, "group": g},
          [lock(f"rms_kg_m3({g})", src), lock(f"max_kg_m3({g})", src),
           check(f"n({g})", 0.0, "every oil compared", src, "identity", float(len(fl)))])


if __name__ == "__main__":
    main()
