"""Writes the M5A-5 validation cases (task M5A-5, D157): V071, a stream's distillation curves from its composition.

Run from the repository root: python validation/tools/make_cases_m5a5.py
The bands were ruled before any run (D157 Q-I11).
"""

import csv
import json
import pathlib

from make_cases_m5a2 import CRUDE, KEROSENE, SCHEMES, kelvin, rng, table_4_3

OUT = pathlib.Path("validation/cases/m5a")
LIT = pathlib.Path("validation/literature/riazi-2005")
RULED = "D157 Q-I11 (M5 coordinator, 2026-12-22), ruled before any run"
COUNTS = [5, 10, 20, 40]


def rows(name):
    return list(csv.DictReader((LIT / name).open(encoding="utf-8")))


def column(name, pct, col, offset=273.15):
    return [[float(r[pct]), float(r[col]) + offset] for r in rows(name) if r[col]]


def check(path, expected, tol, blocking, reason, source=RULED, tier="identity"):
    return {
        "path": path,
        "expected": expected,
        "tol": {"abs": tol},
        "tier": tier,
        "blocking": blocking,
        "source": source,
        "tolReason": reason,
    }


def write(slug, part, title, target, inp, checks):
    case = {
        "id": "V071",
        "part": part,
        "title": title,
        "milestone": 5,
        "target": target,
        "input": inp,
        "checks": checks,
    }
    (OUT / f"V071-{slug}.json").write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8", newline="\n")


def closed_crude(name):
    """The whole printed curve of a crude closed at 1500 F, every printed boundary included."""
    r = table_4_3()[name]
    s = SCHEMES[name]
    ys = [float(rng(r, a, b)["yield_vol_pct"]) for a, b in s["scheme"]]
    total, cum = sum(ys), 0.0
    pts = [(0.0, kelvin(s["scheme"][0][0], "F"))]
    for y, (_, b) in zip(ys, s["scheme"]):
        cum += y
        pts.append((100.0 * cum / total, kelvin(b, "F")))
    pts[-1] = (100.0, pts[-1][1])
    for t in s["extra_cuts"]:
        pts.append((100.0 * (1.0 - float(rng(r, t, "1500")["yield_vol_pct"]) / total), kelvin(t, "F")))
    sg = float(next(x for x in r if x["kind"] == "whole")["sg_60_60"])
    return sorted([list(p) for p in pts]), sg


# Largest D86 error of each round trip as first measured, K (D157, ruling of 2026-12-22): the lock is 1.5 times it.
D86_MEASURED_K = {"kerosene": 1.6, "gas-oil-d86": 3.2, "arabian-light": 7.5, "crude-volume": 14.0}


def round_trip(slug, title, inp, d86):
    checks = [
        check("max_interior_err_per_w", 0.0, 0.5, True, "half a cut's TBP width: the leading error of the staircase, "
              "a criterion and not a proven bound"),
        check("max_end_err_per_w", 0.0, 1.0, True, "one cut width inside the end cuts"),
        check("convergence_violations", 0.0, 0.0, True, "the largest interior error falls at every step of N"),
        check("max_cut_mean_dev_k", 0.0, 1e-9, True, "every cut's Tb returned (quadrature)"),
        check("falling_steps", 0.0, 0.0, True, "a TBP curve never falls"),
        check("max_basis_dev_k", 0.0, 1e-9, True, "volume, mass and mole curves agree at the same place"),
        check("order_changed_bits", 0.0, 0.0, True, "component order changes no bit"),
    ]
    if d86:
        checks.append(check("d86_max_err_per_band", 0.0, 1.0, True, "the TBP bands propagated through the inverse chain"))
    if slug in D86_MEASURED_K:
        k = D86_MEASURED_K[slug]
        checks.append(check("d86_max_err_k", 0.0, round(1.5 * k, 2), True, f"regression lock: 1.5 x the measured {k} K; it "
                            "guards against change and claims no accuracy", "D157, lock on measured values (M5 coordinator, "
                            "2026-12-22)"))
    write(f"round-trip-{slug}", f"round trip, {slug}", title, "assay.stream_round_trip", {**inp, "counts": COUNTS}, checks)


def main():
    synthetic = "synthetic curve"
    round_trip("crude-volume", f"Assay to cuts to stream to TBP and D86: {synthetic}, volume basis",
               {"kind": "tbp", "pointsK": CRUDE, "basis": "volume", "bulkSg": 0.85}, False)
    round_trip("crude-mass", f"Assay to cuts to stream to TBP: {synthetic}, mass basis",
               {"kind": "tbp", "pointsK": CRUDE, "basis": "mass", "bulkSg": 0.85}, False)
    round_trip("crude-mole", f"Assay to cuts to stream to TBP: {synthetic}, mole basis",
               {"kind": "tbp", "pointsK": CRUDE, "basis": "mole", "bulkSg": 0.85}, False)
    round_trip("crude-light-ends", f"Assay with light ends in the curve to stream to TBP: {synthetic}",
               {"kind": "tbp", "pointsK": CRUDE, "basis": "volume", "bulkSg": 0.85,
                "lightEndsInCurve": [["propane", 0.01], ["CO2", 0.005], ["n-butane", 0.02]]}, False)
    round_trip("kerosene", f"Assay to cuts to stream to TBP and D86: {synthetic}",
               {"kind": "tbp", "pointsK": KEROSENE, "basis": "volume", "bulkSg": 0.80}, True)
    gas_oil = column("riazi-2005-table-3.14-gas-oil-d86.csv", "vol_pct", "t_exp_k", 0.0)
    round_trip("gas-oil-d86", "Riazi (2005) Table 3.14 (p. 110) gas-oil D86 to TBP to cuts to stream to D86 (no SG "
               "is printed: 0.85 taken, which no volume-basis result depends on)",
               {"kind": "d86", "pointsK": gas_oil, "bulkSg": 0.85}, True)
    for name, slug in [("Arabian Light", "arabian-light"), ("Hondo Monterey", "hondo")]:
        pts, sg = closed_crude(name)
        round_trip(slug, f"{name}, Riazi (2005) Table 4.3 (p. 158): TBP to cuts to stream to TBP",
                   {"kind": "tbp", "pointsK": pts, "basis": "volume", "bulkSg": sg}, False)

    d1160 = rows("riazi-2005-table-3.13-d1160-tbp.csv")
    pct = next(k for k in d1160[0] if "pct" in k)
    col = next(k for k in d1160[0] if k.startswith("d1160"))
    curves = [
        {"name": "Table 3.6 D86", "kind": "d86", "pointsK": column("riazi-2005-table-3.6-naphtha-kerosene.csv", "vol_pct", "d86_c")},
        {"name": "Table 3.8 D86", "kind": "d86", "pointsK": column("riazi-2005-table-3.8-kerosene-d86-tbp.csv", "vol_pct", "d86_c")},
        {"name": "Table 3.14 D86", "kind": "d86", "pointsK": gas_oil},
        {"name": "Table 3.8 D86, Riazi-Daubert", "kind": "d86", "method": "riaziDaubert1986",
         "pointsK": column("riazi-2005-table-3.8-kerosene-d86-tbp.csv", "vol_pct", "d86_c")},
        {"name": "Table 3.10 D2887", "kind": "d2887", "pointsK": column("riazi-2005-table-3.10-sd-tbp.csv", "pct", "sd_c")},
        {"name": "Table 3.13 D1160, SG 0.90", "kind": "d1160", "sg": 0.90,
         "pointsK": [[float(r[pct]), float(r[col]) + 273.15] for r in d1160 if r[col]]},
    ]
    expected_points = {"Table 3.6 D86": 6, "Table 3.8 D86": 6, "Table 3.14 D86": 7, "Table 3.8 D86, Riazi-Daubert": 6,
                       "Table 3.10 D2887": 5, "Table 3.13 D1160, SG 0.90": 5}
    checks = []
    for c in curves:
        checks.append(check(f"dev_k({c['name']})", 0.0, 1e-9, True, "the inverse of the same equations"))
        checks.append(check(f"points({c['name']})", expected_points[c["name"]], 0.0, True, "every point comes back"))
    write("inverse", "inversion", "D86, D2887 and D1160 to TBP and back by the inverted equations (Riazi 2005 worked "
          "examples)", "assay.stream_inverse_identity", {"curves": curves}, checks)

    write("plateaus", "plateaus", "A single compound and two compounds: flat curves at their boiling points (n-hexane, "
          "toluene; Riazi (2005) Table 2.1)", "assay.stream_plateaus",
          {"light": [341.85, 86.2, 0.6651], "heavy": [383.75, 92.1, 0.8741]},
          [check("one_max_dev_k", 0.0, 0.0, True, "a pure compound boils at one temperature"),
           check("two_max_dev_k", 0.0, 0.0, True, "two plateaus"),
           check("two_jump_dev_k", 0.0, 1e-9, True, "the mean of the two sides at the jump (D157 Q-I3)")])

    # Synthetic pseudo-components, equal moles inside each group; names and values are not data.
    naphtha = [[f"NAP{t}", float(t), 95.0 + (t - 345) * 0.4, 0.70 + (t - 345) * 6e-4] for t in range(345, 436, 15)]
    heavy = [[f"RES{t}", float(t), 330.0 + (t - 640) * 1.2, 0.90 + (t - 640) * 3e-4] for t in range(640, 721, 20)]
    filled = [[f"MID{t}", float(t), 130.0 + (t - 450) * 1.05, 0.765 + (t - 450) * 7e-4] for t in range(450, 631, 15)]
    ruled = "D157, gap ruling (M5 coordinator, 2026-12-22)"

    def moles(cuts):
        vol = [c[3] / c[2] for c in cuts]  # one volume of each cut
        total = sum(vol)
        return [[*c, v / total] for c, v in zip(cuts, vol)]

    def flags(w):
        return [check(f"{k}_gap_warned", w, 0.0, True, "the gap warning is given exactly where cuts lie far apart", ruled)
                for k in ("tbp", "d86", "d2887")]

    write("gap", "gap, naphtha with residue", "A naphtha blended with a residue, nothing boiling between 435 and 640 K: the "
          "sloped points are named as estimates in the TBP, D86 and D2887 (synthetic)", "assay.stream_gap",
          {"cuts": moles(naphtha + heavy), "neighbours": ["NAP435", "RES640"]},
          flags(1.0) + [check("names_both", 1.0, 0.0, True, "both neighbours named", ruled)])
    write("no-gap", "gap, contiguous", "The same naphtha and residue with the range between them filled: no gap warning "
          "(synthetic)", "assay.stream_gap", {"cuts": moles(naphtha + filled + heavy)}, flags(0.0))

    pairs = [
        {"name": "Table 3.6, D86", "kind": "d86",
         "tbpK": column("riazi-2005-table-3.6-naphtha-kerosene.csv", "vol_pct", "tbp_c"),
         "measuredK": column("riazi-2005-table-3.6-naphtha-kerosene.csv", "vol_pct", "d86_c")},
        {"name": "Table 3.8, D86", "kind": "d86",
         "tbpK": column("riazi-2005-table-3.8-kerosene-d86-tbp.csv", "vol_pct", "tbp_c"),
         "measuredK": column("riazi-2005-table-3.8-kerosene-d86-tbp.csv", "vol_pct", "d86_c")},
        {"name": "Table 3.10, D2887", "kind": "d2887",
         "tbpK": column("riazi-2005-table-3.10-sd-tbp.csv", "pct", "tbp_c"),
         "measuredK": column("riazi-2005-table-3.10-sd-tbp.csv", "pct", "sd_c")},
    ]
    withheld = []
    for name in ["Arabian Light", "Hondo Monterey"]:
        pts, sg = closed_crude(name)
        withheld.append({"name": name, "pointsK": pts, "bulkSg": sg, "cutsK": [kelvin(t, "F") for t in ("347", "650", "1049")]})
    v069 = json.loads(next(OUT.glob("V069*.json")).read_text(encoding="utf-8"))["input"]["crudes"]
    opened = []
    for c in v069:
        if not c.get("residue"):
            continue
        total, cum, pts = sum(c["yields"]) + c["residue"][0], 0.0, []
        if c.get("startK"):
            pts.append([0.0, c["startK"]])
        for t, y in zip(c["endsK"], c["yields"]):
            cum += y
            pts.append([100.0 * cum / total, t])
        d = {"name": c["name"], "pointsK": pts, "bulkSg": c["bulkSg"], "residueSg": c["residue"][1], "cutsK": c["cutsK"]}
        if c.get("startLightEnd"):
            d["startLightEnd"] = c["startLightEnd"]
        opened.append(d)
    where = "Riazi (2005) ASTM MNL50 pp. 103-106, 157-159"
    report = "report-only (D157 Q-I11); the measured pairs come from the data bank the methods were fitted on"
    checks = [check(f"aad_k({p['name']})", 0.0, 10.0, False, report, where, "accuracy") for p in pairs]
    checks += [check(f"withheld_max_per_w({c['name']})", 0.0, 0.5, False, "report-only: printed boundaries that were "
                     "not cuts", where, "accuracy") for c in withheld]
    for c in opened:
        checks.append(check(f"open_interior_err_per_w({c['name']})", 0.0, 0.5, True, "half a cut's TBP width, interior "
                            "cuts of an open crude (the ruled band; added after the closed curves had run)"))
        checks.append(check(f"open_end_err_per_w({c['name']})", 0.0, 1.0, True, "one cut width: the first cut and the "
                            "last below the residue (the ruled band; added after the closed curves had run)"))
    write("published", "published curves", "Measured TBP to D86 and D2887 (Riazi Tables 3.6, 3.8, 3.10); Table 4.3 crudes "
          "at printed boundaries withheld from the cuts; open crudes with a residue lump", "assay.stream_published",
          {"pairs": pairs, "withheld": withheld, "open": opened}, checks)


if __name__ == "__main__":
    main()
