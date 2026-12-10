"""Writes the M5A-2 validation cases (task M5A-2, D154): V064 cutting identities, V069 published crude assays.

Run from the repository root: python validation/tools/make_cases_m5a2.py
"""

import csv
import json
import pathlib

OUT = pathlib.Path("validation/cases/m5a")

# Synthetic TBP curves (percent, K). Not data: the identities hold for any rising curve.
CRUDE = [(0, 300.0), (10, 360.0), (30, 450.0), (50, 540.0), (70, 640.0), (90, 760.0), (100, 850.0)]
KEROSENE = [(0, 420.0), (10, 440.0), (30, 465.0), (50, 485.0), (70, 505.0), (90, 530.0), (100, 545.0)]
RESIDUE = [(0, 620.0), (5, 650.0), (20, 700.0), (50, 780.0), (80, 860.0), (95, 930.0), (100, 980.0)]


def check(path, expected, tol, tier, blocking, reason):
    return {
        "path": path,
        "expected": expected,
        "tol": {"abs": tol},
        "tier": tier,
        "blocking": blocking,
        "source": "M5A-DESIGN 3.4-3.7 (D150 Q-A8, Q-A9; D154); synthetic curves",
        "tolReason": reason,
    }


def v064():
    curves = [
        {"name": "crude-vol", "pointsK": CRUDE, "basis": "volume", "bulkSg": 0.85},
        {"name": "kerosene-vol", "pointsK": KEROSENE, "basis": "volume", "bulkSg": 0.80},
        {"name": "residue-vol", "pointsK": RESIDUE, "basis": "volume", "bulkSg": 0.97},
        {"name": "crude-mass", "pointsK": CRUDE, "basis": "mass", "bulkSg": 0.85},
        {"name": "crude-mole", "pointsK": CRUDE, "basis": "mole", "bulkSg": 0.85},
        {
            "name": "crude-le-in-curve-mass",
            "pointsK": CRUDE,
            "basis": "volume",
            "bulkSg": 0.85,
            "lightEnds": {
                "items": [["propane", 0.01], ["isobutane", 0.01], ["n-butane", 0.02], ["n-pentane", 0.03]],
                "basis": "mass",
                "inCurve": True,
            },
        },
        {
            "name": "crude-le-in-curve-mole",
            "pointsK": CRUDE,
            "basis": "mass",
            "bulkSg": 0.85,
            "lightEnds": {
                "items": [["methane", 0.02], ["ethane", 0.03], ["CO2", 0.01], ["H2S", 0.005], ["N2", 0.005]],
                "basis": "mole",
                "inCurve": True,
            },
        },
        {
            "name": "crude-le-beside-mole",
            "pointsK": CRUDE,
            "basis": "volume",
            "bulkSg": 0.85,
            "lightEnds": {"items": [["methane", 0.10], ["propane", 0.05]], "basis": "mole", "inCurve": False},
        },
    ]
    ident = "identity"
    return {
        "id": "V064",
        "part": "cutting identities",
        "title": "Cutting the working TBP curve: fractions sum to 1 on every basis, bulk SG reproduced, equal TBP "
        "widths, Tb inside each cut, light ends at the foot, VABP independent of N (synthetic curves; volume, mass, "
        "mole bases; light ends in and beside the curve)",
        "milestone": 5,
        "target": "assay.cutting_identity",
        "input": {"curves": curves, "counts": [2, 5, 10, 25, 50]},
        "checks": [
            check("max_fraction_sum_dev", 0.0, 1e-12, ident, True, "normalisation (round-off only)"),
            check("max_bulk_sg_dev", 0.0, 1e-12, ident, True, "D150 Q-A9: one Watson K solved to bulk SG (Brent, 1e-15 rel)"),
            check("max_width_dev_k", 0.0, 1e-8, ident, True, "equal TBP temperature widths (3.4); percents by Brent 1e-12"),
            check("tb_outside_cut", 0.0, 0.0, ident, True, "a volume average lies inside the range (Q-A8)"),
            check("max_cut_count_dev", 0.0, 0.0, ident, True, "N cuts asked, N given"),
            check("max_light_end_foot_dev", 0.0, 1e-11, ident, True, "3.6: the first cut starts at the light ends' share (fixed point 1e-13)"),
            check("max_vabp_spread_k", 0.0, 1e-8, ident, True, "the cut Tb are volume averages, so VABP is the curve's mean for every N"),
        ],
    }


# ---- V069: Riazi (2005) Table 4.3 (pp. 157-159), transcribed in validation/literature/riazi-2005 -----------------

TABLE_4_3 = pathlib.Path("validation/literature/riazi-2005/riazi-2005-table-4.3-crude-assays.csv")
WHERE = "Riazi (2005) ASTM MNL50 pp. 157-159 Table 4.3"


def kelvin(t, unit):
    t = float(t)
    return (t - 32.0) / 1.8 + 273.15 if unit == "F" else t + 273.15


def sg_of(row):
    """SG 60/60: printed SG, else from API, else the density at 15 C (kg/L) taken as SG (Brent: d15 0.8334 against
    SG 0.8333 from its API 38.3; the difference is below 0.001, inside the comparison's label)."""
    if row["sg_60_60"]:
        return float(row["sg_60_60"])
    if row["api"]:
        return 141.5 / (float(row["api"]) + 131.5)
    if row["density_15c_kg_l"]:
        return float(row["density_15c_kg_l"])
    return None


def table_4_3():
    rows = list(csv.DictReader(TABLE_4_3.open(encoding="utf-8")))
    by = {}
    for r in rows:
        by.setdefault(r["crude"], []).append(r)
    return by


def rng(rows, t0, t1):
    hit = [r for r in rows if r["kind"] == "range" and r["t_start"] == t0 and r["t_end"] == t1]
    assert len(hit) == 1, (t0, t1)
    return hit[0]


# Each crude: the non-overlapping scheme (start, ends), the residue, how the curve starts, how bulk SG is set, the
# printed ranges compared (report-only; a residue alone is not compared: its SG is an input) and the table's own overlapping sums (blocking, within printed rounding).
SCHEMES = {
    "Brent Blend": dict(
        scheme=[("IBP", "150"), ("150", "230"), ("230", "350"), ("350", "375"), ("375", "550")],
        residue=("550", "+"),
        start_light_end="n-pentane",
        bulk="printed",
        extra_cuts=["95", "175"],
        compare=[("IBP", "95"), ("95", "175"), ("IBP", "150"), ("150", "230"), ("230", "350"), ("350", "375"),
                 ("375", "550"), ("350", "+")],
        sums=[("350+ = 350-375 + 375-550 + 550+, vol", [("350", "375"), ("375", "550"), ("550", "+")], ("350", "+"), "yield_vol_pct"),
              ("350+ = 350-375 + 375-550 + 550+, wt", [("350", "375"), ("375", "550"), ("550", "+")], ("350", "+"), "yield_wt_pct")],
    ),
    "Arabian Light": dict(
        scheme=[("68", "347"), ("347", "563"), ("563", "650"), ("650", "1049"), ("1049", "1500")],
        residue=None,
        start_k=True,
        bulk="whole",
        extra_cuts=["761", "878"],
        compare=[("347", "563"), ("563", "650"), ("650", "1049"), ("650", "1500"), ("761", "1500"), ("878", "1500"),
                 ("1049", "1500")],
        sums=[("650-1500 = 650-1049 + 1049-1500", [("650", "1049"), ("1049", "1500")], ("650", "1500"), "yield_vol_pct")],
    ),
    "Kuwait Export": dict(
        scheme=[("over point", "140"), ("140", "170"), ("170", "310"), ("310", "520"), ("520", "680")],
        # 680 F+ = gas oil 680-1000 + residuum 1000 F+ (VEFV): the VEFV cut point never enters the TBP curve.
        residue="kuwait-680+",
        start_light_end="n-butane",
        bulk="printed",
        extra_cuts=[],
        compare=[("over point", "140"), ("140", "170"), ("170", "310"), ("310", "520"), ("520", "680")],
        sums=[],
    ),
    "Fereidoon": dict(
        scheme=[("C5", "200"), ("200", "320"), ("320", "520"), ("520", "650")],
        residue=("650", "+"),
        start_light_end="n-pentane",
        bulk="printed",
        extra_cuts=[],
        compare=[("C5", "200"), ("200", "320"), ("320", "520"), ("520", "650")],
        sums=[],
    ),
    "Hondo Monterey": dict(
        scheme=[("68", "347"), ("347", "563"), ("563", "650"), ("650", "1049"), ("1049", "1500")],
        residue=None,
        start_k=True,
        bulk="whole",
        extra_cuts=["761", "878"],
        compare=[("347", "563"), ("563", "650"), ("650", "1049"), ("650", "1500"), ("761", "1500"), ("878", "1500"),
                 ("1049", "1500")],
        sums=[("650-1500 = 650-1049 + 1049-1500", [("650", "1049"), ("1049", "1500")], ("650", "1500"), "yield_vol_pct")],
    ),
    "Boscan": dict(
        scheme=[("82", "200"), ("200", "300"), ("300", "350"), ("350", "400"), ("400", "500"), ("500", "550"),
                ("550", "650")],
        residue=("650", "+"),
        start_k=True,
        bulk="whole",
        extra_cuts=[],
        compare=[("400", "500"), ("500", "550"), ("550", "650")],
        sums=[],
    ),
}

EXCLUDED = {
    "Pennington": "no yield is printed for 300-340 F while the printed yields (light ends, C5-200, 200-300, 340-470, "
    "470-650, 650+) already sum to 100.0 %: no rising curve passes through these points",
}


def rounding(values):
    """Half a unit of the last printed digit of each value, summed (the printed sums' rounding)."""
    tol = 0.0
    for v in values:
        d = len(v.split(".")[1]) if "." in v else 0
        tol += 0.5 * 10.0 ** (-d)
    return tol


def crude_input(name, rows, sch):
    unit = rows[0]["unit"]
    whole = [r for r in rows if r["kind"] == "whole"][0]
    le = [r for r in rows if r["kind"] == "light_ends"]
    scheme = [rng(rows, a, b) for a, b in sch["scheme"]]
    ends = [kelvin(r["t_end"], unit) for r in scheme]
    yields = [float(r["yield_vol_pct"]) for r in scheme]
    if sch["residue"] == "kuwait-680+":
        go, res = rng(rows, "680", "1000"), rng(rows, "1000", "+")
        yg, yr = float(go["yield_vol_pct"]), float(res["yield_vol_pct"])
        residue = (yg + yr, (yg * sg_of(go) + yr * sg_of(res)) / (yg + yr))
        residue_rows = [go, res]
    elif sch["residue"]:
        rr = rng(rows, *sch["residue"])
        residue = (float(rr["yield_vol_pct"]), sg_of(rr))
        residue_rows = [rr]
    else:
        residue, residue_rows = None, []
    if sch["bulk"] == "printed":
        parts = [(y, sg_of(r)) for y, r in zip(yields, scheme)] + ([residue] if residue else [])
        assert all(s is not None for _, s in parts), name
        bulk = sum(y * s for y, s in parts) / sum(y for y, _ in parts)
    else:
        bulk = sg_of(whole)
    printed = yields + ([residue[0]] if residue else [])
    printed_total = sum(printed) + sum(float(r["yield_vol_pct"] or 0.0) for r in le)
    inp = {
        "name": name,
        "endsK": ends,
        "yields": yields,
        "residue": list(residue) if residue else None,
        "bulkSg": bulk,
        "wholeSg": sg_of(whole) if sch["bulk"] == "printed" else None,
        "cutsK": sorted(set(ends[:-1] + [kelvin(t, unit) for t in sch["extra_cuts"]])),
        "ranges": [],
        "sumChecks": [],
        "printedTotal": printed_total,
    }
    if sch.get("start_k"):
        inp["startK"] = kelvin(sch["scheme"][0][0], unit)
    else:
        inp["startLightEnd"] = sch["start_light_end"]
    first = sch["scheme"][0][0]
    for a, b in sch["compare"]:
        r = rng(rows, a, b)
        inp["ranges"].append({
            "label": f"{a}-{b} {unit}" if b != "+" else f"{a}+ {unit}",
            "t0K": None if a == first else kelvin(a, unit),
            "t1K": None if b == "+" else kelvin(b, unit),
            "sg": sg_of(r),
            "watsonK": float(r["watson_k"]) if r["watson_k"] else None,
        })
    checks = []
    for label, parts, total, col in sch["sums"]:
        pv = [rng(rows, *p)[col] for p in parts]
        tv = rng(rows, *total)[col]
        inp["sumChecks"].append({"label": label, "parts": [float(v) for v in pv], "total": float(tv)})
        checks.append(chk(f"sum_dev({name}, {label})", 0.0, rounding(pv + [tv]), "exact", True,
                          f"{WHERE}: the table's own sum, within its printed rounding (D154 Q-E4 (a))"))
    checks.append(chk(f"fraction_sum_dev({name})", 0.0, 1e-12, "identity", True, "normalisation (round-off only)"))
    checks.append(chk(f"bulk_sg_dev({name})", 0.0, 1e-12, "identity", True,
                      "D150 Q-A9: one Watson K solved to the bulk SG of what the curve covers"))
    for g in inp["ranges"]:
        closed_end = inp["residue"] is None and g["t1K"] is not None and abs(g["t1K"] - ends[-1]) < 1e-9
        if g["sg"] is not None and closed_end:
            checks.append(chk(f"kw_equal_tb_minus_curve_k({name}, {g['label']})", 20.0, 34.0, "accuracy", False,
                              "D154 Q-E1 (a): the residue Tb rule (cuts' Watson K at the range's printed SG) against "
                              "the range's volume-average Tb on the measured curve, out of sample; the warning's "
                              "-14 to +54 K band; report-only"))
    # closure_gap_pct, whole_sg_dev_pct, cut_watson_k, bulk_watson_k, residue_tb_k, sg_dev_pct and kw_dev are outputs without a check: they are reported
    # (VALIDATION.md V069) and carried by the determinism hash, with no tolerance to invent.
    notes = {
        "bulk": "volume average of the printed SGs of the scheme and residue" if sch["bulk"] == "printed"
        else "whole-crude SG",
    }
    return inp, checks, notes


def chk(path, expected, tol, tier, blocking, reason):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": tier, "blocking": blocking,
            "source": WHERE, "tolReason": reason}


def v069():
    by = table_4_3()
    assert set(by) == set(SCHEMES) | set(EXCLUDED), sorted(by)
    crudes, checks = [], []
    for name, sch in SCHEMES.items():
        inp, ch, _ = crude_input(name, by[name], sch)
        crudes.append(inp)
        checks.extend(ch)
    return {
        "id": "V069",
        "part": "published crude assays",
        "title": "Riazi (2005) Table 4.3: six of the seven crude assays cut at the table's own boundaries (Pennington "
        "excluded: " + EXCLUDED["Pennington"] + "). Light ends beside the curve; Brent, Kuwait, Fereidoon start at "
        "the heaviest light end (D154 Q-E2 (a)); Kuwait's VEFV 1000 F+ residuum is not used as a TBP point (its "
        "residue is 680 F+); Arabian Light and Hondo are closed at 1500 F (Arabian Light's 1.52 % above 1500 F has "
        "no data; Hondo's light ends, 0.62 vol %, are in its whole-crude SG). No assay prints both light ends and "
        "an IBP temperature, so the Q-E2 rule has no published comparison here. Identities and the table's own sums "
        "blocking; every comparison report-only (D154 Q-E4 (a)).",
        "milestone": 5,
        "target": "assay.crude_table_4_3",
        "input": {"crudes": crudes},
        "checks": checks,
    }


def write(case, name):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    write(v064(), "V064-cutting-identities.json")
    write(v069(), "V069-table-4.3-crude-assays.json")
