"""Checks on the M4-5 transcriptions (D129): counts, ranges, ordering, and consistency identities. Reads only the CSVs.
Usage: python check_water_pairs.py   (prints failures; exit 1 if any)."""
import csv, os, sys, collections, statistics

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
WP = os.path.join(ROOT, "water-pairs")


def rd(*p):
    with open(os.path.join(ROOT, *p), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def check():
    bad = []
    def eq(name, got, want):
        if got != want:
            bad.append(f"{name}: {got} rows, expected {want}")
    sds = rd("water-pairs", "sds81_evaluated.csv")
    eq("SDS-81 rows", len(sds), 1332)
    for r in sds:
        if r["x"] and not 0 < float(r["x"]) < 1:
            bad.append(f"SDS x outside (0,1): {r}")
    g = collections.defaultdict(list)
    for r in sds:
        g[(r["compound"], r["side"])].append(float(r["T_K"]))
    for k, v in g.items():
        if v != sorted(v):
            bad.append(f"SDS T not ascending {k}")
    kim = rd("water-pairs", "kim2008_mea_mdea_water_vle.csv")
    eq("Kim MEA", sum(r["system"].startswith("MEA") for r in kim), 87)
    eq("Kim MDEA", sum(r["system"].startswith("MDEA") for r in kim), 61)
    for r in kim:   # T within 2 C of the set's nominal temperature
        nom = [int(s) for s in r["set"].replace("C", " ").split() if s.isdigit() and int(s) in (40, 60, 80, 100)]
        if nom and abs(float(r["T_C"]) - nom[0]) > 2:
            bad.append(f"Kim T off its set: {r}")
    h = rd("water-pairs", "horstmann2004_sulfolane_water_px.csv")
    eq("Horstmann", len(h), 32)
    xs = [float(r["x1_water"]) for r in h]
    ps = [float(r["P_kPa"]) for r in h]
    if xs != sorted(xs) or ps != sorted(ps):
        bad.append("Horstmann x or P not ascending")
    yu = rd("water-pairs", "yu2000_water_sulfolane_teeg_vle.csv")
    eq("Yu sulfolane", sum(r["table"] == "Table 2" for r in yu), 17)
    eq("Voutsas", len(rd("water-pairs", "voutsas2004_mdea_water_isobaric.csv")), 27)
    eq("Chapoy", len(rd("water-pairs", "chapoy2004_n2_water_aqueous.csv")), 52)
    k95 = rd("water-pairs", "kurihara1995_alcohol_water_isothermal.csv")
    eq("Kurihara 1995 methanol", sum(r["system"].startswith("meth") for r in k95), 52)
    eq("Kurihara 1995 ethanol", sum(r["system"].startswith("eth") for r in k95), 107)
    grp = collections.defaultdict(list)
    for r in k95:
        grp[(r["system"], r["T_K"])].append(r)
    for k, rs in grp.items():   # P1sat = y1 P / (x1 gamma1) constant within a set (modified Raoult, as printed)
        v1, v2 = [], []
        for r in rs:
            P, x, y, a, b = (float(r[c]) for c in ("P_kPa", "x1_alcohol", "y1_alcohol", "gamma1_printed", "gamma2_printed"))
            v1.append(y * P / (x * a)); v2.append((1 - y) * P / ((1 - x) * b))
        m1, m2 = statistics.median(v1), statistics.median(v2)
        for r, a, b in zip(rs, v1, v2):
            if abs(a / m1 - 1) > 0.012 or abs(b / m2 - 1) > 0.012:
                bad.append(f"Kurihara 1995 implied Psat off by >1.2 % {k}: {r['P_kPa']}")
    k93 = rd("water-pairs", "kurihara1993_alcohol_water_isobaric.csv")
    eq("Kurihara 1993", len(k93), 38)
    for s in ("methanol / water", "ethanol / water"):
        t = [float(r["T_K"]) for r in k93 if r["system"] == s]
        if t != sorted(t, reverse=True):
            bad.append(f"Kurihara 1993 {s}: T not descending with x")
    eq("Park", len(rd("water-pairs", "park1997_water_mea_isobaric.csv")), 18)
    eq("Herskowitz", len(rd("water-pairs", "herskowitz1984_teg_water_isopiestic.csv")), 40)
    for r in rd("water-pairs", "herskowitz1984_teg_water_isopiestic.csv"):
        if abs(float(r["a_water"]) / float(r["x_water"]) - float(r["gamma_water"])) > 0.0015:
            bad.append(f"Herskowitz a_w / x_w != gamma_w: {r}")
    eq("Rigby", len(rd("water-pairs", "rigby1968_water_in_gases.csv")), 37)
    w = rd("water-pairs", "wiebe_gaddy_co2_water.csv")
    eq("Wiebe 1939", sum(r["paper"] == "1939" for r in w), 29)
    eq("Wiebe 1940", sum(r["paper"] == "1940" for r in w), 42)
    eq("Wiebe 1941", sum(r["paper"] == "1941" for r in w), 63)
    s3 = rd("water-pairs", "selleck1952_h2s_water_two_phase.csv")
    eq("Selleck T3", len(s3), 67)
    eq("Selleck T3 aqueous values", sum(bool(r["x_H2S_aqueous"]) for r in s3), 55)
    eq("Selleck T2", len(rd("water-pairs", "selleck1952_h2s_water_three_phase_compositions.csv")), 7)
    for r in s3:   # K_H2S = y / x as printed (rounding); K_w = (1 - y) / (1 - x)
        if r["x_H2S_aqueous"] and r["K_H2S_printed"]:
            q = float(r["y_H2S_gas"]) / float(r["x_H2S_aqueous"]) / float(r["K_H2S_printed"])
            if abs(q - 1) > 0.02 and (r['T_F'], r['P_psia']) not in (('100', '390.1'), ('220', '2500')):   # two printed values, see README
                bad.append(f"Selleck K_H2S printed {r['K_H2S_printed']} vs y/x at {r['T_F']} F {r['P_psia']} psia (as printed, not corrected)")
    ng = rd("hydrate", "inhibited", "ng_robinson_1985_methanol.csv")
    eq("Ng and Robinson", len(ng), 117)
    ro = rd("hydrate", "inhibited", "ross_toczylkin_1992_teg.csv")
    eq("Ross and Toczylkin", len(ro), 52)
    eq("Qian row", len(rd("kij", "qian2013_table1_water_row.csv")), 20)
    # D130 additions: Spycher 2003 Appendix A (from the page images) and Schatzberg 1963 (tridecane).
    sp = rd("water-pairs", "spycher2003_appendix_a.csv")
    eq("Spycher Appendix A", len(sp), 281)
    des = collections.Counter(r["designation"].split(" (")[0] for r in sp)
    eq("Spycher out-of-sample (gas side)", des["out-of-sample"], 165)
    eq("Spycher Wiebe 1941 rows (= Wiebe 1941 Table I)", des["not used"], 39)
    for r in sp:
        if r["y_H2O_per_mil"] and not 0 < float(r["y_H2O_per_mil"]) < 1000:
            bad.append(f"Spycher y outside (0, 1000) per mil: {r}")
        if r["x_CO2_pct"] and not 0 < float(r["x_CO2_pct"]) < 100:
            bad.append(f"Spycher x outside (0, 100) %: {r}")
    eq("Schatzberg 1963", len(rd("water-pairs", "schatzberg1963_tridecane_water.csv")), 2)
    return bad


if __name__ == "__main__":
    b = check()
    print("\n".join(b) if b else "all checks pass")
    sys.exit(1 if b else 0)
