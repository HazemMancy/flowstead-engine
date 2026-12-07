"""Build fit_points.csv: every water-pair value (M4-5, D129; Spycher and Schatzberg, D130) as one engine-comparable
point for the M4-7 fits (D130).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Standard library only. Reads the CSVs in this folder; writes `fit_points.csv` with
    pair,kind,T_K,P_Pa,x_w,value,set,role,flag,ref
(`pair` is the database name of the non-water compound; kinds as in `crates/validation/src/water_pairs.rs`).

`role` is the owner's split (D130, rulings of 2026-11-19 on Q1 and Q2):
- `fit`, `oos` (out-of-sample); `lofo` (leave one reference out: each reference against the k fitted to the
  others); `single` (one temperature or one reference: fitted to its own data, ruling 2, consistency test only);
- `report` (shown, never fitted: the aqueous side of hydrocarbon and gas pairs, Q1); `d90_check` (Rigby's methane
  against D90's methane k_ij); `excluded` (SDS-81 values flagged D, or printed without a flag).
Splits:
- SDS-81 water in hydrocarbon (R, T): fit at T <= 373.15 K, out-of-sample above; with no value above, `lofo` when
  there are two references or more, else `single`;
- N2 (Rigby): fit 25 and 50 C, out-of-sample 75 and 100 C;
- H2S (Selleck y): fit 100, 160 and 220 F, out-of-sample 280 and 340 F;
- CO2: fit Wiebe 1941 Table II; out-of-sample the Spycher 2003 Appendix A water-in-CO2 rows of the other
  references (not the three-phase (g) / (l) rows);
- polar pairs: M4-5's designations.

Conversions (stated, not fitted):
- Wiebe and Gaddy cc (STP or NTP) of CO2 per g water: n_CO2 = cc / 22414 cc/mol (ideal-gas molar volume at 0 C,
  1 atm; the papers' own basis is not stated; CO2's real molar volume there is 22263 cc/mol, 0.7 % less);
  x_CO2 = n_CO2 / (n_CO2 + 1 / 18.01528). Report only.
- Wiebe and Gaddy 1941 Table I (g water per litre of expanded gas): y_w = n_w / (n_w + 1 / 22.414); report only.
- Spycher 2003: y_H2O per mil / 1000, x_CO2 % / 100, P bar * 1e5.
- Selleck: T (F) to K, psia to Pa (6894.757); water in the gas = 1 - y_H2S.
- SDS-81 and Schatzberg values are liquid-liquid points (`lle_` kinds): the engine takes them at the larger of the
  printed P and 1.5 times the sum of the pure saturation pressures (a printed P is often the three-phase pressure).
- Pure-component end rows (x = 0 or 1) are left out: they test the pure vapour pressure, not k_ij.
- Herskowitz 1984 (TEG / water activity) is not used: TEG has no constants in the database (D130 open item).
"""

import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ATM = 101325.0
PSI = 6894.757293168
MW_W = 18.01528
NAMES = {
    "2-methylbutane": "Isopentane", "pentane": "N-pentane", "hexane": "N-hexane", "heptane": "N-heptane",
    "octane": "N-octane", "nonane": "N-nonane", "decane": "N-decane", "undecane": "N-undecane",
    "dodecane": "N-dodecane", "tetradecane": "N-tetradecane", "hexadecane": "N-hexadecane",
    "cyclopentane": "Cyclopentane", "methylcyclopentane": "Methylcyclopentane", "cyclohexane": "Cyclohexane",
    "methylcyclohexane": "Methylcyclohexane", "benzene": "Benzene", "toluene": "Toluene",
    "ethylbenzene": "Ethylbenzene", "o-xylene": "o-Xylene", "m-xylene": "m-Xylene", "p-xylene": "p-Xylene",
    "methanol": "Methanol", "ethanol": "Ethanol", "N2": "Nitrogen", "CH4": "Methane", "Ar": "Argon",
}


def read(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sds81_split(sds):
    usable = {}
    for r in sds:
        if r["side"] == "water_in_hc" and r["flag"] in ("R", "T"):
            usable.setdefault(r["compound"], []).append(r)
    split = {}
    for c, rs in usable.items():
        if any(float(r["T_K"]) > 373.15 for r in rs):
            split[c] = "T"
        elif len({r["ref_no"] for r in rs}) >= 2:
            split[c] = "lofo"
        else:
            split[c] = "single"
    return split


def points():
    out = []

    def add(pair, kind, t, p, x_w, value, set_, role, flag="", ref=""):
        out.append([pair, kind, f"{t:.4f}", f"{p:.3f}", f"{x_w:.6f}", f"{value:.8g}", set_, role, flag, ref])

    sds = [r for r in read("sds81_evaluated.csv") if r["x"]]
    split = sds81_split(sds)
    for r in sds:
        p = float(r["P_kPa"]) * 1e3 if r["P_kPa"] else 0.0
        c = r["compound"]
        if r["side"] == "hc_in_water":
            role = "report"
        elif r["flag"] not in ("R", "T"):
            role = "excluded"
        elif split[c] == "T":
            role = "fit" if float(r["T_K"]) <= 373.15 else "oos"
        else:
            role = split[c]
        kind = "lle_solute_in_aq" if r["side"] == "hc_in_water" else "lle_w_in_org"
        add(NAMES[c], kind, float(r["T_K"]), p, 0.0, float(r["x"]), f"sds81_{r['side']}", role,
            r["flag"] or "none", r["ref_no"])
    for r in read("schatzberg1963_tridecane_water.csv"):
        add("N-tridecane", "lle_w_in_org", float(r["T_K"]), 0.0, 0.0, float(r["x"]), "schatzberg1963", "single")
    for r in read("chapoy2004_n2_water_aqueous.csv"):
        add("Nitrogen", "solute_in_aq", float(r["T_K"]), float(r["P_MPa"]) * 1e6, 0.0,
            float(r["x1_N2_exp_x1000"]) / 1e3, "chapoy2004", "report")
    for r in read("rigby1968_water_in_gases.csv"):
        t = float(r["T_C"])
        role = {"N2": "fit" if t <= 50.0 else "oos", "CH4": "d90_check"}.get(r["gas"], "report")
        add(NAMES[r["gas"]], "w_in_org", t + 273.15, float(r["P_atm"]) * ATM, 0.0, float(r["y_water_exptl"]),
            "rigby1968", role)
    for r in read("wiebe_gaddy_co2_water.csv"):
        t, p, v = float(r["T_C"]) + 273.15, float(r["P_atm"]) * ATM, float(r["value"])
        if r["paper"] in ("1939", "1940"):
            n = v / 22414.0
            add("Carbon dioxide", "solute_in_aq", t, p, 0.0, n / (n + 1.0 / MW_W), f"wiebe{r['paper']}", "report")
        elif r["table"] == "Table II":
            add("Carbon dioxide", "ratio_w", t, p, 0.0, v, "wiebe1941_t2", "fit")
        else:
            n = v / MW_W
            add("Carbon dioxide", "w_in_org", t, p, 0.0, n / (n + 1.0 / 22.414), "wiebe1941_t1", "report")
    for r in read("spycher2003_appendix_a.csv"):
        t, p = float(r["T_C"]) + 273.15, float(r["P_bar"]) * 1e5
        if r["designation"].startswith("out-of-sample"):
            add("Carbon dioxide", "w_in_org", t, p, 0.0, float(r["y_H2O_per_mil"]) / 1e3, "spycher2003", "oos",
                ref=r["ref_gas"])
        if r["x_CO2_pct"]:
            add("Carbon dioxide", "solute_in_aq", t, p, 0.0, float(r["x_CO2_pct"]) / 100.0, "spycher2003_x",
                "report", ref=r["ref_liq"])
    for r in read("selleck1952_h2s_water_two_phase.csv"):
        tf = float(r["T_F"])
        t, p = (tf - 32.0) / 1.8 + 273.15, float(r["P_psia"]) * PSI
        if r["y_H2S_gas"]:
            add("Hydrogen sulfide", "w_in_org", t, p, 0.0, 1.0 - float(r["y_H2S_gas"]), "selleck_y",
                "fit" if tf <= 220.0 else "oos", r["flag"] or "none")
        if r["x_H2S_aqueous"]:
            add("Hydrogen sulfide", "solute_in_aq", t, p, 0.0, float(r["x_H2S_aqueous"]), "selleck_x", "report",
                r["flag"] or "none")
    for r in read("kurihara1995_alcohol_water_isothermal.csv"):
        x1 = float(r["x1_alcohol"])
        if x1 in (0.0, 1.0):
            continue
        pair = NAMES[r["system"].split(" /")[0]]
        t, p = float(r["T_K"]), float(r["P_kPa"]) * 1e3
        add(pair, "bubble_p", t, 0.0, 1.0 - x1, p, "kurihara1995", "fit")
        add(pair, "y_w_t", t, 0.0, 1.0 - x1, 1.0 - float(r["y1_alcohol"]), "kurihara1995", "fit")
    for r in read("kurihara1993_alcohol_water_isobaric.csv"):
        x1 = float(r["x1_alcohol"])
        if x1 in (0.0, 1.0):
            continue
        pair = NAMES[r["system"].split(" /")[0]]
        t, p = float(r["T_K"]), float(r["P_kPa"]) * 1e3
        add(pair, "bubble_t", t, p, 1.0 - x1, t, "kurihara1993", "oos")
        add(pair, "y_w_p", t, p, 1.0 - x1, 1.0 - float(r["y1_alcohol"]), "kurihara1993", "oos")
    for r in read("horstmann2004_sulfolane_water_px.csv"):
        xw = float(r["x1_water"])
        if xw in (0.0, 1.0):
            continue
        add("Sulfolane", "bubble_p", float(r["T_K"]), 0.0, xw, float(r["P_kPa"]) * 1e3, "horstmann2004", "fit")
    for r in read("yu2000_water_sulfolane_teeg_vle.csv"):
        if not r["system"].startswith("sulfolane"):
            continue
        xw = float(r["x1_water"])
        if xw in (0.0, 1.0):
            continue
        t, p = float(r["T_K"]), float(r["P_kPa"]) * 1e3
        add("Sulfolane", "bubble_t", t, p, xw, t, "yu2000", "oos")
        add("Sulfolane", "y_w_p", t, p, xw, float(r["y1_water_printed"]), "yu2000", "oos")
    for r in read("kim2008_mea_mdea_water_vle.csv"):
        x1 = float(r["x1_amine"])
        if x1 in (0.0, 1.0):
            continue
        pair = "Monoethanolamine" if r["system"].startswith("MEA") else "Methyl diethanolamine"
        add(pair, "bubble_p", float(r["T_C"]) + 273.15, 0.0, 1.0 - x1, float(r["P_kPa"]) * 1e3, "kim2008", "fit")
    for r in read("park1997_water_mea_isobaric.csv"):
        xw = float(r["x1_water"])
        if xw in (0.0, 1.0):
            continue
        t = float(r["T_K"])
        add("Monoethanolamine", "bubble_t", t, ATM, xw, t, "park1997", "oos")
        add("Monoethanolamine", "y_w_p", t, ATM, xw, float(r["y1_water"]), "park1997", "oos")
    for r in read("voutsas2004_mdea_water_isobaric.csv"):
        x1 = float(r["x1_mdea"])
        if x1 in (0.0, 1.0):
            continue
        t = float(r["T_K"])
        add("Methyl diethanolamine", "bubble_t", t, float(r["P_kPa"]) * 1e3, 1.0 - x1, t, "voutsas2004", "oos")
    return out


def main():
    rows = points()
    with open(os.path.join(HERE, "fit_points.csv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("pair,kind,T_K,P_Pa,x_w,value,set,role,flag,ref\n")
        for r in rows:
            f.write(",".join(r) + "\n")
    print(f"{len(rows)} points")


if __name__ == "__main__":
    main()
