#!/usr/bin/env python3
"""Deaton and Frost 1946 (US Bureau of Mines Monograph 8; US government work): the natural gases A to L.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Transcribed by [Opus] (D123 step 2) from the owner's screenshots, stored unedited in `raw/` (SHA-256 in README.md):
- Table 1 p. 13, "Analyses of Gases Used in Obtaining Curves of Figures 1 and 2, in percent by Volume" (natural cases
  A to L; the page is printed rotated);
- Table 2 p. 14, "Gas-Hydrate Equilibrium Data for Curves Shown in Figures 2, 4, 6, 7 and 8" (t in F, P in psia;
  natural gases A to L, hydrate + liquid water + gas, all above 32 F).
The pure-gas columns of both pages agree with the stored `deaton_frost_1946.csv` (owner's transcription).
Every value as printed: the analyses of G and I sum to 100.1 and 99.9 as printed. Gas L's reading is the owner's
ruling (D124, below). Spot-checked by the owner (5 random rows, 2026-11-18).
Output: `deaton_frost_1946_natural_gases.csv`, the layout of `deaton_frost_1946.csv`.

Run from the repository root: python3 -I validation/literature/hydrate/build_df_natural_gases.py
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "deaton_frost_1946_natural_gases.csv")

# Table 1 p. 13: CO2, H2S, N2, CH4, C2H6, C3H8, "butane and heavier" (percent by volume; blank = 0), Btu (cal.) total.
KEYS = ("CO2", "H2S", "N2", "CH4", "C2H6", "C3H8", "C4+")
T1 = {
    "A": ((0.2, 0, 7.7, 65.4, 12.7, 10.3, 3.7), 1283),
    "B": ((0.2, 0, 1.1, 87.9, 4.4, 4.9, 1.5), 1147),
    "C": ((0.2, 0, 9.4, 78.4, 6.0, 3.6, 2.4), 1077),
    "D": ((0.3, 0, 9.5, 79.4, 5.8, 3.6, 1.4), 1049),
    "E": ((3.25, 0.25, 1.1, 87.8, 4.0, 2.1, 1.5), 1067),
    "F": ((0.4, 0, 0.3, 91.0, 3.2, 2.0, 3.1), 1138),
    "G": ((0.0, 0, 1.0, 90.8, 3.0, 2.1, 3.2), 1135),
    "H": ((0.2, 0, 14.3, 75.2, 5.9, 3.3, 1.1), 990),
    "I": ((0.0, 0, 3.4, 88.5, 4.3, 2.0, 1.7), 1086),
    "J": ((0.9, 0, 1.2, 90.6, 3.8, 1.5, 2.0), 1095),
    "K": ((0.8, 0, 25.0, 67.4, 3.7, 1.9, 1.2), 839),
    # L: four values below CO2 (.2, 96.5, .9, 1.8). Owner's ruling (D124): N2 0.2, CH4 96.5, C2H6 0.9, butane and
    # heavier 1.8, no propane. The printed Btu total decides it: the propane reading gives 1036 against 1056 (-20);
    # butane and heavier at about 38 Btu per %, as gases B, J and K imply, gives 1059 (+3); the other gases fit within
    # about 5. The column alignment suggests the propane reading (`L_ALT`), so L stays report-only, both run.
    "L": ((0.6, 0, 0.2, 96.5, 0.9, 0, 1.8), 1056),
}
# Gas L as the column alignment reads (propane 1.8, no butane and heavier): report-only, beside L (D124).
L_ALT = (0.6, 0, 0.2, 96.5, 0.9, 1.8, 0)
# Table 2 p. 14: (t F, P psia), in the printed order.
T2 = {
    "A": [(35.0, 91), (44.9, 183), (50.0, 262), (55.0, 373), (60.0, 521), (62.4, 623), (65.0, 778), (66.9, 914),
          (69.5, 1238)],
    "B": [(33.0, 87), (36.0, 107), (40.0, 144), (45.0, 194), (49.0, 258), (51.0, 303), (52.0, 326), (55.0, 387),
          (56.0, 415)],
    "C": [(33.0, 105), (35.0, 117), (37.0, 131), (38.0, 141), (40.0, 170), (41.0, 180), (44.0, 212), (50.0, 321)],
    "D": [(33.0, 109), (35.0, 128), (38.0, 158), (42.0, 203), (45.0, 243), (48.0, 304)],
    "E": [(36.0, 137), (44.9, 249), (55.0, 501), (61.0, 762)],
    "F": [(33.0, 111), (40.0, 180), (45.0, 251), (45.0, 251), (55.0, 502), (60.0, 712), (60.0, 710), (66.0, 1255),
          (67.2, 1362)],
    "G": [(33.0, 110), (40.0, 179), (45.0, 250), (55.0, 503), (60.0, 730), (60.0, 730), (65.0, 1121)],
    "H": [(33.9, 110), (36.0, 137), (40.0, 182), (45.0, 255), (48.0, 309)],
    "I": [(33.0, 115), (35.9, 141), (40.0, 190), (45.0, 263)],
    "J": [(33.0, 128), (34.0, 138), (35.0, 148), (35.0, 149), (37.0, 170), (40.0, 209), (40.0, 211), (45.0, 294),
          (45.0, 289), (45.0, 291), (50.0, 412), (54.0, 546), (55.0, 585), (55.0, 584), (55.0, 588), (56.0, 633),
          (57.0, 678), (57.0, 679), (58.0, 735), (59.0, 788), (60.0, 843), (62.0, 1013), (64.0, 1216)],
    "K": [(34.0, 155), (36.0, 177), (40.0, 233), (45.0, 326), (50.0, 459), (55.1, 666)],
    "L": [(33.0, 183), (35.0, 207), (35.0, 206), (40.0, 294), (45.0, 414), (50.0, 587), (58.2, 1077), (62.0, 1498),
          (62.0, 1514)],
}


def main():
    rows = []
    for gas, pts in T2.items():
        analysis, btu = T1[gas]
        comp = ", ".join(f"{k} {v:g}" for k, v in zip(KEYS, analysis) if v)
        note = f"Btu (cal.) {btu}; analysis sums to {sum(analysis):.2f} as printed"
        if gas == "L":
            note += ("; L read as butane and heavier 1.8, no propane (owner's ruling D124, by the Btu total); the "
                     "alignment reading (C3H8 1.8, no C4+) is run beside it; report-only")
        for t, p in pts:
            rows.append(dict(system=f"natural gas {gas}", composition=comp,
                             source="Deaton-Frost 1946 Table 1 p. 13, Table 2 p. 14", t_F=t,
                             T_K=round((t - 32) / 1.8 + 273.15, 4), P_psia=p, P_kPa=round(p * 6.894757293168, 2),
                             water="liquid" if t > 32 else "ice", note=note))
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows")


if __name__ == "__main__":
    main()
