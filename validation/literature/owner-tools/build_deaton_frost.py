# Deaton and Frost, "Gas hydrates and their relation to the operation of natural-gas pipe lines",
# US Bureau of Mines Monograph 8 (1946; US government work). Transcribed from the owner's screenshots (Google Play
# Books), 2026-11-16: Table 2 p. 14-15 (hydrate equilibrium, above 32 F), Table 5 p. 19 (below 32 F),
# Table 1 p. 13 (gas analyses). Accuracy (p. 9-10): bath T within +-0.05 F; decomposition pressure checked within
# 1-2 psi; cell water a few tenths of a degree F below the bath.
# Phases: above 32 F hydrate + liquid water + gas (or liquid hydrocarbon); below 32 F hydrate + ice + gas (Table 5,
# free water drained, p. 18).
import csv

rows = []


def add(system, comp, table, tF, P, note=""):
    rows.append(dict(system=system, composition=comp, source=f"Deaton-Frost 1946 {table}", t_F=tF,
                     T_K=round((tF - 32) / 1.8 + 273.15, 4), P_psia=P, P_kPa=round(P * 6.894757293168, 2),
                     water="liquid" if tF > 32 else "ice", note=note))


# Table 1 p. 13, pure-gas analyses (percent by volume)
PURE = {"carbon dioxide": "CO2 100", "methane": "CO2 0.3, CH4 99.7", "ethane": "CO2 0.0, CH4 0.8, C2H6 97.1, C3H8 2.1",
        "propane": "C2H6 0.2, C3H8 99.8"}
# Table 2 p. 14, pure gases (t F, P psia)
T2 = {"carbon dioxide": [(33.0, 192), (33.0, 192), (34.0, 202), (34.0, 206), (34.0, 206), (36.0, 234), (38.0, 268),
                         (40.0, 301), (40.0, 302), (40.0, 305), (42.0, 352), (42.0, 350), (44.0, 400), (44.0, 404),
                         (46.0, 466), (47.0, 512), (47.7, 538), (49.0, 599), (49.5, 627)],
      "methane": [(33.0, 401), (34.0, 421), (36.0, 470), (37.0, 496), (37.0, 497), (39.0, 553), (43.0, 692),
                  (45.0, 776), (46.0, 828), (47.0, 879), (49.0, 982), (52.0, 1178), (55.0, 1419)],
      "ethane": [(33.0, 74), (33.0, 73), (35.0, 84), (37.0, 96), (40.0, 118), (42.0, 135), (42.0, 135), (43.0, 146),
                 (44.0, 157), (45.0, 169), (45.0, 169), (46.0, 182), (47.0, 195), (48.0, 210), (49.0, 226),
                 (50.0, 245), (52.0, 288), (54.0, 334), (54.0, 335), (56.0, 396)],
      "propane": [(33.0, 26.5), (33.0, 26.5), (35.0, 33.7), (36.0, 39.1), (37.0, 43.6), (39.0, 56.0)]}
for g, v in T2.items():
    for t, p in v:
        add(g, PURE[g], "Table 2", t, p)
# Table 5 p. 19, below (and some above) 32 F
T5 = {"methane": [(12.6, 260), (15.9, 276), (20.0, 302), (23.8, 322), (28.0, 347)],
      "ethane": [(14.7, 45.4), (20.0, 51.8), (25.0, 58.7), (30.0, 66.3)],
      "propane": [(10.5, 14.47), (15.8, 16.72), (21.7, 19.11), (22.0, 19.53), (26.0, 21.58), (30.4, 24.17),
                  (31.5, 24.92), (32.4, 26.28), (32.8, 27.84), (33.1, 27.97), (33.3, 29.72), (36.3, 42.22),
                  (38.8, 58.24)]}
for g, v in T5.items():
    for t, p in v:
        note = ""
        if g == "propane":
            note = "second propane cylinder, not analysed (p. 19)"
        add(g, PURE[g], "Table 5", t, p, note)
# Table 2 p. 15, binary mixtures with methane (heavier component in mixture, percent)
MIX = {("ethane", 1.2): [(35.0, 415), (40.0, 552), (45.0, 738)],
       ("ethane", 2.2): [(35.0, 343), (40.0, 468), (45.0, 640), (49.0, 822), (50.0, 883)],
       ("ethane", 2.9): [(35.0, 313), (40.0, 429), (45.0, 585)],
       ("ethane", 5.0): [(35.0, 267), (35.0, 267), (40.0, 367), (45.0, 500), (50.0, 692)],
       ("ethane", 9.6): [(35.0, 221), (40.0, 304), (45.0, 419), (50.0, 575)],
       ("ethane", 43.6): [(35.0, 137), (40.0, 187), (45.0, 255), (50.0, 353)],
       ("propane", 1.0): [(35.0, 236), (40.0, 326), (40.0, 327), (45.0, 453), (49.8, 632)],
       ("propane", 2.6): [(35.0, 167), (40.0, 231), (45.0, 318), (50.0, 437)],
       ("propane", 4.8): [(35.0, 118), (40.0, 165), (45.0, 230), (50.0, 323)],
       ("propane", 11.7): [(35.0, 80), (40.0, 113), (45.0, 161), (50.0, 226)],
       ("propane", 28.8): [(35.0, 53), (40.0, 78), (45.0, 116), (45.0, 116), (50.0, 167)],
       ("propane", 63.8): [(35.0, 39.5), (40.0, 63.3), (45.0, 99.6)],
       ("isobutane", 1.1): [(35.0, 192), (40.0, 267)],
       ("n-butane", 0.8): [(35.0, 446), (40.0, 591)],
       ("n-butane", 2.5): [(35.0, 314)],
       ("n-butane", 2.6): [(35.0, 297), (40.0, 417), (45.0, 589)]}
for (g, pct), v in MIX.items():
    for t, p in v:
        add(f"methane-{g}", f"{g} {pct} % in methane (Buttonwillow methane)", "Table 2 p. 15", t, p)

with open("deaton_frost_1946.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(len(rows), "rows")
