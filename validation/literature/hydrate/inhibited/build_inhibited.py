"""Inhibited hydrate points: Ng and Robinson 1985 (Tables 1-3, methanol) and Ross and Toczylkin 1992 (Tables I-II,
triethylene glycol). D129 (M4-5).

Both papers are scans; the values below were read from the page images of the owner's copies (outside the repository,
copyrighted) and each set was compared with the OCR text layer (two independent readings; every value agrees).
Run `python build_inhibited.py` to write ng_robinson_1985_methanol.csv and ross_toczylkin_1992_teg.csv. Nothing is
corrected: a printed value that looks odd is listed in the README.

`region_hint` is NOT printed in either paper. It is the transcriber's reading of the break in each T-P curve
(a plateau in T while P rises marks the hydrate / aqueous / hydrate-former-liquid region, LW-H-L); "boundary?" marks the
point at the break. M4-7 or M4-4 must decide the regions from the guests' vapour pressures.
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
V, L, B = "LW-H-V", "LW-H-L", "boundary?"


def region(n, v_until, boundary):
    """The first v_until points V, then the listed boundary indices B, the rest L."""
    return [V if i < v_until else (B if i in boundary else L) for i in range(n)]


# (gas, methanol wt %, table, printed page, [(T/C, P/MPa as printed)], region hints)
NG = [
    ("CH4", "10.0", 1, 148, [(-6.92, "2.14"), (-1.91, "3.41"), (2.72, "5.63"), (7.16, "9.07"), (10.52, "13.32"), (13.25, "18.82")], [V] * 6),
    ("CH4", "20.0", 1, 148, [(-9.81, "2.83"), (-5.64, "4.20"), (-3.07, "5.61"), (0.40, "8.41"), (4.41, "13.30"), (7.02, "18.75")], [V] * 6),
    ("C3H8", "5.00", 1, 148, [(-1.03, "0.234"), (-0.57, "0.259"), (0.13, "0.316"), (1.03, "0.405"), (1.64, "0.468"), (1.87, "0.794"), (1.94, "1.72"), (1.82, "6.34")],
     region(8, 5, {5})),
    ("C3H8", "10.39", 1, 148, [(-4.85, "0.185"), (-3.92, "0.228"), (-2.22, "0.360"), (-2.08, "0.352"), (-1.56, "0.415"), (-1.33, "0.434"), (-1.05, "0.984"), (-1.08, "0.737"), (-1.07, "6.51")],
     region(9, 6, set())),
    ("H2S", "10.0", 1, 148, [(-7.46, "0.068"), (-5.61, "0.084"), (-0.17, "0.148"), (5.75, "0.270"), (12.22, "0.541"), (18.62, "1.08"), (24.32, "1.90"), (24.56, "3.85"), (25.65, "7.23"), (25.92, "10.35"), (26.32, "14.71"), (26.37, "18.16")],
     region(12, 6, {6})),
    ("H2S", "20.0", 1, 148, [(-1.36, "0.221"), (8.00, "0.593"), (17.98, "1.63"), (18.55, "3.09"), (19.42, "7.29"), (20.40, "10.46"), (20.35, "14.57"), (21.12, "18.26")],
     region(8, 2, {2})),
    ("C2H6", "0.0", 2, 149, [(14.85, "3.33"), (14.95, "3.84"), (15.05, "5.00"), (15.20, "6.06"), (15.30, "6.99"), (16.00, "10.39"), (16.55, "13.95"), (17.48, "20.34")],
     [B] + [L] * 7),
    ("C2H6", "10.0", 2, 149, [(-4.87, "0.417"), (-1.05, "0.731"), (2.86, "1.16"), (5.28, "1.63"), (7.25, "2.16"), (8.26, "2.80"), (8.74, "2.82"), (9.05, "2.91"), (8.90, "3.99"), (9.21, "4.22"), (8.85, "5.65"), (8.82, "6.59"), (9.59, "7.30"), (9.77, "10.36"), (10.50, "13.76"), (11.30, "20.20")],
     region(16, 6, {6})),
    ("C2H6", "20.0", 2, 149, [(-9.62, "0.550"), (-8.29, "0.614"), (-5.43, "0.869"), (-4.34, "1.03"), (-1.40, "1.52"), (0.92, "2.06"), (2.54, "2.65"), (3.15, "5.89"), (3.87, "10.03"), (4.69, "15.12"), (5.46, "20.40")],
     region(11, 6, {6})),
    ("CO2", "0.00", 3, 150, [(6.44, "2.74"), (8.95, "4.01"), (9.64, "4.36"), (9.77, "5.03"), (9.77, "5.62"), (9.90, "6.47"), (10.00, "9.01"), (10.40, "11.98"), (10.78, "14.36")],
     region(9, 2, {2})),
    ("CO2", "10.00", 3, 150, [(-3.66, "1.59"), (-3.58, "1.58"), (-1.82, "2.06"), (0.65, "2.89"), (0.63, "2.85"), (1.77, "3.48"), (2.86, "4.60"), (3.60, "7.23"), (4.28, "10.09"), (4.97, "13.98")],
     region(10, 6, {6})),
    ("CO2", "20.02", 3, 150, [(-9.19, "1.59"), (-8.61, "1.83"), (-8.00, "1.98"), (-6.79, "2.21"), (-5.97, "2.53"), (-5.08, "2.74"), (-4.29, "2.94"), (-4.00, "3.34"), (-3.50, "5.50"), (-3.08, "7.68"), (-2.65, "11.27"), (-2.47, "11.40"), (-1.56, "15.89"), (-1.31, "16.09")],
     region(14, 7, {7})),
]
NG_SRC = "Ng and Robinson, Fluid Phase Equilib. 21 (1985) 145-155, doi:10.1016/0378-3812(85)90065-2"
NG_UNC = "T +-0.1 C; P +-2.1 kPa below 1.72 MPa, +-21 kPa above (p. 147); reproducibility of T +-0.05 C"

# Ross and Toczylkin: (gas, TEG wt %, set, table, page, [(T/K, dp range as printed, p/MPa as printed)], region hints)
ROSS = [
    ("CH4", "0.0", "original", "Table I", 489, [(273.6, "2.82-2.72", "2.77"), (274.6, "3.22-3.12", "3.17"), (276.0, "3.62-3.52", "3.57"), (278.0, "4.42-4.32", "4.37"), (282.3, "7.22-7.02", "7.12"), (288.0, "13.22-13.02", "13.12"), (293.0, "25.22-24.92", "25.07")], [V] * 7),
    ("CH4", "0.0", "repeat", "Table I", 489, [(274.4, "3.07-2.97", "3.02"), (281.4, "6.07-5.97", "6.02"), (286.0, "10.12-9.92", "10.02"), (288.2, "13.12-12.92", "13.02"), (291.0, "19.12-18.92", "19.02"), (294.0, "28.22-27.82", "28.02")], [V] * 6),
    ("CH4", "10.0", "", "Table I", 489, [(274.6, "3.22-3.12", "3.17"), (276.0, "3.92-3.82", "3.87"), (278.0, "4.82-4.72", "4.77"), (283.0, "8.12-7.92", "8.02"), (288.0, "14.82-14.62", "14.72"), (293.0, "25.72-25.42", "25.57")], [V] * 6),
    ("CH4", "20.2", "", "Table I", 489, [(275.0, "4.42-4.32", "4.37"), (276.0, "5.02-4.92", "4.97"), (278.0, "6.42-6.22", "6.32"), (283.0, "11.42-11.22", "11.32"), (288.0, "21.72-21.52", "21.62"), (293.0, "40.02-39.72", "39.87")], [V] * 6),
    ("CH4", "40.0", "", "Table I", 489, [(274.5, "7.32-7.22", "7.27"), (276.0, "10.02-9.72", "9.87"), (278.0, "15.52-15.02", "15.27"), (280.5, "23.12-22.92", "23.02"), (283.0, "35.32-35.02", "35.17")], [V] * 5),
    ("C2H6", "0.00", "", "Table II", 490, [(273.9, "0.61-0.58", "0.60"), (278.1, "0.98-0.95", "0.96"), (283.0, "1.76-1.71", "1.74"), (288.0, "5.72-5.62", "5.67"), (290.0, "18.02-17.82", "17.92"), (292.0, "32.52-32.42", "32.52")], [V, V, V, B, L, L]),
    ("C2H6", "10.0", "", "Table II", 490, [(277.0, "1.02-0.99", "1.00"), (282.0, "1.82-1.79", "1.80"), (286.3, "3.82-3.62", "3.72"), (289.0, "23.32-23.02", "23.27")], [V, V, B, L]),
    ("C2H6", "20.0", "", "Table II", 490, [(273.7, "0.80-0.78", "0.79"), (276.5, "1.30-1.28", "1.29"), (278.0, "1.55-1.53", "1.54"), (283.0, "2.64-2.62", "2.63"), (285.5, "9.82-9.62", "9.72"), (288.0, "28.42-28.12", "28.27"), (289.0, "36.42-36.12", "36.27")], [V, V, V, V, L, L, L]),
    ("C2H6", "40.0", "", "Table II", 490, [(275.0, "1.98-1.96", "1.97"), (275.8, "2.31-2.28", "2.30"), (277.9, "3.31-3.28", "3.30"), (281.7, "21.02-20.52", "20.77"), (283.0, "33.62-33.52", "33.57")], [V, V, V, L, L]),
]
ROSS_SRC = "Ross and Toczylkin, J. Chem. Eng. Data 37 (1992) 488-491, doi:10.1021/je00008a026"
ROSS_UNC = "T +-0.1 K; transducer +-20 kPa; the authors state the data are inaccurate by +-0.25 MPa, up to +-0.5 MPa at the highest pressures (p. 490)"


def write(fn, rows):
    with open(os.path.join(HERE, fn), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    rows = []
    for gas, wt, tab, pg, pts, reg in NG:
        for (t, p), r in zip(pts, reg):
            rows.append(dict(gas=gas, methanol_wt_pct=wt, T_C="%.2f" % t, P_MPa=p, region_hint=r, table="Table %d" % tab,
                             printed_page=pg, source=NG_SRC, uncertainty_printed=NG_UNC,
                             designation="primary (class A copy of points also in NIST SRD 156 and Sloan and Koh 2008)"))
    write("ng_robinson_1985_methanol.csv", rows)
    n1 = len(rows)
    rows = []
    for gas, wt, st, tab, pg, pts, reg in ROSS:
        for (t, dp, p), r in zip(pts, reg):
            rows.append(dict(gas=gas, teg_wt_pct=wt, set=st, T_K="%.1f" % t, dp_range_MPa_printed=dp, P_MPa_printed=p,
                             region_hint=r, table=tab, printed_page=pg, source=ROSS_SRC, uncertainty_printed=ROSS_UNC,
                             designation="primary (class A copy of points also in NIST SRD 156)"))
    write("ross_toczylkin_1992_teg.csv", rows)
    print("Ng and Robinson rows", n1, "Ross and Toczylkin rows", len(rows))


if __name__ == "__main__":
    main()
