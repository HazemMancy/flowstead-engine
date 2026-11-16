# Independent low-temperature test of the water/hydrocarbon k_ij (fitted on 37.8-238 C data only).
# Data transcribed from page images (owner's PDFs; cited, not stored):
#   Chapoy, Coquelet, Richon, Fluid Phase Equilib. 214 (2003) 101, Table 4 p. 111: water mole fraction in the gas of
#     methane/water, VLE rows only (rows marked "hydrate-vapor equilibrium" excluded).
#   Mohammadi, Chapoy, Richon, Tohidi, Ind. Eng. Chem. Res. 43 (2004) 7148, Tables 8 and 9 p. 7157: water content
#     (mole fraction x 1000) of methane and ethane; the paper's model value and AD% are kept to check the transcription.
import csv, math
import numpy as np
from fit_kij import setup, solve, SW_KNA, kaq_sw

rows = []
ch = {283.08: [(1.006, 1.24e-3), (6.030, 1.08e-4)],
      288.11: [(1.044, 1.78e-3), (6.023, 2.08e-4), (10.030, 8.76e-5)],
      293.11: [(0.992, 2.36e-3), (5.770, 3.20e-4), (9.520, 1.59e-4), (17.680, 7.99e-5)],
      298.11: [(1.010, 3.30e-3), (6.390, 4.84e-4), (10.070, 3.07e-4), (17.520, 1.78e-4), (25.150, 1.32e-4), (34.420, 7.79e-5)],
      303.11: [(1.100, 4.44e-3), (6.060, 7.71e-4), (9.840, 4.78e-4), (17.500, 2.90e-4), (25.060, 1.96e-4), (34.560, 1.51e-4)],
      308.11: [(1.100, 5.82e-3), (5.990, 1.02e-3), (9.840, 6.80e-4), (17.490, 4.24e-4), (25.090, 3.34e-4), (34.580, 2.80e-4)],
      313.12: [(1.100, 7.46e-3), (6.056, 1.52e-3), (9.980, 9.72e-4), (17.470, 5.88e-4), (25.170, 4.84e-4), (34.610, 4.24e-4)],
      318.12: [(1.003, 9.89e-3), (6.0170, 2.18e-3), (10.010, 1.28e-3), (17.500, 7.91e-4), (25.120, 6.44e-4), (34.610, 5.60e-4)]}
for T, v in ch.items():
    for P, y in v:
        note = "suspect: 41 % below the 25.15 MPa point; may be near hydrate conditions" if (T == 298.11 and P == 34.420) else ""
        rows.append(dict(system="methane", source="Chapoy 2003 Table 4", T_K=T, P_MPa=P, y_water=y, note=note))
# Mohammadi 2004 Table 8 (methane) and Table 9 (ethane): (P MPa, T K, exptl x1e3, paper model x1e3, AD% this model)
mo8 = [(1.147, 282.98, 1.143, 1.114, 2.54), (1.005, 283.08, 1.240, 1.272, 2.58), (1.003, 283.15, 1.260, 1.280, 1.59),
       (1.000, 288.11, 1.780, 1.775, 0.28), (1.005, 288.15, 1.770, 1.771, 0.06), (2.051, 293.01, 1.170, 1.230, 5.13),
       (0.992, 293.01, 2.410, 2.434, 1.00), (0.510, 293.01, 4.640, 4.642, 0.04), (0.990, 293.11, 2.400, 2.454, 2.25),
       (0.563, 297.97, 5.690, 5.694, 0.07), (1.697, 298.00, 1.959, 1.979, 1.02), (0.608, 298.01, 5.193, 5.295, 1.96),
       (2.846, 298.01, 1.218, 1.236, 1.48), (1.010, 298.11, 3.270, 3.258, 0.37), (1.030, 303.11, 4.400, 4.278, 2.77),
       (0.990, 308.11, 5.820, 5.883, 1.08), (1.090, 313.12, 7.340, 7.032, 4.20)]
mo9 = [(0.506, 282.93, 2.442, 2.412, 1.23), (1.859, 288.11, 1.031, 0.933, 9.51), (1.049, 292.95, 2.204, 2.236, 1.45),
       (2.990, 293.10, 0.832, 0.7839, 5.78), (1.926, 293.10, 1.305, 1.2352, 5.35)]
bad = []
for sysname, tab, tname in (("methane", mo8, "Table 8"), ("ethane", mo9, "Table 9")):
    for P, T, ye, ym, ad in tab:
        if abs(100 * abs(ye - ym) / ye - ad) > 0.06:
            bad.append((sysname, P, T, ye, ym, ad, round(100 * abs(ye - ym) / ye, 2)))
        rows.append(dict(system=sysname, source=f"Mohammadi 2004 {tname}", T_K=T, P_MPa=P, y_water=ye * 1e-3, note=""))
print("transcription check, Mohammadi AD% column (|exptl - model|/exptl): rows off by > 0.06 point:", bad or "none")
with open("lowT_data.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

K_FIT = {"methane": 0.4977, "ethane": 0.4888}   # owner-session refit on 37.8-238 C data (WATER-KIJ-NOTES.md)
for sysname in ("methane", "ethane"):
    for src in sorted({r["source"] for r in rows if r["system"] == sysname}):
        sel = [r for r in rows if r["system"] == sysname and r["source"] == src]
        out = {}
        for label, kind, khc, kaq in (("engine alpha + refit k", "engine", K_FIT[sysname], None),
                                      ("engine alpha + SW92 k", "engine", SW_KNA[sysname], None),
                                      ("SW92 method", "sw92", SW_KNA[sysname], "sw")):
            S = setup(sysname, kind)
            d = []
            for r in sel:
                T, P = r["T_K"], r["P_MPa"] * 1e6
                ka = (lambda t: kaq_sw(sysname, t)) if kaq == "sw" else (lambda t: khc)
                y = solve(T, P, S, khc, ka(T))
                d.append(None if y is None else 100 * (y / r["y_water"] - 1))
            out[label] = d
        print(f"\n{sysname}, {src} ({len(sel)} points, {min(r['T_K'] for r in sel)}-{max(r['T_K'] for r in sel)} K):")
        for label, d in out.items():
            ok = [x for x in d if x is not None]
            print(f"   {label:24s}: solved {len(ok)}/{len(d)}, AAD {np.mean(np.abs(ok)):5.2f} %, bias {np.mean(ok):+6.2f} %, "
                  f"worst {max(ok, key=abs):+6.1f} %")
        if src.startswith("Chapoy"):
            print("   refit k, by T (K: mean %):", "; ".join(
                f"{T} {np.mean([x for r, x in zip(sel, out['engine alpha + refit k']) if r['T_K'] == T]):+.1f}"
                for T in sorted({r['T_K'] for r in sel})))
            print("   refit k, by P band (MPa: mean %):", "; ".join(
                f"{lo}-{hi} {np.mean([x for r, x in zip(sel, out['engine alpha + refit k']) if lo <= r['P_MPa'] < hi]):+.1f}"
                for lo, hi in ((0, 2), (5, 7), (9, 11), (17, 18), (25, 26), (34, 35))))
