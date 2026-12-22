# Ronningsen 1993 [R93]

Energy & Fuels 7(5), 565-573. Read from page images of the owner's copy; values only.

- `ronningsen-1993-table-1.csv`: Table I, p. 567, 35 North Sea oils (molar mass by freezing point depression, a number
  average). Empty: "nm". Two entries do not fit the paper itself and are kept as printed:
  - oil 35, MW 198: Figs. 1 and 3 plot it at about 268, and Eq. 13 at 198 misses by -74 % where the text states -36 % at
    most (268 gives +9 % at 40 C);
  - oil 20, 70 C: 1.14, above its 60 C value 0.90.
- `ronningsen-1993-table-6.csv`: Table VI, p. 571, oils 36 to 38, outside the fit; `newtonian` from its footnote c.
- Eq. 13, log10 mu = k1 + k2 MW + k3/T + k4 MW/T, mPa s and K; Table V, p. 570: k1 -0.07995, k2 -0.01101, k3 -371.8,
  k4 6.215. Fitted to 40-80 C, MW 117-311.
- Table VI's "calcd eq 13" column does not follow from these constants: they give 2.85 for the printed 3.10 (oil 36, 80 C),
  7.28 for 8.76 (40 C) and differ by -20 to +1.6 % overall. The molar mass that would reproduce it changes with temperature
  (oil 36: 246 at 80 C, 251 at 30 C), so no reading of the MW repairs it. Table V's own statistics are reproduced
  (average deviation 11.3 % against 11.39, largest -36.1 % against -36.2).
