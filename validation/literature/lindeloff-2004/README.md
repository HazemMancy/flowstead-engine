# Lindeloff, Pedersen, Ronningsen and Milter 2004 [L04]

J. Can. Pet. Technol. 43(9), 47-53. Read from page images of the owner's copy; values only, never the paper's text.

- `lindeloff-2004-table-1.csv`: Table 1, p. 49. Mole %, C7+ molar mass and density.
- `lindeloff-2004-table-2.csv`: Table 2, p. 50. 129 measured viscosities of the eight oils.

## Equations (pp. 49, 50), and as Pedersen, Christensen and Shaikh 2024 [PCS24] print them (pp. 284, 285)

| | [L04] | [PCS24] (the form built, D162) |
|---|---|---|
| log10 eta, cP, 1 atm | Eq. 15: -0.07995 - 0.01101 M - 371.8/T + 6.215 M/T | Eq. 10.33: the same; it prints 0.1101, a misprint (its text below says 0.01101) |
| above 564.49 K | - | sign before 0.01101 changed to +: a jump, not built |
| M, Mw/Mn <= 1.5 | Eq. 16: Mn | Eq. 10.34: Mn (1.5 / V3)^V4 |
| M, Mw/Mn > 1.5 | Eq. 17: Mn (Mw / (1.5 Mn))^0.5 | Eq. 10.35: Mn (Mw / (V3 Mn))^V4 |
| V3, V4 | - | Eq. 10.36: 0.2252 T/Mn + 0.9738; 0.5354 V3 - 0.1170 |
| pressure | Eq. 18: (1/eta) d eta/dP = 0.008 per atm | Eq. 10.37: exp(0.00384 (P^0.8226 - 1) / 0.8226), P in atm |
| 65 K < T0 < 75 K | "average" | "weighted average"; no weight printed |

## The paper's own predicted curves (Figs. 3 to 16, read by eye; at the highest measured pressure of each)

| oil, deg C | predicted, mPa s |
|---|---|
| 1, 55 | 9.0 |
| 2, 77 | 10.5 |
| 3, 72 | 8.2 |
| 4, 41 / 93 / 149 | 46 / 11.8 / 4.05 |
| 5, 38 / 49 / 60 | 6100 / 2900 / 1450 |
| 6, 38 / 49 / 60 | 1950 / 1000 / 530 |
| 7, 49 | 960 |
| 8, 77 | 20 |

They follow Eq. 18 as eta [1 + 0.008 (P - 1)], not as an exponential: oil 5 rises 1.44 to 1.45 times from 55.2 to 137.9 bar
(linear 1.46, exponential 1.92). One M per oil fits the three temperatures of oils 4 (268 to 269), 5 (528 to 529)
and 6 (484 to 485), so the equations are confirmed; the M are not reproduced, because the characterisation used
(SPE 88364) is not available. [PCS24] Figs. 10.8 to 10.12 are the same curves again, so it prints no check of its own
Eqs. 10.34 to 10.37.
