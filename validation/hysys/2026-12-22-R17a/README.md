# HYSYS R17a (run 2026-12-22): Hondo Monterey crude through the Oil Manager, Peng-Robinson

Aspen HYSYS V15, run by the M5 coordinator through COM on the owner's local installation (owner's approval).
**Report-only: test reference (docs/DECISIONS.md D25), never a data source (D110); nothing is fitted to it.** Request:
docs/HYSYS_REQUESTS.md R17a. Crude: Riazi (2005) Table 4.3 (V069), TBP on liquid volume, SG 0.9377, no light ends, ten cuts of equal
width in temperature. The `.hsc` file is not committed.

- `raw/r17a_hondo.json`: HYSYS's readout as received (cuts, curves, k_ij, three PT flashes, 35 saturation points, envelope utility).
- `engine-vs-hysys.txt`: the engine's side, 2026-12-23, on main 38d1aae, which has D164 (density) and D165 (critical constants).
  Before them this comparison found the liquid density 17 % low and a false second liquid at 300 K; both were faults of the engine.

HYSYS's "Peng-Robinson" uses the 1978 m(omega) (R17b), so the engine is compared as **PR78**; PR76 is given where it differs. Differences
are engine - HYSYS.

## The equation of state, on HYSYS's own constants and k_ij

28 saturation temperatures (17 dew, 11 bubble, 0.05 to 5 MPa) agree within 0.041 K. The critical point agrees to 0.001 K and 0.001 kPa
(946.295 K, 5097.33 kPa), the cricondenbar to 0.01 kPa (5469.33 kPa), the cricondentherm to 0.2 K (HYSYS's utility 1013.19 K, the engine 1013.00 K).
At 5 MPa the engine also finds a dew point, 952.93 K, where HYSYS gives none. The engine's own k_ij from HYSYS's Vc are HYSYS's to within
1.0e-07. The vapour fraction at 650 K, 200 kPa is 0.64916 against 0.64916. With PR76 the dew points are 9.7 to 19.7 K low.

## The ten cuts

The engine cuts the curve by its own route: monotone working curve, one Watson K for all cuts, M by Riazi Eq. 2.51, constants by D165.

| cut | vol %, engine / HYSYS | Tb, K | SG | M | Tc, K | Pc, kPa | omega |
|---|---|---|---|---|---|---|---|
| 1 | 7.56 / 7.11 | 332.8 / 334.7 | 0.7321 / 0.7331 | 81.5 / 76.6 | 516.3 / 515.5 | 3744 / 3393 | 0.209 / 0.207 |
| 2 | 8.02 / 8.48 | 413.5 / 414.2 | 0.7870 / 0.7864 | 120.9 / 115.0 | 606.1 / 606.8 | 2851 / 2843 | 0.329 / 0.331 |
| 3 | 9.84 / 9.81 | 493.2 / 493.1 | 0.8346 / 0.8332 | 169.9 / 162.6 | 689.3 / 689.0 | 2274 / 2270 | 0.462 / 0.461 |
| 4 | 10.25 / 10.22 | 571.4 / 571.3 | 0.8766 / 0.8761 | 230.7 / 226.2 | 766.3 / 766.3 | 1864 / 1868 | 0.609 / 0.606 |
| 5 | 8.99 / 9.79 | 650.4 / 650.4 | 0.9153 / 0.9153 | 308.4 / 302.0 | 840.5 / 841.0 | 1554 / 1561 | 0.777 / 0.773 |
| 6 | 8.62 / 8.74 | 730.9 / 728.6 | 0.9516 / 0.9507 | 409.7 / 390.3 | 913.9 / 912.3 | 1312 / 1324 | 0.966 / 0.954 |
| 7 | 9.61 / 8.67 | 811.6 / 812.1 | 0.9854 / 0.9859 | 540.4 / 489.8 | 986.2 / 987.3 | 1119 / 1125 | 1.165 / 1.159 |
| 8 | 11.50 / 12.03 | 890.8 / 892.3 | 1.0165 / 1.0192 | 705.9 / 603.0 | 1056.7 / 1059.6 | 961 / 973 | 1.361 / 1.353 |
| 9 | 12.82 / 13.67 | 969.8 / 968.9 | 1.0457 / 1.0482 | 918.9 / 713.8 | 1127.3 / 1128.4 | 825 / 843 | 1.540 / 1.525 |
| 10 | 12.81 / 11.47 | 1048.5 / 1046.1 | 1.0732 / 1.0763 | 1193.9 / 822.2 | 1198.5 / 1197.8 | 704 / 725 | 1.676 / 1.676 |

Tc agrees within 0.3 %, Pc within 3 % from the second cut on (10 % high in the first, where HYSYS's constants for light cuts are not Twu's), omega
within 0.015. That is D165's default, chosen on measured data (D165).

**Molar mass** is the largest difference left, and it moves the dew points (below): the engine's rises to 1194 in the last cut, HYSYS's to 822; bulk
298.4 against 276.0. HYSYS's method is not named in the readout. The engine's Riazi Eq. 2.51 (the API form) stays, by 99 measured cuts, 356 to
922 K, M 95 to 1018 (data of Sturm and Shay 2000, Smith 2007 and Fang et al. 2003, reprinted in Sanchez 2015, PhD thesis, University of Calgary, Tables
6.4-6.8, pp. 120-123; read from page images; aggregates only). Bias / RMS of M in %:

| cuts | n | Riazi Eq. 2.51 (engine) | Kesler-Lee | Twu |
|---|---|---|---|---|
| all | 99 | -2.7 / 6.9 | -1.7 / 8.3 | -9.1 / 11.8 |
| M 300-500 | 13 | -2.9 / 10.0 | -3.4 / 9.8 | -14.3 / 17.1 |
| M 500-700 | 7 | -4.0 / 8.3 | -13.1 / 14.6 | -16.7 / 19.6 |
| M above 700 | 4 | -3.9 / 9.6 | -20.5 / 21.3 | -10.0 / 10.8 |
| Tb above 850 K | 6 | -2.6 / 7.9 | -18.7 / 19.5 | -11.7 / 12.5 |

- HYSYS's M is 15 % below the engine's at 891 K and 22 % below at 969 K, so it is probably low at 891 K. **Above 922 K nothing is measured**: there
  neither is confirmed.
- **Caution:** the three Sturm and Shay oils carry the same boiling points, round in degrees F (700, 800, ... 1200). They look like nominal cut
  temperatures, not measured means. If they were the ends of 100 F wide cuts, the means would be 28 K off, and the engine's bias above 850 K
  -12 % (upper ends) or +8 % (lower ends). Kesler-Lee would be low either way (-24, -13 %).

## The fluid on the engine's own cuts

| property | engine | HYSYS | difference |
|---|---|---|---|
| liquid at 300 K, 101.325 kPa: phases | one liquid | one liquid | |
| density, kg/m3 | 928.1 | 928.5 | -0.05 % |
| liquid at 350 K, 200 kPa: phases | one liquid | one liquid | |
| density, kg/m3 | 889.3 | 893.5 | -0.5 % |
| 650 K, 200 kPa: vapour fraction, mole | 0.6774 | 0.6492 | +0.028 |
| liquid density | 741.0 | 763.4 | -2.9 % |
| vapour density | 5.893 | 5.658 | +4.2 % |
| vapour molar mass | 154.0 | 147.8 | +4.2 % |
| critical point | 927.1 K, 5.258 MPa | 946.3 K, 5.097 MPa | -19.2 K, +0.161 MPa |
| cricondenbar | 5.538 MPa | 5.469 MPa | +0.069 MPa |
| cricondentherm | 1001.0 K | 1013.2 K | -12.2 K |

| vapour fraction | P, MPa | HYSYS, K | engine - HYSYS, K |
|---|---|---|---|
| 0 | 0.05 | 356.06 | -4.41 |
| 0 | 0.101325 | 385.97 | -5.05 |
| 0 | 0.5 | 479.75 | -6.89 |
| 0 | 1 | 538.52 | -7.80 |
| 0 | 1.5 | 581.22 | -8.33 |
| 0 | 2 | 616.85 | -8.71 |
| 0 | 3 | 678.57 | -9.39 |
| 0 | 4 | 737.41 | -10.47 |
| 0 | 5 | 808.15 | -13.79 |
| 1 | 0.05 | 861.10 | -6.13 |
| 1 | 0.101325 | 889.75 | -6.89 |
| 1 | 0.5 | 961.35 | -9.24 |
| 1 | 1 | 991.43 | -10.55 |
| 1 | 1.5 | 1005.45 | -11.34 |
| 1 | 2 | 1011.71 | -11.82 |
| 1 | 3 | 1010.04 | -12.10 |
| 1 | 4 | 992.91 | -11.38 |
| 1 | 4.5 | 977.26 | -10.39 |

Dew points are 6 to 12 K low, bubble points 4 to 14 K low. Swapping inputs one at a time (K, engine - HYSYS):

| fluid in the engine | bubble 0.101 / 1 / 3 MPa | dew 0.101 / 1 / 3 MPa |
|---|---|---|
| engine's constants and moles | -5.1 / -7.8 / -9.4 | -6.9 / -10.6 / -12.1 |
| engine's constants, HYSYS's moles | -2.7 / -3.3 / -2.4 | +1.5 / +1.4 / +0.8 |
| HYSYS's constants, engine's moles | -2.2 / -4.2 / -6.4 | -8.4 / -12.0 / -13.0 |
| engine's constants and volumes, HYSYS's M | -5.1 / -7.2 / -7.7 | +4.4 / +4.7 / +4.4 |

The dew points follow the moles, that is the engine's higher M of the heavy cuts. The bubble points are split about evenly between the
constants (the first cut's Pc) and the moles (the first cut's volume), not M.

**On HYSYS's constants** the engine's density is 928.3 and 890.4 kg/m3 (-0.02 %, -0.35 %), and 743.6 (-2.6 %) for the liquid at 650 K. No
measured density of this crude above 60 F is in hand.

## Curves

HYSYS's TBP after its cutting against the engine's (`petroleumProperties`) on the engine's cuts, on HYSYS's own 40 default cuts, and HYSYS's:

| liquid volume % | engine cuts, K | HYSYS's 40 cuts in the engine, K | HYSYS, K |
|---|---|---|---|
| 5 | 346.0 | 350.5 | 350.5 |
| 10 | 398.6 | 401.4 | 401.4 |
| 20 | 489.8 | 489.0 | 489.0 |
| 30 | 566.8 | 567.3 | 567.3 |
| 40 | 648.4 | 646.2 | 646.2 |
| 50 | 740.6 | 730.5 | 730.6 |
| 60 | 827.9 | 826.2 | 826.0 |
| 70 | 900.8 | 899.8 | 899.7 |
| 80 | 964.9 | 959.4 | 959.2 |
| 90 | 1026.8 | 1017.9 | 1018.7 |
| 95 | 1057.0 | 1051.5 | 1051.7 |

**D86.** HYSYS gives a D86 for the whole crude (50 % at 667 K, 90 % at 749 K). The engine refuses it: Daubert's conversion is stated for D86
temperatures to 315 C (Riazi 2005, Table 3.7), and the refusal stays. A crude cannot be distilled at 1 atm that far; no measurement backs the numbers.

## Viscosity

With D166 (main 25c4bce, 2026-12-23), PR78, the engine's own ten cuts, mPa s:

| method of the engine | 288.71 K (60 F) | 300 K | 350 K | 650 K |
|---|---|---|---|---|
| default (`pedersenCs`) | refused | refused | refused | 2.68, corresponding states |
| `pedersenCsPedersen2024` | 412 | 224 | 24.6 | 2.68, corresponding states |
| `pedersenCsTwu1985` (cut by cut, D166) | 363 | 182 | 18.6 | 0.590 |
| `pedersenCsLindeloff2004` | 141 | 84.3 | 13.1 | 2.68, corresponding states |
| `lbc` | 0.250 | 0.236 | 0.187 | 0.0601 |
| **HYSYS** (its method is not named in the readout) | not run | 44.2 | 11.3 | 0.971 |
| **measured** ([R05] Table 4.3) | **969** | | | |

- **Which method, and why.** Hondo's API is 19.4, just below the limit of 20 from which D166's cut-by-cut method is the default. At 300 and 350 K the methane reference
  temperature (36.4 and 43.4 K) is also below 61.37 K, where corresponding states has no base equation. At 650 K it is 62.6 K, so the default gives plain
  corresponding states. By name, the 2004 and 2024 forms give the same value there, because their heavy-oil equation ends at 564.49 K.
- **What the refusal means.** Not that nothing can be calculated: no method in hand is reliable for an oil this heavy. On 16 measured crudes below API 20 none was
  within a factor of 2 on more than 31 % of them (D162, D166). The refusal says so and lists the three methods to ask for by name, each with a warning.
- **Against the measurement** at 60 F the three heavy-oil methods are 2.3 (2024), 2.7 (Twu 1985) and 6.9 (2004) times too low.
- **HYSYS** is 2 to 5 times lower than them at 300 K. Their values fall by 40 to 50 % between 60 F and 300 K; if the crude's does too, it is several hundred mPa s
  at 300 K, and HYSYS's 44.2 is about ten times too low. There is no measurement at 300, 350 or 650 K.
- LBC is not made for such liquids: some 4000 times too low at 60 F. It is never the default for them.
