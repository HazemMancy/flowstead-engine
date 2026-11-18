# HYSYS R12 and R13 readouts (owner, Aspen HYSYS V15 via Aspen Simulation Workbook, 2026-11-16)

Test references only (D25). R12-R13-readout.csv is the data sheet of the owner's workbook, unchanged (153 rows,
full double precision). The workbook also holds an "ASWXL.Storage" sheet (an Aspen Simulation Workbook binary
blob); it is not included and must not be committed. Workbook SHA-256 735a13b7...6431; CSV SHA-256 bcfe883c...142d.
Settings as R11: Peng-Robinson, HYSYS's own water and k_ij. Owner-session checks below (r12_check.py).

## R12, pure water at 20,000 kPa

| T, C | HYSYS H, kJ/kgmole | engine expected (HYSYS_REQUESTS R12) | HYSYS - engine |
|---|---|---|---|
| 267.00 | -265845.42 | -265621.10 | -224.32 |
| 272.00 | -265351.89 | -265073.23 | -278.66 |
| 277.00 | -264850.60 | -264509.93 | -340.67 |
| 277.10 | -264840.49 | -264925.37 | +84.88 |
| 282.00 | -264800.25 | -264316.21 | -484.04 |
| 287.00 | -264250.53 | -263669.76 | -580.77 |
PH at -264717.36 kJ/kgmole: HYSYS T = 282.7603005 C, vapour fraction 0.

Findings:
1. No jump between 277.00 and 277.10 C (HYSYS rises 10.11, a normal 0.1 K step). The jump is between 277.10 and
   282.00 C (rise only 40.24 over 4.9 K, about 470 below a normal rise). With the batch-1 saturation evidence (liquid
   entropy falls between 275 and 280 C), HYSYS's switch is between 277.10 and 280.00 C, not at 0.85 Tc (277.054 C
   with Tc 647.29901 K). Not located more closely: needs R12b.
2. Which alpha HYSYS uses (slopes dH/dT in kJ/kgmole/K; PR residual enthalpy with HYSYS Tc, Pc, omega; ideal-gas
   Cp from IAPWS-95's ideal part as a stand-in for HYSYS's polynomial, so about 0.1 of offset is expected):
   - 267-272 C: HYSYS 98.71; PR1980 A,B 98.58; general m(omega) 103.67; engine expected 109.57.
   - 272-277 C: HYSYS 100.26; PR1980 A,B 100.13; general 105.41; engine expected 112.66.
   - 282-287 C: HYSYS 109.94; general m(omega) 109.41; PR1980 A,B 103.66; engine expected 129.29.
   So HYSYS is on the PR1980 branch below its switch and on the general branch above, as THERMO-DESIGN 1.2 says.
   The engine's R12 expected values do NOT follow either branch's slope (109.6 and 112.7 where PR1980 gives about
   100.1): those expected values, or the engine at 20 MPa, need checking. Not explained here.
3. PH: HYSYS returned the state above its switch (282.76 C). Whether a state below the switch also exists in HYSYS
   depends on where the switch is: HYSYS's own lower branch reaches -264717.36 at about 278.3 C (extrapolated from
   its 277.10 C value with slope 100.3; an estimate from HYSYS's readings, not an engine number). If the switch is
   above about 278.3 C, HYSYS had two states and chose the upper one; if below, only the upper one existed. R12b
   decides it.

## R13 (D95, D97)

Part 1, water dew T (VF = 1 at P), gases a and s, 24 cases: rises with ppm and with P in every series. First liquid
reported as water in all 24, including below 0 C (a PR flash has no ice or hydrate, as expected).
Gas v (25 % n-hexane), 7 MPa: VF = 1 gives 156.33-156.37 C with an n-hexane-rich first liquid (x_nC6 about 0.661):
that is the hydrocarbon dew point, not a water dew point. No water dew point for gas v was read.
Part 2, saturated water mole fraction, 24 cases (mg/Sm3 and lb/MMscf not read; HYSYS standard conditions not read).
Consistency Part 1 vs Part 2: the dew T interpolated from Part 2 (ln y linear in T between 10, 25, 40 C) agrees
with Part 1 within 0.09-0.25 C on all 10 overlapping cases, all of the same sign, consistent with the curvature
of ln y(T) over a 15 K interpolation interval. So the two parts are consistent.
Part 3, hydrate formation T, "assume free water": gas a 1.052, 9.995, 16.054, 18.060 C and gas s 6.276, 15.285,
20.725, 22.187 C at 1, 3, 7, 10 MPa; type II in all eight; model shown "Ng & Robinson" (owner's spelling
"Ng &Robenson"). Rises with P; sour gas higher than lean (H2S), sII with 3 % propane: plausible.
Not checked: Part 2 and Part 3 against any independent source (no measured data for these gases here; the
owner-session Munck script is pure-gas only).
