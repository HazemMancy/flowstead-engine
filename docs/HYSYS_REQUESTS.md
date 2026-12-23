# HYSYS values requested from the owner

The single list of every HYSYS value this project needs. The owner fills it in batches; each value received is
copied into `docs/VALIDATION.md` section 8 with its date and case, and becomes a permanent test.

How to read a request: **case** (what to build), **conditions**, **field** (what to read), **why**.
All with the Peng-Robinson fluid package used for the values of 2026-11-13 unless a request says otherwise.

Status key: open / received (date) / no longer needed.

## Batch 1: pin down the basis and make V006, V024, V031 exact

One HYSYS session. Component list for the whole batch: methane, ethane, propane, H2O, nitrogen, CO2.

Fill-in sheet, one row per value: `docs/hysys/batch1.tsv` (paste into Excel) or `docs/hysys/batch1.csv` (open in
Excel). 232 rows. If HYSYS shows a different unit from the one in the Unit column, overwrite the unit.

### R0. Settings (received 2026-11-13)

- **Field:** HYSYS version; fluid package name exactly as shown; on the package's settings page the choices for
  enthalpy method, density method (COSTALD or EOS density), and any Peng-Robinson option shown (for example
  "HYSYS" against "Standard" form, volume translation, treatment of water).
- **Display precision:** please raise the number format to 8 significant figures for this session (HYSYS lets
  you change the format of displayed variables in its preferences or by right-clicking a value and choosing its
  format). Every request below assumes 8 figures. Why: the values of 2026-11-13 have 4 figures; that leaves
  the entropy datum of propane uncertain by 2 J/(mol K) and cannot separate HYSYS's critical constants from ours.
- **Why:** parity to display precision depends on these options; they are recorded with every value.

### R1. Component constants as HYSYS shows them (received 2026-11-13)

- **Case:** none; the component property view of each of the six components.
- **Field:** molecular weight; critical temperature; critical pressure; acentricity; heat of formation at 25 C
  (ideal liquid density is in R6); and, on the temperature-dependent page, the ideal-gas enthalpy coefficients
  (a to f, and g or an entropy coefficient if one is shown) with their units and temperature range.
- **Why:** (1) Tc, Pc and acentricity are inputs of case V024 run 1, so the flash and density equations can be
  tested to HYSYS's display precision independently of our database. (2) The heat of formation confirms the
  enthalpy basis found in VALIDATION 8.3. (3) The polynomial coefficients test hypothesis H1 about the entropy
  datum directly. These values are used as test inputs and to identify the published source they come from;
  they are not copied into the shipped database (DECISIONS D21).

### R2. Binary interaction coefficients (received 2026-11-13)

- **Case:** the fluid package's binary coefficients page.
- **Field:** the Peng-Robinson k_ij matrix for methane, ethane, propane, H2O, nitrogen, CO2.
- **Why:** inputs of case V024 run 1. With k_ij = 0 the reference calculation gives a vapour fraction of 0.9443
  against HYSYS's 0.9458; the k_ij explain most of the gap.

### R3. Ideal-gas probes at low pressure (received 2026-11-13)

- **Case:** pure-component streams, vapour, at **1.000 kPa** (at this pressure the equation-of-state departure is
  negligible, so HYSYS's values are its ideal-gas values).
- **Conditions:** methane, ethane, propane, H2O, nitrogen, CO2, each at 25, 100 and 300 C; methane also at -100 C.
  19 streams.
- **Field:** molar enthalpy, molar entropy, molar heat capacity (Cp).
- **Why:** gives HYSYS's ideal-gas enthalpy and entropy for each compound as functions of temperature. From them:
  the entropy datum of each compound; whether the datum follows hypothesis H1; and how far HYSYS's ideal-gas Cp
  is from ours.

### R4. Pressure term of the entropy (received 2026-11-13)

- **Case:** pure methane, vapour, 25 C.
- **Conditions:** 6.895 kPa (1 psia), 100.0 kPa, 1000 kPa.
- **Field:** molar enthalpy, molar entropy.
- **Why:** confirms the `-R ln P` term and tests whether 1 psia is the reference pressure of HYSYS's entropy (H1).

### R5. Water with Peng-Robinson (received 2026-11-13)

- **Case:** pure H2O stream.
- **Conditions:** vapour fraction 0 at 25, 60, 100, 150, 190, 200, 250, 300 C; vapour fraction 1 at 100 and 250 C.
- **Field:** pressure, molar enthalpy, molar entropy, mass density.
- **Why:** VALIDATION 8.3 concludes from one point that HYSYS's Peng-Robinson uses the water-specific alpha
  function of Peng and Robinson (1980), which changes below about 194 C. The points on both sides of 194 C confirm
  or reject that, and the densities show how HYSYS gets liquid-water density.

### R6. Ideal liquid densities (received 2026-11-13)

- **Case:** component property view.
- **Field:** "Ideal Liq Density" (this is the field behind Std Ideal Liq Vol Flow: the three flows of V024 are
  consistent with volume-additive mixing of per-component values).
- **Components:** conventions that cannot be computed (not liquid at 15 C): methane, ethane, ethylene,
  acetylene, nitrogen, oxygen, argon, hydrogen, helium, carbon monoxide, CO2, H2S, nitrous oxide.
  As a check of our own calculation for ordinary liquids: propane, n-butane, n-hexane, benzene, water.
- **Why:** case V031 (9042, 8415 and 626.9 bbl/d must be reproduced) and the standard liquid volume flow of every
  stream. Recorded in DATA_SOURCES as owner-supplied HYSYS reference values.

Batch 1 came back complete, with more than was asked: R3 and R5 as full 5 C sweeps, and extra fields from the
same tabs (heat of combustion, Enthalpy Basis Offset, COSTALD, Rackett, PRSV and Antoine parameters, Gibbs-energy
coefficients, critical constants of the R6 compounds). Files: `validation/hysys/2026-11-13-batch1/`.

## Batch 2: after batch 1 is analysed

Planned so far:

- **R7. Heat of formation (25 C)** (in the batch 2 sheet, below) for every compound of the first database (DATA_SOURCES section 4) not in batch
  1: component view, Point tab. Why: DECISIONS D27 uses HYSYS's own values for HYSYS parity.
- **R8. Entropy datum, one value per compound** (in the batch 2 sheet, below) (needed: Q7 answered (a), D31): pure
  vapour stream at 25 C and 1.000 kPa, molar entropy, for every compound of the first database not in batch 1
  (for compounds that are liquid at that state, the lowest pressure and a temperature at which HYSYS reports
  vapour, with molar enthalpy and Cp as well).
- **R9. Peng-Robinson k_ij** for the pairs of the validation fluids planned in VALIDATION section 7, as case
  inputs.
- Batch 1 archive `hysys-archive-batch1.csv`: received 2026-11-13, stored in `raw/`.

### R10. Parity panel: component constants of 30 compounds (open; DECISIONS D37 item 4, D57)

- **Case:** none; the component property view of each compound, and one pure vapour stream per compound.
- **Compounds (30, across the families):** methane, ethane, propane, isobutane, n-butane, isopentane, n-pentane,
  n-hexane, n-heptane, n-octane, n-decane; ethylene, propylene, isobutene; cyclopentane, cyclohexane; benzene,
  toluene, p-xylene; nitrogen, hydrogen, carbon monoxide; CO2, H2S; carbonyl sulfide; water; methanol, ethanol;
  propylene glycol; ammonia. Reasons per compound: `data/tools/hysys_panel.csv`. The compounds the automatic
  checks flagged are all in the panel: methane (heat of formation), isobutene (ideal-gas Cp), propylene glycol
  (acentric factor).
- **Field:** as R1 and R6 (molecular weight, Tc, Pc, Vc, acentricity, normal boiling point, heat of formation,
  ideal liquid density, the ideal-gas enthalpy coefficients a to f and g with their units and range), plus the
  COSTALD volume and acentricity, Rackett Zra and dipole moment. Also one vapour stream at 25 C, 1.000 kPa: molar
  enthalpy, entropy, Cp. If HYSYS does not show the compound as vapour there, use the lowest pressure at which it
  does, and write that pressure in the P column.
- **Why:** parity of the engine's database with HYSYS where only HYSYS can answer (D37 item 4). Test references
  only (D25).

### The batch 2 sheet: R7, R8 and R10 in one (owner, 2026-11-15; D58)

`docs/hysys/batch2.csv` (open in Excel) or `docs/hysys/batch2.tsv` (paste): 607 rows, generated by
`data/tools/hysys_panel.py`. Each row's Request column says which request it answers:

| Request | Compounds | Rows |
|---|---|---|
| R10 | the 30 panel compounds | 551 |
| R7 (heat of formation) | the 14 other compounds of the engine's database | 14 |
| R8 (vapour stream at 25 C, 1 kPa: H, S, Cp) | the same 14 | 42 |

No (compound, value) is asked twice, and nothing batch 1 already holds is asked again. Methane, ethane, propane,
nitrogen, CO2 and water have no rows. Use 8 significant figures, as in batch 1. If HYSYS shows a different unit,
overwrite the Unit cell. R9 (k_ij) is a separate readout.

Not needed yet. Likely content: the same ideal-gas probe (R3, one temperature) for the remaining compounds of the
first database if the entropy datum turns out to be per-compound; a wet gas, a sour gas and a condensate flash
for the milestone 3 and 4 cases; hydrate temperatures.

## Batch 3

### R11. Compressed-liquid density (received 2026-11-15; DECISIONS D65, D70; VALIDATION 8.11)

- **Settings:** Peng-Robinson package, density method as in batch 1 (COSTALD, as R0 recorded), 8 significant
  figures.
- **Case A:** pure n-heptane, 25 C, P = 100, 1000, 5000, 10000, 20000, 50000 kPa.
- **Case B:** liquid n-butane 0.3 / n-heptane 0.4 / n-decane 0.3 (mole fractions), 25 C, P = 1000, 5000, 10000,
  20000, 50000 kPa.
- **Field:** mass density of the (liquid) stream.
- **Why:** case A decides whether HYSYS corrects a compressed pure liquid, and with which correlation (no mixture
  rule involved); case B decides the mixture rule of the correction. Test references only (D25).
- **Checked with the engine before sending (PR, database constants, 2026-11-15):** every listed state is a single
  liquid phase. Case B's bubble pressure at 25 C lies between 70 and 80 kPa (two phases at 70 kPa, one at 80), so
  the lowest listed pressure, 1000 kPa, is well inside the liquid region. No change to the lists needed.
- **Received** (owner, 2026-11-15): both cases at 100 to 50,000 kPa in 100 kPa steps instead of the lists above,
  at 8 significant figures. HYSYS failed at 9 pressures per file (-32767), which leaves 491 points per file.
  - Stored in `validation/hysys/2026-11-15-batch3/`; the fluid-package settings are in its README.
  - Case B's bubble pressure in the engine is 75.47 kPa.

### R12. Water at the alpha switch: which of two PH states HYSYS returns (received 2026-11-16, D102; R12b open)

- **Why:** with the water alpha switch at Tr = 0.85, liquid water's enthalpy drops at the switch, so an enthalpy
  inside the drop is reached at two temperatures, one either side. The engine returns the lower one (owner's
  ruling on D71). This asks which one HYSYS returns. Test reference only (D25).
- **Settings:** as R11 (Peng-Robinson, PR options HYSYS, HYSYS's own water). 8 significant figures.
- **Received (D102):** `validation/hysys/2026-11-16-R12-R13/`. The engine column below was computed at **20 kPa by
  error** (a Pa / kPa slip; reproduced to every digit). Engine at 20,000 kPa minus HYSYS: -0.62, -0.62, -0.61,
  -488.74 (277.10 C: the engine has switched, HYSYS not yet), -0.46, -0.45 kJ/kgmole. PH: the engine has one state,
  282.7645296 C (HYSYS 282.7603005 C). The PH and jump values listed below are the 20 kPa ones as well.
- **Part 1, the jump.** Pure water stream at **20,000 kPa**, specified by temperature. Read the **molar enthalpy**
  (kJ/kgmole) at each temperature:

  | T [C] | T [K] | Engine with HYSYS's constants and polynomial, kJ/kgmole (computed at 20 kPa by error, D102) |
  |---|---|---|
  | 267.00 | 540.15 | -265621.10 |
  | 272.00 | 545.15 | -265073.23 |
  | 277.00 | 550.15 | -264509.93 |
  | 277.10 | 550.25 | -264925.37 |
  | 282.00 | 555.15 | -264316.21 |
  | 287.00 | 560.15 | -263669.76 |

  The switch is at 0.85 Tc = 550.2042 K (277.0542 C), so 277.00 and 277.10 C bracket it. The engine's jump there
  is -427.23 kJ/kgmole: -264503.74 just below, -264930.97 just above.
- **Part 2, the PH case.** The same stream specified by **pressure 20,000 kPa and molar enthalpy -264717.36
  kJ/kgmole** (the middle of the jump). Read back **temperature** and **vapour fraction** (8 figures).
  - Engine with HYSYS's constants: two states, **548.32597 K (275.17597 C)**, the primary, and **551.94311 K
    (278.79311 C)**, vapour fraction 0 both.
  - If HYSYS returns the upper state, the owner rules again; the default is not changed before that.
- **Engine inputs used** (validation target `thermo.hysys_pure_grid`): HYSYS's water Tc 647.29901 K, Pc 22,120 kPa,
  omega 0.34400001, MW 18.0151, ideal-gas polynomial and offset of batch 1 (case V033), alpha `PR1980_HYSYS`.

### R12b. Where HYSYS's water alpha switch is (received 2026-11-18, D104)

- **Why:** R12 shows no jump between 277.00 and 277.10 C, so HYSYS's switch is not at 0.85 Tc (277.054 C); with
  batch 1 it lies between 277.10 and 280.00 C. Molar enthalpy of pure water at 20,000 kPa, 277.10 to 282.00 C in 0.1 K
  steps. The engine's switch is not changed until then (owner, digest v6).

### R12c. HYSYS's switch to 0.01 K, and which of two PH states HYSYS returns (received 2026-11-18, D104)

- **Approved by the owner (2026-11-18).** (a) Molar enthalpy of pure water at 20,000 kPa, 277.100 to 277.200 C in
  0.01 K steps (received as 277.00 to 278.00 C). (b) PH at 20,000 kPa, H = -265079 kJ/kgmole (inside HYSYS's
  two-solution range, -265323.4 to -264835.4): read T and VF.
- **Received:** (a) the drop is between 277.10 and 277.11 C; sqrt(Tr) = 0.922 fits. (b) 274.723739862518 C, VF 0:
  the lower state, as D71's primary.

### R16. Hydrate formation T at measured Deaton and Frost points (drafted 2026-11-18, D123; owner's approval given; **received 2026-11-20, D136**)

- **Received:** `validation/hysys/2026-11-20-R16/` (227 cases; model "Ng & Robinson" on all). 17 n-butane points
  read "Ice Forms First", no T. Cases `V044-hysys-r16-*`.

- **Why:** the hydrate parity check of D123. Engine minus HYSYS for R13 gas a grows with P (+1.47 to +2.35 K, D122),
  and only measurements decide. This request gives HYSYS's error against the same measurements as the engine's.
  **Test reference only (D25).**
- **Settings:** as R13 (Peng-Robinson, PR options HYSYS, HYSYS's own water and k_ij); HYSYS's hydrate formation
  utility, "assume free water", each gas water-saturated (as R13 Part 3). Full precision.
- **Part 1, methane-propane** (Deaton and Frost 1946 Table 2 p. 15, `validation/literature/hydrate/deaton_frost_1946.csv`):
  the hydrate formation temperature at each pressure below, dry gas of methane and propane only (24 distinct cases):
    - propane 1.0 % (methane 99.0 %): 1627.16, 2247.69, 2254.59, 3123.33, 4357.49 kPa;
    - propane 2.6 % (methane 97.4 %): 1151.42, 1592.69, 2192.53, 3013.01 kPa;
    - propane 4.8 % (methane 95.2 %): 813.58, 1137.63, 1585.79, 2227.01 kPa;
    - propane 11.7 % (methane 88.3 %): 551.58, 779.11, 1110.06, 1558.22 kPa;
    - propane 28.8 % (methane 71.2 %): 365.42, 537.79, 799.79, 1151.42 kPa;
    - propane 63.8 % (methane 36.2 %): 272.34, 436.44, 686.72 kPa.
- **Part 2, natural gases A to L** (Deaton and Frost 1946 Tables 1 and 2), once transcribed from the owner's copy:
  the hydrate formation temperature at each measured pressure, with the Table 1 analysis as the dry gas and
  "butane and heavier" entered as n-butane; then the same cases with it entered as isobutane (owner's ruling, D123).
- **Read, for each case:** the hydrate formation temperature (C) and the hydrate type HYSYS reports (sI or sII).
- **Use:** report-only (D123): engine - data and HYSYS - data in K per point, beside each other.

### R15. Basis and standard conditions of HYSYS's water content (approved by the owner 2026-11-18, D112; **received 2026-11-18, D119**)

- **Received:** `validation/hysys/2026-11-18-R15/` (19 screenshots; saturated gases at the T of an adiabatic mixer + separator, not 25 C). Wet-gas basis confirmed; case V049.

- **Why:** to choose the default `ContentBasis` (D112 ruling 5): is HYSYS's water content per standard volume of the
  wet or the dry gas? R13's unit cells were empty, and the mole fraction alone cannot tell. **Test reference only
  (D25).**
- **Settings:** as R13 (Peng-Robinson, PR options HYSYS, HYSYS's own water). Full precision.
- **Gases:** R13 (a) and (s), dry basis, as listed under R13.
- **Cases:** each gas saturated with water (HYSYS's saturate utility) at 25 C and 1 and 7 MPa (4 cases).
- **Read, for each case:**
  - the water mole fraction;
  - the water content in mg/Sm3 and in lb/MMscf;
  - the standard conditions HYSYS uses for each unit (T, P);
  - whether HYSYS states that the standard volume is of the wet or of the dry gas (if it says).
- **Use:** the default basis is the one of ours (wet or dry, at HYSYS's stated conditions) that reproduces HYSYS's
  numbers from its own mole fraction.

### R14. Pure water at 10 kPa, 25 to 290 C: ideal gas against departure (received 2026-11-18, D106)

- **Asked (owner, 2026-11-18):** to split V045's offset of about -0.6 kJ/kgmole into ideal-gas and departure parts,
  the molar enthalpy of pure water at 10 kPa, where the vapour's departure is small. HYSYS-parity PR, as R12; 25 to
  290 C in 0.01 K steps.
- **Received:** `validation/hysys/2026-11-18-R14/raw/pure_water_10kpa.csv`, 26501 cases (pressure 10 kPa from the
  owner, not in the file). 319 are -32767 (empty) and are dropped, leaving 26182. HYSYS changes phase between 46.00 C
  (liquid) and 46.01 C (vapour). Case V046.

### R13. Water dew point, saturated water content and hydrate temperature (received 2026-11-16, D102)

- **Why:** parity cases for the water dew point (THERMO-DESIGN 9, W1), the water content and the hydrate model (H1).
  **Test reference only (D25).**
- **Settings:** as R11 (Peng-Robinson, PR options HYSYS, HYSYS's own water). 8 significant figures.
- **Gases**, dry basis, mole fractions:
  - (a) lean gas (V018): nitrogen 0.01, carbon dioxide 0.02, methane 0.88, ethane 0.06, propane 0.03;
  - (s) sour gas: nitrogen 0.01, carbon dioxide 0.10, hydrogen sulfide 0.05, methane 0.762062, ethane 0.051959,
    propane 0.025979 (gas (a) with CO2 brought to 0.10 and H2S 0.05 added, the hydrocarbons scaled to 0.84);
  - (v) V030's gas, hydrocarbon liquid present: methane 0.625, propane 0.125, n-hexane 0.25.
- **Part 1, water dew point.** Gases (a) and (s) with 1000, 300 and 100 ppm (mole) water, at 1, 3, 7 and 10 MPa;
  gas (v) with the same three water contents at 7 MPa only. Read the water dew temperature (HYSYS's water dew point
  property). Where it is below 0 C, also say whether HYSYS reports it against liquid water, ice or hydrate.
- **Part 2, saturated water content.** Gases (a) and (s) saturated with water (HYSYS's saturate utility) at 10, 25
  and 40 C and 1, 3, 7 and 10 MPa. Read the water mole fraction, and the water content in mg/Sm3 and lb/MMscf with the
  standard conditions HYSYS uses (state them).
- **Part 3, hydrate formation temperature.** Gases (a) and (s), water-saturated, at 1, 3, 7 and 10 MPa: read the
  hydrate formation temperature (HYSYS's hydrate formation utility) and the hydrate type HYSYS reports (sI or sII),
  with the model HYSYS uses (state it).

### R17. Characterised fluids against HYSYS (drafted 2026-12-08, D150 Q-A19; R17a and R17b written 2026-12-10, D156 Q-G11; **R17b received 2026-12-15, R17a 2026-12-22**)

- **Who runs it:** the M5 coordinator, on the owner's local HYSYS (owner's approval). No `.hsc` file or other owner
  file is committed; only the numbers read, in `validation/hysys/<date>-R17/`.
- **Status (2026-12-22):** R17b received (run 2026-12-15, HYSYS V15): `validation/hysys/2026-12-15-R17/`. R17a received
  (run 2026-12-22, HYSYS V15): `validation/hysys/2026-12-22-R17a/`.
- **Why:** report-only comparison of the engine's characterised fluids (M5A-1, M5A-2, M5A-4) with HYSYS's. **Test
  reference only (D25); never a data source (D110).** Nothing is fitted to the answers.

**R17a. Hondo Monterey crude through the Oil Manager.**

- **Input:** Riazi (2005) Table 4.3, Hondo Monterey, as `validation/cases/m5a/V069-table-4.3-crude-assays.json`
  carries it and the V068 Hondo case requests it: a TBP curve, volume basis, in percent distilled against K: 0 %
  293.15, 15.1245 % 448.15, 30.1190 % 568.15, 36.2809 % 616.483, 61.3084 % 838.15, 100 % 1088.706; bulk SG
  (60 F) 0.9377. Peng-Robinson.
- **Settings:** HYSYS defaults for curve fitting and the property correlations, each named as HYSYS shows it. Two
  runs: HYSYS's default cutting; then 10 cuts of equal TBP temperature width (the engine's `cuts: 10`).
- **Read (full precision):** each cut's NBP, MW, SG (60 F), Tc, Pc, acentric factor and liquid volume %; the bulk MW
  and Watson K; then, with the 10-cut oil installed in a stream: the phase envelope (cricondentherm, cricondenbar,
  critical point), and at 300 K and 1 atm, 350 K and 2 bar, 650 K and 2 bar the vapour fraction, the number of
  phases, and each phase's density, viscosity and thermal conductivity with the methods HYSYS uses (state them).

**R17b. The Table 5.4 gas condensate as three hypotheticals (Peng-Robinson).**

- **Input:** `validation/hysys/R17-inputs/r17b-table-5.4-pr-3-groups.json`: the mole fractions of the ten library
  compounds and of the three groups C7-C11, C12-C18, C19-C80; each group's MW, SG, NBP, Tc, Pc, acentric factor and
  Vc; all 78 k_ij, zeros included (set every pair, overriding HYSYS's library values, so the two models are the
  same). The engine values from `characterizeFluid` (Pedersen et al. 2024 Table 5.4, split to C80, 3 equal-weight
  groups). Since 2026-12-15 the k_ij are the set that ships for characterised fluids (D156 option (a)): every
  hydrocarbon pair 0 (Pedersen et al. 2024 p. 138) and the Table 4.2 PR block for N2 and CO2 (23 nonzero pairs,
  CO2-C7+ 0.1000 and N2-CO2 -0.0170 by the D156 misprint rulings); the D63 set it replaces is in git history. Copy for
  the HYSYS run: `D:\flowstead\support\r17b-kij-a.json`.
- **Settings:** HYSYS hypotheticals with exactly those constants (nothing estimated by HYSYS except the ideal-gas
  heat capacity, stated); Peng-Robinson.
- **Read:** the phase envelope (HYSYS's envelope utility, default pressure limit, and if it allows, up to 1000 MPa):
  every point as HYSYS lists it, the cricondentherm, cricondenbar and critical point if HYSYS finds them, and
  whether the dew line closes or stays open at high pressure (the engine's stays open to 1 GPa: D156 Q-H1). Then
  the dew temperature at 10, 100 and 1000 MPa if HYSYS gives one.
- **Use:** report-only, engine - HYSYS; the open dew line is recorded as HYSYS shows it (D156 Q-H1 (a)).

## Received

| Date | What | Recorded in |
|---|---|---|
| 2026-12-22 | R17a (Hondo Monterey through the Oil Manager, PR: cuts, constants, k_ij, three flashes, 28 saturation points, envelope utility, TBP and D86) | DECISIONS D164, D165, `validation/hysys/2026-12-22-R17a/` (report-only) |
| 2026-12-15 | R17b (Table 5.4 gas condensate, three groups, PR: dew and bubble T at 17 and 15 pressures, VF at 300 K and 10 MPa, envelope utility) | DECISIONS D156, `validation/hysys/2026-12-15-R17/` (report-only) |
| 2026-11-18 | R14 (water at 10 kPa, 25 to 290 C, 0.01 K; 26182 usable points) | DECISIONS D106, VALIDATION 8.16, case V046, `validation/hysys/2026-11-18-R14/` |
| 2026-11-18 | R12b (water at 20 MPa, 275 to 285 C, 0.1 K) and R12c ((a) 277 to 278 C, 0.01 K; (b) PH inside the jump) | DECISIONS D104, VALIDATION 8.15, case V045, `validation/hysys/2026-11-18-R12b-R12c/` |
| 2026-11-16 | R12 (water at 20 MPa: 6 enthalpies, PH) and R13 (24 water dew T, 24 saturated water fractions, 8 hydrate T) | DECISIONS D102, VALIDATION 8.14, `validation/hysys/2026-11-16-R12-R13/` |
| 2026-11-13 | Methane vapour and liquid water at 25 C, 101.3 kPa: H, S | VALIDATION 8.1, case V006 (b) |
| 2026-11-13 | C1 / C2 / C3 flash at -40 C, 3000 kPa: full property table | VALIDATION 8.2, cases V024, V031, V032 |
| 2026-11-15 | Batch 3 R11: compressed-liquid density, n-heptane and n-C4/n-C7/n-C10 at 25 C, 0.1 to 50 MPa, 491 points each | VALIDATION 8.11, case V039, D70, `validation/hysys/2026-11-15-batch3/` |
| 2026-11-15 | Owner's rulings D65 and D66; batch 3 R11 requested (above) | DECISIONS D65, D66 |
| 2026-11-15 | Batch 2 R8: pure-component grid, 58 components x 2,968 points (S, H, Cp, density, VF) | VALIDATION 8.9, case V038, D66 |
| 2026-11-15 | Batch 2: R7 (58 component views, 4,240 values) and R9 (PR k_ij, 16 components, 120 pairs). R8 and the rest of R10 still open | VALIDATION 8.6, `validation/hysys/2026-11-15-batch2/` |
| 2026-11-13 | Batch 1, R0 to R6, with 5 C sweeps and extra fields | VALIDATION 8.4, `validation/hysys/2026-11-13-batch1/`, cases V006 (b), V024, V031, V033 to V037 |
