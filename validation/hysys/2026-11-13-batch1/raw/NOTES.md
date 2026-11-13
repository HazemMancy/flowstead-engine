# HYSYS batch 1 — notes from the owner's readout

Source: Aspen HYSYS V15 (41.0.0.842), Peng-Robinson, Package Type HYSYS, HYSYS Databanks, all options default
(full list in batch1-filled.csv, R0). Display set to 8 significant figures. Values typed into HYSYS are marked * in
the owner's screenshots; everything else is as HYSYS displayed it.

## Files
- batch1-filled.csv: every requested value (R0–R6), plus extra rows HYSYS showed on the same tabs (marked "extra"):
  heat of combustion, Enthalpy Basis Offset, COSTALD/Rackett/PRSV parameters, Antoine and Gibbs-energy coefficients,
  critical properties of the R6 compounds.
- R3-<component>-1kPa-sweep.csv (6 files): pure ideal-gas-limit sweeps at 1 kPa, 25–300 °C every 5 °C
  (methane −100–300 °C): molar H, S, Cp.
- R5-H2O-saturated-liquid-VF0-sweep.csv / R5-H2O-saturated-vapour-VF1-sweep.csv: water at vapour fraction 0 and 1,
  25–300 °C every 5 °C: P, H, S, Cp, mass density.

## Checks already made on the data
1. The R3 sweeps are at 1 kPa (owner confirmed). Methane S(1 kPa) − S(6.895 kPa) at 25 °C = 16.056 against
   R·ln(6.895) = 16.054.
2. HYSYS enthalpy = (Mass Vapour Enthalpy polynomial, ideal gas from 0 K, kJ/kg, TDep tab) × MW + Enthalpy Basis
   Offset (Point tab). At 25 °C this reproduces the displayed heat of formation exactly for all six components
   (methane −74,900.0, ethane −84,738.0, propane −103,890.0, H2O −241,814.0, N2 0.0, CO2 −393,790.0 kJ/kgmole).
3. These heats of formation are older textbook values, not current NIST values (ethane −84.738 vs −83.85,
   propane −103.89 vs −104.68 MJ/kgmole).
4. Water saturation: both sweeps give the same pressure at each T; 101.47 kPa at 100 °C (steam tables 101.42).

## Things to look at
- Water: something switches between 275 and 280 °C in HYSYS. Saturated-liquid entropy falls 104.69 → 104.62,
  liquid Cp jumps 108.4 → 117.7, and saturated-vapour entropy drops twice as fast across that step. No such step is
  visible near 194 °C.
- Entropy reference: not NIST third-law values (methane at 100 kPa, 25 °C: 183.586 against NIST 186.25). The Gibbs
  free energy coefficients (TDep tab, valid 25–426.85 °C) are included for every component and may give HYSYS's
  entropy of formation.
- "Modify Tc, Pc for H2, He" is on, so HYSYS changes those two compounds' critical constants internally.
- HYSYS states that some default kij are temperature dependent (e.g. CO2–H2O); R2 shows the single displayed value.
- CO2's Antoine exponent f is 1, not 2 as for the others: recorded as shown.

## Use
HYSYS values are test references. Engine constants come from public sources as agreed (D-entries on data sources).
