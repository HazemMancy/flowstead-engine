# HYSYS batch 2, part R8: pure-component case studies (owner export, 15 Nov 2026)

Source: Aspen HYSYS V15, Peng-Robinson, one case study per pure component, exported by the
owner as 58 CSV files. These are test references only (D25): never a data source.

## What the export contains
- 58 files, one per component. They cover every R7 entry, including both R134a entries
  (1112-F-C2, ID 3548, and R134a, ID 576). Their data are identical.
- Each file is the same 2,968-point grid:
  - T = 25 to 300 C in 5 C steps (56 values);
  - P = 0.01, 2.01, 4.01 ... 98.01, then 100, 102, 104 kPa (53 values).
- Columns: molar entropy [kJ/kgmole-C], molar enthalpy [kJ/kgmole], molar heat capacity
  [kJ/kgmole-C], mass density [kg/m3], vapour fraction.
- Each HYSYS file ended with two summary rows, "Minimum" and "Maximum". They are not
  states (each column's min or max) and were removed.
- Vapour fraction is only ever exactly 0 or 1: there are no two-phase points.

## Files
- hysys-batch2-R8-grid.csv: all 172,144 points, one row per point. Values are exactly as
  HYSYS displayed them (no rounding or reformatting), with the R7 name, Flowstead name,
  CAS, MW and a phase label.
- hysys-batch2-R8-phase-boundary.csv: for each component and pressure, the last liquid
  and first vapour grid temperatures. Saturation lies between them.
- hysys-batch2-R8-components.csv: vapour and liquid point counts per component.
- R8-NOTES.md: this file.

## Display precision (sets the test tolerance)
- HYSYS shows 4 significant figures (e.g. -5.52e+05, 28.42, 0.0002263).
- Entropy at or above 1000 is shown with no decimals.
- Treat each value as exact to +/- half a unit in its last displayed digit. A test must
  allow at least that, plus a small margin. Do not assert more digits than were shown.

## Checks run (all passed)
1. Ideal-gas enthalpy at 0.01 kPa, all vapour points of all 58 components:
   H = Offset + MW x Hig(T), with the R7 polynomial and Offset = Hf - MW x Hig(298.15).
   Every point agrees within about one unit of the last displayed digit.
   - This confirms the R7 coefficients, MW and enthalpy basis against independent HYSYS
     output.
   - It also confirms the rule values for the two stale R7 offset cells: R134a
     -911166.83 and SO2 -306776.13.
   - For Ar, O2, H2 and He (Hf = 0) the 25 C value is a tiny residual
     (e.g. Ar -0.00092 kJ/kgmole). That is real-gas departure, not an error.
2. Ideal-gas Cp at 0.01 kPa (MW x dHig/dT): every vapour point agrees within about one
   unit of the last displayed digit.
3. Density at 0.01 kPa vs P.MW/(R.T): within 1.6 units of the last displayed digit. It is
   always slightly above ideal, as expected for Z just below 1.
4. Entropy in temperature at 0.01 kPa (vapour): S(T+5) - S(T) vs Cp.ln(T2/T1).
   - Within 0.1 kJ/kgmole-C, which is display precision.
   - n-C20 reaches 0.95 only where S >= 1000 is shown without decimals.
5. Entropy in pressure: S(0.01) - S(2.01) at the same T, both vapour, vs R ln(201).
   - Within 0.11 for all components except n-C20 (0.91).
   - n-C20 has real-gas departure at 2.01 kPa close to its dew point, plus integer display.
6. Phase pattern: at every pressure, VF goes from 0 to 1 once as T rises; at every
   temperature it goes from 1 to 0 once as P rises. There are no isolated or flipped points.
7. Enthalpy rises with T at fixed P within each phase: no exceptions.
8. The grid is identical in all 58 files, with no blank or non-numeric values.

## Not checked here (do not treat as verified)
- The absolute entropy level. Only differences were checked; the HYSYS entropy basis is a
  separate question.
- Liquid-phase values (density, enthalpy, Cp, entropy of VF = 0 points). These are HYSYS
  PR-package outputs; which liquid-density method HYSYS used for them was not
  established here.
- The saturation location: the grid brackets it only to 5 C.

## How to use (rules for the engine tests)
- Vapour points well away from saturation test the ideal-gas and EOS vapour properties
  directly.
- Phase-boundary rule (D102): do not assert the phase, or any property, at a point whose
  grid neighbour (5 C or one pressure step away) has the other phase. Saturation lies
  somewhere between them, and the engine may place it slightly differently.
- Liquid points: assert only after the liquid method (COSTALD with or without the pressure
  correction, or EOS) is matched to what HYSYS used. Until then, report the gaps; do not
  tune anything to them.
