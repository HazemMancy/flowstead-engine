# HYSYS batch 2, part R7: component property views (owner readout, 15 Nov 2026)

Source: Aspen HYSYS V15, component property views for the 56 compounds of the R7/R8
checklist. The owner took 71 screenshots, all transcribed by hand and re-checked.

## Files
- hysys-archive-batch2.csv: every value on every tab, one row per value (4,239 rows),
  with the screenshot it came from:
  - ID: family, formula, ID number, CAS, UNIFAC structure.
  - Critical: MW, Tb, ideal liquid density, Tc, Pc, Vc, acentricity.
  - Point (thermo): dipole, radius of gyration, COSTALD omega and V*, viscosity A/B,
    Cavett A/B, heat of formation, heat of combustion, enthalpy basis offset, Rackett Zra.
  - Point (PP molecular): PRSV kappa, KD, ZJ, GS/CS parameters, UNIQUAC R/Q, Wilson
    volume, CN parameters.
  - TDep: ideal-gas mass enthalpy polynomial (a to j, kJ/kg, T in K, zero at 0 K),
    Antoine vapour pressure (ln P in kPa, T in K, with T range), and ideal-gas Gibbs
    energy (kJ/kgmole, 25 to 426.85 C).
- batch2-R7-components.csv: one row per compound with the main values, plus three
  checks. This is the sheet to use for R7.

## Checks run on the transcription
1. Enthalpy basis: Offset = Hf(25 C) - MW x Hig(298.15 K) holds for all 55 compounds
   that have MW (max difference 0.01 kJ/kgmole). This confirms MW, Hf, the offset and
   all six enthalpy coefficients were read correctly, and that the batch-1 basis rule
   holds for every compound.
2. Antoine at the normal boiling point gives 101.325 kPa within 2% for most compounds.
   Exceptions were re-read against zoomed screenshots and are confirmed as printed,
   so the gaps are in HYSYS's own fits, not the transcription:
   - H2 +6.6%, H2S +2.9%, n-C12 +3.1%, n-C14 -5.1%, benzene +4.2%, sulfolane -4.5%.
   - Tb is outside the Antoine range for ammonia, acetylene, DEA and N2O.
3. CAS numbers match Fable's list for every compound except R134a, where HYSYS leaves
   CAS blank.

## Gaps and things to check
- Added from the second folder: SO2 (all tabs), n-Nonane (Critical), and R134a under
  its own library entry (ID 576, CAS 811-97-2). The earlier 1112-F-C2 entry (ID 3548)
  has the same numbers but no CAS. SO3 is kept as an extra.
- Two stale cells: in the R134a and SO2 views, the Enthalpy Basis Offset shows another
  compound's value (n-Decane's -285691.06 and Methanol's -210923.03). The basis rule
  gives -911166.83 for R134a, which matches the 1112-F-C2 entry exactly, and -306776.13 for SO2.
  Use the rule values. SO2's Heat of Comb shows 0.
- Possible HYSYS database oddities, transcribed as shown:
  - benzene COSTALD omega 0.48891 vs acentricity 0.215;
  - ethanol and TEG COSTALD omega are negative (-0.498, -0.456);
  - MDEA PRSV kappa is -1.00000 (looks like a default);
  - propylene glycol (12-C3diol) acentricity is 1.10651.
- Heat of combustion is <empty> for 1,3-butadiene, DEA, MDEA and sulfolane.
- n-C13 and propylene glycol use the classic Antoine form (c not 0, d = e = 0).
  n-C13's range is only 96.85 to 266.85 C.
- Screenshot 081741 repeats n-heptane's enthalpy tab; it is identical to 073126.

## Not in this folder
- R8: the Workbook with 56 pure streams (T, P, vapour fraction, H, S, Cp).
- R9: the Binary Coeffs (k_ij) matrix for the 16 components.

These are HYSYS readouts. Use them as test references only (D25), never as engine data.
