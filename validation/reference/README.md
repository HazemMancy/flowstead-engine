# Reference calculations

Scripts here produce reference values for `docs/VALIDATION.md`. They are not part of the engine and are never
shipped.

- `cubic_reference.py`: plain-Python Peng-Robinson and Soave-Redlich-Kwong calculations (Z, fugacity coefficients,
  residual properties, pure saturation, two-phase PT flash, dew temperature) written directly from the published
  formulae in `docs/THERMO-DESIGN.md`. Each case carries its own constants.

```
python3 -I cubic_reference.py              # the "exact" values (no dependencies)
python3 -I cubic_reference.py --coolprop   # also reference-equation values; needs: pip install CoolProp==8.0.0
```

Values in `docs/VALIDATION.md` were generated on 2026-11-11 with Python 3 and CoolProp 8.0.0 (MIT licence).
If a script changes, regenerate, update the document and say why in `docs/DECISIONS.md`.

- `hysys_basis_analysis.py`: backs out HYSYS's ideal-gas enthalpy and entropy from the owner's values of
  2026-11-13 (docs/VALIDATION.md section 8.3). Needs CoolProp.
- `hysys_normalise.py`: turns an owner HYSYS batch (raw files as received) into one long table `points.csv` and
  runs data-only consistency checks. Standard library only.
- `ideal_liquid_density_rules.py`: evidence for DECISIONS D26, whether stated rules reproduce HYSYS's ideal liquid
  densities. Needs CoolProp.
- `hysys_batch1_analysis.py`: task H-1. Peng-Robinson with HYSYS's own constants against batch 1: ideal-gas
  enthalpy and entropy datum, gas constant, water alpha function, cases V006 (b) and V024, COSTALD. Standard
  library only.
- `kij_parity.py`: the k_ij source plan (DECISIONS D63, VALIDATION 8.7). Candidate open k_ij sources against HYSYS
  R9: Chueh-Prausnitz from Vc, and optionally PPR78 from a `thermo` 0.6.1 table read as text (unverified). Output of
  2026-11-15 in `kij_parity_output.txt`. Standard library only.
