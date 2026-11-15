# R9: Peng-Robinson k_ij, HYSYS V15 (owner export R9.TXT, 15 Nov 2026)

- 16 components; 120 unique pairs; all present. The matrix is symmetric: every
  k_ij = k_ji, checked cell by cell.
- The values are constants. The export shows no temperature-dependent terms (no a, b, c form).
- MW, Tc, Pc and acentricity in the export match the R7 component readout exactly for
  the 10 compounds in both.
- Notable values (HYSYS defaults, to reproduce as given):
  - H2O with every hydrocarbon is 0.5, except H2O with n-pentane, which is 0.48.
  - N2-H2O is -0.3156, and N2-CO2 is -0.02. These are the only negative values.
  - Hydrocarbon pairs from C3 up are very small (1e-6 to 1.7e-2), the pattern of
    HYSYS's volume-based estimate.
- Files: R9-kij-pairs.csv (one row per pair), R9-kij-matrix.csv (16 x 16), and the
  raw export.
- Test references only (D25). The engine's own k_ij must come from open sources; use
  these to show HYSYS parity.
