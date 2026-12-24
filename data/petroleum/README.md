# Petroleum characterisation constants

Correlation constants for distillation-curve interconversion (task M5A-1, D151), transcribed from the page images
of Riazi, Characterization and Properties of Petroleum Fractions, ASTM MNL50 (2005) (`riazi-2005` in
`data/SOURCES.toml`; printed page = PDF page index + 18 in the owner's copy). Never from the OCR text layer.
The engine's constants (`crates/components/src/assay/interconvert.rs`) are checked against these files number for
number by `crates/components/tests/assay_transcriptions.rs`.

| File | Table, page | Equation | Use |
|---|---|---|---|
| `riazi-2005-table-3.2-d86-tbp.csv` | 3.2, p. 102 | 3.14 `TBP = a D86^b` (K) | D86 to TBP, Riazi-Daubert 1986 (option, Q-A3) |
| `riazi-2005-table-3.3-d86-efv.csv` | 3.3, p. 102 | 3.16 `EFV = a D86^b SG^c` | transcribed only (EFV is not an M5A input) |
| `riazi-2005-table-3.4-sg-from-curve.csv` | 3.4, p. 103 | 3.17 `SG = a T10^b T50^c` | transcribed only; EFV AAD printed 57 (slip) |
| `riazi-2005-table-3.5-sd-d86.csv` | 3.5, p. 103 | 3.18 `D86 = a SD^b F^c` | D2887 via D86, Riazi-Daubert (option, Q-A4). 50 % a printed 1.8445, used 18.445 (D151 Q-C1) |
| `riazi-2005-table-3.7-daubert-d86-tbp.csv` | 3.7, p. 104 | 3.21 `Y = A X^B` | D86 to TBP, Daubert 1994 (default). 100-90 % A printed 0.1403, used 0.1740 (D177) |
| `riazi-2005-table-3.9-daubert-sd-tbp.csv` | 3.9, p. 105 | 3.24 `V = C W^D` | D2887 to TBP, Daubert 1994 (option since D177); segment 7 not used (Q-C5) |
| `riazi-2005-table-3.11-daubert-sd-d86.csv` | 3.11, p. 106 | 3.27 `U = E T^F` | D2887 to D86, Daubert 1994 (option) |
| `riazi-2005-table-2.1-light-ends-sg.csv` | 2.1, pp. 38-40 | SG 60/60 F of the light ends | light-end volume and mass fractions in cutting (M5A-2, D154); two independent passes from the page images agree (D154 round 3) |
| `riazi-2005-table-2.1-hydrocarbon-sg.csv` | 2.1, pp. 38-40 | SG 60/60 F and Tb of the other database hydrocarbons | a stream's liquid volumes (M5A-5, D157 Q-I6); Tb transcribed only, a check against the database; two passes from separately rendered page images agree |

Equations without a table, as printed (all K): Eq. 3.19 `F = 0.01411 SD10^0.05434 SD50^0.6147`; Eq. 3.20
`TBP50 = 255.4 + 0.8851 (D86_50 - 255.4)^1.0258`; Eq. 3.26 `D86_50 = 255.4 + 0.79424 (SD50 - 255.4)^1.0395`;
Maxwell-Bonnell Eqs. 3.29-3.31 (p. 107; F above 478 K from API TDB 1966 Procedure 5A1.13, p. 5-17, Q-C2);
Edmister-Okamoto Eq. 3.34 (p. 108, cascade form, Q-C4); Riazi distribution Eqs. 3.35-3.38 (pp. 108-110).

Tables 3.7, 3.9 and 3.11 and Eqs. 3.20 and 3.26 were compared with a second witness on 2026-12-24 (D177): the API Technical Data Book, Procedures
3A1.1, 3A3.1 and 3A3.2, in the TDB-3 ballot draft (`api-tdb-3-draft`). All agree but the misprint above. The other constants rest on Riazi (2005) alone
(D150 Q-A2). Maxwell-Bonnell has the 1966 TDB as second
witness for the ranges where the two agree.

The worked examples (Tables 3.6, 3.8, 3.10, 3.12-3.14) are validation data: `validation/literature/riazi-2005/`.
