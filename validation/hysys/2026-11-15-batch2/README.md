# HYSYS batch 2: R7, R8 and R9 (received 2026-11-15)

Aspen HYSYS V15, Peng-Robinson, HYSYS Databanks, read by the owner from his licensed HYSYS. Test references only,
never engine constants or engine data (docs/DECISIONS.md D25).

- `raw/`: the two zips exactly as received (`hysys-batch2.zip` = R7, `hysys-batch2-R9.zip` = R9). Do not edit.
  `raw/NOTES.md` and `raw/transcription-notes.txt` are the owner's description, his checks and his list of
  oddities; `raw/R9-NOTES.md` describes R9.
- **R7:** `raw/hysys-archive-batch2.csv` has one row per displayed value (4,240 rows, 58 library entries: the 56 of
  the checklist, plus SO2 and n-nonane from the second folder, SO3 as an extra; R134a appears as ID 576 and again as
  the older entry `1112-F-C2`). `raw/batch2-R7-components.csv` is the owner's one-row-per-compound summary.
- **R9:** `raw/R9-kij-matrix.csv` (16 x 16) and `raw/R9-kij-pairs.csv` (120 pairs): Peng-Robinson k_ij, symmetric,
  constants, as case inputs. `raw/R9-hysys-export.txt` is the export as HYSYS wrote it.
- **R8** (from `hysys-batch2-R8.zip`): pure-component case studies, 58 components x 2,968 points (T 25 to 300 C
  step 5; P 0.01, 2.01 ... 98.01, 100, 102, 104 kPa): S, H, Cp, mass density, vapour fraction as displayed.
  Stored: `raw/R8-NOTES.md` (the owner's checks and rules), `raw/hysys-batch2-R8-phase-boundary.csv`,
  `raw/hysys-batch2-R8-components.csv`. The full grid `hysys-batch2-R8-grid.csv` (18,958,938 bytes, SHA-256
  `c742d0d66e812822c6ae72b0302afcd5df466a0ee2a78ff7140976c744a76346`) is not committed (owner's rule 6); its
  documented subset is `r8-subset.csv` (1,160 rows, `validation/reference/hysys_r8_subset.py`, selection rule in
  VALIDATION 8.9). Cases V038 from `validation/reference/hysys_r8_cases.py`.
- **Two stale cells (owner's NOTES.md):** in the R134a (ID 576) and SO2 views the Enthalpy Basis Offset shows
  another compound's value (n-decane's -285691.06 and methanol's -210923.03). The raw file keeps them as
  transcribed. Use the basis rule: -911166.83 for R134a (equal to the `1112-F-C2` entry's displayed offset) and
  -306776.13 for SO2. SO2's heat of combustion (0) is also suspect.
- **Check:** `data/tools/test_hysys_basis.py` (CI job `data-checks`). Offset = Hf(25 C) - MW x Hig(298.15 K), with
  Hig the ideal-gas mass-enthalpy polynomial a + bT + cT^2 + dT^3 + eT^4 + fT^5, holds for all 56 non-stale entries
  of batch 2 (largest difference 0.006 kJ/kgmole, hydrogen) and the six compounds of batch 1 (0.004). The test also
  proves the two stale cells are the other compounds' numbers, and checks the R9 matrix against its pair list.

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/NOTES.md` | 3341 | `dce336b22d4a726ee23ba3d95579ca4ae625e4665f47cf1a893479e1360c6c25` |
| `raw/R9-NOTES.md` | 944 | `8e34a1b2cc16e4d635741489cefb752b4afef9007fd1bb2ea2d0774610660ba5` |
| `raw/R9-hysys-export.txt` | 6265 | `a131a401575fe9c090039b0bb5e6e5f024a37c280e61a3dedf4c0f955bb08eca` |
| `raw/R9-kij-matrix.csv` | 2052 | `bd2b306488051f12175eff13c023e4a07da6d7299f8b6150e84d8a26eda13875` |
| `raw/R9-kij-pairs.csv` | 13291 | `af0fe4d8e4e358fd0df0cd74d8b3e9a84c8bcbcdb3e985f9fe21a6751ec59376` |
| `raw/batch2-R7-components.csv` | 14095 | `c1e25a5bf6dfdd3f75e67df025e09fc2aef6ec809202f718356340f4d3c03b9e` |
| `raw/hysys-archive-batch2.csv` | 791570 | `7add1ea9497581d19638cae22bfb93a85b3f9073f78bb6e61f66dfe942258b2b` |
| `raw/transcription-notes.txt` | 1821 | `1d179482b4f88abaf195873af4896954f796bdf6531851b67b68d5b74b9ad668` |
| `raw/R8-NOTES.md` | 4465 | `1233ccad6333fd067c1fc5706506cdd71dd54046ea2e31dd5563a8eca85f1a00` |
| `raw/hysys-batch2-R8-components.csv` | 2924 | `6e86d91ebdddb9848d1df6ef5e827caea5bc15c753fbeb36834787b0a09ec5e1` |
| `raw/hysys-batch2-R8-phase-boundary.csv` | 143486 | `81b2d270cb441faabecae9a097f5aaafacdac8972589de99469ecab511e35089` |
| (not committed) `hysys-batch2-R8-grid.csv` | 18958938 | `c742d0d66e812822c6ae72b0302afcd5df466a0ee2a78ff7140976c744a76346` |
