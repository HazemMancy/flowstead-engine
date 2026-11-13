# HYSYS batch 1 (received 2026-11-13)

Aspen HYSYS V15 (41.0.0.842), Peng-Robinson, Package Type HYSYS, HYSYS Databanks, default options, 8 significant
figures. Read by the owner from his licensed HYSYS in answer to `docs/HYSYS_REQUESTS.md` batch 1 (R0 to R6).

Test references and test inputs only, never engine constants (docs/DECISIONS.md D25).

- `raw/`: the files exactly as received (from `hysys-batch1.zip`). Do not edit. `raw/NOTES.md` is the owner's
  description and his own checks.
- `points.csv`: every value as one row (request, component, T, P, state, property, unit, value, file, row), made by
  `python3 -I validation/reference/hysys_normalise.py validation/hysys/2026-11-13-batch1`. HYSYS's "Maximum" and
  "Minimum" summary rows of the sweep exports are left out (column-wise extremes, not states). 448 rows from
  `batch1-filled.csv`, 1643 from the sweeps.
- `analysis-output.txt`: printed output of `validation/reference/hysys_batch1_analysis.py` (task H-1, 2026-11-13).
- Tables and data checks: `docs/VALIDATION.md` section 8.4. Cases: V006 (b), V024, V031, V033 to V037.

`raw/hysys-archive-batch1.csv` is the owner's full archive of the batch (2938 rows, received 2026-11-13 after
the zip): every displayed value including the ID tab, the Point tab's molecular properties and the settings
text, each with its source screen and whether it was typed in. It is kept as a record and is not a source of
`points.csv`. Check made when it was stored: the 1083 ideal-gas sweep values it shares with `points.csv` are
identical, and its k_ij matrix equals R2.

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/NOTES.md` | 2697 | `6f7d439d582cafc522b6b7cbafbbe219da89394f28fab36e01ca8941c3a4b42e` |
| `raw/R3-CO2-1kPa-sweep.csv` | 3245 | `4f38ddf7b474cd58f200abf6516b1a76158554349aa2d3d55139bf71e5e1dc4c` |
| `raw/R3-Ethane-1kPa-sweep.csv` | 3256 | `67b3f19b05eecd12abcad8a4ddf7a8c3cc9b05981459e87bff2202ee161395f7` |
| `raw/R3-H2O-1kPa-sweep.csv` | 3243 | `ea52ee438a55e5372d02dc8f3a873fe428d82a929ad018686a5b10fd3f52cff8` |
| `raw/R3-Methane-1kPa-sweep.csv` | 4603 | `d89b1a84eb85845fb25e756e9cedac1ced91d3ba4f05374fa3b66a36fc0777d3` |
| `raw/R3-Nitrogen-1kPa-sweep.csv` | 3218 | `942357ddecb4cb056111a0a71494a95cc8e054ca9c7b10ce59658246d5c6529f` |
| `raw/R3-Propane-1kPa-sweep.csv` | 3255 | `e33dd88b5d8db9afb07740bc292cfb363f89f6d2bb8393b4bb84c71f2bca3f56` |
| `raw/R5-H2O-saturated-liquid-VF0-sweep.csv` | 4693 | `47b6e2efee6a88f9dcec1f79e5966d673286df573227e485e115dff104d81a0b` |
| `raw/R5-H2O-saturated-vapour-VF1-sweep.csv` | 4714 | `0f6c21e3d0f77527fa3541dfe75ca9c61a433e401daaf0f2ef66bebb45b40c01` |
| `raw/batch1-filled.csv` | 40859 | `7b856d66ae8f8eac6290ce25e2f749611981c0b4a099d1262f8a9722c4f1591b` |
| `raw/hysys-archive-batch1.csv` | 486515 | `6817ddbbedb85f49d7d44c6122993fe994417840e43d3d3f32cae656ffa620bf` |
