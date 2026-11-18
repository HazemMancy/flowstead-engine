# HYSYS R12b and R12c (received 2026-11-18)

Aspen HYSYS V15, Peng-Robinson, HYSYS's own water (settings as R11), read by the owner from their licensed HYSYS.
Test references only, never engine constants or engine data (docs/DECISIONS.md D25). Recorded in D104; requests in
docs/HYSYS_REQUESTS.md R12b, R12c. Case V045 (`validation/reference/hysys_r12_cases.py`).

- `raw/`: as received, unchanged, stored byte for byte (`.gitattributes`: `-text`). Do not edit.
  - `raw/pure_water_R12b.csv`: pure water at 20,000 kPa, molar enthalpy (kJ/kgmole), 275.0 to 285.0 C in 0.1 K
    steps, 101 cases. (An earlier export, 3 significant figures with two failed rows, was replaced by this one and is
    not kept.)
  - `raw/pure_water_R12c.csv`: the same at 277.00 to 278.00 C in 0.01 K steps, 101 cases, with HYSYS's
    Maximum / Minimum rows.
- **R12c (b)**, PH at 20,000 kPa, H = -265079 kJ/kgmole, from the owner's message of 2026-11-18 (a HYSYS stream
  table, not a file): temperature 274.723739862518 C, vapour / phase fraction 0, phase "Aqueous Phase", molar
  enthalpy shown -265079.816120794 kJ/kgmole, molar entropy 103.527814407257 kJ/kgmole-C.

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/pure_water_R12b.csv` | 3607 | `7fae01f953dec20b47c10a9c9c97404f3b8e1ed3ea80a976e83a89b1fc0cff31` |
| `raw/pure_water_R12c.csv` | 3549 | `9c62882f812f8ec1633becb981f209d581d7e8badd42b1d369a1e530dfc544db` |
