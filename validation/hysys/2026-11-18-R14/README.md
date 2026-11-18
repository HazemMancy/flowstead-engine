# HYSYS R14 (received 2026-11-18)

Aspen HYSYS V15, Peng-Robinson as in R12 (HYSYS's own water), exported by the owner from their licensed HYSYS. Test
references only, never engine constants or engine data (docs/DECISIONS.md D25). Recorded in D106; request in
docs/HYSYS_REQUESTS.md R14. Case V046 (`validation/reference/hysys_r14_cases.py`).

- `raw/pure_water_10kpa.csv`: as received, unchanged, stored byte for byte (`.gitattributes`: `-text`). Do not edit.
  - Pure water, molar enthalpy (kJ/kgmole), 25 to 290 C in 0.01 K steps: "Case 1" to "Case 26501", then HYSYS's
    "Maximum" / "Minimum" rows (dropped). 3 header rows.
  - **Pressure 10 kPa**, from the owner; it is not in the file.
  - 319 cases are -32767 (HYSYS's empty value), 25.01 to 190.37 C, about 19 per 10 C: dropped. 26182 points remain.
  - HYSYS's phase changes between 46.00 C (H -284589.281, liquid) and 46.01 C (H -241115.827, vapour).

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/pure_water_10kpa.csv` | 954480 | `26e43bd0ceab06c1cce803c9465407d90e54e6f7ce56434390ff3db169e8f6a8` |
