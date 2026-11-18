# HYSYS R12 and R13 (received 2026-11-16, owner's digest v6)

Aspen HYSYS V15 via Aspen Simulation Workbook, Peng-Robinson, HYSYS's own water and k_ij (settings as R11), read by
the owner from their licensed HYSYS. Test references only, never engine constants or engine data (docs/DECISIONS.md
D25). Recorded in D102; requests in docs/HYSYS_REQUESTS.md R12, R13.

- `raw/`: as received, unchanged, stored byte for byte (`.gitattributes`: `-text`). Do not edit.
  - `raw/R12-R13-readout.csv`: the data sheet of the owner's workbook, 153 rows. The workbook itself (SHA-256
    `735a13b7...6431` per the owner's notes) also holds an Aspen Simulation Workbook storage sheet and is not
    committed.
  - `raw/R12-R13-NOTES.md`: the owner's description and owner-session checks.
  - `raw/r12_check.py`: the owner-session script behind the R12 slope table, kept as provenance. Not run by
    anything here.
- **R12** (pure water, 20,000 kPa): molar enthalpy at six temperatures; PH at -264717.36 kJ/kgmole gives
  282.7603005 C, vapour fraction 0. R12b (0.1 K steps, 277.10 to 282.00 C) is open.
- **R13** (gases a, s, v of HYSYS_REQUESTS R13): Part 1 water dew T (24 values, gases a and s; gas v gave the
  hydrocarbon dew point, n-hexane-rich first liquid). Part 2 saturated water mole fraction (24 values; the mg/Sm3
  and lb/MMscf cells and HYSYS's standard conditions are empty, not read). Part 3 hydrate formation T (8 values,
  all "Type II", model shown "Ng &Robenson"). Parity cases for M4-3 and M4-4; not used before then.

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/R12-R13-readout.csv` | 20859 | `bcfe883c1814cef1a0b7dd8833fef8612f5197c6bbdf8cbfbad62899d829142d` |
| `raw/R12-R13-NOTES.md` | 4078 | `7c8873ea749cacdebdca3b202643d77c0101cfb7bc2403f025a009c7050b7bf4` |
| `raw/r12_check.py` | 2154 | `d10a2456917c2743f8bd4c5190e936392825afcf5b062f8e5e39f58126662432` |
