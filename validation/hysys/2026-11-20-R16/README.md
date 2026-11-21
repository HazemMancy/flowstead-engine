# HYSYS R16 (received 2026-11-20)

Aspen HYSYS V15, Peng-Robinson, HYSYS's own water and k_ij (settings as R13 Part 3), Hydrate Formation Utility with
"Assume Free Water", each dry gas water-saturated. Read by the owner from their licensed HYSYS. Test references only,
never engine constants or engine data (docs/DECISIONS.md D25). Recorded in D136; request in docs/HYSYS_REQUESTS.md R16.
No R16-NOTES file came with it; this README records what the owner and the main session stated.

- `raw/`: as received, unchanged, stored byte for byte (`.gitattributes`: `-text`). Do not edit.
  - `raw/R16-readout.csv`: the owner's filled `R16-readout-template.csv`, renamed. 687 lines: the header, 681 data
    rows (227 cases, 3 rows each: formation T in C, hydrate type, model shown) and 6 blank trailing rows. The
    workbook (`.xlsx`, which may hold an Aspen Simulation Workbook storage sheet) and the HYSYS case files (`.hsc`,
    `.bk0`) are not committed.
- **Checked by the main session:** no cell other than `value_8_sig_figs` changed against the template, except two
  pressures that lost a trailing ".0" (1310.0 to 1310, 1441.0 to 1441 kPa).
- **Parts:** R16-1 methane-propane (24 cases, Deaton and Frost 1946 Table 2); R16-2-nC4 and R16-2-iC4, gases A to L
  with "butane and heavier" entered as n-butane and as isobutane (97 cases each); R16-2-Lalt, gas L read as propane 1.8
  (9 cases).
- **Model shown:** "Ng & Robinson" on all 227 cases.
- **Hydrate type:** "Type II" on 208 cases; "Type I" on 2 (gas L, n-butane, 10328.35 and 10438.66 kPa).
- **"Ice Forms First":** 17 n-butane cases read "Ice Forms First" in the type cell and `<empty>` in the temperature
  cell: gases B, C, D, F, G, H, I, J, K, L at low P (measured 0.56 to 2.17 C). No isobutane case has it. HYSYS gives
  no formation T there. Owner's ruling (D136): the points stay judged against the data in D127's checks; HYSYS's
  column reads "Ice Forms First (no value)", they are left out of HYSYS's bias and AAD (so its cold bias is
  understated), and they have no engine - HYSYS gap.
- Cases: `validation/cases/m4/V044-hysys-r16-*.json` (D136).

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/R16-readout.csv` | 154728 | `8e09c5c9a575d640228b6aeb13db34c3a487bb768ced23c89737f3259b183849` |
