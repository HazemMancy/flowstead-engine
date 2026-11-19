# Hydrate data

- `HYDRATE-NOTES.md`, `deaton_frost_1946.csv`: the owner's transcription of [MSR88] and of Deaton and Frost 1946
  (pure gases and methane binaries; owner session 2026-11-16, D98; script
  `validation/literature/owner-tools/build_deaton_frost.py`).
- `deaton_frost_1946_natural_gases.csv`: Deaton and Frost 1946, the natural gases A to L (99 rows), transcribed by
  [Opus] (D123 step 2) with `build_df_natural_gases.py` from the owner's screenshots in `raw/`. **Awaiting the
  owner's spot-check** before any run. Gas L's analysis is flagged (row alignment of the rotated print).
- `raw/`: the owner's screenshots, as received, unedited (`.gitattributes`: `-text`). Do not edit. Deaton and Frost,
  US Bureau of Mines Monograph 8 (1946), a US government work.

| File | Bytes | SHA-256 | Content |
|---|---|---|---|
| `raw/deaton_frost_1946_table1_p13.jpg` | 338082 | `90345bb63c2561268c6ece5cc224f1dc53543ab1bf6808fe837391ff526907da` | Table 1 p. 13, gas analyses (printed rotated) |
| `raw/deaton_frost_1946_table2_p14.jpg` | 522770 | `36004670c3e079c3e7cdefaf501a6274c430979d3026bc0619bc0a6decb77234` | Table 2 p. 14, hydrate t (F) and P (psia) |

- `inhibited/`: Ng and Robinson 1985 (methanol, Tables 1-3, 117 points) and Ross and Toczylkin 1992 (TEG, Tables I-II, 52
  points), read from the owner's page images by [Sonnet] (D129, M4-5); `inhibited/build_inhibited.py`. The phases are not
  printed; `region_hint` is an inference. Details, odd values and uncertainties: `../water-pairs/README.md`.
