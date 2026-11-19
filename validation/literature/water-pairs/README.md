# Water-pair phase-equilibrium data (M4-5, D129)

Measured data transcribed for M4-7 (water-pair k_ij) to fit and test. **No fitting, no engine use.** Mechanical data
entry by [Sonnet]. Every value is as printed; nothing is corrected (a one-value OCR error is the only change, listed
below). The papers are the owner's copies (copyright, outside the repository: `D:\flowstead\support\papers\`); only the
values, with source, table and page, are stored. Licence class A (D37): published data, cited. Survey:
`docs/SURVEY-M4-5-M4-7-SOURCES.md` sections 2, 5, 6.

Each CSV row carries `source`, `table`, `printed_page` and `designation` (the survey's fit / out-of-sample use). The
paper's own uncertainty is in the table below (and in `uncertainty_printed` where the paper gives one per set).

## Files, builders, counts

Builders read the PDFs (PyMuPDF; paths default to `D:/flowstead/support/papers`); values read from page images are
literals in `scans_data.py` / `build_inhibited.py`. `check_water_pairs.py` (also run by `data/tools/test_water_pairs.py`
in `tools/check-local.sh`) reads only the CSVs: counts, ordering, and identities.

| File | Source, table, page | Rows | Survey | Use | Paper's uncertainty |
|---|---|---|---|---|---|
| `sds81_evaluated.csv` (`build_sds81.py`, `sds81_part1_flags.py`) | IUPAC-NIST SDS-81 Parts 1-11, the evaluation tables of 21 compounds (survey 5.2) | 1332 values | cited-value counts equal | fit and out-of-sample; flag R / T / D per value | reference values stated to 30 % |
| `kim2008_mea_mdea_water_vle.csv` (`build_vle_text.py`) | Kim, Svendsen, Borresen 2008, Tables 6-8, pp. 2523-2524 | 87 MEA, 61 MDEA | 87, 61 | fit | T 0.05 K, P 0.3 kPa, vapour analysis about 2 % (GC), amine y near 1e-5 very uncertain (text) |
| `horstmann2004_sulfolane_water_px.csv` | Horstmann et al. 2004, Table 2, p. 1499, 413.18 K | 32 | 31 | fit | T 0.03 K, P 50 Pa + 1e-4 P, x 1e-4 |
| `yu2000_water_sulfolane_teeg_vle.csv` | Yu, Liu, Gao 2000, Table 2 (sulfolane, 17 rows with both pure ends) and Table 3 (TeEG, 12 rows) | 17 + 12 | 15 mixture points | sulfolane out-of-sample; TeEG not designated | T 0.05 K (text); y1 / gamma columns calculated, see `note` |
| `voutsas2004_mdea_water_isobaric.csv` | Voutsas et al. 2004, Table 2, p. 194 (read from the image: the text layer mixes the columns) | 27 | 27 | out-of-sample | T 0.1 K |
| `chapoy2004_n2_water_aqueous.csv` | Chapoy et al. 2004, Table 3, p. 1112 (measured x only; the paper's calculated columns are not stored) | 52 | 52 | fit (aqueous side) | AAD % of each x printed; moles of N2 2.5 % (text) |
| `kurihara1995_alcohol_water_isothermal.csv` (`build_vle_scans.py`, OCR word positions) | Kurihara et al. 1995, Tables 2, 3, p. 680 | 52 methanol, 107 ethanol | 52, 107 | fit | T 0.01 K, P 0.03 kPa, composition 0.001 |
| `kurihara1993_alcohol_water_isobaric.csv` | Kurihara et al. 1993, Table II, p. 446, 101.3 kPa (image) | 20 methanol, 18 ethanol | 20, 18 | out-of-sample | T 0.01 K, composition 0.001 |
| `park1997_water_mea_isobaric.csv` | Park and Lee 1997, Table 2, p. 147 (image; ethanol / MEA not a water pair, not transcribed) | 18 | 18 | out-of-sample | not stated in the table; pressure "atmospheric" |
| `herskowitz1984_teg_water_isopiestic.csv` | Herskowitz and Gottlieb 1984, Table I, p. 174 | 24 at 297.6 K + 16 at 332.6 K | 24 + 17 | out-of-sample (a_w) | duplicate cups agree to 0.3 %, usually 0.1 % (text) |
| `rigby1968_water_in_gases.csv` | Rigby and Prausnitz 1968, Table I, p. 332: N2 13, Ar 12, CH4 12 | 37 | 13 + 12 + 12 | out-of-sample (gas side; CH4 checks D90) | P within 0.3 %; reproducible 0.5 %, accuracy about 1 % |
| `wiebe_gaddy_co2_water.csv` | Wiebe and Gaddy 1939 Table II p. 316 (29), 1940 Table I p. 815 (42), 1941 Tables I and II p. 475 (39 + 24) | 134 | 30, 42, 39 | 1939 fit; 1940 fit or out-of-sample; 1941 gas side | not stated in the tables |
| `selleck1952_h2s_water_two_phase.csv`, `..._three_phase_compositions.csv`, `..._three_phase_loci.csv` | Selleck et al. 1952, Table III p. 2224 (67 y, 55 x), Table II p. 2223 (7), Table I p. 2223 (82 listed pairs) | 67 / 7 / 82 | about 55 x, 67 y; 7 | fit (only H2S set, **smoothed**) | gas composition 0.002 mole fraction H2S; ratios up to 2 % (p. 2224) |
| `../kij/qian2013_table1_water_row.csv` | Qian, Privat, Jaubert 2013, Table 1 water row (ASAP p. B) | 20 groups (3 "Not available") | survey section 6 | data for a possible k_ij(T) option; not wired in | none |
| `../hydrate/inhibited/ng_robinson_1985_methanol.csv`, `ross_toczylkin_1992_teg.csv` | Ng and Robinson 1985 Tables 1-3 pp. 148-150; Ross and Toczylkin 1992 Tables I, II pp. 489-490 | 117; 52 | 118; 52 | inhibited hydrate points | Ng: T 0.1 C, P 2.1 kPa below 1.72 MPa, 21 kPa above. Ross: T 0.1 K, P 20 kPa, data +-0.25 MPa up to +-0.5 MPa |

## Differences from the survey's counts (each checked against the page image)

- Ng and Robinson Table 2: 8 + 27 rows (survey 8 + 28).
- Wiebe and Gaddy 1939 Table II: 29 values (survey 30). Herskowitz 332.6 K: 16 rows (survey 17).
- Horstmann Table 2: 32 pairs including both pure ends (survey 31). Yu Table 2: 17 rows including both pure ends.
- SDS-81: the survey's T counts are off by one in 7 tables (the 2-methylbutane water side has "288. 5", an 11th T);
  the cited-value counts agree once the pressure references are counted (the survey counted `Ref.` marks).
- Kurihara 1995: 159 = 52 + 107 (agrees).

## Which sources are scans (OCR layer unreliable)

Scans: Herskowitz, Kurihara 1993, Kurihara 1995, Ng, Park, Rigby, Ross, Selleck, Wiebe 1939 / 1940 / 1941. Handling:
read from page images (OCR only as a second reading): Herskowitz, Kurihara 1995 (see below), Kurihara 1993, Ng, Park, Rigby, Ross, Selleck, Wiebe.
**Kurihara 1995:** first built from the OCR word positions, then (owner's request, 2026-11-19) all 159 rows were read
again from the page images (`scans_data.K95_IMAGE`); the builder compares the two readings. The only OCR error is
methanol 323.15 K, P 42.049 kPa: gamma1 OCR 1.6623, image 1.0623 (the image value is stored). With it corrected the
two readings agree in all 795 values. The implied-saturation-pressure check stays as a second test.
Sloan and Koh 2008 section 6.3.1.5 (pp. 461-518) is class B and was not
used as data.

## How the text layers were handled

- SDS-81 (born digital): the text layer loses the exponent sign (a control character, or the digit 2 in Parts 1-4). It
  is restored by rule (every x is a mole fraction below 1, so every exponent is negative). Every x is checked to lie in
  (0, 1), T is ascending, and each T has one reference value. Part 1 prints no R / T / D in its tables; the evaluators'
  prose assigns them by author and temperature, encoded in `sds81_part1_flags.py` (`flag_from = prose`; where the prose
  says "at 293 K" a value at 293.7 K falls under "all other data are doubtful", which is a reading).
- Kurihara 1995 (scan with OCR): the OCR word positions rebuild the rows. The implied saturation pressure
  y1 P / (x1 gamma1) (and the water one) must be constant in a set; it checks all five numbers of every row. One OCR
  error appeared: methanol 323.15 K, P 42.049: gamma1 OCR 1.6623, image 1.0623 (corrected, `note` column). Rows then
  agree within 1.2 % of the set median and no isolated jump above 0.12 %.
- Kurihara 1993: the OCR drops values and reads 350.86 K as 360.86 K; all 38 rows were read from the image.
- Other scans: values read from page images, then compared with the OCR text where it was usable (Herskowitz, Rigby,
  Wiebe, Selleck, Ng, Ross agree except where OCR is garbled).

## Printed values that look odd (kept as printed)

- Selleck Table III: K_H2S at 220 F, 2500 psia is printed 3.32 (y / x = 8.32); at 100 F, 390.1 psia 26.62 (y / x = 29.9).
- Benzene (water in benzene) 313.2 and 313.3 K: no R / T / D printed on those values; 310.7 K has no reference value.
  Toluene (HC in water) 288.3, 293.1 and 480.2 K: no reference value in the text layer.
- SDS-81 values flagged R or T but 8 or more times the evaluators' reference value: toluene water-in-HC 303.0 K
  (Ref. 7) and 303.2 K (Ref. 21), toluene 548.2 K (Ref. 14), undecane 313.2 K (Ref. 3). Listed in `sds81_odd.txt`.
- Pentane water in HC 298.0 K: the print has "4.81" without an exponent (`x` left blank, `note`).
- Ng and Robinson: P not ascending for C3H8 10.39 wt % (0.434, 0.984, 0.737 MPa); T falls while P rises at H2S 20.0 wt %
  (20.40 to 20.35 C), CO2 10.00 wt % (0.65 to 0.63 C) and C2H6 10.0 wt % (9.21 to 8.85 to 8.82 C).
- Ross and Toczylkin C2H6 0.00 wt % at 292.0 K: p printed 32.52, not the mean 32.47 of the range 32.52-32.42.
- SDS-81 `P_kPa` is given only where the table prints it, per reference; where one pressure serves several values of
  one reference it is repeated on each.

## Hydrate regions

Neither hydrate paper prints the phases. `region_hint` (LW-H-V, LW-H-L, `boundary?`) is the transcriber's reading of
the break in each T-P curve (T plateaus while P rises). It is a hint, not data: M4-7 or M4-4 should decide the LW-H-L
points from the guest's vapour pressure. Ng and Robinson say (p. 149) that C2H6, C3H8, CO2 and H2S have points in both
regions and CH4 only in LW-H-V.

## Not transcribed, and open items

- **Chouireb 2018 SI (MEG, DEG / water): not in hand.** The owner must fetch Tables S1 to S4 (free, ACS page).
- **Propylene glycol / water: no source found.**
- Spycher, Pruess, Ennis-King 2003 Appendix A: transcribed from the page images in M4-7 (D130), see below.
- SDS-81: the compiled data sheets after each evaluation (original measurements) and the compounds without an evaluation
  table (neopentane, tridecane, eicosane: single data sheets) are not transcribed; Tsonopoulos (W3, W4, W5) not in hand.
- Horstmann Table 3 (excess enthalpy), Park's ethanol / MEA, Kurihara 1993's methanol / ethanol and Wiebe 1939 Table I
  (iron content) are not water-pair equilibrium data and are not transcribed.
- Qian 2013: the survey's transcription check (109 of 142 caption k_ij reproduced) used the engine's constants and the
  files in `D:\flowstead\support\sources\qian2013-check\`; here the water row was re-read from the table image and agrees
  with the survey's list for all 17 values and the three "Not available" entries.

## M4-7 additions (D130)

- `spycher2003_appendix_a.csv` (`build_spycher_a.py`): Spycher, Pruess, Ennis-King 2003, Appendix A.1, pp. 3028-3030,
  281 rows read from the page images (the text layer loses the columns). With the PDF present, the builder checks that
  the numbers read equal the text layer's as a multiset. `designation`: 165 water-in-CO2 rows of references other
  than Wiebe and Gaddy 1941 are the CO2 out-of-sample set; the 39 Wiebe 1941 rows (reference 2) are not used; the
  three-phase (g) / (l) rows and the x_CO2 values are report-only. Owner's spot-check list: session notes,
  `m4-7-spycher-spotcheck.md`.
- `schatzberg1963_tridecane_water.csv`: SDS-81 Part 11, data sheet 2.7, p. 697 (page image), water in tridecane at
  25 and 40 C.
- `make_fit_points.py` writes `fit_points.csv`: every value as an engine-comparable point, with the owner's split in
  `role` (fit, oos, lofo, single, report, d90_check, excluded). `fit_water_pairs.py` fits and tests (it runs the
  engine binary `eval-water-pairs`; build it first with `cargo build --release -p fs-validation --bin
  eval-water-pairs`) and writes `fit_results.json`. `data/tools/test_water_kij.py` checks that the k_ij shipped in
  `crates/thermo/src/kij.rs` equal the adopted results.
- `review_d131.py` writes `d131_results.json`: the owner's D131 rules (pairs below the 2x factor against the
  shipped value on the same out-of-sample set; ethanol, MEA, MDEA against k = 0).
- `fit_methanol_gamma_w.py` writes `d134_results.json`: the M4-14 refit of methanol / water on Kurihara 1995's
  printed gamma2 (x_m <= 0.35), tested on Kurihara 1993 (gamma_w, bubble T, y) under the owner's D134 ruling. No
  form passed; nothing shipped from it.
- Not used: Herskowitz 1984 (TEG is not in the database); Chapoy 2004, Wiebe and Gaddy 1939 / 1940 and the aqueous
  sides of SDS-81 and Selleck are report-only (owner's ruling Q1, D130).
