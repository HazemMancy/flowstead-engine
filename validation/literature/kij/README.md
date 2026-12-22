# k_ij test data transcribed from the papers (owner session, 2026-11-15)

Transcribed by hand from 200 dpi renders of the owner's PDFs. The PDFs are cited and never committed.

## gao1992-table1.csv
Gao, Daridon, Saint-Guirons, Xans, Montel, Fluid Phase Equilib. 74 (1992) 85-93, Table 1, pp. 88-89.
- 35 systems.
- "eq.8" columns: the paper's own correlation, 1 - kij = [2 sqrt(Tci Tcj)/(Tci+Tcj)]^Zcij. Its kij column is the
  test target.
- "fitted" columns: kij back-calculated from VLE data, shown for comparison.
- The paper used critical constants from Reid, Prausnitz and Sherwood 1977 (3rd ed.).
- Names are as printed, including the paper's slips "n-ethane", "n-propane" (after Propylene) and
  "n-isopentane", each marked (sic).
- Transcription check, not a source check: Eq. 8 with HYSYS's R9 Tc, Pc and Vc reproduces the paper's eq.8 kij
  within 0.0005 for all 24 pairs whose components are in R9; 15 match exactly to 4 decimals. The differences
  come from the different critical constants.

## nishiumi1988-tables1-8.csv
Nishiumi, Arai, Takeuchi, Fluid Phase Equilib. 42 (1988) 43-62, Tables 1 to 8, pp. 49-59.
- 150 systems, with the paper's Vci/Vcj, |wi-wj|, m_ij and average deviation.
- Tables 4 to 8 print no |wi-wj| column: their groups (4 to 14) have c2 = d2 = 0, so it is not needed.
- "group" is Table 9's group for the pair. "m_ij from Eq.17" uses Table 10 with the paper's own r and |dw|.
- Check:
  - All 150 rows reproduce, except methane-ethane: printed 0.944, Eq. 17 gives 0.9944. This is a misprint
    for 0.994.
  - Groups other than 4: worst difference 0.0013 (CO2-n-decane); most rows within 0.001.
  - Group 4 (C18 to C20): differences up to +0.009, all positive.
- Four m_ij values have a faint leading digit in the scan (Benzene-n-Octane 1.002, Benzene-p-Xylene 1.001,
  Ethylbenzene-n-Octane 1.001, Ethylbenzene-1-Octene 1.001). They are read as 1, Eq. 17 confirms them, and
  they are noted in the file.

## Corrections to the earlier list of "errors in the Nishiumi paper"
At 200 dpi:
- Table 10 group 6 d1 prints -0.0084 with a visible minus sign.
- Table 9 alkene-alkene prints "2".
These were scan quality in the lower-resolution view, not misprints. The values used are unchanged.
The methane-ethane misprint (0.944) and the PR kappa typo (0.3764) stand.

## pedersen-2024-table-4.2.csv
Pedersen, Christensen, Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed., CRC Press 2024, Table 4.2,
p. 107 (M5A-4, D156). The nonzero k_ij of N2, CO2 and H2S with N2, CO2, H2S, C1-C6 and C7+, SRK and PR blocks.
- As printed, from the page image at 220 dpi (2026-12-10).
- Two misprints, ruled against in-book witnesses (D156) and corrected in the engine (`fs_thermo::kij`), not here:
  - CO2-C7+ is printed 0.0100 in both blocks; it is 0.1000 in Tables 7.12 (p. 210), 7.16 (p. 213, which reprints the
    SRK block with only this digit different), 9.16 (p. 264) and 9.23 (p. 273).
  - PR N2-CO2 is printed +0.0170; Table 7.12's PR block prints -0.017, and the SRK value is negative in both tables.
- H2S-C7+ 0.0000 is the book's choice (Table 7.16 leaves it blank).
- Read back from the engine by `crates/thermo/tests/kij.rs` (`pedersen_2024_table_4_2`).
