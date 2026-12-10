# Validation fluids

Fluid compositions used by tests and validation cases. Numbers transcribed from published tables are cited here;
the publications themselves are never committed (D1, D21).

| File | Fluid | Source | Use |
|---|---|---|---|
| `pedersen-2024-table-5.4.csv` | North Sea gas condensate: mol %, and for C7 to C20+ the molar mass (g/mol) and density (g/cm3, 15 C, 1.01 bar) | Pedersen, Christensen and Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed., CRC Press, 2024, Table 5.4, p. 131 (owner's screenshot transcription, 2026-11-15; D69) | C7+ correlations (Eqs. 5.1 to 5.5) and the C7+ volume shift (Eqs. 5.6 to 5.9) in `crates/thermo/tests/c7plus.rs`; the plus-fraction split (Eqs. 5.10 to 5.12, C_max = 80) is V065 (D152) |
| `pedersen-2024-table-5.8.csv` | The Table 5.4 condensate split to C80: mol %, M, density, Tc (C), Pc (bar), omega, SRK | Pedersen, Christensen and Shaikh (2024), Table 5.8, pp. 139-140, transcribed from the page images (2026-12-08; D152). Misprints in the `note` column: C38 printed "C28", C73 printed "C72", C41 mol % 0.00609 (0.00669), C54 0.00128 (0.00125) | V065 (consistency: the book's own calculated table) |
| `pedersen-2024-table-5.9.csv` | The same fluid lumped into three equal-weight groups (C7-C11, C12-C18, C19-C80) with the defined components | Pedersen, Christensen and Shaikh (2024), Table 5.9, p. 141 (2026-12-08; D152). iC5 Tc printed "4604" (460.4) | V066 |
| `pedersen-2024-table-5.11.csv` | A gas condensate, C10+ plus fraction (0.93 mol %, M 165, 0.811 g/cm3) | Pedersen, Christensen and Shaikh (2024), Table 5.11, p. 144 (2026-12-08; D152) | V067 (the gas of Table 5.12) |
| `pedersen-2024-table-3.6.csv` | An oil, C20+ plus fraction (6.64 mol %, M 453, 0.918 g/cm3) | Pedersen, Christensen and Shaikh (2024), Table 3.6, p. 56 (2026-12-08; D152) | V067 (the oil of Table 5.12) |
| `pedersen-2024-table-5.12.csv` | The gas and oil characterised and lumped, and their weave (50/50): mol %, Tc, Pc, omega | Pedersen, Christensen and Shaikh (2024), Table 5.12, p. 145 (2026-12-08; D152). The oil's omega column is printed three rows high; the gas lump is labelled "C12-C42" (C_max 42 and 80 give the same values); its Tc is printed 668.3 and 668.4 | V067 |

The mole percents sum to 100.000 (checked by the test).
