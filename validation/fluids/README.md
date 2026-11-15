# Validation fluids

Fluid compositions used by tests and validation cases. Numbers transcribed from published tables are cited here;
the publications themselves are never committed (D1, D21).

| File | Fluid | Source | Use |
|---|---|---|---|
| `pedersen-2024-table-5.4.csv` | North Sea gas condensate: mol %, and for C7 to C20+ the molar mass (g/mol) and density (g/cm3, 15 C, 1.01 bar) | Pedersen, Christensen and Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed., CRC Press, 2024, Table 5.4, p. 131 (owner's screenshot transcription, 2026-11-15; D69) | C7+ correlations (Eqs. 5.1 to 5.5) and the C7+ volume shift (Eqs. 5.6 to 5.9) in `crates/thermo/tests/c7plus.rs`; the plus-fraction split (Eqs. 5.10 to 5.12, C_max = 80) is a later characterization task |

The mole percents sum to 100.000 (checked by the test).
