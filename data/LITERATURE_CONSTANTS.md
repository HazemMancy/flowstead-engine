# Literature constants: where each was checked (task M2-7)

Every correlation constant the engine or its design takes from the literature, with the place it was checked
against. "Original" means the paper itself was read (owner's folder, 2026-11-14); "owner" means the owner's
transcription from the printed source; "secondary" means the original could not be obtained and two secondary
sources agree (DATA_SOURCES 5.4). Decisions: D47 to D52, D53 (this list), D54 (owner's rulings). No PDF is in the repository.

| Constants | Where in the engine | Checked against | Status |
|---|---|---|---|
| PR: Omega_a 0.45724, Omega_b 0.07780, m = 0.37464 + 1.54226 w - 0.26992 w^2 | `thermo/cubic.rs` (exact Omega values, D7) | Peng and Robinson (1980) Eqs. 1 to 3 (original, restating PR 1976); Whitson and Brulé (2000) Eqs. 4.21 | agrees |
| SRK: Omega_a 0.42748, Omega_b 0.08664, m = 0.480 + 1.574 w - 0.176 w^2 | `thermo/cubic.rs` | Whitson and Brulé Eqs. 4.12, 4.17 (secondary, one witness; Soave 1972 not in the folder) | agrees |
| PR78: m = 0.379642 + 1.48503 w - 0.164423 w^2 + 0.016666 w^3 for w > 0.491 | `thermo/cubic.rs` | Whitson and Brulé Eq. 4.22 prints it rounded: 0.3796 + 1.485 w - 0.1644 w^2 + 0.01667 w^3 for w > 0.49 | verified (D54): full coefficients by the owner from Pedersen et al. (2024) Eq. 4.42, p. 108; second source Whitson and Brulé. The limit 0.491: owner to confirm on that page (Whitson and Brulé print 0.49; the page could not be opened from the Drive reader) |
| Water alpha (PR): sqrt(alpha) = 1.0085677 + 0.82154 (1 - sqrt(Tr)) | `thermo/cubic.rs` `WaterAlpha::PR1980` | Peng and Robinson (1980) Eq. 6 (original) | constants agree. **Range differs:** the paper applies it for sqrt(Tr) < 0.85 (Tr < 0.7225, 467.5 K); the engine switches at Tr = 0.85 (550 K), as HYSYS was found to behave in the owner's own runs (D29, VALIDATION 8.5). Owner's ruling (D54): the HYSYS switch stays the default; the paper's is the option `WaterAlpha::PR1980_PAPER` |
| Wilson K: exp[5.373 (1 + w)(1 - Tc/T)] Pc/P | design only (THERMO-DESIGN 7.2; code in M3) | Whitson and Brulé Eq. 3.157, with the note 5.37 = (7/3) ln 10 = 5.3727 (secondary, one witness; Wilson 1969 not in the folder) | agrees |
| Phase label: Pi > 1 liquid; Pi of Eq. 17 | `thermo/label.rs` | Venkatarathnam and Oellrich (2011) Eqs. 15 to 17, A.2 to A.15 (original) | agrees after the design was corrected (D50) |
| COSTALD saturated: a to h | `thermo/density.rs` | Hankinson and Thomson (1979) Table 2, Eqs. 16 to 21, 24 (original; owner) | agrees (D49, D51) |
| COSTALD V*, omega_SRK, Z_RA per compound | `data/compounds/*.toml` | Hankinson and Thomson (1979) Table 6 (owner) | entered for 39 compounds (D51) |
| COSTALD generalized V*: Table 8 rows | `thermo/density.rs` | Hankinson and Thomson (1979) Eq. 26, Table 8 (original) | agrees ("All hydrocarbons", "Condensable gases" rows only) |
| COSTALD compressed: a, b, d, f, g, h, j, k; Zcm = 0.291 - 0.080 w; Riedel Eqs. 19 to 23 | `thermo/density.rs` | Thomson, Brobst and Hankinson (1982) Table 1, Eqs. 5 to 8, 17 to 23 (original; owner) | agrees (D49, D51) |
| Rackett: exponent 1 + (1 - Tr)^(2/7); mixture rules | `thermo/density.rs` | Hankinson and Thomson (1979) Eq. 5, Table 1; Spencer and Danner (1973) Eqs. 9 to 16 (owner) | agrees (D51) |
| Z_RA = 0.29056 - 0.08775 w | `thermo/density.rs` | Peneloux et al. (1982) p. 11; Pedersen et al. (2024) Eq. 4.47 (owner); Chang et al. Eq. 1.22 (owner). Yamada and Gunn (1973) not seen | agrees, three witnesses |
| SRK shift: 0.40768, 0.29441 | `thermo/density.rs` | Peneloux et al. (1982) Eq. 8 (original); Pedersen et al. (2024) Eq. 4.46 (owner) | agrees |
| PR shift: 0.50033, 0.25969 | `thermo/density.rs` | Pedersen et al. (2024) Eq. 4.49 (owner) | agrees |
| Jhaveri-Youngren s, d, e | `thermo/density.rs` | Jhaveri and Youngren (1988) Tables 1, 2, Eq. 18 (owner) | agrees (D51) |
| Lee-Kesler omega: 5.92714, 6.09648, 1.28862, 0.169347; 15.2518, 15.6875, 13.4721, 0.43577 | `components/hypo.rs` `lk_omega` | Lee and Kesler (1975) Eqs. 17, 19 (original) | agrees. The pressure in Eq. 19 is the reduced vapour pressure at the normal boiling point, so the reference is 1 atm, as the code has it (settles D47, D48 item 2) |
| Kesler-Lee MW, Tc, Pc, omega (Tbr > 0.8) | `components/hypo.rs` | Whitson and Brulé; Riazi (2005) (secondary, two witnesses; original not obtainable) | agrees (D47) |
| Edmister omega | `components/hypo.rs` | Whitson and Brulé Eqs. 5.62, 3.158; DESIGN II guide (secondary) | agrees (D48) |
| Twu (1984): all constants | `components/hypo.rs` | Twu (1984) Eqs. 1 to 4, 8, 11 to 23 (original) | agrees (D48) |
| Riazi-Daubert 1987 Tc, Pc (Tb, SG) | `components/hypo.rs` `RD87_TC`, `RD87_PC` | Riazi and Daubert (1987) Tables IV, V, rows Tc1, Pc1 (original, degR and psia; mantissas legible, powers of ten from Riazi 2005 Eqs. 2.65, 2.66) | agrees: the code's K and bar constants are the paper's converted (test `rd87_constants_are_the_papers_converted`) |
| Riazi-Daubert 1987 MW (Tb, SG) | `components/hypo.rs` `RD87_MW` | Riazi and Daubert (1987) Table VII, row M1 (original) | **differs, kept by the owner's ruling (D54):** the code has the API form as reprinted in Riazi (2005), Eq. 2.51, p. 55 (42.965, 2.097e-4, -7.78712, 2.08476e-3, 1.26007, 4.98308, Tb in K), not the paper's (581.96, 5.43076e-4, -9.53384, 1.11056e-3, 0.97476, 6.51274, Tb in degR). The API Technical Data Book itself has not been seen. Method id `riazi-daubert-api-form-riazi-2005-eq-2.51` |
| Kesler-Lee ideal-gas Cp: A0, A1, A2, B0, B1, B2, C (Eq. 1.27 form) | `components/hypo.rs` `kesler_lee_cp` | Chang et al. (2012) p. 39, Eqs. 1.27 to 1.34; Riazi (2005) p. 243, Eq. 6.72 (secondary, two witnesses, owner) | agrees term by term (D56); C kept for every Kw |
| Riazi-Daubert 1980 Vc | `components/hypo.rs` | Whitson and Brulé Eq. 5.64; Riazi (2005) Eq. 2.98 (secondary, two witnesses) | agrees (D47, D48) |
| Chueh-Prausnitz k_ij: 1 - [(Vci Vcj)^(1/6) / ((Vci^(1/3) + Vcj^(1/3)) / 2)]^n | `thermo/kij.rs` `chueh_prausnitz` | Chueh and Prausnitz (1967), AIChE J. 13(6) 1099-1107, Eq. 12, p. 1101 (original; owner, D63) | agrees. The paper's n is 3 (paraffins); default n = 1 is HYSYS parity (D25), not from the paper; test: all 66 R9 hydrocarbon pairs within 0.1 % |
| Gao k_ij: 1 - k_ij = [2 sqrt(Tci Tcj) / (Tci + Tcj)]^Zcij, Zcij = (Zci + Zcj) / 2 | `thermo/kij.rs` `gao` (option) | Gao et al. (1992), Fluid Phase Equilib. 74 85-93, Eqs. 8, 9 (original; owner, D63) | agrees. Table 1 test data not yet supplied |
| Nishiumi m_ij = C + D r + E r^2, Eqs. 17 to 19; Table 10 groups 1 to 14; Table 9 family pairs | `thermo/kij.rs` `nishiumi_m`, `nishiumi_group` | Nishiumi, Arai and Takeuchi (1988), Fluid Phase Equilib. 42 43-62 (original; owner, D63) | agrees with four printing errors corrected as the owner confirmed: group 6 d1 = -0.0084; Table 9 alkene-alkene = group 2; Table 1 methane-ethane 0.994 (not 0.944); Eq. 6 kappa 0.37464 (not used here). The ruled table tests need the paper's r and abs(dw) columns (not yet supplied); constant groups and CO2-CH4 (r = 1.053) tested |

