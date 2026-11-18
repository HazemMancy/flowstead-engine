# Hydrates: Munck 1988 parameters and Deaton-Frost 1946 data (owner session, 2026-11-16)

Sources (owner's copies; cited, not stored):
- J. Munck, S. Skjold-Jorgensen, P. Rasmussen, "Computations of the formation of gas hydrates", Chem. Eng. Sci. 43
  (1988) 2661-2672.
- W.M. Deaton, E.M. Frost Jr., "Gas hydrates and their relation to the operation of natural-gas pipe lines",
  US Bureau of Mines Monograph 8 (1946), US government work. Read from the owner's screenshots (Google Play Books).
- E.G. Hammerschmidt, Ind. Eng. Chem. 26 (1934) 851: received, not transcribed yet.

## Munck 1988, transcribed from page images

Model (p. 2663-2664): van der Waals-Platteeuw.
  Eq. 9: dmu0/(R T0) - integral_T0^T [dH0 + dCp (T - T0)]/(R T^2) dT + integral_0^P dV/(R Tbar) dP
         = ln(f_w^alpha / f_w^0) - sum_i nu_i ln(1 - sum_K Y_Ki)
  T0 = 273.15 K; Tbar = (T + 273.15)/2 (Eq. 8); Y_Ki = C_Ki f_K / (1 + sum_j C_ji f_j) (Eq. 3);
  C_Ki = (A_Ki / T) exp(B_Ki / T) (Eq. 4), A in K/atm, so fugacity in atm.
  alpha = liquid water: hydrocarbon solubility neglected, ln(f_w/f_w0) = 0 (CO2: Henry's law, Eq. 10, Table 4);
  alpha = ice: the ice set of constants, first right-hand term vanishes.
  nu_i = cavities per water molecule from Table 1: sI 2/46 (small), 6/46 (large); sII 16/136, 8/136.
Table 3 (J/mol, cm3/mol, J/mol/K), sI / sII:
  dmu0(liq) 1264 / 883; dH0(liq) -4858 / -5201; dH0(ice) 1151 / 808; dV0(liq) 4.6 / 5.0; dV0(ice) 3.0 / 3.4;
  dCp(liq) 39.16 / 39.16. Footnote: "dmu0(ice) and dCp(ice) are set to zero" (see finding 2).
Table 6 (A x 1e3 K/atm, B K; small cavity, large cavity):
  C1 sI 0.7228 3187 | 23.35 2653;  C1 sII 0.2207 3453 | 100.0 1916;
  C2 sI 0 0 | 3.039 3861;  C2 sII 0 0 | 240.0 2967;  C3 sII 0 0 | 5.455 4638;  iC4 sII 0 0 | 189.3 3800;
  C4 sII 0 0 | 30.51 3699;  N2 sI 1.617 2905 | 6.078 2431;  N2 sII 0.1742 3082 | 18.00 1728;
  CO2 sI 0.2474 3410 | 42.46 2813;  CO2 sII 0.0845 3615 | 851.0 2025;
  H2S sI 0.0250 4568 | 16.34 3737;  H2S sII 0.0298 4878 | 87.2 2633.
Table 7 (SRK k_ij with water): N2 0.08, CO2 0.25, H2S 0.03, C1 0.55, C2 0.51, C3 0.50, iC4 0.53, C4 0.53, C5+ 0.50.
Fitted with SRK (p. 2664-2665); RMS temperature deviation 0.66 K over 489 points (p. 2665).
Fitted range (D128, from the owner's PDF): p. 2665-2666, "between 0 and 500 atm (even higher for N2)" and "between
250 and 305 K". Table 5 (p. 2665) lists the data sets per structure, with no range per set. Table 6 rechecked
against the paper's page (D128): every value above matches.

## Findings

1. Table 3 is consistent with IAPWS: dH0(liq) - dH0(ice) = -6009 J/mol = minus the enthalpy of fusion of ice
   (6007.1 J/mol from IAPWS R10-06 + IAPWS-95); dV0(liq) - dV0(ice) = 1.6 cm3/mol = v_ice - v_liquid (1.63).
2. Misprint in the Table 3 footnote: dmu0(ice) cannot be zero. Taken literally, methane hydrate below 0 C is
   predicted 99.7 % low against Deaton-Frost; with dmu0(ice) = dmu0(liq) (equal at 273.15 K, where ice and liquid
   water have the same chemical potential to within the triple-point offset) the deviation is 3.7 %.
   Only dCp(ice) = 0. Record it like the other misprints.
3. Munck fitted A and B to data that include Deaton and Frost (Munck Table 5, refs 5-7 and 25). So Deaton-Frost is a
   consistency check of the transcription and the implementation, not independent validation.
4. Munck used SRK for the gas. For pure gases the gas-fugacity model barely matters: with the reference EOS
   (CoolProp 8.0.0) and with SRK the deviations are the same within about 2 points.

## Deaton-Frost 1946 (deaton_frost_1946.csv, 137 rows)

Table 2 p. 14-15 (above 32 F: hydrate + liquid water + gas): CO2 19, methane 13, ethane 20, propane 6 points;
binary mixtures with methane: ethane 1.2-43.6 %, propane 1.0-63.8 %, isobutane 1.1 %, n-butane 0.8-2.6 %.
Table 5 p. 19 (below 32 F: hydrate + ice + gas): methane 5, ethane 4, propane 13 (propane from a second, unanalysed
cylinder, p. 19; its 4 rows above 32 F disagree with Table 2 and are flagged).
Table 1 p. 13 (purities): methane 99.7 (CO2 0.3); ethane 97.1 (CH4 0.8, C3H8 2.1); propane 99.8 (C2H6 0.2).
Accuracy (p. 9-10): T within 0.05 F; decomposition pressure within 1-2 psi; cell water a few tenths F below bath.
Natural gases A-L (Table 1-2) not included: "butane and heavier" is lumped.

Checks (check_deaton_frost.py, no hydrate model):
- Every series rises with T.
- Methane: the above- and below-32 F lines cross at +0.16 C, 2593 kPa (expected 0 C). Clapeyron slope change /
  IAPWS enthalpy of fusion gives hydration number 7.31; the book's Table 9 (p. 29) gives 7.
- Ethane: cross at +0.62 C; hydration number 9.26 vs the book's 8 (4 points below 32 F, 97 % ethane).
- Transcription check of the 0.8 % column on p. 15: it belongs to methane-n-butane (header span), not isobutane.

Munck vs Deaton-Frost, pure gases (munck_check.py; deviation in hydrate pressure, AAD and bias):
- methane: reference EOS, liquid 2.3 % (+0.3), ice 3.7 % (+3.7); SRK 2.4 %, 3.7 %.
- ethane (treated as pure): SRK liquid 2.8 % (+1.1), ice 2.6 % (+2.6).
- propane: SRK liquid 1.3 % (+0.7), ice 5.0 % (-5.0).
- Some reference-EOS points did not solve: the root bracket reached the liquid region of the pure gas (a script
  limit, not the model); SRK solved all.

Not checked: mixtures and natural gases against Munck; CO2, N2, H2S parameters; Hammerschmidt 1934.
