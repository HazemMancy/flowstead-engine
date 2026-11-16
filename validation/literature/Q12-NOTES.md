# Q12 and the H2/He question: owner's papers digested (2026-11-15)

Papers are cited, never committed. Values were extracted from the PDFs' text layer and checked against the
table headers and the detailed per-compound sections.

## 1. H2 and He: HYSYS's "Modify Tc, Pc for H2, He" identified (closes D66 finding 1)
Source: Gunn, Chueh & Prausnitz, AIChE J. 12(5) (1966) 937-941. The same equations are restated in Chueh &
Prausnitz, I&EC Fundam. 6 (1967) 492, Eqs. 18-19.
- Eq. 2: Tc = Tc0 / (1 + c1/(m T)).
- Eq. 3: Pc = Pc0 / (1 + c2/(m T)).
- Eqs. 4-5: c1 = 21.8 K, c2 = 44.2 K. m is the molecular mass in g/mol; T in K.
- Table 1, classical constants:
  - H2: Tc0 43.6 K, Pc0 20.2 atm, Vc0 51.5 cm3/mol.
  - He-4: Tc0 10.47 K, Pc0 6.67 atm, Vc0 37.5 cm3/mol.
  - Also listed: Ne, He-3, HD, HT, D2, DT, T2.
- The paper sets the effective omega to 0.

Test against R8 (HYSYS), molar enthalpy at 25 C from 0.01 to 104 kPa (53 points each), full PR residual
enthalpy.
- What fits: effective Tc and Pc from Eqs. 2-3 with Table 1 constants, HYSYS's own acentric factor
  (H2 -0.12009, He -0.39003), and Tc, Pc held constant when differentiating in T.
  - H2: HYSYS/model slope 1.0006, worst gap 0.0001 J/mol.
  - He: slope 1.0002, worst gap 0.0001 J/mol.
- What does not fit:
  - Including dTc/dT and dPc/dT gives H2 slope 2.39.
  - Plain PR gives the wrong sign (+0.42 against -0.11 J/mol at 104 kPa).
  - The paper's omega = 0 does not match.

## 2. Q12: critical constants found for 13 of the 18 gaps
See q12-iupac-critical-constants.csv (with uncertainties, Vc and Zc where given, and HYSYS's R7 values beside
them).
- Found: n-C13, n-C14, n-C16, n-C20 (Part 2); 1,3-butadiene, acetylene (Part 6); methylcyclopentane,
  methylcyclohexane (Part 5); EG, DEG, TEG (Part 7); methyl and ethyl mercaptan (Part 8).
- NOT in these papers:
  - MEA, DEA, MDEA. Part 9 (Marsh 2006) covers C-H-N compounds; alkanolamines are not in it.
  - Carbon disulfide (no H; Part 8 is C+H+S).
  - Sulfolane (C-H-O-S; neither Part 7 nor Part 8).
- None of these reviews gives the acentric factor. Omega needs a vapour-pressure source at Tr = 0.7.
- HYSYS agrees with IUPAC within rounding for butadiene, acetylene, methylcyclopentane, methylcyclohexane and the
  mercaptans. It differs for:
  - n-C16 (-6 K) and n-C20 (Pc +8 %);
  - the glycols: EG -18 K / -19 %, TEG -53 K / -57 % in Pc;
  - propylene glycol (Tc -51 K, already in the database).
- Glycol critical points are very uncertain: the compounds decompose near Tc (TEG +/-30 K, +/-1 MPa).
- Papers received but not needed for the gaps: Ambrose/Tsonopoulos 1995 Part 3 (aromatics), Gude & Teja 1995
  Part 4 (alkanols), Chueh & Prausnitz AIChE J. 13 (1967) 896 (third virial coefficients). They are useful as
  cross-checks of database values.
