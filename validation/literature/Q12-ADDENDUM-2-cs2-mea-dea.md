# Q12 addendum 2: CS2 found; MEA and DEA still open (owner's papers of 2026-11-15, third set)

## Carbon disulfide
Source: Seshadri, Viswanath and Kuloor, "Thermodynamic properties of carbon disulphide", J. Indian Inst. Sci. 50(4)
(1968) 295 onwards (scanned; read from the page images).
- Table I (p. 296) reviews measurements from 1821 to 1943. Selected values:
  - Tc 552.16 K (Fischer and Reichel 1943, micro-melting apparatus);
  - pc 78.0 atm = 7.903 MPa (Hannay 1882: 78.14);
  - d_c 0.44 g/cm3 (Mathias 1898, rectilinear diameter), so Vc = 173.05 cm3/mol;
  - molecular weight 76.142.
  - The primary measurements are old (1882, 1898, 1943); the selection is the authors'. Grade: SingleSource.
- Vapour pressure, eq. 1 (p. 297): log10(P/atm) = A + B/T + C log10(T) + D T, with T in K, A 4.299296,
  B -1385.15367, C -2.087939e-2, D 2.929449e-4. The paper states it is valid 1 to 78 atm (average deviation
  0.48 %, maximum 0.9 %).
  - Owner-session checks: 319.4 K gives 1.009 atm (normal boiling point about 319.4 K); 552.16 K gives 78.56 atm
    (+0.7 % against pc, within the stated 0.9 %). This confirms the log10 and atm reading.
  - omega: Tr = 0.7 is T = 386.51 K, P = 5.954 atm, omega = 0.1173.
- HYSYS (R7): Tc 552.00 K, pc 7903.39 kPa (exactly 78.0 atm), Vc 0.172 m3/kmol, omega 0.104. Same constants;
  HYSYS's omega is lower by 0.013.

## MEA and DEA: critical constants still missing
Scholz and Span, Int. J. Thermophys. 42 (2021) 70, doi 10.1007/s10765-021-02808-x. Open access, CC BY 4.0 (stated
in the paper), so licence class A.
- Gives NO critical constants. It cites the reference equations of state that would:
  - MEA: S. Herrig, Dissertation, Ruhr-Universitat Bochum, 2018 (open access, hss-opus.ub.ruhr-uni-bochum.de,
    docId 6284). Its critical parameters, and its review of measured critical data, are the next source to get.
  - DEA: M. Kortmann, Master thesis, Ruhr-Universitat Bochum, 2016 (availability unknown).
- What it does give: 140 (MEA) and 120 (DEA) compressed-liquid densities, 293 to 423 K, 5 to 90 MPa, with
  expanded uncertainty of about 0.1 % (k = 2). Tables 5 and 6 are transcribed to
  amine-density/scholz2021-table5-MEA.csv and -table6-DEA.csv.
  - Check: every row's printed deviation column equals (rho_exp/rho_EOS - 1) x 100 within rounding (0 of 260
    rows inconsistent).
  - Use: an independent test of COSTALD plus the Chueh-Prausnitz 1969 correction for amines, once MEA and DEA
    have critical constants.
