# HYSYS batch 3, R11: compressed-liquid density (owner export, 15 Nov 2026)

Aspen HYSYS V15, Peng-Robinson, Peng-Robinson options "HYSYS", density method COSTALD, "Modify Tc, Pc for H2,
He" on; k_ij from the library (equal to R9). 25 C, pressure 100 to 50,000 kPa in 100 kPa steps; mass density at
8 significant figures. Test references only (D25).

- R11-A.csv: pure n-heptane.
- R11-B.csv: n-butane 0.3 / n-heptane 0.4 / n-decane 0.3 (mole fractions).
- Vapour fraction is 0 at every valid point.
- Each file has 9 failed cases where HYSYS wrote -32767 (A: 4700, 9900, 15100, 20300, 25500, 30700, 35900,
  41100, 46300 kPa; B: 3400, 8600, ... every 5200 kPa from 3400 to 45000 kPa). These are not results: drop them.
  Each file also ends with "Maximum"/"Minimum" summary rows, which must be dropped too. 491 valid points remain
  per file.

## Owner-session analysis (HYSYS's R7 constants as inputs)
- Saturated COSTALD (Hankinson-Thomson 1979) with HYSYS's V* and omega_SRK:
  - n-heptane at 25 C: 678.0387 kg/m3. HYSYS extrapolated to Ps (about 6.1 kPa): 678.0331. Gap 8e-6.
  - The mixture, by the HT79 mixing rules: Tcm 533.94 K, V*m 0.42625 m3/kmol, omega_SRK,m 0.34800,
    rho_sat 681.209 kg/m3.
- Pressure correction, pure n-heptane (Case A), model minus HYSYS:

  | P [kPa] | CP69 with omega_SRK, V* | CP69 with omega, Vc | Thomson 1982 |
  |---|---|---|---|
  | 10,000 | -0.001 | -0.08 | +1.7 |
  | 50,000 | -0.019 | -0.31 | +6.0 |

  Units are kg/m3.
- Mixture (Case B), Chueh-Prausnitz 1969, Ps about 75 kPa (Raoult estimate):
  - COSTALD mixture constants (Tcm, V*m, omega_SRK,m): maximum gap 0.021 kg/m3.
  - Same Tcm and V*m with a mole-fraction-average omega: 0.044.
  - Kay averages of Tc, Vc, omega: 1.27.
  - Kay averages of Tc, V*, omega_SRK: 1.74.
- Ratio rho(50 MPa)/rho(10 MPa), which is independent of rho_sat and Ps: HYSYS 1.045211; COSTALD-constant rule
  1.045184.
- Conclusion: HYSYS's COSTALD pressure correction is Chueh-Prausnitz 1969 Eqs. 5-6 (n = 9), evaluated with
  COSTALD's own characteristic volume V* in place of vc and omega_SRK in place of omega, and the HT79 mixture
  values for a mixture.
  - The V* choice is decisive: it is 15 to 60 times closer than Vc.
  - The omega_SRK choice is favoured but weaker. The two omegas are close for these compounds; the mixture gap is
    halved with omega_SRK.
  - Thomson 1982 is not what HYSYS uses.
- A common residual of about -0.02 kg/m3 (3e-5) at 50 MPa remains in both cases. It is not explained
  (constants' digits, R or Ps). Proposed tolerance: 0.05 kg/m3, with Ps from the engine's bubble pressure.
