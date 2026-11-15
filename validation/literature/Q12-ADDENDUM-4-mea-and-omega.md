# Q12 addendum 4: MEA complete; acentric factor for butadiene, methylcyclopentane, methylcyclohexane (2026-11-15)

## 1. MEA (141-43-5): Herrig 2018
Source: S. Herrig, "New Helmholtz-Energy Equations of State for Pure Fluids and CCS-Relevant Mixtures",
Dissertation, Ruhr-Universitat Bochum, 2018 (open access: hss-opus.ub.ruhr-uni-bochum.de, docId 6284, diss.pdf).
Section 5.3 (pp. 102-112), Table 5.6 (p. 102), Appendix D, Tables D.1 and D.2 (p. 247).

Table 5.6 values:

| quantity | value | basis (as stated) |
|---|---|---|
| M | 61.0831 g/mol | NIST TDE (formula value: 61.083) |
| Tc | 671.4 K | measured: Teja and Rosenthal, DIPPR Data Series 1 (1991) 96, rapid heating. MEA decomposes |
| pc | 8.125 MPa | the EOS at (Tc, rho_c) ("this work"); not measured |
| rho_c | 5.39 mol/dm3, so Vc = 185.5 cm3/mol | the EOS ("this work") |
| Ttp | 283.7 K | Lafontaine 1958 |
| Tnbp | 443.564 K | the EOS |
| omega | 0.573 | the EOS |

- EOS validity: 283.7 to 675 K, up to 9 MPa. No data above the critical point.
- Stated uncertainties:
  - vapour pressure 6 % (285-360 K) and 1.5 % (360-440 K); none above 440 K;
  - liquid density 0.3 %.
- Herrig states that the MEA EOS "cannot be considered as a highly accurate formulation".
- Grade: SingleSource. Tc is measured; pc, rho_c and omega form one consistent set from the same EOS. Ship them together.

Owner-session check: the EOS was coded from Tables D.1 and D.2 (Eq. 3.38 form; Gaussian columns are eta, beta,
gamma, epsilon as headed in Table D.2). Script: tools/herrig2018_mea_check.py.
- p(Tc, rho_c) = 8.12503 MPa (printed 8.125).
- Normal boiling point 443.5641 K (printed 443.564).
- omega by definition 0.57264 (printed 0.573).
- Triple-point pressure 0.015922 kPa (printed 0.015907, +0.09 %; the script uses a numerical density derivative,
  which is the likely cause at a vapour density of 1e-5 mol/dm3; not chased further).
- Independent check: the 140 rho_EOS values printed by Scholz and Span 2021 (Table 5, "Herrig 2018") are reproduced
  within 0.0001 kg/m3. This confirms the coefficient transcription and the molar mass.

HYSYS (R7): Tc 612.0 K, pc 4.450 MPa, omega 0.797. Tc is 59 K below the measured value, pc 45 % below, omega 0.22
higher. Test input only.

DEA is NOT in Herrig 2018. Kortmann's DEA EOS (master thesis 2016) is "not evaluated" there.

## 2. Acentric factor from open NBS measurements (Journal of Research of the NBS, US government work, class A)
Rule: omega = -log10(p(0.7 Tc)/pc) - 1, with the IUPAC Tc and pc the engine ships.

1,3-Butadiene: Scott, Meyers, Rands, Brickwedde, Bekkedahl, J. Res. NBS 35 (1945) 39-85, RP1661, Eq. (4) p. 64.
- Equation: log10(p/mmHg) = A - (1/T)[B + C X (10^(D X^2) - 1)] - E (T - 243.16)^6.
  - A 7.2363, B 1165.21, C 1.5875e-4, D 0.766e-10, X = 125000 - T^2.
  - E 2e-14, used only below 243.16 K. T = t + 273.16.
- Measured from the triple point to the critical temperature, so Tr = 0.7 (297.5 K) is inside the data.
- p(297.5 K) = 275.03 kPa, omega = 0.1961.
- Checks: p at 268.74 K = 101.30 kPa (the paper's normal boiling point); p at 425 K from the equation is
  4.311 MPa (IUPAC pc 4.32).
- Lee-Kesler 0.1909, Chen 0.1916, HYSYS 0.1949. Grade: SingleSource.

Methylcyclopentane and methylcyclohexane: Willingham, Taylor, Pignocco, Rossini, J. Res. NBS 35 (1945) 219-244,
RP1670, Table 3 (p. 240), Antoine log10(p/mmHg) = A - B/(C + t/C).
- MCP: A 6.86283, B 1186.059, C 226.042; measured 15.0-72.6 C.
- MCH: A 6.82689, B 1272.864, C 221.630; measured 25.6-101.8 C.
- Tr = 0.7 lies above the measured range: MCP by 27 K (99.7 C), MCH by 26 K (127.3 C). So a Wagner (2.5, 5)
  equation was fitted to the Antoine values over the measured range, constrained through the IUPAC critical point
  (the Ambrose method).
- Method validation (tools/omega_nbs_check.py): the same procedure on Willingham's cyclohexane, benzene and toluene
  (extrapolation 30-40 K) gives omega within 0.0004 of the reference EOS in CoolProp 8.0.0 (0.2092/0.2096,
  0.2105/0.2108, 0.2653/0.2657).
- Results:

| compound | p(0.7 Tc) [kPa] | omega (ship) | plain Antoine extrapolation | Lee-Kesler | Chen | HYSYS |
|---|---|---|---|---|---|---|
| methylcyclopentane | 222.53 | 0.2313 | 0.2316 | 0.2290 | 0.2297 | 0.2389 |
| methylcyclohexane | 201.59 | 0.2371 | 0.2375 | 0.2350 | 0.2352 | 0.2330 |

- Grade: SingleSource, with the method validation above in the note.

## 3. Still open, with the exact primary source (all behind publisher paywalls; not obtained)
- Acetylene: Ambrose and Townsend, Trans. Faraday Soc. 60 (1964) 1025, measured 214.6-308.3 K, so Tr = 0.7 (215.8 K)
  is covered.
  - The NIST WebBook gives an Antoine fit to these data: log10(p/bar) = 4.66141 - 909.079/(T + 7.947),
    214.64-308.33 K. It gives omega 0.1894 (HYSYS 0.1873).
  - This is a class B value (NIST SRD): a cross-check only, not shipped (DATA_SOURCES 5.1). Owner decision needed
    if the paper cannot be obtained.
- Methanethiol and ethanethiol: Osborn and Douslin, J. Chem. Eng. Data 11 (1966) 502 (36 sulfur compounds,
  Bureau of Mines). Also Russell, Osborne and Yost (methanethiol), and McCullough et al. (ethanethiol).
- EG, DEG and TEG:
  - Ambrose and Hall, J. Chem. Thermodyn. 13 (1981) 61: EG 374-496 K and DEG 411-520 K, comparative ebulliometry,
    Chebyshev fit.
  - Steele et al. (DIPPR projects, J. Chem. Eng. Data): DEG and TEG.
  - The glycol omega is weakly defined: Tc is uncertain by 10-30 K and the compounds decompose.
- DEA, critical constants: Nikitin et al., Fluid Phase Equilib. (2025), "Measurement for the critical
  temperatures, pressures, and thermal diffusivities of monoethanolamine, diethanolamine, and
  2-amino-2-methyl-1-propanol", doi via S0378381225000147. Pulse heating; the values are in its Tables 3 and 4.
  This is the only modern measurement found.
