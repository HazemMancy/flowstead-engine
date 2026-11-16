# Q12 addendum 3: acentric factors for n-C13, n-C14, n-C16, n-C20 (owner's papers of 2026-11-15, fourth set)

## Source
Ambrose, D., Walton, J., "Vapour pressures up to their critical temperatures of normal alkanes and 1-alkanols",
Pure Appl. Chem. 61(8) (1989) 1395-1403 (IUPAC). Table 1 (p. 1398): Tc, pc, the coefficients of the Wagner
(2.5, 5) equation, Eq. (3), and omega for methane to eicosane. Table 2 (p. 1401) gives the same for methanol to
1-eicosanol (not transcribed; not needed for the gaps).

Eq. (3): ln(p/pc) = (a t + b t^1.5 + c t^2.5 + d t^5) / Tr, with t = 1 - Tr.

Basis of the values (stated in the paper):
- The equations are fitted to the measured vapour pressures (references in ESDU Data Items 84022, 84028, 85002).
- Above dodecane the measurements do not reach the critical point. Tc is then from Eq. (5) (Riedel/Ambrose) and
  pc from Eq. (7), adjusted slightly so that the coefficients follow the pattern. Tc is given to 1 K and pc to
  0.005 MPa above dodecane.

## Transcription check
File: ambrose-walton1989-table1-n-alkanes.csv (all 20 rows, from a 200 dpi render).
- omega recomputed from each row's own equation at Tr = 0.7 reproduces every legible printed omega within
  rounding (16 rows).
- Heptadecane, octadecane and nonadecane: the omega digits are partly illegible in the scan; the recomputed values
  (0.7715, 0.8118, 0.8439) are given instead and marked.
- Normal boiling points from the equations: n-C16 559.98 K, n-C20 616.84 K (consistent with the literature normal
  boiling points; this is a sanity check, not an independent source).

## The four Q12 gaps
omega must be consistent with the Tc and pc the engine ships (the definition uses both). The engine ships the IUPAC
1995 Tc and pc (Q12, Part 3a), which differ slightly from Ambrose and Walton's. So omega is recomputed by the
definition, omega = -log10(p(0.7 Tc)/pc) - 1, with the IUPAC Tc and pc, and p from Ambrose and Walton's
vapour-pressure equation (the same rule as the engine's OMEGA_FROM_DEFINITION, D58).

| compound | IUPAC Tc [K] | IUPAC pc [MPa] | p(0.7 Tc) [kPa] | omega (shipped) | A&W printed | Lee-Kesler | Chen 1993 | HYSYS R7 |
|---|---|---|---|---|---|---|---|---|
| n-C13 | 675 | 1.68 | 40.457 | 0.6183 | 0.618 | 0.6213 | 0.6197 | 0.623 |
| n-C14 | 693 | 1.57 | 35.675 | 0.6435 | 0.654 | 0.6429 | 0.6416 | 0.679 |
| n-C16 | 723 | 1.40 | 26.803 | 0.7180 | 0.737 | 0.7144 | 0.7134 | 0.765 |
| n-C20 | 768 | 1.07 | 14.598 | 0.8651 | 0.891 | 0.8442 | 0.8468 | 0.907 |

- The Lee-Kesler and Chen columns are estimates from Tb (from the A&W equation) with the IUPAC Tc and pc. They are
  cross-checks only.
  - They agree with the shipped omega within 0.004 for C13 to C16.
  - For C20 the gap is 0.021. Its Tb/Tc is 0.803, just above the Lee-Kesler range (0.8).
- Grade: SingleSource. The vapour pressures are measured; Tc and pc above C12 are estimates in both reviews.
- HYSYS's omega values are higher by 0.005 to 0.047. They are test inputs only.

## Other papers in this set
- Chen, Dinivahi and Jeng, Ind. Eng. Chem. Res. 32 (1993) 241-244: an omega estimation method from Tb, Tc and pc
  (Eq. 15: omega = 0.3(0.2803 + 0.4789 theta) log10(pc/atm) / ((1 - theta)(0.9803 - 0.5211 theta)) - 1,
  theta = Tb/Tc). Eq. 15 follows from Eqs. 13 and 14 (checked). Average error 3.69 % on 498 compounds, against
  Edmister 5.10 % and Lee-Kesler 7.09 %. Useful as an optional estimation method or a cross-check; not data.
- Lee and Kesler, AIChE J. 21 (1975) 510-527: already seen by the engine (D53; Eqs. 17 and 19 in use). Its Tables
  5 to 14 (Z, enthalpy, entropy, fugacity and heat-capacity departures, simple and reference fluid) are an
  independent test table if the Lee-Kesler EOS is ever implemented.
- Scholz and Span 2021 (s10765-021-02808-x.pdf): the same paper as before (identical text). Nothing new.
- Herrig 2018 dissertation (diss.pdf, Drive): received. The MEA section (Sec. 5.3, pp. 102-112; Appendix D,
  pp. 247-251) was not readable from here; see the README.
