# Q12 addendum: MDEA and sulfolane (owner's papers of 2026-11-15, second set)

## Papers
- VonNiederhausern, Wilson, Giles, Wilson, J. Chem. Eng. Data 45 (2000) 154-156, "Critical-Point Measurements for
  Nine Compounds by a Flow Method".
  - Table 1: EG 719 +/- 6 K, 8.2 +/- 0.4 MPa; propylene glycol 676.4 +/- 0.3 K, 5.941 +/- 0.007 MPa.
  - These are the primary measurements behind Kudchadker 2001's EG and PG values (cross-check). No amines in it
    except bis(2-aminoethyl)amine.
- VonNiederhausern, Wilson, Giles, J. Chem. Eng. Data 51 (2006) 1990-1995, "Critical Point and Vapor Pressure
  Measurements for 17 Compounds by a Low Residence Time Flow Method".
  - MDEA (Table 2 A): Tc 741.9 K, pc 4.16 MPa, uncertainty +/- 2 K and +/- 2 %, measured. Tb 520.7 K (Table 3).
  - MDEA vapour pressure (Table 7): ln(p/Pa) = A + B/(T/K) + C ln(T/K) + D (T/K)^6, with A 82.8943,
    B -11011.8, C -8.03383, D 1.68146e-18. Fitted 519.7 to 738.4 K on this paper's data only.
    - Check: 519.7 K gives 98.82 kPa (table 98.69); 738.4 K gives 3970.8 kPa (table 3968).
  - Sulfolane (Table 2 B): Tc 868.2 K, extrapolated (+/- 10 K) to an ESTIMATED pc of 6.06 MPa (Wilson-Jasperson);
    the compound decomposes.
  - Sulfolane vapour pressure (Table 20): same form, A 61.4707, B -9377.91, C -5.24771, D 1.06419e-18.
    Points above 834 K are not used (decomposition).
- Steele, Chirico, Knipmeyer, Nguyen, J. Chem. Eng. Data 42 (1997) 1021-1036.
  - Sulfolane (Table 5): Wagner eq. 2, ln(p/pc) = (1/Tr)[A Y + B Y^1.5 + C Y^2.5 + D Y^5], Y = 1 - Tr, with
    A -12.37702, B 9.78168, C -6.99953, D -1.91145.
  - Tc 855 K (estimated), pc 7290 kPa (from Waring's criterion), rho_c 360 kg/m3, omega 0.5234.
  - Cross-check: Steele's equation reproduces VonNiederhausern 2006's measured sulfolane vapour pressures within
    0.03 to 0.6 % (542 to 626 K). The recomputed omega is 0.5234, as printed.

## Owner-session results
- MDEA omega from VonNiederhausern 2006: Tr = 0.7 is T = 519.33 K, p = 97.889 kPa, omega = 0.6284. Tr = 0.7 lies
  at the bottom edge of the fitted range (519.7 K), so this is essentially a measured point.
- Comparison with HYSYS (R7):
  - MDEA: Tc 677.0 K, pc 3.700 MPa, omega 0.997. HYSYS's Tc is 65 K below the measurement.
  - Sulfolane: 818.6 K, 5.290 MPa, omega 0.586.
  - Large differences; HYSYS values stay test inputs only.

## Still missing
- MEA (141-43-5), DEA (111-42-2) and carbon disulfide (75-15-0): none of the owner's papers has measured critical
  constants for them.
- The reference in Steele 1997 to "Aminoethanol and Its Methyl Derivatives" (Touhara et al., J. Chem. Thermodyn.
  14 (1982) 145) is about aqueous mixtures, not critical properties.
