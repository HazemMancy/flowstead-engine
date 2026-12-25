# Q12: the 18 compounds that had no critical constants

Status after the owner's digests of 2026-11-15 (DECISIONS D76, D77, D78). The papers are cited, never committed.
The values, with table and page, are in `data/literature/critical-constants.csv` and `acentric-factors.csv`; the
owner's notes are in `validation/literature/Q12-*.md`. A compound enters the database only with molar mass, Tc, Pc
and the acentric factor (D36).

- **17 of 18 have Tc and Pc.** Diethanolamine has none.
- **14 are in the database:** n-C13, n-C14, n-C16, n-C20, 1,3-butadiene, methylcyclopentane, methylcyclohexane,
  MDEA, MEA, sulfolane, CS2, and since D180 EG, DEG, TEG.
- **3 wait for an acentric factor:** acetylene, methanethiol, ethanethiol. No open primary
  vapour-pressure paper was found, and no class A normal boiling point for a Lee-Kesler estimate (D77).

## Sources (as cited in the owner's transcription)

| Compounds | Critical constants | Acentric factor |
|---|---|---|
| n-C13, n-C14, n-C16, n-C20 | Ambrose and Tsonopoulos, J. Chem. Eng. Data 40 (1995) 531-546 (IUPAC Part 2), Table 1 p. 532 | Ambrose and Walton, Pure Appl. Chem. 61 (1989) 1395, Table 1 (Wagner 2.5, 5), with the IUPAC Tc, pc |
| 1,3-butadiene | Tsonopoulos and Ambrose, J. Chem. Eng. Data 41 (1996) 645-656 (Part 6), Table 1 p. 646 | Scott, Meyers, Rands, Brickwedde and Bekkedahl, J. Res. NBS 35 (1945) 39, Eq. 4 |
| acetylene | the same, Table 1 p. 646 | none yet: the measurement is Ambrose and Townsend, Trans. Faraday Soc. 60 (1964) 1025 (not obtained); NIST's fit gives 0.1894, a cross-check only |
| methylcyclopentane, methylcyclohexane | Daubert, J. Chem. Eng. Data 41 (1996) 365-372 (Part 5), Table 1 p. 366 | Willingham, Taylor, Pignocco and Rossini, J. Res. NBS 35 (1945) 219, Table 3 (Antoine), via a Wagner fit through the IUPAC critical point |
| EG, DEG, TEG | Kudchadker, Ambrose and Tsonopoulos, J. Chem. Eng. Data 46 (2001) 457-479 (Part 7), Table 1 p. 458; DEG and TEG: Nikitin 2018 instead (D180) | our Wagner fits to measured vapour pressures of the ThermoML archive and Krieger 2018 (D180, `data/tools/d180_glycols.py`); Ambrose and Hall 1981 and Steele et al. 2002 not obtained |
| methanethiol, ethanethiol | Tsonopoulos and Ambrose, J. Chem. Eng. Data 46 (2001) 480-485 (Part 8), Table 1 p. 481 | none yet: Osborn and Douslin, J. Chem. Eng. Data 11 (1966) 502, not obtained |
| MDEA | VonNiederhausern, Wilson and Giles, J. Chem. Eng. Data 51 (2006) 1990-1995, Table 2 Section A p. 1991 | the same paper, Table 7 vapour pressure |
| sulfolane | Steele, Chirico, Knipmeyer and Nguyen, J. Chem. Eng. Data 42 (1997) 1021-1036, Table 5 p. 1028 (estimated set) | the same, Table 5 Wagner equation (0.5234 as printed) |
| CS2 | Seshadri, Viswanath and Kuloor, J. Indian Inst. Sci. 50(4) (1968) 295, Table I p. 296 | the same, eq. 1 |
| MEA | Herrig, Dissertation, Ruhr-Universitat Bochum 2018, Table 5.6 p. 102 (Tc measured by Teja and Rosenthal 1991) | the same (EOS set, 0.573) |
| DEA | none: Nikitin et al., Fluid Phase Equilib. 2025 (pulse heating), not obtained | - |

Part 9 of the IUPAC series (Marsh 2006, C-H-N compounds) does not include the alkanolamines; CS2 and sulfolane are
in neither Part 7 nor Part 8.

## Molar mass

Molar masses are computed from the formula with the IUPAC abridged standard atomic weights, CIAAW 2024
(`data/atomic_weights/ciaaw-abridged-2024.csv`), as for every compound in the database (D78). Wikidata (P274, by
CAS) only identifies the formula where NASA thermo.inp does not have the compound. `data/q12_molar_mass.csv`
(`data/tools/q12_molar_mass.py`) lists them. For MEA it gives 61.084; Herrig gives 61.0831, and the
difference is the rounding of the abridged weights (+15 ppm).

## Still open: ideal-gas Cp, heat of formation and entropy

(Since D78: MEA has its Cp from Herrig, D86; EG from Chao 1986, DEG and TEG estimated, D180.) 15 of the 18 have no ideal-gas Cp, Hf or S from NASA thermo.inp or CoolProp: n-C13, n-C14, n-C16, n-C20,
methylcyclopentane, methylcyclohexane, EG, DEG, TEG, MEA, DEA, MDEA, methanethiol, ethanethiol, sulfolane. The
sources proposed are in DECISIONS D78; none is used before the owner rules.
