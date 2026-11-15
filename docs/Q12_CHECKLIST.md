# Q12 checklist: the 18 compounds without critical constants

**Status (owner's digest, 2026-11-15; D76):**
- **16 of the 18 have Tc and Pc** from the papers (`data/literature/critical-constants.csv`).
- **In the database:** methyl diethanolamine, sulfolane and carbon disulfide, with an acentric factor from each
  paper's vapour-pressure equation.
- **Waiting for an acentric factor:** the 13 IUPAC compounds (proposal in D76).
- **No critical constants yet:** monoethanolamine and diethanolamine.
- The part numbers below were confirmed by the owner from the papers. The original checklist follows, unchanged.

Owner's plan (2026-11-15): the critical constants come from the IUPAC series "Vapor-Liquid Critical Properties of
Elements and Compounds" in J. Chem. Eng. Data. **Glycols and amines first.** A compound enters the database only
with molar mass, Tc, Pc and the acentric factor (D36). The PDFs are cited, never committed.

**Every part number and author below is the owner's mapping from memory: to be confirmed from the paper.** Nothing
here is a citation yet.

| Part, as remembered (to be confirmed from the paper) | Subject, as remembered |
|---|---|
| Part 2 (Ambrose and Tsonopoulos 1995, to be confirmed) | normal alkanes |
| Part 5 (to be confirmed) | branched alkanes and cycloalkanes |
| Part 6 (to be confirmed) | unsaturated aliphatic hydrocarbons |
| Part 7 (to be confirmed) | oxygen compounds other than alkanols |
| Part 8 (to be confirmed) | organic sulfur compounds |
| Part 9 (to be confirmed) | organic nitrogen compounds |

## What to screenshot for each compound

1. The table row with Tc, Pc and Vc (and the uncertainty columns if the table has them).
2. The table number and the page, and the paper's title block (authors, year, volume, first page), so the citation
   is read from the paper, not from this list.
3. If the paper recommends a value in the text instead of the table (some compounds decompose before reaching the
   critical point), the paragraph that says so.

## The 18 compounds (order: glycols and amines first)

Missing fields: from `data/components.csv`. Molar mass: computed now from the formula (below).

| # | Compound | CAS | Missing | Candidate part (to be confirmed) |
|---|---|---|---|---|
| 1 | Ethylene glycol (MEG) | 107-21-1 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 7 |
| 2 | Diethylene glycol (DEG) | 111-46-6 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 7 |
| 3 | Triethylene glycol (TEG) | 112-27-6 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 7 |
| 4 | Monoethanolamine (MEA) | 141-43-5 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 9 |
| 5 | Diethanolamine (DEA) | 111-42-2 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 9 |
| 6 | Methyl diethanolamine (MDEA) | 105-59-9 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 9 |
| 7 | n-Tridecane | 629-50-5 | Tc, Pc, Vc, omega, ideal-gas Cp, Hf, S | Part 2 |
| 8 | n-Tetradecane | 629-59-4 | Tc, Pc, Vc, omega, ideal-gas Cp, Hf, S | Part 2 |
| 9 | n-Hexadecane | 544-76-3 | Tc, Pc, Vc, omega, ideal-gas Cp, Hf, S | Part 2 |
| 10 | n-Eicosane | 112-95-8 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 2 |
| 11 | Methylcyclopentane | 96-37-7 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 5 |
| 12 | Methylcyclohexane | 108-87-2 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 5 |
| 13 | 1,3-Butadiene | 106-99-0 | Tc, Pc, Vc, omega, Tb | Part 6 |
| 14 | Acetylene | 74-86-2 | Tc, Pc, Vc, omega, Tb | Part 6 |
| 15 | Methyl mercaptan | 74-93-1 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 8 |
| 16 | Ethyl mercaptan | 75-08-1 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 8 |
| 17 | Carbon disulfide | 75-15-0 | Tc, Pc, Vc, omega, Tb | Part 8 |
| 18 | Sulfolane | 126-33-0 | Tc, Pc, Vc, omega, Tb, ideal-gas Cp, Hf, S | Part 8 (a sulfone; to be confirmed) |

Note: ideal-gas Cp, Hf and S are missing for 15 of the 18 (not in NASA thermo.inp or CoolProp). The IUPAC series
does not give them. That gap is separate from Q12 and needs its own source; it is listed here so it is not
forgotten.

## Molar mass (filled now; class A, DATA_SOURCES section 3)

`data/q12_molar_mass.csv`, written by `data/tools/q12_molar_mass.py`.
- **Formula:** NASA thermo.inp's where the compound is in it (1,3-butadiene, acetylene, CS2). Otherwise Wikidata's
  chemical formula (P274, CC0), on the item that carries the compound's CAS number; the item is recorded.
- **Atomic weights:** the table the build already uses, from the monatomic gases of NASA thermo.inp
  (`data/components.sources.json`). Nothing typed in.
- **Mass:** the build's own `formula_mass`.
- **CAS check:** each formula matches its compound's name, which also confirms the CAS numbers that
  `component_list.csv` marks "typed from memory".

| Compound | Formula | M, kg/kmol | Formula from |
|---|---|---|---|
| Ethylene glycol | C2H6O2 | 62.0678 | Wikidata Q194207 |
| Diethylene glycol | C4H10O3 | 106.1204 | Wikidata Q421902 |
| Triethylene glycol | C6H14O4 | 150.1730 | Wikidata Q420630 |
| Monoethanolamine | C2H7NO | 61.0831 | Wikidata Q410387 |
| Diethanolamine | C4H11NO2 | 105.1356 | Wikidata Q418437 |
| Methyl diethanolamine | C5H13NO2 | 119.1622 | Wikidata Q252344 |
| n-Tridecane | C13H28 | 184.3614 | Wikidata Q150788 |
| n-Tetradecane | C14H30 | 198.3880 | Wikidata Q150808 |
| n-Hexadecane | C16H34 | 226.4412 | Wikidata Q150843 |
| n-Eicosane | C20H42 | 282.5475 | Wikidata Q150925 |
| Methylcyclopentane | C6H12 | 84.1595 | Wikidata Q412979 |
| Methylcyclohexane | C7H14 | 98.1861 | Wikidata Q419330 |
| 1,3-Butadiene | C4H6 | 54.0904 | NASA thermo.inp |
| Acetylene | C2H2 | 26.0373 | NASA thermo.inp |
| Methyl mercaptan | CH4S | 48.1075 | Wikidata Q409309 |
| Ethyl mercaptan | C2H6S | 62.1340 | Wikidata Q407918 |
| Carbon disulfide | CS2 | 76.1407 | NASA thermo.inp |
| Sulfolane | C4H8O2S | 120.1701 | Wikidata Q416239 |

The values go into `data/components.csv` together with Tc, Pc and omega, when a compound can enter the database.
DATA_SOURCES names "IUPAC standard atomic weights, one table with its year"; the build has in fact used NASA's
table since M1 (C 12.0107, H 1.00794, O 15.9994, N 14.0067, S 32.065). Editions differ by less than 0.05 %, the
build's molar-mass check (D57).

## Acentric factor: proposal, for the owner to choose (not chosen)

The IUPAC reviews give Tc, Pc and Vc, not omega. omega = -log10(Psat(0.7 Tc) / Pc) - 1 needs a vapour pressure at
Tr = 0.7. Two routes:

- **(a) Primary literature:** a vapour-pressure equation from a paper that covers Tr = 0.7, evaluated with the
  IUPAC Tc and Pc. Class A, graded verified once two sources agree (D37). It needs a paper per compound, still to
  be found: none is named here.
- **(b) The engine's estimate:** Lee-Kesler (M1-10, `fs_components::characterise` with the given Tc and Pc), from
  the normal boiling point. Graded Estimated, with a warning on every result that uses the compound.
  - **Limit:** 14 of the 18 have no Tb either; only n-C13, n-C14 and n-C16 have one (Wikidata). For the other 14,
    (b) needs a Tb source first.

Proposed, for the owner to rule on: (a) where the owner's papers or an open source give a vapour pressure at
Tr = 0.7 (glycols and amines first, where estimates are least reliable: they are strongly polar and
hydrogen-bonded); (b) only for the n-alkanes C13 to C20, where Lee-Kesler is closest to its fitted range. Every
(b) value graded Estimated, with a warning. **Nothing is chosen until the owner rules.**
