# Flowstead Engine: data sources and licences

Rule: every constant the engine ships has a recorded source and a licence that allows commercial use. The build
fails on a value without a source (`crates/components/build.rs`, ARCHITECTURE 4.3). Anything that needs a paid
licence is listed in section 5 and is not used until the owner decides.

This is an engineering record, not legal advice. Section 6 lists what a lawyer should confirm before the first
commercial release.

## 1. How a value is recorded

`data/SOURCES.toml`, one entry per source (the build refuses unknown fields):

```toml
[sources.setzmann-wagner-1991]
citation = "Setzmann, U., Wagner, W. ... J. Phys. Chem. Ref. Data 20 (1991) 1061-1155"
kind = "journal"            # journal | book | release | dataset | software | owner-readout
licence_class = "A"         # A | B (with owner_approved = "<decision>") | owner-exception
licence = "published scientific data; cite"
obtained = "CoolProp 8.0.0 (MIT licence), fluid Methane"   # where the digits were actually copied from
url = "https://doi.org/10.1063/1.555898"
accessed = "2026-11-13"
```

`data/compounds/methane.toml`, every value with its unit and source id:

```toml
name = "Methane"
cas = "74-82-8"
formula = "CH4"
aliases = ["C1", "CH4"]
family = "paraffin"

[tc]
value = 190.564
unit = "K"
source = "setzmann-wagner-1991"
note = "optional"
```

Required: `molar_mass`, `tc`, `pc`, `omega`. Optional: `vc`, `tb`, `tm`, `dipole`, `hf_ig_298`, `gf_ig_298`,
`s_ig_298`, `s_ig_datum_hysys`, `std_liquid_density`, `cp_ig` (form `polynomial`, `planck-einstein` or `aly-lee`).
Accepted units per property and every refusal rule: `crates/components/build/datafile.rs` (DECISIONS D34).

Two things are recorded separately on purpose: the scientific source (who measured or published the value) and
where the digits were obtained (which file, with which licence). Both must be acceptable.

## 2. Licence classes

| Class | Examples | Use |
|---|---|---|
| A. Free to use with citation | IAPWS releases; CODATA values; IUPAC atomic weights; journal articles' equations and coefficients; MIT / BSD / Apache datasets and code | yes |
| B. Free to read, redistribution terms need a decision | NIST Standard Reference Data (WebBook SRD 69, JANAF); values in textbooks' appendices | as validation references with citation: yes. As shipped constants: prefer the primary literature; see section 5 |
| C. Paid or restricted | DIPPR 801, NIST REFPROP, Yaws' handbooks, API Technical Data Book, GPA standards, DECHEMA data series, Aspen and HYSYS databanks | not used. Flagged in section 5 |
| D. Copyleft | DWSIM (GPL-3.0) and its databases, ChemSep database as shipped with DWSIM, any GPL / LGPL project | never opened, never used |

## 3. Plan by property

| Data | Primary source (class) | Obtained from | Notes |
|---|---|---|---|
| Molar mass | IUPAC standard atomic weights (A), computed from the formula: CIAAW, Abridged Standard Atomic Weights 2024 (based on Prohaska et al., Standard atomic weights of the elements 2021, Pure Appl. Chem. 94 (2022) 573-600, with the 2024 revisions) | `data/atomic_weights/ciaaw-abridged-2024.csv` (read from ciaaw.org, 2026-11-15), applied by `data/tools/generate_compounds.py` (D78) | the formula from NASA thermo.inp or CoolProp, or, for a compound in neither, identified from its CAS number by Wikidata (P274); a fluid source's own molar mass is kept in `components.csv` as a cross-check only |
| Tc, Pc, Vc, acentric factor, triple point, normal boiling point | the reference equation of state paper of each fluid (A), e.g. Setzmann and Wagner 1991 (methane), Span and Wagner 1996 (CO2), Lemmon, McLinden and Wagner 2009 (propane), Buecker and Wagner 2006 (ethane, butanes), Span et al. 2000 (nitrogen), IAPWS-95 (water) | CoolProp fluid files (MIT) | covers about 50 of the 62 first compounds. For the rest (glycols, amines, mercaptans, CS2, heavier n-alkanes): critical-constant reviews in J. Chem. Eng. Data (Ambrose, Tsonopoulos and co-workers, 1995 onwards) (A); acentric factor computed from a cited vapour-pressure equation |
| Tc, Pc, Vc for compounds no reference equation covers (Q12, D76) | the IUPAC series "Vapor-liquid critical properties of elements and compounds", J. Chem. Eng. Data: Ambrose and Tsonopoulos 1995 (Part 2), Tsonopoulos and Ambrose 1996 (Part 6), Daubert 1996 (Part 5), Kudchadker, Ambrose and Tsonopoulos 2001 (Part 7), Tsonopoulos and Ambrose 2001 (Part 8); VonNiederhausern, Wilson and Giles, J. Chem. Eng. Data 51 (2006) 1990 (MDEA, measured); Steele, Chirico, Knipmeyer and Nguyen, J. Chem. Eng. Data 42 (1997) 1021 (sulfolane, estimated set); Seshadri, Viswanath and Kuloor, J. Indian Inst. Sci. 50 (1968) 295 (CS2) (all A: published values, cited) | `data/literature/critical-constants.csv`, the owner's transcription; the papers are not stored | acentric factor from the same paper's vapour-pressure equation at Tr = 0.7 where it has one (`data/tools/q12_omega.py`); otherwise the compound waits (no NIST, DIPPR or HYSYS value is shipped); HYSYS values are test inputs only (owner's ruling, D76) |
| Tc, Pc, Vc replacing a reference equation's (D149, rule R-C) | the IUPAC series as above: Ambrose and Tsonopoulos 1995 Table 1 p. 532 (n-heptane); Gude and Teja, J. Chem. Eng. Data 40 (1995) 1025, Table 1 p. 1027 (methanol, ethanol) (A); n-eicosane Vc estimated from Ambrose and Tsonopoulos 1995's C8-C16 Vc (quadratic in n, `data/tools/d149_constants.py`) | `data/literature/critical-overrides.csv` (page images, papers not stored); omega recomputed with the reference equation's vapour pressure | replaced when a value is more than 2 u from IUPAC or is an equation's computed rather than adopted critical point (D149) |
| Liquid viscosity of solvents and their solutions (D179) | measured points of the NIST/TRC ThermoML Archive, doi 10.18434/mds2-2422 (A), and Karunarathne et al. 2020 (A, CC BY 4.0) | `data/transport/solution-viscosity.csv`, **the project's own regression**; the points of the cases in `validation/literature/solution-viscosity/` with the DOI of each paper | scored on papers the fit had not seen; papers left out and failed limits in D179 |
| Dipole moment (D153) | Nelson, Lide and Maryott, NSRDS-NBS 10 (1967), section 7 table (A: US Government work, cited; the report is not stored) | `data/transport/nsrds-nbs10-dipoles.csv` (page images; page, row and accuracy class per value), applied by `data/tools/generate_compounds.py` | class A to C values and class S zeros only; bounds and Q values left empty; grade single source |
| Acentric factors for the Q12 compounds (D77) | Ambrose and Walton, Pure Appl. Chem. 61 (1989) 1395, Table 1 (n-C13, n-C14, n-C16, n-C20); Scott, Meyers, Rands, Brickwedde and Bekkedahl, J. Res. NBS 35 (1945) 39, Eq. 4 (1,3-butadiene); Willingham, Taylor, Pignocco and Rossini, J. Res. NBS 35 (1945) 219, Table 3 (methylcyclopentane, methylcyclohexane) (A: published values, cited; NBS papers are US government works); Herrig, Dissertation, Ruhr-Universitat Bochum 2018, Table 5.6 (monoethanolamine: Tc measured by Teja and Rosenthal 1991; pc, rho_c, omega from the EOS, one set) (A: open access) | `data/literature/`, `data/tools/q12_omega.py` | omega by its definition with the shipped (IUPAC) Tc and pc; NIST SRD values are cross-checks only (5.1); a Lee-Kesler estimate only with a cited class A normal boiling point (owner's ruling; none available yet) |
| Quantum-gas effective critical constants (H2, He) | Gunn, Chueh and Prausnitz, AIChE J. 12 (1966) 937, Eqs. 2 to 5, Table 1; restated in Chueh and Prausnitz, I&EC Fundam. 6 (1967) 492, Eqs. 18, 19 (A) | the paper (owner's copy, cited) | default on, HYSYS parity (D75) |
| Compressed-liquid densities of MEA and DEA (validation data) | Scholz and Span, Int. J. Thermophys. 42 (2021) 70, doi 10.1007/s10765-021-02808-x (A: CC BY 4.0) | `validation/literature/amine-density/` | test of COSTALD, pending the amines' critical constants (D76) |
| Crude viscosities (validation data, D162) | Environment and Climate Change Canada, Crude Oil and Petroleum Product Database, 2021 (A: Open Government Licence - Canada; contains information licensed under it) | `validation/literature/eccc-2021/`, eleven crudes, values as reproduced in NOAA's ADIOS database (EC records) | cases V073, V078. The rest of ADIOS has no licence file: used for aggregate statistics only, no record stored |
| k_ij test data | Gao et al., Fluid Phase Equilib. 74 (1992) 85, Table 1; Nishiumi, Arai and Takeuchi, Fluid Phase Equilib. 42 (1988) 43, Tables 1 to 8 (A: published values, cited) | `validation/literature/kij/` | test references for the correlations, not engine data (D63 addendum) |
| Ideal-gas Cp | ideal-gas part of the same reference equation (A) | CoolProp fluid files (MIT) | Planck-Einstein form, THERMO-DESIGN 6.1. Fallback: Aly and Lee 1981 coefficients from the paper; then polynomial coefficients from Poling, Prausnitz and O'Connell 2001 Appendix A (B: see 5.5) |
| Enthalpy of formation, Gibbs energy of formation, absolute entropy (ideal gas, 298.15 K) | CODATA Key Values for Thermodynamics (Cox, Wagman, Medvedev 1989) (A); Active Thermochemical Tables, Argonne National Laboratory (A, cite version); TRC / API 44 values as reprinted in the open literature | the publications | absolute entropy on 1 bar. HYSYS's basis check: VALIDATION V006 |
| Vapour pressure (initial estimates, checks, not equilibria) | ancillary equations of the reference EOS (A); water: IAPWS-IF97 Region 4 (A) | CoolProp fluid files (MIT); IAPWS release | phase equilibria always come from the EOS |
| Saturated liquid density | COSTALD: Hankinson and Thomson 1979 with the characteristic volumes and SRK acentric factors tabulated in the paper (A); Rackett: Spencer and Danner 1972 (A); Yamada and Gunn 1973 estimate (A) | the papers | compounds missing from the paper's table: V* fitted to the reference-EOS saturated density at Tr = 0.7 and recorded as "fitted, this work" |
| One liquid density at 298.15 K, from which COSTALD's V* is solved (D169) | monoethanolamine: Han, Jin, Eimer, Melaaen 2012, doi 10.1021/je2010038; methyl diethanolamine: Muhammad et al. 2008, 10.1021/je800416y; propylene glycol: Li, Su, Wang 2007, 10.1021/je060496l (A, values from the NIST/TRC ThermoML archive); R134a: Tillner-Roth and Baehr 1994, by CoolProp 8.0.0; ethylene glycol: Zorebski et al. 2009, 10.1016/j.jct.2008.09.018; diethylene and triethylene glycol: Cwilinska et al. 2008, 10.1016/j.jct.2007.09.004 (D180) | the papers; `fs_thermo::density::ONE_DENSITY` |  |
| Compressed-liquid density (COSTALD pressure correction) | Default (D65, D70; HYSYS parity D25, identified from R11): Chueh and Prausnitz, AIChE J. 15(3) (1969) 471-472, Eqs. 5 (n = 9) and 6, evaluated with COSTALD's V* in place of vc and omega_SRK in place of omega (the engine's reading of HYSYS results, not the paper's statement), the Hankinson and Thomson 1979 mixture values (Tcm, V*m, omega_SRK,m), Ps the liquid's bubble pressure. Options: the same paper as published (vc, Pitzer omega; for mixtures mole-fraction averages, the engine's choice); Thomson, Brobst and Hankinson, AIChE J. 28 (1982) 671, as published (A) | the papers (owner's copies, checked by the owner, not stored) | a liquid of a two-phase flash is at its bubble pressure: no correction; a single-phase liquid gets the saturated density with a note until the bubble-pressure wiring in the stream (after M3-6) |
| Standard (ideal) liquid density at 60 F | compounds below their critical temperature at 60 F: COSTALD (Hankinson and Thomson 1979), saturated liquid at 60 F, from the engine's constants (A). The eight compounds supercritical at 60 F (methane, ethylene, N2, O2, Ar, H2, He, CO): owner-approved exception, section 7 (D26) | computed in the build from the database constants; owner's HYSYS readout | decision D21. No value from GPA 2145 |
| Binary interaction parameters, PR and SRK | Hydrocarbon pairs: Chueh and Prausnitz, AIChE J. 13 (1967) 1099, Eq. 12, exponent n a parameter, default n = 1 for HYSYS parity (D25; the paper's n = 3 is the option for paraffins); Gao et al., Fluid Phase Equilib. 74 (1992) 85 as an option. Pairs with N2, CO2, H2S: Nishiumi, Arai and Takeuchi, Fluid Phase Equilib. 42 (1988) 43, Eq. 17 to 19, Tables 9 and 10 with the corrections of D63 (two of the earlier "printing errors", group 6 d1 and Table 9 alkene-alkene, were scan quality: the values are as printed, D63 addendum). Water pairs: Soreide and Whitson 1992 (milestone 4) (all A: journal articles) | the papers (owner's copies, checked by the owner, not stored) | pairs not covered: 0, flagged; every pair shows its source or "default" in the `interactionParameters` API (D63) |
| Volume-shift parameters | Peneloux, Rauzy and Freze 1982 (SRK); Pedersen, Christensen and Shaikh, 3rd ed. 2024, Eqs. 4.46, 4.47, 4.49 (defined components); Eq. 5.6 (sign as required by Eq. 4.44 and the text on p. 130; the printed sign is inconsistent, owner's ruling D69) and, as an option, Eq. 5.9 with Eqs. 5.7, 5.8 for C7+ from the density at 15 C (D69; Eq. 5.7 attributed by the book to ASTM 1250-80, cited only as the book's equation) (A / B) | computed from Z_RA; C7+ from M and rho at 15 C | off by default (D8) |
| Pseudo-component correlations | Twu, C.H., Fluid Phase Equilib. 16 (1984) 137-150 (original seen: Eqs. 1 to 4, 8, 11 to 23). Lee, B.I., Kesler, M.G., AIChE J. 21 (1975) 510-527 and Riazi, M.R., Daubert, T.E., Ind. Eng. Chem. Res. 26 (1987) 755-759 (originals seen 2026-11-14, D53: Lee-Kesler Eqs. 17, 19; Riazi-Daubert Tables IV, V, VII; the MW constants in code are the API form as reprinted in Riazi (2005), Eq. 2.51, p. 55, not Table VII's; the API Technical Data Book itself has not been seen and is not cited, D54). **Original not seen; taken from the sources at right:** Kesler, M.G., Lee, B.I., "Improve prediction of enthalpy of fractions", Hydrocarbon Processing 55(3), March 1976, 153-158; Riazi, M.R., Daubert, T.E., "Simplify property predictions", Hydrocarbon Processing 59(3), March 1980, 115-116; Edmister, W.C., "Applied hydrocarbon thermodynamics, Part 4: Compressibility factors and equations of state", Petroleum Refiner 37(4), April 1958, 173-179 (all A: published equations) | [WB] Whitson, C.H., Brulé, M.R., Phase Behavior, SPE Monograph 20, SPE, Richardson, 2000, chapter 5 (monograph p. 12 to 15). [R05] Riazi, M.R., Characterization and Properties of Petroleum Fractions, ASTM MNL50, 2005, chapter 2 (p. 56 to 65). [D2] DESIGN II General Reference Guide, WinSim Inc., ChemTran: Edmister Acentric Factor Option (v16 p. 220; p. 240 in the copy read). [J12] Jamialahmadi, M., Zangeneh, H., Hosseini, S.S., Pet. Sci. 9 (2012) 370-378. Kesler-Lee MW, Tc, Pc, omega: WB Eqs. 5.46, 5.52, 5.56, 5.61 and R05 Eqs. 2.54, 2.69, 2.70, 2.107. Lee-Kesler omega: WB 5.60, R05 2.105, J12 Eq. 5. Edmister: WB 5.62, D2. Kesler-Lee ideal-gas Cp (original not seen): Chang, Pashikanti and Liu, Refinery Engineering (Wiley-VCH, 2012) p. 39, Eqs. 1.27 to 1.34, and R05 p. 243, Eq. 6.72 (D56). Riazi-Daubert 1980 Vc: WB 5.64, R05 2.98. Riazi-Daubert 1987 Tc, Pc: R05 2.65, 2.66, J12 Table 1; MW: R05 2.51 (API-modified constants, one witness) Option (D69): Pedersen, Christensen and Shaikh, 3rd ed. 2024, Eqs. 5.1 to 5.5 with Table 5.3 (SRK set: Pedersen, Blilie, Meisingset 1992; PR set: Pedersen, Milter, Sorensen 2004; as the book reprints them), from M and the density at 15 C | the method is recorded on each hypothetical. Every constant agrees between its two sources (DECISIONS D47, D48). Copies of the books are not in the repository. PetroWiki (CC BY-SA) was named as a source but `petrowiki.spe.org` now redirects to onepetro.org and was not read; DWSIM's code was not read (D17 stands) |
| Structure-based estimates | Joback and Reid 1987 group table (A) | the paper | groups identified by name, not by another program's numbering |
| Viscosity | Chung, Ajlan, Lee and Starling 1988; Lee, Gonzalez and Eakin 1966; Lohrenz, Bray and Clark 1964; Pedersen et al. corresponding states (A) | the papers | |
| Thermal conductivity | Chung et al. 1988; Ely and Hanley 1983 (A) | the papers | |
| Hydrocarbon-liquid thermal conductivity, Rice-Teja reference library (D148) | Teja and Rice, Chem. Eng. Sci. 36 (1981) 417. References, each with the equation of state its correlation was fitted with: methane and ethane, Friend, Ely and Ingham, JPCRD 18 (1989) 583 and Friend, Ingham and Ely, JPCRD 20 (1991) 275 (32-term Schmidt-Wagner EOS of each paper); propane, Marsh, Perkins and Ramires 2002 with Lemmon, McLinden and Wagner 2009; n-butane, Perkins, Ramires, Nieto de Castro and Cusco, J. Chem. Eng. Data 47 (2002) 1263, with Younglove and Ely, JPCRD 16 (1987) 577 (MBWR); n-hexane and n-heptane, Assael et al. 2013 with Span and Wagner 2003; n-octane, n-nonane, n-decane, Huber and Perkins 2005 with Span and Wagner 2003 and Lemmon and Span 2006; n-dodecane, Huber, Laesecke and Perkins 2004 with Lemmon and Huber 2004; benzene, Assael et al. 2012 with Thol et al. 2012; toluene, Assael et al. 2012 with Lemmon and Span 2006; ethylbenzene, o-, m- and p-xylene, Mylona et al. 2014 with Zhou, Wu and Lemmon 2012 (all A: journal articles) | the papers (owner's and coordinator's copies, read as page images, not stored); coefficients transcribed in `crates/transport/src/rice_teja/`, each with its page and table | **Methane, Friend et al. 1989 eq 16 (p. 597): the printed "otherwise" value of the reduced saturated-vapour density, delta_sigma* = 11, is a misprint; the engine uses 1 (D148 Q-RT9).** Evidence: the paper's own Table A3 (pp. 632-637): all 278 single-phase rows reproduce rho, eta and lambda to half a unit with 1; with 11, 213 rows fail, by up to 74 mW/(m K); every liquid row implies 1.000; and rho_sigma_v/rho_c tends to 1 at Tc, so 1 is the value continuous with the saturated branch. A misprint correction fixed by the paper's own table, not a fit. Each reference is verified to half a unit against its paper's tables, or CoolProp 8.0.0 where the paper prints none (D148) |
| Surface tension | Macleod-Sugden with parachors from Quayle 1953; Weinaug and Katz 1943 (A) | the papers | |
| Water and steam | IAPWS-95, IAPWS-IF97, IAPWS 2008 viscosity, IAPWS 2011 thermal conductivity, IAPWS 2014 surface tension (A) | iapws.org releases | |
| GERG-2008 | Kunz and Wagner, J. Chem. Eng. Data 57 (2012) 3032 (A) | the paper; cross-check against CoolProp (MIT) | milestone 8 |
| Hydrates | van der Waals and Platteeuw 1959; Parrish and Prausnitz 1972; Munck, Skjold-Jorgensen and Rasmussen 1988 (A) | the papers | |
| Pipe fittings | Hooper, The two-K method predicts head losses in pipe fittings, Chem. Eng. 88 (Aug. 24, 1981) 96-100; Darby, Correlate pressure drops through fittings, Chem. Eng. 106 (July 1999) 101-104 (A: published articles) | the articles | not Crane TP-410 (purchased) and not the table in Flowstead's contract, which mirrors DWSIM's. The contract's fitting ids are mapped to the articles' fitting types; an id with no counterpart returns a reason, not a number |
| Relief and depressuring | sizing equations from the open literature (textbooks and papers that state them); no value, table or worked example from API 520 / 521 enters the repository (D21) | to be listed in the milestone 8 design session | validation by HYSYS values from the owner and by hand calculation. If a needed number exists only in the standard, ask the owner before stopping |

## 4. The first compounds (milestone 1)

62 compounds. Names are the ones Flowstead's app already sends; aliases cover common spellings.

- Light gases and inorganics (12): Hydrogen, Helium, Nitrogen, Oxygen, Argon, Carbon monoxide, Carbon dioxide,
  Hydrogen sulfide, Sulfur dioxide, Carbonyl sulfide, Ammonia, Water.
- Paraffins (19): Methane, Ethane, Propane, Isobutane, N-butane, Isopentane, N-pentane, Neopentane, N-hexane,
  N-heptane, N-octane, N-nonane, N-decane, N-undecane, N-dodecane, N-tridecane, N-tetradecane, N-hexadecane,
  N-eicosane.
- Olefins and acetylene (6): Ethylene, Propylene, 1-butene, Isobutene, 1,3-butadiene, Acetylene.
- Naphthenes (4): Cyclopentane, Methylcyclopentane, Cyclohexane, Methylcyclohexane.
- Aromatics (6): Benzene, Toluene, Ethylbenzene, o-Xylene, m-Xylene, p-Xylene.
- Alcohols and glycols (5): Methanol, Ethanol, Ethylene glycol, Diethylene glycol, Triethylene glycol. (The glycols: critical point IUPAC Part 7 or Nikitin 2018, omega and Tb from our own Wagner fits to measured vapour pressures, Cp from Chao 1986, for two of them estimated by additivity; D180.)
- Amines (3): Monoethanolamine, Diethanolamine, Methyl diethanolamine.
- Sulfur compounds (3): Methyl mercaptan, Ethyl mercaptan, Carbon disulfide.
- Refrigerants and others (4): R134a, Propylene glycol, Sulfolane, Nitrous oxide.

Status 2026-11-13 (task M1-5, DECISIONS D36): the TOML files are generated from `data/components.csv` (section 8)
by `data/tools/generate_compounds.py`; 44 of the 62 are in the database; the coverage table and the 18 gaps are in
`docs/DATA_COVERAGE.md`. The CAS numbers of the 18 compounds CoolProp does not have were typed from memory as
identity keys and are marked to be verified against Wikidata (`data/tools/component_list.csv`, column
`cas_origin`); on 2026-11-14 each was found on the Wikidata item whose English label or alias is the compound's
name (`data/components_check.md`, D57). A missing property is
allowed; a property without a source is not. Compounds whose data cannot be completed from class A sources are
reported to the owner with what is missing, not filled from a class C source.

## 5. Flags for the owner

Nothing in this section is used until the owner decides.

### 5.1 NIST Standard Reference Data (WebBook, JANAF tables)

The owner's brief allows "NIST public data with citation". Most US government works are public domain, but NIST
Standard Reference Data are an exception: under the Standard Reference Data Act NIST may hold copyright in them,
and the WebBook (SRD 69) carries a copyright notice. Plan: use NIST values freely as **validation references**
(comparison, with citation), and take **shipped constants** from the primary literature the WebBook itself cites
(the reference-EOS papers), which is what section 3 does. Decision needed only if the owner wants to ship values
that exist nowhere but in an SRD product.

### 5.2 DIPPR 801, Yaws, REFPROP, Aspen / HYSYS databanks

Paid or proprietary. Not used. Note for awareness: several open datasets (including parts of Caleb Bell's
`chemicals` and `thermo`, which are MIT-licensed as software) redistribute tables that originate in handbooks
such as Yaws' or the CRC Handbook. The MIT licence of the package does not settle the rights in those tables.
Therefore a value is taken from such a package only when its primary source is identified and is class A; the
package is then recorded as "obtained from".

### 5.3 Paid standards: decided (owner, 2026-11-13, DECISIONS D21)

No value from a paid standard enters the repository: not GPA 2145, not API 520 / 521, not the API Technical Data
Book, not Crane TP-410, not the GPSA Engineering Data Book. When something seems to need one, the route is a
published paper, NIST, IAPWS, or a value the owner reads from HYSYS, and the owner is asked before work stops on
it. Section 3 has been changed accordingly (pipe fittings, standard liquid densities, relief).

### 5.4 Published procedures that also appear in paid books

Correlations published in journals (Lee-Kesler, Riazi-Daubert, Twu, COSTALD, Passut-Danner and so on) are taken
from the journal article, never from the Data Book or Engineering Data Book that reprints them.

When the journal article cannot be obtained (owner, 2026-11-14; DECISIONS D47), the equations are checked against
two independent secondary sources that cite the original (textbooks or monographs, never the API Technical Data
Book or another class C source), every coefficient compared, unit conversions between the two verified. The
original is cited first and the secondary sources with their equation numbers beside it, in this file and in the
code. Copies of the secondary sources are not stored in the repository. Applied so far: Kesler and Lee (1976),
Hydrocarbon Process. 55(3) 153-158, and Riazi and Daubert (1980), Hydrocarbon Process. 59(3) 115-116, checked
against Whitson and Brulé (2000) and Riazi (2005); Edmister (1958) against Whitson and Brulé and the DESIGN II
guide. The citation form is "original not seen; taken from [source, equation or page]" with the full original
reference (owner, 2026-11-14, D48). If two sources disagree the constant stays flagged and the owner is told.

Liquid density and volume shift (D49, D51): Hankinson and Thomson, AIChE J. 25 (1979) 653 (equations, Table 2;
Table 6 per compound, committed as `data/liquid_density/hankinson-thomson-1979-table6.csv` from the owner's
transcription, source id `hankinson-thomson-1979`); Thomson, Brobst and Hankinson, AIChE J. 28 (1982) 671; Peneloux,
Rauzy and Freze, Fluid Phase Equilib. 8 (1982) 7; Spencer and Danner, J. Chem. Eng. Data 18 (1973) 230 (owner's
transcription); Jhaveri and Youngren, SPE Reservoir Engineering 3 (1988) 1033 (owner's transcription); Pedersen,
Christensen and Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed., CRC Press, 2024, Eqs. 4.46, 4.47,
4.49 (owner's transcription; the book is read, never copied); section 4.4 p. 108 (PR78 limit 0.49) and section
5.1.2 pp. 128 to 131 (C7+ shift Eqs. 5.6 to 5.9; C7+ correlations Eqs. 5.1 to 5.5 with Table 5.3, an option for
pseudo-components; Table 5.4 test fluid in `validation/fluids/`), owner's screenshots of 2026-11-15 (D69). Plus-fraction characterisation (D152): Table 2.3 (p. 27, SCN molar masses to C45, Katz and Firoozabadi 1978 as the book reprints it) and Table 5.6 (p. 135, generalized SCN densities) in `data/petroleum/`, source id `pedersen-2024-characterisation`, transcribed from the page images of the owner's copy (2026-12-08); Tables 3.6, 5.8, 5.9, 5.11 and 5.12 as validation fluids in `validation/fluids/`. Wikidata (CC0) was tried for the 18 missing
compounds on 2026-11-14: it has no critical-temperature or critical-pressure property (D51; confirmed
2026-11-15, no property label contains "critical", D58).

Water alpha of Peng-Robinson (D29, D53, D54): the constants 1.0085677 and 0.82154 are from Peng and Robinson (1980),
Eq. 6. The temperature at which the engine switches to the general form by default (Tr = 0.85) is derived from
HYSYS results the owner ran (56 saturation points, VALIDATION 8.5). It is not taken from HYSYS's code or
documentation, neither of which was read. The paper's own switch (sqrt(Tr) = 0.85) is available as an option.

### 5.5 Textbook appendices (Poling, Prausnitz and O'Connell; Reid, Prausnitz and Poling)

The property tables in these books are compilations. Individual values are facts drawn from the literature, but a
compilation can carry its own rights (in the EU, database rights). Plan: use them as a locator and take each value
from the primary reference the appendix cites, or from a class A source. Use the textbook value directly only as a
last resort, flagged in the compound's file, after the owner agrees. One such request is now open (DECISIONS
D24): ideal-gas heats of formation from Reid, Prausnitz and Poling (1987) Appendix A, because HYSYS's absolute
enthalpies are reproduced only with the values HYSYS itself uses and those appear to be the same tabulation.

### 5.6 CoolProp

MIT licence (code and fluid files). Used in two ways: as the place the reference-EOS constants and ideal-gas
terms are copied from (with the paper as the scientific source), and as a tool to generate validation references
(`validation/reference/`). It is not linked into the engine. The MIT notice is reproduced in
`THIRD_PARTY_NOTICES.md` when the first value copied from its files lands.

### 5.7 Flowstead's own repository

`HazemMancy/Flowstead` is public under GPL-3.0-or-later and its engine is DWSIM. From it this project uses only:
the JSON contract (re-declared), the unit test vectors, the benchmark inputs and recorded results (as black-box
numbers). The owner confirmed sole authorship and gave permission on 2026-11-13 (DECISIONS D15); the files are in
`reference/flowstead/`. Not used from it:
the compound catalogue (`shared/compounds/catalogue.json` is exported from DWSIM's databases), the pipe-fitting
table, the engine patches, the worker source and anything under `engine/` other than the contract types.

## 6. For the lawyer before commercial release

1. Reuse of the Flowstead contract, test vectors and benchmark files in a proprietary product (5.7).
2. Status of numeric constants copied from journal articles and from MIT-licensed data files (sections 3, 5.6).
3. NIST SRD (5.1) and textbook compilations (5.5) if any such value ends up shipped.
4. Clean-room statement: process and records that show no GPL code was copied or translated (DECISIONS D1, D17).
5. Shipping per-compound conventions read from HYSYS (section 7).

## 7. Owner-supplied HYSYS reference values

Values the owner reads from his licensed HYSYS and sends. Recorded in `docs/VALIDATION.md` section 8 with date and
case, raw files in `validation/hysys/<date>-<batch>/raw/`. They are test references and test inputs, never engine
constants (owner, 2026-11-13; DECISIONS D25). Two uses, kept apart:

| Use | What | Where it lives |
|---|---|---|
| HYSYS heat of formation and entropy datum (HYSYS parity, D27, D31) | Owner exceptions: batch 1 (6 compounds) and batch 2 R7 (38 compounds, D66 item 4): heat of formation as read, cited "HYSYS V15 readout, batch 2 (R7)"; entropy datum derived from the R7 polynomial by the D28 formula, cited "derived from HYSYS V15 batch 2 R7 coefficients (D66), checked against R8" | `data/SOURCES.toml` ids owner-hysys-v15-batch1, owner-hysys-v15-batch2 | the literature values stay selectable (`ReferenceSet::Literature`) |
| Test references and test inputs | stream results; component constants and k_ij typed into a case so the equations can be compared like for like | `validation/cases/` only |
| Owner-approved exceptions (shipped) | listed in the table below; nothing else | `data/`, source id `owner-hysys-v15-batch1` |

HYSYS's databank is not copied wholesale: constants that have a published source (critical constants, heat
capacities, interaction parameters) come from that source. Whether a list of per-compound conventions read from
HYSYS may ship in a commercial product is on the list for the lawyer (section 6, item 5).

### 7.1 Owner-approved exceptions to "test references only"

Source id `owner-hysys-v15-batch1`: Aspen HYSYS V15 (41.0.0.842) readout by the owner, batch 1, 2026-11-13
(`validation/hysys/2026-11-13-batch1/raw/batch1-filled.csv`). Cited as "HYSYS V15 readout, batch 1". Only these
values may use it; the build enforces the list.

| Property | Compounds | Decision | Why no public source |
|---|---|---|---|
| Ideal liquid density at 60 F | methane 299.39401, ethylene 383.22601, nitrogen 806.37402, oxygen 1137.6801, argon 1370.1801, hydrogen 69.859100, helium 124.06400, carbon monoxide 799.38800 kg/m3 | D26 | conventions for compounds with no liquid at 60 F; no open-licence tabulation found; no stated rule reproduces them |
| Ideal-gas entropy datum, s_ig(298.15 K, 1 kPa) | methane 221.91680, ethane 233.74541, propane 200.29440, water 212.08158, nitrogen 186.48370, CO2 210.88068 kJ/(kgmole K); other compounds from batch 2 (R8) | D31 | HYSYS's datum is defined only by its own Cp polynomial (VALIDATION 8.5) |
| Ideal-gas heat of formation at 25 C | methane -74900.000, ethane -84738.000, propane -103890.00, water -241814.00, nitrogen 0.00000000, CO2 -393790.00 kJ/kgmole | D27 | HYSYS parity needs HYSYS's own values; the compilation they come from is not verified against a copy |

The lawyer's item 5 (section 6) applies to this table.

## 8. Component data table `data/components.csv` (owner's instruction, 2026-11-13; DECISIONS D35)

One row per component, keyed by CAS number; every value with its own `_source` and `_licence` column. Built by
`data/tools/build_components.py`, which fetches each source, records its version in
`data/components.sources.json`, and can be re-run; no value is typed by hand (the only hand-written input,
`data/tools/component_list.csv`, holds identity keys: name, CAS, and the name each source uses). Scope now: the 18
components of HYSYS batch 1 and R6; later the full list.

| Priority | Source | Used for | Version recorded | Licence |
|---|---|---|---|---|
| 1 | NASA Glenn thermodynamic database: `data/thermo.inp` of github.com/nasa/cea; McBride, Zehe and Gordon, NASA TP-2002-211556 (2002), with the 2021 range updates noted in the file | ideal-gas Cp (NASA 9-coefficient form, all ranges), heat of formation at 298.15 K (record header), absolute entropy at 298.15 K and 1 bar (from the coefficients), formula; molar mass where no fluid source has one | git commit and date (2f79a64, 2026-09-25) | US Government work, public domain in the US (17 U.S.C. 105); the repository is Apache-2.0 (copyright notice and NOTICE to be kept: `THIRD_PARTY_NOTICES.md`) |
| 2 | IAPWS R6-95(2018), IAPWS-95 (Wagner and Pruss 2002) | water: molar mass, critical constants, acentric factor, normal boiling point | release id; evaluated with CoolProp (version recorded) | IAPWS releases: free to use with citation |
| 3 | CoolProp (Bell et al., Ind. Eng. Chem. Res. 53 (2014) 2498) and the reference equations it implements (each row names its EOS) | its fluids: molar mass, Tc, Pc, Vc, acentric factor, normal boiling point | package version (8.0.0) | MIT |
| 4 | Wikidata, SPARQL endpoint query.wikidata.org | what 1 to 3 lack (now: acetylene's Tc, Pc, Tb); properties found by English label, values normalised to SI by Wikidata, median of statements | query date | CC0 1.0 |
| 5 | open-access papers (CC-BY) | where needed; none used yet | | CC-BY |
| check only | NIST Chemistry WebBook (webbook.nist.gov), phase-change and gas-phase thermochemistry pages | spot checks of six compounds, each cited with its URL in `data/components_check.md`; never copied into the table; pages cached locally only (`data/tools/.cache/`, not committed) | page URL, run date | NIST SRD: used for comparison with citation (section 5.1) |

Notes:
- The NASA coefficients are dimensionless; the gas constant they were made with is derived from the file itself:
  8.314510000 J/(mol K) (median over 1235 records; it is the CODATA 1986 value). With it the
  enthalpy at 298.15 K from the coefficients reproduces each header's heat of formation within 0.001 J/mol.
- Since the 2021 update most NASA fits start at 300 K; the 298.15 K entropy is then evaluated 1.85 K outside the
  fitted range, and the `_source` column says so.
- Propylene glycol's acentric factor is not CoolProp's stored value (0.32684, R134a's): it is the definition
  with the vapour pressure of the same reference equation, 0.71956, applied by rule in the script (D58).
- Acentric factor and critical volume are not taken from Wikidata; for acetylene they stay empty until a CC-BY
  or other allowed source is chosen.
- Wikidata was not reachable from the cloud environment on 2026-11-13 (the owner did not allow the host); the
  script records that in the empty cells and in the manifest, and fills them on a run that can reach it.
- Check report: `data/components_check.md`: (1) cross-source agreement, every independent open source that has a
  value against the one the table uses; (2) physics consistency checks (`data/tools/dq_checks.py`); (3) the grade
  of every value (`<column>_grade`: verified / single source / estimated); (4) every value that differs from the
  HYSYS batch-1 readout or a NIST spot value by more than its stated tolerance; and the CAS numbers of
  `component_list.csv` against the Wikidata items that carry them (all 62 match by name, including the 18 typed
  from memory). DECISIONS D37, D57.
