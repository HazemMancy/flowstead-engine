# Flowstead Engine: data sources and licences

Rule: every constant the engine ships has a recorded source and a licence that allows commercial use. The build
fails on a value without a source (`crates/components/build.rs`, ARCHITECTURE 4.3). Anything that needs a paid
licence is listed in section 5 and is not used until the owner decides.

This is an engineering record, not legal advice. Section 6 lists what a lawyer should confirm before the first
commercial release.

## 1. How a value is recorded

`data/SOURCES.toml`, one entry per source:

```toml
[sources.setzmann-wagner-1991]
citation = "Setzmann, U., Wagner, W. J. Phys. Chem. Ref. Data 20 (1991) 1061-1155"
kind     = "journal article"            # journal article | book | standard | release | dataset | software
licence  = "published scientific data; cite"
obtained = "CoolProp 8.0.0 fluid file Methane.json (MIT)"   # where the digits were actually copied from
url      = "https://doi.org/10.1063/1.555898"
accessed = "2026-11-11"
```

`data/compounds/methane.toml`, every value with its source id:

```toml
name = "Methane"
cas = "74-82-8"
formula = "CH4"
aliases = ["C1"]
[tc]     value = 190.564   unit = "K"   source = "setzmann-wagner-1991"
[pc]     value = 4599200.0 unit = "Pa"  source = "setzmann-wagner-1991"
[omega]  value = 0.01142   unit = "-"   source = "setzmann-wagner-1991" note = "from the reference EOS vapour pressure at Tr = 0.7"
```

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
| Molar mass | IUPAC standard atomic weights (A), computed from the formula | computed in `build.rs` | one table of atomic weights with its year |
| Tc, Pc, Vc, acentric factor, triple point, normal boiling point | the reference equation of state paper of each fluid (A), e.g. Setzmann and Wagner 1991 (methane), Span and Wagner 1996 (CO2), Lemmon, McLinden and Wagner 2009 (propane), Buecker and Wagner 2006 (ethane, butanes), Span et al. 2000 (nitrogen), IAPWS-95 (water) | CoolProp fluid files (MIT) | covers about 50 of the 62 first compounds. For the rest (glycols, amines, mercaptans, CS2, heavier n-alkanes): critical-constant reviews in J. Chem. Eng. Data (Ambrose, Tsonopoulos and co-workers, 1995 onwards) (A); acentric factor computed from a cited vapour-pressure equation |
| Ideal-gas Cp | ideal-gas part of the same reference equation (A) | CoolProp fluid files (MIT) | Planck-Einstein form, THERMO-DESIGN 6.1. Fallback: Aly and Lee 1981 coefficients from the paper; then polynomial coefficients from Poling, Prausnitz and O'Connell 2001 Appendix A (B: see 5.5) |
| Enthalpy of formation, Gibbs energy of formation, absolute entropy (ideal gas, 298.15 K) | CODATA Key Values for Thermodynamics (Cox, Wagman, Medvedev 1989) (A); Active Thermochemical Tables, Argonne National Laboratory (A, cite version); TRC / API 44 values as reprinted in the open literature | the publications | absolute entropy on 1 bar. HYSYS's basis check: VALIDATION V006 |
| Vapour pressure (initial estimates, checks, not equilibria) | ancillary equations of the reference EOS (A); water: IAPWS-IF97 Region 4 (A) | CoolProp fluid files (MIT); IAPWS release | phase equilibria always come from the EOS |
| Saturated liquid density | COSTALD: Hankinson and Thomson 1979 with the characteristic volumes and SRK acentric factors tabulated in the paper (A); Rackett: Spencer and Danner 1972 (A); Yamada and Gunn 1973 estimate (A) | the papers | compounds missing from the paper's table: V* fitted to the reference-EOS saturated density at Tr = 0.7 and recorded as "fitted, this work" |
| Standard liquid density at 15.556 C (60 F) | computed from the reference EOS at saturation (A) | CoolProp 8.0.0 (MIT), computed once, stored with the script | replaces GPA 2145 (C, 5.3). For methane and other supercritical compounds an "apparent" liquid density is needed: 5.3 |
| Binary interaction parameters, PR and SRK | Peng and Robinson 1976; Robinson and Peng GPA RR-28 1978; Nishiumi, Arai and Takeuchi 1988 (generalised hydrocarbon-hydrocarbon and with CO2, N2, H2S); Gao, Daubert et al. 1992; Peng and Robinson 1976b and Soreide and Whitson 1992 for water pairs (all A: journal articles) | the papers | missing pairs: 0 for hydrocarbon-hydrocarbon by default, with the Chueh-Prausnitz estimate from Vc available as an option; every pair shows its source or "default" in the `interactionParameters` API |
| Volume-shift parameters | Peneloux, Rauzy and Freze 1982 (SRK); Pedersen, Christensen and Shaikh 2014 form for PR (A / B) | computed from Z_RA | off by default (D8) |
| Pseudo-component correlations | Riazi and Daubert 1980, 1987; Kesler and Lee 1976; Lee and Kesler 1975; Twu 1984; Edmister 1958 (A: published equations) | the papers | the method is recorded on each hypothetical |
| Structure-based estimates | Joback and Reid 1987 group table (A) | the paper | groups identified by name, not by another program's numbering |
| Viscosity | Chung, Ajlan, Lee and Starling 1988; Lee, Gonzalez and Eakin 1966; Lohrenz, Bray and Clark 1964; Pedersen et al. corresponding states (A) | the papers | |
| Thermal conductivity | Chung et al. 1988; Ely and Hanley 1983 (A) | the papers | |
| Surface tension | Macleod-Sugden with parachors from Quayle 1953; Weinaug and Katz 1943 (A) | the papers | |
| Water and steam | IAPWS-95, IAPWS-IF97, IAPWS 2008 viscosity, IAPWS 2011 thermal conductivity, IAPWS 2014 surface tension (A) | iapws.org releases | |
| GERG-2008 | Kunz and Wagner, J. Chem. Eng. Data 57 (2012) 3032 (A) | the paper; cross-check against CoolProp (MIT) | milestone 8 |
| Hydrates | van der Waals and Platteeuw 1959; Parrish and Prausnitz 1972; Munck, Skjold-Jorgensen and Rasmussen 1988 (A) | the papers | |
| Pipe fittings | Crane Technical Paper 410 (B: a purchased publication; K and L/D values are widely reprinted) | the publication | not the table in Flowstead's contract, which mirrors DWSIM's |
| Relief and depressuring | API 520 Part I, API 521 (C: purchased standards; equations may be implemented, text and tables not reproduced) | the standards, owner's copies | worked examples used as validation need the owner's licensed copies |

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
- Alcohols and glycols (5): Methanol, Ethanol, Ethylene glycol, Diethylene glycol, Triethylene glycol.
- Amines (3): Monoethanolamine, Diethanolamine, Methyl diethanolamine.
- Sulfur compounds (3): Methyl mercaptan, Ethyl mercaptan, Carbon disulfide.
- Refrigerants and others (4): R134a, Propylene glycol, Sulfolane, Nitrous oxide.

For each compound the implementer fills the TOML file from the sources of section 3 and the build prints a
coverage table (which properties have data, which are estimated, which are missing). A missing property is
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

### 5.3 GPA 2145 (standard densities) and "apparent" liquid densities

Flowstead benchmark 17 checks standard ideal liquid volume flow against GPA 2145 densities at 60 F. GPA 2145 is a
purchased standard. Plan: compute real-liquid densities at 15.556 C from the reference EOS. For compounds that are
not liquid at 60 F (methane, ethane, nitrogen, CO2, H2S) the "liquid density" in GPA 2145 is an apparent value
with no thermodynamic definition, so it cannot be computed from an EOS. Options for the owner: (a) buy GPA 2145
and enter the values under its terms; (b) the owner supplies the values HYSYS displays for those few compounds
(black-box numbers); (c) report standard liquid volume flow as "not available" for streams containing them.
Recommendation: (a), it is the industry reference and inexpensive.

### 5.4 API Technical Data Book, API 520 / 521, GPSA Engineering Data Book, Crane TP-410

Purchased publications. Equations and procedures can be implemented and cited; their text, figures and tables are
not reproduced in the repository. Worked examples used as validation references are entered from the owner's
licensed copies, citing edition and page, with only the input and result numbers.

### 5.5 Textbook appendices (Poling, Prausnitz and O'Connell; Reid, Prausnitz and Poling)

The property tables in these books are compilations. Individual values are facts drawn from the literature, but a
compilation can carry its own rights (in the EU, database rights). Plan: use them as a locator and take each value
from the primary reference the appendix cites, or from a class A source. Use the textbook value directly only as a
last resort, flagged in the compound's file, after the owner agrees.

### 5.6 CoolProp

MIT licence (code and fluid files). Used in two ways: as the place the reference-EOS constants and ideal-gas
terms are copied from (with the paper as the scientific source), and as a tool to generate validation references
(`validation/reference/`). It is not linked into the engine. The MIT notice is reproduced in
`THIRD_PARTY_NOTICES.md` when the first value copied from its files lands.

### 5.7 Flowstead's own repository

`HazemMancy/Flowstead` is public under GPL-3.0-or-later and its engine is DWSIM. From it this project uses only:
the JSON contract (re-declared), the unit test vectors, the benchmark inputs and recorded results (as black-box
numbers). Needs the owner's confirmation of sole authorship and permission (ARCHITECTURE Q1). Not used from it:
the compound catalogue (`shared/compounds/catalogue.json` is exported from DWSIM's databases), the pipe-fitting
table, the engine patches, the worker source and anything under `engine/` other than the contract types.

## 6. For the lawyer before commercial release

1. Reuse of the Flowstead contract, test vectors and benchmark files in a proprietary product (5.7).
2. Status of numeric constants copied from journal articles and from MIT-licensed data files (sections 3, 5.6).
3. NIST SRD (5.1) and textbook compilations (5.5) if any such value ends up shipped.
4. Clean-room statement: process and records that show no GPL code was consulted (DECISIONS D1).
