# Source survey for M4-7 (water-pair k_ij) and M4-5 (hydrate data)

2026-11-18, [Opus]. Research only: no engine code changed, nothing recorded in DECISIONS (D126 reserved if needed).
Every citation below was verified on Crossref (DOI, journal, volume, pages) or on the publisher's or official
site on 2026-11-18. "Not verified" means exactly that. Licence classes are those of DATA_SOURCES section 2.

## 1. [MSR88] Table 5 (M4-4 open item): answered from the owner's copy

`D:\flowstead\support\papers\munck1988.pdf` (Munck, Skjold-Jorgensen, Rasmussen, Chem. Eng. Sci. 43 (1988)
2661-2672, doi:10.1016/0009-2509(88)80010-1).
- **Table 5, p. 2665**, "Data used to establish parameters A and B": per structure, the gases and mixtures, the
  number of points, whether methanol is present, and the references (footnote, 30 references). It gives **no T or P
  range per data set**.
- **The range is in the text, p. 2665-2666:** pressure 0 to 500 atm (higher for N2), temperature 250 to 305 K,
  489 points, RMS 0.66 K.
- So the "outside the fitted data range" note can be built now from p. 2665-2666 (one range for the whole set, and
  Table 5's gas list per structure). The owner fetches nothing for this.
- Also on p. 2666: Table 8 (UNIQUAC parameters for the inhibitor, from freezing-point data). It does not fit the
  engine's PR route. Reference only.

## 2. Water-pair k_ij (M4-7)

Ranked by coverage. The engine's water pairs are listed in `data/components.csv`.

| # | Source | What it gives | Access | Licence | Fetch |
|---|---|---|---|---|---|
| W1 | Qian, Privat, Jaubert, Ind. Eng. Chem. Res. 52 (2013) 16457-16490, doi:10.1021/ie402541h | (a) **published PR k_ij(T)** (PPR78 group contribution with an H2O group) for water + alkanes, cycloalkanes, aromatics, alkenes, N2, CO2, H2S (and H2). It also compiles the measured data it was fitted to. | Paywalled (ACS). A HAL record (hal-01278785) exists, but its contents were not verified (bot check). | A (journal equations and coefficients) | whole paper: the H2O group parameter table, the data-set tables, the deviation tables |
| W2 | IUPAC-NIST Solubility Data Series 81, Hydrocarbons with Water and Seawater, Revised and Updated, J. Phys. Chem. Ref. Data 34-35 (2005-2006). Part 1 C5, 34, 441-476, doi:10.1063/1.1790005; Part 2 benzene, 34, 477-552, doi:10.1063/1.1790006; Part 3 C6H8-C6H12, 34, 657-708, doi:10.1063/1.1796631; Part 4 C6H14, 34, 709-753, doi:10.1063/1.1796651; Part 5 C7, 34, 1399-1487, doi:10.1063/1.1840737; Part 6 C8H8-C8H10, 34, 1489-1553, doi:10.1063/1.1839880; Part 7 C8H12-C8H18, 34, 2261-2298, doi:10.1063/1.1842097 (erratum 44 (2015), doi:10.1063/1.4914081); Part 8 C9, 34, 2299-2345, doi:10.1063/1.1842098; Part 9 C10, 35, 93-151, doi:10.1063/1.2131103; Part 10 C11-C12, 35, 153-203, doi:10.1063/1.2134730; Part 11 C13-C36, 35, 687-784, doi:10.1063/1.2132315 | (b) critically evaluated mutual solubilities (LLE) of water with every C5+ alkane, cycloalkane and aromatic in the database, with "recommended" and "tentative" values. Fit k_ij to them as D90 did; out-of-sample: the raw sets the parts list. Point counts: not seen. | Paywalled (AIP). A free NIST copy: not verified. | A (published evaluated data, cited) | the evaluation tables and the recommended-value tables of each part |
| W3 | Tsonopoulos, Fluid Phase Equilib. 156 (1999) 21-33, doi:10.1016/s0378-3812(99)00021-7; Tsonopoulos, Fluid Phase Equilib. 186 (2001) 185-206, doi:10.1016/s0378-3812(01)00520-9 | (b) mutual-solubility correlations and data analysis: n-alkanes / water (1999) and other hydrocarbons / water (2001). A second, independent check on W2. | Paywalled (Elsevier) | A | tables of data and correlation constants |
| W4 | Tsonopoulos and Wilson, AIChE J. 29 (1983) 990-999, doi:10.1002/aic.690290618 (benzene, cyclohexane, n-hexane); Heidman, Tsonopoulos, Brady, Wilson, AIChE J. 31 (1985) 376-384, doi:10.1002/aic.690310304 (ethylbenzene, ethylcyclohexane, n-octane); Economou, Heidman, Tsonopoulos, Wilson, AIChE J. 43 (1997) 535-546, doi:10.1002/aic.690430226 (1-hexene, 1-octene, C10-C12) | (b) high-temperature three-phase measurements (water / hydrocarbon mutual solubilities): the out-of-sample set for W2 above 100 C | Paywalled (Wiley) | A | the data tables |
| W5 | Tsonopoulos and Heidman, Fluid Phase Equilib. 29 (1986) 391-414, doi:10.1016/0378-3812(86)85039-7 | (a) water / hydrocarbon k_ij for a cubic EOS. Not checked whether the k_ij are for PR or for SRK, or what their T range is. | Paywalled | A | the k_ij table, if it is PR |
| W6 | CO2: Wiebe and Gaddy, J. Am. Chem. Soc. 61 (1939) 315-318, doi:10.1021/ja01871a025 (50-100 C, to 700 atm); 62 (1940) 815-817, doi:10.1021/ja01861a033 (12-40 C, to 500 atm); 63 (1941) 475-477, doi:10.1021/ja01847a030 (vapour phase, to 700 atm). Compilation: Spycher, Pruess, Ennis-King, Geochim. Cosmochim. Acta 67 (2003) 3015-3031, doi:10.1016/s0016-7037(03)00273-4 (12-100 C, to 600 bar) | (b) CO2 solubility in water and water in CO2: the refit of SW92's provisional CO2 value. The GCA compilation gives the data sets for an out-of-sample test. | Paywalled (ACS, Elsevier) | A | data tables; GCA: the data-set table |
| W7 | H2S: Selleck, Carmichael, Sage, Ind. Eng. Chem. 44 (1952) 2219-2226, doi:10.1021/ie50513a064 | (b) H2S / water phase behaviour, both phases (also [MSR88] ref. 13) | Paywalled (ACS) | A | data tables |
| W8 | N2: Rigby and Prausnitz, J. Phys. Chem. 72 (1968) 330-334, doi:10.1021/j100847a064 (water in compressed N2, CH4); Chapoy, Mohammadi, Tohidi, Richon, J. Chem. Eng. Data 49 (2004) 1110-1115, doi:10.1021/je049869d (N2 in water, 274-363 K); Folas, Froyna, Lovland, Kontogeorgis, Solbraa, Fluid Phase Equilib. 252 (2007) 162-174, doi:10.1016/j.fluid.2006.12.018 (water content of N2, CH4 and natural gas) | (b) both phases of N2 / water. Fit to one and check on another. The methane sets are an out-of-sample check of D90. | Paywalled | A | data tables |
| W9 | Methanol, ethanol: Kurihara, Minoura, Takeda, Kojima, J. Chem. Eng. Data 40 (1995) 679-684, doi:10.1021/je00019a033 (isothermal VLE); Kurihara, Nakamichi, Kojima, J. Chem. Eng. Data 38 (1993) 446-449, doi:10.1021/je00011a031 (isobaric VLE) | (b) methanol / water and ethanol / water VLE: fit to one, check on the other | Paywalled (ACS) | A | data tables |
| W10 | MEG, DEG, TEG: Chouireb et al., J. Chem. Eng. Data 63 (2018) 2394-2401, doi:10.1021/acs.jced.7b00945 (isobaric, 0.05-0.1 MPa, water with EG, DEG, TEG, TeEG); Herskowitz and Gottlieb, J. Chem. Eng. Data 29 (1984) 173-175, doi:10.1021/je00036a023 (TEG); Mostafazadeh, Rahimpour, Shariati, J. Chem. Eng. Data 54 (2009) 876-881, doi:10.1021/je800675u (TEG, 85 kPa); Folas et al., Fluid Phase Equilib. 251 (2007) 52-58, doi:10.1016/j.fluid.2006.11.001 (high-pressure EG / water / methane) | (b) glycol / water VLE: Chouireb to fit, Herskowitz or Mostafazadeh out-of-sample (TEG) | Paywalled (ACS, Elsevier). Open access for Chouireb: not verified. | A | data tables |
| W11 | Sulfolane: Horstmann, Fischer, Gmehling, J. Chem. Eng. Data 49 (2004) 1499-1503, doi:10.1021/je034254m (isothermal VLE); Yu, Liu, Gao, J. Chem. Eng. Data 45 (2000) 570-574, doi:10.1021/je990276q (isobaric VLE, 101.33 kPa) | (b) sulfolane / water: fit to one, check on the other | Paywalled (ACS) | A | data tables |
| W12 | MEA, MDEA: Kim, Svendsen, Borresen, J. Chem. Eng. Data 53 (2008) 2521-2531, doi:10.1021/je800290k (ebulliometric VLE, water + MEA, MDEA, binary and ternary); Park and Lee, Korean J. Chem. Eng. 14 (1997) 146-148, doi:10.1007/bf02706075 (MEA / water); Voutsas, Vrachnos, Magoulas, Fluid Phase Equilib. 224 (2004) 193-197, doi:10.1016/j.fluid.2004.05.012 (aqueous MDEA) | (b) amine / water VLE: Kim to fit, Park and Lee (MEA) and Voutsas (MDEA) out-of-sample | Paywalled | A | data tables |

**No source found (verified):**
- **propylene glycol / water:** a 1977 ChemInform abstract (Jelinek et al., doi:10.1002/chin.197702073) points to
  an original paper that was not identified;
- **water / light alkenes** (ethylene, propylene, butenes, butadiene): only W1, no measured-data source found;
- **DEA, mercaptans, CS2, COS, NH3, SO2, H2, He, Ar, O2, CO:** not searched (outside this task's list).

**Model limit to put to the owner before fitting.** W1's authors say a constant k_ij is unsuitable for these
strongly non-ideal aqueous systems, and W1 uses k_ij(T). D90 ruled one constant k_ij per pair (option A). For
alcohols, glycols, amines and sulfolane with water, a constant PR k_ij (vdW1 mixing) may not fit the VLE within
D90's standard. The out-of-sample test will show whether it does. If it does not, a k_ij(T) or option D (CPA)
needs a ruling.

## 3. Hydrate data (M4-5, M4-4 open items)

| # | Source | What it gives | Access | Licence | Fetch |
|---|---|---|---|---|---|
| H1 | NIST Clathrate Hydrate Physical Property Database, SRD 156, doi:10.18434/T4901H (https://gashydrates.nist.gov/hydrate-browser/) | **Downloaded** to `D:\flowstead\support\sources\nist-srd156\` (dataset_jsons 7.3 MB, references_jsons 0.5 MB, gh_structures 0.13 MB). 1075 data sets, 291 references. Inhibited sets with only sI or sII formers: **methanol** 36 sets, 472 points (CH4 113 points at 233-305 K and 1.5-100 MPa; C2H6, C3H8, CO2 81, H2S 43, mixtures); **MEG** 22 sets, 138 points; **DEG** 3 sets, 36 points; **TEG** 4 sets, 67 points; **NaCl and other salts:** sets present (CH4, C3H8, iC4, CO2 with NaCl, CaCl2, MgCl2). The inhibitor weight fraction is given per point. | Free | **B**: NIST SRD, copyright of the US Secretary of Commerce, "all rights reserved" (nist.gov/open/license). Use: the index and validation references; the primary papers below for shipped or V-case data. | nothing more |
| H2 | Ng and Robinson, Fluid Phase Equilib. 21 (1985) 145-155, doi:10.1016/0378-3812(85)90065-2 | methanol 5 to 20 wt %, CH4, C2H6, C3H8, CO2, H2S, about -10 to 17 C, 0.8 to 20 MPa (abstract); 100 points in H1 | Paywalled (Elsevier) | A | data tables |
| H3 | Ross and Toczylkin, J. Chem. Eng. Data 37 (1992) 488-491, doi:10.1021/je00008a026 | TEG / water with CH4 or C2H6; 52 points in H1 | Paywalled | A | data tables |
| H4 | Mohammadi and Richon, J. Chem. Eng. Data 56 (2011) 4544-4548, doi:10.1021/je2005038 (CH4 + MEG, DEG or TEG); Mohammadi, Afzal, Richon, J. Chem. Eng. Data 53 (2008) 683-686, doi:10.1021/je700527d (C2H6, C3H8 + methanol, MEG, TEG) | glycol and methanol inhibited points, out-of-sample for H2 and H3 | Paywalled | A | data tables |
| H5 | Dholabhai, Englezos, Kalogerakis, Bishnoi, Can. J. Chem. Eng. 69 (1991) 800-805, doi:10.1002/cjce.5450690324 (CH4 in mixed electrolytes); Dholabhai, Kalogerakis, Bishnoi, J. Chem. Eng. Data 38 (1993) 650-654, doi:10.1021/je00012a045 (CO2 in electrolytes) | salt-inhibited points (if salt is wanted) | Paywalled | A | data tables |
| H6 | Sloan and Koh, Clathrate Hydrates of Natural Gases, 3rd ed., CRC Press (2007, (c) 2008), doi:10.1201/9781420008494, ISBN 9780849390784 | **the sH-former list:** chapter 2, "Molecular Structures and Similarities to Ice", pp. 45-111. The exact table number was not seen (no preview available). Chapter 6, pp. 319-535: tables of measured data, including inhibited systems. | Book (paywalled) | B (textbook values): cite the table, or confirm each former against a primary paper | chapter 2: the sH table (look in section 2.1.2); chapter 6: the inhibitor tables, if wanted |
| H7 | Ripmeester, Tse, Ratcliffe, Powell, Nature 325 (1987) 135-136, doi:10.1038/325135a0; Mehta and Sloan, SPE J. 4 (1999) 3-8, doi:10.2118/53450-pa | primary sources for sH (first structure; a former list for the petroleum industry). H1's structure records list sH (P6/mmm) with methylcyclohexane, adamantane, 2,2-dimethylpentane and tert-butyl methyl ether. | Paywalled | A | a former list or table |

## 4. What the owner must fetch (fewest items, by coverage)

1. **W1** Qian, Privat and Jaubert 2013 (one paper: PR k_ij(T) for every hydrocarbon and gas pair, and its data index).
2. **W2** IUPAC-NIST SDS-81, Parts 1 to 11 (C5+ / water data for the k_ij fit; Part 12, seawater, not needed).
3. **W10, W9, W11, W12:** Chouireb 2018, Kurihara 1995, Horstmann 2004, Kim 2008 (one fit set each for the glycols,
   alcohols, sulfolane and amines), plus Herskowitz 1984, Kurihara 1993, Yu 2000 and Park and Lee 1997 /
   Voutsas 2004 for the out-of-sample sets.
4. **W6, W7, W8:** Wiebe and Gaddy (3 papers) or Spycher 2003; Selleck 1952; Rigby 1968 and Chapoy 2004 (CO2, H2S,
   N2 refit).
5. **H6** Sloan and Koh, chapter 2 (sH table).
6. **H2, H3** Ng and Robinson 1985; Ross and Toczylkin 1992 (inhibitor V-cases, class A). H4 and H5 are optional.

Optional: W3, W4, W5 (second checks).
