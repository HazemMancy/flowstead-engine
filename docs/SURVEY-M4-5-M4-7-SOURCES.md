# Source survey for M4-7 (water-pair k_ij) and M4-5 (hydrate data)

2026-11-18, [Opus]. Research only: no engine code changed, nothing recorded in DECISIONS (D126 reserved if needed).
Every citation below was verified on Crossref (DOI, journal, volume, pages) or on the publisher's or official
site on 2026-11-18. "Not verified" means exactly that. Licence classes are those of DATA_SOURCES section 2.

**In hand (owner's copies, outside the repository, copyright: not to be copied in):** [MSR88]
(`D:\flowstead\support\papers\munck1988.pdf`) and Sloan and Koh, 3rd ed. (`D:\flowstead\support\papers\Clathrate
Hydrates of Natural Gases, Third Edition.pdf`). Page numbers below are the printed ones (PDF page = printed + 27
for Sloan and Koh).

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

**Update (2026-11-18):** everything below is now in hand except W3 to W5 and the Chouireb 2018 SI.
Section 5 has the digest, with tables, pages and point counts; section 6 covers W1.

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
| H6 | Sloan and Koh, Clathrate Hydrates of Natural Gases, 3rd ed., CRC Press (2007, (c) 2008), doi:10.1201/9781420008494, ISBN 9780849390784. **In hand.** | see section 3a | Book, in hand | B (textbook values): validation references with citation; each table names its primary papers | nothing |
| H7 | Ripmeester, Tse, Ratcliffe, Powell, Nature 325 (1987) 135-136, doi:10.1038/325135a0; Mehta and Sloan, SPE J. 4 (1999) 3-8, doi:10.2118/53450-pa | primary sources for sH (first structure; a former list for the petroleum industry). H1's structure records list sH (P6/mmm) with methylcyclohexane, adamantane, 2,2-dimethylpentane and tert-butyl methyl ether. | Paywalled | A | a former list or table |

## 3a. Sloan and Koh 2008: the exact tables (read from the owner's copy)

- **sH formers, Table 2.7, p. 83:** "Structure H Size Ratios of Molecular Diameters to Cavity Diameters for
  Alkanes, Cycloalkanes with Methane, and Other Small Molecules", with the help gases (CH4, N2, Xe, H2S). It lists
  the 31 large guests, with footnotes for the NMR and X-ray confirmations.
  - It **confirms the proposed list** (THERMO-DESIGN, D99): 2-methylbutane (isopentane), methylcyclopentane,
    methylcyclohexane, 2,2-dimethylbutane (neohexane), cycloheptane and cyclooctane are all in it.
  - Of the database compounds, isopentane, methylcyclopentane and methylcyclohexane are in it. Cyclohexane is not:
    p. 432 gives propane + cyclohexane, H* (an sII former, see Table 2.6, p. 82).
  - **Question: neopentane.** It is not in Table 2.7, but the sH data table (p. 423) gives methane + neopentane,
    phases LW-H(sH)-V-LHC, 5 points, 276.6-292.8 K, 0.40-4.86 MPa (Tohidi et al. 1997a). Neopentane is in the
    database.
  - The sI / sII former list is Table 2.5a and b, pp. 78-79. sII help guests are in Table 2.6, p. 82.
- **sH equilibrium data:** section 6.3.1.2.2, pp. 422-431, "Hydrates: Methane + large hydrocarbon component",
  LW-H(sH)-V-LHC, T and P per point, with references. Large components: isopentane, neopentane, neohexane,
  methylcyclopentane, methylcyclohexane, cis-1,2- and cis-1,4-dimethylcyclohexane, ethylcyclopentane,
  ethylcyclohexane, cycloheptane, cycloheptene, cyclooctane, cis-cyclooctene, adamantane, tert-butyl methyl ether.
  This is the data for a later sH model (no sH data needed now).
- **Inhibited hydrate points:** section 6.3.1.5, "Equilibria with inhibitors", pp. 461-518. Each table gives the
  T, P, wt % and its primary reference.
  - methane: methanol pp. 461-462, ethylene glycol p. 462, TEG p. 463, ethanol p. 463, NaCl p. 464, mixed
    electrolytes p. 465, EG + NaCl pp. 467-468;
  - ethane: methanol pp. 469-470, TEG p. 471, NaCl p. 472;
  - propane: methanol pp. 472-473 (Ng and Robinson), NaCl p. 474, electrolytes pp. 475-477;
  - isobutane: NaCl p. 478;
  - CO2: NaCl p. 481, methanol p. 482, seawater p. 483, methanol + MEG p. 487;
  - H2S: methanol pp. 487-488, NaCl and CaCl2 p. 489;
  - binary gases with inhibitors: methane + ethane, propane, N2, CO2 and H2S, pp. 490-500; ethane + CO2 and N2 +
    CO2, pp. 500-502;
  - multicomponent and natural gases with methanol, MEG and brines: pp. 502-518.
  - With H1 (NIST SRD 156), this covers the inhibitor V-cases. H2 to H5 are needed only for class A copies of
    the same points.
- **Methanol shortcut accuracy:** Table 4.6, p. 233 (Hammerschmidt against other methods). Reference only.
- **Water-pair data (M4-7): nothing usable.**
  - Table 3.1, p. 120: gas solubility in water at 298 K only.
  - Section 4.5.1, pp. 237-240: the water content of gas in equilibrium with hydrate (charts, Figures 4.21 and
    4.22, Song and Kobayashi 1982).
  - The book has no PR k_ij and no VLE or LLE tables for the M4-7 pairs.

## 4. What the owner must still fetch

The owner delivered `D:\flowstead\support\papers\papers_needed.zip` (2026-11-18), unpacked beside it in
`papers_needed\` (outside the repository; copyright: not to be copied in). Section 5 digests it. Qian et al. 2013
followed as `D:\flowstead\support\papers\qian2013.pdf` (section 6). Still missing:
1. **Chouireb 2018, Supporting Information (Tables S1 to S4):** the paper says its data are only in the SI ("available
   free of charge", doi:10.1021/acs.jced.7b00945). The main PDF has no data table. Without it, MEG and DEG / water
   have no data in hand (TEG has Herskowitz 1984 only).
2. **Propylene glycol / water:** no source found (section 2).

Optional:
- W3, W4, W5 (second checks);
- H2 to H5, only if the inhibitor V-cases must be class A rather than Sloan and Koh / SRD 156 (class B).
  H2 (Ng and Robinson 1985) and Ross and Toczylkin 1992 are now in hand.

## 5. Digest of the owner's papers (2026-11-18)

Read from the PDFs: page images for the scans, the text layer otherwise. Point counts are mixture points (pure ends
excluded); "about" means counted by script, not by eye.

**Warning for transcription.** 11 of the PDFs are scans with a hidden OCR text layer: Herskowitz, both Kurihara
papers, Ng, Park, Rigby, Ross, Selleck and the three Wiebe papers. **The OCR layer has errors.** Kurihara 1993,
Table II, methanol / water: the page prints 350.86 K and 0.852, the text layer reads 360.86 and 0.862. Transcribe
these from the page images only, and check each value (as D90's owner transcription was).

### 5.1 Water-pair data

| Pair | Paper (in hand) | Table, page | What, range, points | Use |
|---|---|---|---|---|
| methanol / water | Kurihara, Minoura, Takeda, Kojima 1995 (JCED 40, 679) | Table 2, p. 680 | isothermal P-x-y at 323.15, 328.15, 333.15 K; 52 points | fit |
| methanol / water | Kurihara, Nakamichi, Kojima 1993 (JCED 38, 446) | Table II, p. 446 | isobaric T-x-y at 101.3 kPa, 338-370 K; 20 points | out-of-sample |
| ethanol / water | Kurihara et al. 1995 | Table 3, p. 680 | isothermal P-x-y, same 3 T; 107 points (azeotrope region included) | fit |
| ethanol / water | Kurihara et al. 1993 | Table II, p. 446 | isobaric T-x-y at 101.3 kPa, 351-362 K; 18 points | out-of-sample |
| MEG, DEG, TEG / water | Chouireb et al. 2018 (JCED 63, 2394) | **data only in the SI, Tables S1 to S4 (missing)** | isobaric T-x at 0.05, 0.07, 0.1 MPa, glycol x up to 0.8, T up to 430 K (results section, PDF p. 3; the PDF is the ASAP version) | fit (when the SI arrives) |
| TEG / water | Herskowitz and Gottlieb 1984 (JCED 29, 173) | Table I, p. 174 | isopiestic water activity at 297.6 K (24 points) and 332.6 K (17 points), x_w 0.19-0.95 | out-of-sample. Water activity is the quantity the hydrate model needs (ln a_w). |
| sulfolane / water | Horstmann, Fischer, Gmehling 2004 (JCED 49, 1499) | Table 2, p. 1499 | isothermal P-x at 413.18 K, 1.3-362 kPa; 31 points (static cell); also H^E (Table 3) | fit |
| sulfolane / water | Yu, Liu, Gao 2000 (JCED 45, 570) | Table 2, p. 571 | isobaric T-x-y at 101.33 kPa, 373-454 K; 15 points | out-of-sample |
| MEA / water | Kim, Svendsen, Borresen 2008 (JCED 53, 2521) | Tables 6 and 7, p. 2523 | ebulliometric P-x-y at 40, 60, 80, 100 C, 6-100 kPa; 87 points (some repeats) | fit |
| MEA / water | Park and Lee 1997 (KJChE 14, 146) | Table 2, p. 147 | isobaric T-x-y at atmospheric pressure, 373-443 K; 18 points | out-of-sample |
| MDEA / water | Kim et al. 2008 | Table 8, p. 2524 | P-x-y at 40-100 C, 6-100 kPa; 61 points (MDEA in the vapour about 1e-5) | fit |
| MDEA / water | Voutsas, Vrachnos, Magoulas 2004 (FPE 224, 193) | Table 2, p. 194 | isobaric T-x at 40.0, 53.3, 66.7 kPa, 350-459 K; 27 points | out-of-sample |
| CO2 / water | Wiebe and Gaddy 1939 (JACS 61, 315) | Table II, p. 316 | CO2 solubility (cc STP / g water) at 50, 75, 100 C, 25-700 atm; 30 points | fit |
| CO2 / water | Wiebe and Gaddy 1940 (JACS 62, 815) | Table I, p. 815 | the same at 12, 18, 25, 31.04, 35, 40 C, 25-500 atm; 42 points ("Not copyrighted": USDA work) | fit or out-of-sample |
| CO2 / water | Wiebe and Gaddy 1941 (JACS 63, 475) | Table I, p. 475 | water in the CO2-rich phase (g / L of expanded gas) at 25, 31.04, 50, 75 C, 1-700 atm; 39 points | the gas side |
| CO2 / water | Spycher, Pruess, Ennis-King 2003 (GCA 67, 3015) | Appendix A, pp. 3028-3029 | compiled data, 12-110 C, 1-700 bar, y_H2O and x_CO2 with 19 references; about 200 rows | data index and out-of-sample (e.g. refs other than Wiebe) |
| H2S / water | Selleck, Carmichael, Sage 1952 (IEC 44, 2219) | Table III, p. 2224; Tables I, II, p. 2223 | two-phase gas / aqueous liquid at 100, 160, 220, 280, 340 F (311-444 K), 100-5000 psia, both phases; about 55 x and 67 y values, **smoothed**. Table I: three-phase loci (hydrate-aqueous-gas and others); Table II: aqueous / H2S-liquid / gas, 7 rows. | fit (one set only: no out-of-sample set for H2S) |
| N2 / water | Chapoy, Mohammadi, Tohidi, Richon 2004 (JCED 49, 1110) | Table 3, p. 1112 | N2 solubility in water, 274.2-363.0 K, 0.9-7.0 MPa; 52 points. Table 1 lists older data (to 613 K, 270 MPa); Table 6 compares water content (literature) | fit (aqueous side) |
| N2 / water | Rigby and Prausnitz 1968 (J. Phys. Chem. 72, 330) | Table I, p. 332 | water in compressed N2 at 25-100 C, 20.8-100.2 atm; 13 points (also Ar 12, **CH4 12**) | out-of-sample (gas side). The CH4 points are an out-of-sample check of D90's methane k_ij. |
| C5+ hydrocarbons / water | IUPAC-NIST SDS-81, Parts 1 to 12 (all in hand) | see 5.2 | evaluated mutual solubilities | fit and out-of-sample |

### 5.2 IUPAC-NIST SDS-81: the evaluation tables for the database compounds

Each table lists the experimental values per T, each flagged R (recommended), T (tentative) or D (doubtful), with
"reference values" from the evaluators' equation (stated to about 30 %). Counts are by script: T values / cited
experimental values. Printed page of the table's first page.

| Compound | Part (file) | HC in water | water in HC |
|---|---|---|---|
| 2-methylbutane (isopentane) | 1 (maczynski2005) | Table 9, p. 461: 273-333 K, 6 / 8 | Table 10, p. 462: 273-333 K, 10 / 18 |
| pentane | 1 | Table 11, p. 466: 273-423 K, 21 / 32 | Table 12, p. 466: 273-298 K, 5 / 6 |
| 2,2-dimethylpropane (neopentane) | 1 | no evaluation: one data sheet (3.11, p. 461; McAuliffe 1966, 298 K) | none |
| cyclopentane | 1 | Table 5, p. 453: 278-472 K, 16 / 18 | Table 6, p. 454: 273-313 K, 5 / 5 |
| benzene | 2 (goral2005) | Table 2, p. 484: 273-527 K, 103 / 219 | Table 4, p. 488: 273-523 K, 110 / 220 |
| cyclohexane | 3 (goral2005-1) | Table 8, p. 671: 272-494 K, 21 / 40 | Table 10, p. 673: 272-523 K, 41 / 81 |
| methylcyclopentane | 3 | Table 13, p. 702: 298-487 K, 5 / 7 | Table 14, p. 702: 283-303 K, 3 / 3 |
| hexane | 4 (maczynski2005-1) | Table 6, p. 718: 273-473 K, 29 / 48 | Table 8, p. 720: 273-478 K, 28 / 55 |
| toluene | 5 (maczynski2005-2) | Table 4, p. 1408: 273-548 K, 75 / 183 | Table 6, p. 1411: 264-548 K, 59 / 119 |
| methylcyclohexane | 5 | Table 11, p. 1456: 298-488 K, 11 / 16 | Table 12, p. 1456: 283-303 K, 4 / 5 |
| heptane | 5 | Table 16, p. 1466: 273-460 K, 23 / 34 | Table 18, p. 1467: 273-323 K, 10 / 20 |
| ethylbenzene | 6 (goral2005-2) | Table 4, p. 1497: 273-553 K, 49 / 111 | Table 6, p. 1499: 273-568 K, 38 / 56 |
| o-xylene | 6 | Table 8, p. 1519: 273-524 K, 12 / 20 | Table 9, p. 1519: 273-298 K, 2 / 3 |
| m-xylene | 6 | Table 11, p. 1528: 273-544 K, 32 / 53 | Table 13, p. 1529: 273-473 K, 13 / 15 |
| p-xylene | 6 | Table 15, p. 1540: 273-568 K, 31 / 48 | Table 16, p. 1541: 298-373 K, 9 / 19 |
| octane | 7 (shaw2005) | Table 6, p. 2278: 273-553 K, 26 / 45 | Table 8, p. 2279: 273-550 K, 12 / 18 |
| nonane | 8 (goral2005-3) | Table 11, p. 2337: 288-410 K, 7 / 9 | Table 12, p. 2337: 298-303 K, 2 / 2 |
| decane | 9 (shaw2006) | Table 19, p. 139: 293-576 K, 6 / 17 | Table 20, p. 139: 293-576 K, 14 / 27 |
| undecane | 10 (shaw2006-1) | Table 6, p. 168: 298 K only, 1 / 2 | Table 7, p. 168: 298-313 K, 2 / 2 |
| dodecane | 10 | Table 17, p. 197: 298 K only, 1 / 2 | Table 18, p. 197: 298-313 K, 2 / 2 |
| tridecane | 11 (shaw2006-2) | none | data sheet 2.7, p. 697 (Schatzberg 1963, 25 and 40 C) |
| tetradecane | 11 | Table 4, p. 715: 298 K only, 2 values | none |
| hexadecane | 11 | Table 8, p. 736: 298 K | Table 9, p. 736 |
| eicosane | 11 | data sheet 2.44, p. 771 (Sutton and Calder 1974, 25 C, one value) | none |

Part 12 (shaw2006-3, seawater) is not needed. The compiled data sheets after each evaluation give the original
measurements (with the pressure where stated) and are the out-of-sample source per paper.

**What the data support:**
- **Fit with T dependence possible:** C5 to C10 alkanes, cyclopentane, cyclohexane, benzene, toluene, ethylbenzene,
  the xylenes. Both phases cover wide T ranges for benzene, cyclohexane, hexane, toluene, ethylbenzene, m-xylene and
  octane.
- **Single-T data only:** C11 to C20, neopentane, and the water side of methylcyclopentane, methylcyclohexane and
  o-xylene. Their k_ij cannot be checked out-of-sample in T. Ruling needed: a family rule (for example the k_ij of the
  nearest fitted n-alkane) or "not available".
- **Light alkenes:** no source in hand (W1 only).

### 5.3 Inhibited hydrate data (class A, in hand)

| Paper | Table, page | Points |
|---|---|---|
| Ng and Robinson 1985 (FPE 21, 145) | Table 1, p. 148: CH4 (10, 20 wt % methanol; 12), C3H8 (5.00, 10.39 wt %; 17), H2S (10, 20 wt %; 20). Table 2, p. 149: C2H6 (0, 10, 20 wt %; 8 + 28). Table 3, p. 150: CO2 (0, 10.00, 20.02 wt %; 9 + 24). | 101 with methanol and 17 without, -9.8 to 26.4 C, 0.068-20.4 MPa; T within 0.1 C, P within 2.1 kPa below 1.72 MPa, otherwise 21 kPa (p. 147). The high-pressure C3H8, H2S, C2H6 and CO2 points are LW-H-L (liquid former). |
| Ross and Toczylkin 1992 (JCED 37, 488) | Table I, p. 489 (CH4) and Table II, p. 490 (C2H6) | CH4: 0 wt % (13, with a repeat set), 10 (6), 20.2 (6), 40 (5) wt % TEG, 273.6-294 K, 2.8-40 MPa. C2H6: 0 (6), 10 (4), 20 (7), 40 (5) wt %, 273.7-292 K, 0.6-36 MPa. 33 with TEG. P uncertain to 0.25-0.5 MPa (authors, p. 490). |

## 6. Qian, Privat and Jaubert 2013 (W1, in hand): digest

`D:\flowstead\support\papers\qian2013.pdf` is the ASAP version (pages lettered A to AH; the final pages are
16457-16490). 34 PDF pages. Page references below are the ASAP letters.

**Model (pp. E, G).**
- PR78: Eq. 1 and 2, p. E. The alpha is the PR78 m(omega), with the cubic branch above omega 0.491. There is no
  0.85 Tc switch.
- Van der Waals one-fluid mixing, Eq. 3. k_ij(T) by group contribution, Eq. 4, p. G:
  k_ij(T) = { -1/2 sum_k sum_l (a_ik - a_jk)(a_il - a_jl) A_kl (298.15/T)^(B_kl/A_kl - 1)
              - (sqrt(a_i)/b_i - sqrt(a_j)/b_j)^2 } / (2 sqrt(a_i a_j)/(b_i b_j)),
  where a_ik is the fraction of molecule i made of group k.
- So k_ij depends on T and on each pure component's a(T) and b. It is tied to the PR78 alpha and to the pure
  constants used.

**Table 1, p. B: the water row (group 21), A_kl / B_kl in MPa.** Read from the embedded image (10833 x 6228 px; the
page itself is an image, with no text layer):
- CH3 3557 / 11195; CH2 4324 / 12126; CH 971.4 / 567.6; **C (quaternary) not available**;
- CH4 2265 / 4722; C2H6 2333 / 5147;
- CH_aro 2268 / 6218; C_aro 543.5 / 411.8; C_fused-aromatic 1340 / -65.88;
- CH2_cyclic 4211 / 13031; CH_cyclic 244.0 / -60.39;
- CO2 559.3 / 277.9; N2 2574 / 5490; H2S 603.9 / 599.1; SH 30.88 / -113.6; H2 830.8 / -137.9;
- C2H4 1632 / 1612; CH2,alkenic / CH,alkenic 2243 / 5199; **C,alkenic and CH,cycloalkenic not available** (p. G:
  no data).
- The other 20 rows are from the authors' earlier papers (refs 31-42); the hydrocarbon-hydrocarbon interactions needed
  inside a molecule (e.g. CH3-CH2 74.81 / 165.7) are in the same table.

**Transcription verified.** The figure captions print 142 PPR78 k_ij(T) values. Table 1 + Eq. 4, evaluated with the
engine's own Tc, Pc, omega and the PR78 alpha, reproduce 109 of them within 0.014 (mean 0.004):
- covered: methane, ethane, propane, n-butane, n-hexane, n-octane, n-decane, n-dodecane, N2, CO2, H2S, H2, ethylene,
  propene, 1-butene, benzene, cyclohexane;
- the residue is the pure-component constants (the paper's are not the engine's);
- files: `D:\flowstead\support\sources\qian2013-check\` (caption values and the comparison).

**Coverage of the engine's water pairs:**
- Covered: n-alkanes C1 to C20; isobutane, isopentane, the branched C6 to C8 without a quaternary C; cyclopentane,
  cyclohexane, methylcyclopentane, methylcyclohexane; benzene, toluene, ethylbenzene, the xylenes; N2, CO2, H2S, H2;
  ethylene, propylene, 1-butene, 1,3-butadiene; methyl and ethyl mercaptan.
- **Not covered (no water parameter):** neopentane and 2,2-dimethylbutane (group C), isobutene (C,alkenic). Also not
  covered: every non-hydrocarbon solvent (methanol, ethanol, glycols, amines, sulfolane), CO, COS, CS2, SO2, NH3, O2,
  Ar, He.

**Table 3, pp. D-E: the data the parameters were fitted to.** 56 binaries, 5117 bubble, 3682 dew and 151 critical
points, with T and P ranges and references (refs 47-225). Examples:
- methane 273-649 K, 665 bubble / 434 dew points (refs 85-119);
- CO2 273-633 K, 1068 / 543 (refs 95, 98, 122, 146-181);
- H2S 283-603 K, 522 / 196 (refs 98, 185, 196-201);
- N2 257-659 K, 265 / 261 (refs 48, 107, 113, 167, 182-195).

It is the most complete index of water-pair data in hand: the M4-7 out-of-sample sets can be drawn from it.

**Accuracy stated (pp. P-Q):**
- average absolute deviation on all points: x 0.016, y 0.031, critical x 0.061 (mole fraction, absolute), critical
  P 19.97 %;
- absolute deviations say little about the dilute side (hydrocarbon in water, 1e-5 to 1e-3): no relative statistics
  per system are given; the figures show them.

**Constant k_ij (Figure 1, p. E).**
- CO2 / water at 298.15 K: the aqueous side needs k_ij = -0.119 and the CO2-rich side 0.180.
- Water / n-decane at 583.15 K: 0.58 against 0.30.
- One constant k_ij cannot fit both phases of these binaries. This is the paper's case for k_ij(T), and it bears on
  D90's option A.

**Comparison with the engine's current water k_ij** (k_ij from Table 1 + Eq. 4 with the engine's constants; see the
note):

| pair | engine now | PPR78 at 311 K | 344 K | 378 K | 444 K |
|---|---|---|---|---|---|
| methane | 0.4977 (D90) | 0.540 | 0.465 | 0.405 | 0.314 |
| ethane | 0.4888 (D90) | 0.582 | 0.503 | 0.440 | 0.344 |
| propane | 0.5339 (D90) | 1.232 | 0.976 | 0.780 | 0.502 |
| n-butane | 0.5380 (D90) | 1.305 | 1.046 | 0.846 | 0.563 |
| N2 | 0.4778 (SW92, provisional) | 0.703 | 0.575 | 0.467 | 0.289 |
| CO2 | 0.1896 (SW92, provisional) | -0.096 | -0.079 | -0.060 | -0.019 |
| H2S | SW92 Eq. 17 (provisional) | 0.001 | 0.013 | 0.025 | 0.050 |

- PPR78's k_ij fall steeply with T, and its propane and n-butane values near ambient are above 1.
- D90's constant k_ij were fitted to the gas-side water content only (D90 limits: "gas solubility in water is not
  fitted"). PPR78 was fitted to both phases with the PR78 alpha.
- **The two sets are not interchangeable.** PPR78's k_ij are only consistent with its own alpha (PR78; the engine's
  default is PR1980 with the 0.85 Tc switch, D71) and its own data weighting.

**What W1 can be used for in M4-7 (owner's decision):**
- (a) the data index (Table 3) for the fit and out-of-sample sets of every hydrocarbon and gas pair;
- (b) a separate option "PPR78 water k_ij(T)", with the PR78 alpha for the pairs it covers, as SW92 is an option
  (D90 ruling 4). Class A (journal equations and coefficients);
- (c) not the default under D90's option A, which needs one constant k_ij per pair.

## 7. Owner's rulings on the survey's questions (2026-11-19)

Recorded here only; no DECISIONS entry yet (D126 stays reserved, in case the owner wants one).
1. **If a constant water k_ij fails the out-of-sample test:**
   - a k_ij(T) with at most two parameters is allowed, k0 + k1 T or k0 + k2 / T, under the same out-of-sample test;
   - CPA (D90 option D) only for a pair that fails even then, as a separate task.
2. **Neopentane joins the sH-former list,** cited to Sloan and Koh 2008, p. 423 (Tohidi et al. 1997a).
3. **C11+ and neopentane (data at 298 K only):** each pair is fitted to its own 298 K data and accepted only if it
   continues the C5-C10 trend (the consistency test). The result carries the note "fitted at 298 K only". It is
   neither the nearest n-alkane's k_ij nor "not available".
