# Flowstead Engine: status

Read this file first in every session. New sessions start with the prompt in `docs/SESSION_START.md` (D39). It says what is done, what fails and by how much, and what to do next.
Update it at the end of every session.

## Now

- **D234 (b), (c) (2026-12-26, [Opus]; rulings by the M5 coordinator; the speed accepted by the M6 lead):** an oil in a liquid rich in glycol or methanol gets a trial phase. Of 144,000 random states 702 improve, none gets worse. One of 6,094 requests moves, a dew pressure that was wrong. Evaluations of ln phi are faster with the same bits: flashes of 20 and more compounds take up to 20 % less time than after D233, those of 2 to 6 compounds about 10 % more.
  **Failed limits, accepted:** the flash of a dry gas of 5 compounds (+40 %, 0.03 ms) and of benchmark 05 (+19 %, 0.01 ms). **(c)** Flashes of glycol or water with crude that ended in an error get up to 50 more iterations: 27 of 27 converge, no other answer changes a bit. Still open: crudes alone split into three liquids; part (a). V222, V223.
- **D185 (2026-12-25, [Opus]; rulings by the M5 coordinator):** CPA has its data: constants of 55 compounds (`data/cpa/compounds.csv`) and 42 pairs (`crates/thermo/src/cpa/pairs.rs`), each with source, score and standing; anything missing is an error. Nothing uses them yet, hash unchanged.
  The five failed comparisons of D182 are faults of the printed papers and stay failed, with their causes. **Failed limits:** water in gas dried by triethylene glycol, 17 % off on 23 measurements no fit had seen (limit 10; Peng-Robinson 15.3, failed too, and still the better package);
  monoethanolamine 1.4 K; water in carbon dioxide 13 %, m-xylene 35 %, cyclohexane 36 %, n-decane 17 %; alkanes dissolved in water; aromatics in triethylene glycol. Methyl diethanolamine and sulfolane with water are refused: use Peng-Robinson. Next: V096 to V098 after M6-1B, then D187.
- **D231 (2026-12-25, [Opus]; rulings by the M5 coordinator):** gas or liquid is told for every model, also Lee-Kesler-Plocker, which has no F(T, V, n): it is expanded by falling pressure with ln phi alone. A failed search is an error; a flash or a stream goes on with a warning. Against the present way no name differs on 29,355 states of
  30 mixtures and 67,998 of 2,000 random ones; Lee-Kesler-Plocker is right to 0.05 % from Tc (47 pure compounds) and on the bubble and dew curves of 11 mixtures. Hash unchanged, and all 1,264 answers of M6-1A's requests and M6-1B's 4,830. **Found, names not changed, warned now:** the search for a critical temperature fails for cold helium (5.08 K; it stays a liquid, right by the measured critical temperature) and hydrogen-rich gas near 55 K. GERG-2008's critical temperatures are found too (tried on D184's branch). The warning shows on feeds only until M6-1C. `solve` leaves out hydrogen's and helium's constants until D232 (D233). P1 must ask `name_phase` in `stream.rs`.
- **D233 (2026-12-26, [Opus]; rulings by the M5 coordinator):** `solve` made its own configuration of the equation of state and left out three parts. One function makes it now. **A liquid could be missed in `solve`:** water with carbon dioxide or hydrogen sulfide beside heavy oil lost its liquid water (44 % of one stream); diethylene glycol boiled 4 to 6 K too low.
  Of 6,094 recorded requests 14 move, of the cases none. Hydrogen's and helium's constants stay off until D232. **Known limits:** the flash stops at three phases; an oil in a glycol- or methanol-rich liquid can still be missed (37 of 28,425 ordinary random states); crude oils alone split into three liquids. New cases V220, V221. Random flashes are 12 % slower, over the limit of 3 %: accepted, the old answers were wrong (benchmark 05 +1 %, not +23 as first measured).
- **D230 (2026-12-25, [Opus]; rulings by the M5 coordinator):** the failed limits of the Lee-Kesler-Plocker model. 16 K_ij fitted to measured data, 9 of them of hydrogen, whose printed ones miss measured bubble points by 8 to 79 %; cross-validated 4 to 10 % now, and gas densities improve.
  **Still failed:** measured bubble points 5.41 % (was 6.52; limit 5; Peng-Robinson 5.40), because the mixing rule cannot follow carbon dioxide with C6 to C10; pure hydrogen 1.4 % at 150 atm (the cure spoils its mixtures); 12 values of the tables of 1975, where our values hold at 40 digits.
  One fitted value, methane + n-hexane, was withdrawn: worse on unseen data. Hydrogen + n-hexane is 22 % off and says so. Hash unchanged; the full check passed on D230 and D184 together.
- **D184 (K3, 2026-12-25, [Opus]; design approved by the owner; rulings by the M5 coordinator):** the GERG-2008 equation is in `fs-thermo` (`gerg`), a kernel no package uses yet. All tables typed twice, no difference; NIST's test density to 1e-15. **Measured density of natural gases 0.03 to 0.16 % off** (six gases, 748 points; Peng-Robinson 1.9 to 4.0, Lee-Kesler-Plocker 0.2 to 1.0).
  The present flashes take it as it is, also in the small window beside the critical region where neither the gas nor the liquid branch reaches the pressure. **Failed limits, accepted:** u, h, g of the NIST point (a constant of the ideal gas, 3e-8), one compound in two halves (a property of the equation), CoolProp's density of compounds with newer equations there,
  water's vapour pressure (0.18 %, limit 0.1), Cp0 of six compounds against the model's own (up to 0.36 %, limit 0.2). Bubble points of heavier mixtures are no better than Peng-Robinson's (6.5 against 4.5 %; n-butane + n-nonane 55 %). Hash unchanged. A PT flash takes 2 to 9 times Peng-Robinson's time, the bubble and dew points of a stream 2.5 times.
- **D183 (2026-12-25, [Opus]; design approved by the owner; rulings by the M5 coordinator):** the Lee-Kesler-Plocker model (`crates/thermo/src/lkp/`, task K2 of D181), a kernel no flash or package uses yet. Derivatives agree to 1e-10; natural gas Z 0.20 % off. **Failed limits:** measured
  bubble points 6.5 % off on 485 points of 41 binaries (limit 5; Peng-Robinson 5.4), worst for carbon dioxide with C6 to C10; 67 of 420 values of Lee and Kesler's Tables 8 to 14, cold liquid, up to 0.9 % off (the printed tables contradict each other there); hydrogen at 150 atm 1.4 % (limit 1).
  Pairs beyond Table I by Plocker's figures, hydrogen sulfide by carbon dioxide's values: 12 tested, 5 within 10 %, 7 warned (11 to 17 %). Nitrogen with n-heptane and heavier is refused. Hash unchanged.
- **D182 (K1, 2026-12-25, [Opus]; rulings by the M5 coordinator):** the CPA equation is in `fs-thermo` (`cpa`), tested, and used by nothing yet: no package, no output changes (hash as main's, eb9bc16abe4202be; the full check passed on D182 and D183 together). The present PT, bubble and dew point flashes take it as it is.
  **Failed limits:** vapour pressure of propylene glycol against Derawi 2003 (1.89 %, printed 4.78), three rows of TEG + water at 297.6 K (k 0 and Elliott), pentanol's monomer constants. Slower than SRK by 2.5 to 18 times per ln phi. Next: the CPA data (step D).
- **D180 (2026-12-25, [Opus]; rulings by the M5 coordinator):** ethylene, diethylene and triethylene glycol are in the database (58 compounds), and propylene glycol with water is one liquid. **Gas drying with triethylene glycol is not for final design:** on 59 measured states of dried gas the water is 9.2 % off on average, but above
  98 mass % glycol about 25 % too dry (33 % at worst), the unsafe side. Ethylene and propylene glycol with water meet every limit; diethylene glycol rests on one paper. **Failed limits:** triethylene glycol (bubble point 1.76 K, water activity 0.024, dew point 5.5 K at worst), ethylene glycol's vapour pressure (18 %), liquid heat capacity of triethylene glycol (10 % low),
  water in methane above aqueous ethylene glycol (11.5 %, limit 10); three gases in ethylene glycol, one in diethylene and one in propylene glycol are shipped below their limit, warned. BTEX in glycols: not usable. Refused: triethylene glycol's viscosity, hydrates with glycols, conductivity and tension. Density with water is now 0.6 to 1.2 % off (was 1.2 to 3.3).
  39 of 32,618 existing numbers moved, all explained in D180. Hash 70a6d29b0a62f61e to eb9bc16abe4202be. V085 to V093. Next: diethanolamine (needs a paid paper), triethylene glycol's viscosity (Neerup 2025, site down).
- **D181 (design approved by the owner 2026-12-25; [Opus]; docs only; rulings by the M5 coordinator):** CPA, GERG-2008 and Lee-Kesler-Plöcker are brought forward from milestone 8: `docs/PACKAGES-DESIGN.md`. On data neither was fitted to, CPA beats Peng-Robinson for gases and hydrocarbons dissolved in water, methanol, ethanol and ethylene glycol lost to the gas; **for drying gas
  with TEG Peng-Robinson is the better package** (13 to 17 % off on measured gas; published CPA 41 to 55 %; limit 10). Hash unchanged. Next: D182 (CPA model) and D183 (Lee-Kesler-Plöcker model), then D184 (GERG-2008); the interface step D186 merges after M6-2. CPA's published constants are read in their original papers. Wanted, not blocking: Trancoso 2024, Tsivintzelis 2010 and 2011.
- **M6-1B built (2026-12-25, [Opus]; D192; rulings by the M6 coordinator):** every unit works on one interface, `Fluid` (`crates/unitops`), for the cubic packages and IF97; the two valves are one unit; `crates/solver` orders and solves a flowsheet without loops, and a loop is never reported as solved. All later units have their files, as stubs.
  **No existing number moved:** 5,512 recorded answers byte for byte, x86_64 and wasm32, and the 34,752 numbers of the cases. Changed on purpose: a relief valve no longer fails the solve, and a wrong graph (one stream to two consumers, an unknown id, ...) is `invalid`; six kinds of it were `converged`.
  **Found, two faults of the energy flash** (Milestone 6, known faults): a valve outlet 2,572 J/mol short is reported as `converged`. **Failed limit:** the steam valves are 5 to 7 % slower (10 to 15 us on 209 us; limit 3 %); three valves on Peng-Robinson 19 % faster. Hash eb9bc16abe4202be to d9fbc8b104d26f04 (V103, V104). Next: M6-1C and M6-1D, then M6-2.
- **M6-1A built (2026-12-24, [Opus]; D191; rulings by the M6 coordinator):** the whole contract of a solve. Every field is used or named in a message; a hypothetical by boiling point or molar mass is completed by estimates, each named; new stream keys: molar enthalpy, standard liquid volume, Cv, Cp/Cv,
  kinematic viscosity, bubble and dew points (`saturationFor`). Benchmark 18 passes. **No existing number moved** (31,708 of the cases; 117,867 of 1264 requests, x86_64 and wasm32). **Failed limits:** benchmark 17's water density (+1.04 %, limit 0.5), V031's liquid (-0.76 %, limit 0.5). **Open then, ruled by the M6 coordinator on 2026-12-25 (D192), not built yet:** a typed enthalpy without a named
  basis and `a12` / `a21` beside `kij` (both warned now; M6-1C), the water density (a task of its own). The app must send every field of an assay's hypotheticals back. Hash 47ad3a6c8d1ba93b to 70a6d29b0a62f61e (new cases only: V031, V100 to V102).
- **Milestone 6 designed and approved by the owner (D190; 2026-12-24, "Approve all"; [Opus]; docs only):** `docs/M6-DESIGN.md` covers every unit operation, the black-oil package and the solver, with worked examples and case numbers V100 to V199. No code, hash unchanged. Reviewed by the M6 coordinator:
  13 corrections made, C1 to C10 ruled; O1 to O6 answered by the owner. `solve` will estimate what a hypothetical lacks and name each estimate (O6, amends D156 Q-G1; task M6-1A). Next: M6-1A. Beggs and Brill 1973, Payne 1979 and Hooper 1981 are in hand: two-phase pipes, level, uphill and downhill, and nearly all fittings are in M6-6 (C6, C10).
- **D179 (2026-12-24, [Opus]; ordered by the owner; rulings by the M5 coordinator):** methanol, ethanol, propylene glycol, monoethanolamine, methyl diethanolamine and sulfolane have a liquid viscosity, pure and (but sulfolane) with water at any share, two together, and with
  carbon dioxide on monoethanolamine. Our own regression; on papers it had not seen 2.5 to 4.8 % off on average, loaded amine 2.7 %. **Failed limits:** monoethanolamine (84 % of points within 10 %, 90 asked), propylene glycol below 263 K (10.8 %, limit 10). Propylene glycol and
  methyl diethanolamine pass with one and two bad papers left out. Refused with reasons: sulfolane with water, solvents with 10 to 90 mol % hydrocarbon, two solvents nearly dry, carbon dioxide in other amines. **The flash has no amine chemistry: it may find far too low a loading.** 2 of 31,287 existing numbers moved, both V079. Hash e29eb929c42022e5 to 47ad3a6c8d1ba93b. V081 to V084.
- **D178 (2026-12-24, [Opus]; rulings by the M5 coordinator):** the tension of water is now that against the gas or oil beside it, not pure water's: error on measured points methane 12.7 to 5.9 %, hydrocarbon liquids 58 to 3.0 %, carbon dioxide 83 to 8.3 %
  (**failed limit**: 92 % of points within 20 %, 95 asked; warned). Liquid nitrogen's surface tension is right (was 79 % low). D177's limits checked on data: solvents in water 1 mass %, alcohols in hydrocarbons 10 mol %; CO2 up to 20 mol % no longer takes the conductivity of a liquid (1.5 % off on nine measured points); traces of amines, glycol and R134a no longer take a gas's
  viscosity. 62 dense-gas conductivities of V077 moved (4.7 % at most, carbon dioxide above 2 mol %); no other engine value of an existing case. Hash 697bde77afdef2ec to e29eb929c42022e5. V080. HYSYS gives pure water's tension everywhere; the engine differs on purpose.
- **D177 (2026-12-24, [Opus]; the owner: "Fix all four"):** four faults found by an independent audit of M5 are fixed. The D86 to TBP constant for 100-90 % was a misprint (0.1403, now 0.1740): end points were 7 to 22 K too low. Complete D2887 and D1160
  curves are accepted; **D2887 is now taken as the TBP on mass by default** (API draft). Solvents above 2 mass % have no viscosity instead of a silent wrong one. Traces no longer remove conductivity or surface tension. Hash 004d6a78e1b132cb to 697bde77afdef2ec;
  15 existing numbers moved, all V071. Next: milestone 6.
- **D176 (2026-12-23, [Opus]; rulings by the M5 coordinator):** a user's measured viscosities (`assay.kinematicViscosities`, any number) correct the pseudo-components, and streams of the oil have them. Out of sample, RMS factor: below API 20
  one point 5.34 to 1.68, two points 3.59 to 1.10; API 20 and above two points 1.50 to 1.25. **Failed limits:** API 20 and above with one point (2.52 to 2.64 on the set as fixed; 1.78 to 1.29 without gelled states), live oils of API 20 and
  above (1.19 to 1.29), V078 at 0 to 15 C (1.78, limit 1.29). Oils below API 20 answer by default from 60 K below their points upwards. No existing output moves; hash a14da22862d94377 to 004d6a78e1b132cb (V078 only). **Flowstead must send `viscosityCorrection` back.**
- **Milestones 5 and 5A closed (2026-12-23; D175; docs only):** every row checked against its decisions and merged PRs. Complete check on main c67903c
  green on x86_64 and wasm32: 575 cases, 0 blocking failures, hash a14da22862d94377. Open limits and follow-ups: one list under milestone 5. Next:
  milestone 6.
- **Milestone 4 closed (2026-11-21; D135; owner's rulings: R16 first, then closed; docs only):** all 15 rows M4-0 to
  M4-14 checked against their decisions and merged PRs: all done. 13 deferred or open items are listed under Milestone
  4 (D136's known failures included). Hash unchanged (dc16c678a608b247).
- **R16 ingested (2026-11-21, [Opus]; D136; owner's rulings via the main session):** HYSYS (Ng & Robinson) against
  Deaton and Frost beside the engine, report-only (`V044-hysys-r16-*`). HYSYS minus measured: methane-propane -0.16 K;
  gases A to K n-butane -2.12 K on 76 of 90 points (14 "Ice Forms First", no value; the bias is understated); isobutane
  +1.44 K. D127's 22 checks are live, with the judged set computed in the target and the ice-first points judged:
  A, B, C, D, H, J, K pass. **Known failures** are F, G and I, each failing on a sub-zero engine result at an ice-first
  point (F 765.32, G 758.42, I 792.90 kPa; J 882.53 also sub-zero, passes). Gas E has **no judged points**. New
  runner statuses `known-failure` and `no-points`. Open: judged sets of 1 or 2 points make D127 fragile; its lumping
  rule may need review. Hash 3013a2066b73252b to dc16c678a608b247 (new cases only).
- **M4-14 done (2026-11-19, [Opus]; D134; owner's ruling):** methanol / water refit on the water activity
  (Kurihara 1995 gamma2, x_m <= 0.35), tested on Kurihara 1993. **No allowed form passes:** the constant (-0.1005)
  meets gamma_w (0.0068) but misses bubble T (2.31 K) and y (0.0325); k1T and k2/T meet bubble T and y but miss
  gamma_w (0.027, 0.025; limit 0.010). Methanol / water goes on the CPA list; the k_ij stays -0.0729, with the owner's
  CPA-list label and a stream warning (text only); methanol stays refused; V051 report-only. Hash unchanged
  (3013a2066b73252b).
- **M4-13 built (2026-11-19, [Opus]; D132; owner's rulings, R2 by the coordinator):** methanol inhibition built,
  tested on Ng and Robinson 1985 (V051, 100 methanol points), and kept **refused**.
  - 7 of 12 (gas, wt %) groups fail the ruled 1.0 K: the engine is warm, up to +3.2 K at 20 wt % (C2H6 baseline
    +0.19 K). Cause: the D130 methanol / water k_ij gives a water activity coefficient 4 to 7 % high at Kurihara's own
    states. The error is on the safe side (over-dosing).
  - V051 report-only; the solver runs only in the report-only entry points. Glycols, the other hydrophilic compounds
    and salts stay refused with named reasons. Methanol / hydrocarbon k_ij 0: warned; 1 to 21 % methanol in a
    liquid former.
  - New task M4-14: refit methanol / water with gamma_w in the objective. Hash 346a47a0f5e3e95c to 3013a2066b73252b (V051 only).
- **D131 built (2026-11-19, [Opus]; owner's rulings on D130's questions; PR waits for the owner's OK):**
  - PR #59 (D130) merged, 4ae8867.
  - Trend tolerance 0.025 stays; n-pentane keeps 0.5.
  - Below the 2x standard, adopted: CO2 0.11942 + 2.45014e-4 T (9.70 % against 9.74 % for SW92's value), n-decane
    0.4604, m-xylene 0.40734 - 36.5317 / T. n-octane is unchanged.
  - Ethanol, MEA, MDEA take their D130 constants, labelled "on the CPA list", with a warning. Sulfolane stays 0.
  - Hash 7d79daf6252a8ed2 to 346a47a0f5e3e95c (625 numbers, from CO2; largest: gas s water dew T -0.023 K).
- **M4-8 closed (2026-11-19, [Sonnet], mechanical; D133; docs only):** the phase-label scope is built (D91 two-phase, D99
  properties, D101 `liquid3`, D108 aqueous = `liquid2`); row marked done. Hash unchanged. One open item, not
  blocking: the two-vapour-like demotion branch (`labels`) has no test.

- **M4-7 built (2026-11-19, [Opus]; D130; PR waits for the owner's OK):** water-pair k_ij fitted by the engine and
  tested under the owner's rulings.
  - Objective: the water content of the non-aqueous phase (bubble P for the polar pairs). Standard: out-of-sample
    AAD <= 2 x fit, at most 20 % (SDS-81) or 10 % (gases); polar 1 K and 0.02.
  - **Adopted (16):** isopentane, n-hexane, n-heptane, n-nonane, C11-C13 (298-313 K only), cyclohexane
    (k0 + k2 / T), benzene, toluene, ethylbenzene, o- and p-xylene, N2, H2S, methanol.
  - **Failed, on the CPA list:** CO2, ethanol, MEA, MDEA, sulfolane, n-octane, n-decane, m-xylene; n-pentane by
    0.0007 on the trend. They keep their earlier values, with reasons.
  - The 0.5 placeholders carry the D88-family warning. Neopentane is now an sH former. Spycher App. A (281 rows) and
    Schatzberg transcribed from the page images.
  - Hash 5103ce9e99a2a734 to 7d79daf6252a8ed2 (637 numbers in 15 V044 / V048 / V049 parts; largest: gas s water dew
    T +0.052 K). Owner's questions in D130 "Open".

- **M4-5 done (2026-11-19, [Sonnet], mechanical; D129):** measured water-pair, inhibited-hydrate and Qian k_ij(T) data
  transcribed with source, table and page: `validation/literature/water-pairs/` (SDS-81 evaluation tables of 21
  compounds, 1332 values; VLE for methanol, ethanol, MEA, MDEA, sulfolane, TEG; CO2, H2S, N2 and Ar / CH4 gas sets),
  `validation/literature/hydrate/inhibited/` (Ng and Robinson 117, Ross and Toczylkin 52), `validation/literature/kij/`
  (Qian water row). Counts match the survey except 7 listed differences (README). No fitting; hash unchanged
  (5103ce9e99a2a734). Open: Chouireb 2018 SI, propylene glycol / water, Spycher Appendix A (not transcribed).

- **D128 (2026-11-18, [Opus]; the owner's sources):** [MSR88]'s fitted range (p. 2665-2666: 250 to 305 K, 0 to 500
  atm) built as a result note; Table 6 checked against the paper. The sH former list cited to Sloan and Koh 2008
  Table 2.7 p. 83 (28 guests; the proposed list confirmed), no longer provisional. Hash unchanged (dadf89dee3d32aee).
- **M4-6 done (2026-11-18, [Opus]; D125; owner's rulings "as proposed"):** "Steam Tables (IAPWS-IF97)" (aliases
  "IAPWS-IF97", "IF97"), pure water: Regions 1 and 2, the metastable vapour (not used by solve), backward T(p,h) and
  T(p,s), B23 and B2bc; Region 4 is the M1-7 code. Regions 3 and 5 refused naming the region. Source IAPWS
  R7-97(2012) stored with SHA-256; coefficients parsed from the PDF, not typed. Every verification table passes to the
  printed digits (V050, blocking). Benchmark 02 solves: Tsat 373.1243 K, latent 2256.54 kJ/kg (asserted). Hash
  dadf89dee3d32aee to 5103ce9e99a2a734 (V050 only).
- **D127 (2026-11-18, [Opus]; owner's ruling on D124):** the natural gases' tolerance accepted: gases A to K
  (n-butane), per gas |bias| and AAD <= 1.0 K on the points the lumping rule leaves judged. Built as 22 awaiting
  blocking checks; they run when R16 gives the engine - HYSYS gap. On all points only gas I misses (-1.02 K). Hash
  unchanged (dadf89dee3d32aee).
- **D124 (2026-11-18, [Opus]; D123 step 2):** Deaton and Frost natural gases A to L transcribed (99 points; screenshots
  stored with SHA-256; owner spot-checked). Engine - measured, gases A to K, butane and heavier as n-butane: AAD 0.59
  K, bias -0.47 K, no growth with P (up to 9.4 MPa); as isobutane +1.97 K. Gas L report-only (owner's reading by the
  Btu total). No term error: no engine change. Tolerance proposed (per gas |bias| and AAD <= 1.0 K), owner to rule;
  R16 awaited. Hash 48029d36a4fa84bc to dadf89dee3d32aee (new cases only).
- **D123 (2026-11-18, [Opus]; owner's task and rulings):** the hydrate parity check for R13 gas a. No transcription,
  units or sign error in [MSR88] as built. The engine - HYSYS gap (+1.47 to +2.35 K) is [MSR88] against Ng-Robinson:
  an independent [MSR88] with SRK is +1.54 to +3.01 K. Against Deaton and Frost methane-propane (up to 4.4 MPa) the
  engine is +0.38 to +1.20 K warm: a known model limit, not corrected. Next: gases A to L (owner's transcription;
  "butane and heavier" as n-butane, isobutane as sensitivity) and R16 (drafted). Hash unchanged (48029d36a4fa84bc).
- **M4-4 done (2026-11-18, [Opus]; D122):** hydrate formation T at P and P at T, sI and sII, [MSR88] with the D98
  correction; the stable structure, water reference (liquid / ice), occupancies and notes. Water side: the dry gas
  saturated with water at (T, P) (rigorous ln a_w, or free water). Inhibitors refused until M4-7. V044 passes (AAD,
  reference: methane 3.45 / 5.12 % (2.3 / 3.7), ethane 97.1 % 5.19 / 5.75 % (4.29 / 5.25, rerun by ruling), propane
  1.47 / 4.54 % (1.3 / 5.0)). R13 Part 3 report-only: gas a +1.47 to +2.35 K, gas s -0.01 to +1.25 K. **Provisional:**
  the sH former list (Sloan and Koh 2008 to cite) and the refusal / note wording (final when hydrates enter the
  contract). Not in the contract. Hash 0e41e00b1ced3f1e to 48029d36a4fa84bc (V044 only).
- **D121 (2026-11-18, [Opus]; owner's ruling on D119):** mg/Nm3 added (`NORMAL_DIN_1343`, 0 C, 101.325 kPa), in the
  engine and the contract (`mgPerNm3`, `nmReference`). V049 part 4: HYSYS's 4 gas-state mg/Nm3 within 1.3e-6. Hash
  7c9b607559089c23 to 0e41e00b1ced3f1e (the new case only).
- **D120 (2026-11-18, [Opus]; owner's ruling on D119):** `contentBasisProvisional` removed from the contract; a
  provisional default would be said in the notes. Hash unchanged (7c9b607559089c23).
- **R15 done (2026-11-18, [Opus]; D119):** HYSYS's water content is per standard volume of the wet gas (constant to
  1e-8 over 8 points). `ContentBasis` default `WetGas` decided, no longer provisional. Engine units agree with
  HYSYS's within 1.7e-5 (mg) and 6.0e-5 (lb); V049 added (units blocking; y parity report-only: gas a inside 3 %,
  gas s 7 MPa -6.2 %). mg/Nm3 open (no 0 C reference). Hash 04ddacffe9c0ec8e to 7c9b607559089c23 (V049 only).
- **D118 (2026-11-18, [Opus]; owner's ruling "fix both"):** early stops of Q's minimisation measured. The rigorous
  flash's Newton absorbs them. Free water reported 2 of 498 pool states with residual above 1e-11. Fixed: free-water
  SS also needs the residual below tol; Q's active set drops a zero phase whose direction points down; a stop
  short of the gradient test only at rounding (8 ulp), else NotConverged. Hash unchanged (04ddacffe9c0ec8e).
- **M4-12 done (2026-11-18, [Opus]; D117):** the free-water PT flash converges just inside water dew points. Root
  cause: Q's minimisation stops at the rounding of Q with the aqueous amount below 1e-6, a two-cycle of 1.8e-9 in
  `ln x_w` (tolerance 1e-11). Added dominant-eigenvalue extrapolation and a Newton finish. Sweep 40 agree, none
  excused (was 6). Hash unchanged (04ddacffe9c0ec8e).
- **D116 (2026-11-18, [Opus]; owner's rulings on D115):** at VF 1 the single non-aqueous phase is the gas whatever
  its label, reported as vapour (as D73). Sweep 34 agree, 6 excused (was 12), all M4-12's. New task **M4-12**
  (high priority): the free-water PT flash's convergence. Hash unchanged (04ddacffe9c0ec8e).
- **D115 (2026-11-18, [Opus]; owner's rulings):** `water_dew_p` did not miss anything. For methane with 0.1 %
  water at 300 K no dew pressure exists: the saturated content has a minimum of 1.10e-3 near 9 MPa. The M4-10 T-VF
  "dew point" was a phase-label flip, which is now refused.
  - `water_dew_p` scans ln P and reports every dew pressure (lowest primary, others with a note).
  - Free-water VF results carry the note "other states with this vapour fraction are not searched".
  - Sweep: 28 agree, 12 found only by the water dew module (two explained VF-flash limits). Hash unchanged
    (04ddacffe9c0ec8e).
- **M4-10 done (2026-11-18, [Opus]; D114):** free-water mode in the PH, PS, P-VF and T-VF flashes and valve outlets.
  - Owner's rulings: VF of the whole stream; the lever rule inside a jump; no aqueous phase where pure liquid water
    cannot exist (non-PT flashes only; the PT flash still refuses).
  - The API uses them under `free_water`; the "PT flash only" warning is gone.
  - Round trips PT -> PH / PS -> PT: worst 1.6e-11 K. hash unchanged (04ddacffe9c0ec8e).
- **M4-11 done (2026-11-18, [Opus]; D113):** the water dew point and water content in the flowsheet contract.
  - `waterDew` (opt-in; null or false, off): every solved material stream gets a `waterDew` block: dew T at its P,
    dew P at its T, the saturated content of its dry gas at its T and P; the ice members below 0 C; each with its
    basis, references, content basis and the engine's notes. Engine units (mg/Sm3, lb/MMscf).
  - `waterContentBasis` (null, "wet_gas", "dry_gas"): **the default wet gas is provisional until R15**, marked
    `contentBasisProvisional: true`. New reason codes `noWater`, `waterDewFailed`.
  - Hash unchanged (04ddacffe9c0ec8e).
- **D112 (2026-11-18, owner's rulings on D111; built by [Opus]):** PR #38 merged; hash 04ddacffe9c0ec8e approved.
  R15 approved and added to HYSYS_REQUESTS (open: the owner's readout).
  - PR #37 merged.
  - V047 data deviation printed only until M4-7; V048 gas a blocking (1 K, 3 %) and passes; gas s report-only until
    M4-7.
  - Ice is on the EOS liquid's basis (anchored at 273.16 K), with the EOS P_sat note (-2.98 %).
  - Content basis: R13 cannot decide it (its unit cells are empty). Labelled, default wet gas; R15 drafted in D112
    for your approval.
  - Contract wiring is task M4-11.
  - Hash 160ce5b5d58c9d2c to 04ddacffe9c0ec8e: the V048 frost points only (+0.32 to +0.41 K).
- **M4-3 done (2026-11-18, [Opus]; D111; PR open, waiting for the owner's OK on the hash):**
  - water dew T, dew P and saturated content (W1 rigorous and free water), with the frost point (B2) below 0 C;
  - the envelope's three-phase check.
  - V047 (round trip over the V042 points) passes: identity within 5.9e-9 K.
  - V048 (R13) is report-only. Engine - HYSYS dew T: gas a +0.006 to +0.67 K, gas s up to +2.9 K.
  - Hash 3782a5f5054f315b to 160ce5b5d58c9d2c: new V047 / V048 outputs only.
  - Five owner questions in D111.
- **D110 (2026-11-18, owner's ruling; recorded by [Opus]):** plan additions: DQ-5 component library growth (run by
  Claude, open sources only, licence check first), Milestone 5A petroleum assay characterisation (after M4, before
  M6), M6-6B black-oil package alongside M6-6. No more [Fable]: every pending task is [Opus] (design sessions
  included); mechanical tasks may run on Sonnet. Plan only; no code.
- **M4-9 done (2026-11-18, [Opus]; D109):** both pre-existing two-phase failures fixed. Stability: Michelsen's
  trivial test skipped for a trial on the other cubic root (cyclohexane / benzene UV converges). PT Newton: an SS
  step when the bound cut is below 0.1 (water / methane / n-eicosane converges, three phases). V041 full pool at
  1000 states passes. Hash unchanged (3782a5f5054f315b). Thresholds approved; named constants; sensitivity (Z factor
  1.5, 3; cut 0.05, 0.3) passes after a tiny-step acceptance rule was added to the PT Newton.
- **D108 (2026-11-18, [Opus]; owner's rulings on D105):**
  - Non-PT streams under `free_water` are warned by object and flash.
  - An aqueous phase is always `liquid2`, in both modes and with one liquid too (amends D91, D101).
  - Hash unchanged. Phase keys moved for gas / water and single-phase water streams; benchmark 02 is 17 of 32
    within tolerance, was 20 (printed, not asserted).

- **D107 (2026-11-18, [Opus]):** the water liquid-enthalpy offset is HYSYS-side. The A, B, m_hi fit fails out of
  sample (HYSYS's P_sat worsens from 1.8e-5 to 1.9e-4). No PR a(T) consistent with HYSYS's own P_sat explains more
  than 0.08 of it. No model change. V046 is blocking (vapour 0.001, liquid 1.5, with spans); hash unchanged
  (3782a5f5054f315b). R12c (b)'s H came from a HYSYS adjust (owner).
- **R14 (2026-11-18, [Opus]; D106):** V045's water offset is all departure. The vapour at 10 kPa matches HYSYS to
  0.001 kJ/kgmole (the ideal gas and reference agree); the liquid is -1.37 at 10 kPa and -0.62 to -0.45 at 20 MPa.
  An offline fit with about 1e-5 relative changes in A, B and m_hi closes it (rms 0.014); hypothesis only. V045 is
  blocking (span 0.1685); V046 is new and report-only. Hash 3782a5f5054f315b.
- **D105 (2026-11-18, [Opus]; owner's rulings on D103):** `waterHandling` in the flowsheet contract (null,
  "rigorous", "free_water"). The free-water phase gives `Water: 1` alone, with the reason code `freeWater`. A feed
  without water gets the rigorous result with the no-water note alone. Hash unchanged (86d00e31601c1126, D104's).

- **D104 (2026-11-18, [Opus]):** R12b and R12c stored. HYSYS's water alpha switch is between 277.10 and 277.11 C;
  `PR1980_HYSYS` now switches at sqrt(Tr) = 0.922 (inferred; HYSYS parity only, default unchanged). New case V045
  (194 points, all pass, engine - HYSYS -0.62 to -0.45 kJ/kgmole). HYSYS's PH inside the jump returns the lower state,
  as D71. Hash 86d00e31601c1126 (V045 only; no existing output moved).
- **M4-2 done (2026-11-18, [Opus]; tagged [Fable], run on Opus; D103):** free-water mode, `flash_pt_water` with
  `WaterHandling`. Refusals: the hydrophilic set, SO2, no liquid water. Sour warning. Zero-solubility limit: every
  gap is 1.00 to 1.04 s, and below 6e-10 where s < 1e-9. Water ln f within 7.5e-14 of pure liquid water's. Sour-gas
  shortcut: about +0.015 % in the water contents. Hash unchanged (96bf6528f60f73ef). Not wired into the API.

- **D102 (2026-11-16, [Opus]; owner's digest v6):** R12 and R13 stored (`validation/hysys/2026-11-16-R12-R13/`). The
  R12 expected values were computed at 20 kPa by error (Pa / kPa slip). At 20 MPa the engine matches HYSYS within
  0.62 kJ/kgmole and to 0.01 in slope; PH 282.7645 C against HYSYS 282.7603 C. HYSYS's switch lies between 277.10 and
  280.00 C (R12b open; switch unchanged). R13 recorded for M4-3, M4-4.
- **M4-1 done (2026-11-16, [Opus]; tagged [Fable], run on Opus; D100, D101):** three-phase PT flash, D99's
  relabelled-phase properties, `liquid3` in the contract, solid-CO2 warning (CO2 triple point 216.592 K entered).
  V030 passes; hash 96bf6528f60f73ef approved. Cyclohexane / benzene UV failure is pre-existing (M4-9).
- **D99 (2026-11-16, [Opus]):** rulings on the M4-0 open items: SO2 refused in free-water mode; relabelled phases
  get their new label's properties (in M4-1); sH warning wording; R12 and R13 run by the owner, M4-1 not waiting.
- **M4-0 approved (2026-11-16, [Opus]; D98):** the whole design. [MSR88] misprint (dmu0(ice) = dmu0(liq)); Deaton
  and Frost 1946 stored; V044 tolerance fixed before any run. Next: M4-1 in a new session.
- **M4-0 step 5 (2026-11-16, [Opus]; D97):** hydrates H1 ([MSR88] one set), sI/sII (sH warned), water side by
  EOS / free water / MSR88 ice reference, inhibitors refused until M4-7; V044 designed (data awaited). R13 added.
- **D96 (2026-11-16, [Opus]):** V043, independent low-T water contents: Mohammadi 2004 methane AAD 1.73 %, ethane
  3.73 %; Chapoy 2003 near 1 MPa mean -4.35 % (rows above 5 MPa excluded, reason recorded). Limit: below 37.8 C
  validated only to about 3 MPa.
- **M4-0 step 4 (2026-11-16, [Opus]; D95):** water dew point W1 (minimised aqueous trial), B1 + B2 (subcooled-liquid
  dew point and ice Ih frost point, IAPWS R14 / R10), specifications with named reference conditions.
- **D94 (2026-11-16, [Opus]):** Graphify removed (`graphify uninstall --purge`, leftovers deleted; the package stays
  installed). Token rules and the handoff block added below.
- **M4-0 step 3 (2026-11-16, [Opus]; D93):** free-water mode F2 designed (THERMO-DESIGN 9): rigorous default,
  FreeWater option with its note, refusals (hydrophilic set, no liquid water) and the CO2/H2S warning; limit test
  for M4-2. Next: step 4 (water dew point), stopped for the owner's ruling.
- **D92 (2026-11-16, [Opus]):** `docs/DECISIONS-INDEX.md` (read DECISIONS.md by section). Graphify trial: graph built
  (graphifyy 0.9.111; 1,973 nodes, 4,906 edges; code only, local, not committed); no token saving on the measured
  task and cross-crate callers missed; owner to decide whether to keep it.
- **M4-0 step 2 (2026-11-16, [Opus]; D91):** phase labels L2: every phase by the phase identification parameter,
  liquids keyed liquid1 (hydrocarbon-rich) and liquid2 (aqueous). Applied where results are reported; no number
  moved, no V-case or benchmark relabelled (only the water / sulfolane test splits). Next: step 3 (free-water mode).
- **M4-0 step 1 (2026-11-16, [Opus]; tagged [Fable], run on Opus by the owner's ruling; D90):** water k_ij and alpha.
  Option A (one k_ij per water pair). Default: methane 0.4977, ethane 0.4888, propane 0.5339, n-butane 0.5380
  fitted by the engine (equal to the owner's to four decimals; V042: AAD 2.56, 4.90, 5.20, 8.86 %); N2, CO2, H2S from
  SW92 (provisional); other hydrocarbons 0.5. PR1980 alpha kept; SW92 Eq. 9 + Table 5 as a named option with a
  below-75 C warning. Next: step 2 (three-phase flash), stopped for the owner's ruling on phase labels.
- **D89 (2026-11-16, [Opus]; owner's ruling, amends D80):** no GitHub runs. `ci.yml` starts only on a manual run,
  and only when the owner asks. Every check runs locally on Windows before each commit (fmt, clippy, tests with the
  determinism hash, validation, data tests) and wasm32 under wasmtime v50.0.1: `tools/check-local.sh`. The wasm32
  hash equals the native Windows hash (26931b4453f10f34). **macOS and Linux arm64 are unchecked from now on.** Last GitHub run: 43827507985 (merge of #15).
  M4-0 runs on Opus by the owner's ruling, section by section, with a stop for each real choice.
- **Milestone 3 closed (2026-11-16, [Opus]):** PR #15 merged (986c283) after the manual all-platform run (all 10
  jobs, the same hash on five targets) and its own CI (7 jobs). Next: M4-0 ([Fable] design session); the owner
  chooses the model.
- **D88 (2026-11-16, [Opus]; owner's rulings):** Herrig's Table D.1 c0 = 3.0 recorded as a misprint (c0 = 4.0
  reproduces Table D.1's a1, a2 to all printed digits from the reference state; `data/tools/herrig_mea.py`); MEA Cp
  range 283.7 to 675 K, up to 9 MPa, final. Water / PG or sulfolane results with two dense phases carry the warning
  "water pair k_ij not available; a liquid split may be false". New tasks M4-7 (water-pair k_ij, class A) and M4-8
  (labels of two dense phases, proposed).
- **M3-8 (2026-11-16, [Opus]; D87):** determinism hash `26931b4453f10f34` (204 cases, 14,314 numbers) over every
  validation output's bits; checked by `crates/validation/tests/determinism.rs` on the four native platforms and
  wasm32 (Node WASI) in CI. Windows matches locally (twice, and on a second thread); the other platforms: CI.
  Closes milestone 3 (M3-11 only if profiling asks).
- **D86 (2026-11-16, [Opus]; owner's rulings):** PRs #13 (merge cceb768) and #14 (merge f2f8fd6) merged; main
  green on all four platforms after each. PG keeps the Eisenbach set (IUPAC values as cross-checks in the notes;
  replaces D81 ruling 2). MEA complete: Cp from Herrig 2018 (stored as 1 + c0, owner to confirm against Table D.1),
  Hf and S from HYSYS; provisional range 283.7 to 675 K, refused outside. Incomplete tier: eight compounds.
- **M3-10 (2026-11-16, [Opus]; D85):** TV and UV flashes (nested). V041 passes: round trips within 1e-8 (worst
  dP/P 5.1e-9 over the V027 grid and 100 random states in CI; 1000 by hand). Fix in `flash_t_vf` / `flash_p_vf`
  at vapour fractions within 1e-6 of a saturation line. Limit: VLLE regions (two-phase flash not single-valued)
  until M4-1.
- **D84 (2026-11-16, [Opus]):** Tb regraded without Wikidata (39 verified to single source; methane, ethane,
  propane, water stay verified by NIST SRD 69). Tb from the papers: n-C20 616.838, butadiene 268.747, MCP 344.962,
  MCH 374.084 K. **Held for the owner:** PG (IUPAC Tc, pc pass the checks but PR's vapour pressure drifts to +33 %
  at 350 K and -14.5 % at 620 K against Eisenbach; liquid density -8.7 %; spurious PG/water split) and MEA Cp
  (range not in the repo; would make MEA complete through HYSYS's Hf and S).
- **D83 (2026-11-16, [Opus]):** V019's T differences by Richardson extrapolation, limit 1e-6 kept: with PG's
  IUPAC constants 1.905e-6 to 1.1e-9 (Cp^r), 1.767e-6 to 4.51e-7 (ln phi, v). PG itself held again (see D81).
- **D82 (2026-11-16, [Opus]):** default branch renamed to `main` (PRs #13 and #14 retargeted, not merged); CI
  triggers name `main` only.
- **D81 (2026-11-16, [Opus]; owner's rulings 1, 3, 4, A, B):** incomplete tier (the nine compounds without Cp: TP
  flashes and VLE only; PH, PS refused naming the compound; out of the picker). The literature reference set
  refuses the ten HYSYS-only compounds, naming the value. `solve` reports T,P and vapour-fraction streams with
  MEA, with H, S and Cp as `missingData` reasons; H-specified streams and energy units refused. Tb of n-C13, C14,
  C16 from Ambrose-Walton, not Wikidata. M3-9 accepted. **Held:** propylene glycol's IUPAC critical point (built;
  V019 truncation error 1.9e-6 against 1e-6, owner to choose the fix). Sources for Cp, Hf, S proposed in D81.
- **D80 (2026-11-15, [Opus]; owner's order, run locally from now on):** CI runs once per change. It runs on a
  push to the default branch or on a PR into it, and a newer push cancels the older run. PRs test on ubuntu-latest
  only; the default branch and manual runs test on all four platforms. Estimate: about 21 billed minutes per PR
  push instead of 160. Local checks on a00d7f6 (Windows) match the cloud state: 230 tests pass (1 ignored, DEA),
  47 data tests, validation 204 cases with 0 blocking failures, fmt and clippy clean. Rule: every check runs
  locally before a push, and pushes go in batches.
- **M3-9 (2026-11-15, [Opus]; D79):** the reference script's own critical point for V026 (Gibbs-form conditions):
  374.158166 K, 9853.707 kPa; the engine's Heidemann-Khalil within 3e-7 K and 0.03 Pa, the envelope within 1.2e-5 K
  and 0.49 Pa; six bubble and dew pressures matched to 1e-9. Open: published data for the binary (needs a paper).
- **Owner's answers (2026-11-15, [Opus]; D78):** molar mass from the formula with the CIAAW 2024 abridged standard
  atomic weights (largest change H2S -143 ppm; no validation outcome moved); Q12 checklist cites every source;
  waiting list R12 only; the Cp/Hf/S gap of 15 Q12 compounds recorded with proposed sources (D78). PR #14 green on
  ad07ff7.
- **Owner's digest v2 (2026-11-15, [Opus]; D77):** MEA from Herrig 2018 (Q12: 17 of 18 with Tc); omegas for n-C13, n-C14, n-C16, n-C20, butadiene, MCP, MCH from the papers (all within 6e-5 of the owner's); 55 compounds in the database; no Lee-Kesler omega shipped (no class A Tb; listed); MEA density test active (PR volume, mean +3.7 %); DEA pending; V020 pure-limit identity amended.
- **Owner's digest (2026-11-15, [Opus]; D63 addendum, D75, D76; branch claude/new-session-axesba):** Gao (35) and Nishiumi (150) k_ij tables asserted; H2/He quantum-gas constants built (default on), V038 H2/He now blocking and passing (D66 finding 1 closed); Q12 Tc, Pc for 16 of 18 entered, MDEA, sulfolane and CS2 in the database (47 compounds); amine densities stored, their COSTALD test pending; propylene glycol's Pc 23 % above the measurement, reported.
- **M3-5 (2026-11-15, [Opus]; D74):** phase-envelope tracer and Heidemann-Khalil critical points. PR #12 merged
  before it (CI green on 7c23d92). V018, V023 and V025 envelopes traced end to end; their critical points agree with
  Heidemann-Khalil within 2.3e-5 K and 3.6 Pa; V026's critical point closed. Every point is checked against the PT
  flash and the saturation flashes. The traced line replaces the D68 scan as route 3 (twice as fast; the scan
  missed 10 upper dew points). Also: Q12 checklist (`docs/Q12_CHECKLIST.md`) with molar masses from the formulas;
  IAPWS-IF97 moved to milestone 4 (M4-6).
- **D73 (2026-11-15, [Opus]):** feed streams in `solve` by P or T with vapour fraction, or P with mass enthalpy
  or entropy. Benchmark 02 needs IAPWS-IF97 (milestone 4) and is refused with that reason; its streams with PR
  give Tsat 373.063 K (steam tables 373.124) and latent heat +0.85 %.
- **Owner's rulings on D71 and D72 applied (2026-11-15, [Opus]):** PR #11 merged (CI green on 1e23a17, runs
  43728519483, 43728523737). Water alpha jump: the primary state is the one below the switch, the other is kept as
  `EnergyFlash::alternative`, with a note (PH and PS, liquid at 20 MPa and vapour at 1 MPa, tested). R12 (HYSYS
  check of which state HYSYS returns) added to HYSYS_REQUESTS. THERMO-DESIGN 1.2 corrected. D72 approved.
- **D72 (2026-11-15, [Opus]):** a single-phase liquid stream now gets the default COSTALD pressure correction
  from its own bubble pressure (`stream_props` -> `flash_t_vf`); n-heptane at 25 C, 50 MPa: 718.18 kg/m3 against
  678.59 saturated (HYSYS 717.84 with its constants). This closes D70 ruling 6.
- **M3-6 (2026-11-15, [Opus]; D71):** PH and PS flashes (Stage A); the valve in `solve`. PR #10 merged before it
  (CI green on 110790d, runs 43727274438, 43727278619). V027 passes (worst 3.5e-9 K); V028 / benchmark 05: 287.996
  K, -2.16 K from GERG-2008 (3 K allowed), -0.04 K from DWSIM. Finding: the water alpha jump at 0.85 Tc is
  downward, so a PH value inside it has two solutions (THERMO-DESIGN 1.2 expected none); one is returned with a
  note; owner to choose which is primary. Owner's ruling on Pedersen Eq. 5.6 recorded (D69, regression test).
- **R11 (2026-11-15, [Opus]; D70, VALIDATION 8.11):** batch 3 stored. The default COSTALD pressure correction is
  ruled and no longer provisional: Chueh-Prausnitz 1969 with V*, omega_SRK and the HT79 mixture values, Ps the
  bubble pressure (HYSYS parity, identified from R11). New option: Chueh-Prausnitz 1969 as published; Thomson 1982
  stays an option. V039 (982 points, 25 C, 0.1 to 50 MPa) passes to 0.05 kg/m3 with the engine's own bubble
  pressure. The residual is -0.020 / -0.021 kg/m3 at 50 MPa (as in the owner's session); the 50/10 MPa ratio is
  low by 2.7e-5 (limit 5e-5). H2/He gaps in R8: hypothesis recorded (HYSYS's modified Tc, Pc), waiting for Chueh
  and Prausnitz 1967. 202 tests pass; validation 166 cases, 0 blocking failures. PR #10 green on 45cc8fe before
  this.
- **Pedersen pages (2026-11-15, [Opus]; D69):** PR78 now switches at omega 0.49 as printed (D54 closed; jump
  +0.004250 in m at the switch). Section 4.5 shift constants: as coded, no difference. C7+ shift Eq. 5.6 and the
  temperature-dependent Eq. 5.9 (Eqs. 5.7, 5.8) built as options, with H, S, Cv, speed of sound and Joule-Thomson
  consistent; default still no shift. Sign of Eq. 5.6 ruled by the owner: c = V_EOS - M/rho, as Eq. 4.44 and the
  text on p. 130 require; the printed sign is inconsistent (regression test added). Pedersen C7+ correlations (Eqs. 5.1 to
  5.5, Table 5.3) as `fs_components::pedersen_c7plus`, C7 sanity values reproduced; not yet in `characterise`.
  Table 5.4 fluid stored (`validation/fluids/`). 201 tests pass; validation 164 cases, 0 blocking failures.
- **M3-4 (2026-11-15, [Opus]; D68):** flashes at fixed vapour fraction. V029 passes (four dew points to the
  reference script's digits, first drop, liquid 5 K below); pure fluids, round trips, a retrograde pair, no-solution
  errors; 2,500 random mixtures by hand. Scan in place of the M3-5 tracer (close pairs near a cricondentherm can be
  missed cold: 2 to 3 per 500).
- **Owner's rulings D65, D66 applied (2026-11-15, [Opus]; D67):** PR #9 merged (CI green, runs 43709561912,
  43709567878; main 43712614219). COSTALD default: Chueh-Prausnitz 1969 with Ps = bubble pressure (provisional;
  the flash's liquid gets no correction; a single-phase liquid the saturated density with a note until M3-4);
  Thomson 1982 an option. Tables 3, 4 reproduce the paper. HYSYS Hf and entropy datum entered for 38 compounds
  (V038 run 2: H 25 of 38, S 28 of 38). R11 requested.
- **R8 (2026-11-15, [Opus]; D66, VALIDATION 8.9):** stored (subset of 1,160 points; full grid checksum recorded).
  V038 run 1, HYSYS's constants: 3,931 asserted vapour checks pass; absolute S on HYSYS's datum 900 of 900.
  Reported for rulings: hydrogen and helium departures, polar compounds' H and Cp above 50 kPa, diethylene
  glycol entropy, named points; the D31 datum follows from R7's polynomial to 0.0025 J/(mol K), no 8-figure
  readout needed; run 2 (database
  basis) far off because HYSYS's Hf and datum are entered only for batch 1 compounds; liquid points reported.
- **Same session, after PR #9 opened (2026-11-15, [Opus]):** D63 k_ij entered (`fs_thermo::kij`; Chueh-Prausnitz
  n = 1 reproduces all 66 R9 hydrocarbon pairs; Nishiumi for N2/CO2/H2S pairs; `solve` uses them): benchmark 03
  vapour fraction 0.94610 (DWSIM 0.94604), 17 of 27 inside DWSIM's tolerance (11 before). D65: Chueh-Prausnitz
  1969 Eqs. 5, 6 built (Fig. 1 within 0.5 %); V024 shows the COSTALD gap is the saturation pressure, not the
  correlation; the mixture rule and the default wait for the owner (D65).
- **This session, M3-7 (2026-11-15, [Opus]; D64):** PR #8 merged (CI green on all 20 checks, runs 43703715254,
  43703719452; main green, run 43703946026). Stream properties of a flash result (`fs_flash::stream_props`);
  V024 run 1 complete (saturated COSTALD 471.357 against HYSYS 471.3, stream density 40.20 passes); V024 run 2
  through the package reported (7 of 28 inside HYSYS's display tolerance: the critical constants alone, as
  predicted in VALIDATION 8.5). Minimal `fs_api::handle` / `solve` for feed streams; benchmarks 01 and 03 solve,
  05 reports its valve as not solvable (needs the PH flash, M3-6). Finding for the owner: the engine's
  compressed-liquid COSTALD is 1.1 % above HYSYS at V024 (HYSYS's pressure correction differs; D64).
- **This session, k_ij task started (2026-11-15, [Opus]):** source plan and parity against R9 (D63, VALIDATION
  8.7). HYSYS's hydrocarbon k_ij are Chueh-Prausnitz with n = 1 (exact); with the database's Vc, worst 0.0019 and
  V024 vapour fraction +3.8e-5. Gas pairs have no verified open source yet (PPR78 unverified: worst 0.10). Owner's
  rulings recorded in D63: Chueh-Prausnitz n = 1 for hydrocarbon pairs (66 R9 pairs pass the ruled test), Nishiumi
  1988 for N2, CO2, H2S pairs, Gao 1992 as a hydrocarbon option, no PPR78, water in milestone 4. Not yet in code. PR #7 merged (CI green on all 20 checks, runs 43698851577,
  43698856148).
- **This session (2026-11-15, [Sonnet], after M3-3):** batch 2 R7 and R9 stored (D62, VALIDATION 8.6,
  `validation/hysys/2026-11-15-batch2/`); basis-check test `data/tools/test_hysys_basis.py` added: offset = Hf - MW x
  Hig(298.15) holds for all compounds (batch 1: 0.004, batch 2: 0.006 kJ/kgmole; R134a and SO2 stale cells
  replaced by the rule values, proven stale). Nothing else done. R8 still to come. CI: see the PR.
- **Phase:** milestone 3. M3-1 (Rachford-Rice), M3-2 (stability) and M3-3 (PT flash) done. Milestone 2: M2-1 to M2-7 done. Milestone 1: M1-1 to M1-10 done (M1-10 with one deviation, below; M1-5 for 44 of
  62 compounds, 18 gaps, Q12).
- **This session (2026-11-15, [Fable]), third part:** PR #6 merged (CI green on all 20 checks, runs 43676023590,
  43676040709). M3-3 (D61): PT flash and pure saturation. V021, V022, V023, V025 exact values pass; V024 run 1
  passes 22 of 22 against HYSYS; near-critical grid of V026 (441 points) clean; 400 random mixtures in CI and
  70 000 by hand all satisfy the flash identities. Two defects found by the tests and fixed (cancellation in
  `l = z - v`; Gibbs-energy differences below rounding). V026's monotonicity criterion amended. CI of this PR:
  see the PR.
- **Second part (2026-11-15, [Opus]):** PR #5 merged (CI green on all 20 checks, runs 43674617943,
  43674635638). M3-1 (D60): Rachford-Rice solver; 3000 random cases against a double-double reference root (100 000
  more by hand), all within their error bounds; worst 9 iterations in 200 000 cases. Three defects found by the
  tests and fixed (liquid-form cancellation, sub-ulp Newton step, pole-free Newton function). CI of this PR: see
  the PR.
- **First part (2026-11-15, [Opus]; M3-2 core written on [Fable] 2026-11-14):** PR #4 merged (CI green on all
  20 checks, runs 43644829271, 43644862488); PR #3 had already been merged. Owner's rulings applied (D58):
  propylene glycol omega 0.71956 (0 physics failures now), isobutene Cp and methane hf/s accepted, HYSYS-style
  label option, Wikidata confirmed to have no critical constants (18 compounds still missing), R7, R8, R10 in one
  607-row sheet. M3-2 (D59): stability analysis; V023 stability 26 of 26 checks pass at 1e-8 (PR and SRK);
  property test 240 random binaries and ternaries against a brute-force TPD scan, all agree (4000 more by hand,
  all agree); liquid-liquid split pinned. CI of this session's PR: see the PR (checked at the end of the session).
- **Session before (2026-11-14, [Fable] then [Opus]):** DQ-1 to DQ-4 done (D57). CI of the last commit before it
  (3ee3e26, PR #3 head) green on all 18 checks (runs 43643331070 push, 43643362395 PR). Cross-source agreement:
  129 comparisons, 3 disagree; physics checks: 261, 2 fail (propylene glycol's acentric factor); grades in the
  CSV, the TOML and `Sourced::grade`; HYSYS parity panel R10 (30 compounds, 551-row sheet). No property value
  changed. Numbers in "Failing" and D57.
- **Session before (2026-11-14, [Opus]):** PR #2 merged, CI green (runs 43622009742, 43622026889). V033 and V034
  as case files (D55): 1083 checks against HYSYS, all pass (nitrogen with a documented 5e-7 band). Kesler-Lee Cp
  of hypotheticals (D56) from the owner's two sources: n-heptane -1.3 % against Riazi p. 319.
- **Earlier (2026-11-14, [Fable]):** D54 (owner's rulings: HYSYS water-alpha switch default, paper's switch
  an option; API-form molar mass kept and cited through Riazi 2005; PR78 m verified). M2-7 (D53): every literature constant checked and listed in
  `data/LITERATURE_CONSTANTS.md`; two differences reported, nothing changed. Before it: PR #1 (M2-4, M2-5, D49 to D52) merged with CI green on all 18 checks
  (runs 43616336396, 43616366584). M2-6: Criterion benchmarks of `eval` and `eval_with_derivs` (numbers below).
  Before that, D51: Hankinson-Thomson Table 6 entered for 39 compounds; Rackett for
  mixtures; PR volume shift (Pedersen default, Jhaveri-Youngren option); polar warning; density tests against
  NIST and the reference equations; Wikidata tried for Q12 (it has no critical constants).
- **Session before (2026-11-14, [Opus]):** M2-5 (D50): phase label by Venkatarathnam-Oellrich (design formula
  corrected against the paper), `Prop`, the 4.1 reporting rules, overall properties of 4.2. Before it, M2-4 (D49): COSTALD (saturated and compressed), Rackett (pure), Peneloux
  shift, D9 blend; constants checked against Hankinson-Thomson 1979, Thomson 1982, Peneloux 1982 in the owner's
  folder. Earlier the same day: M2-3 (D46), D47, D48.
- **Passing:** `validation/REPORT.md`: 164 case files, 7480 checks, 7030 pass, 0 blocking failures, 0 not run
  (V038: 96 files, 3,931 blocking checks).
  M3-7 (D64): V024 run 1 26 checks, 24 blocking pass (the two compressed-COSTALD checks are non-blocking, below);
  `fs_flash::stream_props` 5 tests; `fs-api` 5 tests incl. benchmarks 01, 03, 05 and same bytes twice.
  M3-3 (D61): V023 vapour fraction 0.9442913843 (PR), 0.9430299887 (SRK), V025 0.3135562462, all to 1e-8; V021
  P_sat 997429.80 Pa to 1e-8 relative; V024 run 1 vapour fraction 0.9458, H, S, Cp of both phases inside one
  displayed digit of HYSYS.
  M3-2 (D59): V023 stability PR 233.15 K liquid-like `W` and `tm` -0.2048317662, SRK -0.2205019185, both to 1e-8
  against the reference script's independent successive substitution; 300 K stable, `Z` to 1e-9. Trust-region
  step: 5 unit tests incl. 200 random symmetric matrices.
  D51: COSTALD with Table 6 constants: nonpolar saturated liquids mean 0.36 % over 31 compounds (worst COS
  -2.9 %, H2S -2.1 %); NIST WebBook at 25 C within 0.43 %; compressed liquids worst +0.99 %; V021 +0.009 %;
  mixtures with a usable reference within 0.5 %. PR shift against reference densities: none 5.9 %, Pedersen
  1.9 %, Jhaveri-Youngren 0.7 % (C1 to C6).
  M2-5 (D50): labels of V008 to V015 and V021 as expected (V014 CO2 320 K, 10 MPa: liquid-like, Pi 1.36);
  Pi against finite differences 1e-5; hot nitrogen (Pi > 1) labelled vapour by the paper's Sec. 4 rule.
  M2-4 (D49): V021 EOS liquid density exact (2.0e-7), COSTALD propane +0.28 % (band 0.5 %); compressed liquids
  against CoolProp worst -1.77 % (toluene; generalized V*, band 2.5 %); identity 11 to 1e-12.
  Milestone 2: 137 of 137 (V008 to V018 exact at 1e-8, accuracy inside every band; V019, V020). M2-3: Helmholtz
  route against the closed forms 1e-12 at the V008 to V018 states with no allowance, 1.3e-14 on 1500 random states
  (rule in D46); F derivatives against differences 2.7e-8 (first), 6.1e-8 (second); at (T, P) 9.9e-7 (band 1e-6,
  close); Gibbs-Duhem 5.9e-13; symmetry 1.3e-12. V006 (b) run 1 (HYSYS constants) passes. V001 (85 vectors, both directions); V002 to V004 (worst +0.35 %, propane, within the 1 % band for
  fitted Cp); V005 (worst 3.3e-12 normalised); V006 (a) (exact); V007 (worst 1.8e-9 relative). Engine tests also:
  NASA's own closed form over 34 compounds (0.043 J/mol, 3e-6 J/(mol K)); HYSYS methane entropy at 25 C, 1 kPa
  within 0.001. WebBook against CoolProp, 10 values: 8 within 1e-7, V011 Z 5.9e-6 (gas constant), V021 propane
  P_sat 1.5e-6 (two implementations), D42. fmt, clippy clean; wasm32 build passes. CI green for M1-8 incl. the
  `validate` job (runs 43514185366, 43514188730) and M1-9 (43521082303, 43521085407). M1-10: n-decane rebuilt
  from NBP, SG, MW: Kesler-Lee Tc -0.27 %, Pc -2.68 %, omega +0.003; Twu +0.24 %, +1.08 %, -0.007 (D43 table).
  CI green for M1-10 (43522060705, 43522066013) M2-1 (43557684162, 43557685051) and M2-2 (43577768139, 43577769001), M2-3 (43579332959, 43579335092) and
  D47 (43588354167, 43588355515), D48 (43590593952, 43590595908); PR #1 (D49 to D52) green; M2-6 and M2-7 green (PR #2: 43622009742, 43622026889; merge 43625855553); D55, D56
  green (43628577818, 43633137727, 43643331070, 43643362395).
- **Benchmarks (M2-6, tracked, not gating):** `cargo bench -p fs-thermo --bench eval`; Peng-Robinson, 320 K,
  5 MPa, database compounds, methane-rich composition. Median time per call, vapour root / liquid root, on a
  shared cloud machine (Intel Xeon 2.10 GHz, 4 cores, rustc 1.97.0, 2026-11-14; a repeat of the 5-component case gave 0.42 us against 0.55, so read these to about 25 %):

  | Components | `eval` | `eval_with_derivs` |
  |---|---|---|
  | 5 | 0.55 / 0.46 us | 1.51 / 1.10 us |
  | 12 | 1.73 / 1.67 us | 4.38 / 4.68 us |
  | 30 | 9.05 / 8.08 us | 20.9 / 20.5 us |

  Both grow about as C^2 (the mixing rule and, for the derivatives, the composition matrix); the derivatives cost
  about 2.5 times an evaluation.
- **Failing:** blocking: nothing. Non-blocking, new with M3-7 (D64): V024 run 1 compressed COSTALD 476.67 against
  HYSYS 471.3 kg/m3 (+1.1 %; HYSYS's pressure correction differs, its saturated value matches ours); V024 run 2
  (database constants) 21 of 28 outside HYSYS's display tolerance: vapour fraction 0.94606 against 0.9458, liquid
  density 476.35 against 471.3 (compressed COSTALD and constants), liquid Cp 86.12 against 86.63. Data checks: 0 physics failures. Accepted differences (D58, listed with the
  ruling in `data/components_check.md`): isobutene ideal-gas Cp at 500 K, NASA -1.07 % against CoolProp's Lemmon
  2005 ideal part (limit 1 %, not widened); methane heat of formation NASA +270 J/mol and entropy +0.12 J/(mol K)
  against NIST-JANAF (NASA kept, D35). Non-blocking: V006 (b) run 2 (database constants), liquid water entropy 53.736
  against 53.70 ± 0.01 J/(mol K) and 2982.8 against 2981 ± 1 J/(kg K): the constants alone (D45). M1-10 deviations, pinned by tests (D43, D47): Riazi-Daubert omega for
  n-decane -0.047 (Lee-Kesler) / -0.054 (Edmister), band 0.03; Kesler-Lee MW from Tb and SG +7.9 %, confirmed as the
  correlation's own accuracy (8.2 % average over 625 fractions), not a coefficient. Non-blocking: V002 methane at 1000 K, database 73.68 against the extrapolated
  Setzmann-Wagner 72.80 J/(mol K), +1.2 % (outside the reference equation's range; recorded on purpose, D38).
- **Amended:** V002 methane at 1000 K is no longer a reference (equation valid to 625 K); three sources disagree
  there by up to 2.6 % (D38).
- **Not validated:** three phases; V026's critical point against published data (needs a paper; D79). Benchmarks against
  DWSIM are compared only (black box): 01 19 of 24, 03 11 of 27 inside the recorded tolerance; the differences are
  the enthalpy basis (D16), DWSIM's default volume shift (D8) and k_ij not yet entered (D63). Liquid density of asymmetric mixtures (methane with C7+): no reference of known
  quality; COSTALD and Rackett differ by up to 8 % there (D51). Volume shift for C7+ by Pedersen chapter 5: built
  (D69), off by default; no density reference on a C7+ mixture yet.
- **Waiting for the owner:** R12, then R13, when HYSYS is available (D99; R12: which water state at the alpha
  switch, default unchanged until then, D71). M4-1 does not wait.
- **Open gaps (not waiting):**
  - DEA critical constants (Nikitin et al. 2025, not obtained).
  - Acentric factors for acetylene, the thiols and the glycols: no open paper, no class A Tb (D77).
  - COSTALD constants for MEA (none in HT79).
  - Propylene glycol's Pc, 23 % above the measurement (D76).
  - **New:** ideal-gas Cp, Hf and S for the 15 Q12 compounds. Sources are proposed in D78, with a question on
    whether they should become required properties.
  D59: a [Fable] review of `stability.rs` if wanted. Experimental mixture densities: deferred (D58). D55: note HYSYS's nitrogen MW (28.01299 in its correlation); HYSYS k_ij readout
  (R9) coming. D50: the label convention for dense supercritical fluids (V014 CO2 is liquid-like
  by the paper; HYSYS's Z < 0.3 rule would say vapour): settled, D58 (option offered).
  D41 to D43 and D45 choices to confirm (D45: V006 (b) run-2 tolerance); D46 test amendments to note; D43 default MW correlation: comparison done, no switch made, owner to choose (D48 table);
  PetroWiki has moved to onepetro.org (say if that host should be tried); DWSIM cross-check not done (needs D17 amended); the thermophys species list. Papers received 2026-11-14 in the owner's Drive folder (Kesler-Lee 1976 not
  available: checked via two secondary sources, D47).

## Working rules (owner, 2026-11-16, D94)

- One task per session. At the end of each task, update the handoff below (done, next, open questions), so the
  next task starts in a fresh session.
- Tests in quiet mode: report totals and failures only, never full logs.
- Read docs/DECISIONS-INDEX.md, then DECISIONS.md by section, never whole.
- Reports to the owner: results, failures and questions only; no narration.
- At the start of a task, say whether it is mechanical (data entry, doc updates, refactor), so the owner can run it
  on a cheaper model or lower effort.
- Checks before every commit: `tools/check-local.sh` (D89; about 18 min plus compiling, D158). No GitHub runs unless
  the owner asks.

## Handoff

- **Done (2026-12-25): the fluid interface** (M6-1B, D192), branch `claude/m6-1b-fluid-f09c52`.
  - A unit's task fills its own module in `crates/unitops/src`: `Module` with `built: true`, the keys in `takes`, `build`, the unit. Not to be edited: the registry, `lib.rs`, `contract/keys.rs`. Its validation targets go into its own file in `crates/validation/src/m6/`.
  - Tests: `unitops/src/example.rs` is the example fluid of design section 14; `fs_api::fluid` gives the fluid of any request to the validation.
  - `balance::energy` is not asserted by the solver yet: `ASSERT_ENERGY` in `crates/solver/src/lib.rs`, with M6-1D. Its first tests are in `unitops/src/fluid/eos/tests.rs`.
  - Scripts, the outputs of 283bdee and `gate.sh`: `D:\flowstead\support\m6\m6-1b\` (README there).
- **Done (2026-12-24): the contract of a solve** (M6-1A, D191), branch `claude/m6-1a-contract-18c9f7`.
  - Q3, Q5, Q6 were left to the M6 coordinator by the owner and are ruled (2026-12-25, D192): the enthalpy basis and `a12` / `a21` go to M6-1C, the water density to a task of its own.
  - Scripts and evidence: `D:\flowstead\support\m6\m6-1a\` (README there).
- **Done (2026-12-24): design of milestone 6** (M6-0, D190), branch `claude/m6-0-design-9c0ef9`; docs only; approved by the owner; merged with main 3003d72 (D178).
  - Next: M6-1A (contract, and the estimates of O6), then M6-1B (the `Fluid` interface; both valves moved, gate: no number moves), then M6-2 alone, then the others in parallel (design, section 15; ruled).
  - M6-6 transcribes Payne's Tables 2 and 3 from the page images and scores both flow-pattern maps on them. Useful, not needed: Brill and Mukherjee 1999 for the later map.
  - Scripts, page images and sources: `D:\flowstead\support\m6\m6-0\` (README there).
- **Done (2026-12-23): petroleum liquid viscosity cut by cut** (D166), branch `claude/d166-cut-by-cut-viscosity`; approved by the coordinator; merged (merge commit).
  Hash 2ff17a6f395c2730 (was 86ed37ac3ea92679); 17 of 28992 numbers moved, 1394 new. Cases V076.
  - Follow-ups, in order: an input for a measured viscosity; a gas relation for carbon dioxide above 70 mol %; measured crudes with dissolved water; oils below API 20.
- **Done (2026-12-10): dipole moments** (D153), branch `claude/dipole-moments-d153-266bb5`, PR #88. Rulings by the
  coordinator under the owner's delegation of 2026-12-08; moved outputs approved (owner 2026-12-10, coordinator);
  merged (merge commit). Hash 611a4d3c2cf344db (was 1fa0032bf2423544); 69 of 24675 numbers moved in 12 case parts, 21 new.
  - NSRDS-NBS 10 (1967) dipoles for 27 compounds (9 polar, 9 small hydrocarbon, 9 class S zeros), page images only,
    `data/transport/nsrds-nbs10-dipoles.csv` via the generator.
  - Chung's dense-fluid term G2 is singular for some mu_r (H2S; methane + 29 % water, ammonia; + 44 % SO2): fluid-level
    root scan to y = 5/12, pole proximity r < 0.7 refused, point check kept; r < 0.9 warned (pure water, hydrogen).
    Helium newly refused (r 0.060, AAD 1117 %). Water, alcohols, ammonia viscosity now computed (AAD 4 to 14 %).
  - Chung conductivity refused for any polar component (polar beta, Q-D7 open; water +31 to +36 %). A pure-water
    phase (x_water = 1) takes IAPWS in every package (12A.6): a cubic package's vapour now equals the Steam Tables'.
  - Open: polar-mixture viscosity reference; Q-D7 polar beta (lifts the conductivity refusal); H2S conductivity reference; hydrogen / non-polar
    omega window (separate task). Notes: `d153-dipole-questions.md` in the coordinator's shared notes folder.
- **Done (2026-12-08): critical-constants audit** (D149), branch
  `claude/critical-constants-audit-d149-1f6cd3`, PR #85. Rulings by the coordinator under the owner's orders of
  2026-12-07. Moved outputs approved by the coordinator under the owner's order of 2026-12-08; merged (merge commit).
  Hash 3a19010304cdf404 (was 4cf000ba80774651); 1053 of 23557 numbers moved, all in 19 case parts listed in D149.
  - Audit of Tc, pc, Vc, omega against IUPAC Parts 2 to 8 (page images); rule R-C (2 u; replace as a set; omega
    recomputed; fitted models refitted). Replaced: n-heptane (its value was CoolProp's computed critical point, not
    the EOS's adopted one), methanol, ethanol. n-eicosane Vc estimated (1330 cm3/mol). Rows in
    `data/literature/critical-overrides.csv`; `data/tools/d149_constants.py`, `test_d149.py`.
  - Water k_ij refitted by D130's procedure (`validation/literature/water-pairs/refit_d149.py`, `d149_results.json`):
    methanol -0.0729 -> -0.0780 (passes; V051 better in all 10 parts), ethanol -0.0988 -> -0.1041 (coordinator: the
    procedure fixes the value), n-heptane unchanged.
  - Moved: Chung n-heptane conductivity 15.1 -> 3.5 % (the M5-3b Vc item, closed); Rice-Teja n-heptane 1.87 -> 0.77 %;
    LBC n-heptane 20.9 -> 25.3 % (accepted, report-only); others in D149.
  - Open: dipole moments (separate task, coordinator asking the owner about NSRDS-NBS 10); MDEA, sulfolane Vc (no
    source); the C9 to C11 Vc / n dip (kept, D149 finding). Notes: `d149-critical-constants-audit.md` in the
    coordinator's shared notes folder.
  - Next: M5A proceeds in its own sessions (D150); dipole moments as their own task.
- **Done (2026-12-07): M5-3b stage 2** (D148 stage 2), branch `claude/m5-3b-rice-teja-library`, PR #83.
  Hash 4cf000ba80774651 (was b2a8a70010b5de1c): it moved by the 7 new cases only; no existing output moved.
  - `crates/transport/src/rice_teja/`: Helmholtz EOS (`helmholtz.rs`, `eos_data.rs`; n-butane's Younglove-Ely MBWR
    integrated in closed form), the 16 references (`references.rs`), Rice-Teja (`mod.rs`); each reference verified to
    half a unit against its paper, or CoolProp where the paper prints none (D148 table).
  - Rice-Teja is the hydrocarbon-liquid default (`LiquidConductivity::RiceTeja`, contract "riceTeja"); it refuses with
    its reason (`outOfRange`), no fallback. A pure library member uses its own reference (Q-RT13); validation is
    leave-one-out (`rice_teja_leave_one_out`).
  - Cases `V059-riceteja-*` (target `transport.conductivity_rice_teja`), blocking: n-hexane, n-heptane, n-decane,
    toluene at their RSS limits; NBSIR 85-3024 at 6.0 %. All pass.
  - Session notes: `m5-3b-stage2-progress.md` in the coordinator's shared notes folder (scratch prototype, crossover
    checks, the mole-average Pcm numbers).
- **Done (2026-12-07): M5-3b stage 1** (D148), branch `claude/m5-3b-conductivity-defaults-d29de3`. Hash
  b2a8a70010b5de1c (was cd3e695b25cf05f8): it moved by the 3 new cases only; no existing output moved.
  - Chung is the vapour conductivity default (`Conductivity::default()`). A hydrocarbon liquid is `notImplemented`
    unless chosen: "liquid default method pending the Rice-Teja library (D148)".
  - V059 limits are by RSS, sqrt(AAD^2 + u^2), with a per-point u by region for ethane, propane and n-butane.
  - Blocking checks: Chung `aad_in` and `aad_engine_density`, and CS `aad_in`, on the 6 gases; all pass. The liquids
    are report-only.
  - The NBSIR 85-3024 methane + ethane cases are 111 rows in `V059-mixture-nbsir-*` (target
    `transport.conductivity_mixture_printed`), report-only.
  - Next: M5-3b stage 2, the Rice-Teja library (D148 set 1 and set 3 rulings, rule R-L), in this session.
    - Papers are in `D:\flowstead\support\papers\M5\`.
    - Span-Wagner exponents come from Part I.
    - n-butane uses the EOS that Perkins 2002 names on the page.
    - Isobutane is reference only.
- **Done (2026-12-07): Apache-2.0 licence** (D147), branch `claude/apache-2-licence`, by the M5 coordinator. `LICENSE`, `NOTICE`, README, `Cargo.toml` and 130 file headers; the repository made public. Hash unchanged (cd3e695b25cf05f8). The critical-constants audit, planned as D147, takes the next free number.
- **Done (2026-12-07): M5-3a** (D146), branch `claude/m5-3-thermal-conductivity-96283d`. Hash cd3e695b25cf05f8 (was 353d4ec3fc7bd2ab; new cases only, no existing output moved).
  - `crates/transport/src/thermal_conductivity.rs` (Chung, Pedersen CS, `methane_cp0`), `water_iapws.rs` (Huber 2012),
    `liquid_viscosity::methane::density_root`; `Conductivity` / `LiquidConductivity` default `Pending`; API
    `thermalConductivity`, `liquidThermalConductivity` ("chung" | "pedersenCs"), aqueous and Steam Tables conductivity.
  - Cases V053 (blocking, pass), V059 (report-only), V061 conductivity part; CoolProp 8.0.0 reference
    `validation/reference/coolprop_conductivity.py` and its csv; `validation/tools/make_cases_m5.py`.
  - Next: M5-3b, a fresh session, from `docs/M5-3B-HANDOFF.md`.
- **Done (2026-11-25): M5-1 V056 follow-up** (D143), branch `claude/m5-1-v056-papers`: Langelandsvik 2007 (124
  points) and Schley 2004 (448) in V056; Chung blocking at 9.19 % (observed 2.94 / 2.17 %), LGE blocking at 2.69 % in
  its domain (Schley H at 320 K, 1.19 %). Hash 1bc74d6d36cdb88d, new cases only.
- **Done (2026-11-25): M5-1** (D143, PR #76), branch `claude/m5-1-gas-viscosity-method`; shared changes PR #69 (viscosity
  inputs) and PR #72 (`transport_reasons`: value into properties, warnings into messages).
  - `crates/transport/src/gas_viscosity.rs`; kappa `data/transport/chung-1988-table1-kappa.csv`; V055 (CoolProp
    8.0.0), V056 (Lee et al. 1966 data), V061 gas part and vapour / liquid jump; `validation/tools/make_cases_m5.py`. Hash 300cb0882449800b.
  - M5 deferred: Chung near-critical propane 3.3 % vs CoolProp (V055 known failure); dipole moments and the 18
    missing Vc (data task after M5; Chung refuses polar compounds until then); Poling et al. ch. 9 examples
    (D143 Q2).
  - Next: M5-3 (Chung conductivity) reuses `chung_mix`, `omega_v` and the kappa data.
- **Done (2026-11-25): M5-4** (D145). PRs #70 (reason codes), #73 (methods, merged e6e004e), #75 (V060 (c), the
  hydrocarbon `liquid2` fix, merged d382d0e), #78 (ruling (b)). Final hash 353d4ec3fc7bd2ab.
  - `crates/transport/src/water_iapws.rs` (IAPWS R1-76(2014), R12-08 with mu2 = 1 and the IF97 density),
    `surface_tension.rs` (Macleod-Sugden / Weinaug-Katz), `surface_roles` (ruling (b)); `data/transport/parachor.toml`
    (Quayle 1953; Pedersen 2024 Table 10.19 for N2, CO2, H2S; methane 72.6); API `surfaceTension` against the lighter
    coexisting non-aqueous phase (the vapour if present), aqueous phases by IAPWS; reason codes `notApplicable`,
    `outOfRange`.
  - Cases V052, V054 (exact, pass); V060 (a) Weinaug-Katz, (b) pure fluids vs CoolProp 8.0.0, (c) Stegemeier 1962
    methane / n-decane through the engine (report-only; API path identity checks blocking), written by
    `validation/reference/m5_4_cases.py`.
  - Deferred: see the Milestone 5 list (M5-4 items).

- **Done (2026-11-21): M4 close-out** (D135), docs only: STATUS (PR cites, deferred list, M4 closed, Next step), D135.
  Milestone 4 closed. Next: milestone 5 (M5 coordinator).
- **Done (2026-11-25): M5-2 follow-up** (D144), branch `claude/m5-2-pf87-check`. Docs only; hash unchanged
  (f96a835051180bea). PF87 checked against the PCS24 reprint: matches, two PF87 misprints not followed (k3/T^(2/3);
  theta over rho), T_F 91 K per PCS24; no calculated values in PF87, so no new blocking check.

- **Done (2026-11-25): M5-2** (D144), branch `claude/distracted-hertz-7900a1`.
  - `crates/transport/src/liquid_viscosity.rs` (LBC, Pedersen CS, methane BWR and HMH75); liquid arms of
    `fs_transport::viscosity`; `crates/transport/tests/liquid_viscosity.rs`; cases `validation/cases/m5/V057-*`,
    `V058-*` from `validation/reference/m5_2_liquid_viscosity.py` (CoolProp 8.0.0).
  - Findings: LBC64 a4 misprint; HMH75 Table 3 vs its equation -2.05 % to 0.0 %; Pedersen CS high on pure liquids
    at pressure (the method's, not the code's). Rulings by the coordinator under the owner's delegation (D144).
  - The API reports the liquid value (M5-1's `transport_reasons`, PR #72). Next: LBC on PCS24 fluids with M5A.
  - Closed (2026-11-25): the owner kept Pedersen CS as the default liquid method ("Keep Chung + Pedersen", D144), knowing its pure-liquid bias of +17 to +51 % at high pressure and the V061 jump.

- **Done (2026-11-21): M5-0b** (D142), branch `claude/m5-0b-transport-scaffold-935076`.
  - `fs-transport` enums, `TransportConfig`, dispatch (all `NotBuilt`); `Compound.chung_kappa`, `.parachor` (no values);
    `transport` flowsheet object and per-phase `viscosity`, `thermalConductivity`, `surfaceTension` reasons in `fs-api`;
    overall viscosity now `singlePhaseProperty`. No method code. Hash unchanged (dc16c678a608b247, main 643055e).
  - Next: M5-1, M5-2, M5-4 in parallel (separate files, 12A.9; replace the `NotBuilt` arms in `crates/transport/src/lib.rs`
    and in `transport_reasons` of `crates/api/src/lib.rs` as each lands); M5-3 after M5-1.

- **Done (2026-11-21): M5-0** (D140), branch `claude/m5-0-transport-design-9777b1`. Docs only; hash unchanged
  (3013a2066b73252b).
  - THERMO-DESIGN 12A (plan), section 13 line, ARCHITECTURE 4.6 cross-reference, VALIDATION V052 to V061 (planned,
    not active).
  - Ruled: D140 Q1 to Q13, all (a), owner 2026-11-21 "Yes, send all" (D141).
  - Open: the 21 sources in D140 (none in hand).
  - Next: M5-0b ([Sonnet], mechanical); then M5-1, M5-2, M5-4 in parallel and M5-3 after M5-1, each when its
    sources are in hand.

- **Done (2026-11-19): M4-14** (D134), branch `claude/m4-14-methanol-refit-9e2d19`, PR #63.
  - `validation/literature/water-pairs/fit_methanol_gamma_w.py`, `d134_results.json`.
  - Text only: `kij.rs` `D134`, `WaterCpaListed`, `water_cpa_listed_reason`; `stream.rs` methanol warning; tests
    `water_placeholders_d130`, `water_below_standard_warned`.
  - Next: the milestone 4 close-out; then milestone 5 (transport). Separate: the glycol data task.

- **Done (2026-11-19): M4-13** (D132), branch `claude/m4-13-methanol-inhibition-c6c279`.
  - Code: `crates/flash/src/hydrate.rs` (`methanol_mass_fraction`, `solution_state`, `MethanolSplit`,
    `inhibitor_refusal`, `METHANOL_REFUSAL`, `METHANOL_HC_KIJ_WARNING`, `METHANOL_ICE_NOTE`, the doc-hidden
    `hydrate_t_report_only` / `hydrate_p_report_only`); `crates/validation/src/hydrate.rs` (`flash.hydrate_t_methanol`).
  - V051: `make_cases_m4.py` `v051`, 5 cases, report-only. Tests: `crates/flash/tests/hydrate.rs`.
  - Next: M4-14 (the methanol / water refit); then the milestone 4 close-out.

- **Done (2026-11-19): D131**, branch `claude/m4-7-rulings-d131`. Merge waits for the owner's OK.
  - `kij.rs`: the `D131` table, `WaterBelowStandard`, `water_below_standard_reason`.
  - `stream.rs`: `water_below_standard_warnings`.
  - `review_d131.py`, `d131_results.json`.
  - Tests: `water_below_standard_warned`, `water_placeholders_d130`, `test_water_kij.py`.

- **Done (2026-11-19): M4-8** (D133), docs only: STATUS row and D133. No code. Next: M4-13 (D132); D131 merged
  then the milestone 4 close-out.
- **Done (2026-11-19): M4-7** (D130), branch `claude/m4-7-water-kij`. Merge waits for the owner's OK.
  - Code: `crates/thermo/src/kij.rs` (`D130` table, `WaterTested`, `WaterPlaceholder`, `water_placeholder_reason`);
    `crates/flash/src/stream.rs` (`water_placeholder_warnings`); `crates/flash/src/hydrate.rs` (neopentane);
    `crates/api/src/lib.rs` (water k_ij messages).
  - Fitting: `crates/validation/src/water_pairs.rs`, bin `eval-water-pairs`; `fs-validate --dump`;
    `validation/literature/water-pairs/` (`make_fit_points.py`, `fit_water_pairs.py`, `fit_results.json`,
    `build_spycher_a.py`).
  - Tests: `crates/thermo/tests/kij.rs` (`water_placeholders_d130`), `data/tools/test_water_kij.py`.
  - Next: inhibitors (D97). Methanol / water is now tested; the methanol / hydrocarbon k_ij are still 0; the glycols
    have no constants. The refusal text still says "until M4-7".

- **Done (2026-11-19): M4-5** (D129): data only. `validation/literature/water-pairs/` (builders `build_sds81.py`,
  `build_vle_text.py`, `build_vle_scans.py`, `scans_data.py`; `check_water_pairs.py`, run by `data/tools/test_water_pairs.py`;
  README with counts, uncertainties, odd values), `hydrate/inhibited/build_inhibited.py`, `kij/build_qian2013_water.py`.
  M4-7 starts from these files; `region_hint` for the hydrate points is inferred, not printed.

- **Done (2026-11-18): M4-6** (D125): `crates/thermo/src/if97/` (`mod.rs`, `state.rs`, generated `coeffs.rs`),
  `crates/api/src/steam.rs`; tests `crates/thermo/tests/if97.rs`, `if97_state.rs`, `crates/api/tests/benchmarks.rs`
  (`benchmark_02_dew_bubble_point`, `steam_tables_rules`); V050 (`targets.rs` `thermo.if97`, `make_cases_m4.py`
  `v050`); source `validation/literature/iapws-if97/`, `validation/reference/if97_tables.py`.
- **Done (2026-11-18): M4-11** (D113), on branch `claude/m4-11-water-dew-api-b3369a`.
  - Code: `crates/api/src/contract.rs` (`waterDew`, `waterContentBasis`, `WaterDewBlock`, `noWater`,
    `waterDewFailed`), `crates/api/src/lib.rs` (`water_dew_block`).
  - Tests: `crates/api/tests/water_dew.rs` (7). Docs: ARCHITECTURE 6, THERMO-DESIGN 9.
  - Closed by R15 (D119): the default is wet gas, not provisional.
- **Done (2026-11-18): D112** (owner's rulings on D111), on branch `m4-3-rulings`.
  - Code: `water_dew.rs` (ice anchor `ln_ice_anchor`, `EOS_BASIS_NOTE`, `ContentBasis`).
  - Cases: V048 regenerated (gas a blocking).
  - The hash moved by the V048 frost points only; approved, merged (#38). R15 approved, in HYSYS_REQUESTS; waiting
    for the owner's readout.
- **Done (2026-11-18): M4-3** (D111), on branch `m4-3-water-dew`.
  - Code: `crates/flash/src/water_dew.rs`; `envelope.rs` (the three-phase check, `EnvelopeOptions::max_phases`,
    `Envelope::three_phase`); `multiphase::multiphase_trials` (moved, unchanged).
  - Tests: `crates/flash/tests/water_dew.rs`.
  - Validation targets: `crates/validation/src/water_dew.rs`; cases V047, V048 from `make_cases_m4.py`.
  - The hash moved by the new cases only. Merge waits for the owner's OK; the questions are in D111.
- **Done (2026-11-18): D107**, water offset diagnosed as HYSYS-side; V046 blocking; hash unchanged.
- **Done (2026-11-18): R14** (D106): water offset split, V045 blocking, V046 added; hash 3782a5f5054f315b.
- **Also done (2026-11-18): D104**, R12b and R12c recorded; HYSYS-parity switch at sqrt(Tr) = 0.922; V045.
- **Done (2026-11-18): D108**: free-water warnings by object and flash; an aqueous phase is always `liquid2`.
- **Done (2026-11-18): M4-2** (D103) **and the owner's rulings on it** (D105):
  - `flash_pt_water` / `WaterHandling` in `fs-flash`;
  - `waterHandling` in the contract, with the `freeWater` reason code;
  - the no-water note;
  - tests in `crates/flash/tests/free_water.rs` and `crates/api/tests/free_water.rs`. Hash unchanged.
- **Done (2026-11-18): M4-9** (D109): `stability.rs` (trivial test, other root), `pt.rs` (SS step on a hard bound
  cut); tests `m4_9_near_azeotrope_uv`, `m4_9_water_methane_eicosane`. Hash unchanged.
- **Done (2026-11-18): M4-10** (D114): `flash_ph_water`, `flash_ps_water`, `flash_p_vf_free_water`,
  `flash_t_vf_free_water`; tests `crates/flash/tests/free_water_energy.rs`, `crates/api/tests/free_water.rs`.
- **Done (2026-11-18): D115**: `water_dew_p` scan and `others`; the VF boundary test; tests in
  `crates/flash/tests/free_water_energy.rs`.
- **Done (2026-11-18): D116**: VF 1 dense phase is the gas (`as_gas`, `DENSE_GAS_NOTE`); test
  `vapour_fraction_one_dense_gas`.
- **Done (2026-11-18): M4-12** (D117): `free_water.rs` (`Ctx::solve` with extrapolation, `Ctx::newton`); test
  `m4_12_just_inside_water_dew_point`; the sweep excuses none. Hash unchanged.
- **Done (2026-11-18): D118**: `multiphase.rs` (`q_rachford_rice`: active set, `Q_ROUNDING` stop),
  `free_water.rs` (`ss_residual`); test `free_water_residual_random_pool`. Hash unchanged.
- **Done (2026-11-18): R15** (D119): `validation/hysys/2026-11-18-R15/`; V049 (`crates/validation/src/water_dew.rs`
  `content_units`, `make_cases_m4.py` `v049`); `contract.rs` / `lib.rs` provisional text removed.
- **Done (2026-11-18): D120, D121**: `contentBasisProvisional` removed from the contract; mg/Nm3 (`water_dew.rs`
  `NORMAL_DIN_1343`, `mg_per_nm3`; `contract.rs`; V049 part 4, `content_nm3`).
- **Done (2026-11-18): M4-4** (D122): `crates/flash/src/hydrate.rs` (`hydrate_t`, `hydrate_p`),
  `water_dew::saturated_feed`; tests `crates/flash/tests/hydrate.rs`; V044 (`crates/validation/src/hydrate.rs`,
  `make_cases_m4.py` `v044`, `validation/reference/hydrate_ethane_reference.py`).
- **Done (2026-11-18): D123** (hydrate parity check, gas a): analysis only; R16 drafted in HYSYS_REQUESTS.
- **Done (2026-11-18): D124**: `validation/literature/hydrate/` (`raw/`, `build_df_natural_gases.py`,
  `deaton_frost_1946_natural_gases.csv`); target `flash.hydrate_t_data`; `make_cases_m4.py` `v044_natural` (5 cases).
- **Next:** the owner's OK on D131; then inhibitors (D97); D123's step 2 when gases A to L and R16 arrive.
- **Open items:**
  - The other `tm_K` cells wait for the next `build_components.py` run.
  - D107 closed D106's open items: the offset is HYSYS-side (not changed), V046 is blocking, and R12c (b)'s H came
    from a HYSYS adjust.
  - R13 parts 1 and 2 are used in V048 (M4-3); Part 3 in V044 (M4-4, report-only).
  - Hydrates (D122): the undersaturated-gas hydrate point; refusal and note wording provisional until the
    contract; CO2 hydrate 18 % low (CO2 solubility; the CO2 / water k_ij is below the D130 standard, D131);
    inhibitors refused (the next task, D130).
  - D123: [MSR88] is 0.4 to 1.2 K warm for sII methane-propane (known limit). Waiting: Deaton and Frost gases A to L
    (owner's transcription, Tables 1 and 2) and R16 (owner's HYSYS run); then a report-only V044 part.
  - D124, D127: gases A to L in; tolerance 1.0 K ruled, its 22 checks awaiting R16 (HYSYS at the same points; it
    decides which points the lumping rule leaves judged).

## Next step

**Milestone 6** (D110: M5, then M5A, then M6). Milestones 5 and 5A are closed (2026-12-23, D175); their open limits and the follow-ups, in order, are in one list: "Open limits and follow-ups of
milestones 5 and 5A". The first, an input for a measured viscosity, is done (D176). Milestone 4 is closed (D135). Standalone, outside that order: the
glycol data task (item 3 of the M4 deferred list) and the review of D127's lumping rule (item 10).

## Data quality tasks (D37)

| Task | Tag | What | Done when |
|---|---|---|---|
| DQ-1 | [Opus] | **Done 2026-11-14 (D57).** Cross-source agreement in `build_components.py`: every source that has a value is fetched and compared, not only the first by priority; disagreements listed in the check report | report lists agreements and disagreements per property |
| DQ-2 | [Opus] | **Done 2026-11-14 (D57).** Physics checks (D37 item 2) on every compound | each check has a fixture that fails it |
| DQ-3 | [Opus] | **Done 2026-11-14 (D57).** Grade column per value (verified / single source / estimated); carried into `data/compounds/*.toml` and `Sourced` | grades in the CSV, the TOML and the API |
| DQ-4 | [Opus] | **Done 2026-11-14 (D57); R10 open with the owner.** HYSYS parity panel: choose ~30 compounds across the families; HYSYS_REQUESTS batch with one fill-in sheet | panel and sheet committed |
| DQ-5 | [Opus] (owner, D110: Claude runs it) | Component library growth to a few hundred compounds by bulk import from open sources, every value graded as `build_components.py` does. Licence check first, per source, recorded in `data/SOURCES.toml`: CoolProp (MIT; reference EOS papers), Wikidata (CC0), ChemSep databank (licence not yet read: chemsep.org refused TLS on 2026-11-18), the NIST WebBook (look-up and cross-checks only, no bulk copy). No DIPPR or simulator databanks. Gaps filled only by named estimation methods (Joback, Lee-Kesler), graded 'estimated'. Priority: the compounds of the HYSYS and DWSIM default gas-processing and refining lists | each compound passes DQ-1 to DQ-3 checks; licence per source recorded; count and grade totals in STATUS |

## Milestone 1: workspace, units, components, ideal gas

| Task | Tag | What | Done when |
|---|---|---|---|
| M1-1 | [Opus] | **Done 2026-11-13, CI green.** Workspace skeleton exactly as ARCHITECTURE section 2: crates (empty but compiling), workspace lints, `rust-toolchain.toml`, `clippy.toml` with the disallowed-methods list of section 8, CI workflow (fmt, clippy, test native, build wasm32) | CI green on an empty workspace |
| M1-2 | [Opus] | **Done 2026-11-13.** `fs-numerics`: `consts`, `math` wrappers over `libm`, `cubic_real_roots` (THERMO-DESIGN 1.5), `lu_solve`, `cholesky_solve`, `modified_cholesky_solve`, `brent`, `safeguarded_newton`, `sum` | unit tests incl. cubic roots for 10 000 random coefficient sets against residual `< 1e-13`; liquid-like roots `Z ~ 1e-4` accurate to 1e-14 relative |
| M1-3 | [Opus] | **Done 2026-11-13.** `fs-units` with all quantities and units of Flowstead's test-vector file | VALIDATION V001 passes with the vectors in `reference/flowstead/shared/units/test-vectors.json` |
| M1-4 | [Opus] | **Done 2026-11-13.** `fs-components`: types, `build.rs` reading `data/compounds/*.toml`, `data/SOURCES.toml`, source and licence checks, `Database`, `ComponentSet`, aliases | build fails on a value without a source (test with a bad fixture) |
| M1-5 | [Opus] | **Done 2026-11-13 for 44 of 62 (D36; 18 gaps: Q12).** Data entry for the 62 compounds of DATA_SOURCES section 4 from class A sources; coverage table printed by the build; list of gaps reported to the owner | every value sourced; coverage table committed in `docs/DATA_COVERAGE.md` |
| M1-6 | [Opus] | **Done 2026-11-13 (D38).** `CpIdealGas` forms with analytic integrals (THERMO-DESIGN 6.1); `thermo::ideal` h and s on both bases (6.2) | V002 to V006 (a) pass |
| M1-7 | [Opus] | **Done 2026-11-13 (D40).** IAPWS-IF97 Region 4 saturation equations as water's vapour-pressure equation | V007 passes |
| M1-8 | [Opus] | **Done 2026-11-13 (D41).** `fs-validation`: case loader, runner for the targets that exist, `REPORT.md` writer, CI step | report generated and committed; CI fails on a blocking failure |
| M1-9 | [Opus] | **Done 2026-11-13 (D42).** Re-check 10 reference values of VALIDATION against the NIST WebBook directly (when the host is reachable or from the owner's browser); record the comparison in VALIDATION section 2 | table of 10 values, WebBook against CoolProp, committed |
| M1-10 | [Opus] | **Done 2026-11-13 (D43); Riazi-Daubert omega outside the band, recorded.** Hypotheticals: Riazi-Daubert, Lee-Kesler, Twu, Edmister, with the method recorded per property; `estimateHypotheticals` types | n-decane rebuilt from its NBP, SG and MW: Tc within 1 %, Pc within 3 %, omega within 0.03 (references from the database values) |

## Milestone 2: PR and SRK

| Task | Tag | What | Done when |
|---|---|---|---|
| M2-1 | [Opus] | **Done 2026-11-14 (D44); V008, V010 to V016 Z pass, V017, V018 too.** `CubicEos`: parameters, alpha and its derivatives (incl. `WaterAlpha` of THERMO-DESIGN 1.2, switch on Tr, discontinuity kept), mixing rules with `k_ij(T)` (THERMO-DESIGN 1.1 to 1.4), cubic solution, root selection (1.6) | V008, V010 to V016 `Z` values pass |
| M2-2 | [Opus] | **Done 2026-11-14 (D45).** Closed-form `ln phi` (section 2) and closed-form residual H, S, Cv, Cp (3.6); `phase_props` with Cp, Cv, speed of sound, Joule-Thomson (section 4) | V008 to V018 exact and accuracy checks pass |
| M2-3 | [Fable] | **Done 2026-11-14 (D46); V020 item 11 waits for M2-4.** Derivatives through the reduced Helmholtz function (THERMO-DESIGN 3.1 to 3.5): `eval_with_derivs`, `pressure`; must reproduce M2-2's closed forms to 1e-12 | V019 and V020 pass |
| M2-4 | [Opus] | **Done 2026-11-14 (D49).** Volume translation (4.3) and COSTALD (4.4), Rackett; liquid density method switch and the blend near Tr = 0.95 | V021 liquid-density checks pass; identity 11 of THERMO-DESIGN 12 |
| M2-5 | [Opus] | **Done 2026-11-14 (D50).** Phase label (4.5) and the rules of 4.1 for where a property is reported (`Prop`) | unit tests on the label for the states of V008 to V015 and V021 |
| M2-6 | [Opus] | **Done 2026-11-14 ([Fable]); numbers in "Now".** Criterion benchmarks: `eval` and `eval_with_derivs` for 5, 12, 30 components | numbers recorded in STATUS |
| M2-7 | [Opus] | **Done 2026-11-14 ([Fable], D53); two differences with the owner.** Check every literature constant flagged at the top of THERMO-DESIGN against its paper; record table / equation numbers in `data/` notes | list committed; mismatches reported to the owner before any change |

## Milestone 3: stability, flashes, envelope

**Closed 2026-11-16** (PR #15, merge 986c283; D87, D88). All required tasks done; the determinism hash
26931b4453f10f34 is the same on Linux x86-64 and aarch64, macOS, Windows and wasm32 (run 43826963288). M3-11 stays
open, only if profiling asks. Open item kept: M3-9's published methane / n-butane critical locus (needs a paper).

| Task | Tag | What | Done when |
|---|---|---|---|
| M3-1 | [Opus] | **Done 2026-11-15 (D60).** Rachford-Rice solver (THERMO-DESIGN 8.1) with negative flash and both formulations | property tests: monotonic `f`, root in window, 1e-15 residual, `beta` near 0 and 1 to full precision |
| M3-2 | [Fable] | **Done 2026-11-15 (D59; core on [Fable], finished on [Opus]).** Stability analysis (section 7): trials, successive substitution, second-order method with trust region, trivial-solution test, verdict | V023 stability values pass; property tests on random mixtures against a brute-force TPD scan for binaries and ternaries |
| M3-3 | [Fable] | **Done 2026-11-15 (D61); V026 criterion amended; V024 liquid density waits for M3-7.** PT flash (8.2, 8.3): accelerated successive substitution, Newton with trust region, resolution rules, pure-fluid path (8.6) | V021 to V025 pass; V026 near-critical grid passes |
| M3-4 | [Fable], run on [Opus] (owner, D67) | **Done 2026-11-15 (D68); scan in place of the tracer until M3-5.** Fixed-vapour-fraction flashes (8.4) incl. multiple solutions and the "no solution" reasons | V029 passes; retrograde test fluid returns both dew points |
| M3-5 | [Fable], run on [Opus] (owner, D67) | **Done 2026-11-15 (D74).** Phase envelope (section 10) with critical point, cricondenbar, cricondentherm, quality lines; Heidemann-Khalil check | V026 critical-point agreement; envelopes of the V018, V023, V025 fluids traced end to end |
| M3-6 | [Fable], run on [Opus] (owner, D67) | **Done 2026-11-15 (D71).** PH and PS flashes, Stage A (8.5) incl. the narrow-boiling switch and the water alpha jump at 0.85 Tc (THERMO-DESIGN 1.2 rules) | V027 and V028 pass |
| M3-7 | [Opus] | **Done 2026-11-15 (D64) except the valve: benchmark 05 moves to after M3-6 (PH flash).** `flash` results to stream properties: overall and per-phase property sets, notes, `Prop` handling | benchmark 01, 03, 05 run through a minimal `api.solve` (streams and valve only): 01, 03 run; 05 feed only |
| M3-8 | [Opus] | **Done 2026-11-16 (D87); hash 26931b4453f10f34.** Determinism test and hash (ARCHITECTURE section 8), native and wasm in CI | same hash on all CI platforms |
| M3-9 | [Opus] | **Done 2026-11-15 (D79) except published data (needs a paper).** Extend the reference script with an envelope tracer and critical point; fill V026's awaiting value; compare with published methane / n-butane data | values committed in VALIDATION |
| M3-10 | [Fable], run on [Opus] (owner) | **Done 2026-11-16 (D85); V041.** TV and UV flashes, nested version (8.7); limit in VLLE regions until M4-1 | round-trip identities PT -> TV -> PT and PT -> UV -> PT to 1e-8 |
| M3-11 | [Opus] | PH / PS Stage B (direct method) if profiling shows the nested version is the bottleneck | same results as Stage A to tolerance; measured speed-up recorded |

## Milestone 4: three phases, water, hydrates, IAPWS-IF97

**Closed 2026-11-21** (D135; owner's rulings: R16 first, then closed). Every row M4-0 to M4-14 done and merged; the
deferred and open items are listed below the table. Hash dc16c678a608b247 (D136).

| Task | Tag | What |
|---|---|---|
| M4-0 | [Fable], run on [Opus] (owner) | **Done 2026-11-16, approved (D90 to D98; PRs #16 to #24).** Design session: extend THERMO-DESIGN section 9 to full detail (multiphase Rachford-Rice, phase addition and removal, water k_ij strategy, water dew point, hydrate model with constants and tests); add validation cases V031+ (water content of sweet and sour gas, three-phase flashes, hydrate temperatures) |
| M4-1 | [Fable], run on [Opus] (owner) | **Done 2026-11-16 (D100, D101; PR #26); V030 passes.** Multiphase stability and three-phase flash |
| M4-2 | [Fable], run on [Opus] (owner) | **Done 2026-11-18 (D103, D105; PRs #28, #30).** Free-water mode; equality with the rigorous result in the zero-solubility limit |
| M4-9 | [Opus] | Done (D109; PRs #34, #36). Pre-existing two-phase failures: UV in cyclohexane / benzene 0.183 / 0.817 from 539.0 K, 19.94 MPa (vapour-fraction route at 308 K, near-azeotropic); PT flash Newton not converging on water / methane / n-eicosane 0.2 / 0.5 / 0.3 at 280 K, 8 MPa |
| M4-3 | [Opus] | **Done 2026-11-18 (D111, merged #37; rulings D112, merged #38; hash 04ddacffe9c0ec8e).** Water dew point; three-phase envelope checks on two-phase envelope points |
| M4-11 | [Opus] | **Done 2026-11-18 (D113; PR #40; hash unchanged). Default content basis wet gas, decided by R15 (D119).** Water dew point and water content in the API / flowsheet contract (owner's ruling D112) |
| M4-12 | [Opus] | **Done (D117, D118; PRs #44, #45).** Free-water PT flash convergence: dominant-eigenvalue extrapolation and a Newton finish in `free_water.rs`; the sweep's excused states are required passes; regression methane 1 % water, 290 K, 192585.41 Pa |
| M4-10 | [Opus] | **Done 2026-11-18 (D114; PR #41; D115, D116: #42, #43; hash unchanged (04ddacffe9c0ec8e)).** Free water for PH / PS / VF flashes and valve outlets: an outer loop on `flash_pt_water` |
| M4-4 | [Opus] | **Done 2026-11-18 (D122; PR #49; D123, D124, D127, D128: #50, #51, #53, #54; R16 D136: #67).** Hydrate formation (sI, sII), [MSR88]; V044 passes; sH list final (D128); wording provisional; inhibitors: M4-13. D127's 22 checks live (D136): F, G, I known failures, E no judged points |
| M4-5 | [Opus] | **Done 2026-11-19 (D129; PR #58; [Sonnet], hash unchanged).** Data entry: water-pair data, inhibited hydrate points, Qian water row, with sources. Spycher App. A transcribed in D130. Not in the data: Chouireb 2018 SI (now in hand, not transcribed), propylene glycol / water (no source) |
| M4-6 | [Opus] | **Done (D125, 2026-11-18; PR #56).** IAPWS-IF97 property package: Regions 1, 2 and 4, tested against the verification tables of IAPWS R7-97(2012) (V050); benchmark 02 solves. Regions 3 and 5 not built (refused) |
| M4-7 | [Opus] | **Done 2026-11-19 (D130, PR #59, merged 4ae8867; D131, PR #60, merged 6f38496; hash 346a47a0f5e3e95c).** Water-pair k_ij fitted by the engine and tested out-of-sample. 16 adopted (D130); below the standard (D131): CO2, n-decane, m-xylene (2x factor), ethanol, MEA, MDEA (CPA list, warned). Placeholders: n-pentane, n-octane and the pairs without data; sulfolane 0 (D88 warning). Open items: see the M4 deferred list below |
| M4-8 | [Opus] | **Done 2026-11-19 (D133; PR #61; docs-only, hash unchanged).** Phase labels by the phase identification parameter, L2 (D91), for one, two and three phases: at most one vapour; liquid1 / liquid2 / liquid3 by D91, D101, D108; properties of the new label (D99). Every part built or superseded; tests in D133. Open (not blocking): the two-vapour-like demotion branch has no test, no state is known that reaches it |
| M4-13 | [Opus] | **Done 2026-11-19 (D132; PR #62; hash 3013a2066b73252b, V051 only).** Hydrate formation with methanol: the methanol mass fraction of the free-water phase as input, the EOS solution's ln a_w, the liquid-solution reference below 0 C. V051 (Ng and Robinson 1985) fails 7 of 12 groups (up to +3.2 K at 20 wt %; the D130 k_ij's water activity), so methanol stays refused and V051 is report-only. Other inhibitors and salts refused with named reasons |
| M4-14 | [Opus] | **Done 2026-11-19 (D134; PRs #63, #64): no allowed form passes; methanol / water on the CPA list; methanol stays refused; hash unchanged.** Methanol / water k_ij refit with the water activity coefficient (Kurihara 1995 gamma2, in the data) in the objective; bubble P must stay within the D130 standard out-of-sample; if one k_ij cannot do both, the pair goes on the CPA list. Then rerun V051 and, if it passes D132's tolerance, lift the methanol refusal (owner's ruling D132 R2-Q1) |

### Milestone 4 deferred and open items (D135; milestone 4 closed 2026-11-21 with these)

Every M4 row (M4-0 to M4-14) is built and merged. What follows is not built, not final, or a recorded failure.

| # | Item | Why | What unblocks it | Where it goes |
|---|---|---|---|---|
| 1 | **CPA list** (D134): CO2, ethanol, MEA, MDEA, sulfolane, n-octane, n-decane, m-xylene, methanol (water activity). Shipped: CO2 k(T), n-decane 0.4604, m-xylene k(T), ethanol, MEA, MDEA, methanol -0.0729, each labelled and warned (D131, D134); sulfolane 0 (D88 warning); n-octane 0.5 | One van der Waals k_ij does not pass the out-of-sample test (D130) or the water activity (methanol, D132, D134) | An association model (CPA) or an activity model; no k_ij form allowed in D130 passes | Later milestone (milestone 8, CPA) |
| 2 | **Pairs at the 0.5 placeholder** with the D88-family warning: n-pentane (misses the trend band by 0.0007; D131 kept 0.5), n-octane (fit failed), isobutane, the alkenes, acetylene and the other hydrocarbons without data ("no accepted water-side data"); ammonia has no water-pair k_ij | No accepted measured water-side data, or the fit failed the standard | New measured data per pair (DQ-5 open sources) and a rerun of the D130 fit | Standalone data task |
| 3 | **Diethanolamine** missing from the database (the three glycols entered it with D180) | No measured critical pressure in an open source; estimates 1 to 22 % off on known compounds | doi 10.1016/j.fluid.2025.114343 (paid, asked for); the points with water are in hand (D180) | Standalone, small |
| 4 | ~~Propylene glycol / water~~ | Done (D180): fitted and tested; one liquid | - | Done |
| 5 | **Methanol hydrates refused; V051 report-only** (D132, D134). Methanol / hydrocarbon k_ij 0 (no source) | 7 of 12 groups miss 1.0 K (up to +3.2 K at 20 wt %); the cause is the water activity, and no allowed k_ij form fixes it | Row 1 (a model that gets the water activity), or the owner accepts a warned result; a methanol / hydrocarbon k_ij source | Later milestone (with row 1) |
| 6 | **Undersaturated-gas hydrate point** (D122, D132) | Hydrates assume the dry gas saturated with water and free water present; the feed-based reading is not built | The owner's design ruling, then a task | Standalone, before hydrates enter the contract |
| 7 | **Hydrate wording provisional** (refusal and notes, D122, D132 Q4); hydrates are not in the contract. The sH former list is final since D128 | The wording is final only when hydrates enter the flowsheet contract | Wiring hydrates into `api::contract` | Milestone 6 (M6-1, contract types) or a standalone task, owner's choice |
| 8 | **D136 known failures** (owner's ruling 2026-11-21): D127's 1.0 K per-gas checks fail for Deaton and Frost gases F (bias -1.53 K), G (-1.48 K) and I (-1.22 K), n-butane. Each fails on a sub-zero engine hydrate T at a HYSYS "Ice Forms First" point (F 765.32, G 758.42, I 792.90 kPa; measured 0.56 C). No engine change | Runner status `known-failure`: not blocking; a pass is an error, so the ruling is reviewed | A model change that moves those points (none planned), or the owner's review of the ruling | Recorded; reviewed with row 10 |
| 9 | **D136 no judged points:** gas E's 2 D127 checks (`dtj_aad[E]`, `dtj_bias[E]`) have no judged points: the lumping rule leaves none (iC4 - nC4 2.1 to 2.2 K > gap 1.5 to 2.0 K). Not a pass | Runner status `no-points` | A review of D127's lumping rule (row 10) | Recorded; with row 10 |
| 10 | **D136 open:** judged sets of 1 or 2 points (C, F, G, I, K; J 4) make D127's 1.0 K test fragile; D127's lumping rule may need review | Few points decide each per-gas check | The owner's review of the lumping rule and tolerance | Standalone (owner's ruling) |
| 11 | **IAPWS-IF97 Regions 3 and 5 not built** (D125); states there are refused naming the region | Not needed by the M4 range | A use case (steam above 623.15 K at high P, or above 100 MPa) | Standalone, or milestone 8 (IAPWS package) |
| 12 | **Salts not modelled**; refused with a named reason (D132 Q4) | No electrolyte model | An electrolyte or salt-inhibition model | Not planned; milestone 8 or later |
| 13 | M4-8's two-vapour-like demotion branch has no test (D133) | No state reaches it | The owner asks for a constructed test | Standalone, low priority |

The "Open items" bullets under Handoff for D122 to D124 (hydrates, R16) are superseded by this list.

## Milestone 5: transport properties

| Task | Tag | What |
|---|---|---|
| M5-0 | [Opus] | **Done 2026-11-21 (D140; docs only, hash unchanged).** Design note THERMO-DESIGN 12A: methods, inputs, component data, tests, water handling, `TransportConfig` sketch, parallelism; planned cases V052 to V061. Equations "source needed" (no M5 source in hand). 13 owner questions and the source list in D140; **ruled 2026-11-21, all (a) (D141)** |
| M5-0b | [Sonnet] | **Done 2026-11-21 (D142).** Mechanical, first (D141 Q11): `TransportConfig`, `TransportData` fields (`chung_kappa`, `parachor`), dispatch in `fs-transport`, API wiring of `viscosity`, `thermalConductivity`, `surfaceTension` and the method-selection object (D141 Q1); no method code |
| M5-1 | [Opus] | **Done 2026-11-25 (D143; PRs #69, #72 shared changes; method PR below; hash 300cb0882449800b, new cases only).** Gas viscosity: Chung 1988 (default, kappa from its Table I), Lee-Gonzalez-Eakin Eqs. 6 to 9 (option); warnings to solver messages; V055, V056, V061 (gas part). Polar compounds refused until dipole moments are entered (data task after M5) |
| M5-2 | [Opus] | **Done 2026-11-25 (D144).** Liquid viscosity: Pedersen corresponding states (PF87 as PCS24 reprints it, default) and Lohrenz-Bray-Clark (option), wired in `fs_transport::viscosity` and reported per liquid phase by the API; cases V057, V058 (new cases only). LBC on characterised fluids and below-saturation points wait for M5A |
| M5-3a | [Opus] | **Done 2026-12-07 (D146; hash cd3e695b25cf05f8, new cases only).** Thermal conductivity: water and aqueous by IAPWS 2011 (Huber et al. 2012, industrial form, default); Chung 1988 and Pedersen CS (methane lightest BWR root for vapour, Setzmann-Wagner cp0 below 200 K) as explicit choices; no hydrocarbon default yet (`notImplemented`, "default method pending M5-3b (D146)"). V053 exact, pass 88/88; V059 report-only; V061 conductivity identities blocking |
| M5-3b | [Opus] | **Stage 1 done 2026-12-07 (D148; hash b2a8a70010b5de1c, new cases only).** Chung is the vapour default (replaces ruling B); NBSIR 85-3024 cases are report-only; the V059 RSS limits block Chung and CS on the 6 gases. **Stage 2 done 2026-12-07 (D148 stage 2; hash 4cf000ba80774651, new cases only):** the Rice-Teja reference library (16 members; rule R-L, leave-one-out validation) is the hydrocarbon-liquid default; `V059-riceteja-*` blocking, all pass |
| M5-4 | [Opus] | **Done 2026-11-25 (D145; PRs #70, #73, #75, #78).** Surface tension: Macleod-Sugden / Weinaug-Katz (parachors `data/transport/parachor.toml`), against the lighter coexisting non-aqueous phase; water by IAPWS R1-76(2014); water viscosity by IAPWS R12-08 (mu2 = 1, IF97 density); reason codes `notApplicable`, `outOfRange`. V052, V054 exact, pass; V060 (a) to (c) report-only (Stegemeier 1962 supplied). Deferred items in the M5 list |

### Open limits and follow-ups of milestones 5 and 5A (closing list, 2026-12-23)

Milestones 5 and 5A are built and merged. This list replaces the "Open" and "Known limits" notes of the handoffs above and below; each item names its decision.

**Known limits, open**

| Property | Limit | Where |
|---|---|---|
| Petroleum viscosity | Below API 20 without a measured viscosity the default refuses under T0 = 61.37 K; methods by name spread widely. | D162, D166, D176 |
| | One measured point below 15 C of an oil of API 20 or above does not predict other temperatures better than none (V078: 1.78 against 1.71; warned). Colder than the points, below API 20, nothing is measured between 33 and 60 K. | D176 |
| | With a measured gas-free viscosity, live oils of API 20 and above come out at 0.5 to 0.85 of the measured value: the gas relation. | D176 |
| | A step of 0.15 to 0.18 % at 343 K on the Gulf of Mexico oils: the end of n-hexane's range. | D166 |
| | Liquids with more than 70 mol % dissolved gas and dense petroleum fluids named vapour have no measurement behind them (warned). | D166, D171 |
| | No carbon number above about C113: a factor of 2.6 to 3 on oils with a C7+ molar mass above 500. | D162 |
| Viscosity, dense fluids | Worse than before D171: n-octane (19 to 23 %), propane at T / Tc 1.5 to 2 up to 20 Pc (2.6 to 7.8 %), ethane above 20 Pc (4.9 to 22.4 %). | D171 |
| Viscosity, solvents | No value for sulfolane with more than 1 mass % water, solvents with 10 to 90 mol % hydrocarbon, two solvents with less than 10 mass % water, carbon dioxide in methyl diethanolamine or blends above 0.015 mol per mol of solution, nor outside each solvent's temperatures (ethanol 268 to 353 K, methanol 243 to 373, amines to 393). | D179 |
| | Monoethanolamine misses three limits (two papers 9.5 and 18 % off); propylene glycol about 11 % off at 253 to 263 K. A loading found by the flash may be far too low: no amine chemistry. | D179 |
| | Triethylene glycol: no value; a third data set with water is needed (Neerup and Fosbol 2025, open, not reachable on 2026-12-24). | D179, D180 |
| | Alcohols and sulfolane to 10 mol % in hydrocarbons: off by what the method misses on the hydrocarbon, 45 % low (cyclohexane) to 34 % high (ethylbenzene). | D178, D179 |
| Viscosity, gas | Chung on propane near its critical point 3.3 % (V055, known failure). MDEA and sulfolane have no Vc. | D143, D149 |
| | Hydrogen by Chung: 42 % average error over its range, about 8 % low at 300 K and 1 bar. Refused for gas rich in hydrogen sulfide (a singular term). Gas mixtures with water or ammonia were never compared with a measurement. | D153 |
| Conductivity | No value for liquids with more than 20 mol % CO2, more than 2 mol % N2 or other compounds without a Rice-Teja reference, or a pseudo-component, except CO2, N2 and methane alone. None for n-alkanes above n-dodecane by any method. | D148, D171, D177, D178 |
| | A trace changes the method: CO2 with 1e-6 of ethane up to 28 % in dense gas; up to 63 % in dense methane / n-dodecane with a trace of N2 or CO2. | D171, D172 |
| | No critical peak: up to 49 % low beside the critical point (methane, 1.1 Pc). | D146, D171 |
| | It falls by 0.4 to 0.8 % with pressure in four windows of hot dense methane with n-decane or n-dodecane, 638 K and above. | D172 |
| | Mixtures of three and more: no measurement behind the weighting by mole fraction. | D172 |
| | Refused above 5 mol % of polar components, H2S and water among them; below, up to 4 % off, estimated (D177, D178). Pedersen's method refuses below 42.58 K of its reference. | D153, D156 |
| | Water in IF97 Regions 3 and 5 refused. | D125 |
| Surface tension | 19 to 49 % low at Tr 0.95, 50 to 90 % low near a mixture's critical point. Refused above 0.5 mol % of He, Ar, O2, CO, SO2, NH3, N2O, COS or CS2. Ethane + nitrogen 23 % off, carbon dioxide + alkanes 26 to 43 % too high. | D145, D177, D178 |
| Water beside gas or oil | Carbon dioxide: 8 % of measured points more than 20 % off (failed limit); refused outside 278 to 400 K and 200 bar. Crudes: half within 16 %, 9 of 10 within 50 %, surface-active components not modelled. A liquid with much dissolved methane: about 50 % too high at 296 K. Dense propane to n-pentane near and above their critical points: probably 10 to 30 % too high, nothing measured. Untested: hydrogen sulfide, ethane and heavier gases, LPG. | D178 |
| Density | CO2-rich liquids 4 to 12 % too dense, monoethanolamine + water 4 to 5 % too light. | D167, D169 |
| | The pressure effect on very heavy cuts is too weak (warned). | D164 |
| Phases | Four crudes with cuts extrapolated to 1250 to 1384 K drop a small heavy liquid (warned). | D165 |
| | Measured natural gases at 260 K are two-phase in the flash, at most 0.06 mol % liquid, dew temperature 0.6 to 16 K too high. | D171 |
| | Three-phase envelopes are not traced (Table 5.4 meets one at 146 to 173 K). | D156 |
| Assays | Above 922 K no molar mass of a cut is measured. Open-ended curves, and those ending at 99 to 100 %, are refused. | D151, D165, D174 |

**Follow-ups, in order**

0. Done (D179): a viscosity method for alcohol, glycol and amine solutions. Left: Weiland et al. 1998 for carbon dioxide in methyl diethanolamine and blends; a second paper on sulfolane + water; triethylene glycol (a third data set) and diethanolamine (its viscosity constants are in D179); the surface tension of aqueous monoethanolamine (99 points in hand).
1. Done (D176): an input for a measured viscosity. Left: viscosities of cuts and of the residue as input; a set of light crudes that may be committed, with two temperatures at 15 C and above; the field `viscosityCorrection` in the Flowstead app.
2. A gas relation for light oils, whose viscosity it lowers too much (D176), and for carbon dioxide above 70 mol % in oil; then measured crudes with dissolved water; then oils below API 20 (D166).
3. Measured conductivities: Gilmore and Comings 1966 (AIChE J. 12; CO2, N2 and ethane, dense gas; paper not in hand) for the step at a trace of ethane; hydrocarbon liquids with dissolved N2 or CO2 above 20 and 2 mol %;
   mixtures of three and more hydrocarbons (D171, D172).
4. Densities of CO2-rich liquids and of amines with water: COSTALD's mixing rule, no published cure found (D167, D169).
5. Conductivity of polar phases: Chung's polar beta and a reference for H2S (D153). The critical peak: Olchowy-Sengers crossover with the Span-Wagner fluids' cp0 (D148).
6. Rice-Teja references from C13 up, for pseudo-components (D148).
7. The `phaseEnvelope` API (Q-G4) and three-phase envelopes (D156). A per-component m override in `EosConfig` for PR78 characterised fluids (D152 Q-B10b).
8. Open-ended assays: a residue lump by mass and volume balance (D151). Wanted: the published edition of the API's TDB Chapter 3 (a draft is in hand, D177). Riazi and Daubert 1986, in hand, prints Eq. 3.81's m coefficient as 0.74855 in per cent: Riazi's 0.074855 is ten times too large (D154 Q-E9), PNA above M 200 can be tested with it.
9. serde_json `float_roundtrip`, which would move 801 numbers (D156).

The order of 1 and 2 is ruled; that of 3 to 9 is a proposal.

### Milestone 5 deferred and open items

- **Done (D159, 2026-12-22):** the envelope tracer steps across a critical point it stalls next to (Table 5.4 PR C80:
  176.1236 K, 2654.82 kPa; V067 gas PR unlumped: 183.7649 K, 1616.16 kPa, metastable), by this project's derivation from
  THERMO-DESIGN 10; V072.
- **Done (D161, 2026-12-22):** the critical point of an envelope is Heidemann-Khalil's, confirmed by the traced crossing
  within 0.05 K and 0.5 kPa; the Heidemann-Khalil scan no longer returns spurious critical points on trace components.
- **Done (D169 part 1, 2026-12-23):** a compound listed with an amount of zero changes no bit of any result; before, it changed liquid densities
  by up to 23 % and stopped valves with a two-phase outlet. Part 2: every compound of the database has COSTALD constants (Table 6 of
  Hankinson and Thomson, or V* from one cited density for amines, propylene glycol and R134a), so no liquid of them falls back to the EOS volume: aqueous methanol 17 to 2-4 % off,
  amines 6-15 to 2-5 % (PR). Open: monoethanolamine + water 4 to 5 % too light.
- **Done (D167, 2026-12-23):** the density of dense phases is HYSYS's up to Tr_m 0.95 (0.04 % on 573 points; D70 had misread its rule) and above it follows the measured
  data, where HYSYS's density rises with temperature (`costaldHysys` selects that). Error on 30 measured mixtures 4.0 to 2.4 %. No step where a bubble point is not found, and one
  volume at a critical point. Open: CO2-rich liquids 4 to 12 % too dense.
- **Done (D173, 2026-12-23):** a density that cannot be computed no longer stops a calculation: the EOS volume stands, with a warning that names the cause, and the
  validation harness counts it as a failure. Crudes with a very light first cut calculate; 882 crudes swept without a failure.
- **Petroleum liquid viscosity: built (D162, D166).** A characterised petroleum phase (at least 50 % by mass pseudo-components) of API 20 or above is computed cut by cut
  (Twu 1985, Chevron blending index, dissolved gas by Riazi 2005 Eq. 8.23); on 138 measured crudes the RMS error is a factor of 2.0, 91 % within a factor of 2, on six live
  oils 1.2. Corresponding states come in only for liquids with more than 70 mol % dissolved gas or less petroleum. **Below API 20 the default still refuses** (T0 below
  61.37 K): no method is reliable there; three can be chosen by name. Cases V073, V076; Hondo and Boscan stay refused. Open:
  - An input for a measured viscosity: done, D176.
  - Oils below API 20: the methods spread widely. Hondo (API 19.4) at 650 K: 2.68 mPa s by default (plain corresponding states, D162, with its warning), 0.59 by Twu 1985, 0.97 in HYSYS;
    at 300 K 84 to 224 by name, 44 in HYSYS. Nothing is measured at either (R17a).
  - Hondo split into two liquids at 300 K, 1 atm (HYSYS gives one): solved, D165.
  - Oil phases labelled vapour at high pressure did not reach the method: fixed by D163.
  - No carbon number above about C113 can be characterised: a factor of 2.6 to 3 on oils with C7+ molar mass above 500.
  - Conductivity stays refused below 42.58 K: no heavy-oil counterpart in PCS24 chapter 10.
- M5-3b (D148 stage 2): liquid critical enhancement with the Rust Olchowy-Sengers crossover and the Span-Wagner
  fluids' cp0 (Jaeschke-Schley), together (Q-RT6, Q-RT12). Heavier paraffin references
  (C13+) are needed for pseudo-components (D148 (iii)). n-heptane Vc: replaced by Ambrose-Tsonopoulos 1995's 428 (D149). Polar beta in Chung Eq. 9
  with the dipole data task. No near-critical warning on Chung conductivity. The Pedersen CS critical enhancement
  (D146 C11; HMH75 165 to 190 K up to 33.7 %). The engine-wide NASA9 cp_ig extrapolation below 200 K (methane has the
  Setzmann-Wagner cp0 in CS only). Chung on CO2 + methane (CF79) 11.3 % from [C88]'s mixing rules with kij = 1. Water
  conductivity Region 3 and 5 refused (no IF97 Region 3/5, D125). THERMO-DESIGN 12A still names R15-11 (replaced by
  Huber 2012, D146).
- Closed (2026-11-25): default liquid method. The owner kept Chung (vapour) and Pedersen CS (liquid), "Keep Chung + Pedersen" (D144); the Pedersen CS pure-liquid bias of +17 to +51 % at high pressure is a known method limit.
- M5-2 (D144): LBC on characterised fluids and points below saturation with M5A.
- M5-4 (D145): Macleod-Sugden 19 to 49 % low at Tr 0.95 (method limit, near-critical). Macleod-Sugden near-critical
  with EOS densities, V060 (c): engine 0.13 to 0.87 dyn/cm low per isotherm, -50 to -90 % from 3000 psia up (PR
  density difference to the 4th power; report-only, no change). V060 (c) stays report-only: Stegemeier 1962 states no
  uncertainty. R12-08 critical enhancement (Table 5) needs IAPWS-95 (milestone 8). Compounds without a parachor
  (He, Ar, O2, CO, SO2, NH3, N2O, COS, CS2) refuse the surface tension.
- M5-1 (D143): Chung near-critical propane 3.3 % vs CoolProp (V055 known failure). Dipole moments (a separate data task, D149 Q3) and the Vc of MDEA and sulfolane
  (no source; D149): until then Chung refuses phases with water, H2S, alcohols, glycols, amines and
  the other polar compounds. V056: Langelandsvik 2007 and Schley 2004 added (D143 follow-up): Chung 2.94 / 2.17 %, LGE in its domain 1.19 %. Poling et al. chapter 9
  examples as a 1e-3 check, if supplied (D143 Q2). The Chung / Pedersen jump is reported in V061 (D143): propane up to 37 % near its critical point.

## Milestone 5A: petroleum assay characterisation (owner, D110: after M4, before M6)

| Task | Tag | What |
|---|---|---|
| M5A-0 | [Opus] | **Done 2026-12-08 (D150; docs only, hash unchanged).** Design `docs/M5A-DESIGN.md`: assay route (D86 / D2887 / D1160 to TBP by Daubert 1994 and Maxwell-Bonnell; monotone working curve, Riazi Eq. 3.35 ends; cuts; one Watson K to bulk SG; Riazi-Daubert API-form MW; D48 critical constants; PNA reported) and compositional route (Pedersen Eqs. 5.10-5.12, lumping, mixing); k_ij and enthalpy-basis rules for pseudo-components; cases V062 to V070. Q-A1 to Q-A21 ruled by the coordinator (D150) |
| M5A-1 | [Opus] | **Done 2026-12-09 (D151; new cases only).** `fs_components::assay`: input normalisation, D86 / D2887 / D1160 to TBP (Daubert 1994 defaults, Riazi-Daubert options, Edmister-Okamoto + Maxwell-Bonnell with Kw), monotone working curve; Riazi Tables 3.2-3.11 transcribed (`data/petroleum/`). V062 passes (0.10 C); V063 consistency passes. Eq. 3.35 ends failed out of sample (up to 58 K): not adopted by default, explicit option only (Q-C11, amends Q-A7). Misprints found: Table 3.5 50 % a, Eq. 3.34 10 %, Maxwell-Bonnell F > 478 K (1966 TDB p. 5-17 is the second witness) |
| M5A-2 | [Opus] | **Done 2026-12-10 (D154; new cases only).** `fs_components::assay::cut` and the `assay` API (M5A-2b folded in): cutting by count or temperatures on any basis (exact quadrature), Tb volume average, one Watson K to bulk SG, Eq. 2.51 MW, D48 constants, SG / MW curves (Q-E7), light ends (Table 2.1 SG, two passes agree), residue lump for open crudes (Q-E1, Kw-equal Tb warned -14 to +54 K), start at the heaviest light end (Q-E2, opt-in), carbon number capped at C40 (Q-E8), PNA only to M 200 (Q-E9: Eqs. 3.81-3.82 fail Riazi-Daubert 1980 Table III, suspected misprint). V064 passes; V069 (Riazi Table 4.3, six crudes) identities and sums pass, comparisons report-only |
| M5A-2b | [Sonnet] | **Done 2026-12-10 (D155; hash unchanged).** `assay` accepts Flowstead's always-sent defaults (`cuts: 10` with `cutTemperatures`, `basis: "volume"` on D2887), refuses unknown fields, reports PNA as numbers, keeps requested light-end names; null = default tests |
| M5A-3 | [Opus] | **Built (D152).** Plus-fraction split (Pedersen, Table 2.3 M to C45), equal-weight lumping, mixing and weaving (`fs_components::plus_fraction`, `fluid`); characterised-fluid package with the C7+ shift and pseudo-component k_ij (`fs_thermo::characterised`); `characterizeFluid` (SRK, PR, PR78; bulk Watson K on the MeABP); V065, V066, V067 pass. Shared types (`Compound.carbon_number`, `AssayResult`) merged first (#87) |
| M5A-4 | [Opus] | **PR 1 merged 2026-12-10 (D156; #92, bd6a159, hash unchanged):** flowsheet hypotheticals, Pedersen volume shift, assay blending, bulk sulfur and viscosity. **PR 2 (D156):** V068 (characterised fluids through PT/PH/PS, envelope, transport counts; 3.6 min), V070 (Riazi-Daubert 1986 Table III reproduced, A max known failure), V064 blend part; Q-H3 transport refusals at the cause (no output moves); envelope tracer root-continuity fix (nothing moves). **k_ij (a) and the Q-H2 band merged 2026-12-22 (#94, 9aa295c, hash 1bf3682f21dd0d24);** check-local sped up (D158, #95); R17b recorded. Open: Table 5.4 lumped against unlumped; R17a pending, coordinator |
| M5A-5 | [Opus] | **Done 2026-12-22 (D157; new cases only).** `petroleumProperties`: a stream's TBP (volume, mass, mole), D86, D2887 and D1160 (10 mmHg) curves, MW, SG, API, Watson K and MeABP from its composition (`fs_components::assay::stream`; the D151 methods inverted; no fit). V071 passes at bands ruled before the run. A gap between neighbouring pseudo-components is drawn as a slope and warned (D157). No EFV curve or product-quality properties |
| D164 | [Opus] | **Built 2026-12-22.** Density of phases with pseudo-components from their own SG (COSTALD, solved V*, Thomson 1982 pressure effect, stretch to the EOS critical volume): was 5 to 17 % low. V074. Open: the step at a trace (D167) |
| D165 | [Opus] | **Built 2026-12-23.** Critical constants of cuts: Twu 1984 and Lee-Kesler 1975 omega by default, continued above 1060 K; most crudes were split into false second liquids at 300 K. Open: four crudes with cuts above 1112 K still drop a small heavy phase. R17a recorded 2026-12-23 (`validation/hysys/2026-12-22-R17a/`), its viscosity comparison with D166 in |
| D174 | [Opus] | **Built 2026-12-23.** `assay` refusals name the cut (Tb, SG, Watson K), the cause and what to check; a cut whose Pc is below 1 atm is refused; warning on a bulk Watson K outside 8.5 to 13.5. No output moved |

Handoff (D157, D164, D165, R17a, D174; 2026-12-23): all merged, nothing open in M5. For whoever continues:
- **Known limits, recorded:** four crudes with cuts extrapolated to 1250-1384 K drop a small heavy liquid, from the EOS and the assumed curve end (D165; warned). Above
  922 K no molar mass of a cut is measured. The pressure effect on the density of very heavy cuts is too weak (D164; warned).
- **Ruled:** curves ending between 99 and 100 % stay refused (D174); assay molar mass stays Riazi Eq. 2.51 (R17a, 99 measured cuts).
- **Two NOAA records are faulty** and not to be used as they are: AD02616 (degrees F converted twice) and AD02547 (degrees F labelled C); AD02217 holds one temperature of 2108 C (D174).
- **Evidence and programs** (outside the repository): `D:\flowstead\support\` d164-draft, d165-evidence.md with d165-draft, r17a-draft, d174.

Handoff (density and critical-point session, 2026-12-23): D159, D161 (#98), D167, D169 and D173 are done; the last three are the density record. The default density
is `fs_thermo::density::dense_volume` (HYSYS's rule up to Tr_m 0.95, stretched EOS volume above), D70's bubble-pressure correction for phases of more than half water, D164 with
pseudo-components. HYSYS's densities are in `validation/hysys/2026-12-23-R18/`; measured sets and generator: `validation/literature/mixture-density/`,
`validation/tools/make_cases_d167.py`. Open, none started:
- CO2-rich liquids 4 to 12 % and monoethanolamine + water 4 to 5 % off: COSTALD's mixing rule, no published cure found.
- Liquid conductivity of n-decane and toluene 11 to 15 % off at the reference density (V059, the method).
- What HYSYS does with water in a hydrocarbon phase and with phases of more than half water is not known; no HYSYS run covers them.

Handoff (M5A-4 k_ij (a), 2026-12-22): D156, merged (#94). Pedersen et al.'s k_ij for characterised fluids, ruled and merged by the
coordinator's ruling under the owner's delegation; Q-H2 band ruled (per fluid and branch, flash-refined). Next: Table
5.4 lumped against unlumped (out of sample, under the ruled band method); the tracer follow-up is done
(D159); R17b and R17a recorded (`validation/hysys/2026-12-15-R17/`, `2026-12-22-R17a/`). D160: saturation solutions past
the alpha function's zero (6e4 to 1e5 K at 1000 MPa) are refused. D168: beside a
critical point a collapsed solution is no longer accepted by the P-VF and T-VF flashes. D163 with
D170 (amend D91): the vapour is the loosest packed phase, by v / b, if it is a gas, and a dense fluid above its critical
temperature is a gas, beside a liquid and alone; a vapour fraction of two liquids is refused. D171: viscosity and
conductivity of a dense fluid go by its density, whatever its name; no step at the critical temperature. Known limit of D166:
a step of 0.15 to 0.18 % at 343 K on the Gulf of Mexico oils, the upper end of n-hexane's range in `cut_viscosity.rs`. Known limit of D171: the conductivity of four hot dense mixtures of
methane with n-decane or n-dodecane, at 638 K and above, falls by 0.4 to 0.8 % over some pressures (D172 has the cases). D172 (a): Rice-Teja
weights every component's reference by its mole fraction; the step where the second most abundant component changes is gone. (b): on
measured CO2 with N2 or methane D171's conductivity is better than Chung's; for CO2 with ethane the data away from the critical point are
too few, so the step at a trace stays (Gilmore and Comings 1966 would help).

Handoff (M5A-4 PR 2, 2026-12-10): D156. Paused by the owner after PR 2 (coordinator, 2026-12-10). Next, on a new
branch ([Opus]): **k_ij (a)**, approved by the owner 2026-12-10 ("Yes go ahead"); the moved-output list is ruled by the
coordinator under the owner's delegation 2026-12-10 ("Do the best whenever it comes"). Scope: Pedersen-characterised
fluids (`characterizeFluid`, and flowsheet hypotheticals derived from one, i.e. with `eosSet`) take PCS24's whole set
(p. 138): zero between all hydrocarbons, defined light ones included, and Table 4.2 (p. 107) for N2, CO2 and H2S;
PR78 takes the PR block; water pairs keep the engine's; assay cuts and ordinary mixtures keep D63; user overrides win.
Misprint rulings (coordinator, to record in D156): CO2-C7+ = 0.1000, not Table 4.2's 0.0100 (witnesses Tables 7.12,
7.16, 9.16, 9.23); PR N2-CO2 = -0.0170, not +0.0170 (witnesses Table 7.12's PR block, the SRK sign in both tables, the
engine's -0.016 of Nishiumi et al. 1988 group 12); H2S-C7+ = 0 as the book's choice. Transcription (page image, 220
dpi) to commit with it: the M5A-4 scratch `pcs24-table-4.2.csv` (redo from p. 107 if lost). Send the coordinator, and
do not merge before the ruling: (1) the dump-diff file and a table of every moved case (old, new, cause); (2) proof
every moved case is a characterised fluid or derived from one (assay cuts, ordinary mixtures unmoved); (3) consistency:
H, S, Cp against numerical derivatives, no isotherm crossing, Table 4.2 read back from the engine; (4) the Q-H2 band
re-measured on the new k_ij, max |dT| metric (band 1.5 x max, K). Then make the Table 5.4 critical-point and
cricondenbar checks blocking and run Table 5.4 lumped against unlumped. R17a/R17b: recorded since (report-only
commit later). Follow-ups: the `phaseEnvelope` API (Q-G4); three-phase envelopes (the
Table 5.4 envelopes meet a three-phase region at 146-173 K); COSTALD had no characteristic volume for hypotheticals
(EOS liquid density used): done, D164; serde_json `float_roundtrip` (would move 801 numbers); after M5, measured
conductivities of hydrocarbon liquids with dissolved N2 or CO2, which would settle D171's step at a trace; Hondo split into two liquids at
300 K, 1 atm: solved, D165.

Handoff (M5A-2b, 2026-12-10): D155. Open: D152 Q-B8 also assigned flowsheet hypotheticals and
`volumeShift: "pedersen"` to M5A-2b; not built (not in the task brief), needs a task. Bulk sulfur and viscosity: M5A-4.

Handoff (M5A-2, 2026-12-10): open items. (1) The Q-A17 energy-basis test on assay cuts (M5A-3's
`characterised_basis.rs` pattern) for M5A-4, with the characterised fluids through flash. (2) Riazi and Daubert 1986 (the PNA original) would
settle the suspected Eqs. 3.81-3.82 misprint (D154 Q-E9; the coordinator asks the owner).

Handoff (M5A-1, 2026-12-09): next is M5A-2 ([Opus]). Use `assay::working_tbp` and refuse cutting when
`WorkingCurve::missing_ends` is not empty (D151 Q-C11). Open item to design first: open-ended crude assays
(residue lump by mass / volume balance, Riazi 2.4.2 and Table 4.3; D151 Q-C11 survey). Still waiting on the owner for
API TDB 6th+ (3A1.1, 3A3.1, 3A3.2, 3A2.1) and the 1986 / 1994 originals: the Riazi-only flags stay until then.

Handoff (M5A-0, 2026-12-08): next is M5A-1 ([Opus]), from `docs/M5A-DESIGN.md` sections 3.1-3.3 and 7 (V062, V063).
Transcribe Riazi Tables 3.2-3.11 from page images (book pp. 102-106) with page cites; rule V063's band from the
leave-one-out run before running it. Waiting on the owner: API TDB 6th+ Procedures 3A1.1, 3A3.1, 3A3.2, 3A2.1,
5A1.13 and Maxwell-Bonnell 1957 (D150 Q-A2). M5A-3 may run beside M5A-1.

Handoff (M5A-3, 2026-12-10): D152 Q-B1 to Q-B13 ruled and built. Shared for M5A-2: `fluid::pseudo_conventions`
(hf = s0 = 0 and the caller's carbon number, which sets the pseudo-component k_ij) and
`assay::bulk::bulk_watson_k` (Riazi Eq. 2.13 on the MeABP, Eqs. 3.3-3.5). Follow-up proposed by the coordinator: a
per-component m override in the cubic `EosConfig` (Q-B10b (c)), so PR78 characterised fluids need no jump-band
refusal. Cases are generated by `validation/tools/make_cases_m5a.py`. Flowsheet hypotheticals and
`volumeShift: "pedersen"` are M5A-2b's (Q-B8); characterised fluids through flash, envelope and transport are
M5A-4's (V068).

## Milestone 6: unit operations, solver, contract

Design: `docs/M6-DESIGN.md` (D190), approved by the owner on 2026-12-24. Order (ruled): M6-1A, M6-1B, M6-2, then the others in parallel, M6-8 last.

| Task | Tag | What | State |
|---|---|---|---|
| M6-0 | [Opus] | Design: every unit's equations and degrees of freedom, the solver, shared types, validation, task plan | done, approved |
| M6-1A | [Opus] | The whole flowsheet contract; every field used or reported; missing stream keys; a hypothetical's missing properties estimated and named (O6); `plus` / `minus` in the case format | done (D191) |
| M6-1B | [Opus] | `Fluid`, streams, notices, unit trait and registry in `fs-unitops`; both valves moved with no number moving; solver without loops | done (D192) |
| M6-1C | [Opus] | The lost notes of a valve's outlet (solid carbon dioxide first), its double warnings with free water, the wrong text behind a failed valve; the enthalpy basis "dwsim", and Steam Tables accepting a named basis; the k_ij rule beside `a12` and `a21` (rulings in D192) | next, before M6-2 |
| Water density | [Opus] | Pure water by IF97 Region 1, solutions only where no error rises; its own decision number (ruling in D192) | after M6-1B |
| M6-1D | [Opus] | The two faults of the energy flash below; then the energy check of every unit is switched on (`ASSERT_ENERGY`) | next, before M6-2 |
| M6-2 | [Opus] | Mixer, splitter, component splitter, valve with Cv, heater, cooler, air cooler, energy streams; rule S3 for the valve; the refusals of solids, columns and reactors (5.8) | after M6-1C and M6-1D |
| M6-3 | [Opus] | Separators (2- and 3-phase), tank | after M6-2 |
| M6-4 | [Opus] | Pump, compressor, expander (isentropic and polytropic; curves, speed lines) | after M6-2 |
| M6-5 | [Opus] | Heat exchanger (simple, then rated by UA) | after M6-2 |
| M6-6 | [Opus] | Pipe segment (Beggs-Brill first), sections, fittings, orifice | after M6-2 |
| M6-6B | [Opus] (owner, D110) | Black-oil package for the pipe: Rs, Bo, Pb, oil compressibility, dead and live oil viscosity, gas Z and viscosity, surface tension, water. Not a `ThermoModel`: a `Fluid` without enthalpy | after M6-2 |
| M6-7 | [Opus] | Recycles (Broyden, Wegstein), tears, Set, Adjust, controllers, backward specifications | after M6-2 |
| M6-8 | [Opus] | Flowstead benchmarks 01 to 10, 16 to 19 (and 20, 21) through `api.solve`; comparison report | last |

**Known faults** (D192; both in `flash_energy`, `crates/flash/src/ph.rs`, found by the energy balance; task M6-1D). A jump of h(T) between equal phase labels is taken for water's alpha switch, and a state with a wrong enthalpy is returned:
- at the boiling point of two liquids: water 0.5, n-decane 0.5, 442.85 K, 11.5 bar, valve to 6.9 bar: 2,572 J/mol short, no vapour instead of about 7 %, status `converged`. Feeds by pressure and enthalpy have it too;
- in free-water mode where the pure water has no liquid root: methane 0.8, ethane 0.1, propane 0.07, water 0.03, 168.9 K, 18 bar, valve to 6 bar: 160 J/mol short at 143.5 K, `converged`; liquid water at -130 °C without a warning.

Known too: a valve's outlet loses the notes of its flash, among them that solid carbon dioxide may form (D192; task M6-1C).

## Milestone 7: WebAssembly, HTTP service, performance

| Task | Tag | What |
|---|---|---|
| M7-1 | [Opus] | `fs-wasm` build, JS wrapper with instance recovery, size budget |
| M7-2 | [Opus] | `fs-service` with the routes of `shared/openapi.yaml` |
| M7-3 | [Opus] | 50-stream gas plant benchmark; profile; warm starts |
| M7-4 | [Opus] | Performance work that touches flash convergence paths (stability skipping, direct state-function flashes) |

## Milestone 8 and later

Columns (inside-out) [Fable design, Opus implementation], reactors (conversion, equilibrium, Gibbs), safety
(PSV, depressuring; API 520 / 521), activity models (NRTL, UNIQUAC), IAPWS-95 package (IF-97 moved
to milestone 4, M4-6, owner's ruling 2026-11-15; CPA, GERG-2008 and Lee-Kesler-Plöcker brought forward: D181 to D189).
Each starts with a design session that extends the docs.

## Session log

| Date | Model tag | Summary |
|---|---|---|
| 2026-11-11 | [Fable] | Design documents, reference script, 30 validation cases. No engine code. |
| 2026-11-13 | [Fable] | Owner's answers and first HYSYS values recorded and analysed; Flowstead files copied; HYSYS requests list. No engine code. |
| 2026-11-13 | [Opus] | HYSYS batch 1 stored, normalised, checked and recorded (VALIDATION 8.4, V033 to V037, D25). H-1 analysis left for a [Fable] session. |
| 2026-11-13 | [Opus] | M1-1 workspace skeleton and CI. Q8, Q9 answered (D26, D27). |
| 2026-11-13 | [Fable] | H-1: batch 1 analysed; entropy datum, gas constant and water alpha established; design reproduces HYSYS (D28 to D30). |
| 2026-11-13 | [Opus] | Q7, Q10, Q11 recorded (D31). M1-2 fs-numerics, tested native and wasm (D32). |
| 2026-11-13 | [Opus] | Batch 1 archive stored. M1-3 fs-units; V001 passes (D33). |
| 2026-11-13 | [Opus] | M1-4 fs-components with the data build check (D34); environment with NIST access. |
| 2026-11-13 | [Opus] | components.csv from open sources (D35); M1-5: 44 compounds generated (D36). |
| 2026-11-13 | [Opus] | D37 data verification strategy; M1-6 ideal gas, V002 to V006 (a) pass (D38). |
| 2026-11-13 | [Opus] | M1-7: IAPWS-IF97 Region 4 vapour pressure of water; V007 passes (D40). |
| 2026-11-13 | [Opus] | M1-8: validation runner, M1 case files, REPORT.md, CI job (D41). |
| 2026-11-13 | [Opus] | M1-9: 10 reference values checked against the NIST WebBook; CoolProp values confirmed (D42). |
| 2026-11-13 | [Opus] | M1-10: hypothetical components, four correlations, method per property; n-decane check (D43). |
| 2026-11-14 | [Opus] | M2-1: cubic EOS (PR, PR78, SRK), water alpha, k_ij(T), root selection; Z of V008 to V018 pass (D44). |
| 2026-11-14 | [Opus] | M2-2: ln phi, residual and derived properties, phase_props; V008 to V018 pass; V006 (b) run 1 passes (D45). |
| 2026-11-14 | [Fable] | M2-3: Helmholtz-function derivatives; closed forms reproduced to 1e-12; V019, V020 pass on 1500 random states (D46). |
| 2026-11-14 | [Opus] | Kesler-Lee 1976 checked via two secondary sources; n-decane MW +7.9 % is the correlation's; Riazi-Daubert Vc units corrected (D47). |
| 2026-11-14 | [Fable] | Owner's rulings on sources and defaults (D48): Twu checked against the paper; MW comparison by family; no default switched. |
| 2026-11-14 | [Opus] | M2-4: COSTALD, Rackett, Peneloux shift, D9 blend; constants checked against the papers; V021 liquid density and identity 11 pass (D49). |
| 2026-11-14 | [Opus] | M2-5: phase label (VO11, design formula corrected), `Prop`, reporting rules of 4.1, overall properties (D50). |
| 2026-11-14 | [Fable] | D51: Table 6 data for 39 compounds, Rackett mixtures, PR shift (Pedersen default, Jhaveri-Youngren option), polar warning, NIST density tests; Wikidata has no critical constants (Q12 open). |
| 2026-11-14 | [Fable] | D52 (owner's rulings on the shift defaults); PR #1 merged, CI green; M2-6 benchmarks recorded. |
| 2026-11-14 | [Fable] | M2-7: literature constants checked against the papers and listed; water-alpha range and Riazi-Daubert MW differences reported (D53). |
| 2026-11-14 | [Fable] | D54: owner's rulings on D53 applied; PR #2 for M2-6 and M2-7. |
| 2026-11-14 | [Opus] | PR #2 merged; V033, V034 case files (1083 checks pass; HYSYS's nitrogen MW found); Kesler-Lee Cp blocked (D55). |
| 2026-11-14 | [Opus] | Kesler-Lee ideal-gas Cp of hypotheticals from two sources (D56). |
| 2026-11-14 | [Fable], [Opus] | DQ-1 to DQ-4: cross-source agreement, physics checks with fixtures, grades in CSV/TOML/API, HYSYS parity panel R10; propylene glycol omega reported (D57). |
| 2026-11-15 | [Opus] | PR #4 merged; owner's rulings applied (D58); M3-2 stability analysis, V023 stability and the random-mixture property test pass (D59). |
| 2026-11-15 | [Opus] | PR #5 merged; M3-1 Rachford-Rice, property tests against a double-double root, three precision defects found and fixed (D60). |
| 2026-11-15 | [Fable] | PR #6 merged; M3-3 PT flash and pure saturation; V021 to V025 pass incl. HYSYS (V024 run 1); near-critical grid; 70 000 random flashes (D61). |
| 2026-11-15 | [Sonnet] | Batch 2 R7 and R9 stored (D62, VALIDATION 8.6); basis-check test for all compounds. Nothing else. |
| 2026-11-15 | [Opus] | PR #7 merged. k_ij source plan and parity against R9 (D63): HYSYS hydrocarbon pairs are Chueh-Prausnitz n = 1. Nothing entered. |
| 2026-11-15 | [Opus] | Owner's rulings on D63 recorded (Chueh-Prausnitz n = 1, Nishiumi 1988, Gao option, no PPR78). |
| 2026-11-15 | [Opus] | PR #8 merged. M3-7 (D64): stream properties, V024 run 1 complete, run 2 reported, minimal api.solve, benchmarks 01, 03; 05 waits for M3-6. |
| 2026-11-15 | [Opus] | D63 k_ij entered; benchmark 03 0.94610. D65: Chueh-Prausnitz 1969 built; V024 decides Ps (bubble pressure), not the mixture rule: owner asked. |
| 2026-11-15 | [Opus] | R8 stored and tested (V038, D66): 3,931 vapour checks pass with HYSYS's constants; findings reported. |
| 2026-11-15 | [Opus] | PR #9 merged. D67: rulings on D65 and D66 applied (COSTALD default, Tables 3, 4, HYSYS Hf and datum for 38 compounds, R11). |
| 2026-11-15 | [Opus] | M3-4 (D68): flash_p_vf, flash_t_vf; V029 passes; 2,500 random mixtures. |
| 2026-11-15 | [Opus] | D69: Pedersen pages (PR78 limit 0.49, C7+ shift and correlations, Table 5.4 fluid). |
| 2026-11-15 | [Opus] | D70: R11 stored; COSTALD pressure correction ruled (HYSYS parity), as-published option; V039 passes (982 points). |
| 2026-11-15 | [Opus] | Owner's ruling on the sign of Pedersen Eq. 5.6 recorded (D69; regression test). |
| 2026-11-15 | [Opus] | PR #10 merged. M3-6 (D71): flash_ph, flash_ps, the valve in solve; V027, V028 pass; benchmark 05 converged. |
| 2026-11-15 | [Opus] | D72: single-phase liquid streams get the COSTALD pressure correction from their bubble pressure. |
| 2026-11-15 | [Opus] | PR #11 merged. Rulings on D71 (primary below the water alpha switch, alternative kept) and D72 applied; R12 requested. |
| 2026-11-15 | [Opus] | D73: feed streams by vapour fraction, enthalpy or entropy in solve; benchmark 02 refused (needs IAPWS-IF97). |
| 2026-11-15 | [Opus] | PR #12 merged. M3-5 (D74): envelope tracer, Heidemann-Khalil, route 3 by the envelope; V026 closed, V040 added. Q12 checklist; IF97 to M4-6. |
| 2026-11-15 | [Opus] | Owner's digest: Gao and Nishiumi tests; H2/He quantum-gas constants (D75); Q12 constants for 16 of 18, three compounds in the database; amine densities (D76). |
| 2026-11-15 | [Opus] | Owner's digest v2 (D77): MEA; seven acentric factors; 55 compounds; MEA density test; V020 amended. |
| 2026-11-15 | [Opus] | D78: molar masses from CIAAW 2024; Q12 checklist cited; Cp/Hf/S gap and proposals. |
| 2026-11-15 | [Opus] | M3-9 (D79): reference critical point and saturation pressures for V026. |
| 2026-11-18 | [Opus] | M4-6 (D125): IAPWS-IF97 package (Regions 1, 2, 4; backward equations), V050, benchmark 02 solves. |
| 2026-11-19 | [Opus] | M4-13 (D132): methanol hydrate solve and V051 (Ng and Robinson 1985); 7 of 12 groups fail on the D130 k_ij's water activity; methanol stays refused; M4-14 added. |
| 2026-11-19 | [Opus] | M4-14 (D134): methanol / water refit on gamma_w; constant, k1T, k2/T all fail the ruled standard; on the CPA list; methanol stays refused. |
