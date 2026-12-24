# Milestone 5A: petroleum assay characterisation, design (M5A-0, D150)

Status: **ruled** (2026-12-08, D150). Designed by [Opus] in M5A-0; Q-A1 to Q-A21 ruled by the M5 coordinator under the
owner's delegation of 2026-12-07 ("Do what is best for the sake of perfect engine"). Section 9 gives each ruling.
Plan only: no engine code, no data, no validation output (hash unchanged).

Scope (STATUS, Milestone 5A; owner D110, "M5A: petroleum assay characterisation", 2026-12-08): assay input,
distillation-curve interconversion, end extrapolation, cutting into pseudo-components, property assignment from the
M1-10 correlations, light ends, the C7+ plus-fraction split, blending of assays, validation. No proprietary assay
library is redistributed; users enter their own assays (D110 item 2).

## 1. Sources

Read for this design from page images (never the OCR layer). Page numbers are the printed book pages.

| Tag | Source | Used for | In the owner's folder |
|---|---|---|---|
| [R05] | Riazi, Characterization and Properties of Petroleum Fractions, ASTM MNL50 (2005) | curve interconversion (section 3.2.2, pp. 101-108), complete-curve model (3.2.3, pp. 108-110), PNA (3.5.1, pp. 120-127), distribution and splitting (4.5, 4.6, pp. 164-187), published crude assays (Table 4.3, pp. 157-159) | yes |
| [PCS24] | Pedersen, Christensen, Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed. (2024) | plus fraction (5.1.3, Eqs. 5.10-5.22, pp. 130-134), Tables 5.4, 5.6, 5.8, 5.9, lumping (5.3, Eqs. 5.29-5.39, pp. 138-142), mixing fluids (5.5, Eqs. 5.41-5.43, pp. 144-145) | yes |
| [WB00] | Whitson and Brulé, Phase Behavior, SPE Monograph 20 (2000), ch. 5 | gamma model (5.3.2), characterisation factors (5.4.2), lumping (5.7); second witness for Kesler-Lee / Riazi-Daubert constants (D48) | yes (page numbers to be read from the images in M5A-3) |
| [RD80p] | Riazi and Daubert, Ind. Eng. Chem. Process Des. Dev. 19 (1980) 289, "Prediction of the composition of petroleum fractions" | PNA from Ri and VGC / VGF (original of [R05] Eqs. 3.60-3.74) | yes |
| [RD87] | Riazi and Daubert, Ind. Eng. Chem. Res. 26 (1987) 755 | Tc, Pc (already in the engine, D53) | yes |
| [TDB66] | API Technical Data Book, 1966 edition, ch. 3 | **not a witness**: its interconversions are the graphical Edmister methods (Table 3-0.2, p. 3-2), replaced in the 5th edition (1988) by Riazi-Daubert ([R05] p. 102). Only use: the D86 cracking correction, Table 3-0.2 note 2 | yes |

**Not in hand (originals of what [R05] reprints; D48 item 3 needs two agreeing secondary sources or the original):**

1. Riazi and Daubert, "Analytical correlations interconvert distillation-curve types", Oil & Gas J. 84 (Aug. 25,
   1986) 50-57 ([R05] ref. 22): Eqs. 3.13-3.19, Tables 3.2-3.5.
2. Daubert, "Petroleum fraction distillation interconversions", Hydrocarbon Process. 73(9) (1994) 75-78 ([R05]
   ref. 23): Eqs. 3.20-3.28, Tables 3.7, 3.9, 3.11.
3. API Technical Data Book, 6th edition or later (1997+), Procedures 3A1.1, 3A3.1, 3A3.2, 3A2.1 and 5A1.13 ([R05]
   ref. 2): second witness for items 1, 2, 4 and 5 at once. **The single most useful item to request.**
4. Maxwell and Bonnell, Ind. Eng. Chem. 49 (1957) 1187 ([R05] ref. 27): Eqs. 3.29-3.31. [R05] p. 107 prints the
   same F expression for 367-478 K and for > 478 K; one of them is probably a misprint. Needs a second witness.
5. Edmister and Okamoto, Petroleum Refiner 38 (1959) ([R05] ref. 17): the D1160 regression Eq. 3.34 (p. 108).
6. Riazi and Daubert 1986 PNA from SG and m or CH ([R05] ref. 36): Eqs. 3.75-3.82 (p. 125), the PNA route that
   needs no viscosity.
7. Pedersen, Thomassen, Fredenslund, Ind. Eng. Chem. Process Des. Dev. 23 (1984) 163 and 24 (1985) 948 (the
   C7+ split and lumping originals, [PCS24] refs.): optional; [PCS24] is the owner-ruled reference for this part.
8. Conductivity / viscosity data on narrow petroleum fractions (for the transport check of section 6), e.g. the
   data [R05] ch. 8 cites. Optional, see Q-A16.

The Pedersen part (M5A-3) is fully covered by [PCS24]; the interconversion part (M5A-1) rests on [R05] alone
until items 1-5 arrive (Q-A2).

## 2. Two routes, one output

| Route | Input | Typical user | Property path | Task |
|---|---|---|---|---|
| **Assay** | a distillation curve (TBP, D86, D1160, D2887) with bulk SG / API, optional SG and MW curves, light ends | refinery, crude and product streams | Tb and SG per cut, then M1-10 correlations (D43, D48) | M5A-1, M5A-2 |
| **Compositional** | SCN mole fractions to C(n), M and density at 15 C of each, plus fraction C(n)+ with M and density | reservoir and condensate PVT reports | Pedersen split and [PCS24] Eqs. 5.1-5.5 (built, not wired, D69 item 4) | M5A-3 |

Both end as `Origin::Hypothetical` compounds pushed into the flowsheet's `ComponentSet` (D43), with every
property's method id and grade, and a composition over database compounds plus pseudo-components. Thermo, flash
and transport see ordinary compounds (section 6).

## 3. Assay route (M5A-1, M5A-2)

### 3.1 Input normalisation

- Temperatures in K, percents 0-100, monotone rising (refused otherwise, with the point named). At least 3 points
  (the three-parameter model of 3.3 needs them).
- Bulk SG at 60 F / 60 F or API gravity (`SG = 141.5 / (API + 131.5)`, definition); one of them required unless an
  SG curve is given.
- D86, D1160: liquid volume percent by definition; D2887: mass percent by definition; TBP: the stated basis
  (Flowstead `AssayBases`).
- D1160: the stated pressure (default 10 mmHg). D86: whether the lab reported cracking-corrected temperatures
  (Q-A6).
- Bulk MW, sulfur (wt %), kinematic viscosity at one or two temperatures: optional; their use is Q-A10 and Q-A15.

### 3.2 Conversion to TBP ([R05] section 3.2.2, summary chart Fig. 3.20, p. 109)

| From | Method (default per Q-A3, Q-A4) | Equations | Validity printed |
|---|---|---|---|
| D86 | Daubert 1994: TBP(50) from D86(50), then differences between cut points `Y_i = A X_i^B` | [R05] Eqs. 3.20-3.22, Table 3.7 (pp. 103-104) | D86(50) < 250 C, extrapolation to 315 C ([R05] p. 104); max X_i per segment in Table 3.7 |
| D86 | Riazi-Daubert 1986 (option): `TBP = a D86^b` point by point | Eq. 3.14, Table 3.2 (p. 102) | per-point ranges in Table 3.2 |
| D2887 | **Default since D177: taken as the TBP, on its mass basis** (API Procedure 3A3.4, draft) | none | every point kept |
| D2887 | Daubert 1994 direct (option): TBP(50 vol) = SD(50 wt), then `V_i = C W_i^D` | Eqs. 3.23-3.25, Table 3.9 (p. 104) | TBP(50) 120-370 C |
| D2887 | via D86 (option): Eqs. 3.26-3.28 (Daubert) or 3.18-3.19 (Riazi-Daubert), then D86 to TBP | Tables 3.11 (p. 106), 3.5 (p. 103) | as printed |
| D1160 at 10 mmHg | Edmister-Okamoto regression: TBP(10 mmHg) | Eq. 3.34 (p. 108) | 50 % point equal by assumption |
| any, P to 760 mmHg | Maxwell-Bonnell with the Watson-K correction | Eqs. 3.29-3.31 (pp. 106-107) | three P ranges |
| D1160 at P != 10 mmHg | P to 760 by 3.29, 760 to 10 mmHg by 3.30/3.31, then 3.34, then 3.29 ([R05] p. 108, "two steps") | | |

Daubert's methods are written on the 0/10/30/50/70/90/100 (D86) and 5/10/30/50/70/90/95/100 (SD) points. A
curve given at other percents is first interpolated (3.3) to those points, converted, and the TBP is rebuilt from
the converted points. A point at a percent the method does not have is never extrapolated by the conversion
itself, only by 3.3.

Basis: D86 / TBP conversions are volume to volume. SD to TBP gives TBP in volume percent (Eq. 3.23 equates
50 wt % with 50 vol %). Mass and mole bases of the TBP (for the cuts) follow from each cut's SG and MW (3.5),
iterated to a fixed point (converges in 2-3 passes; tolerance 1e-10 in fractions).

### 3.3 The working curve and its ends ([R05] section 3.2.3, Eqs. 3.35-3.38, pp. 108-110)

- **Inside the data:** monotone piecewise-cubic interpolation (Fritsch-Carlson) of T against percent. It honours
  every point and never overshoots, so a cut never gets a temperature outside its neighbours. Not a fit.
- **Ends:** the Riazi distribution `(T - To)/To = [(A/B) ln(1/(1 - x))]^(1/B)` (Eq. 3.35), fitted by linear
  regression of its log form to the measured points, with To below the first point and B = 1.5 for open-ended
  residues ([R05] p. 110). It gives T at 0 % and at the end point of Q-A7. **This is a fit**, so it is adopted
  only after the out-of-sample test of section 7 (V063) passes, together with the consistency test that the
  working curve reproduces every given point exactly (Q-A7 ruling).
- The working TBP is tabulated on a fixed percent grid (0.1 % steps) for cutting; the grid size is a named
  constant with a sensitivity test.

### 3.4 Cutting ([R05] section 3.3.4, p. 114; Flowstead `AssayRequest.Cuts`, `CutTemperatures`)

- By count N (Flowstead default 10, range 2-50): N cuts of equal TBP temperature width between the curve's start
  (above the light ends, 3.6) and its end.
- By cut temperatures: the user's list, K, rising, inside the curve.
- Each cut's fraction is the curve difference on the TBP basis; its Tb is the volume-average temperature of the
  cut, `(1/(x2 - x1)) integral T dx` on the working curve (Q-A8).
- Names: `NBP[assay]<Tb in C>*`, the Flowstead convention (`Petroleum.cs`).

### 3.5 Properties of a cut (M1-10, `fs_components::characterise`)

1. **SG**: from the SG curve if given (cut average on the volume basis); otherwise from one Watson K for the whole
   curve, `Kw = (1.8 Tb)^(1/3) / SG`, solved by Brent so that the cuts' volume-additive SG equals the bulk SG
   (Q-A9). Without bulk SG or curve: refused (the D43 fallback Kw = 12 is not used for assays).
2. **MW**: from the MW curve if given; otherwise from Tb and SG by the Riazi-Daubert API form ([R05] Eq. 2.51;
   method id `riazi-daubert-api-form-riazi-2005-eq-2.51`, Q-A10). A given bulk MW is compared and warned, never
   matched (no scaling, not even as an option).
3. **Tc, Pc, omega, Vc** (D165 since 2026-12-23: Twu 1984 and Lee-Kesler 1975 omega): the D48 defaults (Kesler-Lee Tc, Pc; Lee-Kesler omega; Riazi-Daubert 1980 Vc), or the
   methods the request names (Q-A11). One code path with `estimateHypotheticals`.
4. **Cp ideal gas**: Kesler-Lee 1976 (D56). **Parachor**: [PCS24] Eq. 10.85 (D145). Both exist.
5. **PNA split** (computed and reported; not used by Rice-Teja, Q-A16 (c)): [R05] Eqs. 3.77-3.78 (M <= 200) and 3.81-3.82 (M > 200) from SG
   and m = M (n - 1.475), with n from the refractivity parameter I of Tb and SG ([R05] Eqs. 2.36, 2.40, Table 2.5, p. 49; the
   [RD87] correlation, in hand; the Table 2.5 constants are fitted for M 70-300, so heavier cuts warn);
   xA = 1 - xP - xN, negatives clipped and renormalised as [R05] p. 125 prescribes. If the user gives viscosity and
   refractive index per cut, Eqs. 3.70-3.74 ([RD80p]) instead.
6. **Enthalpy basis** (Q-A17): hf_ig_298 = 0 and s_ig_298 = 0 by convention, source id `convention-pseudo-zero`,
   grade estimated; a reaction involving a pseudo-component is refused. A test requires a separation's energy
   balance (duty of a heater, a flash's enthalpy balance) to be identical on the formation basis and on the
   298.15 K ideal-gas basis, so the convention cannot leak.
7. **k_ij** (Q-A18): pseudo-components count as hydrocarbons in `kij.rs`: zero with hydrocarbons by default,
   Chueh-Prausnitz by option; Nishiumi 1988 with CO2, N2, H2S using a carbon number: the SCN on the compositional
   route; for assay cuts the carbon number of the n-paraffin with the same Tb, which is an extrapolation of
   Nishiumi's table: its method id says `tb-equivalent-carbon-number-extrapolated` and its grade is estimated.

### 3.6 Light ends (Flowstead `LightEnds`, `LightEndsBasis`, `LightEndsInCurve`)

- Light ends are database compounds (C1-C5, N2, CO2, H2S) given as fractions of the whole sample on their basis.
- `LightEndsInCurve = true` (the TBP was run on the whole crude): the light ends' total, converted to the TBP's
  basis, is removed from the foot of the curve; the first cut starts at the TBP temperature at that percent.
  The light ends' own boiling points are not checked against the curve beyond a warning when the foot temperature
  is below the heaviest light end's Tb.
- `false` (the curve is of the stabilised liquid): the light ends are added beside the curve's material.
- Volume to mass to mole for the light ends needs each compound's standard liquid density (60 F). The database has
  none (`std_liquid_density` is empty for these compounds). Source (Q-A12): [R05] Table 2.1, SG at 60 F (p. 38),
  entered under `data/` in M5A-2 only after D149 has merged.

### 3.7 Bulk checks reported (never silently tuned)

Recomputed bulk SG (exact by construction when 3.5 item 1 solves Kw), bulk MW (against the user's, Q-A10),
Watson K, VABP / MeABP ([R05] section 3.2.1), and the converted TBP itself (`AssayResult.Tbp`). Every mismatch
above a named threshold is a warning in `AssayResult.Warnings`.

## 4. Compositional route (M5A-3; [PCS24] section 5.1.3)

- Input: defined components to C6 (database), SCN groups C7 to C(n-1) with M and density at 15 C (measured, or
  [PCS24] Table 5.6 generalized densities only if the user asks), the plus fraction C(n)+ with M+ and rho+.
- **Split:** `C_N = A + B ln z_N` (Eq. 5.10) for N = n .. C_max (default 80, [PCS24] p. 132; up to 200 for heavy
  oils), A and B from the mass balances Eqs. 5.11, 5.12 (two equations, two unknowns; Newton on B with A
  eliminated, bracketed). SCN molar masses: [PCS24] Table 2.3 (p. 27) to C45, `M_N = 14 C_N - 4` (Eq. 5.22)
  above; this is what the book's Tables 5.8, 5.9 and 5.12 use (D152 Q-B1; Eq. 5.22 everywhere is an option). Built
  with Brent on t = 1/B (`fs_components::plus_fraction`, D152). Densities `rho_N = C + D ln C_N` (Eq. 5.20), C and D
  from Eq. 5.21 and the density of the last measured SCN (p. 134). No TBP analysis: Eq. 5.20 with the C6 density
  forced to 0.86 rho(C7+) (p. 135).
- **Properties:** [PCS24] Eqs. 5.1-5.5 with Table 5.3 for the chosen EOS (`fs_components::pedersen_c7plus`, D69
  item 4, built and tested); the C7+ Peneloux shift Eq. 5.6 / 5.9 (`VolumeShift::pedersen_c7plus`, D69 item 3).
  The Pedersen properties are EOS-specific: the request names the EOS, which must match the flowsheet's.
- **Lumping:** equal-weight groups ([PCS24] p. 138), Tc, Pc, omega by weight-mean Eqs. 5.29-5.31 (p. 141); the
  user gives the group count; no count, no lumping. An SCN joins the group in which its cumulative weight starts
  (D152 Q-B3; reproduces Tables 5.9 and 5.12). The Leibovici scheme Eqs. 5.32-5.39 (p. 142) is deferred
  (Q-A14).
- Tb (needed by the PNA report, the k_ij carbon number and any later D86 report) for each SCN: from M and SG by the Tb-from-MW solve
  of D43 choice (2), reported as estimated. Built (D152): SG = rho15 / 1000 kg/m3 (Q-B12, [PCS24] pp. 149,
  224); Tb and Vc by Twu 1984, labelled extrapolated above Tb 987.8 K (Q-B11: Kesler-Lee gives Tb above the
  Pedersen Tc at C69+ for the Table 5.11 gas); PR78 by back-solving omega (Q-B10). Pseudo-components carry hf = s0 = 0 (`convention-pseudo-zero`, Q-A17), a carbon number (the SCN, or a
  lump's rounded mole-mean; Q-B7) and hydrocarbon k_ij (Q-B6).
- Whitson's gamma model ([PCS24] Eqs. 5.23-5.28, Table 5.7, pp. 135-136; [WB00] 5.3.2): not in M5A (Q-A13).

## 5. Blending of assays and fluids

- **Compositional fluids** ([PCS24] section 5.5): mixed before lumping, SCN by SCN, Eqs. 5.41-5.43 (p. 145),
  then lumped once ("recommended", p. 145). The weaved alternative (each fluid keeps its pseudo-components, Table
  5.12) is an option.
- **Assays:** each assay is converted to TBP and taken to mass basis; the blend's mass distribution on a common
  temperature grid is the blend-fraction-weighted sum; the composite is cut once (3.4); each cut's SG is the
  volume-additive blend of the assays' SG over that temperature range (so the blend's bulk SG is exact). Weave as
  the option, as above (Q-A15).

## 6. How pseudo-components plug in

| Consumer | Needs | Today (code) | M5A supplies |
|---|---|---|---|
| Cubic EOS, flash, envelope | Tc, Pc, omega; k_ij | yes (D43); k_ij of a hypothetical is 0 "not covered" for every pair, including CO2 / N2 / H2S (`kij.rs`, `is_hydrocarbon` false for `Family::Other`) | k_ij rule of 3.5 item 7 (Q-A18) |
| Ideal-gas h, s | cp_ig, hf_ig_298, s_ig_298 | cp_ig yes (D56); hf and s0 None, so the formation basis (D10) refuses any set with a pseudo (`MissingData`) | zero convention of 3.5 item 6 (Q-A17) |
| Liquid density | COSTALD V*, omega_SRK or Rackett Z_RA | generalized V* from Tc, Pc, omega (D49) | nothing new; [PCS24] shift for the compositional route (built) |
| Vapour viscosity, conductivity (Chung) | Tc, Vc, omega; non-polar | hypotheticals treated as non-polar alkanes (`gas_viscosity.rs`) | nothing |
| Liquid viscosity (Pedersen CS default; LBC option) | Tc, Pc, MW; LBC also Vc | works; LBC needs Vc (RD80, present) | nothing; LBC on characterised fluids becomes testable (D144 deferred item) |
| Liquid conductivity (Rice-Teja default, D148) | family, omega inside the family's library | pseudo family "other": refused (`outOfRange`, D148 (iii)) | nothing (Q-A16 (c)): pseudo-components stay "other", Rice-Teja refuses them with its reason naming Chung and Pedersen CS as explicit choices; PNA is reported. Re-opened only if the owner supplies narrow-fraction conductivity data and the paraffin-family option passes on it |
| Surface tension | parachor | [PCS24] Eq. 10.85 (D145) | nothing |

## 7. Validation plan

Published data only: papers and books in the owner's folder, transcribed from page images, cited by page and
table, stored as small CSVs under `validation/fluids/` with a README (the D69 precedent for Table 5.4). No assay
library. Planned cases (numbers after V061):

| Case | What | Data | Kind |
|---|---|---|---|
| V062 | Interconversion reproduces the book's own calculated columns | [R05] Tables 3.8 (D86 to TBP, p. 105), 3.10 (SD to TBP, p. 106), 3.12 (SD to D86, p. 107), 3.13 (D1160 to TBP, p. 110); Examples 3.2-3.6 | consistency, blocking at the printed digits (0.1 C) |
| V062b | Interconversion against the measured columns of the same tables | same | accuracy, report-only (these data come from the API-TDB data bank the methods were fitted on, so they are not out-of-sample) |
| V063 | End extrapolation, out of sample; D86 method comparison | [R05] Table 3.14 (gas oil D86, 0-100 %, p. 110): fit on 3 points (sets C, D) and on 30-70 %, predict the held-out points; then leave-k-out on every other full curve of V062. Plus: Daubert 1994 against Riazi-Daubert 1986 on every D86 / TBP pair available | ends: out-of-sample, blocking, band ruled from the leave-one-out run of the other curves before this one is run (the D148 rule-first discipline); consistency: the working curve reproduces every given point exactly, blocking; method comparison: report-only (Q-A3) |
| V064 | Cutting identities | synthetic curves: fractions sum to 1, bulk SG exact, cut count and boundaries, N to infinity convergence of VABP | identity, blocking |
| V065 | Pedersen split of Table 5.4 against the book's Table 5.8 | [PCS24] Tables 5.4 (in repo), 5.8 (pp. 139-140; SRK set: C7 Tc 258.7 C = 531.85 K, the D69 check value) | consistency: z_N, M_N, rho_N, Tc, Pc, omega to the printed digits, C20 to C80 |
| V066 | Lumping of Table 5.8 to Table 5.9 | [PCS24] Table 5.9 (p. 141; iC5 Tc printed "4604", misprint for 460.4) | consistency, printed digits |
| V067 | Mixing two fluids | [PCS24] Tables 3.6, 5.11, 5.12 (pp. 144-145) | consistency |
| V068 | Characterised fluids through flash and envelope | Table 5.4 fluid (lumped and unlumped): envelope, dew point; identities (lumped vs unlumped within a ruled band; the D111-style flash round trip) | identity blocking; physics report-only |
| V069 | Published crude assays | [R05] Table 4.3 (pp. 157-159, cut yields and densities of 6 crudes): rebuild each crude's TBP from cut yields, cut, compare cut densities and whole-crude API | report-only accuracy; consistency of yields (sum) blocking |
| V070 | PNA | [R05] Examples of section 3.5.1 and the data [RD80p] prints | consistency (book's calculated values), accuracy report-only |
| V071 | A stream's distillation curves (D157) | synthetic curves, [R05] Tables 3.6, 3.8, 3.10, 3.13, 3.14, 4.3 | round trip, inversion and plateaus blocking; measured curves and withheld boundaries report-only |

Not used as data: HYSYS (test reference only, D25, D110). HYSYS_REQUESTS R17 (Q-A19): one published assay through
HYSYS's Oil Manager, run by the coordinator on the owner's local HYSYS when M5A-4 needs it; report-only; no `.hsc`
file is committed.

## 8. Contract (Flowstead `reference/flowstead/contracts/Petroleum.cs`, reused under D15)

`AssayRequest` / `AssayResult` exist in the Flowstead contract and already cover: curve kind and basis, points,
SG and MW curves, bulk SG and MW, cut count or cut temperatures, light ends with basis and `LightEndsInCurve`,
and a result of hypotheticals, composition, cuts, the TBP, bulk SG, MW, Watson K and warnings. Missing for M5A
(Q-A1 (a): added as optional fields, null meaning the engine default, D16): D1160 pressure; cracking-corrected flag; method selection (`interconversion`, `mwMethod`, ... like the
transport method-selection object of D141 Q1); bulk sulfur and viscosity; blends (a list of assays with
fractions); the compositional route (SCN input, plus fraction, EOS, C_max, lump count); per-cut PNA and property
method ids in the result. API endpoint name: `assay` (Flowstead `Results.cs` already lists it).

`PetroleumPropertiesRequest` (a stream's TBP / D86 curves from its composition) is the reverse problem: task
M5A-5 after M5A-4 (Q-A20). Built (D157): the cuts' Tb are volume means, so the integral of T over volume is known at
every cut boundary; the TBP is the rising curve that returns every Tb, database compounds are plateaus on it, and D86,
D2887 and D1160 are the section 3.2 methods inverted.

## 9. Questions and rulings (recommendation first, (a))

**Ruled 2026-12-08 by the M5 coordinator** under the owner's delegation of 2026-12-07 ("Do what is best for the
sake of perfect engine"): **(a) on every question except Q-A16, ruled (c); Q-A19 (a) with the change below.**
The coordinator's notes:
- Q-A2: the coordinator has asked the owner for API TDB 6th+ Procedures 3A1.1, 3A3.1, 3A3.2, 3A2.1, 5A1.13 and
  Maxwell-Bonnell 1957. Until they arrive, every constant from [R05] alone is graded single source and flagged.
- Q-A3: Daubert 1994 wins despite [R05] Example 3.3 because it is monotone by construction and is the current
  API method, and one example is not a test set. V063 (or an added out-of-sample case) compares both, report-only.
- Q-A7: the ends are a fit, adopted only after V063 passes out of sample, with the consistency test that the
  full curve reproduces the given points exactly.
- Q-A10: no bulk-MW matching, not even opt-in ((c) rejected).
- Q-A12: the data are entered after D149 merges.
- Q-A16: (c) for now. Pseudo-components keep the family "other" and Rice-Teja refuses them; PNA is computed and
  reported. (a) is re-opened only if the owner supplies narrow-fraction conductivity data and (a) passes on it.
- Q-A17: a test that a separation's energy balance is the same under both bases, so the zero convention cannot
  leak.
- Q-A18: the Tb-equivalent carbon number is labelled an extrapolation in its method id and grade.
- Q-A19: (a), run by the coordinator on the owner's local HYSYS (owner's approval; test reference only, D25):
  HYSYS_REQUESTS R17, when M5A-4 needs it. No `.hsc` committed.

The questions as asked:

- **Q-A1. Contract.** (a) Implement Flowstead's `AssayRequest` / `AssayResult` field for field, and add the
  missing items of section 8 as optional fields with engine defaults (null means default, D16); compositional
  input as a sibling request `characterizeFluid` sharing the result type. (b) Engine-only contract. (c) Flowstead's
  as-is, no extensions (no blends, no compositional route over the API).
- **Q-A2. Missing originals (section 1, items 1-5).** (a) Ask the owner for the API TDB 6th+ edition procedures
  3A1.1, 3A3.1, 3A3.2, 3A2.1, 5A1.13 (or the 1986 OGJ and 1994 HP papers and Maxwell-Bonnell 1957); build M5A-1 now
  from [R05] with every such constant graded single source and flagged as D48 requires, and close the flags when
  the second witness arrives. (b) Accept [R05] as sufficient (Riazi is the methods' author). (c) Block M5A-1 until
  the papers arrive.
- **Q-A3. D86 to TBP default.** (a) Daubert 1994 (Eqs. 3.20-3.22): the current API method, monotone by
  construction; Riazi-Daubert 1986 (Eq. 3.14) as an option. (b) Riazi-Daubert default (wider range, larger data
  set, AAD 2.2 C against 3.8 on [R05] Example 3.3, but point by point, not guaranteed monotone).
- **Q-A4. D2887 to TBP default.** (a) Daubert direct (Eqs. 3.23-3.25); via D86 as the option. (b) Via D86
  (Eqs. 3.18-3.19 then 3.14; AAD 4.8 C against 2.2 on [R05] Example 3.4).
- **Q-A5. D1160 and the Maxwell-Bonnell Kw correction.** (a) F from the curve's own Watson K (bulk SG known),
  iterated once as [R05] p. 107 suggests; F = 0 when no SG is known. (b) Always F = 0 (Kw = 12).
- **Q-A6. D86 thermal-cracking correction** ([TDB66] Table 3-0.2 note 2, above 475 F). (a) Not applied by
  default; an input flag says whether the lab data are corrected; the correction offered as an option once a
  second witness for it is found. (b) Applied by default above 475 F.
- **Q-A7. Curve representation and ends.** (a) Monotone cubic inside the data, Riazi Eq. 3.35 for the ends, end
  point at 100 % for a closed curve and at 99 % (the residue's last cut ending there, the remaining 1 % folded
  into the last cut) for an open-ended one; adopted after V063. (b) Eq. 3.35 for the whole curve (smooth, does not
  honour the points). (c) Linear interpolation and linear extrapolation.
- **Q-A8. Cut Tb.** (a) Volume-average temperature of the cut on the working curve. (b) Mid-percent temperature.
- **Q-A9. SG per cut without an SG curve.** (a) One Watson K solved to match bulk SG. (b) Riazi Eq. 3.35 applied
  to density ([R05] p. 110; needs density points). (c) Kw = 12 (D43 fallback).
- **Q-A10. MW per cut and bulk MW.** (a) Riazi-Daubert API form ([R05] Eq. 2.51, the engine's
  `riazi-daubert-api-form-riazi-2005-eq-2.51`, best on fractions in D48: 1.17 % against 4.08 Kesler-Lee) for assay
  cuts; the D48 default (Kesler-Lee) unchanged for single hypotheticals; a given bulk MW is compared and warned,
  not matched. (b) Kesler-Lee everywhere. (c) (a) plus an opt-in common scaling factor to match bulk MW (a fit:
  needs its own out-of-sample test).
- **Q-A11. Tc, Pc, omega, Vc of cuts.** (a) The D48 defaults, overridable per request. (b) Twu 1984 for assays.
- **Q-A12. Standard liquid densities of the light ends.** (a) [R05] Table 2.1 SG at 60 F (p. 38; methane 0.2999, ethane 0.3554 are
  the usual "liquid" conventions; in hand, cited), entered
  under `data/` in M5A-2 after D149 merges. (b) GPA 2145 (owner to supply; licence to check). (c) EOS / COSTALD at
  60 F (fails for methane and ethane, supercritical).
- **Q-A13. Plus-fraction model.** (a) Pedersen Eqs. 5.10-5.12 only (as STATUS names), C_max 80 default. (b) Add
  Whitson's gamma ([PCS24] 5.23-5.28) as an option in M5A-3.
- **Q-A14. Lumping.** (a) Pedersen equal-weight lumping (Eqs. 5.29-5.31) with the user's group count; no lumping
  when the count is not given; Leibovici deferred. (b) Default 3 groups (the [PCS24] Table 5.9 example).
- **Q-A15. Blending.** (a) Mixed (one set of pseudo-components; [PCS24] 5.41-5.43 for fluids, composite TBP on mass
  basis for assays) by default, weave as an option. (b) Weave only.
- **Q-A16. Pseudo-component family for Rice-Teja (D148 (iii)).** (a) Compute and report PNA ([R05] Eqs. 3.75-3.82);
  give each pseudo-component the paraffin family for Rice-Teja (naphthenes have no library, and petroleum cuts
  are mostly paraffinic side chains), refused above n-dodecane's omega until C13+ references exist; adopted only if
  it passes a check against published petroleum-fraction conductivities (item 8 of section 1; owner to supply),
  else (c). (b) Family = the larger of xP + xN and xA. (c) Keep "other": Rice-Teja refuses pseudo-components;
  Chung or Pedersen CS by explicit choice; PNA reported only.
- **Q-A17. Enthalpy basis.** (a) Pseudo-components get hf_ig_298 = 0 and s_ig_298 = 0 by convention (source id
  `convention-pseudo-zero`, grade estimated), so streams with them work on the formation basis for separations; a
  reaction involving a pseudo-component is refused. (b) Estimate hf from a correlation (source needed). (c) Keep
  the refusal; users switch to the 298.15 K ideal-gas basis.
- **Q-A18. k_ij of pseudo-components.** (a) Treat pseudo-components as hydrocarbons in `kij.rs` (zero with
  hydrocarbons by default, Chueh-Prausnitz by option, both from Vc; Nishiumi 1988 with CO2 / N2 / H2S needs a
  carbon number: use the SCN of the compositional route, and Tb-equivalent n-paraffin carbon number for assay
  cuts). (b) [PCS24] Table 4.2 C7+ values for CO2 / N2 / H2S (to transcribe). (c) Zero for every pair (today).
- **Q-A19. HYSYS check.** (a) One HYSYS_REQUESTS entry: the owner runs one published assay ([R05] Table 3.14 gas
  oil, or a Table 4.3 crude) through HYSYS's Oil Manager; report-only, never a data source. (b) None.
- **Q-A20. Stream distillation curves (`PetroleumPropertiesRequest`).** (a) A separate later task M5A-5 (TBP of a
  stream from its components, D86 by the reverse of Q-A3's method), after M5A-4. (b) Fold into M5A-1. (c) Defer
  to M7.
- **Q-A21. Sulfur and viscosity inputs.** (a) Accepted, echoed, and used only for report-only checks (bulk
  viscosity against the engine's Pedersen CS at the stated temperature); no sulfur species, no tuning. (b) Also
  distribute sulfur over the cuts ([R05] 3.5.2.2, 4.8.2) as a reported cut property.

## 10. Tasks (STATUS Milestone 5A, refined)

| Task | Tag | What | Done when |
|---|---|---|---|
| M5A-1 | [Opus] | Input normalisation; D86 / D2887 / D1160 to TBP (3.2); working curve and ends (3.3); transcriptions of Tables 3.2-3.11 from page images to `data/petroleum/*.csv` with page cites | V062 blocking passes; V063 band ruled before its run, then passes |
| M5A-2 | [Opus] | Cutting, property assignment, PNA, light ends (with the Q-A12 data), bulk checks, k_ij and enthalpy-basis rules (Q-A17, Q-A18), the `assay` API | V064 passes; V069 reported |
| M5A-2b | [Sonnet] (mechanical) | Contract fields and the API wiring of Q-A1 once M5A-2's types exist | API tests, null = default test (D16) |
| M5A-3 | [Opus] | Pedersen split, lumping, mixing; wiring of `pedersen_c7plus` and the C7+ shift; `characterizeFluid` | V065-V067 pass |
| M5A-4 | [Opus] | Characterised fluids through flash, envelope and transport; assay blending; R17 (HYSYS, report-only) | V068, V070; transport refusals counted (Rice-Teja refuses pseudo-components, Q-A16 (c)) |
| M5A-5 | [Opus] | Stream TBP / D86 curves (`PetroleumPropertiesRequest`, Q-A20) | designed, ruled and built in D157 |

Sequence: M5A-1, M5A-2 (with 2b), M5A-3, M5A-4 (one task per session, D110; M5A-3 does not depend on M5A-1 and
could run beside it if the coordinator wants).
