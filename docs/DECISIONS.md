# Flowstead Engine: decisions

One entry per decision: what, why, and how it is checked. Newest at the bottom. A decision is changed by adding a
new entry that names the one it replaces, never by editing history.

## D1. Clean room

**Decision.** The engine is written only from published science (textbooks, papers, standards). No code from DWSIM
or any GPL / LGPL project is read, copied or translated. DWSIM and HYSYS numbers are used only as outputs to
compare against.
**Why.** The engine is proprietary; copyleft code or a derivative of it would put that at risk.
**Check.** Every source file's equations cite THERMO-DESIGN or a paper. From `HazemMancy/Flowstead` only the files
listed in DATA_SOURCES 5.7 are opened (the contract types, schema, OpenAPI file, fixtures, unit vectors, benchmark
inputs and recorded results). Not opened: `engine/patches`, `engine/src/Flowstead.Engine.Worker`, the compound
catalogue as a data source. Tables in the contract that mirror DWSIM's (pipe-fitting coefficients, Joback group
numbering) are not copied; the engine sources its own from the literature.
**Record for this session (2026-11-11).** Read: the contract `Model.cs`, `Results.cs`, the first 60 lines of
`ThermoTools.cs`; `benchmarks/README.md`, benchmark inputs 01, 03, 04, 05 and their `expected.json`; file listings;
the first three entries of `shared/compounds/catalogue.json` (to learn its shape; not used as data);
`shared/units/test-vectors.json` header; `ENGINE_VERSION.md` header. No DWSIM source was opened.

## D2. Rust workspace of small crates with one-way dependencies

**Decision.** The layout of ARCHITECTURE section 2: `numerics -> units -> components -> thermo -> flash ->
transport -> unitops -> solver -> api -> {service, wasm, validation}`.
**Why.** Each layer is testable alone; the thermodynamic core has no knowledge of JSON, HTTP or flowsheets; wasm
excludes only the service.
**Check.** `cargo tree` shows no upward dependency; CI builds every crate for wasm32 except `service`.

## D3. Bit-identical results across platforms

**Decision.** All transcendental functions go through the pure-Rust `libm` crate; standard-library float methods
that call the platform C library are banned by lint; no FMA, no fast-math, no hash-map iteration, no threads
inside a calculation (ARCHITECTURE section 8).
**Why.** Owner's rule: same input, same numbers, native and WebAssembly. Platform maths libraries differ in the
last bit, and an iterative flash can amplify that into a different iteration count.
**Check.** Determinism hash equal on Linux x86-64, Linux aarch64, macOS, Windows and wasm32 in CI.
**Cost.** `libm` is slower than the platform library for some functions; measured in M2-6 and accepted unless it
breaks the milestone 7 target.

## D4. No panics across the API; typed errors; `Prop` for values that do not apply

**Decision.** Library crates never panic on any input; every failure is a typed error with a plain-language
reason; a property that does not apply or could not be calculated is `Prop::NotApplicable` / `NotCalculated`
with the reason, never a number (ARCHITECTURE section 7).
**Why.** Owner's rules: never show a number the engine did not calculate; no panics across the boundary.
**Check.** Lints deny `unwrap`, `expect`, `panic`; property tests with adversarial input; `catch_unwind` at the
native boundary as a last line.

## D5. Own linear algebra and root finders

**Decision.** `fs-numerics` implements LU, Cholesky, modified Cholesky, Brent and safeguarded Newton. No external
linear-algebra crate.
**Why.** Systems are small (components + 2); results must be bit-identical on every target; fewer dependencies to
audit for licence and determinism.
**Check.** Unit tests against known solutions; residual checks.

## D6. Two-tier validation: "exact" against an independent calculation, "accuracy" against the real fluid

**Decision.** Every thermodynamic value is checked twice where possible: against an independent evaluation of the
same model (tight tolerance) and against reference-quality data (tolerance = the model's known deviation, stated).
Black-box simulator values are a third, separate tier (VALIDATION section 1).
**Why.** A single comparison against NIST with a loose tolerance cannot tell a coding error of 1 % from the
model's own 2 % deviation.
**Check.** Every check in a case file carries `tier`, `source`, `tolReason`; the loader rejects a case without
them.

## D7. Exact Omega constants for the cubic equations

**Decision.** `Omega_a`, `Omega_b` to full double precision (THERMO-DESIGN 1.1), not the rounded textbook values.
**Why.** They are the exact solution of the critical-point conditions, so the EOS reproduces `Tc`, `Pc` exactly.
The difference from the rounded values is below 1e-5 relative.
**Check.** Pure-fluid critical point test: at `Tc`, `Pc` the cubic has a triple root at `Zc` (0.3074 for PR,
1/3 for SRK) to 1e-6.
**Note.** If the owner wants results to match HYSYS to more digits than this difference, this decision is the
first place to look; HYSYS's choice is not known to us.

## D8. Defaults follow HYSYS's Peng-Robinson: no volume shift, COSTALD liquid density

**Decision.** Volume translation is available but off by default; liquid density defaults to COSTALD
(THERMO-DESIGN 4.3, 4.4).
**Why.** Owner's goal is to match HYSYS; HYSYS's PR uses the untranslated EOS for equilibrium and COSTALD for
liquid density.
**Check.** V021 liquid density; owner's HYSYS densities when supplied.
**Open.** What `null` means in the wire contract (ARCHITECTURE Q2).

## D9. COSTALD is not extrapolated beyond its range

**Decision.** For reduced temperature of the mixture above 0.95 the liquid volume comes from the EOS; linear blend
between 0.90 and 0.95.
**Why.** The correlation diverges near the critical point; a silent wrong density is worse than a slightly less
accurate one. The blend avoids a discontinuity that would upset recycle convergence.
**Check.** Density continuous in T across the blend (property test); a note is emitted when the fallback is used.
**Revisit** when validated against data near the critical point.

## D10. Enthalpy and entropy basis: heat of formation and absolute entropy

**Decision.** Default basis: ideal-gas enthalpy of formation at 298.15 K plus the Cp integral plus the residual;
absolute entropy likewise (THERMO-DESIGN 6.2). The 298.15 K ideal-gas reference without formation terms stays
available for comparison with the old engine's recorded values.
**Why.** Owner's rule: absolute values match HYSYS; reactors need formation enthalpies anyway.
**Check.** V006 (a) identity; V006 (b) HYSYS numbers from the owner (also settles 1 bar against 1 atm, Q3).

## D11. Which solution a vapour-fraction specification returns

**Decision.** THERMO-DESIGN 8.4: at fixed pressure the higher-temperature dew point (lower for bubble-type
specifications); at fixed temperature the lower-pressure dew point and the higher-pressure bubble point; other
solutions are returned alongside with a note.
**Why.** In the retrograde region two solutions exist; picking one silently hides the other from the user.
**Check.** Retrograde test fluid in M3-4 returns both; owner to confirm the choice matches what HYSYS shows.

## D12. Bubble and dew points are never used as bulk properties

**Decision.** Latent heats, relieving conditions and "first liquid / first vapour" compositions are taken over
finite vaporisation steps, never at vapour fraction exactly 0 or 1 (THERMO-DESIGN 8.4).
**Why.** Owner's rule, quantified in VALIDATION V029: 1 ppm of n-decane moves the dew point of a lean gas by 16 K
while the liquid formed is 2e-6 of the stream.
**Check.** V029; unit-operation tests in milestones 6 and 8.

## D13. Reference values from CoolProp while the NIST WebBook is unreachable

**Decision.** "Accuracy" references in VALIDATION are generated with CoolProp 8.0.0 (MIT), which implements the
same published reference equations as the NIST WebBook; a sample is re-checked against the WebBook (task M1-9).
**Why.** `webbook.nist.gov` was blocked from the session environment; values typed from memory are not acceptable.
**Check.** M1-9 comparison table.

## D14. The reference script is committed

**Decision.** `validation/reference/cubic_reference.py` (plain Python, not part of the engine) is kept in the
repository as the provenance of the "exact" values.
**Why.** A reference value must be reproducible by anyone; the script is the hand calculation written down.
**Check.** Its PR results agree with CoolProp's PR backend to 12 digits (methane 300 K 5 MPa; CO2 320 K 10 MPa:
Z, residual enthalpy, fugacity coefficient, residual Cp and Cv).

## D15. Reuse of the Flowstead contract, unit vectors, benchmarks and UI (owner, 2026-11-13)

**Decision.** The owner states he is the sole author and sole contributor of everything in `HazemMancy/Flowstead`
apart from DWSIM itself and its patches, and permits reuse of the contract, the unit vectors, the benchmarks and the
UI under this repository's proprietary licence. They are copied directly into `reference/flowstead/` with the
proprietary header in place of the GPL one. Closes ARCHITECTURE Q1.
**Check.** `reference/flowstead/README.md` records the source commit and what was and was not copied. Nothing of
DWSIM's is copied (no `.dwxmz`, no compound catalogue, no patches); the numeric pipe-fitting table that mirrors
DWSIM's is removed from the copied contract file.

## D16. Null options mean this engine's defaults; HYSYS is the benchmark (owner, 2026-11-13)

**Decision.** In the wire contract a null `volumeShift`, `liquidDensity` or `enthalpyBasis` means this engine's
default: no volume shift, COSTALD liquid density, formation enthalpy basis. The benchmark simulator is HYSYS, not
DWSIM. When moving a saved flowsheet to this engine changes its numbers, the release notes say so. Closes Q2.
**Check.** A test solves one flowsheet with nulls and with the explicit default values and requires identical
output. `docs/RELEASE_NOTES.md` (created with the first release) has a section "Numbers that change against the
previous engine".

## D17. DWSIM may be consulted for behaviour, never for code (owner, 2026-11-13; amends D1)

**Decision.** DWSIM, being open source, may be consulted to understand behaviour: which methods exist, what they
take in and give back, how results compare. Its code is never copied or translated. Every algorithm is written
from the published paper or textbook it rests on.
**Check.** Each session that consults DWSIM records in this file what was looked at and why. Every implemented
method cites its paper in THERMO-DESIGN. None was consulted on 2026-11-13.

## D18. HYSYS values from the owner are permanent tests

**Decision.** Every HYSYS value the owner sends is recorded in VALIDATION section 8 with its date and case and
becomes a blocking check. Default tolerance: one unit in the last digit HYSYS displayed. Requests go through the
single list `docs/HYSYS_REQUESTS.md`.
**Why.** HYSYS is the benchmark (D16); a number displayed with 4 figures cannot be tested tighter than its display.
**Check.** The validation loader refuses a check with source "HYSYS" that has no date and case reference.

## D19. No import or export of other simulators' files in the core (owner, 2026-11-13)

**Decision.** DWSIM import and export are dropped from the engine. Later, converters for HYSYS, PRO/II, UniSim and
DWSIM files will be a separate module (`fs-interop`, not started) that depends on `fs-api` types only. The crates
from `numerics` to `solver` never contain a vendor's object model, names or file format. Closes Q4.
**Check.** `exportDwsim` and `importDwsim` return `EngineError { code: "unsupported" }`. Dependency rule in CI:
no crate below `api` depends on `fs-interop`.

## D20. Every absent property has a reason (owner, 2026-11-13)

**Decision.** `ObjectResult` and `PhaseResult` gain an optional `reasons` map: property key -> `{ code, text }`,
for example `"compressibilityFactor": { "code": "zVapourOnly", "text": "Z is reported for a vapour phase only" }`.
Omitted when empty. A property the engine knows for that object or phase is either a number in `properties` or has
an entry in `reasons`, never neither and never both. Closes Q5.
**Check.** A test walks every solved object and phase of every validation case and benchmark and asserts, for the
full property-key list of that object type or phase, exactly one of the two. Reason codes are a closed enum in
`fs-api`; the test also asserts each code has a text.

## D21. No paid standards; free routes; owner-supplied HYSYS reference values (owner, 2026-11-13)

**Decision.** No value from a paid standard enters the repository (GPA 2145 and the like). When something seems
to need one, propose a free route (a published paper, NIST, IAPWS, or a value the owner reads from HYSYS) and ask
the owner before stopping. Standard liquid densities: for compounds that are not liquid at 15 C the owner supplies
HYSYS's "Ideal Liq Density" (recorded in DATA_SOURCES as owner-supplied HYSYS reference values, used as test
references); for every other compound the density at 15 C / 60 F is computed with a published correlation
(COSTALD or Rackett) with its source. Closes Q6. Replaces the GPA 2145 recommendation of DATA_SOURCES 5.3.
**Check.** `data/SOURCES.toml` has no source of kind "standard" with a paid licence; the build rejects one.
Case V031.

## D22. Enthalpy basis confirmed against HYSYS; water needs its own alpha function

**Decision.** The enthalpy basis of D10 stands: the owner's HYSYS values are reproduced by "ideal-gas heat of
formation at 25 C + Cp integral + Peng-Robinson departure" (VALIDATION 8.3). For water the standard Soave alpha
function misses HYSYS's liquid enthalpy by 1340 J/mol; the water-specific alpha function of Peng and Robinson
(1980) matches it inside the display precision. The engine's Peng-Robinson therefore uses that function for water
(THERMO-DESIGN 1.2), subject to confirmation by HYSYS_REQUESTS R5 and to checking the constants against the paper.
**Why.** HYSYS parity, and it is also the physically better choice: it brings the Peng-Robinson vapour pressure of
water at 25 C from -15 % to -1.6 % of IAPWS-95.
**Check.** V006 (b) water enthalpy; R5 saturation points when received.

## D23. Entropy datum: open, to be derived from data

**Finding.** HYSYS's entropy is not third-law absolute entropy (VALIDATION 8.3): the implied ideal-gas entropies at
25 C and 101.3 kPa are 183.5 (methane), about 195 (ethane), about 162 (propane) and about 174 (water) J/(mol K).
**Decision for now.** The engine carries the entropy datum as data, one value per compound
(`s_ig(298.15 K, P_datum)`), behind an `EntropyDatum` setting with two members: `ThirdLaw` (absolute entropies
from the literature) and `HysysCompatible`. Nothing else in the thermodynamics depends on the choice: entropy
differences, isentropic paths and flashes are identical under both. Chemical equilibrium (Gibbs and equilibrium
reactors) always uses Gibbs energies of formation, never the reported entropy, so it is correct under both.
**Open, for the owner after batch 1 of HYSYS_REQUESTS:** which member is the default, and where the
`HysysCompatible` values come from. If hypothesis H1 holds and HYSYS's polynomials are the published ones of
Passut and Danner (1972), the datum can be taken from that paper. If not, the route would be one owner-supplied
HYSYS value per compound.
**Check.** V006 (b) and V024 entropies.

## D24. Heats of formation for HYSYS parity: question for the owner

**Finding.** HYSYS's methane heat of formation is -74 900 J/mol to within 5 J/mol. Modern values differ
(NIST-JANAF -74 870; later evaluations near -74 500 to -74 600). Matching HYSYS's absolute enthalpies to 4 figures
needs the same value HYSYS uses. The implied values agree with those remembered from Reid, Prausnitz and Poling,
The Properties of Gases and Liquids, 4th ed. (1987), Appendix A, which draws on the Thermodynamics Research Center
tables.
**Proposed.** Use that appendix as the source of ideal-gas heats of formation where it reproduces HYSYS (a
purchased textbook, not a paid standard; individual values cited), each value checked against the owner's HYSYS
readout (HYSYS_REQUESTS R1). Needs the owner's yes (DATA_SOURCES 5.5 had this class of source on hold).
**Check.** V006 (b), V024 enthalpies.

## D25. How HYSYS batches are stored and used (owner, 2026-11-13; refines D21)

**Decision.** Each batch the owner sends is committed unchanged under `validation/hysys/<date>-<batch>/raw/`, with
SHA-256 checksums in that folder's README. `validation/reference/hysys_normalise.py` turns it into one long table,
`points.csv`, in which every value keeps its file and row. VALIDATION section 8 is generated from that table, so no
HYSYS value is retyped by hand. HYSYS values are test references and test inputs only: no value from a batch is
an engine constant. This includes the light-component ideal liquid densities of R6, which D21 had allowed as
shipped conventions; their engine source is now an open question (ARCHITECTURE Q9).
**Why.** Owner's instruction with batch 1; a value that can be traced to the owner's file cannot be mistyped.
**Check.** The validation loader rejects a HYSYS check whose value is not found in some batch's `points.csv`.
`data/` has no source id of the form `owner-hysys-*`.

**Record for 2026-11-13 (batch 1).** Data checks only, no thermodynamic model: 97 duplicated values agree between
the filled sheet and the sweeps; 5 C grids complete; ideal-gas pressure term confirmed; water saturation pressure
identical from the two sweeps (3.1e-7); enthalpy closure (polynomial x MW + offset = heat of formation) confirmed
for all six compounds; standard ideal liquid volume flows of V024 reproduced with HYSYS's densities (9042.30,
8415.53, 626.91 bbl/d). Interpretation (entropy datum, water alpha, comparison of constants with literature) is
task H-1, tagged [Fable], and was not done in this session.

## D26. Ideal liquid density of light compounds (owner, 2026-11-13; answers ARCHITECTURE Q9)

**Decision, split at 60 F (15.56 C, 288.7056 K):**
- Ethane, acetylene, CO2, H2S, N2O (critical temperature above 60 F): computed. Saturated liquid density at 60 F
  by COSTALD (THERMO-DESIGN 4.4) from the engine's own constants. VALIDATION V037 reports the difference from
  HYSYS's R6 values.
- Methane, ethylene, nitrogen, oxygen, argon, hydrogen, helium, carbon monoxide (supercritical at 60 F; no liquid
  exists): HYSYS V15's R6 values, as an explicit owner-approved exception to D25, recorded in DATA_SOURCES
  section 7 with source id `owner-hysys-v15-batch1`.
**Why the exception was triggered (the owner's conditions).** (1) Open-licence search, 2026-11-13: two web searches
for apparent / conventional ideal liquid densities at 60 F, the MIT-licensed `chemicals` 1.5.2 data files, and
CoolProp 8.0.0. Nothing usable: the only tabulations found are in GPA / GPSA material, which says the 60 F value of
methane is a convention, not a physical property. (2) Stated rule: saturated liquid density at the normal boiling
point (CoolProp reference equations) gives nitrogen -0.04 %, oxygen +0.31 %, helium +0.49 %, carbon monoxide
-0.77 %, hydrogen +1.42 %, argon +1.84 %, methane +41.1 %, ethylene +48.1 % against HYSYS. The triple point is
worse. Neither reproduces HYSYS's displayed values. The NBP rule stays as a documented cross-check for the six
permanent gases (`validation/reference/ideal_liquid_density_rules.py`).
**Note for the five computed compounds.** Against the real saturated liquid at 60 F, HYSYS's ethane (+0.07 %) and
N2O (+0.01 %) agree, CO2 (-1.09 %) and H2S (+1.23 %) do not. COSTALD itself carries an error of a few tenths of a
percent, so V037's tolerance for CO2 and H2S is set when the first engine numbers exist; the gap is reported, not
tuned away.
**Check.** V037; the build lists every value with source `owner-hysys-v15-batch1`, and only these eight compounds'
ideal liquid densities may use it.

## D27. Heats of formation for HYSYS parity (owner, 2026-11-13; answers ARCHITECTURE Q8, replaces the proposal in D24)

**Decision.** The ideal-gas heats of formation at 25 C that HYSYS shows are used as an owner-approved exception to
D25, source id `owner-hysys-v15-batch1`, cited as "HYSYS V15 readout, batch 1", for the six compounds read so far
(methane -74 900.000, ethane -84 738.000, propane -103 890.00, water -241 814.00, nitrogen 0, CO2 -393 790.00
kJ/kgmole). Reid, Prausnitz and Poling (1987) is not cited as the source until each value has been checked against
an actual copy of the book (task H-4). The literature values (CODATA, Active Thermochemical Tables) are kept beside
them in `data/` under `EnthalpyBasis` options, so a user can choose current values and see the difference.
**Why.** The owner's HYSYS enthalpies are reproduced only with HYSYS's own heats of formation (VALIDATION 8.3, 8.4
check 5); they look like an older compilation but the compilation is not verified.
**Check.** V006 (b), V024 and V033 enthalpies. More compounds need a HYSYS readout of this field (HYSYS_REQUESTS
batch 2).

## D28. HYSYS's entropy datum and gas constant, from batch 1 (task H-1, 2026-11-13; completes the finding of D23)

**Finding.** HYSYS's ideal-gas entropy is `M [b ln T + 2cT + (3/2)dT^2 + (4/3)eT^3 + (5/4)fT^4 + g] - R ln(P/1 kPa)`
with its own enthalpy-polynomial coefficients and g = 1 kJ/(kg K): established on 361 states of six compounds to
6 figures (VALIDATION 8.5). Hypothesis H1 (1 psia) is withdrawn. HYSYS's gas constant is 8.31432 J/(mol K).
**Decision.** `EntropyDatum::HysysCompatible` is defined as: `s_ig,i(298.15 K, 1 kPa)` per compound, reference
pressure 1 kPa, temperature dependence from the engine's Cp. The engine keeps R = 8.314462618 (CODATA 2018); HYSYS
cases carry a tolerance term for the 1.7e-5 difference. R is not made configurable.
**Why.** A second gas constant would be a second source of truth in every equation for a difference no user can
see at HYSYS's display precision.
**Open.** Default datum and the source of the per-compound numbers: ARCHITECTURE Q7.
**Check.** V034, V035; V006 (b) and V024 entropies (reference calculation: inside tolerance).

## D29. Water alpha function: confirmed and corrected (task H-1, 2026-11-13; amends D22)

**Finding.** HYSYS's Peng-Robinson uses `sqrt(alpha) = 1.0085677 + 0.82154 (1 - sqrt(Tr))` for water below
Tr = 0.85 (to 1e-6 on 51 points) and `1 + 0.87865 (1 - sqrt(Tr))` above, with a 0.76 % step in `a` at the switch.
The first design had the switch at sqrt(Tr) = 0.85; that was wrong.
**Decision.** THERMO-DESIGN 1.2 rewritten: switch on Tr; `WaterAlpha { a, b, tr_switch, m_hi }`; the
discontinuity is kept (HYSYS parity) and the flash algorithms must handle it explicitly (three rules in 1.2).
Above the switch the default is the general m(omega) until the owner answers Q11.
**Why keep a discontinuity.** Smoothing it would move saturated water properties away from HYSYS over a range of
temperatures; the owner's benchmark is HYSYS. The cost is contained in three stated rules and tested.
**Check.** V036 (both sides of the switch); a PH-flash test whose target enthalpy lies inside the jump.

## D30. Result of task H-1: the design reproduces HYSYS

**Finding.** With HYSYS's own constants and k_ij as inputs, the reference calculation written from THERMO-DESIGN
reproduces every HYSYS value received so far inside its tolerance: V006 (b), all of V024 (phase split,
compositions, densities, enthalpies, entropies, heat capacities, COSTALD liquid density), the 361 ideal-gas
states, the methane pressure series and both water saturation sweeps (VALIDATION 8.5).
**Consequence.** No change to the equations of THERMO-DESIGN sections 1 to 4 and 6 other than D28 and D29.
The exact Omega constants (D7) and the PR76 m(omega) are consistent with HYSYS at this precision. What separates
the engine's default results from HYSYS's is data, not method: critical constants (Q10), heats of formation (D27),
the entropy datum (Q7), k_ij.
**Check.** `validation/reference/hysys_batch1_analysis.py`; output stored with the batch.

## D31. Entropy datum, critical constants, water above Tr = 0.85 (owner, 2026-11-13; answers Q7, Q10, Q11)

**Q7, entropy datum: option (a).** Default `EntropyDatum::HysysCompatible`. The per-compound values
`s_ig,i(298.15 K, 1 kPa)` ship as a third owner-approved exception, source `owner-hysys-v15-batch1` for the six
compounds of batch 1 (THERMO-DESIGN 6.2) and the batch-2 readout (HYSYS_REQUESTS R8) for the rest. `ThirdLaw`
stays selectable with literature values. A compound without a HYSYS datum falls back to `ThirdLaw` for that
flowsheet with a warning naming it (never a silent zero).
**Q10, critical constants: option (a).** Current literature constants ship (DATA_SOURCES section 3). V024 run 2
(engine database) tolerances: 0.0005 absolute on phase fractions, 0.001 absolute on mole fractions, 0.5 % on
densities; run 1 (HYSYS constants as inputs) keeps the display-precision tolerance.
**Q11, water above Tr = 0.85: the first option, the recommended one** (owner's "(a)"; the question was not
lettered, so this reading is stated here). The default above the switch is the general m(omega); HYSYS's
m = 0.87865 is passed as a case input only in HYSYS-comparison cases (V036).
**Check.** V024 run 2, V034, V036; DATA_SOURCES 7.1 lists the entropy datum exception.

## D32. fs-numerics implementation choices (task M1-2, 2026-11-13)

**libm.** `libm` 0.2.16 (MIT licence, rust-lang/compiler-builtins), exact version, default features off so every
target uses the software implementations. Bit patterns of six results are pinned in a test; the same test passes
on native x86-64 and on wasm32 (under Node), and the values equal those of the platform C library for these
inputs.
**Modified Cholesky.** Implemented as Cholesky with an added multiple of the identity (Nocedal and Wright,
Numerical Optimization, 2nd ed., Algorithm 3.3), not the Gill-Murray factorisation ARCHITECTURE 4.1 named. Why:
the trust-region steps of THERMO-DESIGN 7.3 and 8.2 solve `(H + lambda I) d = -g` anyway, so a uniform shift is
what they need; it is simpler and its result (the shift) is deterministic. Revisit if a flash Hessian shows slow
convergence that a per-element modification would fix.
**Cubic roots.** THERMO-DESIGN 1.5 plus one addition: when the closed form finds one real root, the quadratic left
after dividing it out is examined, and a discriminant within rounding of zero is taken as a double root. Found by
the test cubic with roots (0.2, 0.2, 0.9): rounding made the cubic's discriminant +1.6e-19, and the double root
was lost. This is the near-spinodal case of an equation of state.
**Root finders.** Brent from Brent (1973) chapter 4; Newton kept inside a bracket. Both report the best point and
never return it as an answer when the iteration limit is hit.
**Check.** 23 unit tests, native and wasm32.

## D33. fs-units is the app's unit table (task M1-3, 2026-11-13)

**Decision.** `fs-units` carries the unit table of the Flowstead app (`android/core/.../units/Units.kt`,
`StandardConditions.kt`, `Quantity.kt`, the owner's code, D15), same ids, factors, offsets and order, so a value
converts identically in the app and in the engine. Two units are added: "J/kg.K" (MassEntropy) and "cp:J/kg.K"
(MassHeatCapacity). The app's `Quantity` names them as the SI units, but `Units.kt` does not define them, so in the
app `Units.si(Quantity.MassEntropy)` and `Units.si(Quantity.MassHeatCapacity)` would throw; reported to the owner.
Display decimals stay in the app (the engine formats nothing). Standard volumes use the ideal-gas molar volume with
R = 8.314462618, as the app does.
**Dependencies added.** `serde` 1.0.229 (1.0.230 since 2026-12-23: 1.0.229 was yanked) and `serde_json` 1.0.154 (both MIT OR Apache-2.0), exact versions; in
`fs-units` only as dev-dependencies, to read the shared vector file.
**Check.** VALIDATION V001: all 85 vectors of `reference/flowstead/shared/units/test-vectors.json`, both
directions, at the file's 1e-9 relative tolerance, native and wasm32. Every quantity has its SI unit; ids unique;
every unit round-trips.

## D34. Compound data files and the build check (task M1-4, 2026-11-13)

**Decision.** One TOML file per compound in `data/compounds/`, every property a table `{ value, unit, source,
note }`; sources in `data/SOURCES.toml` with `licence_class` A, B (needs `owner_approved`) or owner-exception.
`crates/components/build.rs` parses both (unknown fields refused), and the build fails, listing every problem, when:
a value has no source or cites one not registered; a source is class C or D, or of kind "standard"; the owner's
HYSYS readout is used outside the (property, compound) list of D26, D27, D31, which lives in code
(`OWNER_EXCEPTIONS` in `build/datafile.rs`) so that adding to it is a reviewed change; a unit is not one accepted
for the property; a value is unphysical (non-positive critical constants, omega outside -1 to 2, boiling or
triple point above Tc, molar mass outside 0.001 to 2 kg/mol); names, aliases or CAS numbers collide. Files are read
in sorted order, so the generated table is the same on every machine.
**Seed data.** Methane and water only (critical constants from Setzmann-Wagner 1991 and IAPWS-95, digits as
CoolProp 8.0.0 gives them; heats of formation, entropy datum and methane's ideal liquid density from the owner
exception). The other 60 compounds are task M1-5.
**Deferred.** `KijTable` moves to M1-5 with the k_ij data; hypotheticals in `ComponentSet` to M1-10; evaluation of
`CpIdealGas` to M1-6.
**Dependency.** `toml` 1.2.1 (MIT OR Apache-2.0), build- and dev-dependency only.
**Check.** 9 fixture tests (`crates/components/tests/datafile.rs`), each bad fixture refused with the right
message; the real `data/` passes; a deliberately broken `data/compounds/water.toml` failed `cargo build`
(checked by hand, 2026-11-13).

## D35. Component data table from open sources by script (owner, 2026-11-13)

**Decision.** `data/components.csv` is produced by `data/tools/build_components.py` from, in priority order, NASA
Glenn (`thermo.inp`, ideal gas and heats of formation), IAPWS-95 (water), CoolProp (its fluids) and Wikidata (the
rest); NIST only for cited spot checks. Every value carries its source and licence; nothing is typed by hand;
reruns record the source versions (`data/components.sources.json`). The check report
`data/components_check.md` lists every value outside tolerance against the HYSYS batch-1 readout and the NIST
spot values.
**First run (2026-11-13).** 18 components; 469 comparisons with HYSYS and 22 with NIST; 42 values outside
tolerance; 6 empty cells (CO2 has no normal boiling point; acetylene's Tc, Pc, Vc, omega and Tb wait for Wikidata,
which this environment cannot reach). The gas constant behind the NASA coefficients, derived from the file, is
8.314510 J/(mol K).
**Findings.** (1) HYSYS's ideal-gas heat capacities differ from NASA's (JANAF/Gurvich-based) by up to 3 %: CO2
+3.1 % at 25 C, nitrogen +2.1 % at 260 C, propane +1.7 % at 25 C (HYSYS higher), from its 1 kPa sweeps. (2) The
known older HYSYS constants show up as expected (methane Pc +0.9 %, CO2 omega 0.239 against 0.224, H2 and He
modified by HYSYS). (3) NASA's heats of formation follow Gurvich/TRC (methane -74.60 kJ/mol) and differ from
both HYSYS (-74.90) and JANAF (-74.87).
**Relation to `data/compounds/*.toml`.** The CSV is the gathered evidence; the engine's compound files are
generated from it in task M1-5, keeping the owner exceptions of D26, D27 and D31 where HYSYS parity needs them.
**Check.** The report itself; the NASA reader's self-check (H at 298.15 K equals the header heat of formation).

## D36. The first database: 44 compounds generated from the open-source table (task M1-5, 2026-11-13)

**Decision.** `data/compounds/*.toml` and `data/SOURCES.toml` are generated by `data/tools/generate_compounds.py`
from `data/components.csv` (D35) plus the owner exceptions (D26, D27, D31) read from the batch-1 files; the build
check (D34) then accepts or refuses them. A compound enters the database only with all four required constants
(molar mass, Tc, Pc, acentric factor).
**Schema changes.** (1) `hf_ig_298` now holds the literature heat of formation (NASA Glenn) and a new field
`hf_ig_298_hysys` holds HYSYS's (owner exception), as D27 asked ("kept beside them"); the build's exception list
moved to the new field. (2) Two ideal-gas Cp forms: `nasa9` (NASA 9-coefficient ranges with the gas constant they
were made with, 8.31451) and `sum` (cp/R = c0 + sum c T^e + Planck-Einstein terms), the form every CoolProp
ideal-gas part converts to; each conversion is checked against CoolProp's own cp0 at 12 temperatures (worst
agreement 7e-16). Evaluation of both arrives with M1-6.
**Result.** 44 of 62 compounds; 18 not in the database (n-C13, n-C14, n-C16, n-C20, 1,3-butadiene, acetylene,
methylcyclopentane, methylcyclohexane, MEG, DEG, TEG, MEA, DEA, MDEA, methyl and ethyl mercaptan, carbon
disulfide, sulfolane): neither NASA nor CoolProp has their critical constants and acentric factor, and Wikidata is
not reachable from this environment. The HYSYS entropy datum the generator computes from the readout equals the
values of VALIDATION 8.5 (methane 221.91680, ...).
**Open, for the owner (ARCHITECTURE Q12).** How to fill the 18 gaps.
**Check.** `docs/DATA_COVERAGE.md`; the build check; `fs-components` tests.

## D37. How compound data is verified: automatic cross-checks, grades, and a small HYSYS panel (owner, 2026-11-13)

**Decision.** The owner does not verify compounds one by one in HYSYS. Instead:
1. **Cross-source agreement, automatic.** For every compound and property the data script compares every
   independent open source that has the value (NASA Glenn, CoolProp's reference equations, Wikidata, NIST spot
   values) and lists only the disagreements, which are resolved from the primary literature.
2. **Physics consistency checks, automatic:** H(298.15 K) from the Cp coefficients equals the heat of formation;
   the normal boiling point agrees with the vapour-pressure curve and the critical point; the acentric factor
   agrees with the Lee-Kesler estimate from Tb, Tc and Pc; Zc = Pc Vc / (R Tc) lies in the family's range; Cp
   rises smoothly with T. A wrong digit or unit fails them whatever the source.
3. **Grades, shown to the user:** *verified* (two independent sources agree and the physics checks pass), *single
   source* (checks passed), *estimated* (correlation, method named).
4. **HYSYS for parity only**, on a fixed panel of about 30 representative compounds across the families, plus
   every compound the automatic checks flag, plus compounds in a customer case.
5. **Beyond the common compounds** (thousands), no hand curation: open databases graded as above, or
   structure-based estimation (Joback, D104-style input) marked as estimated.
**Not done without the owner's check of his Aspen licence:** a scripted bulk export of HYSYS's component data.
**Why.** Agreement between independent sources is a stronger check than one simulator's readout (VALIDATION 8.5
item 9 showed HYSYS's own ideal-gas Cp is 3 % off for CO2), and it scales; the owner's HYSYS time goes where only
HYSYS can answer: parity.
**Check.** Tasks DQ-1 to DQ-4 in STATUS; the grade appears in `data/components.csv` and in the API.

## D38. Ideal-gas properties (task M1-6, 2026-11-13)

**Decision.** `CpIdealGas` (fs-components) evaluates cp and the analytic integrals of cp and cp/T for its five
forms (polynomial, Planck-Einstein, Aly-Lee, NASA 9-coefficient, sum). Planck-Einstein terms are written with
e^(-x) and `exp_m1` / `ln_1p` (added to fs-numerics), so they cannot overflow at low T; NASA fits are integrated
range by range across their boundaries. `fs_thermo::ideal` gives mixture cp, h and s on `Basis { enthalpy:
Formation | IdealGas298, reference: HysysCompatible | Literature }`, default Formation + HysysCompatible (D31).
Fallbacks and extrapolation outside a fitted range are returned as notes with the value; a compound with no heat
of formation or entropy for the chosen basis is a typed error, never a zero.
**Choices to confirm.** `IdealGas298` (for comparison with values recorded on that basis, e.g. the old engine's)
uses 101.325 kPa as the entropy reference pressure; that engine's convention has not been checked.
**Validation amendment.** V002's 1000 K methane point is not a reference: the methane reference equation is valid
to 625 K. At 1000 K three independent sources disagree by up to 2.6 % (JANAF 71.79, Setzmann-Wagner extrapolated
72.80, NASA/Gurvich 73.68 J/(mol K)); recorded by a non-blocking test, and a case for the cross-source check of
D37.
**Check.** V002 to V005 and V006 (a) pass (VALIDATION section 5); NASA's own closed form reproduced over 34
compounds within 0.043 J/mol in H and 3e-6 J/(mol K) in S across range boundaries.

## D39. Short sessions that start from the docs (owner, 2026-11-13)

**Decision.** Work runs in short sessions to save tokens and context. Each starts with the prompt in
`docs/SESSION_START.md`, reads `docs/STATUS.md` first and only the doc sections its task needs, and ends by
updating STATUS and pushing. The assistant says in its reply when to start a new session: after a finished task
or milestone once the chat holds several, before a [Fable] task, or before reading large files.
**Check.** A new session can do its task from the prompt alone; STATUS always names the next task.

## D40. Water's vapour-pressure equation (task M1-7, 2026-11-13)

**Decision.** `Compound::vapour_pressure` holds a `VapourPressure` equation with its source; the only form so far
is `Iapws97Region4` (IAPWS R7-97(2012), equations 30 and 31, coefficients of Table 34), given to water only.
`psat(T)` and `tsat(p)` are the release's explicit forms (no iteration), with `t_range` 273.15 to 647.096 K and
`p_range` 611.213 Pa to 22.064 MPa for callers to report extrapolation. The coefficients are part of the
published equation and live in `crates/components/src/vp.rs`; the data file names the form and must cite the
source `iapws-if97` (the build refuses an unknown form or another source). No other compound is given a
vapour-pressure equation by default. Use: estimates and checks only, never equilibria (DATA_SOURCES section 3).
**Check.** V007 passes: Table 35 within 1.8e-9 relative, Table 36 within 1.1e-9 (the 9 printed digits);
`tsat(psat(T))` round trip within 1e-12 over the range; fixtures for the form and source rules.

## D41. The validation runner (task M1-8, 2026-11-13)

**Decision.** `fs-validation` (binary `fs-validate`) loads `validation/cases/**/*.json` in sorted order, refuses a
file with a missing mandatory field, an unknown field, target or tier, an unusable tolerance, or an id that does not
match the file name, and runs each case's target directly on the crates (no `fs-api` entry points exist yet).
Targets of later tasks are listed with their task and reported "not run"; such checks are neither passes nor
failures. A target that refuses the input, or does not produce a check's path, fails every affected check.
Outcomes: pass, fail, no reference yet (`status: "awaiting"`), not run. The report is deterministic (no date;
numbers in shortest round-trip form, exponent form below 1e-4) so CI compares it byte for byte. Exit codes: 0, 1
blocking failure, 2 bad case file, 3 stale report. Milestone-1 case files are generated by
`validation/tools/make_cases_m1.py` from VALIDATION section 5 and Flowstead's unit vectors.
**Choices to confirm.** V002 to V004 use the 1 % band VALIDATION gives for fitted Cp forms (the database's Cp is
NASA Glenn), not 1e-4. Methane at 1000 K is in the suite as a non-blocking check against the extrapolated
Setzmann-Wagner value and fails at 1.2 % (V002 amendment). V006 (b) is split into two files (methane, water), both
blocking, not run until `thermo.phase_props` (M2-2).
**Check.** 11 case files, 209 checks: 200 pass, 1 non-blocking fail, 8 not run, 0 blocking failures; fixture
tests show a wrong blocking value gives a blocking failure (exit 1) and a stale report exit 3.

## D42. The CoolProp reference values checked against the NIST WebBook (task M1-9, 2026-11-13; closes D13)

**Decision.** The "reference EOS via CoolProp 8.0.0" values of VALIDATION stay as they are. Ten of them (V009 to
V014, V021, V022: density, Cp, speed of sound, Joule-Thomson, Z, saturation pressure; methane, ethane, propane,
CO2) were compared with the WebBook (fluid.cgi, 12 digits). Eight agree within 1e-7 relative, the rounding of the
printed digits. Z of V011 differs by 5.9e-6 because of the gas constant used to form Z from density (the equation's
8.31451 against CODATA). Propane's saturation pressure at 300 K differs by 1.5 Pa (1.5e-6) between the two
implementations of the same equation. The table is in VALIDATION section 2. Only the compared numbers are quoted;
raw WebBook pages are not committed (NIST SRD is licence class B).
**Choice to confirm.** Whether the raw WebBook responses may be archived in the repository (they are in the
session's scratchpad only).
**Check.** `python3 -I validation/reference/nist_webbook_check.py` reproduces the table.

## D43. Hypothetical components (task M1-10, 2026-11-13)

**Decision.** `fs_components::characterise` builds a compound from NBP, SG and MW (SI: K, kg/kmol; SG 60 F / 60
F). Tc, Pc, MW by `PseudoMethod`: Riazi-Daubert 1987, Kesler-Lee 1976 (default) or Twu 1984. Vc by Twu for Twu,
otherwise Riazi-Daubert 1980. Omega by `OmegaMethod`: Lee-Kesler (default: the 1975 vapour-pressure form up to
Tbr = 0.8, the Kesler-Lee 1976 Watson-K form above) or Edmister 1958. A given Tc, Pc or omega overrides the
estimate. Every estimated value has the method id as its `source` and is listed in `estimated`; given values have
source `user`. `estimate_hypotheticals` gives Flowstead's `HypotheticalProperties` (incl. Watson K).
`ComponentSet::push_hypothetical` adds the compound (ids from `u32::MAX` down; duplicate names refused).
Hypotheticals have no ideal-gas Cp yet: ideal-gas h and s of a set holding one return the typed `MissingData`
error (the Kesler-Lee 1976 Cp correlation is the follow-up).
**Choices to confirm.** (1) No SG given: SG from Watson K = 12. (2) No NBP given: Tb solved from MW with the
chosen method's MW correlation (first rise through MW on a 10 K grid from 200 K, then Brent). (3) Default methods
Kesler-Lee and Lee-Kesler omega (HYSYS's own defaults for petroleum hypotheticals were not checked).
**Not checked against the papers.** The coefficients were typed from the published forms without the papers open;
task M2-7 checks them (THERMO-DESIGN preamble). One was already corrected in this task: the Riazi-Daubert 1980 Vc
constants first entered were not the Vc correlation (Vc 150 times too large). Kesler-Lee MW gives 153.5 for
n-decane (+7.9 %) and is the first suspect.
**Check (n-decane, NBP 447.27 K, MW 142.28, SG 0.734586 from CoolProp 8.0.0; database Tc 617.70 K, Pc 2.1013
MPa, omega 0.4884, Vc 0.6098 m3/kmol).**

| Method | Tc | Pc | omega (Lee-Kesler / Edmister) | Vc | MW from Tb, SG |
|---|---|---|---|---|---|
| Kesler-Lee | -0.27 % | -2.68 % | +0.003 / -0.006 | -3.6 % | +7.9 % |
| Twu | +0.24 % | +1.08 % | -0.007 / -0.015 | -2.0 % | -0.02 % |
| Riazi-Daubert | +0.62 % | -2.84 % | **-0.047 / -0.054** | -3.6 % | +1.45 % |

The done-when bands (Tc 1 %, Pc 3 %, omega 0.03) hold for Kesler-Lee and Twu with either omega method. Riazi-Daubert
meets Tc and Pc but not omega; the deviation is pinned by the test, not hidden by a wider band.

## D44. The cubic equation of state (task M2-1, 2026-11-14)

**Decision.** `fs_thermo::cubic` implements THERMO-DESIGN 1.1 to 1.6 for PR, PR78 and SRK. Omega_a and Omega_b
are the exact values (D7). `sqrt(alpha) = a0 + b0 (1 - sqrt(Tr))` is one code path: (1, m) for the Soave form and
(A, B) or (1, m_hi) for the PR 1980 water alpha. The switch is on Tr = 0.85, the jump is kept, and the derivatives
are those of the branch T is on. `WaterAlpha::PR1980` (general m above the switch) is the default for PR;
`PR1980_HYSYS` (m_hi = 0.87865) is for cases compared with HYSYS; SRK always uses the Soave form for water. The
mixing rule gives a, da/dT, d2a/dT2 with k_ij(T) = k0 + k1 T + k2 / T, plus sum_j x_j a_ij for M2-2's fugacities.
The roots come from `cubic_real_roots`; roots with Z <= B are dropped, with the bisection fallback of 1.5, and
MinGibbs takes the larger root on a tie. Inputs (T, P, composition length, sum within 1e-10, constants) are
checked, and `ThermoError::NoRoot` is new.
**Choices.** k_ij live in `KijMatrix` (zero unless set). The database table and the Chueh-Prausnitz default
(DATA_SOURCES section 3) come with the k_ij data, not in this task. Volume shift and the liquid density switch
are M2-4. The `ThermoModel` trait, `PhaseEval` and fugacities are M2-2. Water is recognised in `from_set` by
`Family::Water`.
**Check.** Z of V008, V010 to V015 (PR), V016 (SRK, 7 states), V017 (k_ij 0.0133) and V018 (PR and SRK) within
1e-10 of the reference script, the rounding of the printed digits. Against the real fluid, every Z deviation is
the one VALIDATION states and within its band (CO2 at 320 K: PR +5.9 %, SRK +13 %). The critical point is a triple
root (Z_c = 0.3074 PR, 1/3 SRK). Analytical da/dT and d2a/dT2 agree with differences (PR, PR78, SRK, k_ij(T)). The
water-alpha check values of THERMO-DESIGN 1.2 hold (1.072685 below the switch, a falls by 0.8 % across it).

## D45. Fugacities, residual and single-phase properties (task M2-2, 2026-11-14)

**Decision.** `fs_thermo::phase` has the closed forms of THERMO-DESIGN 2 and 3.6: `ln_phi` (with the small-B series
below 1e-10), residual H, S, G, Cv, Cp, dP/dT|v and dP/dv|T for one mole. `derived` gives Cp, Cv, speed of sound,
Joule-Thomson, density, kappa_T and beta_P (section 4), and `CubicPackage::phase_props` adds the ideal-gas part on
the basis (D31). Every value is returned for now; where each is reported (`Prop`, section 4.1) is M2-5. The
`ThermoModel` trait waits for the flash (M3), which will use it with M2-3's derivatives.
**Validation amendments.** (1) The `cp0` inputs of V008 to V014 carry the reference equation's value to full
precision (CoolProp 8.0.0 `Cp0molar`), not the 7 digits printed. With 35.77752, V008's Cv is off by 1.3e-7 against
a 1e-7 band; with 35.77751628 every derived value passes. (2) V006 (b) gets two runs, as V024 (D31). Run 1 uses
HYSYS's Tc, Pc, omega and molar mass and is blocking: it passes. Run 2 uses the database. Liquid water's entropy is
then 53.736 against 53.70 ± 0.01 J/(mol K) (mass: 2982.8 against 2981 ± 1), and is reported, not blocking.
**Choice to confirm.** The run-2 tolerance for V006 (b): the display tolerance as now (water entropy fails by
0.036), or an engineering tolerance like V024 run 2's (e.g. 0.1 % on entropy).
**Check.** V008, V010 to V015 (Z, ln phi, H^r, S^r, Cp^r, Cv^r), V016 (Z, ln phi, H^r), V017 (both ln phi, H^r,
S^r) and V018 (Z, density, H^r, molar mass) pass at 1e-8 against the reference script. V008's derived values pass at
1e-7, and the other printed PR values to their digits. All accuracy checks of V009 to V015 and V018 are inside
their bands (118 milestone-2 checks, all pass). G^r = R T sum x ln phi, Gibbs-Duhem and the P -> 0 limit hold.
H-1's reproduction of V006 (b) (VALIDATION 8.5 item 6) is matched within 2 J/mol and 0.005 J/(mol K).

## D46. Derivatives through the reduced Helmholtz function (task M2-3, 2026-11-14)

**Decision.** `fs_thermo::helmholtz` implements THERMO-DESIGN 3.1 to 3.5: `helmholtz(T, V, n)` (F and all first
and second derivatives, extensive), `pressure(T, V, n)`, `eval_with_derivs(T, P, x, root)` (ln phi and its T, P
and composition derivatives, dv/dT, dv/dP) and `residual_via_helmholtz`. `phase` (M2-2) stays as the independent
closed form.
**Changes to the design, made here and written into THERMO-DESIGN.** (1) Section 3.2's `f_B`, `f_BB` and `f_VV`
are exact but subtract nearly equal numbers at small B/V (up to 1e-4 relative in `f_BB` for a gas at 1 kPa). The
code uses cancellation-free forms and a power series for `phi(B/V)` below 0.02. (2) Section 2's logarithm is
taken with `ln_1p`. The M2-2 closed form lost `eps / B` (5e-12 at 1 kPa), found because the two routes disagreed.
The small-B series is no longer needed. M2-2's validated values are unchanged at their tolerances.
**Changes to the tests (VALIDATION V019, V020; THERMO-DESIGN 12 items 4 and 6).** The analytical derivatives were
not at fault in any of them; the references were. (a) The step in V is relative to V - B. (b) `dv/dP` uses a
pressure step sized by the bulk modulus. (c) A difference quotient of `ln phi`, and a residual property that is a
small difference of terms of size R or R T, count only above 16 ulp of those terms. (d) The 1 Pa limit is the
second-virial limit, since `|Z - 1| < 1e-6` is false for cold heavy mixtures.
**What "reproduce to 1e-12" means.** At the states of V008 to V018, for PR, PR78 and SRK, every quantity (ln phi,
H^r, S^r, G^r, Cv^r, Cp^r, dP/dT, dP/dv, P) agrees to 1e-12 relative with no allowance. On 1500 random states the
worst is 1.3e-14 with allowance (c), and P(T, v) is taken relative to the repulsive term R T / (v - b). Without (c)
the worst is 6e-12, at 1 kPa, in properties about 1e-4 of R.
**Check.** V019 and V020 in `validation/REPORT.md`, 500 states for each of PR, PR78 and SRK, seed 20261114. First
derivatives of F are within 2.7e-8 and second within 6.1e-8. Derivatives at (T, P) are within 9.9e-7, close to
their 1e-6 band; the largest contributions come from differencing, not from the derivatives. Gibbs-Duhem holds to
5.9e-13 and symmetry to 1.3e-12; the sum rules and G^r hold to 1.4e-10. Euler homogeneity holds, and the water
alpha switch is one-sided.
**Open.** V020 item 11 (volume translation) belongs to M2-4.

## D47. Kesler-Lee 1976 checked against secondary sources; the 7.9 % settled; Riazi-Daubert Vc corrected (2026-11-14)

**Owner's instruction.** Kesler and Lee (1976) is not available online. Check its equations against two secondary
sources, cite them with the original in DATA_SOURCES, and settle the n-decane MW difference of D43. Do not commit
the source pages.
**Sources.** From the owner's folder: Whitson and Brulé, Phase Behavior, SPE Monograph 20 (2000), and Riazi,
Characterization and Properties of Petroleum Fractions, ASTM MNL50 (2005). Both cite Kesler and Lee (1976). The
folder's API Technical Data Book (class C) was not used.
**Result.** Every coefficient of the Kesler-Lee MW, Tc and Pc equations and of the omega forms in
`crates/components/src/hypo.rs` agrees with Whitson and Brulé (Eqs. 5.46, 5.52, 5.56, 5.60, 5.61, 5.62; degR,
psia). It also agrees with Riazi (Eqs. 2.54, 2.69, 2.70, 2.105, 2.107; K, bar), whose coefficients are the degR
ones times 1.8^k (for example 4.6523 x 1.8 = 8.3741 and 720.79 / 1.8^2 = 222.466). Nothing was mistyped.
**The 7.9 % is the correlation, not the code.** For n-decane (NBP 447.27 K, SG 0.734586) the Kesler-Lee MW is
153.55 against 142.28. Riazi's Table 2.14 gives the correlation an 8.2 % average and 28.2 % maximum deviation over
625 petroleum fractions (MW 70 to 700), against 3.9 % for Riazi-Daubert (API) and 5.0 % for Twu. The test keeps
the value pinned as a regression check, now labelled as the correlation's own deviation. This supports D43's
recommendation: keep Kesler-Lee for Tc and Pc (in band), and for MW from Tb and SG prefer Twu (-0.02 %) or
Riazi-Daubert (+1.45 %). The default is the owner's choice (D43, still open).
**Correction found on the way.** The Riazi-Daubert (1980) Vc is a molar volume: vc [ft3/lb-mol] = 7.0434e-7
Tb^2.3829 SG^-1.683, Tb in degR (Whitson and Brulé Eq. 5.64). M1-10 had these constants but read the result as
ft3/lb and multiplied by MW, then replaced them with constants typed from memory (7.5214e-3, 0.2896, -0.7666) that
neither book contains. Restored. n-decane Vc: 0.6208 against 0.6098 m3/kmol (+1.8 %; it was -3.6 %). Riazi's book
uses a different Vc form, so this equation has one secondary witness, plus the order-of-magnitude check against
Whitson and Brulé's Eq. 5.63.
**Also confirmed.** Riazi-Daubert (1980) Pc (Whitson and Brulé Eq. 5.58) and the Lee-Kesler omega constants (also in
Jamialahmadi et al., Pet. Sci. 9 (2012) 370, Eqs. 5 and 6). Whitson and Brulé write the omega forms with pc / 14.7
psia; the code uses 1 atm (14.696). The difference, 3e-4 in ln, is to be settled from Lee and Kesler (1975) in M2-7.
**Remaining for M2-7.** Riazi-Daubert (1987), Twu (1984) and Lee-Kesler (1975) against their originals, which are
now in the owner's folder with the M2-4 and M2-5 papers. The Kesler-Lee ideal-gas Cp is not in code yet.
**Check.** fs-components tests pass with the corrected Vc. The D43 table changes only in Vc: Kesler-Lee and
Riazi-Daubert +1.8 % (was -3.6 %), Twu -2.0 %.

## D48. Hypothetical-component defaults and sources: owner's rulings of 2026-11-14 (amends D43, D47)

**Rulings.** (1) D43 is provisional. Kesler-Lee stays the default for Tc and Pc. The default MW correlation changes
to Twu only if Twu wins a comparison on aromatics, naphthenes and heavy paraffins against cited values, after a
typing error in Kesler-Lee's MW is ruled out; report before switching. (2) The omega reference pressure stays
1 atm (14.696 psia), to be confirmed against Lee and Kesler (1975) in M2-7. (3) Kesler-Lee 1976, Riazi-Daubert 1980
and Edmister 1958 cannot be obtained: each constant needs two agreeing secondary sources, cited as "original not
seen; taken from [source]" with the full original reference; a disagreement keeps the constant flagged. (4)
Edmister is checked against the DESIGN II guide. (5) Riazi-Daubert 1980 (power law) is a different correlation from
1987 (exponential form). (6) The 2010 Elsevier book in the folder is not a source. (7) M2-4 checks its constants
against the papers in the folder as it goes.
**Typing error ruled out.** Kesler-Lee's MW, Tc, Pc and omega agree coefficient for coefficient between Whitson
and Brulé (2000) and Riazi (2005) and with the code (D47).
**Two of the named sources were not used.** PetroWiki: `petrowiki.spe.org` was added to the environment
(approved), but every address there now redirects to `onepetro.org/pages/petrowiki`, which is not allowed, so
nothing was read. Riazi (2005) served as the second source instead. DWSIM's source code was not read: D17 and
DATA_SOURCES class D say it is never opened, the repository is outside this session's GitHub scope, and two
independent sources already agree. Reading it needs the owner to amend D17 explicitly.
**Other checks.** Twu (1984): every constant against the original paper. Riazi-Daubert 1980 Vc: a second witness
(Riazi Eq. 2.98, SI units, converts exactly). Riazi-Daubert 1987 Tc, Pc: two witnesses; its MW constants are the
API-modified ones of Riazi Eq. 2.51 (one witness). Edmister: the code's form is Whitson and Brulé's Eq. 5.62 and
the owner's quotation from the DESIGN II guide; the copy of the guide in the folder (p. 240) prints the equation
without the final "- 1", a misprint (it would give 1.48 for n-decane, against 0.488). Ruling (5): the engine uses
the 1980 correlation only for Vc and offers the 1987 form for Tc, Pc and MW; nothing was added.
**MW comparison** (test `mw_correlations_by_family`; average absolute deviation, %). Pure compounds: NBP, MW and
SG at 60 F from each fluid's reference equation of state via CoolProp 8.0.0. Fractions: single-carbon-number
groups C6 to C20 after Katz and Firoozabadi, Whitson and Brulé Table 5.2.

| Set | n | Kesler-Lee | Twu | Riazi-Daubert 1987 |
|---|---|---|---|---|
| n-paraffins C6 to C12 | 7 | 7.50 | 0.12 | 1.14 |
| aromatics (benzene, toluene, ethylbenzene, xylenes) | 6 | 5.29 | 1.29 | 4.24 |
| naphthenes (cyclopentane, cyclohexane) | 2 | 2.25 | 2.27 | 7.45 |
| petroleum fractions C6 to C20 | 15 | 4.08 | 3.63 | 1.17 |

Twu wins on pure paraffins and aromatics and ties on the two naphthenes. On the fractions Twu drifts low with
carbon number (-1.6 % at C12, -6.2 % at C16, -8.2 % at C20) while Kesler-Lee improves (+2.3 % at C20) and
Riazi-Daubert stays within 2.4 %. Limits of the comparison: no open cited data for pure paraffins above C12 or for
alkyl-naphthenes (the Q12 gaps), and the fraction values are generalized averages rounded to whole numbers.
**Outcome.** Twu did not win on the heavy end, so the default is not switched: Kesler-Lee stays the default for
MW as well, pending the owner. For the owner to choose: keep Kesler-Lee; or Riazi-Daubert 1987 for MW (best on
fractions, the main use of hypotheticals; worst on naphthenes); or Twu (best on pure compounds).


## D49. M2-4: volume translation, COSTALD, Rackett; constants checked against the papers (2026-11-14)

**Done.** `fs-thermo::density`: COSTALD saturated volume [HT79] with mixing rules Aa, compressed liquid [T82] with
the generalized Riedel saturation pressure of the mixture, Rackett (Spencer-Danner form) for one component,
Peneloux volume shift. `CubicPackage` carries `liquid_density` (default COSTALD, D8) and `volume_shift` (default
none); `CubicPackage::new` sets the defaults. The liquid method applies to the liquid root (the smallest of several
real roots, or `RootChoice::Liquid`); a single root counts as vapour until the label of THERMO-DESIGN 4.5 (M2-5).
D9 blend between `Tr_m` 0.90 and 0.95, EOS above, with notes. A shift `c` changes `v` by `-c`, `H` and `G` by
`-c P`, `ln phi_i` by `-c_i P / (R T)`, and through `v` the speed of sound and the Joule-Thomson coefficient (4.3
named the speed of sound only; Joule-Thomson follows from the same `H`); `U = H - P v` and `S`, `Cp`, `Cv` are
unchanged. COSTALD changes only the reported liquid volume and density; `U` uses the EOS volume.
**Papers read (owner's folder, D48 item 7).**
- Hankinson and Thomson, AIChE J. 25 (1979) 653: Table 2 (a to h) agrees with THERMO-DESIGN 4.4 digit for digit;
  Eq. 18 denominator `Tr - 1.00001`, ranges 0.25 to 0.95 and 0.25 to 1.0; mixing rules Aa (Eqs. 19 to 21, 24)
  agree. Water V* 43.5669 cm3/mol, omega_SRK -0.65445 (p. 658). Generalized V* Eq. 26 with Table 8; only the
  "All hydrocarbons" (0.2851686, -0.06379110, 0.01379173) and "Condensable gases" (0.2828447, -0.1183987,
  0.1050570) rows are unambiguous in the text layer of the copy read; the form `V* = (R Tc / Pc)(a + b w + c w^2)`
  is confirmed by propane (0.1995 against Table 6's 0.2000 L/mol). The SDR Rackett exponent `1 + (1 - Tr)^(2/7)`
  is confirmed by Table 1 (1.938 at Tr 0.2, 1.8642 at 0.4).
- Thomson, Brobst and Hankinson, AIChE J. 28 (1982) 671: the Table 1 values (-9.070217, 62.45326, -135.1102,
  4.79594, 0.250047, 1.14188, 0.0861488, 0.0344483), Eqs. 17, 18 and the Riedel Eqs. 19 to 23 are in the text
  layer; Eq. 5 (Tait form) and the letter of each of the first four values are not legible there. Resolved
  numerically: of the 24 assignments of a, b, d, f, only a = -9.070217, b = 62.45326, d = -135.1102, f = 4.79594
  reproduces compressed propane, n-heptane, n-octane (CoolProp 8.0.0, Tr 0.5 to 0.85, 10 to 60 MPa) to 0.6 to 0.7 %
  (paper: 0.45 %); the next best is 1.1 to 2.8 %. The Riedel form reproduces log10 Pr(0.7) = -1 - w (test).
  **For the owner:** confirm the four letters and Eq. 5 against the printed page (p. 672, 673).
- Peneloux, Rauzy and Freze, Fluid Phase Equilib. 8 (1982) 7: Eq. 8 `c = 0.40768 (R Tc / Pc)(0.29441 - Z_RA)`
  agrees with THERMO-DESIGN 4.3; sign convention `v = v_EOS - sum x_i c_i` agrees. Yamada-Gunn
  `Z_RA = 0.29056 - 0.08775 w` follows from the paper's RKSc3 form `0.00385 + 0.08775 w` (p. 11). Yamada and Gunn
  (1973) is not in the folder; Gunn and Yamada, AIChE J. 17 (1971) 1341 (received 2026-11-14) is a different
  correlation (scaling volume; Zsc = 0.2920 - 0.0967 w, Eq. 7) and does not contain it. One witness: original not
  seen; taken from [P82].
**Not checked, so not in code.** The Peng-Robinson shift constants 0.50033 and 0.25969 [PCS14]: the folder's
full-text search does not find them in the Pedersen book (2024 edition; the design cites the 2014 one). PR shifts
need `c_i` given explicitly; `VolumeShift::peneloux_srk_estimated` is SRK only. Rackett mixing rules (Spencer and
Danner 1973; not in the folder; [HT79] reports they lose Z_RA's accuracy): Rackett refuses mixtures.
**Data not entered.** The database has no V*, omega_SRK or Z_RA. [HT79] Table 6 (V*, omega_SRK, Z_RA for 200
compounds) is scrambled in the text layer of the copy read and was not entered; `costald_estimate` uses Eq. 26
(hydrocarbon families: "All hydrocarbons"; acid gases and inerts: "Condensable gases"), omega_SRK = database
omega, marked estimated with a note; other families fall back to the EOS volume with a note. Entering Table 6 is a
data task (DQ list) once a legible copy is read.
**Checks.** V021 (new case file, `thermo.liquid_density`): EOS liquid 508.654 kg/m3 to 2.0e-7; COSTALD 490.81
against 489.447, +0.28 % (band 0.5 %; Table 6's V* would give +0.05 %). Compressed liquids against CoolProp
(test, band 2.5 % from [HT79] Table 8's 1.89 % for the generalized V*): propane +0.79, +0.85, +0.32 %; n-heptane
+0.09, -0.20, -0.39 %; toluene -1.77 %; cyclohexane +1.46 %. Water saturated at 300 K +0.95 %. D9: density
continuous across Tr_m 0.90 and 0.95 (1e-6), notes emitted. THERMO-DESIGN 12 item 11 (V020 item 11): with the SRK
shift on a ternary, `v` shifts by exactly `c`, S, U, Cp, Cv to 1e-12, H and G by `-c P`, ln K unchanged to 1e-12.
Pure-fluid limit of the COSTALD mixing rules to 1e-9.

## D50. M2-5: phase label and where properties are reported (2026-11-14)

**Paper check.** Venkatarathnam and Oellrich, Fluid Phase Equilib. 301 (2011) 225 (owner's folder). Criterion
Pi > 1 liquid or liquid-like, Pi <= 1 vapour (Eqs. 15, 16) and `d2P/dv dT` (A.2) agree with THERMO-DESIGN 4.5.
**Mismatch, fixed in the design first:** 4.5 gave `Pi = v (d2P/dv dT)/(dP/dT)|v`; the paper's Eq. 17 has a
second term, `- v (d2P/dv2)|T / (dP/dv)|T`. With one term the sign test is wrong (methane 300 K, 5 MPa: full
Pi 0.73). The code uses Eq. 17 with the Appendix A derivatives; `d2P/dv2` of A.8 confirmed by derivation and by
central differences (test, 1e-5).
**High-temperature gas ([VO11] Sec. 4).** PR reproduces the paper's limitation: nitrogen at 700 K, 14.5 MPa has
Pi 1.031, at 1000 K, 3 MPa 1.0065. The paper's remedy is applied: a single-root state with Pi > 1 and T above the
Kay pseudo-critical temperature is searched down its isobar (32 geometric steps to that temperature); Pi <= 1
found means vapour (rule `PhaseIdentificationHighTemperature`), else liquid-like. Below the pseudo-critical
temperature no search (compressed liquids cost nothing extra).
**Built.** `label.rs`: `PhaseLabel`, `LabelRule` (roots, phase identification, its high-T form, flash),
`Prop<T>` and `ReasonCode` (ARCHITECTURE 7.2; `ZVapourOnly`, `SinglePhaseProperty`, `NotFinite`).
`PhaseProps` carries the label, the rule, Pi; `z` is `NotApplicable(ZVapourOnly)` for a liquid; speed of sound
and Joule-Thomson are `Prop` (`NotCalculated(NotFinite)` on an unstable root). `phase_props_as` keeps a flash's
label (rule 3). The liquid density method of D49 now follows the label (it followed the root choice). `overall`
(4.2): mole-weighted M, v, rho, H, S, `cp_mole_weighted`; Z, speed of sound, Joule-Thomson `NotApplicable
(SinglePhaseProperty)` with more than one phase present. The supercritical note is made for pure components
(T > Tc, P > Pc); for mixtures it waits for the envelope (M3-5).
**Labels (PR).** V008, V010 to V013, V015: vapour (Pi 0.73, -0.95, 0.72, -0.09, 0.66, 0.19). V014, CO2 320 K,
10 MPa: liquid-like (Pi 1.36), with the supercritical note. V021: rule 1 (Pi 7.57 liquid root, 0.38 vapour root).
**For the owner.** V014's label differs from what HYSYS's documented rule (Z < 0.3 and compressibility below
0.1/P for liquid; quoted in [VO11] p. 226) would give (Z = 0.39: vapour). The engine follows THERMO-DESIGN 4.5;
say if HYSYS's convention should be offered as an option for parity.

## D51. Table 6 data, Rackett for mixtures, Peng-Robinson volume shift, Q12 by Wikidata (2026-11-14; amends D49)

**Owner's input.** `costald-tables.zip` (final): the owner's transcriptions of Hankinson and Thomson (1979)
Table 6 and Table 2, Thomson et al. (1982) Table 1, Table 3 and Eqs. 5 to 23, Spencer and Danner (1973) Eqs. 9 to
16, Jhaveri and Youngren (1988) Tables 1, 2 and Eq. 18, and Pedersen et al. section 4.5. The PDFs are not in the
repository. The Table 6 transcription is committed as `data/liquid_density/hankinson-thomson-1979-table6.csv`
(numbers from a journal article, cited; source id `hankinson-thomson-1979`).
**D49 items closed.** (1) Thomson (1982) Table 1 letters and Eq. 5 confirmed from the printed page: the same
assignment D49 found numerically. "log" in Eqs. 19 to 23 is base 10 (test: log10 Pr(0.7) = -1 - w). (2) Table 6 is
entered. (3) The Peng-Robinson shift constants are verified (Pedersen Eq. 4.49). (4) `Z_RA = 0.29056 - 0.08775 w`
now has three witnesses (Peneloux 1982 p. 11; Pedersen Eq. 4.47; Chang et al. Eq. 1.22, owner). (5) Rackett has
mixing rules.
**Table 6 in the database.** New optional compound fields `costald_vstar`, `costald_omega`, `z_ra`; the generator
joins Table 6 by name: 39 of the 44 compounds (not in the table: argon, methanol, ethanol, propylene glycol,
R134a). Not taken: hydrogen and helium (the paper used temperature-dependent critical constants, which the engine
does not; they get no COSTALD constants and the EOS volume, with a note). Water: V* 43.5669 cm3/mol and the
acentric factor -0.65445 the paper fitted together (p. 658); Table 6 prints the SRK value 0.3852, which is not the
one COSTALD uses. Rows flagged in the transcription as possible misprints: of those, only p-xylene is in the
database, and its values reproduce the reference density to 0.3 %. Without Table 6 values a compound falls back to
Eq. 26 (estimated, noted) as in D49.
**Rackett for mixtures.** Spencer and Danner (1973) Eqs. 10, 11 with the Chueh-Prausnitz critical temperature
(Eqs. 13 to 16); Z_RA from Table 6, else Yamada-Gunn (noted); needs the critical volume (else EOS volume, noted).
A note is added above 0.5 mole fraction CO2 or 0.45 hydrogen (the paper's limits). The D9 blend (0.90 to 0.95 in
Tr_m, EOS above) is applied to Rackett as to COSTALD. It is a bubble-point volume: pressure has no effect.
**Polar warning.** COSTALD adds a note when a polar compound is present (water, alcohols, glycols, amines,
ammonia, N2O, SO2, or a dipole of 1 debye or more); Thomson et al. report 2.6 % for polar liquids.
**Volume shift for Peng-Robinson: the default is Pedersen's (Peneloux form).** `VolumeShift::peneloux`:
`c = 0.40768 R Tc (0.29441 - Z_RA)/Pc` for SRK (Eq. 4.46), `c = 0.50033 R Tc (0.25969 - Z_RA)/Pc` for PR
(Eq. 4.49), Z_RA by Eq. 4.47. Pedersen, Christensen and Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd
ed., CRC Press, 2024, p. 108 to 111 (edition and page read from the book's title page and contents; the equations
are the owner's transcription). `VolumeShift::jhaveri_youngren` is the alternative for PR: Table 1 by compound,
Eq. 18 with Table 2 by family for hydrocarbons heavier than hexane; it refuses a compound it has no value for
(N2, CO2, H2S, ethylene, ...). The method is stated in the notes of every phase result that uses a shift.
Why Pedersen as default: it is the only one of the two that covers every compound and both equations of state by
one rule; a default that cannot handle nitrogen or CO2 is not usable for gas processing. **What it costs** (PR
saturated liquid density against the reference equations, Tr 0.5 to 0.8, mean absolute deviation): no shift
5.9 %; Pedersen 1.9 % (always low, -0.4 to -3.7 %); Jhaveri-Youngren 0.7 % on methane to n-hexane. For SRK,
Eq. 4.46 gives 1.7 % (6.3 % unshifted). So for a hydrocarbon-only liquid Jhaveri-Youngren is the better choice;
the owner may want it as the default for such fluids. The shift stays off by default (D8): liquid density comes
from COSTALD.
**C7+ (Pedersen chapter 5): not done** (done since D69, with Eq. 5.6's sign corrected as the book's Eq. 4.44 requires; the printed sign is inconsistent; owner's ruling). The Drive file is the whole book (16 MB): the text reader stops in
chapter 3 and the download limit is 10 MB, so chapter 5 could not be read. Eqs. 4.46 and 4.49 are applied to
heavier database compounds outside the range the book states for them. Needed: chapter 5 alone (under 10 MB) or
its equations transcribed.
**Checks** (`crates/thermo/tests/density.rs`; references from
`validation/reference/liquid_density_reference.py`).
- NIST WebBook, saturated liquid at 298.15 K: propane +0.02 %, n-butane +0.00 %, n-hexane +0.33 %, benzene
  -0.43 % (band 0.5 %); the owner's transcription check (492.4, 572.9, 656.8, 869.9 kg/m3) reproduced to 0.02 %.
  WebBook and CoolProp 8.0.0 agree to 7 digits for the three alkanes; for benzene the WebBook gives 873.586 and
  CoolProp 873.442 (different reference equations).
- All 37 compounds with Table 6 constants and a reference equation, saturated at Tr 0.6 and 0.8: COSTALD nonpolar
  mean 0.36 % (paper: 0.37 %), Rackett 0.65 %. Outliers: carbonyl sulfide COSTALD -2.9 %, Rackett +5.2 %;
  hydrogen sulfide -2.1 %, -2.3 %; carbon monoxide -1.0 %. Polar: N2O -1.4 %, water -1.3 %, ammonia -1.2 %.
- Compressed liquids to 50 MPa, 10 points: worst +0.99 % (cyclohexane), typical 0.5 % (paper: 0.45 %).
- V021: COSTALD 489.49 against 489.447 kg/m3, +0.009 % (was +0.28 % with the estimated V*).
- Mixtures: LNG (C1 / C2 / C3, 115 K) COSTALD +0.27 %, Rackett -0.17 %; propane / n-butane +0.11 %, -0.50 %
  (CoolProp multi-fluid model, GERG-2008 pairs); n-pentane / n-octane +0.47 %, -0.46 % and benzene / toluene
  +0.09 %, +0.17 % (ideal mixing of the pure reference volumes). **No reference of known quality for asymmetric
  mixtures:** CoolProp's model is 2.6 % below ideal mixing for n-pentane / n-octane, and on methane / n-decane
  (340 K, 15 MPa) COSTALD and Rackett differ by 8 %. Thomson's Table 3 names the experimental sources; the data
  themselves are needed for a real mixture test.
- Identity 11 with the default shift for both SRK and PR: unchanged.
**Q12 cannot be filled from Wikidata.** The hosts are reachable, and the build was rerun, but Wikidata has no
property for critical temperature or critical pressure at all (properties found: boiling point, mass, molar
volume, standard molar entropy, enthalpy of vaporization, enthalpy of fusion). It supplied a boiling point for
three of the 18 and nothing else, so option (a) of Q12 does not work and the database stays at 44 compounds.
Table 6 has V*, omega_SRK and Z_RA for 13 of the 18 but no critical constants either. Options left: (b) open
papers per compound; (d) a published compilation the owner approves as a source of Tc and Pc.

## D52. Volume shift and liquid density defaults confirmed (owner, 2026-11-14; closes the question of D51)

**Rulings.** (1) The default Peng-Robinson volume shift, when a shift is turned on, is Pedersen's Eq. 4.49
(SRK: Eq. 4.46), because it covers every compound. (2) Jhaveri-Youngren (1988) is a user option for
hydrocarbon-only liquids; it refuses, with a message naming the compound, any compound it has no value for.
(3) The shift stays off by default and COSTALD stays the default liquid density, which is what HYSYS reports (D8).
**The comparison is now a test with a cited reference** (`peng_robinson_shift_comparison_against_reference_
equations`): PR saturated liquid density at Tr 0.5, 0.6, 0.7, 0.8 against the reference equation of state of each
fluid (CoolProp 8.0.0; equations named in the test). All 11 fluids (methane to n-hexane, nitrogen, CO2, H2S):
no shift 5.96 %, Pedersen 1.93 %. Methane to n-hexane: Pedersen 2.04 %, Jhaveri-Youngren 0.71 %.
**Caveat recorded with the numbers.** Jhaveri and Youngren fitted their shift to the saturated liquid volume at
Tr = 0.7, which is inside the test range (0.46 % at Tr 0.7 alone); Pedersen's constants were fitted to liquid
densities at atmospheric pressure. The comparison describes this range and is not a general ranking.

## D53. M2-7: literature constants checked against their sources; two differences reported (2026-11-14)

**List.** `data/LITERATURE_CONSTANTS.md`: every literature constant of the engine and the design, where it is in
the code, what it was checked against (original paper, owner's transcription, or two secondary sources) and the
result. Read in this task from the owner's folder: Lee and Kesler (1975), Riazi and Daubert (1987), Peng and
Robinson (1980), and Whitson and Brulé (2000) for the cubic constants and the Wilson equation.
**Agree.** Lee-Kesler omega (Eqs. 17, 19): all eight constants; the pressure is the reduced vapour pressure at the
normal boiling point, so the reference is 1 atm (settles D47 and D48 item 2; Whitson and Brulé's 14.7 psia is a
rounding). Riazi-Daubert 1987 Tc and Pc (Tables IV, V, rows Tc1, Pc1, degR and psia): the code's K and bar
constants are the paper's converted, to 1e-4 (test). PR Omega_a, Omega_b, m(omega) and the water-alpha constants
1.0085677 and 0.82154 (Peng and Robinson 1980 Eqs. 1 to 3, 6). SRK constants and m(omega), Wilson's 5.373 =
(7/3) ln 10 (Whitson and Brulé Eqs. 4.12, 4.17, 3.157; one secondary witness each, originals not in the folder).
**Difference 1, not changed: where the water alpha applies.** Peng and Robinson (1980) use Eq. 6 for
`sqrt(Tr) < 0.85`, that is Tr < 0.7225 (467.5 K); the engine switches at Tr = 0.85 (550 K), because that is how
HYSYS was found to behave from 56 saturation points (D29, VALIDATION 8.5). At the paper's switch the two branches
nearly join (sqrt(alpha) 1.13180 against 1.13099, 0.07 %); at the engine's they do not (1.07269 against 1.06815,
0.4 %, about 0.8 % in `a`), which is the discontinuity THERMO-DESIGN 1.2 has to work around. `WaterAlpha` already
takes the switch as a parameter. For the owner: keep HYSYS's behaviour as the default (the benchmark rule), and
say whether the paper's switch should be offered as an option.
**Difference 2, not changed: Riazi-Daubert 1987 molar mass.** The code's constants under the name
"riazi-daubert-1987" are the API Technical Data Book revision (Riazi 2005 Eq. 2.51), not Table VII row M1 of the
paper. n-decane: 144.35 (code) against 144.06 (paper) and 142.28 (true); n-hexane 85.29 against 82.87 (86.18);
benzene 79.97 against 81.33 (78.11); n-hexadecane 232.9 against 238.4 (226.4). The API form is the more accurate
on these four. For the owner: keep the API constants and rename the method's source to say so (recommended), or
switch to the paper's. A test pins both values so neither changes unnoticed.
**Not witnessed.** PR78 `m` for omega > 0.491: Whitson and Brulé print it rounded (0.3796, 1.485, 0.1644,
0.01667; omega > 0.49), which agrees with the design's 0.379642, 1.48503, 0.164423, 0.016666 to those digits; the
full digits and the 0.491 limit need GPA RR-28 or another source. Powers of ten in the Riazi-Daubert tables are
not legible in the copy read: mantissas from the paper, exponents from Riazi (2005).
**Still open from the M2-7 scope.** The Kesler-Lee ideal-gas Cp of hypotheticals and the k_ij data are separate
tasks (STATUS).

## D54. Owner's rulings on the M2-7 differences (2026-11-14; closes D53)

**Water alpha.** The default switch stays at Tr = 0.85: HYSYS is the benchmark. It is derived from HYSYS results
the owner ran (56 saturation points, VALIDATION 8.5), not from HYSYS code or documentation; DATA_SOURCES says so.
The paper's switch (sqrt(Tr) = 0.85, Tr = 0.7225) is offered as an option: `WaterAlpha::PR1980_PAPER`, in
validation cases `"waterAlpha": "PR1980_PAPER"`. A test shows the option and the default agree outside
467.5 to 550 K and that the paper's branches join to 0.07 %.
**Riazi-Daubert molar mass.** The API constants stay. They are cited as "API form, as reprinted in Riazi (2005),
Eq. 2.51, p. 55", never as the API Technical Data Book, which has not been seen. The method id on a hypothetical's
molar mass (and on a boiling point found from it) is now `riazi-daubert-api-form-riazi-2005-eq-2.51`; Tc and Pc
keep `riazi-daubert-1987`. In the table of D53 the first number of each pair ("code") is the API form and the
second is the 1987 paper.
**PR78 m(omega).** Verified by the owner from Pedersen, Christensen and Shaikh (3rd ed., 2024), Eq. 4.42,
section 4.4, p. 108: 0.379642, 1.48503, -0.164423, 0.016666; second source Whitson and Brulé Eq. 4.22 (rounded).
GPA RR-28 is not needed. **The limit 0.491 was not checked by the assistant:** the Drive reader cannot reach that
page of the book (D51), and Whitson and Brulé print 0.49. The owner is asked to confirm the limit as printed with
Eq. 4.42; the engine keeps 0.491.
**Closed by D69 (2026-11-15):** the book prints 0.49; the engine now switches at 0.49.

## D55. V033 and V034 as case files; HYSYS's hidden nitrogen molecular weight; Kesler-Lee Cp blocked (2026-11-14)

**Done.** New validation target `thermo.hysys_ideal_gas`: one compound with HYSYS's own constants, ideal-gas
mass-enthalpy polynomial, entropy coefficient and Enthalpy Basis Offset as inputs, Peng-Robinson departures on the
vapour root (VALIDATION 8.5 items 1 and 2). Case files `validation/cases/m2/V033-run1-*.json` (H and Cp) and
`V034-run1-*.json` (S) for methane, ethane, propane, water, nitrogen and CO2, every state of the R3 sweeps at
1 kPa (361 states, 1083 checks), generated by `validation/reference/hysys_v033_v034_cases.py` from
`points.csv`; nothing typed. All blocking.
**Result.** Methane, ethane, propane, water, CO2: every value within 1e-7 relative or one unit in the eighth
figure. **Nitrogen: a constant factor.** Its H, Cp and S all differ from HYSYS by 3.7e-7 of their mass-basis
part (H by 0.003 to 0.006 J/mol, Cp by 1e-5, S by 6e-5): HYSYS evaluates the nitrogen correlation with a
molecular weight of about 28.01299, below the 28.013000 it displays. The same shows in VALIDATION 8.5 item 2,
where the entropy constant came out 28.01293. The input stays as displayed (nothing tuned); the nitrogen band
adds 5e-7 of the mass-basis part, with the reason in each check. Water passes with HYSYS's alpha
(`PR1980_HYSYS`).
**Run 2 (engine database) not added yet.** It would report the data difference (HYSYS's Cp differs from NASA's
by up to 3.1 %, VALIDATION 8.5 item 9); it needs the HYSYS basis offsets of D27, which exist only for these six
compounds, and is left for the DQ-4 parity panel.
**Kesler-Lee ideal-gas Cp of hypotheticals: blocked.** Kesler and Lee (1976) cannot be obtained, so two secondary
sources are needed (D48). The Drive reader's text of Whitson and Brulé stops at Eq. 5.19, and that of Riazi
(2005) in chapter 2; the correlation is further in both (Riazi chapter 7). Needed: those pages under 10 MB, or
the equations transcribed with their equation numbers.

## D56. Kesler-Lee ideal-gas Cp of hypotheticals (2026-11-14; unblocks D55)

**Sources (D48: original not seen, two secondary sources agree, owner's reading).** Kesler, M.G., Lee, B.I.,
Hydrocarbon Processing 55(3) (1976) 153-158; taken from Chang, Pashikanti and Liu, Refinery Engineering
(Wiley-VCH, 2012), section 1.8.5, p. 39, Eqs. 1.27 to 1.34, and Riazi, Characterization and Properties of
Petroleum Fractions (ASTM MNL50, 2005), p. 243, Eq. 6.72. Every coefficient identical between the two, term by
term. Units: Cp in J/(mol K), M in g/mol, T in K; range 255 to 922 K (0 to 1200 F); error 1 to 2 % (Kesler and
Lee, as Riazi reports).
**Built.** `fs_components::kesler_lee_cp(M, Kw, w)` returns the correlation as `CpIdealGas::Polynomial` (it is a
quadratic in T, so the form is exact), with the range 255.37 to 922.04 K; every hypothetical gets it, source id
`kesler-lee-1976-cp`, and its estimated list says so. Outside the range the ideal-gas code adds its "outside its
fitted range" note (test). w = 0 gives no Cp (C undefined).
**The C term is kept as printed for every Kw (owner's ruling).** Tsonopoulos et al. suggest C = 0 for Kw < 10 or
Kw > 12.8; Riazi found the original form closer to DIPPR there, so the rule is not applied.
**Check.** n-heptane (Tb 371.6 K, SG 0.6882, Kw 12.71, w 0.35, M 100.2) at 298 K: 1.636 J/(g K) against the
printed 1.658 (Riazi 2005, p. 319, from Reid et al.): -1.3 %, inside the stated 1 to 2 %.

## D57. Data quality tasks DQ-1 to DQ-4: cross-source agreement, physics checks, grades, HYSYS parity panel (2026-11-14; implements D37)

**DQ-1, cross-source agreement.** `data/tools/build_components.py` now fetches every independent open source that
has a value, not only the first by priority, and compares it with the value the table uses. Pairs that exist:
molar mass, CoolProp (or IAPWS-95) against the NASA Glenn record header (0.01 %); normal boiling point, CoolProp
against every Wikidata `boiling point` statement, the nearest taken (0.5 K), and the NIST average; ideal-gas Cp,
NASA against the ideal-gas part of CoolProp's reference equation at 300, 500 and 800 K (1 %); Tc, Pc, heat of
formation, entropy, NIST spot values of six compounds (as before). Wikidata's normalised values cover
multiplicative units only, so boiling points stated in degrees Celsius or Fahrenheit had no normalised value: the
witness query reads the stated value and unit and converts by the exact definitions. The values the table
*takes* from Wikidata are unchanged (normalised ones; none changed in this run). Wikidata `mass` is not used
(often the monoisotopic mass); Wikidata has no Tc or Pc (D51); no open second source was found for the acentric
factor or the critical volume. HYSYS is not a witness (D37 item 4). The three Wikidata queries are now batched for
the whole list (80 s to 11 s).
**Result (run 2026-11-14).** 129 comparisons, 3 disagree: (1) methane heat of formation, NASA -74 600 against
NIST-JANAF -74 870 J/mol (+270; known, D35 finding 3: NASA follows Gurvich/TRC); (2) methane entropy at 1 bar,
186.371 against 186.25 J/(mol K) (+0.12, the same lineage); (3) isobutene ideal-gas Cp at 500 K, NASA 129.34
against CoolProp's Lemmon-FPE-2005 ideal part 130.74 J/(mol K) (-1.07 %, limit 1 %). All three are listed in
`data/components_check.md` part 1 and reported to the owner; nothing changed.
**DQ-2, physics checks** (`data/tools/dq_checks.py`, standard library only; run on every compound by the data build):
molar mass against the formula with the atomic weights of thermo.inp's own monatomic gases (0.05 %); acentric
factor against its definition -log10(Psat(0.7 Tc)/Pc) - 1 with the same equation of state's vapour pressure
(0.005; CoolProp fluids); acentric factor against the Lee-Kesler (1975) estimate from Tb, Tc, Pc (0.03; the
constants are those of `hypo.rs`, which a test asserts); Zc = Pc Vc/(R Tc) in 0.20 to 0.31; H(298.15 K) from the
NASA coefficients against the heat of formation (10 J/mol); Cp positive, continuous at range joins (0.1 %), not
falling by more than 0.2 % up to 1500 K. Each check has a failing fixture in `data/tools/test_dq_checks.py` (33
tests; the passing fixtures are rows of the committed table, nothing typed), run in CI by the new job
`data-checks`. Where the checks live: in the data script, not in `build/datafile.rs`, because they need the
vapour-pressure and Cp evaluations the script already has, and the build check stays a schema and licence gate.
**Result.** 261 checks, 2 fail, both **propylene glycol's acentric factor**: CoolProp 8.0.0 gives 0.32684, which
is R134a's to five figures, while its own vapour-pressure curve (Eisenbach-JPCRD-2021) gives 0.7196 and Lee-Kesler
from its Tb, Tc, Pc gives 0.7152. Most likely a data error in CoolProp's fluid file. **Reported to the owner, not
changed** (D48): the engine still carries 0.32684 for propylene glycol, graded single source and flagged. The next
largest definition differences: n-heptane +0.0030, methanol +0.0025, ethanol -0.0021 (rounded published values).
**DQ-3, grades.** Every value of the nine graded columns gets `<column>_grade` in `data/components.csv`:
*verified* (at least one independent open source agrees, none disagrees, every physics check that involves the
value passes), *single source* (everything else, including a disagreeing source or a failed check), *estimated*
(a correlation, method named). The grade is carried as `grade = "..."` on every value in `data/compounds/*.toml`
(required; the build refuses a missing or unknown grade, an "estimated" without a method in its note, and a
"verified" owner readout: fixture test) and as `Sourced::grade` (`fs_components::Grade`) in the API. Owner
exceptions, Hankinson-Thomson Table 6 constants and the IF97 vapour-pressure equation: single source.
Hypotheticals: user values single source, correlation values estimated (test). Counts: molar mass 34 verified of
47; Tb 42 of 46; Cp 33 of 47; Tc 4 and Pc 3 of 44 (NIST spot only); Vc and omega 0 of 44.
**DQ-4, HYSYS parity panel.** 30 compounds across the twelve families (`data/tools/hysys_panel.csv`, with the
reason for each), plus every compound the checks flag (`dq_flags` in `data/components.sources.json`; all three
flagged compounds are already in the panel). Request R10 of `docs/HYSYS_REQUESTS.md`; fill-in sheet
`docs/hysys/batch2-R10.csv` / `.tsv` (551 rows), generated by `data/tools/hysys_panel.py`, which leaves out every
value batch 1 already holds (methane, ethane, propane, nitrogen, CO2 and water need nothing more). The fields are
R1's and R6's plus COSTALD, Rackett and dipole, and one vapour stream at 25 C and 1 kPa: for the panel compounds
R10 also answers R7 (heat of formation) and R8 (entropy datum).
**Check.** `python3 -m unittest discover -s data/tools -p "test_*.py"`; `cargo test -p fs-components`
(`grades_reach_the_api`, `hypothetical_values_are_graded`, `every_value_needs_a_grade_of_the_three`); no property
value in `data/components.csv` changed (compared column by column with the previous table); the validation report
is unchanged (1440 checks).

## D58. Owner's rulings on D50, D51 and D57 (owner, 2026-11-15)

1. **Propylene glycol acentric factor: 0.71956** (closes D57 item 1). CoolProp 8.0.0 stores 0.32684 for
   `PropyleneGlycol`, which is R134a's acentric factor to five figures. The table now takes the definition,
   `-log10(Psat(0.7 Tc) / Pc) - 1`, with the vapour pressure of the same reference equation (Eisenbach,
   JPCRD 2021), applied by rule in `build_components.py` (`OMEGA_FROM_DEFINITION`; nothing typed in). Lee-Kesler
   from its Tb, Tc, Pc gives 0.7152, which agrees within 0.005. Grade: single source (no independent second
   source), with the cross-check stated in the value's note. Both physics checks now pass (0 failures in 261).
   The fixture `test_fail_omega_of_another_fluid` puts R134a's value back and both checks refuse it.
2. **Isobutene ideal-gas Cp, NASA -1.07 % against CoolProp at 500 K:** accepted as a documented, non-blocking
   difference. The general 1 % limit is not widened. Listed in `components_check.md` with the ruling.
3. **Methane heat of formation and entropy, NASA against NIST-JANAF:** keep NASA (D35). Listed with the ruling.
4. **Phase label (closes the D50 question):** the physical label of THERMO-DESIGN 4.5 stays the default. A
   HYSYS-style option is offered: `CubicPackage::label_convention = LabelConvention::HysysStyle`. With it, a
   single-root state is liquid when `Z < 0.3` and `P kappa_T < 0.1`, else vapour (label rule `HysysStyle`).
   The rule is HYSYS's documented convention as quoted by Venkatarathnam and Oellrich (2011) p. 226. It was not
   taken from HYSYS's code, has not been checked against HYSYS output, and is marked "for HYSYS parity only" in
   the code. V014 (CO2, 320 K, 10 MPa, Z 0.39) is liquid-like by default and vapour with the option (test).
5. **Critical constants of the 18 missing compounds (Q12): Wikidata first.** Tried again on 2026-11-15:
   Wikidata has no property whose English label contains "critical". The only quantities it holds for these
   compounds are vapour pressure, autoignition and sublimation temperatures. All 18 are still missing, and the
   list went to the owner: n-tridecane, n-tetradecane, n-hexadecane, n-eicosane, 1,3-butadiene, acetylene,
   methylcyclopentane, methylcyclohexane, ethylene glycol, diethylene glycol, triethylene glycol,
   monoethanolamine, diethanolamine, methyl diethanolamine, methyl mercaptan, ethyl mercaptan, carbon
   disulfide, sulfolane.
6. **One fill-in sheet for HYSYS batch 2:** R7, R8 and R10 are merged into `docs/hysys/batch2.csv` / `.tsv`,
   607 rows, with no (compound, value) asked twice and nothing batch 1 already holds. That is R10 for the 30
   panel compounds (551 rows), plus R7 (heat of formation) and R8 (vapour stream at 25 C, 1 kPa) for the 14
   other database compounds. The separate R10 sheet is removed. R9 (k_ij) stays separate.
7. **Experimental mixture densities (D51 item 3):** deferred.
8. **Pedersen p. 108 (the PR78 omega limit, D54) and the chapter 5 volume-shift pages (D51 item 1):** coming as
   screenshots. Nothing changes until they are read and checked.
**Check.** `python3 -m unittest discover -s data/tools -p "test_*.py"` (33 tests);
`cargo test -p fs-thermo --test label` (`hysys_style_label_option`); `data/components_check.md` (0 physics
failures; three disagreements, each with its ruling).

## D59. M3-2: phase stability analysis (2026-11-15)

**Model tag.** M3-2 is a [Fable] task. The core (`stability.rs`, the trust-region step, the `ThermoModel` trait)
was written on Fable on 2026-11-14. On 2026-11-15 the owner switched the session to Opus and asked for M3-2 to
continue; the tests, validation target, case files and documents were done on Opus. The owner may want a
[Fable] review of `crates/flash/src/stability.rs` before M3-3 builds on it.
**Built.** `fs_flash::stability` (THERMO-DESIGN 7.1 to 7.5): Wilson trials in the documented order (vapour-like,
liquid-like, ideal-gas, then supplied ones); up to 4 successive-substitution steps, then the second-order method
in `alpha = 2 sqrt(W)` inside a trust region; Michelsen's trivial-solution test; the verdict with the tolerances
of section 11. `fs_flash::tm` evaluates the tangent plane distance of any `W` independently. New in
`fs-numerics`: `trust_region_step` (More-Sorensen, secant on `1/|d|`, 5 unit tests including indefinite, hard-case
and 200 random matrices). New in `fs-thermo`: the `ThermoModel` trait of ARCHITECTURE 4.4, with
`n_components()` and `critical(i)` in place of `components()` and `label()` (the flash needs critical constants
for Wilson K-values, and labels come from the package), implemented for `CubicEos`. `FlashError` { InvalidInput,
Thermo, Numerics }.
**Departures from the design**, written into THERMO-DESIGN 7.6: (1) the trust-region subproblem is solved for its
radius (More-Sorensen), not by a modified Cholesky step; (2) the early trivial-solution test is applied only
while `tm >= 0`; (3) at the end of the iteration a tiny unshifted Newton step is judged by the residual, because
the change in `tm` is below its rounding; (4) Wilson `ln K` limited to +-100; (5) duplicate negative trials
merged at 1e-6.
**Results.** V023 stability, PR and SRK, at 233.15 K (unstable) and 300 K (stable): 26 checks, all pass at 1e-8
against `stability_ss` in the reference script. That function was added on 2026-11-15: plain successive
substitution to 1e-15, written independently of the engine. It reproduces THERMO-DESIGN 7.5's PR values to all
ten digits. Property test: 240 random binaries and ternaries (18 database compounds, PR and SRK, T from 0.5 to
1.3 of the mole-averaged Tc, P from 0.2 to 15 MPa). Every "unstable" verdict is proved by the independent `tm`;
every state where a brute-force scan finds tpd < -1e-6 is reported unstable; no stable verdict has a negative scan
minimum. 67 unstable and 173 stable; 4000 more cases on four other seeds also all agree (run by hand,
`SEED`, `NCASES`). Pinned cases: liquid-liquid split of methane / n-decane 0.9 / 0.1 at 186 K, 6 MPa
(tm -0.0106, both phases dense single roots); trivial solution recognised for a dilute gas; pure components
stable, including at saturation; zero-fraction components left out and restored exactly; same bits on a
repeat; typed errors for bad input. The flash unit test also runs on wasm32 in CI.
**Check.** `cargo test -p fs-flash`; `cargo test -p fs-numerics trust_region`; `validation/REPORT.md` (50 cases,
1466 checks, 0 blocking failures).

## D60. M3-1: the Rachford-Rice solver (2026-11-15)

**Built.** `fs_flash::rachford_rice` follows THERMO-DESIGN 8.1:
- the window of the asymptotes and the [LN92] bounds;
- Newton kept inside a bracket, with bisection;
- the liquid-fraction form when the root is above 0.5;
- the negative flash [WM89]: roots outside [0, 1] are returned, with positive x and y;
- "all K above one" and "all K below one" reported as outcomes, not errors;
- `NotConverged` at 100 iterations (section 11).

`rachford_rice_f` evaluates f and f'. The solution carries `beta` and `liquid`, so the smaller fraction never
comes from a subtraction.

**Found by the tests and fixed, written into THERMO-DESIGN 8.1 (as built):**
1. The liquid form's `1/K - 1` lost digits for K near 1. K = 0.9895 gave `c'` 1e-14 off and the root 7e-13 off;
   it is now `(1 - K)/K`.
2. A Newton step smaller than one ulp was taken for a failed step and answered with bisection from scratch:
   56 iterations where 7 suffice. The step criterion is now tested first.
3. Newton runs on `h(u) = (1 + u c_max)(1 + u c_min) g(u)`, which removes the two poles that bound the window.
   This is this project's own derivation, not a paper's.

After the three changes, the worst count over 200 000 random cases is 9 iterations (before: 56).

**The 1e-15 residual of the done-when.** Met where f64 allows it. In 155 880 random roots inside [0, 1], 575
(0.37 %) cannot reach it, because one ulp of `beta` moves f by more than 1e-15. These end on the step criterion,
the design's second convergence test, with the largest residual 1.6e-13. For every root the test checks the
residual against the larger of 1e-15 and that f64 floor.

**Tests** (`crates/flash/tests/rachford_rice.rs`, 9 tests, plus 2 unit tests):
- f strictly decreasing between its asymptotes (500 random K sets, 400 points each).
- 3000 random cases, 2 to 15 components, K spread up to 1e5 (half each form, 659 roots outside [0, 1]). Each is
  checked for: the bracket inside the window and the root inside the bracket; the residual against 1e-15 or
  its f64 floor; positive, normalised x and y; material balance to 1e-13; and the smaller fraction against the
  exact root of the f64 problem, computed in double-double arithmetic, within its rounding-error bound.
  100 000 more cases on five seeds, run by hand, all pass.
- Roots built at 1e-2 to 1e-15 from 0 and from 1, on both sides: the small fraction is recovered within its
  conditioning, and the right form is chosen.
- One-sided K, negative flash, absent components and K = 1, warm starts, determinism, the iteration count
  (at most 12 in 20 000 cases), typed errors.

**Check.** `cargo test -p fs-flash`.

## D61. M3-3: the PT flash (2026-11-15, [Fable])

**Built.** `fs_flash::flash_pt` (THERMO-DESIGN 8.2, 8.3) and `fs_flash::pure_saturation` (8.6):
- Wilson or warm-start K-values, Rachford-Rice (M3-1), three successive-substitution steps and the Gibbs-energy
  test of step 2;
- the stability analysis (M3-2) when that test gives no proof, with K-values from its most negative trial;
- successive substitution with dominant-eigenvalue extrapolation, then Newton minimisation of the Gibbs energy
  in a trust region;
- the resolution rules of step 6; the pure-component path by the saturation pressure;
- `ThermoModel::label` added to the model interface for the label of a single phase.

**Departures from the design**, written into THERMO-DESIGN 8.2 and 8.6 (as built). The ones that matter:
1. Both phases are evaluated at their lower-Gibbs root, not "liquid root / vapour root". Forcing the largest root
   gives a false equilibrium for liquid-liquid splits and contradicts the stability analysis.
2. Newton carries the mole numbers of both phases. Found by the tests: with `l = z - v` a heavy component at 1e-8
   in the light phase left the residual at 1e-9, and 1 flash in 18 000 did not converge from a poor warm start.
3. For small steps the decrease of G is measured from the gradients (trapezoidal rule), because the difference
   of two Gibbs energies is below their rounding. Found by the tests: a state 0.01 Pa inside a bubble point
   (vapour fraction 6e-8, dG/RT 1e-15) did not converge.
4. The last resort is Newton started from the unstable trial phase itself, which cannot fall back to one phase.
5. Pure saturation decides the side of a single root by its volume against the critical volume (no spinodals).

**V026 amended (reported to the owner).** "Vapour fraction monotonic along each isotherm" is physically wrong
just above the critical temperature (retrograde region); it is now "at most one turning point". The critical
point of the V025/V026 mixture, located with the flash alone: 374.1536 K, 9853.06 kPa. Its confirmation by the
envelope and by Heidemann-Khalil is M3-5.

**Results.**
- Exact values, all at their stated tolerances: V021 and V022 saturation (P_sat to 1e-8 relative, Z to 1e-9,
  heat of vaporisation, densities), V023 flash PR and SRK (1e-8), V025 (1e-8, ln phi included).
- V024 run 1 against HYSYS: 22 of 22 checks pass, each within one unit of HYSYS's last displayed digit (phase
  fractions, compositions, molecular weights, vapour densities, H, S, Cp of the phases and of the stream).
- Validation suite: 60 cases, 1552 checks, 0 blocking failures (86 new checks).
- Random mixtures: 400 in CI (2 to 8 database compounds, PR and SRK) and 70 000 more by hand on 14 seeds. Every
  one returns a result; two-phase results satisfy material balance (1e-12), equal fugacities (1e-10), lower Gibbs
  energy than the feed and lower-Gibbs roots; one-phase results have no negative stability trial; same bits on a
  second run; same answer from warm starts (converged and deliberately poor K) and with the components reversed.
- 150 binaries against a brute-force tangent-plane scan: no one-phase result where the scan finds instability.
- Near-critical grid (441 points within 1 K and 50 kPa of the critical point): no error, no note.
- States from 1 kPa to 0.001 Pa inside a bubble point: vapour fractions down to 5.8e-9 resolved.
- The last-resort route alone (successive substitution switched off) reproduces V023, V025 and 300 random cases.
- Pure saturation from Tr 0.3 to 0.999999 for four fluids, PR and SRK.

**Not done here.** Overall H, S, V and the liquid density of the flash result (M3-7); V024's liquid density and
run 2; a third phase (step 7, milestone 4). The stability analysis keeps its own acceptance rule (D59); it has
not shown the small-step problem of item 3, so it was left unchanged.

**Check.** `cargo test -p fs-flash`; `validation/REPORT.md`.

## D62. Batch 2 stored: R7 and R9 (2026-11-15)

**Decision.** The owner's R7 readout (58 component views) and R9 (PR k_ij) are stored raw with checksums in
`validation/hysys/2026-11-15-batch2/`, as test references and case inputs only (D25). Nothing enters the database.
The two stale Enthalpy Basis Offset cells (R134a ID 576, SO2) keep their transcribed value in the raw file; the
basis rule gives the value to use, and `data/tools/test_hysys_basis.py` proves the cells are stale (they equal
n-decane's and methanol's). The rule holds for all compounds of batches 1 and 2 to 0.006 kJ/kgmole.

**Not done.** Comparison with the database, run 2 of V033/V034, k_ij work: they wait for R8 and the owner's go.

## D63. k_ij source plan (2026-11-15, [Opus]; owner's rulings of 2026-11-15 below)

**Finding.** HYSYS's 66 hydrocarbon-hydrocarbon k_ij are Chueh-Prausnitz from Vc with exponent n = 1:
k_ij = 1 - 2 (Vci Vcj)^(1/6) / (Vci^(1/3) + Vcj^(1/3)) with HYSYS's Vc: all within 0.05 % except two near-identical
pairs whose k_ij is tiny, which differ by under 1e-7 absolute (wording as ruled by the owner, 2026-11-15; see the
addendum below). The other 54
pairs (N2, CO2, H2S, H2O) are a fixed table of unknown origin. Numbers: VALIDATION 8.7.

**Proposed plan, nothing entered yet** (D48: constants are checked against the source first):
1. Hydrocarbon pairs: Chueh and Prausnitz, AIChE J. 13 (1967) (page and exact paper to be confirmed; journal equation, class A), with the
   database's Vc. To check against the paper: the form, and the exponent (as recalled, not checked, the paper's
   critical-temperature rule corresponds to n = 3; n = 1 is what HYSYS shows, and its source is not yet identified). With the database's Vc
   the k_ij differ from R9 by up to 0.0019, and V024's vapour fraction by 3.8e-5. Changes DATA_SOURCES section 3,
   where Chueh-Prausnitz is only an option and the default for missing pairs is 0.
2. Pairs with N2, CO2, H2S: the papers already planned (Nishiumi, Arai and Takeuchi 1988; Gao et al. 1992), or the
   PPR78 group method (Jaubert and Mutelet, Fluid Phase Equilib. 224 (2004) 285, and the papers adding CO2, N2,
   H2S; class A). PPR78 needs a k_ij(T) form the engine does not have (`KijMatrix` is k0 + k1 T + k2 / T,
   THERMO-DESIGN 1.4). A PPR78 table is available in `thermo` 0.6.1 (MIT), but it names no primary source, so
   under DATA_SOURCES 5.2 its digits cannot be used until checked against the papers. The papers could not be
   reached from this session (doi.org and sciencedirect.com are not in the network allowlist).
3. Water pairs: Soreide and Whitson 1992, as planned, in milestone 4 (M4-5).

**Not done.** No k_ij entered; no engine change. Running the `thermo` package was refused in this session; its
table was read as text only.

**Owner's rulings (2026-11-15).** The owner supplied the three papers and checked them; the numbers below are
from the papers and the R9 export. The PDFs are cited, never committed. Superseded parts of the proposal above:
PPR78 is dropped, and Gao 1992 is not an option for N2, CO2 or H2S pairs.

*Q1, hydrocarbon pairs: Chueh-Prausnitz, exponent n a parameter.* Chueh, P.L., Prausnitz, J.M., AIChE J. 13(6)
(1967) 1099-1107, Eq. 12, p. 1101:
k_ij = 1 - [ (Vci Vcj)^(1/6) / ((Vci^(1/3) + Vcj^(1/3)) / 2) ]^n. In the paper theory gives n = 6, the authors
found n = 3 better, and the equation is "useful only for mixtures of paraffins". There k_ij corrects the cross
critical temperature, Tcij = sqrt(Tci Tcj) (1 - k_ij) (Eq. 11), used in the mixture pseudocritical temperature
(Eq. 8, with the Lyckman-Eckert liquid-volume correlation) and in the Redlich-Kwong cross term (Eq. 20); it is not a
Peng-Robinson k_ij in the paper.
- Default n = 1, labelled "HYSYS parity (D25), not from the 1967 paper": n = 1 is HYSYS's choice. n = 3 is
  available as the paper's value, which the paper restricts to paraffins.
- Permanent test: every R9 hydrocarbon pair computed with the Vc of the R9 export (not the database's), tolerance
  0.1 % relative with an absolute floor of 1e-6. Check made here: the R9 set has 12 hydrocarbons, so 66 pairs (the
  ruling counted 55); all 66 pass, 64 within 0.05 %. The two outside 0.05 % are iC4-nC4 (1.3287e-5 against
  1.335e-5) and iC5-nC5 (1.3050e-6 against 1.252e-6), both under 1e-7 absolute, probably from the precision of the
  exported Vc. The 11 methane pairs differ by up to 4.7e-6 absolute (C1-nC4, 3.8e-4 relative).
- Gao, Fluid Phase Equilib. 74 (1992) 85-93, optional alternative for hydrocarbon pairs only (it covers C1 to C10
  paraffins, cycloalkanes, alkenes, aromatics): 1 - k_ij = [2 sqrt(Tci Tcj) / (Tci + Tcj)]^Zcij,
  Zcij = (Zci + Zcj) / 2 (Eqs. 8, 9). It uses PR76 and the constants of Reid, Prausnitz and Sherwood 1977; its
  Table 1 ("Our mixing rule" k_ij column) is its test data, computed with those constants.

*Q2, pairs with N2, CO2, H2S: Nishiumi, Arai and Takeuchi, Fluid Phase Equilib. 42 (1988) 43-62.* No PPR78 (it
needs a temperature-dependent k_ij and its sources are paywalled); no change to the network allowlist.
k_ij = 1 - m_ij; m_ij = C + D r + E r^2 (Eq. 17); C = c1 + c2 |wi - wj| (Eq. 18); D = d1 + d2 |wi - wj| (Eq. 19);
r = Vc(larger) / Vc(smaller) (the paper does not state the direction; every r in its tables is >= 1, e.g. CO2-CH4
1.053). m_ij does not depend on temperature, so `KijMatrix` (k0 only) needs no change.

Table 10, groups (c1, c2, d1, d2, E): 1 (1.041, 0.110, -0.0403, 0.0367, 0); 2 (1.017, -0.417, -0.0124, 0.0852, 0);
3 (1.025, 0.317, -0.0385, -0.0258, 0); 4 (0.823, 0, 0.0673, 0, -0.0051); 5 (0.883, 0, 0.0023, 0, 0);
6 (0.948, 0, -0.0084, 0, 0); 7 (0.982, 0, -0.0241, 0, 0); 8 (0.907, 0, 0.0109, 0, 0); 9 (1.090, 0, -0.1435, 0, 0);
constants m_ij: 10 0.855, 11 0.965, 12 1.016, 13 0.894, 14 0.848.

Table 9, group by pair of families (C1-C16 alkane, cycloalkane, alkene, aromatic, C18-C20 alkane, CO2, N2, H2S,
acetylene):

| | alkane | cycloalkane | alkene | aromatic | C18-C20 | CO2 | N2 | H2S | acetylene |
|---|---|---|---|---|---|---|---|---|---|
| alkane | 1 | 1 | 2 | 3 | 4 | 5 | 7 | 8 | 10 |
| cycloalkane | | 1 | | 3 | | 5 | | | |
| alkene | | | 2 | 3 | 4 | 6 | 7 | 8 | 9 |
| aromatic | | | | 3 | | 6 | 7 | 12 | 11 |
| C18-C20 | | | | | | 4 | | | |
| CO2 | | | | | | | 12 | 13 | |
| N2 | | | | | | | | 14 | |

A pair the table does not cover falls back to the documented default (DATA_SOURCES section 3) and is flagged.

Errors in the paper, each confirmed by the owner against the paper's own tables:
(a) group 6 d1 is printed without a clear sign; it is -0.0084 (CO2-ethylene 0.937, -propene 0.932, -benzene
0.925, -toluene 0.919 all fit within 0.0004); (b) Table 9 alkene-alkene is unreadable; it is group 2
(propene-1-butene: group 2 gives 0.9887, table 0.988; group 3 would give 0.985); (c) Table 1 methane-ethane
m = 0.944 is a misprint for 0.994 (Eq. 17 gives 0.9944; the other 11 alkane rows tested fit within 0.0005);
(d) Eq. 6 prints the PR kappa constant as 0.3764; the PR76 value is 0.37464.

Tests, with the paper's own r and |dw| columns: groups 1 to 3 and 5 to 14 within 0.002 (examples: CO2-CH4 0.886,
N2-CH4 0.956, N2-nC10 0.821, H2S-CH4 0.919, N2-CO2 1.016, H2S-CO2 0.894, H2S-N2 0.848, benzene-CH4 0.974,
ethylene-CH4 0.977, acetylene-ethylene 0.933; largest deviation found CO2-nC10, 0.0013). Group 4 (C18-C20) within
0.01: every row tested comes out above the table, by up to 0.009 (nC20-CO2), cause unexplained. Methane-ethane is
tested against 0.994, citing error (c), never against 0.944.

HYSYS comparison, information only: with the R9 Vc and acentric factors, Nishiumi is close to HYSYS's table but
not equal (N2-CO2 -0.016 against -0.020; N2-H2S 0.152 against 0.168; CO2-CH4 0.115 against 0.100). No HYSYS
parity is asserted for these pairs. If wanted, R9 can be an "HYSYS table" option used only as a test reference
(D25).

*Q3, water pairs:* milestone 4, Soreide and Whitson 1992 (M4-5), confirmed.

**Status.** Recorded; not yet in code. The k_ij entry (Chueh-Prausnitz, Gao option, Nishiumi with Tables 9 and 10,
the tests above, `data/LITERATURE_CONSTANTS.md` rows) is a separate task after M3-7, as the owner ordered.

**Addendum (owner's digest, 2026-11-15): wording and the test data of Gao and Nishiumi.**
- **Wording (owner, 1c).** HYSYS's hydrocarbon k_ij is Chueh-Prausnitz 1967 Eq. 12 with n = 1, using HYSYS's Vc.
  The paper's n = 3 is for paraffins and is not what HYSYS uses. Gao and Nishiumi are alternative correlations
  with their own tests; they do not replace the HYSYS rule.
  - Count: the owner's text says 53 of 55 R9 pairs are within 0.05 %. Counted here on the repository's R9, which
    has 12 hydrocarbons and so 66 pairs (methane included): 64 within 0.05 %, and the other two (iC4-nC4, iC5-nC5)
    under 1e-7 absolute. "Every digit" is not claimed. Test `chueh_prausnitz_n1_within_0_05_percent`.
- **Gao et al. 1992, Table 1** (`validation/literature/kij/gao1992-table1.csv`, 35 systems). Eq. 8 with the
  engine's own critical constants is asserted against the "eq.8 kij" column within 0.001.
  - Why 0.001: the paper rounds to 4 decimals and used Reid, Prausnitz and Sherwood (1977) constants. A Zc
    difference of 0.005 moves k by about 0.0007; the owner found 0.0005 with HYSYS's constants.
  - Worst: +0.00072 (methane / n-heptane).
  - The "fitted" columns are not asserted. Test `gao_1992_table_1`.
- **Nishiumi et al. 1988, Tables 1 to 8** (`nishiumi1988-tables1-8.csv`, 150 systems). Eq. 17 with Table 10 from
  the paper's own r and |dw|.
  - Groups other than 4: within 0.002 (worst 0.0013, CO2 / n-decane).
  - Group 4 (C18 to C20): within 0.01; Eq. 17 is above the printed values by up to 0.009 there, so group 4 is the
    less exact one.
  - Methane-ethane is printed 0.944, a misprint: Eq. 17 gives 0.9944, and 0.994 is asserted. Test
    `nishiumi_1988_tables_1_to_8`.
- **Correction to the earlier "errors" list.** Table 10 group 6 d1 = -0.0084 and Table 9 alkene-alkene = 2 are as
  printed: the owner's 200 dpi reading shows the minus sign and the "2". These were scan quality, not misprints;
  the values used are unchanged. The PR kappa typo (0.3764 for 0.37464) stands.

## D64. M3-7: stream properties and a minimal solve (2026-11-15, [Opus])

**Built.** `fs_flash::stream_props(&CubicPackage, &PtFlash) -> StreamProps { t, p, phases: [StreamPhase { label,
fraction, mass_fraction, volume_fraction, x, props: PhaseProps }], overall: OverallProps, notes }`. Each phase is
evaluated by the package on the root the flash used; two phases keep the flash's labels, one phase is labelled by
the package's convention (THERMO-DESIGN 4.5). Overall values and the reporting rules are THERMO-DESIGN 4.1 and 4.2
(`fs_thermo::overall`). Notes of the flash and of each phase appear once.
`fs_api::contract` (serde types for the solve subset of the contract, ordered maps) and `fs_api::handle` / `solve`:
Peng-Robinson, PR78 and SRK by alias, database compounds, the request's k_ij, COSTALD or EOS liquid density, the
formation basis; feed streams specified by temperature and pressure. Validation: `flash.pt` takes COSTALD
constants; new target `flash.stream`; V024 run 2 case file.

**Departures, each for the owner to see.**
1. The valve of the acceptance test is not built: it needs the PH flash, which is task M3-6 ([Fable]). Benchmark
   05 therefore solves its feed only and reports the valve and its outlet as `not_solved`, each with its reason;
   the solve is `failed`, never an empty success. Benchmark 05 moves to after M3-6.
2. `solve` lives in `fs-api` for now and handles feed streams only; `fs-solver` and `fs-unitops` (milestone 6)
   replace it. Products of units are `not_solved` with a reason.
3. `handle` returns `{"result": ...}` or `{"error": {"code", "message"}}` so a caller can tell them apart;
   `elapsedMs` is always 0 (a wall-clock time would make results differ between runs, ARCHITECTURE 8).
4. A reason code `notImplemented` is added to the closed list (D20) for keys this build does not calculate yet
   (viscosity: milestone 5; flows of a stream without a flow specification).
5. Benchmark values recorded from the DWSIM-based engine are compared and printed, not asserted (VALIDATION 1:
   black box, not gating). Differences: mass enthalpy (basis, D16: formation against DWSIM's ideal gas at 298.15 K),
   density 01 +1.5 % (DWSIM's default Peneloux shift; ours none, D8), vapour fraction 03 0.94436 against 0.94604
   (k_ij zero until D63 is entered; with HYSYS's k_ij, V024 run 2 gives 0.94606).

**Finding: COSTALD pressure correction.** At V024 (233.15 K, 3 MPa, liquid C1/C2/C3) saturated COSTALD with
HYSYS's V* and omega_SRK gives 471.357 kg/m3 (HYSYS 471.3). The engine's compressed-liquid COSTALD (Thomson,
Brobst and Hankinson 1982, Tait form, D49) gives 476.67 (+1.1 %): the mixture's generalized saturation pressure is
0.886 MPa, so 2.1 MPa of compression. HYSYS states "Pressure Correction: Chueh-Prausnitz Eq." (R0) and shows
almost no correction here. Not changed: the owner rules whether a HYSYS-parity option is wanted. The V024 run 1
checks are split: saturated COSTALD blocking (passes), compressed COSTALD reported non-blocking.

**Check.** `cargo test -p fs-flash --test stream`; `cargo test -p fs-api`; `validation/REPORT.md` (V024 run 1 and
run 2).

## D65. COSTALD pressure correction: Chueh-Prausnitz 1969 (owner's source, 2026-11-15, [Opus])

**Source.** Chueh, P.L., Prausnitz, J.M., "A Generalized Correlation for the Compressibilities of Normal Liquids",
AIChE J. 15(3) (1969) 471-472, checked by the owner (PDF cited, never committed). Eq. 5:
`rho = rho_s [1 + n beta_s (P - Ps)]^(1/n)`, n = 9 (p. 472). Eq. 6: `R beta_s Tc / vc = (1 - 0.89 w^(1/2))
exp(6.9547 - 76.2853 Tr + 191.3060 Tr^2 - 203.5472 Tr^3 + 82.7631 Tr^4)`, valid 0.4 <= Tr <= 0.98. In the paper
rho_s is the Lyckman-Eckert saturated volume; here and in HYSYS it is the saturated COSTALD density.

**Built.** `fs_thermo::density::{cp69_reduced_compressibility, cp69_beta_s, cp69_density}` (pure component).
Choices: outside 0.4 <= Tr <= 0.98, or for a negative acentric factor (the square root is undefined), Eq. 6 gives
no value and the caller reports the saturated density with a note: nothing is extrapolated and nothing is refused.
For P <= Ps no correction (rho = rho_s). Test 1 passes: Fig. 1 points 0.02109, 0.01000, 0.07063 against 0.021,
0.010, 0.0706 (+0.45 %, +0.03 %, +0.04 %; limit 2 %). Not yet wired into the package: see below.

**V024 finding.** At V024 the saturated COSTALD density is 471.357 kg/m3 (HYSYS 471.3); the engine's Thomson et
al. 1982 correction gives 476.67 (+1.1 %, D64), with Ps the COSTALD generalized (Riedel) saturation pressure of
the mixture, 0.886 MPa. With Chueh-Prausnitz 1969 and that same Ps every candidate mixture rule gives 476.4 to
476.9: (COSTALD Tcm, V*m, omega_SRK,m) 476.38; (COSTALD Tcm, Kay Vc, Kay omega) 476.45; (Kay Tc, Kay Vc, Kay omega)
476.87. With Ps the bubble pressure of the liquid, which for a liquid in equilibrium is the system pressure, every
rule gives 471.357, inside HYSYS's displayed precision; so does Thomson 1982 with that Ps. Therefore:
1. V024 decides the Ps: the bubble pressure. The 1.1 % gap of D64 comes from using the generalized saturation
   pressure for an equilibrium liquid, not from the correlation.
2. V024 cannot decide the mixture rule for Tc, vc, omega, nor between Chueh-Prausnitz 1969 and Thomson 1982: with
   P = Ps neither corrects. Test 3 passes for any choice, so it does not validate the correction itself.
3. For a single-phase (compressed) liquid the bubble pressure needs a bubble-point calculation: task M3-4.

**Not done, owner's ruling needed** (asked, per the ruling "If V024 cannot decide, ask me before choosing"): the
mixture rule; whether Ps = bubble pressure also applies to Thomson 1982; the default. Test 2 needs the rows of the
paper's Tables 3 and 4 (not supplied). Default unchanged (Thomson 1982 with the generalized Ps).
**Ruled on R11 (D70, 2026-11-15).** The default is no longer provisional. It is Chueh-Prausnitz 1969 (n = 9) with
COSTALD's V* in place of vc and omega_SRK in place of omega, the [HT79] mixture values (Tcm, V*m, omega_SRK,m) for a
mixture, and Ps the liquid's bubble pressure; label "HYSYS parity (D25), identified from R11". **Using V* and
omega_SRK in place of vc and omega is the engine's reading of HYSYS results (R11), not a statement of the 1969
paper**, which uses vc and the Pitzer omega. The paper's form is kept as an option, "Chueh-Prausnitz 1969 as
published". Thomson 1982 stays an option, as published.

## D66. HYSYS batch 2 R8 stored and tested (case V038; 2026-11-15, [Opus])

**Done.** R8 stored as VALIDATION 8.9 describes (the full grid not committed; a 1,160-row subset with its
selection rule). V038 run 1 asserts 3,931 vapour checks against HYSYS's display precision, all pass; run 2 and
the liquid points are reported. Tolerances as the owner's R8 rules, with three derived allowances: the display
precision of HYSYS's own inputs, the gas constant (D28), and 1.6 units for density (HYSYS's own ideal-gas closure).
The owner's rules cite D102 and D153; those numbers are not in this file, so the rules are applied as written in
the R8 notes and recorded here.

**Findings, for the owner's ruling (reported, not asserted):**
1. Hydrogen and helium: HYSYS's departure functions differ from the Peng-Robinson form the engine uses. At 25 C,
   104 kPa hydrogen's residual enthalpy is -0.11 J/mol in HYSYS and +0.41 in the engine; helium's density at
   104 kPa is up to 2e-4 above the engine's. Both are far above their critical temperatures (Tr 9 to 110), where
   the PR alpha with HYSYS's negative acentric factors grows large; HYSYS may treat the alpha there differently.
   Not investigated in HYSYS's documentation (not read, D1).
   **Hypothesis (D70, from R11's settings):** HYSYS's "Modify Tc, Pc for H2, He" is on, in R11 and in the
   owner's normal setting, so also in R8. Quantum-gas effective critical constants are the likely cause. Candidate
   open source: Chueh and Prausnitz, Ind. Eng. Chem. Fundam. 6 (1967) 492-498 (cited by Nishiumi 1988); the
   owner will try to obtain it. Until it is checked, the finding stays reported, not asserted.
2. Alcohols, glycols and amines (methanol, ethanol, the glycols, MEA, DEA, MDEA, propylene glycol): H and Cp at
   50 and 104 kPa differ by 1e-4 to 1e-3 relative (Cp mostly lower than HYSYS, diethylene glycol higher).
   Diethylene glycol: entropy differences up to 0.16 J/(mol K) apart near its dew point; four single points
   (propylene glycol and TEG density, n-C13 Cp, n-C16 density) and three 1 to 2 unit entropy differences
   (benzene, cyclohexane, methylcyclopentane at 50 to 104 kPa).
3. The engine's database basis (run 2): H and S differ from HYSYS by 190 J/mol and 161 J/(mol K) (medians)
   because only the batch 1 compounds carry HYSYS's heat of formation and entropy datum. R7 (heat of formation)
   and R8 (entropy at 0.01 kPa, HYSYS's datum confirmed for all 58) supply them for the rest: entering them as
   owner exceptions (D27, D31) is the owner's decision.
4. Liquid points: saturated COSTALD with HYSYS's constants matches 140 of 163 within display precision; Cp and H
   differ more (median 0.4 % and 611 J/mol). Which liquid method HYSYS used is still open (rule 5).
5. Entropy datum (answer to the owner): R7's polynomial gives every compound's D31 datum to 0.0025 J/(mol K) or
   better and reproduces the six stored batch 1 datums exactly; R8's 4 figures alone would give only +/- 0.05.
   No 8-figure readout is needed (VALIDATION 8.9).

## D67. Owner's rulings on D65 and D66 (owner, 2026-11-15; recorded by [Opus])

**Note.** D102 and D153 cited in the owner's R8 notes are decisions of the Flowstead app repository, not of this
one; the R8 rules were applied as written in the notes (D66), and those numbers are not used here.

**D65, COSTALD pressure correction.**
1. Ps = the bubble pressure of the liquid, for Chueh-Prausnitz 1969. A liquid of a two-phase flash is at its
   bubble pressure, so it gets no pressure correction whatever the method. The 1.1 % gap of D64 came from the
   generalized saturation pressure, not from a correlation.
2. Thomson et al. 1982 stays as published, with its own generalized saturation pressure, as an option
   (`LiquidDensityMethod::CostaldThomson1982`); not the default.
3. Default, provisional until R11 (below): Chueh-Prausnitz 1969, Ps = bubble pressure, mixture constants by
   COSTALD's own mixing rule (Tcm, V*m, omega_SRK,m; Hankinson and Thomson 1979), which keeps the compressed
   liquid consistent with the saturated COSTALD density it corrects. Labelled "provisional, HYSYS compressed-liquid
   case pending" in DATA_SOURCES and in the result notes. As built: `LiquidDensityMethod::Costald` with
   `density::liquid_volume_at(.., bubble)`; the package passes the system pressure for a liquid of a two-phase
   flash; a single-phase liquid reports the saturated density with the note `NOTE_CP69_NO_BUBBLE` until the
   bubble pressure is wired after M3-4.
4. Test 2, the paper's Tables 3 and 4 (owner's transcription; ratios, not absolute volumes; database critical
   constants, the paper's being unavailable to us; Table 4 with the engine's PR saturation pressure; 523.16 K
   excluded). Result: Eqs. 5 and 6 as implemented reproduce the paper's own deviations, (1 + d_P) / (1 + d_ref) -
   1, within 0.19 % (n-butane) and 0.35 % (n-heptane; the systematic part from the database constants and the
   engine's Ps). On the owner's criterion, the ratio within 1 % of the data: 9 of 13 n-butane rows and 19 of 20
   n-heptane rows. The five outside are exactly the rows where the paper's own deviations differ by more than 1 %
   between the row and its reference: n-butane 250 F 5000 psia (-1.25 %; the paper's own -1.20 %), 280 F 1000,
   5000, 10000 psia (+1.59, +1.21, +1.86 %; the paper's -1.3 % at saturation), n-heptane 473.16 K 5000 bar
   (+2.52 %; the paper's +2.1 % against -0.5 %). Nothing tuned. `crates/flash/tests/cp69_tables.rs` asserts the
   agreement with the paper and the count of those rows.
5. R11 added to HYSYS_REQUESTS (batch 3): pure n-heptane and an n-butane / n-heptane / n-decane liquid at 25 C up
   to 50 MPa; both checked single-phase liquid with the engine at every listed pressure (case B's bubble pressure
   70 to 80 kPa).

**D66, R8.**
1. to 3. Hydrogen and helium departures, alcohols / glycols / amines H and Cp at 50 to 104 kPa, diethylene glycol
   near its dew point and the single points: known deviations, reported only, not tuned; HYSYS documentation not
   read (D1).
4. Entered: HYSYS's heat of formation (R7) and the D31 entropy datum from R7's polynomial by the D28 formula for
   the 38 database compounds R7 covers, source `owner-hysys-v15-batch2` (generated by
   `data/tools/generate_compounds.py`; the build's whitelist `OWNER_EXCEPTIONS` extended). Every database compound
   now has both; the literature values stay selectable. R7 compounds without a database entry (the 18 gaps of Q12,
   SO3) get them when they enter the database. R134a and SO2: neither value uses the stale offset cells.
   V038 run 2 re-run: H within display precision for 25 of 38 compounds (4 before), S for 28 of 38 (0 before);
   at 25 C every compound agrees except the near-zero enthalpies of H2, He, Ar, O2 (of order 1e-5 J/mol); the
   rest are at 100 or 175 C, where the engine's own ideal-gas Cp is integrated (n-octane -174 J/mol, propylene
   glycol -3570 J/mol and +9 J/(mol K) at 175 C).
5. No 8-figure readout; R8 stays the check of the derived datums.

**Also.** The vapour fraction of a stream with no vapour was written as `-0.0` (an empty f64 sum); fixed, tested.

## D68. M3-4: flashes at fixed vapour fraction (2026-11-15, [Opus]; tagged [Fable], run on Opus by the owner's ruling D67)

**Built.** `fs_flash::{flash_p_vf, flash_t_vf}(model, p or t, vf, z, &SaturationOptions) -> SaturationResult {
primary, others, notes }`, each `SaturationPoint { t, p, vf, x, y, iterations, route, bulk_tm }`. Newton on
(ln K, ln T or ln P) with the analytic Jacobian of THERMO-DESIGN 8.4 (from `eval_with_derivs`; liquid on the liquid
root, vapour on the vapour root), its step limits, from the Wilson estimate or a warm start. Pure fluids: K = 1,
so the path of THERMO-DESIGN 8.6 (`pure_saturation`, bisection in T for a given pressure). `FlashError::
SpecNotReachable { spec, value, reason }` added. Validation targets `flash.p_vf`, `flash.t_vf`; V029 case files.

**Departures from the design.**
1. Route 3 (the envelope tracer, task M3-5) does not exist yet. In its place the free variable is scanned with the
   PT flash (120 log-spaced points over a range from the critical constants), every change of side of the
   specification is bracketed and polished by the same Newton from the PT flash on its two-phase side, then by
   bisection with the PT flash followed by Newton. The scan always runs, so the "above 0.8 of the cricondenbar"
   trigger is not needed. Cost: about 120 PT flashes per call; revisit with M3-5.
2. A bracket with no two-phase state in it is a change of label of one supercritical phase, not a saturation point,
   and is ignored. A point the saturation equations do not converge at (PT flash phase count flickering near a
   critical point) is not reported; a note says so.
3. Every candidate must be the stable equilibrium: an interior vapour fraction must be what the PT flash gives at
   that state; a saturation point's bulk phase must be stable (tm >= -1e-7). Solutions on a metastable branch are
   rejected with a note (the design reports them as false saturation points; with no three-phase flash yet,
   rejecting them is the safe reading). If all are rejected: `SpecNotReachable`.
4. Limitation until M3-5: two solutions closer than the scan's spacing (near a cricondenbar or cricondentherm) can
   share a scan cell; then only those found by Newton are returned. In 2,500 random mixtures 2 to 3 per 500 such
   pairs were found back only with a warm start.

**Check.** V029: the four dew temperatures within 1e-4 K and the first-drop n-decane within 1e-6 of the reference
script (agreement to every printed digit), the liquid fraction 5 K below within 1 %; all from the Newton route.
Pure propane and CO2: bubble = dew = `pure_saturation` to 1e-7. V023 fluid: PT flash at the found states gives
the specified vapour fraction to 1e-8; T and P specifications invert each other. Methane / n-butane at 300 K: both
retrograde dew pressures (5.03, 8.39 MPa), lower primary (D11). Above the cricondenbar: `SpecNotReachable`.
Random mixtures (24 in CI, 2,500 by hand on five seeds): every solution inverts (cold, or warm-started for the close
pairs of item 4), is what the PT flash gives, and has a stable bulk phase. Solutions below 0.3 of the heaviest
component's Tc (far below its melting point) are counted, not checked.

**Not done.** `api.solve` does not take vapour-fraction specifications yet (benchmark 02); the D65 compressed-liquid
wiring follows M3-6 as the owner ordered.


## D69. Pedersen pages: PR78 limit 0.49, C7+ volume shift and correlations, Table 5.4 fluid (owner's screenshots, 2026-11-15, [Opus]; closes D54, updates D51)

**Source.** Pedersen, Christensen and Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed., CRC Press,
2024: the owner's screenshots of pp. 108 to 111 (sections 4.4, 4.5) and pp. 128 to 132 (sections 5.1.2, 5.1.3). The
book is cited, never committed.

1. **PR78 limit (closes D54).** The book prints Eq. 4.42 "for omega > 0.49"; Whitson and Brulé also print 0.49.
   The engine now uses Eq. 4.40 (PR76) for w <= 0.49 and Eq. 4.42 above (`fs_thermo::PR78_OMEGA_SWITCH`). At the
   switch, Eq. 4.42 is higher by **+0.004250** in m (0.40 % of m = 1.06554); test `pr78_switch_at_0_49`. No
   database compound lies between 0.49 and 0.491 (n-decane 0.4884, n-undecane 0.539), so no stored case changes.
   The reference scripts `cubic_reference.py` and `kij_parity.py` use the same limit.
2. **Defined-component shift, section 4.5 (confirmation).** Eqs. 4.46 (0.40768, 0.29441), 4.49 (0.50033,
   0.25969) and 4.47 (0.29056, 0.08775) are as coded since D51: **no difference**. The book's range (non-
   hydrocarbons and hydrocarbons lighter than C7; fitted to C1 to C6 saturated-liquid densities at atmospheric
   pressure) and the fact that the shift changes volumes, not equilibria (Eqs. 4.50 to 4.52), agree with
   THERMO-DESIGN 4.3.
3. **C7+ shift, section 5.1.2 (D51 item 1).** `VolumeShift::pedersen_c7plus(eos, pr, consts, molar_mass, rho15,
   temperature_dependent)`: Eq. 5.6 for every component with a density at 15 C (the pseudo-components), Eq. 4.46
   or 4.49 for the others. With `temperature_dependent`, Eq. 5.9: c = c0 + c1 (T - 288.15), c0 from Eq. 5.6, c1
   so that the shifted EOS gives at 353.15 K the density of Eq. 5.7 (A of Eq. 5.8). The defined components keep a
   constant shift (the ruling gives no c1 for them). Eq. 5.7 is cited as "Pedersen et al., Eq. 5.7 (attributed by
   the book to ASTM 1250-80)"; the standard itself is not cited (D21). Default unchanged: no shift (D8).
   **Sign convention (ruled by the owner, 2026-11-15; see the end of this entry).** The transcription reads c_i = M_i / rho_i - V_i^EOS. With the
   engine's v = v_EOS - c (the convention of Eqs. 4.46 and 4.49, whose c is positive where the EOS overpredicts
   the liquid volume), that sign does not reproduce rho_i at 15 C: for C7 of Table 5.4 it gives 670.4 kg/m3,
   not 726. The stated identity holds only with c_i = V_i^EOS - M_i / rho_i, which is what is coded. It gives
   positive c0 for C7 to C19 (PR 5.4 to 23.6 cm3/mol), the same sign as Eq. 4.49. Please check the sign as
   printed in Eq. 5.6 and the book's convention (V = V_EOS - c?) on p. 109.
   **Temperature-dependent shift in the properties.** With dc/dT nonzero: S gains P dc/dT, H gains
   -P (c - T dc/dT), (dP/dT)_v gains (dP/dv)_T dc/dT (so Cv, the speed of sound and the Joule-Thomson coefficient
   follow); Cp is unchanged because c is linear in T; ln phi_i moves by -c_i(T) P / (R T) in every phase, so
   K-values are unchanged. THERMO-DESIGN 4.3 extended to say so.
   **Tests** (`crates/thermo/tests/c7plus.rs`): the identity at 15 C and at 353.15 K for all 14 C7+ fractions of
   Table 5.4, both sets, within 1e-13; S = -dG/dT, v = dG/dP, Cp = dH/dT, Cp - Cv, Joule-Thomson and speed of
   sound by central differences, both EOS, liquid and vapour; K-values unchanged; a state that has no liquid
   root at 15 C, 1 atm (methane) is refused.
4. **Pedersen C7+ correlations (option).** `fs_components::pedersen_c7plus(PedersenSet::{Srk, PengRobinson}, M,
   rho15)`: Eqs. 5.1 to 5.3 with Table 5.3, omega from m by Eq. 5.4 (SRK) or 5.5 (PR, the PR76 form as printed),
   with the root through w = 0. Coefficients as in the ruling, with "8.6052 x 10", "7.34043 x 10", "9.73562 x 10"
   read as exponent 1 and d5 = 1/4 for PR. Test: the owner's sanity values for C7 (M 95, rho 0.726): PR Tc
   533.74 K, Pc 29.08 atm, omega 0.3340; SRK Tc 531.84 K, Pc 31.03 atm (all as given). On the 14 C7+ fractions
   Tc and omega rise and Pc falls with M. Not yet wired into `characterise`/`estimate_hypotheticals`: it needs
   M and rho at 15 C, not Tb and SG at 60 F, and its omega depends on the EOS; that belongs to the
   characterization task with the plus-fraction split.
5. **Test fluid.** Table 5.4 (North Sea gas condensate) is stored as `validation/fluids/pedersen-2024-table-5.4.csv`
   (numbers from a book, cited; README there). Sum 100.000, checked by a test. The plus-fraction split (Eqs. 5.10
   to 5.12, C_max = 80) is a later characterization task.

**D51 now.** Item 1 (C7+ by Pedersen chapter 5) is done.

**Ruling on the sign of Eq. 5.6 (owner, 2026-11-15; closes the question above).**
- **What the book prints** (checked against the owner's screenshots):
  - Eq. 5.6, p. 129: c_i = M_i / rho_i - V_i^EOS. The transcription is exact.
  - p. 109: Eq. 4.44 V_Pen = V_SRK - c and Eq. 4.45 b_Pen = b_SRK - c. This is the convention of Eqs. 4.46 and
    4.49 and the engine's v = v_EOS - c.
  - Text after Eq. 5.6, p. 130: "Equation 5.6 ensures that the Peneloux volume of pseudocomponent i agrees with
    the experimentally determined density at 15 C and atmospheric pressure."
- **Why the engine's sign:** under Eq. 4.44 that identity needs V_EOS - c = M / rho, so c_i = V_i^EOS - M_i / rho_i.
  The printed sign contradicts Eq. 4.44 and the book's stated purpose. With it, C7 of Table 5.4 gives
  670.4 kg/m3, not 726. The engine's c comes out positive for C7 to C19, the same sign as Eq. 4.49 for light
  components; that is physically consistent, since PR overestimates heavy-liquid volumes.
- **Ruling:** keep c_i = V_i^EOS - M_i / rho_i (V_i^EOS from the same EOS, unshifted, at 15 C and atmospheric
  pressure). Eq. 5.9 uses the same convention: c_i = c0_i + c1_i (T - 288.15), with c0_i from the corrected
  Eq. 5.6.
- **Citation:** "Pedersen et al., Eq. 5.6, sign as required by Eq. 4.44 and the text on p. 130; the printed sign is
  inconsistent".
- **Tests:** stay as built; the identity test is the proof. New regression test `printed_sign_fails_identity`
  (`crates/thermo/tests/c7plus.rs`): with the printed sign, C7 comes out at 670.4 kg/m3 and no fraction meets
  the identity. It is there so the sign is never "corrected" back.

## D70. HYSYS batch 3 R11: compressed-liquid density; the COSTALD pressure correction ruled (owner, 2026-11-15; recorded and tested by [Opus]; amends D65, D66)

**Data.** `hysys-batch3-R11.zip`, stored in `validation/hysys/2026-11-15-batch3/` (checksums in its README).
- Case A: pure n-heptane. Case B: n-butane 0.3 / n-heptane 0.4 / n-decane 0.3.
- 25 C, 100 to 50,000 kPa in 100 kPa steps, mass density to 8 significant figures, vapour fraction 0.
- 9 failed points per file (-32767) and the Maximum/Minimum rows are dropped, leaving 491 points each.
- Test references only (D25).

**HYSYS setup** (owner's screenshots):
- Peng-Robinson, options HYSYS; enthalpy from the EOS; density COSTALD; Cubic EOS analytical method; phase
  identification Default.
- "Modify Tc, Pc for H2, He" on (the owner's normal setting, so R8 too).
- Viscosity HYSYS; surface tension HYSYS; thermal conductivity API 12A3.2-1. The last is from the API Technical
  Data Book, a paid source, not usable in milestone 5 (D21).
- k_ij as R9 (Chueh-Prausnitz n = 1).
- Stability test Low, Wilson and deleted-phase initiation, 3 phases maximum (information only).

**Owner's finding** (owner session, HYSYS's R7 constants as inputs): HYSYS's correction is Chueh-Prausnitz 1969
Eqs. 5, 6 (n = 9) with V* for vc, omega_SRK for omega, and the [HT79] mixture values. Evidence (pure n-heptane,
model minus HYSYS at 10 / 50 MPa, kg/m3):

| Model | 10 MPa | 50 MPa |
|---|---|---|
| (omega_SRK, V*) | -0.001 | -0.019 |
| (omega, Vc) | -0.08 | -0.31 |
| Thomson 1982 | +1.7 | +6.0 |

- Mixture, largest gap: [HT79] constants 0.021; with a mole-fraction-average omega 0.044; Kay (Tc, Vc, omega)
  1.27; Kay (Tc, V*, omega_SRK) 1.74.
- Confidence: the V* choice is decisive. The omega_SRK choice is favoured but weaker, because the two omegas are
  close for these compounds.
- A common residual of about -0.02 kg/m3 at 50 MPa is unexplained.

**Rulings (replace the provisional D65 default).**
1. Default: Chueh-Prausnitz 1969 (n = 9) with vc := V*, omega := omega_SRK. A mixture uses the [HT79] mixture
   values (Tcm, V*m, omega_SRK,m). Ps = the liquid's bubble pressure (engine PR). Label "HYSYS parity (D25),
   identified from R11"; "provisional" dropped.
   *Corrected by D167 (2026-12-23):* "Ps = the liquid's bubble pressure" was a wrong reading of R11. R11's two liquids are heavy: any
   vapour pressure of them is below 0.8 bar, so R11 could not tell one choice of Ps from another. HYSYS run on methane + n-decane (R18) shows
   the sum of the components' own vapour pressures; with the bubble pressure the engine was up to 5 % (compressed) and 8 % (saturated)
   away from HYSYS there. V* and omega_SRK stand. The bubble pressure remains for phases of more than half water only, which R18 does not cover.
2. Record in D65 that V* and omega_SRK in place of vc and omega is the engine's reading of HYSYS results, not the
   1969 paper. The paper's form (vc, Pitzer omega) is an option, "Chueh-Prausnitz 1969 as published".
3. Thomson 1982 stays a selectable option, as published.
4. Tests: every valid point of R11-A and R11-B to 0.05 kg/m3, with HYSYS's R7 constants and the engine's own
   bubble pressure; the 50 / 10 MPa density ratio to 5e-5. Report the residual; do not tune.
5. Equilibrium liquids (two-phase flash) are unchanged: P = Ps, no correction.
6. Wire after M3-4 (bubble pressure), as already ruled.

**Built.**
- The default already had the ruled form (D67). Its note is now `NOTE_CP69_HYSYS` ("HYSYS parity, D25, identified
  from R11"); "provisional" is dropped there and in `NOTE_CP69_NO_BUBBLE`.
- New option `LiquidDensityMethod::CostaldCp69Published(costald, (Tc, Vc, omega) per component)`, with
  `NOTE_CP69_PUBLISHED`. The paper has no mixture rule; for a mixture the engine uses mole-fraction averages of
  Tc, Vc and omega (Kay). That is the engine's own choice and is stated in the note.
- New validation target `thermo.compressed_liquid`: Ps from `fs_flash::flash_t_vf` at vapour fraction 0, then
  each pressure through `liquid_volume_at`.
- Cases V039 from `validation/reference/hysys_r11_cases.py`. Constants come from batch 2's R7 summary, k_ij from
  R9 (0.003646, 0.01016, 0.001659, equal to R11's displayed values).

**Result** (engine minus HYSYS, kg/m3; all 982 points and both ratios pass):

| Case | Ps (engine) | 10 MPa | 50 MPa | Mean | Largest | Ratio, engine / HYSYS |
|---|---|---|---|---|---|---|
| A | 6.274 kPa | -0.0016 | -0.0197 | -0.0090 | -0.0197 (50 MPa) | 1.043976 / 1.044003 |
| B | 75.466 kPa | -0.0020 | -0.0212 | -0.0098 | -0.0212 (50 MPa) | 1.045184 / 1.045211 |

- The residual reproduces the owner's: about -0.02 kg/m3 (3e-5) at 50 MPa in both cases, and a ratio low by
  2.7e-5 in both. Nothing tuned.
- The options are reported, not asserted, at 0.1 MPa and every 5 MPa. As published: -0.08 at 10 MPa (n-heptane).
  Thomson 1982: +1.7 at 10 MPa.
- The engine's Ps for n-heptane is 6.27 kPa; the owner extrapolated HYSYS's to about 6.1. The density changes by
  about 1e-3 kg/m3 per kPa of Ps, so the 0.17 kPa difference moves it by about 2e-4 kg/m3. That does not explain
  the residual.

**Not yet done (ruling 6).** A single-phase liquid in a stream still reports the saturated density with
`NOTE_CP69_NO_BUBBLE`. The wiring (the bubble pressure from `flash_t_vf` in `stream_props`) follows M3-6, as in
the order of D67. *Done in D72.*

**Hydrogen and helium (D66 finding 1).** HYSYS applies modified Tc and Pc to H2 and He, which is the likely
cause of the gaps in their residual enthalpy and density in R8.
- HYSYS documentation is not read for the formula (D1).
- Candidate open source: Chueh and Prausnitz, Ind. Eng. Chem. Fundam. 6 (1967) 492-498, on quantum-gas effective
  critical constants (cited by Nishiumi 1988). The owner will try to obtain it.
- Until it is checked, finding 1 stays "reported, not asserted", with this explanation recorded as a hypothesis.
- Once checked: an option "quantum-gas critical constants for H2, He" (default on, for HYSYS parity), tested
  against R8's H2 and He points.

## D71. M3-6: PH and PS flashes, Stage A; the valve in `solve`; benchmark 05 (2026-11-15, [Opus]; tagged [Fable], run on Opus by the owner's ruling D67)

**Built.**
- `fs_flash::{flash_ph, flash_ps}(pkg, p, h or s, z, &EnergyFlashOptions) -> EnergyFlash { flash: PtFlash, value,
  route, evaluations }`, and `flash_energy_of`. THERMO-DESIGN 8.5 Stage A: geometric bracketing (x 1.15, 20 to
  3000 K), `safeguarded_newton` with Cp (one phase) or the secant (two phases), nested PT flashes warm-started
  from the last two-phase K-values. Step 5 (a jump of the phase state) solves the vapour fraction at P.
- Validation targets `flash.ph`, `flash.ps` (no longer planned): the PT flash's h or s at a state, flashed at a
  pressure.
- `solve` solves a valve fed by a solved stream (isenthalpic, `outletPressure` or `pressureDrop`), and its outlet
  stream. This is a stand-in until `fs-unitops` (ARCHITECTURE 4.9).

**Departures from THERMO-DESIGN 8.5 (recorded there).**
1. Convergence: the solve runs to a 1e-9 K bracket and is accepted at |r| < 1e-7 max(1, |H|). The design's
   alternative, 1e-9 max(1, |H|) alone, allows 2.5e-6 K on the formation basis, above V027's 1e-6 K.
2. Pure fluid across the jump: the lever rule at the saturation state, not Brent on beta. Mixtures: Brent on beta
   with `flash_p_vf`.
3. Stage B (Michelsen's direct method) is not built; it is optional in the design.

**Finding for the owner: the water alpha jump goes the other way.** THERMO-DESIGN 1.2 expects a PH or PS value
inside the jump at 0.85 Tc to have no exact solution. With the shipped alphas (`PR1980`, `PR1980_HYSYS`) the
jump is downward: water liquid at 20 MPa, H -389 J/mol and S -0.95 J/(mol K); vapour at 1 MPa, -3.7 J/mol.
- A value inside the jump is reached on both sides of the switch, up to about 4 K away for the liquid.
- The flash returns one of the two states, deterministically (the one its bracket finds), with the note "this is
  one of two states". The ruled "closer side" handling stays for an upward jump.
- **Ruled (owner, 2026-11-15; see the end of this entry).** The primary state is the one below the switch.

**Results.**
- **V027** (identity): 135 round-trip states of the V023, V025 and V018 fluids (28 two-phase), PH and PS. Worst
  3.5e-9 K and 8.6e-11 in vapour fraction (limits 1e-6 K, 1e-8).
- **Pure propane at P_sat(300 K):** vapour fractions 0, 0.25, 0.5, 0.75, 1 give 300.000000000 K and the vapour
  fraction exact to 1e-10.
- **V027 case files:** 24, each with dt and dvf.
- **V028 / benchmark 05:** outlet 287.9958 K, a drop of 25.154 K.
  - Accuracy against GERG-2008: -2.156 K (limit 3 K). PR over-predicts the Joule-Thomson coefficient, as
    VALIDATION predicted.
  - Against DWSIM: -0.039 K (0.5 K, non-blocking).
  - Outlet minus inlet molar enthalpy: 0 J/mol (limit 1e-6); molar flow conserved exactly.
  - Benchmark 05 is now `converged`, 39 of 50 inside DWSIM's tolerance. The rest is the enthalpy basis (D16)
    and the densities (DWSIM's default volume shift, D8).
- Unreachable specifications return `SpecNotReachable` with the reason; the same request gives the same result.

**Not done.** Enthalpy and entropy specifications for a feed stream in `solve` (benchmark 02 needs vapour
fraction, also not yet). The single-phase liquid wiring of D70 is next.

## D72. The single-phase liquid gets the COSTALD pressure correction (D70 ruling 6; 2026-11-15, [Opus])

**Built.**
- `fs_flash::stream_props`, for a single-phase liquid, computes the liquid's bubble pressure at T with
  `flash_t_vf` (vapour fraction 0) when the package's density method uses it (`CubicPackage::needs_bubble_pressure`:
  the default COSTALD and the as-published option). It then evaluates the phase with
  `CubicPackage::phase_props_bubble`, so the Chueh-Prausnitz 1969 correction applies with the note
  `NOTE_CP69_HYSYS`.
- `fs_thermo` has no flash, so the bubble pressure comes from the caller. `phase_props` alone keeps the saturated
  density with `NOTE_CP69_NO_BUBBLE`.
- When no bubble point exists at T, the saturated density stays, with that note and the flash's reason.
- A liquid of a two-phase flash is unchanged: it is at its bubble pressure (ruling 5).
- `solve` gets this through `stream_props`, and its info message names the correction.

**Check.** Test `single_phase_liquid_gets_the_pressure_correction`: n-heptane at 25 C and 50 MPa, database
constants.
- Bubble pressure 6.203 kPa; density 718.178 kg/m3 against 678.591 saturated. HYSYS gives 717.838 with its own
  constants (V039, where the engine matches to 0.02).
- The density equals the correction from that bubble pressure exactly.
- The note is the HYSYS-parity one, not "no bubble pressure".

**Cost.** One flash at vapour fraction 0 per single-phase liquid stream, about 120 PT flashes with the D68 scan.

**Owner's ruling on the two states (2026-11-15; applies D11's lower-temperature rule).**
- Context accepted: THERMO-DESIGN 1.2 is corrected (it assumed an upward jump and no solution).
- The primary state is the one below the switch, deterministic; the same input gives the same result.
- The other state is never dropped silently. The result carries a note naming the switch, both temperatures
  and the gap, and the alternative's T and vapour fraction are in `EnergyFlash::alternative`
  (`AlternativeState { t, vapour_fraction, value, flash }`). Never two primary answers.
- HYSYS check: R12 (HYSYS_REQUESTS, batch 3). If HYSYS returns the upper state, the owner rules again; the default
  is not changed before that.

**Built.** When the converged value lies inside a downward jump, both states are solved explicitly: below, from the
switch downwards; above, from the switch upwards. Test `water_alpha_jump`, PH and PS, liquid at 20 MPa and
vapour at 1 MPa, specification in the middle of the jump (engine's database constants):

| State | Gap | Primary, K | Alternative, K |
|---|---|---|---|
| Liquid 20 MPa, H | 389.26 J/mol | 548.097236 | 551.855657 |
| Liquid 20 MPa, S | 0.95478 J/(mol K) | 547.425243 | 552.495095 |
| Vapour 1 MPa, H | 3.7363 J/mol | 549.981044 | 550.082108 |
| Vapour 1 MPa, S | 0.0091508 J/(mol K) | 549.963500 | 550.099644 |

Each state reproduces the specification, the note names 550.03 K and both temperatures, and a second run is
equal bit for bit. The ruled "closer side" handling stays for an upward jump.

**D72 approved (owner, 2026-11-15).** The cost of one bubble-point calculation per single-phase liquid stream is
accepted. If profiling later shows it matters, propose a cache keyed on composition and T; do not skip the
correction.

## D73. Feed streams by vapour fraction, enthalpy or entropy in `solve` (2026-11-15, [Opus])

**Built.** `fs_api::solve` takes a feed stream fixed by any of these pairs, in this order of precedence:
- temperature and pressure (PT flash);
- pressure, or temperature, with `vapourFraction` (`flash_p_vf` or `flash_t_vf`);
- pressure with `massEnthalpy` or `massEntropy` (`flash_ph` or `flash_ps`, with the mass value times the feed's
  molar mass).

A specification left over is ignored with a warning. Other solutions of a vapour-fraction specification (D11) are
listed as info messages. New `fs_flash::saturation_state(model, &SaturationPoint) -> PtFlash`: at vapour fraction
0 or 1 only the bulk phase is reported, so a bubble-point stream is one liquid and a dew-point stream one vapour.

**Benchmark 02 cannot run yet.** It asks for Steam Tables (IAPWS-IF97), which is milestone 4, and `solve` refuses
it with that reason (tested). Its two streams with Peng-Robinson in place of the steam tables do run:
- pure water at 1 atm, vapour fraction 0 and 1: one saturation temperature, 373.0630 K (steam tables 373.1243);
- latent heat 2275.6 kJ/kg (steam tables 2256.5, +0.85 %);
- each stream reports only its bulk phase; 20 of 32 values inside DWSIM's tolerance (compared, not asserted).

**Check.** Benchmark 03's feed given by pressure with its own mass enthalpy, or with its own mass entropy, gives
back the PT stream: temperature within 1e-6 K, vapour fraction within 1e-8 (test `feed_by_enthalpy_or_entropy`).

## D74. M3-5: the phase-envelope tracer and Heidemann-Khalil critical points; route 3 of the saturation flashes (2026-11-15, [Opus])

**Built.**
- `fs_flash::phase_envelope(model, z, beta, &EnvelopeOptions) -> Envelope { points, critical, cricondenbar,
  cricondentherm, complete, notes }`: THERMO-DESIGN 10, with the choices recorded there "as built". These are the
  root rule, the critical point from a refined pair, the extrema refined from a Lagrange start and inserted into
  the points, and the stops above 1 GPa and at a step below 1e-10.
- `fs_flash::critical_points(eos, z)`: Heidemann and Khalil (1980) in the Michelsen-Heidemann (1981) form.
- Validation target `flash.envelope` (no longer planned); cases V026 (critical point) and V040 (new).
- Route 3 of `flash_p_vf` and `flash_t_vf` (THERMO-DESIGN 8.4) is now the traced line. The D68 scan is the
  fall-back, with a note, and can be forced with `SaturationOptions::force_scan`.
- New `SatRoute::Envelope`.

**Results (every one against something computed another way; VALIDATION V026, V040).**
- **Critical points:** envelope against Heidemann-Khalil, within 2.3e-5 K and 3.6 Pa for V018, V023 and V025
  (limits 0.05 K and 0.5 kPa). Heidemann-Khalil returns a pure cubic's own Tc and Pc to 1e-12. V026's critical
  point (374.15817 K, 9853.707 kPa) is within 0.005 K and 0.65 kPa of the one located by the PT flash alone.
- **Envelopes:** all three traced end to end. Every point is a phase boundary for the PT flash and is reproduced by
  the fixed-vapour-fraction flash. No two-phase state lies beyond the cricondenbar or the cricondentherm. V023's
  0.3 quality line: all 44 points are PT-flash states at 0.3 (0.7 past the critical point), within 1e-7.
- **Correction to D68:** the scan's blind spot was wider than recorded. It also misses upper dew points between the
  cricondentherm and the critical point, 10 over the three envelopes, some far from the critical point
  (|ln K| up to 1.15). The traced route finds them.
- **Random mixtures** (`random_mixtures`, three seeds, 450 by hand): 1 solution found back only from a warm start
  (the scan: 2 to 3 per 500). That one is a near-double root at a cricondentherm.
- **Cost:** the V023 dew point at 3 MPa takes 0.59 ms with the traced line against 1.18 ms with the scan (release
  build).
- Everything else unchanged: 219 tests pass; validation 197 cases, 0 blocking failures.

**Still open.** M3-9: the reference script's own tracer and published data for methane / n-butane, to give V026 an
external reference. The three-phase check of envelope points is milestone 4.

## D75. HYSYS's "Modify Tc, Pc for H2, He" identified and built; D66 finding 1 closed (owner's digest, 2026-11-15; built by [Opus])

**Source.** Gunn, Chueh and Prausnitz, AIChE J. 12(5) (1966) 937-941, Eqs. 2 to 5 and Table 1; the same equations
are restated by Chueh and Prausnitz, I&EC Fundam. 6 (1967) 492, Eqs. 18, 19. Cited, not stored.
- Equations: Tc = Tc0 / (1 + 21.8 / (m T)) and Pc = Pc0 / (1 + 44.2 / (m T)), m in g/mol, T in K.
- Table 1: H2 Tc0 43.6 K, Pc0 20.2 atm; He-4 Tc0 10.47 K, Pc0 6.67 atm.

**What reproduces HYSYS** (owner's fit on R8). The effective constants, HYSYS's own acentric factor (not the
paper's 0), and Tc, Pc held constant when differentiating in T. Including dTc/dT gives an H2 slope of 2.39; plain
PR has the wrong sign.

**Built.**
- `fs_thermo::QuantumGas { tc0, pc0, molar_mass }`, with `hydrogen()` and `helium()` from Table 1, and
  `quantum_gas(cas, m)`.
- `EosConfig::quantum`, per component. Where set, `a_i` and `b_i` use the effective Tc and Pc at each T, and the
  T-derivatives are taken at fixed Tc and Pc. The component's own Tc and Pc stay for everything else (Wilson
  K-values, phase labels).
- **Default on** (as in HYSYS) for hydrogen and helium, as pure components and in mixtures, through
  `CubicEos::from_set`; `from_set_with(.., false)` turns it off. The validation targets take `"quantumGases"`
  (default true).

**Tests.**
- V038 run 1, hydrogen and helium (HYSYS's constants and acentric factor, R8 subset): the excepted status is
  removed. 91 checks each are now blocking and pass. With plain PR, 4 blocking checks fail for each, so the test
  separates the two models.
- `quantum.rs`: hydrogen's residual enthalpy at 25 C, 104 kPa is -0.1118 J/mol with the effective constants
  (HYSYS -0.11) and +0.4187 J/mol with plain PR (the wrong sign). The test also covers the limits of Eqs. 2 and 3,
  and the default for H2 and He only.

**Consequence, recorded.** With the option on, the T-derivatives of hydrogen and helium are not the derivatives of
the model's own H(T): that is HYSYS's rule, kept for parity. The thermodynamic-identity cases V019 and V020 test the
equation of state itself, so they run with the option off; with it on they would fail by 4 to 10 % of the residual
derivatives.

**D66 finding 1 is closed.**

## D76. Q12: critical constants for 16 of the 18 gaps; three compounds enter the database; the owner's ruling (owner's digest, 2026-11-15; entered by [Opus])

**Data.** `data/literature/critical-constants.csv` (Tc, Pc, Vc where given, uncertainty, table and page, grade,
HYSYS's R7 values beside them), transcribed by the owner. Every paper is in data/SOURCES.toml (class A, journal,
cited, not stored):
- **IUPAC series (13 compounds):**
  - Ambrose and Tsonopoulos 1995 (Part 2): n-C13, n-C14, n-C16, n-C20.
  - Tsonopoulos and Ambrose 1996 (Part 6): 1,3-butadiene, acetylene.
  - Daubert 1996 (Part 5): methylcyclopentane, methylcyclohexane.
  - Kudchadker, Ambrose and Tsonopoulos 2001 (Part 7): EG, DEG, TEG. Very uncertain, because the glycols decompose
    near Tc (TEG +/-30 K, +/-1 MPa).
  - Tsonopoulos and Ambrose 2001 (Part 8): methanethiol, ethanethiol.
- **MDEA:** VonNiederhausern, Wilson and Giles 2006, measured (741.9 +/- 2 K, 4.16 MPa +/- 2 %).
- **Sulfolane:** Steele, Chirico, Knipmeyer and Nguyen 1997, one consistent **estimated** set (855 K, 7.29 MPa;
  the compound decomposes). Graded estimated. Alternative recorded: VonNiederhausern 2006 extrapolates Tc
  868.2 +/- 10 K, with an estimated Pc of 6.06 MPa.
- **Carbon disulfide:** Seshadri, Viswanath and Kuloor 1968, selected values (552.16 K, 78.0 atm); graded single
  source, since the primary measurements are of 1882, 1898 and 1943.
  - Correction to the digest: its Pc of 7.903 MPa is 78.0 atm rounded. The stored value is 78.0 atm exactly,
    7.90335 MPa. The consistency test below caught the 4.4e-5 difference.

**Acentric factors.** `data/tools/q12_omega.py`, from each paper's own vapour-pressure equation at Tr = 0.7 with its
own Tc and Pc; test `data/tools/test_q12_omega.py`.

| Compound | omega | Owner's value | Check of the equation |
|---|---|---|---|
| MDEA | 0.628360 | 0.6284 | its fit reproduces the paper's measured points at both ends of the range |
| Sulfolane | 0.523442 | 0.5234 | the paper prints 0.5234 |
| CS2 | 0.117318 | 0.1173 | about 1 atm at the normal boiling point, 319.4 K |

**In the database now (47 compounds).**
- Methyl diethanolamine, sulfolane and carbon disulfide: Tc, Pc and Vc from the papers, the acentric factor as
  above, and the molar mass from the formula (MDEA, sulfolane; `q12-formula-mass`) or NASA (CS2).
- Generated by `generate_compounds.py` from the literature overlay, which fills only empty cells.
- By the D66 ruling, as R7 compounds, they also carry HYSYS's heat of formation and entropy datum (whitelisted in
  `datafile.rs`).
- MDEA and sulfolane have no ideal-gas Cp yet: they flash, but give no enthalpy.

**Check** (`crates/flash/tests/q12_compounds.rs`):
- Each paper's equation at Tr = 0.7 equals Pc 10^-(1 + omega) from the database within 1e-5: the entered constants
  belong together.
- PR's own Psat there: MDEA +2.68 %, sulfolane +1.13 %, CS2 -0.10 %. This is PR's known error at high omega:
  measured on database compounds as -0.24 % (propane), +0.74 % (n-decane), +2.97 % (ethanol) and +4.56 %
  (propylene glycol).

**Not in the database yet.** The 13 IUPAC compounds: the reviews give no acentric factor (3f below).
Monoethanolamine and diethanolamine: no critical constants (sources the owner is collecting: Herrig 2018 for MEA,
Kortmann 2016 or a measured source for DEA).

**Owner's ruling (3e): the literature values ship, not HYSYS's.** HYSYS's are case inputs in parity tests only.
The differences are recorded in DATA_COVERAGE:
- TEG Pc: 1.419 against 3.3 MPa.
- MDEA: Tc 677 against 741.9 K; omega 0.997 against 0.628.
- Sulfolane: 818.6 K / 5.29 MPa against 855 K / 7.29 MPa.
- n-C16: Tc 6 K lower in HYSYS. n-C20: Pc 8 % higher in HYSYS.
- EG: 18 K / 19 % lower in HYSYS.

**Propylene glycol, reviewed (reported, not changed).**
- The database has CoolProp's Eisenbach (2021) reference equation: 674.0 K, 7.292 MPa.
- Measured: 676.4 +/- 0.3 K, 5.941 MPa (VonNiederhausern 2000). Kudchadker 2001 recommends 676 K, 5.9 MPa.
- Tc agrees within 2.4 K; **Pc is 23 % above the measurement**. HYSYS has Tc 625 K.
- A mismatch between the database and a measured source: for the owner to rule before anything changes.

**Acentric factors of the 13 IUPAC compounds (3f): proposal, nothing used.** The owner rules before any source is
used; NIST, DIPPR and HYSYS values are not shipped. Proposed criteria: an open or owner-held paper with measured
vapour pressures that bracket Tr = 0.7, fitted by the authors, with the IUPAC Tc and Pc. Candidates named from
memory, every one **to be confirmed from the paper**:
- n-alkanes C13 to C20: the Chirico, Nguyen, Steele and Strube series on n-alkane vapour pressures (J. Chem. Eng.
  Data, late 1980s), and Morgan and Kobayashi's direct measurements for C10 to C28 (Fluid Phase Equilib., 1990s);
- the glycols: the VonNiederhausern et al. flow-method papers (2000, 2006), if they include EG, DEG or TEG vapour
  pressures, and the Steele et al. DIPPR-project papers in J. Chem. Eng. Data;
- methylcyclopentane, methylcyclohexane, 1,3-butadiene, acetylene and the two thiols: to be found; none is
  proposed here.

**Amine densities (Part 4).** Scholz and Span, Int. J. Thermophys. 42 (2021) 70 (CC BY 4.0, class A).
- `validation/literature/amine-density/`: MEA 140 points and DEA 120, compressed liquid, 293 to 423 K, 5 to
  90 MPa, uncertainty about 0.1 % (k = 2).
- Test `transcription_is_consistent`: every row's printed deviation is consistent with its densities within the
  rounding of the three printed values.
- Test `costald_against_scholz_span_2021` (COSTALD with the Chueh-Prausnitz 1969 correction, within 2 %) is
  written and **ignored, with the reason**, until MEA and DEA have critical constants.

## D77. Owner's digest v2: MEA, acentric factors for seven Q12 compounds, the MEA density test (owner, 2026-11-15; entered by [Opus])

**MEA (Q12 is now 17 of 18 with critical constants).** Herrig, Dissertation, Ruhr-Universitat Bochum 2018 (open
access), Table 5.6, M 61.0831.
- Tc 671.4 K is measured (Teja and Rosenthal 1991).
- Pc 8.125 MPa, rho_c 5.39 mol/dm3 (Vc 185.5 cm3/mol) and omega 0.573 come from Herrig's EOS and ship as one
  consistent set; graded single source.
- The owner coded the EOS from Tables D.1 and D.2 (`validation/literature/owner-tools/herrig2018_mea_check.py`). It
  reproduces Pc 8.12503 MPa, Tnbp 443.5641 K, omega 0.57264, and all 140 of Scholz and Span's rho_EOS within
  0.0001 kg/m3.
- Herrig states the EOS is not highly accurate (vapour pressure 1.5 to 6 %, liquid density 0.3 %).
- HYSYS: 612 K, 4.45 MPa, omega 0.797; recorded in DATA_COVERAGE, test input only.
- DEA stays open: the only modern measurement (Nikitin et al., Fluid Phase Equilib. 2025) is paywalled and was
  not obtained. DEA stays out of the database, and its density test stays pending.

**Acentric factors (rule: by the definition, with the shipped IUPAC Tc and pc, as OMEGA_FROM_DEFINITION, D58).**
Computed by `data/tools/q12_omega.py`:

| Compound | omega | Source |
|---|---|---|
| n-C13 | 0.618315 | Ambrose and Walton 1989, Table 1, Wagner (2.5, 5) with that paper's own Tc and pc, evaluated at 0.7 Tc (IUPAC) |
| n-C14 | 0.643535 | same |
| n-C16 | 0.717952 | same |
| n-C20 | 0.865090 | same |
| 1,3-butadiene | 0.196109 | Scott et al. 1945, Eq. 4 (measured from the triple point to Tc) |
| methylcyclopentane | 0.231252 | Willingham et al. 1945, Table 3 Antoine; a Wagner fit over the measured range, constrained through the IUPAC critical point |
| methylcyclohexane | 0.237109 | same |

All seven agree with the owner's values (0.6183, 0.6435, 0.7180, 0.8651, 0.1961, 0.2313, 0.2371) within 6e-5.
Graded single source, with the check in each note. Independent checks (`data/tools/test_q12_omega.py`):
- All 17 legible printed Ambrose-Walton omegas are reproduced from their own rows. The owner counted 16; there
  are 17.
- Butadiene's equation gives 101.30 kPa at the paper's Tb and 4.311 MPa at 425 K.
- The constrained-Wagner method, on Willingham's cyclohexane, benzene and toluene, reproduces the database's
  reference-EOS omega within 0.001.

**Build tests** (`crates/flash/tests/q12_compounds.rs::acentric_factors_of_digest_v2`):
- Each paper's equation, coded again in Rust, gives the stored omega from the stored Tc and Pc within 1e-5
  (n-alkanes, butadiene).
- For methylcyclopentane and methylcyclohexane, the plain Antoine extrapolation agrees within 0.001 (0.00031 and
  0.00038).
- Monoethanolamine holds Herrig's set exactly.
- HYSYS's omegas differ by up to 0.047 (n-C16), recorded in DATA_COVERAGE.

**Lee-Kesler (Estimated) for acetylene, the thiols and the glycols: none shipped.** The owner's ruling needs a cited
class A normal boiling point. None is available:
- Acetylene sublimes at 1 atm, so it has no normal boiling point.
- Wikidata has no Tb for TEG.
- Wikidata's Tb for methanethiol, ethanethiol, EG and DEG is referenced only to CRC handbooks ("Basic Laboratory and
  Industrial Chemicals" and the CRC Handbook, 97th edition), which are paid sources.

All six stay out of the database and are listed in DATA_COVERAGE. Acetylene's NIST fit of Ambrose and Townsend
(1964) gives 0.1894, recorded as a cross-check only. The glycol omega is weakly defined: Tc is uncertain by 10 to
30 K, and the compounds decompose.

**In the database now: 55 compounds** (11 of the 18 Q12 gaps). Generated by `generate_compounds.py` from the
literature overlay. As R7 compounds they also carry HYSYS's heat of formation and datum (D66; whitelisted in
`datafile.rs`).

**MEA density (Part 4 activated, reported, not tuned).**
- Test `monoethanolamine_against_scholz_span_2021`, 140 points: the engine's default liquid density gives a mean of
  +3.73 % and a worst of +5.35 %.
- Hankinson and Thomson (1979) Table 6 has no characteristic volume for MEA, and their Eq. 26 does not cover
  amines, so what is measured is the Peng-Robinson volume, with its note.
- The test pins that size, so a change is noticed. MEA has no ideal-gas Cp yet, so the density is computed by the
  same path `stream_props` takes for a single-phase liquid (bubble pressure from `flash_t_vf`, then
  `liquid_volume_at`).
- DEA stays pending.

**Thermodynamic identity amended (THERMO-DESIGN 12 item 7, V020).** The new compounds made the random draw put
helium beside heavy traces. The pure-fluid limit then showed 1.1e-9 against its 1e-9 limit, from the real
first-order effect of the 1e-13 trace on a near-zero residual enthalpy. The mixture is now evaluated at traces of
1e-13 and 2e-13 and extrapolated to zero; the worst deviation is then 6.4e-15.

**A side finding, for the owner.** Some Tb values already in the database came from Wikidata as the median of its
statements. Where those statements are referenced to CRC handbooks, the provenance is a paid source. They are not
changed here; worth a review with DQ-1.

## D78. Owner's answers of 2026-11-15: molar mass from the IUPAC atomic weights; Q12 records; the Cp, Hf, S gap (recorded by [Opus])

**Molar mass (owner's ruling 3).** Computed from the formula, as DATA_SOURCES section 3 says. Wikidata is used only
to identify the formula from the CAS number.
- **Atomic weights:** CIAAW, Abridged Standard Atomic Weights 2024, based on "Atomic Weights 2021" (Prohaska et
  al., Pure Appl. Chem. 94 (2022) 573-600) with the 2024 revisions. Read from ciaaw.org on 2026-11-15 into
  `data/atomic_weights/ciaaw-abridged-2024.csv` (84 elements, with their uncertainties and footnotes).
- NASA's table, used since M1, is no longer used for the molar mass.
- `generate_compounds.py` computes every compound's molar mass from its formula (source `ciaaw-2024`). The grade is
  verified where the fluid source's own value agrees within the build's 0.05 % molar-mass check, and single
  source otherwise. The fluid source's value stays in `components.csv`.
- **Largest changes:** hydrogen sulfide -143 ppm (34.080880 to 34.076: sulfur's abridged weight is 32.06 +/- 0.02),
  CS2 -127 ppm, SO2 -91 ppm, COS -85 ppm, hydrogen +60 ppm, argon +50 ppm. All are within the abridged weights'
  stated uncertainty.
- **Validation:** no case moved outside its tolerance. 21 lines of REPORT.md changed value, none changed outcome;
  still 197 cases, 0 blocking.
- Two unit tests that pinned an old value were updated: methane 16.043 (formula) against CoolProp's 16.0428, and
  the n-decane round trip now compares with the database value.
- **MEA:** 61.084 from the abridged weights, against Herrig's 61.0831 (+15 ppm, the abridged rounding).

**Q12 records (owner's answer 1).** The IUPAC papers and Chueh and Prausnitz were delivered (transcriptions with
table and page). They are removed from "waiting for the owner", and docs/Q12_CHECKLIST.md now cites each source.

**Acentric factors (owner's answer 2).** As shipped in D76 and D77: n-alkanes from Ambrose and Walton (measured, not
Lee-Kesler); MDEA, sulfolane, CS2, MEA, butadiene, MCP, MCH from the cited equations.
- For acetylene, the thiols and the glycols the owner's rule is Lee-Kesler from a cited class A Tb, graded
  Estimated.
- None can be cited (D77): acetylene sublimes at 1 atm; Wikidata has no TEG value; its thiol, EG and DEG values are
  referenced only to CRC handbooks. So all six are left out, and listed.
- DEA stays out.

**Ideal-gas Cp, Hf, S: a new gap (owner's answer 4); proposal, nothing used.** 15 Q12 compounds lack them (list in
the checklist).
- Nine of these are in the database because the four required constants exist (D36): n-C13, n-C14, n-C16, n-C20,
  MCP, MCH, MDEA, MEA and sulfolane. They flash but give no enthalpy or entropy.
- The owner's rule "a compound enters the database only when all required properties exist" is read with D36's
  required set (molar mass, Tc, Pc, omega).
- **Question for the owner:** should Cp, Hf and S be required too? If so, these nine leave the database until the
  gap is filled.

Proposed class A sources, per compound. Each must be checked to cover the compound before use:
- **MEA:** the ideal-gas part of Herrig's EOS, Table D.1 (Cp). Hf and S from the Active Thermochemical Tables (ATcT)
  if it lists MEA.
- **Methanethiol, ethanethiol, EG, MEA (Hf and S):** ATcT, which covers many small C-H-O-N-S molecules; to check
  each.
- **Sulfolane:** Steele et al. 1997 (already cited) may give ideal-gas properties derived from its measurements;
  to check.
- **n-C13 to n-C20, MCP, MCH, DEG, TEG, MDEA, DEA (Cp):** no open reference-EOS ideal-gas part is known here. A
  measured or statistical-mechanics source would be needed. The NBS hydrocarbon papers of the 1940s (Rossini's
  group) give thermodynamic functions for some alkylcyclopentanes and -cyclohexanes; to check.
- **Fallback (Estimated only, owner's rule):** Joback (class A) for Cp and Hf.

## D79. M3-9: the reference script's critical point and envelope points for V026 (2026-11-15, [Opus])

**Built.** `validation/reference/m39_critical_envelope.py`, on top of `cubic_reference.py` (plain Python, no engine
code), for methane / n-butane 0.5 / 0.5, k_ij 0.0133, PR, with the constants of VALIDATION section 2.
- **Critical point** of the binary from the Gibbs-form conditions (d ln f1/dx1)_T,P = 0 and
  (d2 ln f1/dx1^2)_T,P = 0, a formulation different from the engine's Helmholtz form (Heidemann and Khalil in T, V,
  n). Five-point differences in x1 (h = 1e-3); Newton in (T, ln P).
- **Bubble and dew pressures** at a given T by successive substitution.

**Results.**
- Reference critical point: 374.158166 K, 9853.707020 kPa.
- Engine against it: Heidemann-Khalil 374.15816574 K, 9853.707047 kPa (3e-7 K, 0.03 Pa); the envelope 374.15818 K,
  9853.708 kPa (1.2e-5 K, 0.49 Pa).
- Both are within 0.005 K and 0.65 kPa of the critical point located by the PT flash alone.
- Saturation pressures:
  - bubble at 250, 300 and 340 K: 7122.465, 10098.921, 11007.078 kPa;
  - dew at 300, 360 and 380 K: 542.164, 2975.637, 5508.804 kPa (lower branch);
  - all reproduced by `flash_t_vf` to 1e-9 relative.
- New case files: V026 (`V026-reference-*.json`, 7 files).
- The upper dew pressure at 380 K, 6 K from the critical point, collapses to the trivial solution under successive
  substitution, so it is not a reference here. The engine's upper dew points are checked against the PT flash
  (D74).

**Still open.** V026 against published data for the binary: needs a paper with a measured critical locus of
methane / n-butane (not in the repository). This is the last part of M3-9.


## D80. CI runs once per change, and on fewer platforms for pull requests (2026-11-15, [Opus]; owner's order)

**Why.** GitHub Actions minutes were nearly used up (2,700 of 3,000 for the month). Every commit on a pull-request
branch ran the whole workflow twice (`push` and `pull_request`), each time on four platforms, macOS among them.

**Changed (`.github/workflows/ci.yml`).** The checks themselves are the same. Only where and when they run changed.
- Triggers: `push` and `pull_request` only for the default branch, plus `workflow_dispatch`. The owner's order
  said `[main]`. This repository has no `main`: its default branch is `ccr-6c9db35d-kedprn`, and every pull request
  targets it. With `[main]` alone, CI would never run. Both names are listed, so it keeps working after a rename.
- `concurrency: ci-${{ github.ref }}` with `cancel-in-progress`, so a newer push cancels the older run on the same ref.
- `test` matrix: pull requests run `ubuntu-latest` only. Pushes to the default branch and manual runs use all four
  platforms (ubuntu-latest, ubuntu-24.04-arm, macos-latest, windows-latest).
- New working rule: run every check locally before pushing (`cargo fmt --check`, `cargo clippy`, `cargo test`,
  `fs-validate --check`, the data tests), and push in batches.

**Expected minutes. These are estimates, not measured.** The repository is private and its run timings were not
readable from this session.
- Assumptions:
  - Job times without a cache: fmt 1, clippy 3, test on ubuntu 5, on arm 5, on macOS 4, on Windows 7, validate 4,
    data-checks 1, wasm 3, wasm-test 4 minutes.
  - Each job is rounded up to whole minutes.
  - Multipliers: Linux x1, Windows x2, macOS x10. Arm Linux is counted at x1.
- A full run costs about 80 billed minutes. macOS alone is 40 of them.
- A pull-request run costs 21 billed minutes.
- Before: each commit pushed to a PR branch cost 2 x 80 = 160, and the merge push cost 80 more. A PR with 3 pushes
  cost about 560.
- After: each commit pushed to a PR branch costs 21 (fewer when cancelled), and the merge push costs 80. A PR with
  3 pushes costs about 143, roughly a quarter.
- Trade-off: macOS, Windows and arm failures now show only after the merge. ARCHITECTURE section 10 still runs the
  determinism hash on all platforms, but only after the merge. A PR that touches platform-sensitive code can be
  run on all four platforms before the merge by `workflow_dispatch` on its branch.

## D81. Owner's rulings on D76 to D79: the incomplete tier, the literature reference set, solve streams without energy, boiling points, propylene glycol (owner, 2026-11-15 and 2026-11-16; built by [Opus])

**Ruling 1: ideal-gas Cp, Hf and S are required for a complete compound.** The nine compounds without an ideal-gas
Cp (n-C13, n-C14, n-C16, n-C20, MCP, MCH, MDEA, MEA, sulfolane) stay in the database as the **incomplete tier**.
- `Compound::tier()` and `Compound::missing_energy_property()` (fs_components): Cp first, then a heat of formation,
  then a 298.15 K entropy (either reference set). `Database::picker()` lists the complete compounds only. The
  `compoundCatalogue` and `searchCompounds` methods, when built, must use it (the app's picker).
- PH and PS flashes refuse a feed with an incomplete compound before any iteration
  (`FlashError::IncompleteCompound`): "Monoethanolamine has no ideal-gas heat capacity in the database (incomplete
  compound, D81): enthalpy, entropy, PH, PS and energy balances are refused; TP flashes and VLE are available". A
  zero fraction is not refused. TP flashes and saturation flashes are unchanged.
- Tests: `fs_components` `incomplete_tier_and_picker` (exactly the nine; the picker leaves them out);
  `crates/flash/tests/ph.rs` `incomplete_compound_refused_by_ph_and_ps` (MEA in water).
- Listed in DATA_COVERAGE ("Incomplete tier").

**Ruling A: on the literature reference set, HYSYS-only values do not count.** HYSYS's heat of formation and
entropy datum are owner exceptions on the default HYSYS-parity basis only (D27, D66).
- New `ThermoError::MissingLiterature`: "Propylene glycol has no class A ideal-gas heat of formation in the database
  for the literature reference set; available on the default (HYSYS-parity) basis" (and the same for the entropy).
- Ten compounds: neopentane, n-C9, n-C10, n-C11, n-C12, o-, m-, p-xylene, R134a, propylene glycol. Listed in
  DATA_COVERAGE. Test: `fs_thermo` `ideal::tests::refusals`.

**Ruling B: `solve` streams with an incomplete compound.**
- A stream fixed by T and P, or by a vapour fraction, is solved and reports T, P, vapour fraction, flows, Z,
  density and the phase compositions. `massEnthalpy`, `massEntropy` and `massHeatCapacity` (stream, overall and
  every phase) are not numbers: they are reasons with the new code **`missingData`** ("not calculated: <the
  refusal>"). The document never holds a NaN, a null or a 0 for them (asserted). Contract addition: the app must
  accept the new reason code.
- Built by `CubicPackage::phase_props_without_energy` and `fs_flash::stream_props_without_energy` (the
  volumetric part only; the energy fields are NaN internally and never reported) and `fs_flash::incomplete_present`.
- A stream fixed by H or S fails: its PH or PS flash refuses (ruling 1).
- A unit that needs an energy balance (valve, heater, cooler, heat exchanger, mixer) fed by such a stream fails
  with "energy balance refused: <the refusal>". Nothing falls back.
- Tests (`crates/api/tests/incomplete.rs`): a T,P stream reported; an H-specified stream refused; a heater and a
  valve refused.

**Ruling 3: no Tb from Wikidata or CRC.** Full CSV checked (`data/components.csv`, 62 compounds):
- Tb from Wikidata: three, n-C13 507.0 K, n-C14 524.0 K, n-C16 560.6 K (each the median of one statement). None
  from CRC. 42 from CoolProp's reference equations (computed), water from IAPWS-95, 16 empty.
- Replaced by the normal boiling point of Ambrose and Walton (1989) Table 1 (a primary paper, already cited): its
  Wagner equation with the paper's own Tc and pc, solved for 101.325 kPa: 508.634, 526.762, 559.981 K. They equal
  the owner's transcribed "Tb from eq." column (508.63, 526.76, 559.98). Shipped through the new
  `data/literature/critical-overrides.csv` (values the owner ruled to replace a filled cell; the overlay of D76
  fills only empty cells). Test: `test_q12_omega.py` `test_normal_boiling_points_replace_wikidata`.
- No validation outcome moved.
- Still without a Tb: CO2 (sublimes), n-C20, butadiene, MCP, MCH, MEA, MDEA, CS2, sulfolane (DATA_COVERAGE). From
  papers already in the repository, Tb could be computed for n-C20 (Ambrose and Walton: 616.838 K), 1,3-butadiene
  (Scott et al. 1945, Eq. 4) and MCP, MCH (Willingham et al. 1945, Table 3). Not shipped: for the owner to approve.
- **Question:** all 42 CoolProp Tb values are graded "verified" because a Wikidata statement agrees within 0.5 K
  (DQ-1, D57). The value is CoolProp's; Wikidata is only the witness. Should Wikidata still count as a witness for
  the grade, or should those grades drop to "single source" where NIST is the only other check?

**Ruling 2: propylene glycol's measured critical point (built, held back).** Tc 676 K, pc 5.9 MPa (IUPAC Part 7,
Kudchadker et al. 2001, Table 1 p. 458; cross-check VonNiederhausern et al. 2000, 676.4 K, 5.941 MPa); omega by the
definition with the Eisenbach vapour pressure: Psat(473.2 K) = 144850.816 Pa (CoolProp 8.0.0), omega 0.609931
(the owner's session: 144.85 kPa, 0.6099; D58's 0.7196 superseded). The rows, the build test and the grade change
are written but **not committed**, because they make one blocking validation check fail:
- **V019** (finite differences of the cubic's T-derivatives on random states): "Cp^r against dH^r/dT" worst
  1.90e-6 and "ln phi and v derivatives" 1.77e-6, limit 1e-6 (before: 2.9e-7 and 4.5e-7). The worst state is a
  four-component vapour with propylene glycol at 451.73 K, 4.036 MPa, Z = 0.405, near its pseudo-critical region.
- It is the truncation error of the central difference, not a defect: halving the step gives 4.76e-7, halving
  again 1.19e-7 (exactly h squared).
- Moved otherwise: V038 run 2 (12-C3diol, non-blocking) h and s change in the 7th figure; V020 component order
  5.44e-15 to 5.43e-15. No other case moved.
- Options for the owner: (a) Richardson extrapolation of the T-differences in V019 (the reference becomes O(h^4);
  the limit stays 1e-6); (b) a smaller T step for V019 (1e-5 T to 2.5e-6 T: 1.2e-7 here; to be checked against the
  rounding-noise rule on all states); (c) loosen the limit (not recommended).
- Also for the owner: the database keeps the reference equation's Vc (224.2 cm3/mol) beside the measured Tc and
  pc. Vc enters the Chueh-Prausnitz k_ij and COSTALD. Keep it, or take a measured Vc if one is cited?

**Ruling 4: M3-9 accepted.** The measured critical locus of methane / n-butane stays open in STATUS; the owner is
looking for an open paper (no paid source).

**Sources proposed for the owner's approval (nothing ships before it).** CODATA first, then the Active
Thermochemical Tables (ATcT) with the version cited when read. Coverage is to be confirmed in each source; none
has been read yet:
- **Hf and S of the ten HYSYS-only compounds:** CODATA Key Values (Cox, Wagman, Medvedev 1989) covers few organic
  species and is not expected to list any of the ten. ATcT: to check for neopentane, the C9 to C12 n-alkanes, the
  xylenes, R134a and propylene glycol (it covers many small C-H-O-F species; the larger alkanes are less likely).
- **Cp, Hf, S of the nine incomplete compounds:** MEA Cp from Herrig 2018 Table D.1 (c0 = 3.0; v1 = 13.7, u1 =
  970 K; v2 = 11.1, u2 = 3380 K; Planck-Einstein form), ready to enter on approval. MEA Hf and S: ATcT, if listed.
  Sulfolane: Steele et al. 1997 (already cited) for ideal-gas properties from its measurements, to check. n-C13 to
  n-C20, MCP, MCH, MDEA: no open reference-EOS ideal-gas part known; ATcT for Hf and S where listed. Joback stays
  the fallback, graded Estimated only.

## D82. The default branch renamed to main (owner's order, 2026-11-16, [Opus])

- `gh api -X POST repos/HazemMancy/flowstead-engine/branches/ccr-6c9db35d-kedprn/rename -f new_name=main`
  succeeded. GitHub now reports `main` as the default branch and retargeted the open pull requests #13
  (`ccr-d396df58-1kc1iz`) and #14 (`claude/new-session-axesba`) to `main`. Neither was merged.
- Locally: `git fetch --prune`, the local branch renamed to `main` and set to track `origin/main`, `origin/HEAD`
  reset to `main`.
- `.github/workflows/ci.yml`: the triggers name `main` only (D80 kept both names until now).
  `docs/SESSION_START.md` names `main`.
- Other branches still on the remote, not deleted: `ccr-7c44cdc1-8fzmbc`, `ccr-aa98bd7f-bctzkn`,
  `ccr-d396df58-1kc1iz` (PR #13), `claude/new-session-axesba` (PR #14).

## D83. V019: Richardson extrapolation of the temperature differences (owner's ruling on D81, 2026-11-16, [Opus]; amends VALIDATION V019)

**Why.** With propylene glycol's measured critical point (D81 ruling 2), the central differences in T exceeded the
1e-6 limit at a pseudo-critical vapour state (451.73 K, 4.036 MPa, Z = 0.405). That was truncation error: it fell
as h squared.

**Changed (`crates/validation/src/identities.rs`).** The limit stays 1e-6.
- The T-differences of ln phi, v and H^r are taken at ht and ht / 2 and combined as (4 D(h/2) - D(h)) / 3. That
  cancels the h^2 term.
- The rounding-noise allowance of ln phi scales by the combination's factor 3 / (2 h), as the rule of V019 (D46)
  requires.
- The Cp^r difference now uses V019's existing H^r rule: H^r is known to 16 ulp of R T, the rule of the
  closed-form check. Without it, Richardson amplifies the rounding of a near-ideal state (542.26 K, 14 kPa,
  Z = 1.00003, Cp^r = 2.2e-4 J/(mol K)), where the central difference gave 2.2e-7 at h and 6.1e-7 at h / 2, which
  is noise, not truncation. The allowance is 4.5e-9 J/(mol K) there and negligible wherever Cp^r is of normal size.
- Sensitivity checked: Cp^r multiplied by (1 + 2e-6) in the comparison makes V019 fail at 2.0e-6.

**Worst deviations (limit 1e-6):**

| Check | Before, without PG | Before, with PG | After, with PG | After, without PG |
|---|---|---|---|---|
| Cp^r against dH^r/dT | 2.9e-7 | 1.905e-6 (fail) | 1.1e-9 | 1.1e-9 |
| ln phi and v derivatives | 4.5e-7 | 1.767e-6 (fail) | 4.51e-7 | 4.51e-7 |

The ln phi and v worst value, 4.51e-7, is the dP part, which this change does not touch.

## D84. Owner's rulings on D81 (2026-11-16): Tb grades without Wikidata; four Tb values from the papers; PG and MEA held (built by [Opus])

**Ruling 3: Wikidata is no longer a confirming source.** `generate_compounds.py` (`regrade_tb`) regrades every Tb
from a reference equation:
- "cross-checked" only where a cited paper or a NIST SRD value agrees: the NIST WebBook (SRD 69) Tboil rows of
  `data/components_check.md`. The grade vocabulary is still the three names of D37, so "cross-checked" is written
  as `verified` and "reference equation (CoolProp 8.0.0)" as `single source`. The label and the check are in each
  note: "graded: reference equation (CoolProp 8.0.0), cross-checked: NIST WebBook (NIST SRD 69) ..." or "... no
  cited paper or NIST SRD value to cross-check".
- Stay verified (NIST agrees): methane (111 K, +0.667 K, tolerance 2 K), ethane, propane, and water (IAPWS-95).
- Changed from verified to single source, 39: 1-butene, ammonia, argon, benzene, carbon monoxide, carbonyl sulfide,
  cyclohexane, cyclopentane, ethanol, ethylbenzene, ethylene, helium, hydrogen sulfide, hydrogen, isobutane,
  isobutene, isopentane, m-xylene, methanol, n-butane, n-decane, n-dodecane, n-heptane, n-hexane, n-nonane,
  n-octane, n-pentane, n-undecane, neopentane, nitrogen, nitrous oxide, o-xylene, oxygen, p-xylene, propylene
  glycol, propylene, R134a, sulfur dioxide, toluene.
- No validation outcome moved.

**Ruling 4: four Tb values from the papers already in the repository.** Each paper's own equation at 101.325 kPa
(`critical-overrides.csv`; test `test_normal_boiling_points_from_the_papers`):

| Compound | Tb, K | Paper and equation |
|---|---|---|
| n-C20 | 616.838 | Ambrose and Walton 1989, Table 1 Wagner (2.5, 5), with the paper's Tc, pc (the owner has not rechecked 616.838 K) |
| 1,3-butadiene | 268.747 | Scott et al. 1945, Eq. 4 |
| Methylcyclopentane | 344.962 (71.81 C) | Willingham et al. 1945, Table 3 Antoine (measured 15.0 to 72.6 C) |
| Methylcyclohexane | 374.084 (100.93 C) | Willingham et al. 1945, Table 3 Antoine (measured 25.6 to 101.8 C) |

**Ruling 2 (propylene glycol): built again, held again, for the owner.** With V019 fixed (D83), the IUPAC Tc and pc
pass every check, but the engine's own results with them, against the Eisenbach (2021) reference equation (CoolProp
8.0.0, class A) and against the previous constants, are worse:
- PR vapour pressure, deviation from Eisenbach, before / after: 350 K -7.3 % / +33.4 %; 400 K -0.6 % / +17.1 %;
  473.2 K +4.6 % / +2.4 %; 550 K +5.9 % / -7.5 %; 620 K +4.4 % / -14.5 %. With omega fixed at 0.7 Tc by the
  definition, PR's alpha function cannot follow the curve away from 0.7 Tc once Tc and pc are the measured ones.
- Liquid density of pure PG at 300 K, 1 bar (PR volume; PG has no COSTALD constants, so COSTALD does not apply):
  1173.26 before, 941.49 after; Eisenbach 1031.17 kg/m3 (+13.8 % before, -8.7 % after).
- PG / water 0.5 / 0.5 at 330 K, 1 bar (k_ij 0, water pairs wait for milestone 4): one liquid before; after, two
  dense phases, one labelled vapour at 902.7 kg/m3, vapour fraction 0.764. PG and water are miscible.
- k_ij: unchanged. Every PG pair has no source and is 0 (Chueh-Prausnitz covers hydrocarbon pairs only).
- Vc: the IUPAC transcription in the repository has no measured Vc for PG. The reference equation's Vc
  (224.2 cm3/mol, Eisenbach 2021 via CoolProp 8.0.0, class A, cited) would stay, labelled "from the reference
  equation", apart from the measured Tc and pc. It does not enter COSTALD or k_ij for PG today.

**Ruling 5 (MEA Cp from Herrig): held, two questions.**
- Herrig's Table D.1 temperature range is not in the repository, and the build needs one for every Cp.
- MEA carries HYSYS's heat of formation and entropy datum (R7, owner exceptions, D66), like the ten compounds of
  ruling A. With a Cp it would become complete and give H and S on the default basis, which contradicts "MEA stays
  refused for H and S". Either MEA is treated differently from the ten, or the rule for the default basis changes.

## D85. M3-10: TV and UV flashes, nested version (2026-11-16, [Opus]; tagged [Fable], run on Opus by the owner's ruling, as D67 for M3-4 to M3-6)

**Built** (`crates/flash/src/tv.rs`; THERMO-DESIGN 8.7): `flash_tv(pkg, T, V, z)`, `flash_uv(pkg, U, V, z)`,
`flash_volume_of`, `flash_internal_energy_of`, `VolumeFlash`, `VolumeFlashOptions`, `VolumeRoute`.
- **TV:** Brent in ln P on `ln v(T, P, z) - ln V_spec`. The bracket is found by steps of x4 in P from the
  ideal-gas estimate R T / V (or the guess) inside 1e-6 to 1e10 Pa. Brent narrows ln P to 1e-13, and the result is
  accepted at |v - V| < 1e-10 V (8.7).
  - A pure fluid below Tc with V between the saturated volumes is two-phase at P_sat(T), with the lever rule (8.6).
  - Where v(P) is too steep to resolve in ln P, the vapour fraction at T is solved for instead (Brent on beta with
    `flash_t_vf`, 8.5 step 5 with T in place of P). That happens in a narrow-boiling two-phase state, where ln v
    changes 3e4 times faster than ln P. Beta is bracketed by the PT flashes either side of the converged pressure,
    not 0 to 1: a dew point at beta = 1 may not exist in the pressure range.
- **UV:** Brent in T on u(T) at constant V, each evaluation a TV flash warm-started at the previous pressure. The
  bracket is found by steps of x1.15 inside 20 to 3000 K, as for PH. Brent narrows T to 1e-9 K, and the result is
  accepted at |u - U| < 1e-7 max(1, |U|) (the PH tolerance, D71).
  - A bracketing step that lands where the TV flash fails is retried with the square root of the step. This is
    the case inside a vapour-liquid-liquid region, where the two-phase flash is not single-valued.
- **Which volume:** the equation of state's, translated by the volume shift. It is the thermodynamic volume that
  u = h - P v uses. The reported liquid density of COSTALD is not used: it is a correlation laid over the EOS,
  with no Helmholtz energy behind it, so a UV balance on it would not be consistent.
- **Energy data:** UV refuses an incomplete compound (D81). TV needs no energy data and is allowed.
- **A bracket that loses its sign:** a root at a bracket end, where the warm-started flash's last digits flip the
  residual's sign between calls, takes the end with the smaller residual. The tolerance check still decides.

**Validation V041** (VALIDATION; `crates/flash/tests/tv.rs`), round trips PT -> TV -> PT and PT -> UV -> PT,
all within 1e-8:

| Set | States | Worst dT/T | Worst dP/P | Worst d beta |
|---|---|---|---|---|
| V027 grid, V023 C1/C2/C3 | 45 (7 two-phase) | 5.8e-12 | 5.1e-11 | 4.7e-11 |
| V027 grid, V025 C1/nC4 | 45 (16 two-phase) | 2.2e-12 | 3.2e-10 | 4.0e-11 |
| V027 grid, V018 lean gas | 45 (5 two-phase) | 1.6e-12 | 4.3e-11 | 3.2e-12 |
| V027 grid, pure propane | 45 | 9.9e-13 | 2.0e-9 | 0 |
| Random, CI (seed 20261116) | 100 (22 two-phase) | 3.5e-12 | 5.1e-9 | 3.3e-10 |
| Random, by hand | 1000 (285 two-phase) | 4.9e-12 | 1.0e-9 | 8.7e-11 |

Also tested:
- Pure propane in its two-phase region: P_sat and the lever-rule vapour fraction within 1e-12 (TV), 300 K within
  1e-8 (UV).
- The ideal-gas limit (methane, 600 K, 1 kPa) within 1e-4, as an independent reference.
- Refusals: a volume below the covolume, invalid inputs, MEA in UV.
- Determinism: the same bits twice.

**A fix found by M3-10, in M3-4 (`flash_t_vf`, `flash_p_vf`).** A saturation solution with an interior vapour
fraction is accepted only if the PT flash there agrees within 1e-6. Within 1e-6 of a saturation line the PT flash
can report the bulk phase alone. At 112.09 K, C1/C2/C3 0.8/0.15/0.05, vapour fractions 1e-12 and 1e-9 were
therefore rejected as "metastable" while 0 and 1e-6 were accepted. The bulk phase's vapour fraction (0 or 1) now
counts in the same 1e-6 comparison. No other test or validation case moved.

**Limit, for milestone 4.** TV and UV need v(P) single-valued at T. In a vapour-liquid-liquid region the two-phase
PT flash is not single-valued: its result depends on the start. A TV there can then return a different
two-phase state with the same volume, or the bracket fails. Cases found by the 1000-state run with the full PT
pool:
- n-hexane / methane / CO2 at 163 K: the PT flash gives one liquid at 2.83 MPa, and TV finds a two-phase state with
  the same v at 0.755 MPa.
- CO2 / propane / H2S / n-hexane / n-butane at 170 K: v(P) is discontinuous.
- n-hexane / ammonia / n-pentane / propylene glycol / hydrogen at 298 K (k_ij 0): v(P) is discontinuous.

The random test's pool is therefore the PT test's pool without CO2 and H2S, from 200 K. The three-phase flash
(M4-1) removes the limit; V041 is then rerun on the full pool.

**Not built:** the direct Newton version [M99] (8.7 allows it later, under the same tests); `flash.tv` and
`flash.uv` targets and case files in fs-validate; TV and UV in `solve` (vessels arrive with milestone 8).

## D86. Owner's rulings on D84 and D85: propylene glycol keeps its reference equation; MEA complete with Herrig's Cp; the grade names; PRs merged (owner, 2026-11-16; built by [Opus])

**Ruling 1: propylene glycol keeps the Eisenbach (2021) set** (Tc 674.0 K, pc 7.2918 MPa, omega 0.71956, all from
the one equation). This **replaces D81 ruling 2** (the IUPAC critical point). The IUPAC constants made the engine's
own PG results worse (D84):
- PR vapour pressure against Eisenbach: +33 % at 350 K and -14.5 % at 620 K, against -7 to +6 % before.
- Liquid density: -8.7 %, against +13.8 %.
- A spurious PG / water split.

What changed:
- The IUPAC Part 7 (676 K, 5.9 MPa) and VonNiederhausern 2000 (676.4 K, 5.941 MPa) values are cross-checks in the
  Tc and pc notes, with the 23 % pc gap. They are not data.
- Vc stays the reference equation's, labelled "from the reference equation (Eisenbach 2021), not measured".
- Omega is not fitted to the curve. A fitted-alpha option can be proposed for milestone 4.
- The held PG rows were dropped. Test `propylene_glycol_keeps_the_reference_equation` documents the set and the gap.
- The cross-check notes go through `critical-overrides.csv` rows with no value, which add a note to the cell's
  provenance and leave the value alone.

**Ruling 2: MEA is treated as the ten HYSYS-only compounds** (complete on the default basis, refused on the
literature basis). This replaces "MEA stays refused for H and S".
- Label: "Cp from Herrig 2018, Hf and S from HYSYS (owner exception)".
- **Provisional Cp range 283.7 to 675 K** (Herrig's EOS validity), to be set exactly from Table D.1, p. 247.
  Outside it, Cp, H and S are refused: new `strict_range` key in `[cp_ig]`, `Compound::cp_ig_strict`, and
  `ThermoError::OutOfRange`: "Monoethanolamine: the ideal-gas heat capacity is valid from 283.7 to 675 K only
  (provisional range, D86); heat capacity, enthalpy and entropy are refused at 700.00 K".
- **The Cp form, for the owner to confirm against Table D.1.** The transcription gives c0 = 3.0, v1 = 13.7,
  u1 = 970 K, v2 = 11.1, u2 = 3380 K. It is stored as cp0/R = **1 + c0** + sum of the Planck-Einstein terms
  (c0 = 4.0 in the data file). c0 is read as the coefficient of ln(tau) in the ideal part of the Helmholtz energy,
  as in Herrig's family of equations.
  - Physics: with c0 as cp0/R the low-temperature limit would be 3 R, below the 4 R of any nonlinear molecule.
  - HYSYS's vapour Cp at 0.01 kPa (R8, test reference, D25), 25 / 100 / 175 / 250 / 300 C, with 1 + c0:
    -0.40 / +2.16 / +2.09 / +1.46 / +1.10 %. With c0 alone: -10.3 / -6.3 / -5.3 / -5.3 / -5.3 %.
- Test: `monoethanolamine_cp_from_herrig` (HYSYS within 2.5 %, limit above 4 R, default basis gives H and S,
  literature basis refused, 250 K and 700 K refused).
- The incomplete tier is now eight compounds. The tests that used MEA as the incomplete example use sulfolane.
- **Found on the way (k_ij 0 for water pairs until milestone 4):** water / sulfolane 0.9 / 0.1 at 300 K, 10 bar
  and at 330 K, 1 bar splits into two liquids, one labelled vapour (vapour fraction 0.20 and 0.26). The two are
  miscible. TV is refused inside that split (the D85 limit). Same kind of finding as PG / water (D84).

**Ruling 3: the three grade names of D37 stay**; the note carries the detail (as D84 did).

**Ruling 4: PRs #13 and #14 merged** (merge commits, no squash, no branch deleted), using the gh login on this
machine.
- **#13** (`ccr-d396df58-1kc1iz`, M3-5, D74):
  - Before: targets main, MERGEABLE / CLEAN; all 20 checks on 4d00e24 passed (two runs, each fmt, clippy, test on
    ubuntu-latest, ubuntu-24.04-arm, macos-latest and windows-latest, validate, data-checks, wasm, wasm-test). It
    closes no milestone and loosens no tolerance.
  - Merge commit **cceb768**. CI on main (run 43822606804): all 10 jobs passed, four platforms.
- **#14** (`claude/new-session-axesba`, D75 to D85):
  - Before: targets main, MERGEABLE / CLEAN; the pull-request run on 66681df passed all 7 jobs (run 43822516173).
  - It changes how checks are made: D83 (V019 by Richardson, with a rounding allowance on the Cp difference) and
    D77 (V020's pure-limit identity). So the owner's CI rule applied, and a manual all-platform run was made first:
    workflow_dispatch run 43822627514 on 66681df, all 10 jobs passed, four platforms.
  - Merge commit **f2f8fd6**. CI on main (run 43823059284): all 10 jobs passed, four platforms.

**CI minutes, measured (corrects D80's assumptions).** Real job times on these runs are far below the estimate:
- test: macOS 0.6 to 2.0 min, Windows 2.2 to 2.5 min, arm and ubuntu about 1 min;
- the other jobs: under 1 min each.

Billed per job, rounded up, with macOS at x10 and Windows at x2: a full run is about 25 to 36 minutes, not 80, and
10 to 20 of them are macOS. A pull-request run is about 8 minutes, not 21. D80's ratio (about a quarter) holds.

## D87. M3-8: the determinism hash, native and wasm in CI (2026-11-16, [Opus])

**Built** (ARCHITECTURE section 8):
- `fs_validation::determinism` (`crates/validation/src/determinism.rs`): FNV-1a 64-bit over, in case order, each
  case's label and target, then each output's key and `f64::to_bits` (little-endian) in key order. Outputs are a
  `BTreeMap`. A refused target hashes its message, a target not built yet its task. Expected values and
  tolerances are not hashed: they are inputs.
- The FNV-1a implementation is tested on the algorithm's published vectors ("", "a", "foobar").
- `cargo run -p fs-validation -- --write-hash` writes `validation/determinism.hash`.
- Test `crates/validation/tests/determinism.rs` compares with the file, runs twice in one process and once on a
  second thread (native; wasm32-wasip1 has no threads). `FS_VALIDATION_ROOT` overrides the repository root for a
  WASI runner that maps it elsewhere.
- **CI** (`.github/workflows/ci.yml`): the `test` job runs the test with the workspace and again with
  `--nocapture`, so each of the four native platforms prints its hash. The `wasm-test` job runs it on
  wasm32-wasip1 under Node's WASI.

**The hash:** `26931b4453f10f34`, over 204 cases and 14,314 output numbers.
- Windows x86-64 (this machine): matches, also on the second run and the second thread.
- Linux x86-64 and aarch64, macOS, wasm32: CI (recorded in STATUS when it runs).
- wasm32 cannot be run on this Windows machine: Node's WASI on Windows does not implement directory reads
  (`fd_readdir`, os error 52), which loading the case files needs. The wasm32 build compiles here, and CI's
  wasm-test job runs on Linux.

**Maintenance rule.** Any change of an output number changes the hash. The commit that changes it must rewrite
the file with `--write-hash`, and say so in its D-entry. A hash that differs on one platform only is a determinism
defect: it is fixed, never re-recorded.

**Milestone 3** has no required task left after M3-8 (M3-11 runs only if profiling asks for it). So the PR with
M3-8 closes the milestone: a manual all-platform run is made before it is merged (owner's CI rule, D80).

## D88. Owner's rulings on D86 and D87: a misprint in Herrig's Table D.1; water-pair splits warned; milestone 3 (owner, 2026-11-16; built by [Opus])

**Ruling 1: MEA's ideal-gas Cp is cp0/R = 4.0 plus the two Planck-Einstein terms of Table D.1.** A misprint in the
source is recorded, as the Nishiumi and PR kappa misprints were:
- Herrig 2018 (Dissertation, Ruhr-Universitat Bochum; hss-opus docId 6284), Eq. 5.14 (p. 103), has the form of
  Eq. 3.37 (p. 18): a1 + a2 tau + ln delta + (c0 - 1) ln tau + sum v_k ln[1 - exp(-u_k tau / Tc)].
- Differentiating gives cp0/R = c0 + the Planck-Einstein terms (Eq. 3.36, p. 17). The text calls c0 the
  low-temperature limit of cp0/R.
- Table D.1 (p. 247) prints c0 = 3.0. That gives cp0/R = 3 at low T, which is impossible for a nonlinear molecule
  (4 by p. 17).
- **Checked here** (`data/tools/herrig_mea.py`, standard library, analytic derivatives of the owner's
  transcription of the residual part):
  - The reference state is h = 0, s = 0 for the saturated liquid at the normal boiling point, solved as
    Psat = 101.325 kPa at 443.564075 K. The text rounds it to 443.564 K. Taken literally, 443.564 K misses Table
    D.1 by 4e-6 (a1) and 3e-6 (a2); a1 changes by 5e-6 per 1e-4 K there.
  - With c0 = 4.0 (a ln tau coefficient of 3.0), a1 and a2 come out as -1.0371130462 and 3.7839413218, Table
    D.1's values to all ten printed digits.
  - With the printed 3.0 they miss by 0.59 and 0.66.
  - The saturated liquid density is 14.4988 mol/dm3 (Table 5.6: 14.499).
- So the equation was evaluated with c0 = 4.0; the table's 3.0 is a misprint, or lists c0 - 1. Not checked: no
  second source for MEA's ideal-gas Cp exists (CoolProp 8.0.0 has no MEA).
- Range 283.7 to 675 K, up to 9 MPa (p. 103). Cp, H and S are refused outside it (strict range, D86). "Provisional"
  is dropped from the notes and from the error text.
- Tests:
  - `test_herrig_mea.py`: cp0(298.15 K) = 83.81 J/(mol K) (R = 8.3144598) to 0.01; a1 and a2 recomputed to 1e-6;
    the printed c0 misses by more than 0.5.
  - `monoethanolamine_cp_from_herrig` (Rust): 83.81 to 0.01, HYSYS within 2.5 %, the refusals.

**Ruling 2: water-pair splits are warned, k_ij untouched.**
- `fs_flash::stream_props` (and the energy-free path) adds "water / <compound>: water pair k_ij not available; a
  liquid split may be false (two dense phases; the one with the larger Z is labelled vapour, D88)". It does so to
  a result with water and propylene glycol or sulfolane whose two phases are both dense (Z < 0.3).
- Test `water_pair_split_warned`: water / sulfolane 0.9 / 0.1 at 300 K, 10 bar and at 330 K, 1 bar split and warn.
  A single liquid does not warn.
- PG / water at 330 K, 1 bar is one liquid with the shipped Eisenbach constants. The split of D84 came from the
  IUPAC set, which is not shipped (D86).
- **Proposal:** extend the list to the other water-miscible compounds in the database: methanol, ethanol, MEA and
  MDEA.
- **How the label is chosen now:** a two-phase PT flash calls the phase with the larger compressibility factor Z
  "vapour", the other "liquid" (THERMO-DESIGN 8.2 step 6; 4.5 rule 3, "a phase from a converged two-phase flash
  keeps the label the flash gave it"). Two liquids are therefore reported as "vapour" (the lighter, about
  900 kg/m3 here) and "liquid". The phase identification parameter of 4.5 rules 1 and 2 is used only for a single
  phase.
- **Proposed fix (M4-8, for the owner to rule; nothing changed before milestone 4):**
  - Label each phase of a two-phase result by the phase identification parameter, as a single phase is (rules 1
    and 2 of 4.5).
  - Two liquid-like phases are then liquid1 and liquid2 (the contract has these keys), and the vapour-fraction
    key stays 0.
  - A vapour-liquid pair keeps today's labels, since the larger Z is the vapour-like one there.
  - The three-phase flash of M4-1 needs the same rule.
- **New milestone 4 task M4-7:** water-pair k_ij from a class A source (STATUS).

**Ruling 3: M3-8 is finished.** The PR with D86 to D88 closes milestone 3. A manual all-platform run is made first
and shown to the owner. If it and the PR's CI pass, the PR is merged as a merge commit (owner's authorisation),
and STATUS marks milestone 3 closed (M3-11 open, only if profiling asks).

**Ruling 4:** M4-0 (tagged [Fable]) waits for the owner's choice of model.

## D89. No GitHub runs; every check local on Windows, wasm32 under wasmtime (owner's ruling, 2026-11-16; amends D80)

**Why.** Billing. The repository stays private.

**Changed.**
- `.github/workflows/ci.yml` starts only on a manual run (`workflow_dispatch`). The `push` and `pull_request`
  triggers are removed, and the test matrix is the four platforms on every (manual) run. **No run is started unless
  the owner asks for one in so many words.**
- **Before each commit, locally on Windows x86-64:**
  - `cargo fmt --all -- --check`;
  - `cargo clippy --workspace --all-targets --locked -- -D warnings`;
  - `cargo test --workspace --locked`, which includes the determinism test against `validation/determinism.hash`;
  - `cargo run -p fs-validation --bin fs-validate --locked -- --check`;
  - `python -m unittest discover -s data/tools -p "test_*.py"`.
- **wasm32, locally:** build the wasm targets, then run the wasm tests and the determinism hash on wasm32-wasip1
  under wasmtime. The hash must equal the native Windows hash. Wasmtime replaces Node's WASI here, because Node's
  WASI on Windows cannot read directories (D87).
  - **Set up 2026-11-16, with the owner's approval.** The `wasm32-wasip1` target was already installed.
  - Wasmtime **v50.0.1** (c307ec81d, 2026-10-29) is the Bytecode Alliance's official Windows release zip, unpacked
    to `~/tools/wasmtime-v50.0.1-x86_64-windows`. winget could not reach its source (0x80072efd), so the release
    asset came through `gh release download`. There is no installer and no service.
  - First run: the 58 wasm library tests pass, and the determinism hash on wasm32 is **26931b4453f10f34**, equal
    to native Windows.
- **One command for all of it:** `tools/check-local.sh` (Git Bash) runs fmt, clippy, the native tests, the
  validation check, the data tests, the wasm32-unknown-unknown build, and under wasmtime the wasm tests and the
  determinism hash. It runs before every commit.
- **Unchecked from now on:** macOS and Linux arm64 (and Linux x86-64, except through the same Rust code as on
  Windows). Their last check is the hash 26931b4453f10f34 on all five targets, run 43826963288 (D88), and the
  push run of the PR #15 merge, run 43827507985 on 986c283, the last GitHub run: all 10 jobs passed, and the
  same hash on all five targets.
- PRs are merged by the assistant after the local checks pass (the owner's merge authorisation stands).

**M4-0 on Opus (owner's ruling).** M4-0 is tagged [Fable] and runs on Opus by the owner's ruling, as D67 ruled for
M3-4 to M3-6. It works in small steps: the design is proposed section by section, and every real choice (water k_ij
strategy, hydrate model, free-water mode) stops for the owner's ruling. M4-1 does not start before the owner
approves the design.

## D90. M4-0 step 1: water k_ij and water alpha (owner's rulings and digest 2026-11-16 v2; built by [Opus])

M4-0 is tagged [Fable] and runs on Opus by the owner's ruling (D89), section by section.

**Strategy (ruling 1):** option A, one constant k_ij per water pair, the same in every phase. Option D (CPA) comes
later as a separate package. B is rejected as the default (phase-dependent k_ij make the stability analysis
inconsistent), and C is rejected (Kabadi-Danner was fitted for SRK). THERMO-DESIGN section 9 records the design.

**Water alpha (ruling 2):** the default stays PR1980 with the 0.85 Tc switch (D71).
- SW92 Eq. 9 (Soreide and Whitson, Fluid Phase Equilib. 77 (1992) 217-240, p. 221) claims 0.2 % on the water vapour
  pressure from 15 to 325 C. Against IAPWS-95 it is -10.6 % at 15 C, -7.5 % at 25 C and -2.7 % at 50 C (within
  0.6 % above 75 C); PR1980 gives -2.4 %, -1.9 % and -0.87 % (owner's session, SW92 Table 3 constants).
- No coefficients of Eq. 9's form meet 0.2 % (best 1.9 %), so it is an over-statement, not a proven misprint.
- **The engine's own numbers** (database constants, IAPWS-IF97 Region 4 as reference; test
  `water_vapour_pressure_by_alpha`), PR1980 / SW92:
  - 0.01 C: -2.98 / -16.76 %
  - 15 C: -2.08 / -10.44 %
  - 25 C: -1.58 / -7.38 %
  - 50 C: -0.63 / -2.63 %
  - 75 C: -0.05 / -0.49 %
  - 100 C: +0.22 / +0.28 %
  - 150 C: +0.09 / +0.23 %
  - 200 C: -0.61 / -0.20 %
  - 250 C: -1.56 / -0.31 %
  - 300 C: +1.51 / +0.02 %
  - 325 C: +1.42 / +0.24 %
  - PR1980 switches to the general m at 0.85 Tc (277 C), hence the step between 250 and 300 C.

**Default water k_ij (ruling 3)**, `fs_thermo::WaterKij::Engine`:
- **The engine's fit** (`fs_validation::water_content`, `fit-water-kij` binary): its database constants, the PR1980
  alpha and its two-phase PT flash, least squares in ln y_w. Data: `validation/literature/water-content/
  water_content_data.csv`, the owner's transcription (532 rows, one excluded) of the papers SW92 Table 6 lists.
- The feed of each point lies between the measured water content and pure water (1 - f (1 - y), f = 0.5 down to
  0.01). On a first try with f = 0.5 only, 15 water-rich n-butane gas points were single vapour, correctly, and the
  fit missed the owner's by 0.013. With the feed fixed, every point solves.

| Pair | Engine | Owner | Data | AAD | Bias | Worst |
|---|---|---|---|---|---|---|
| methane | 0.4977 | 0.4977 | Olds, Sage and Lacey 1942, Table II (123) | 2.56 % | -0.65 % | -9.8 % |
| ethane | 0.4888 | 0.4888 | Reamer, Olds, Sage and Lacey 1943, Table II (130) | 4.90 % | +0.15 % | -25.5 % |
| propane | 0.5339 | 0.5339 | Kobayashi and Katz 1953, Table V (135) | 5.20 % | +0.88 % | -18.5 % |
| n-butane | 0.5380 | 0.5380 | Reamer, Sage and Lacey 1952, Table I (143) | 8.86 % | +0.06 % | -34.2 % |

- All four agree with the owner's values to four decimals (rule: 0.003).
- Shipped with the label "fitted to <paper, table> by the engine, D90" (`KijSource::WaterFitted`).
- AAD and bias are with the shipped (rounded) k. **Validation V042** (target `flash.water_content`, 4 case files from
  `validation/tools/make_cases_m4.py`) checks:
  - k against the owner's within 0.003;
  - AAD within 0.01 and bias within 0.05 of the owner's session. The bias moves with the rounding of k: n-butane
    0.057 against 0.07;
  - every point solved.
- **N2, CO2, H2S:** SW92 Table 5 (0.4778, 0.1896) and Eq. 17 (0.19031 - 0.05965 T / 373.2 K, SW92 Table 3's
  Tc,H2S). **Other hydrocarbons:** 0.5 (SW92 p. 236). These carry "SW92 k_NA with the PR1980 alpha: provisional,
  refit pending". The earlier rule "never combine SW92 k_ij with another alpha" is replaced until they are refit.
- Water with every other compound: 0, "water pair k_ij not available (milestone 4, task M4-7)".
- `solve` lists each water pair's k_ij and source in its messages.

**SW92 option (ruling 4):** `WaterAlpha::SW92` (Eq. 9 with SW92 Table 3 Tc 647.3 K inside Tr; a_c keeps the database
constants), with `WaterKij::SoreideWhitson1992` (Table 5 for every listed pair).
- A stream with water below 75 C under it carries "SW92 water alpha underpredicts water vapour pressure below 75 C
  (-7.5 % at 25 C)" (test `sw92_option_warns_below_75_c`).
- The validation option name is "SW92".

**Later (ruling 5):** SW92's two-k_ij version (k_AQ in the aqueous phase) as an option only, labelled
thermodynamically inconsistent. Not in M4-1. No brine now.

**Report before M4-1 (ruling 6):**
- **V030:** no HYSYS value for V030 exists in the repository. Its references are the Raoult estimate 0.00369 and
  DWSIM's 0.003698, and benchmark 04's file holds only the old engine's own provisional numbers. V030 also needs the
  three-phase flash (M4-1).
- **Proxy until M4-1** (test `v030_conditions_methane_binary`): methane / water at V030's 313.15 K and 2.0 MPa
  gives y_w 0.003933 with the default set (+6.6 % against Raoult) and 0.003821 with the SW92 option (+3.6 %); the
  limit is 10 %.
- **Water vapour pressure:** the table above.
- A HYSYS readout of benchmark 04 (gas water content, three phases) would make V030 a parity case. For the owner
  to request if wanted.

**Limits (ruling 7):**
- The water-content data start at 37.8 C. Below that (hydrate and dew-point conditions) the k_ij are extrapolated,
  and the error is set mainly by the water alpha (PR1980: -1.6 % on the vapour pressure at 25 C).
- Gas solubility in water is not fitted and stays poor with one k_ij.
- The N2, CO2 and H2S k_ij are not checked by the owner session (no primary data here).
- AAD is against the papers' smoothed tables, not raw points.

**Determinism:** V042 adds outputs, so `validation/determinism.hash` is rewritten (D87's rule): native Windows and
wasm32 under wasmtime agree on the new value.

## D91. M4-0 step 2: phase labels by the phase identification parameter, L2 (owner's ruling, 2026-11-16; built by [Opus]; closes D88's labelling question)

**Amended 2026-12-23 by D163 (with D170), by the M5 coordinator under the owner's delegation; the owner has been told.** Of
several phases only the loosest packed can be the vapour, and a phase above its critical temperature is a gas, beside a
liquid and alone. Below it the ruling stands.

**Ruling (L2):** every phase, in one-, two- and three-phase results, is labelled on its own by THERMO-DESIGN 4.5
rules 1 and 2.
- Liquid-like phases are liquid1 (hydrocarbon-rich) and liquid2 (aqueous: water mole fraction above 0.5, else the
  denser).
- At most one vapour. Of two vapour-like phases the denser becomes liquid1, with a note naming both densities.
- vapourFraction is the vapour phase's fraction, 0 for a liquid-liquid split, and every phase's fraction is
  reported.
- Every V-case and benchmark is rerun before shipping: labels may change, numbers may not.

**Built for the two-phase results that exist now:**
- `fs_flash::stream_props` (and the energy-free path) gives each phase of a multi-phase result the label of
  `phase_label_with` at its own composition and the root the flash used. When it differs from the flash's, a note
  says so: "phase k of the flash (Vapour by the larger Z) is reported as Liquid by the phase identification
  parameter (D91)". The two-vapour rule adds "two vapour-like phases: labelled by density, vapour ... kg/m3 and
  liquid ... kg/m3".
- `solve` keys the liquids: liquid2 is the aqueous one, liquid1 the other.
- The D88 warning now reads "...two dense phases; labelled by the phase identification parameter, D88, D91".
- **The flash itself is unchanged:** `flash_pt` keeps its internal split (8.2 step 6, the larger Z as vapour), which
  K-values, warm starts and the energy and volume flashes use. So does each phase's property set: Z reported, and
  the liquid density method (COSTALD) applied to the phase the flash called liquid. That is why no number moves.
  **Ruled (D99):** a relabelled phase gets the properties of its new label (liquid density method and Z not reported
  for a liquid; Z reported for a vapour), built in M4-1.

**Rerun (every V-case, every benchmark, every test):**
- Validation: 208 cases, report unchanged, determinism hash unchanged (8f8d346d1f3b7f9a). It covers every output's
  key and bits, so no `flash.stream` output was relabelled and no number moved.
- Phases relabelled, listed by instrumenting the label code over the whole validation run and every fs-api and
  fs-flash test:
  - **none** in any validation case;
  - **none** in benchmarks 01, 02, 03 and 05, so their outputs are unchanged;
  - only the water / sulfolane 0.9 / 0.1 splits of the D88 test, at 300 K, 10 bar (1309.9 kg/m3 phase) and at
    330 K, 1 bar (1181.7 kg/m3): "vapour" to liquid, as intended.
- The two-vapour-like case occurs nowhere in the cases and tests.
- **No number moved.**

**Tests:**
- `water_pair_split_warned` now asserts both reported labels are liquid, with the note.
- `two_liquids_keyed_liquid1_and_liquid2` (`crates/api/tests/incomplete.rs`): vapourFraction 0, no vapour key, and
  liquid2 has a water fraction above 0.5 and above liquid1's. The fractions sum to 1.

The three-phase flash (M4-1) uses the same rule.

## D92. DECISIONS-INDEX.md; Graphify under review (owner's ruling, 2026-11-16; [Opus])

- `docs/DECISIONS-INDEX.md`: one line per D-number with its title and line in DECISIONS.md, written by
  `tools/decisions_index.py`. It is regenerated whenever a D-entry is added. Sessions read the index, then
  DECISIONS.md by section (about 9.5 KB against 214 KB).
- **Graphify** (github.com/safishamsi/graphify, now Graphify-Labs/graphify, Apache-2.0): under review, not
  installed.
  - The README names the official PyPI package `graphifyy` (double y) and says other `graphify*` packages are not
    affiliated. PyPI's `graphifyy` record links to github.com/Graphify-Labs/graphify. Latest 0.9.111 (2026-11-15).
  - **Proposed pin: 0.9.100** (2026-11-01, wheel sha256 64c5ed6f2dcc8c28b6a96c87023851c1644c16f55a87f45dbc9127119eb6e769),
    the newest release at least 14 days old.
  - The README says code is parsed locally with tree-sitter (no model, nothing leaves the machine). A "semantic
    pass" over docs, PDFs and media uses the assistant's model or a configured API key. Its default output folder
    is `graphify-out/`.
  - `graphify install --project` writes hooks into the project's `.claude/` files, and the plain install writes
    them user-wide. Neither is the ruled `.claude/settings.local.json`, so the hook would be added there by hand.
  - Waiting for the owner's full rules (the message arrived cut off) and approval before installing.

**D92 addendum: Graphify trial (owner's rules for the whole project, 2026-11-16).**
- **Tool:** graphifyy 0.9.111 (the owner's install, for his user; package checked against Graphify-Labs/graphify).
  No upgrade without the owner.
- **Code only:** built with `graphify extract . --code-only` under `GRAPHIFY_BACKEND=none`, with Claude Code's
  `ANTHROPIC_BASE_URL` removed from that command's environment. Never `/graphify .` or a full extract.
  - Checked in the installed package: its network code is only in its LLM module and its URL-fetch helper
    (`graphify add`). `GRAPHIFY_BACKEND=none` skips every LLM call. The "Cloud" message is printed text, and
    query logging is off by default.
- **Local only, not committed** (`.git/info/exclude`): `graphify-out/`, `.graphifyignore`,
  `.claude/skills/graphify/`, `.claude/settings.json` (its hooks), `.claude/CLAUDE.md` and the root `CLAUDE.md`
  (its section).
  - None of them was tracked, so nothing had to be moved to `settings.local.json`; `git status` is clean.
  - `.graphifyignore` excludes PDFs, `data/literature/`, the compound data, `validation/literature/`, `hysys/`,
    `reference/`, `fluids/` and `cases/`, the top-level `reference/`, `docs/` and `target/`.
- **The graph:** 111 code files, 1,973 nodes, 4,906 edges, 92 communities, built in 11.6 s. The support session reads
  `../flowstead-engine/graphify-out/graph.json` read-only.
- **Measurement**, one task ("where is the water-pair k_ij set, and what calls `database_kij`"):
  - `graphify query`: 4,877 characters, about 1,220 tokens. It listed the k_ij functions and the test callers but
    missed the two production callers, `fs_api` (lib.rs:143) and `fs_validation` (targets.rs:978). Their calls
    through the crate path `fs_thermo::database_kij(...)` are not resolved across crates.
  - grep plus two targeted reads: 4,932 characters, about 1,230 tokens, all six call sites.
  - **No saving on this task, and a less complete answer.**
  - The installed hooks add a graphify nudge to every Bash, Grep, Read and Glob call, which is a cost on every
    turn. For the owner to decide whether to keep it.

## D93. M4-0 step 3: free-water mode, F2 (owner's ruling, 2026-11-16; design by [Opus]; tagged [Fable], run on Opus)

The ruled design is in THERMO-DESIGN section 9 ("Free-water mode"); built and tested in M4-2.
- **F2:** the rigorous three-phase flash is the default. `WaterHandling::FreeWater` is a named option: the aqueous
  phase is pure water, its fugacity that of pure liquid water from the same EOS at T, P, and water distributes
  between the vapour and the hydrocarbon liquid by the EOS.
- **Every free-water result carries the note** "free-water mode: aqueous phase taken as pure water; dissolved gas
  not computed". The dissolved gas in the aqueous phase is reported as not calculated, never 0.
- **Refused** when the feed holds a hydrophilic compound, with the reason and a pointer to the rigorous flash. The
  set:
  - in the database: methanol, ethanol, propylene glycol, MEA, MDEA, sulfolane, ammonia;
  - once in the database: EG, DEG, TEG, DEA.
- **Warned, not refused,** with CO2 or H2S present: "CO2/H2S dissolve in water; free-water mode ignores it; use the
  rigorous flash for sour systems". **SO2: refused** (owner's ruling, D99), with the reason "SO2 dissolves in and
  reacts with water; free-water mode ignores it, and the EOS has no reaction either, so the rigorous flash is also
  approximate".
- **Refused** when pure liquid water does not exist at (T, P): above water's Tc, or no liquid root for pure water.
  Never a silent fallback.
- **Test (M4-2):**
  - Equal to the rigorous result in the limit of zero hydrocarbon solubility in water. The limit is set by raising
    the water-hydrocarbon k_ij (the shipped value, then 0.7 to 0.99) in both modes.
  - Every gap (water contents relative, phase amounts absolute) must stay below 10 times the rigorous aqueous
    phase's non-water fraction s, and below 1e-8 once s < 1e-9.
  - Water fugacities equal pure liquid water's within 1e-10 in ln f.
  - Reported, not judged: the free-water / rigorous gap for one sweet gas (V030's feed) and one sour gas (V030's
    with 10 % CO2 and 5 % H2S).

## D94. Graphify removed; token rules (owner's rulings, 2026-11-16; [Opus])

- **Graphify removed** (the D92 measurement showed no saving). `graphify uninstall --purge` removed `graphify-out/`
  and emptied the hooks in `.claude/settings.json`. Its leftovers were deleted: `.claude/CLAUDE.md` (the graphify
  section only), `.claude/skills/graphify/`, `.claude/settings.json` (empty hook lists only),
  `.claude/settings.json.graphify-bak` and `.graphifyignore`. Their lines left `.git/info/exclude`.
  - Nothing was ever tracked by git; `git status` is clean.
  - `.claude/` holds only `settings.local.json`, the owner's allow rule.
  - The `graphifyy` package stays installed for now.
- **Token rules from now on** (docs/STATUS.md, "Working rules"):
  - One task per session, with a handoff in STATUS at the end of each task (done, next, open questions).
  - Tests in quiet mode, reporting totals and failures only.
  - DECISIONS.md read by section through docs/DECISIONS-INDEX.md (D92), never whole.
  - Reports with results, failures and questions only.
  - Mechanical tasks flagged at their start, so the owner can pick a cheaper model or lower effort.

## D95. M4-0 step 4: water dew point and frost point (owner's rulings and digest 2026-11-16 v3, 2026-11-16; design by [Opus]; tagged [Fable], run on Opus)

The ruled design is in THERMO-DESIGN section 9 ("Water dew point"); built in M4-3.
- **Method W1:** the aqueous trial phase of the stability test is minimised from a pure-water start, not fixed at
  pure water, so the dissolved CO2 and H2S of a sour gas count. The dew T is where the minimised tm reaches 0, by
  Brent in T bracketed from the Raoult estimate.
  - Free-water mode: `y_w phi_w^V P = f_w` of pure liquid water (D93), with its guards (hydrophilic refusal,
    CO2/H2S warning).
- **Below 0 C, B1 and B2 together:**
  - B1, against metastable subcooled liquid water, with its note.
  - B2, the frost point against ice Ih, beside it, with its note.
  - `f_ice = p_subl(T) phi_sat(T) exp(int v_ice dp / RT)`, the Poynting term kept, phi_sat from the engine's EOS.
- **Ice data** (free IAPWS releases, class A, cited; transcription `validation/literature/ice/ICE-NOTES.md`, the
  owner's check script `validation/literature/owner-tools/ice_check.py`):
  - R14-08(2011) Eq. 6, the sublimation pressure (50 to 273.16 K);
  - R10-06(2009) Eq. 1 with Table 2, the ice Gibbs energy, with v_ice = dg/dp.
  - Owner-session checks: the release verification values reproduced to every printed digit, and the sublimation
    pressure re-derived from g_ice = g_vapour (IAPWS-95) within 0.007 % from 200 to 273 K.
- **Specifications:**
  - dew T at P (primary), dew P at T;
  - the saturated water content as a mole fraction, in mg/Sm3 (15 C, 101.325 kPa, ISO 13443) and in lb/MMscf
    (60 F, 14.696 psia);
  - every output names its reference, and V_std is computed as R T_ref / P_ref.
- **Validation:**
  - the V042 dew-T round trip (a consistency check, not independent);
  - the ice release values and the Gibbs-equality check at 233.15 and 263.15 K;
  - a HYSYS readout (test reference only, D25), its request drafted for the owner's approval before it is added
    to HYSYS_REQUESTS;
  - **limit:** no independent water-content data below 37.8 C yet (Chapoy et al. 2003 and Chapoy et al.,
    Ind. Eng. Chem. Res., expected from the owner).

## D96. Independent low-temperature test of the water k_ij, V043 (owner's digest 2026-11-16 v4; built by [Opus])

- **Data** (`validation/literature/water-content/lowT_data.csv`, the owner's transcription; the owner's script
  `validation/literature/owner-tools/lowT_check.py`), not used in the fit:
  - Mohammadi et al. 2004, Tables 8 and 9 (methane 17, ethane 5; 283 to 313 K, 0.5 to 3 MPa);
  - Chapoy et al. 2003, Table 4 (39 methane VLE rows).
- **V043**, target `flash.water_content`, shipped k_ij and PR1980 alpha, cases from `validation/tools/make_cases_m4.py`:

| Set | Points | Engine AAD | Engine bias | Owner session |
|---|---|---|---|---|
| Mohammadi 2004, methane | 17 | 1.73 % | -1.12 % | 1.73 %, -1.12 % |
| Mohammadi 2004, ethane | 5 | 3.73 % | -3.27 % | 3.73 %, -3.27 % |
| Chapoy 2003, methane near 1 MPa | 8 | | -4.35 % (mean) | -4.4 % (mean) |

- **Chapoy 2003 rows above 5 MPa excluded, with the reason:** their enhancement factor y P / P_sat is 0.52 to 0.99 at
  283 to 298 K, where values above 1 are expected (Olds 1942 at 310.93 K: 1.34 to 4.34). So they look low. Excluded,
  not proven wrong; a second high-pressure low-T source is needed. The rows the paper marks as hydrate-vapour
  equilibrium are not VLE and are not in the file.
- **Limit:** below 37.8 C the water k_ij are validated only up to about 3 MPa. Water content at high pressure and low
  temperature (hydrate conditions) has no accepted independent data yet.
- The determinism hash is rewritten for the new outputs (D87's rule).

## D97. M4-0 step 5: hydrates, H1 with the Munck, Skjold-Jorgensen and Rasmussen (1988) set; R13 added (owner's rulings, 2026-11-16; design by [Opus]; tagged [Fable], run on Opus)

The ruled design is in THERMO-DESIGN section 9 ("Hydrate design"); built in M4-4.
- **H1:** van der Waals-Platteeuw with [MSR88] as one set (reference properties and Langmuir constants from that
  paper only). The design notes that the set was fitted with its own gas-fugacity model, so PR may shift results.
- **sI and sII;** sH left out with a note. A known sH former present is treated as a non-former, with the warning
  "sH formers present; hydrate temperature may be underpredicted". The proposed sH-former list is in the design, to
  be confirmed against a cited source before M4-4.
- **Water side:**
  - above 0 C, `ln a_w` from the EOS aqueous phase (W1);
  - free-water mode, a_w = 1;
  - below 0 C, [MSR88]'s own ice reference. The IAPWS ice data serve the frost point only.
- **Inhibitors (I1):** refused with the reason until M4-7. No silent correlation; Hammerschmidt only later, as a
  labelled estimate, if ruled.
- **Outputs:** formation T at P and P at T, the structure, the formers, the cage occupancies, and the note "assumes
  free water present".
- **Validation V044:** Deaton and Frost (1946) data from the owner's digest (awaited), identities, R13 Part 3.
- **R13** (HYSYS_REQUESTS), approved with changes and added:
  - gas (a) is V018's lean gas;
  - the sour gas is (a) with CO2 0.10 and H2S 0.05, the hydrocarbons scaled to 0.84;
  - V030's gas at 7 MPa only, the case with hydrocarbon liquid;
  - Part 3, HYSYS's hydrate formation T and type for (a) and the sour gas at 1, 3, 7 and 10 MPa.

## D98. Hydrate data and a misprint in Munck et al. 1988; M4-0 design approved (owner's digest 2026-11-16 v5 and rulings; recorded by [Opus])

**Data** (`validation/literature/hydrate/`; the owner's scripts in `validation/literature/owner-tools/`):
- [MSR88] Munck, Skjold-Jorgensen and Rasmussen, Chem. Eng. Sci. 43 (1988) 2661: Eq. 9, Eq. 4 (C = (A/T) exp(B/T), A
  in K/atm, fugacity in atm), Table 1 (cavities per water), Table 3 (reference properties), Table 6 (A, B for C1, C2,
  C3, iC4, C4, N2, CO2, H2S), Table 7 (their SRK water k_ij, reference only). Transcribed in HYDRATE-NOTES.md.
- Deaton and Frost 1946, US Bureau of Mines Monograph 8 (a US government work): `deaton_frost_1946.csv`, 137 rows.
  Pure CH4, C2H6 and C3H8 above and below 0 C, CO2 above 0 C, and methane binaries.

**Misprint in [MSR88], recorded like the Nishiumi and PR kappa misprints:**
- The Table 3 footnote "dmu0(ice) and dCp(ice) are set to zero" is wrong for dmu0. The engine uses dmu0(ice) =
  dmu0(liq) (sI 1264, sII 883 J/mol); only dCp(ice) = 0.
- Evidence (owner session): taken literally, methane hydrate below 0 C is predicted 99.7 % low against Deaton and
  Frost; corrected, 3.7 %.
- Table 3 is otherwise consistent with IAPWS: dH0(liq) - dH0(ice) = -6009 J/mol against the fusion enthalpy
  6007.1 J/mol.
- The V044 branch test at 273.15 K must fail with the misprinted value.

**[MSR88] was fitted with SRK.** For pure gases the gas-fugacity model barely matters (reference EOS against SRK
within about 2 points). The engine reports its PR results.

**V044 tolerance, set before any engine run (not to be tuned afterwards).** Pressure AAD of pure methane, ethane and
propane, liquid and ice branches, each within 2.0 percentage points of the owner session's [MSR88] result:
- methane: liquid 2.3 %, ice 3.7 %;
- ethane: 2.8 %, 2.6 %;
- propane: 1.3 %, 5.0 %.

The margin is the gas-fugacity-model effect; the data's accuracy (0.05 F, 1 to 2 psi) is far smaller. Ethane at its
97.1 % composition (CH4 0.8, C3H8 2.1). The 4 Table 5 propane rows above 32 F are flagged (second, unanalysed
cylinder). CO2 and the binaries are reported, not judged. V044 is a consistency check, not independent validation:
[MSR88] fitted data that include Deaton and Frost.

**Step 5 approved** (D97), with two notes:
- the sH former list stays "proposed" until confirmed against a cited source before M4-4;
- **limit:** no independent hydrate data yet (every Deaton and Frost point overlaps [MSR88]'s fit), and the natural
  gases A to L and Hammerschmidt 1934 are not yet in a digest.

**R13 approved as added** (D97). Test reference only (D25).

**The whole M4-0 design is approved** (steps 1 to 5: water k_ij, three-phase flash, labels L2, free water F2, water
dew point and frost point, hydrates H1; M4-7 water-pair k_ij; the validation plan, limits and open items).

**Next: M4-1 (three-phase flash)**, in a new session (one task per session, D94). Tagged [Fable], run on Opus by the
owner's ruling (no Fable credits), as D67.

## D99. Rulings on the M4-0 open items: SO2 refused in free-water mode, relabelled phases' properties, sH warning, R12 and R13 (owner's rulings, 2026-11-16; recorded by [Opus])

1. **SO2 in free-water mode: refused** (amends D93; not a warning). Sulfur dioxide joins the refused set, with the
   reason "SO2 dissolves in and reacts with water; free-water mode ignores it, and the EOS has no reaction either, so
   the rigorous flash is also approximate". Built and tested with free-water mode in M4-2.
2. **A relabelled phase gets the properties of its new label** (answers D91's question). Liquid: the liquid density
   method, Z not reported. Vapour: Z reported. Built inside M4-1, so three-phase results follow one rule. M4-1 must
   list every case and test whose numbers change. If any validation case or benchmark changes, stop and tell the
   owner, with an explanation, before updating the determinism hash.
3. **sH former list: stays proposed** (D97, D98). The warning text is "sH formers may be present; hydrate temperature
   may be underpredicted". The list needs a cited source before M4-4.
4. **R12 and R13:** the HYSYS readouts are the owner's to run, R12 first, then R13, when HYSYS is available. M4-1
   does not wait for them.

## D100. M4-1: the three-phase PT flash; relabelled phases get their label's properties (2026-11-16, [Opus]; tagged [Fable], run on Opus by the owner's ruling, as D67; rulings in D101)

**Built** (`crates/flash/src/multiphase.rs`; THERMO-DESIGN 9 steps 2 to 5). `flash_pt` runs the two-phase flash of
8.2, then tests its result for another phase. `FlashOptions::max_phases` (3 by default; 2 gives 8.2 alone),
`Route::Multiphase`.
- **Stability test:** against one phase of the result, with the trials of 7.2 items 4 and 5: one pure-component
  trial for water, CO2, H2S, the alcohols and glycols (`EosConfig::multiphase_trial`, from the compound family and
  CAS), the heaviest and the lightest component (by Tc); the other phases; `z K^(1/3)` and `z / K^(1/3)` for two
  phases. A stationary point within 1e-10 (sum of squares) of an existing phase is ignored. A single phase already
  tested by 8.2 gets only the extra trials (`StabilityOptions::standard_trials`).
- **Split:** successive substitution with Michelsen's Q (Newton with an active set on beta_k = 0; phi scaled per
  component by its smallest value), 30 steps at most, then Newton on G in the mole numbers inside the trust region of
  8.2 step 5.
  - Each component's dependent amount is in the phase that holds most of it. With one reference phase for every
    component, n-hexane at 1e-24 in the aqueous phase was the remainder of amounts of order 1e-5 and drowned in
    their rounding; the Newton stalled at a residual of 6e-5 (water / methane / n-hexane, 300 K, 5 MPa).
  - The successive-substitution state's balance error (Q resolves sum x to about 1e-14) is put on the phase that
    holds most of each component; without it the balance was off by 6e-10.
- **Removal:** a phase at zero amount for 3 steps (SS) or 3 accepted Newton steps, or merged with another
  (sum (ln x_ik / x_il)^2 < 1e-8), is removed and the rest solved again. The new state replaces the old only if it
  lowers G by more than 1e-12 RT and is not the same phases re-converged. At most 4 passes and 3 phases.
- **Output:** phases by decreasing Z; the first is "vapour" in the flash's own split, the others "liquid"; `beta`
  is the first phase's fraction.

**Relabelled phases (D99 ruling 2), built** (`stream_props`). The labels are computed first, each phase by the
phase identification parameter; of several vapour-like phases the least dense by EOS density stays vapour. Each
phase then gets the properties of its reported label. The note now reads "... with the properties of a Liquid phase
(D99)". `solve`: three liquid-like phases key the third (the densest non-aqueous) as `liquid3` instead of overwriting
`liquid1` (open question 1).

**Numbers that change** (validation outputs before and after, every case):
- **V042 n-butane:** AAD 8.863726305679 -> 8.863726305587 %, bias 0.0570711797 -> 0.0570711796 % (1e-11 relative;
  the check is to 0.01). Cause: at the water-rich feeds of `model_y` (f = 0.5) the two-phase flash returned one
  vapour where a water liquid exists (dG down to -0.17 RT at 410 to 478 K, 0.4 to 3.4 MPa); the pure-water trial now
  finds it. `model_y` had already fallen through to leaner feeds and found the same equilibrium, so only the last
  digits move.
- **V030 added** (case file from `make_cases_m4.py`; target `flash.pt` now reports three phases).
- No other validation output moves; D99's relabelling moves none. Tests: `water_pair_split_warned` (water / sulfolane:
  the demoted phase now has liquid properties; the test asserts labels and notes only, its text updated).
- New determinism hash 96bf6528f60f73ef (212 cases, 14,393 numbers; native Windows and wasm32 under wasmtime agree);
  approved and written (D101).

**Validation and tests:**
- **V030 passes:** three phases; balance 5.6e-17, fugacity residual 2.7e-15, aqueous water 0.9999998; gas water
  0.003925 (+6.4 % against the Raoult estimate 0.00369, limit 10 %); vapour fraction 0.55852 (DWSIM 0.55824).
- **Brute force, water / methane / n-hexane** (313.15 K 2 MPa, 300 K 5 MPa, 350 K 1 MPa): no composition of a grid of
  the simplex (steps of 0.01 plus log grids 1e-14 to 0.5 at each corner, 7 600 points) lies below the result's
  tangent plane (min TPD +1.2e-8 to +1.6e-8). The two-phase flash alone leaves TPD -1.7 to -4.8 there.
- **Random water / hydrocarbon / N2 / CO2 / H2S mixtures:** 60 in CI, 1000 by hand (171 one-, 563 two-, 266
  three-phase): balance 1e-10, fugacities 1e-9, G never above the two-phase flash's, the same bits twice.
- **PH, PS, TV, UV on three-phase states** of the V030 fluid (4 states): T and P back within 1e-12 or better, three
  phases.
- **V041 on the full pool** (CO2 and H2S in, from 200 K, 100 states, new test): passes. 0 of the 100 states are
  three-phase at their PT point.

**Found, not fixed (open questions 2 and 3):**
- The two-phase flash of 8.2 misses a free-water phase in water-rich feeds (above). The three-phase flash covers it.
- **V041 full pool, 1000 states by hand, two failures:**
  - From 150 K: CO2 / cyclohexane / n-butane / toluene / propylene / n-heptane near 165 K. Two liquids, and a nearly
    pure CO2 phase near its own saturation. The VLL region spans 0.15 Pa, so dln v / dln P is about 5e5. The flash
    returns LL until the vapour fraction would reach about 1.4e-4, so v(P) jumps at the boundary. UV fails there
    ("no stable state with vapour fraction 1.6e-4").
  - From 200 K: cyclohexane / benzene at 308 K. Two phases on both sides, so this is the two-phase vapour-fraction
    route at a narrow-boiling, near-azeotropic state, not a three-phase issue. Not checked against the old code.
- A TV fallback (Brent in P to the last bit) was tried and removed: at both states v(P) jumps between neighbouring
  doubles.

## D101. Owner's rulings on D100: hash approved, liquid3 in the contract, solid CO2 a limit, cyclohexane / benzene pre-existing (owner's rulings, 2026-11-16; built by [Opus])

1. **V042 and V030 approved.** The V042 change is a correction: the new flash finds a water liquid the old one
   missed (dG down to -0.17 RT); only the 11th digit moves. Hash 96bf6528f60f73ef written. The by-hand pool runs do
   not block the merge; their failures are open items (below).
2. **Contract change: `liquid3`.** Material-stream phase keys are `overall`, `vapour`, `liquid1`, `liquid2`,
   `liquid3`. `liquid2` is the aqueous liquid (water mole fraction above 0.5, else the densest; D91). With three
   liquid-like phases, `liquid1` and `liquid3` are the other two by density, the lighter `liquid1`. Such results carry
   "three liquid phases; liquid1/liquid3 ordered by density". Test: water / CO2 / n-hexadecane 0.2 / 0.6 / 0.2 at
   280 K, 8 MPa (aqueous, CO2-rich and hexadecane-rich liquids; `crates/api/tests/incomplete.rs`).
3. **CO2 near 165 K: a limit, not fixed.** Below CO2's triple point a CO2-rich phase would be solid, and the engine
   has no solid CO2, so the state is outside the model.
   - **Data:** the triple point was not in the database. Owner's ruling: a `tm_K` column in `build_components.py`
     (CoolProp `Ttriple`), `generate_compounds.py` and `data/components.csv`. Only CO2's cell is filled now: 216.592 K,
     CoolProp 8.0.0, Span-Wagner 1996, single source, without a full network build. The other cells say "not built
     yet"; the next `build_components.py` run fills them. The rewrite left every other cell's bytes unchanged
     (checked). `test_dq_checks.py` now counts 10 graded columns.
   - **Warning:** "solid CO2 may form; not modelled" (`fs_flash::SOLID_CO2`) on a stream with a CO2-rich phase (CO2
     mole fraction above 0.5) below `tm`. Test: CO2 / methane at 200 and 220 K.
   - **Pool tests:** the CO2-containing random tests start at `tm`. That covers V041's full pool (from 216.592 K) and
     the PT random test (a CO2 state below `tm` is raised to it). No outcome moved.
4. **Cyclohexane / benzene at 308 K: pre-existing.** On a3e184f (before M4-1) the same UV fails with the same error
   ("no stable state with vapour fraction 2.4e-4 ... metastable branch"; its bracket stopped at 305.04 K, M4-1's at
   307.95 K). A two-phase problem of the vapour-fraction route at a narrow-boiling, near-azeotropic state: new task
   M4-9 after M4-2.

**Open items:**
- V041 full pool by hand (1000 states from 200 K): the cyclohexane / benzene UV failure (M4-9).
- Found while searching for a three-liquid case: water / methane / n-eicosane 0.2 / 0.5 / 0.3 at 280 K, 8 MPa. The
  two-phase flash of 8.2 (unchanged by M4-1) fails with "PT flash (Newton) did not converge in 50 iterations". Added to
  M4-9.
- The free-water miss of the two-phase flash in water-rich feeds (D100) is covered by the three-phase flash.

## D102. HYSYS R12 and R13 received; the R12 expected values were computed at 20 kPa (owner's digest v6, 2026-11-16; recorded by [Opus])

**Stored** (D25): `validation/hysys/2026-11-16-R12-R13/raw/` holds `R12-R13-readout.csv` unchanged (SHA-256
`bcfe883c1814cef1a0b7dd8833fef8612f5197c6bbdf8cbfbad62899d829142d`), plus the owner's notes and `r12_check.py` as
provenance. The files are kept byte for byte (`.gitattributes`, `-text`). The owner's xlsx is not committed: it has
an Aspen Simulation Workbook storage sheet.

**R12, why the expected values were wrong (owner's item 2b).** The table in HYSYS_REQUESTS R12 was computed at
**20 kPa, not 20,000 kPa**, on the liquid root. A Pa / kPa slip. With HYSYS's constants (Tc 647.29901 K, Pc 22,120
kPa, omega 0.34400001, MW 18.0151), the batch-1 ideal-gas polynomial and offset (V033) and `PR1980_HYSYS`, the engine
at 20 kPa reproduces every value of that table to the printed digit: the six enthalpies, the jump -264503.74 /
-264930.97 and the two PH states 548.32593 / 551.94308 K (listed 548.32597 / 551.94311 K). Near zero pressure the
liquid root's enthalpy rises faster with T. That is the slope the owner found: 109.57 and 112.66 below the switch,
129.29 above.

Rerun at 20,000 kPa (no change to the engine, nothing tuned; `thermo.hysys_pure_grid`'s formulas):

| T, C | engine, kJ/kgmole | HYSYS | engine - HYSYS |
|---|---|---|---|
| 267.00 | -265846.04 | -265845.42 | -0.62 |
| 272.00 | -265352.51 | -265351.89 | -0.62 |
| 277.00 | -264851.21 | -264850.60 | -0.61 |
| 277.10 | -265329.23 | -264840.49 | -488.74 |
| 282.00 | -264800.71 | -264800.25 | -0.46 |
| 287.00 | -264250.98 | -264250.53 | -0.45 |

- **Slopes** dH/dT, kJ/kgmole/K: engine 98.71, 100.26 (267 to 277 C) and 109.95 (282 to 287 C). HYSYS's are 98.71,
  100.26 and 109.94. Split for the first: ideal gas 35.81 plus residual 62.90. The engine follows PR1980 A,B below its
  switch and m_hi = 0.87865 above, as HYSYS does.
- **277.10 C:** the engine has switched at 0.85 Tc (277.0542 C); HYSYS has not yet (owner's finding 2a). The -488.74
  is the engine's jump at 20 MPa (-264845.74 just below, -265334.13 just above: -488.39) plus 0.1 K. Nothing changes
  until R12b locates HYSYS's switch.
- **PH at -264717.36 kJ/kgmole, 20 MPa:** the engine has one state, 555.9145296 K = 282.7645296 C, liquid (VF 0).
  HYSYS gives 282.7603005 C. Engine - HYSYS +0.0042 K, which is the -0.46 kJ/kgmole offset over a slope of 110.
  - The target lies above the engine's enthalpy just below the switch (-264845.74), so at 20 MPa the engine's lower
    branch never reaches it. The "two states" of the request came from the 20 kPa calculation.
  - D71's ruling (the lower state is primary when there are two) stays as it is (owner, item 2c). Whether HYSYS had a
    lower state depends on where its switch is: R12b.
- HYSYS_REQUESTS R12 now carries the corrected engine values; the 20 kPa table is kept, marked as the error.

**R13, received (owner's item 3).** These are the parity cases for M4-3 (dew point, content) and M4-4 (hydrates),
not used before then.
- **Part 1:** water dew T, gases a and s, 24 values. HYSYS reports liquid water as the first liquid in all 24,
  including below 0 C.
- **Gas v:** VF = 1 gives the hydrocarbon dew point, 156.327 to 156.375 C, with an n-hexane-rich first liquid
  (x_nC6 0.661). It is kept as a hydrocarbon dew point reference; gas v has no water dew point.
- **Part 2:** saturated water mole fraction, 24 values. The mg/Sm3 and lb/MMscf cells and HYSYS's standard
  conditions are empty (not read). The water content will be computed from the mole fraction with the engine's
  stated standard conditions (D95).
- **Part 3:** hydrate formation T, 8 values, all "Type II", model shown "Ng &Robenson". Gas a: 1.052, 9.995, 16.054,
  18.060 C. Gas s: 6.276, 15.285, 20.725, 22.187 C. Both at 1, 3, 7 and 10 MPa.
- **Owner-session check:** Part 1 and Part 2 agree within 0.09 to 0.25 C on the 10 overlapping cases.

## D103. M4-2: free-water mode (2026-11-18, [Opus]; tagged [Fable], run on Opus by the owner's go-ahead)

Built to THERMO-DESIGN 9 "Free-water mode" (D93, D99 ruling 1). Determinism hash unchanged (96bf6528f60f73ef): no
validation number moved.
- **Entry point:** `flash_pt_water(pkg, t, p, z, opts, WaterHandling)` in `fs-flash` (`free_water.rs`). It takes the
  package, not a bare `ThermoModel`, because the refusals go by component identity. ARCHITECTURE 4.5 sketched
  `FlashOptions::water`; the option is a separate argument instead, so `flash_pt` on a model stays as it is.
  `WaterHandling::Rigorous` (the default) is `flash_pt`.
- **Method:** Michelsen's Q function (the M4-1 multiphase Rachford-Rice) with the aqueous phase as a phase of fixed
  fugacity coefficients: `ln phi_w = ln f_w* - ln P` (pure liquid water, EOS liquid root, `x_w = 1`), and infinite
  for every other component. Its active set decides free water present or absent (water undersaturated: the
  ordinary flash of the non-aqueous phases). Successive substitution on the EOS phases, to 0.1 `tol`. Started from the
  rigorous flash's non-aqueous phases; one EOS phase left is tested for a missing non-aqueous phase (aqueous trials
  ignored: they are the free-water phase). Route `Route::FreeWater`.
- **Result:** `PtFlash::free_water` is the index of the pure-water phase (new field, `None` for every other flash).
  Its non-water fractions hold 0 as a placeholder; reporting them as "not calculated" falls to the API.
- **Refusals** (`FlashError::Refused`, new variant), with the reason and "use the rigorous flash":
  - the hydrophilic set of D93 by database name, EG / DEG / TEG / DEA already listed;
  - SO2 with the D99 reason;
  - T at or above water's EOS Tc, no pure-water saturation found, or P below the EOS saturation pressure of pure water.
  CO2 or H2S: the D93 warning. A compound absent from the feed (zero fraction) is not refused.
- **No water in the feed:** the rigorous flash's result, with the free-water note and "no water in the feed, so no
  aqueous phase". Not in the design; the owner may rule otherwise.
- **Tests** (`crates/flash/tests/free_water.rs`, 6):
  - Zero-solubility limit: methane / water at 313.15 K, 5 MPa, at 288.15 K, 0.2 MPa and at 373.15 K, 10 MPa, and
    methane / n-hexane / water at 313.15 K, 2 MPa, with k_ij shipped, 0.7, 0.8, 0.9, 0.95 and 0.99. Every gap is
    1.00 to 1.04 s (bound 10 s). s runs from 1.6e-5 to 2.0e-11. Below s = 1e-9 (288.15 K, k_ij 0.7 to 0.99) every gap
    is below 6e-10 (bound 1e-8). The 288.15 K, 0.2 MPa state was added so the 1e-8 clause is reached: the design's
    states alone go no lower than s = 1.7e-9.
  - The water ln f of the non-aqueous phases equals pure liquid water's within 7.5e-14 (bound 1e-10).
  - The refusals, the sour warning, undersaturated water (no aqueous phase), pure water, and Rigorous = `flash_pt`.
- **Size of the shortcut, reported, shipped k_ij, 313.15 K, 2.0 MPa:**

| Gas | Rigorous aqueous s | Gas water, rel. | HC liquid water, rel. | Gas amount | HC liquid amount | Aqueous amount |
|---|---|---|---|---|---|---|
| Sweet (V030) | 2.0e-7 | +0.00002 % | +0.00002 % | 0.558522 both | 0.243867 both | 0.197610 both |
| Sour (+10 % CO2, 5 % H2S) | 1.49e-4 | +0.015 % | +0.017 % | 0.539060 / 0.539087 | 0.263329 / 0.263333 | 0.197611 / 0.197581 |

- **Open for the owner:** (1) wiring into the flowsheet contract: an option key, and how "not calculated" is shown
  for the aqueous phase's non-water fractions. M4-2 does not touch the API. (2) The no-water-feed behaviour above.

## D104. HYSYS R12b and R12c: HYSYS's water alpha switch at sqrt(Tr) = 0.922 (HYSYS parity only); HYSYS returns the lower PH state (owner's rulings and readouts, 2026-11-18; built by [Opus])

**Stored** (D25): `validation/hysys/2026-11-18-R12b-R12c/raw/` holds `pure_water_R12b.csv` (SHA-256 `7fae01f9...ff31`)
and `pure_water_R12c.csv` (`9c62882f...44db`), unchanged and byte for byte (`-text`). An earlier R12b export, with 3
significant figures and two failed rows, was replaced by the owner and is not kept. R12c (b) is the HYSYS stream
table from the owner's message, transcribed in the README.

**The switch.** HYSYS's liquid-water enthalpy at 20 MPa:
- **R12b** (0.1 K steps, 275 to 285 C): one drop, between 277.10 and 277.20 C (-477.58 kJ/kgmole; normal steps
  10.11 and 10.70). Every other step is positive.
- **R12c (a)** (0.01 K steps, 277.00 to 278.00 C): the drop is between 277.10 and 277.11 C (-487.21; normal steps
  1.011 and 1.069). That is Tr 0.8500708 to 0.8500863 with HYSYS's Tc 647.29901 K, a bracket 1.5e-5 wide in Tr.
- R12, R12b and R12c agree where they overlap (R12 to its 8 significant figures).
- **sqrt(Tr) = 0.922**, that is Tr = 0.850084 or 277.1085 C, lies inside the bracket. R12c is consistent with it but
  does not prove it (Tr 0.85008 also fits).

**Owner's ruling 1, built.** `WaterAlpha::PR1980_HYSYS` switches at `HYSYS_SQRT_TR_SWITCH^2`, with
`HYSYS_SQRT_TR_SWITCH = 0.922`. It is inferred from HYSYS and labelled so; HYSYS parity only, like m_hi = 0.87865
(D31). The shipped default `PR1980` keeps Tr = 0.85 (D25: no HYSYS-derived value is an engine constant). The test
`water_alpha_switch` checks the new switch on both sides; at 0.85 Tc the option is still on the A,B branch.

**New case V045** (`validation/reference/hysys_r12_cases.py`, from the raw files and V033's water inputs): 194
temperatures, 267 to 287 C, at 20 MPa. Checks are black-box, not blocking: enthalpy within 1.0 kJ/kgmole of HYSYS.
- The tolerance is not HYSYS's displayed digits (about 5e-4): away from the switch the engine sits 0.45 to 0.62 below
  HYSYS (D102), an offset not yet explained. A point on the wrong side of the switch is about 488 off.
- **Result:** all 194 pass, engine - HYSYS -0.623 to -0.454. With the old switch at 0.85 Tc, the points 277.06 to
  277.10 C would be on the upper branch.

**The hash.** Before V045 was added, the hash with the new switch was unchanged (96bf6528f60f73ef). V033, V034 and
V024, the cases that use `PR1980_HYSYS`, have no water state between 0.85 Tc and 0.850084 Tc (549 to 552 K), so no
existing output moved. The new hash, **86d00e31601c1126** (213 cases, 15,363 numbers), comes only from V045's 970
new outputs (h, cp, s, density_eos and density at 194 points).

**Owner's ruling 2, R12c (b), PH at 20 MPa, H = -265079 kJ/kgmole.** HYSYS returns 274.723739862518 C, VF 0: the
state **below** the switch. Its stream shows H -265079.816120794, 0.82 from the value specified. Either the
specification was entered as shown, or HYSYS's PH stopped there; not known.
- **Engine** (HYSYS parity), at HYSYS's reported H: two states, 274.7298793 C (lower, the primary of D71) and
  279.4234888 C (upper). Engine - HYSYS on the lower state: +0.0061 K, the -0.6 kJ/kgmole offset over a slope of
  about 100. At -265079.000: 274.7380138 and 279.4310592 C.
- **So HYSYS picks the lower state, as D71's ruling does.** D71 needs no change.

## D105. Owner's rulings on D103: free water in the flowsheet contract, feed without water (owner's rulings, 2026-11-18; built by [Opus])

1. **`waterHandling` in the flowsheet contract.** The key sits at the flowsheet level, beside `liquidDensity`,
   `volumeShift` and `enthalpyBasis`. It takes null (the engine default, rigorous, D16), `"rigorous"` or
   `"free_water"`. Any other value makes the solve `invalid`. A per-stream override is left for later.
   - The pure-water phase's `composition` gives `Water: 1` alone. The other compounds are left out, not given as 0.
   - The phase's `reasons` gets one entry, key `composition`: the new closed-list code **`freeWater`** with the
     text "dissolved gas not calculated: free-water mode".
   - The phase's properties (density, h, s, Cp, flows) are pure water's and stay numbers.
   - Downstream values that need the dissolved gas get the same reason. None exist in this build: there are no
     per-component flows.
   - The contract copy in `reference/flowstead/` stays as copied (D15). The app repository has no reason codes. The
     difference is recorded in ARCHITECTURE 6.
2. **Feed without water: confirmed, not refused.** The rigorous result, with the note "free-water mode: no water in
   the feed, so no aqueous phase" alone. The pure-water note and the CO2/H2S warning are dropped there.
- **Built by [Opus]:**
  - Free-water mode is the PT flash's. A feed stream fixed by vapour fraction, H or S, and a unit outlet (the
    valve's PH flash), use the rigorous flash. Such a stream gets a warning, and the solve gets an info line.
  - Tests: `crates/api/tests/free_water.rs` (5). Hash unchanged (86d00e31601c1126, from D104).
- **For the owner:**
  - Non-PT streams under `free_water` use the rigorous flash with a warning. They are not refused.
  - With a vapour and one liquid, the existing D91 code keys that liquid `liquid1`, even when it is aqueous
    (`liquid2` only where there are two or three liquids). So free water beside a gas with no hydrocarbon liquid
    is reported as `liquid1`, with the `freeWater` reason. The same holds today for rigorous gas / water results.

## D106. R14: the water enthalpy offset is in the liquid departure, not the ideal gas; V045 blocking; V046 (owner's rulings and readout, 2026-11-18; analysis by [Opus])

**Owner's rulings.**
1. V045 becomes blocking: |engine - HYSYS| <= 1.0 kJ/kgmole at every point, and a shape check: max(delta) - min(delta)
   <= 0.3 kJ/kgmole over the 194 points. Built: `thermo.hysys_pure_grid` takes an optional `hysysH` and reports
   `h_delta_min`, `h_delta_max`, `h_delta_span`. V045 passes, all 195 checks; span 0.1685.
2. R14 received: `validation/hysys/2026-11-18-R14/raw/pure_water_10kpa.csv` (SHA-256 `26e43bd0...f6a8`), unchanged and
   byte for byte; HYSYS_REQUESTS R14.
   - Pure water at 10 kPa (from the owner; not in the file), 25 to 290 C in 0.01 K steps, 26501 cases.
   - 319 cases are -32767 (HYSYS's empty value, 25.01 to 190.37 C, about 19 per 10 C) and are dropped, leaving 26182.
   - HYSYS changes phase between 46.00 C (liquid) and 46.01 C (vapour).

**Engine against HYSYS at 10 kPa**, every usable point. HYSYS-parity PR as V045 (HYSYS's constants, V033 polynomial
and offset, `PR1980_HYSYS`), liquid root to 46.00 C, vapour root from 46.01 C. Delta = engine - HYSYS, kJ/kgmole:

| Part | Points | Min | Max |
|---|---|---|---|
| Liquid, 25 to 46.00 C | 2060 | -1.373 | -1.369 |
| Vapour, 46.01 to 290 C | 24122 | -0.000 | +0.001 |

| T, C | 25 | 46.00 | 46.01 | 100 | 200 | 267 | 277 | 287 |
|---|---|---|---|---|---|---|---|---|
| Delta at 10 kPa | -1.372 | -1.369 | +0.000 | +0.001 | -0.000 | -0.000 | +0.000 | +0.000 |
| Engine departure h_res at 10 kPa, J/mol | -44409.1 | -43483.0 | -8.5 | -6.9 | -4.9 | -4.0 | -3.9 | -3.8 |

- **Departure part** = delta(20 MPa, V045) - delta(10 kPa): -0.622 at 267 C, -0.614 at 277 C, -0.454 at 287 C. All
  of V045's offset is departure.
- **Saturation** (report only): the engine's PR saturation temperature at 10 kPa is 319.156395 K = 46.0064 C, inside
  HYSYS's 46.00 to 46.01 C bracket. IAPWS gives 45.81 C.

**Diagnosis.** The vapour at 10 kPa, where the departure is only 4 to 9 J/mol, matches HYSYS to its last printed
digit (|delta| <= 0.001) from 46.01 to 290 C. So the ideal-gas polynomial, the offset and the reference state are
the same as HYSYS's, and none of the offset is ideal gas.
- The offset is in the departure of the dense phase. It is -1.37 in the liquid at 10 kPa and -0.62 to -0.45 at
  20 MPa.
- **Not the volume shift:** P c is negligible at 10 kPa, yet the liquid there is off the most. `thermo.hysys_pure_grid`
  uses no shift.
- **Not specific to high Tr:** it is present at Tr 0.46 (25 C).
- **Where the V045 "slope" comes from:** a step of +0.148 at the switch (-0.6134 at 277.10 C, -0.4652 at 277.11 C),
  plus about +0.01 of drift on each branch. So it is carried by the upper alpha branch, not by Cp.
- **Offline fits** (Python, the engine's h_res reproduced to 0.001 J/mol; the model unchanged), on 14 liquid points:
  - Rounded PR constants (Omega_a 0.45724, Omega_b 0.07780) and R (8.31447, 8.3145) do not fit. Rounded Omegas give
    -1.89 at 10 kPa but -1.8 at 20 MPa, against -0.6 observed.
  - Tc and Pc together: rms 0.14 kJ/kgmole.
  - Water alpha coefficients A, B and m_hi: rms 0.014 (max 0.032), with A +4.3e-6, B -4.7e-5 (-5.7e-5 relative) and
    m_hi -2.4e-5 (-2.7e-5 relative). That is, HYSYS's liquid water behaves as if its PR1980 coefficients and m_hi
    differed from 1.0085677, 0.82154 and 0.87865 by about 1e-5 relative.
  - This is a hypothesis. Nothing is changed; open item for the owner.

**V046** (`validation/reference/hysys_r14_cases.py`): two parts, liquid (25 to 46.00 C, 43 points) and vapour (46.01
to 290 C, 489 points). Thinned to every 0.5 C plus the 46.00 / 46.01 pair; no thinned temperature is empty. Checks
1.0 kJ/kgmole, black-box, **not blocking**, report-only until the owner rules a tolerance. The 43 liquid points
show as non-blocking failures (-1.37); the vapour passes. `h_delta_*` is reported per part.

**Hash:** `3782a5f5054f315b` (215 cases, 18,032 numbers). It moves because V045 gains `h_delta_min`, `_max` and
`_span` and because V046 is new. No other output moved; native and wasm32 agree.

## D107. The water enthalpy offset is HYSYS-side: no PR a(T) consistent with HYSYS's Psat reproduces it; V046 tolerances; R12c (b) explained (owner, 2026-11-18: "do the best ... error is not welcomed"; analysis by [Opus])

**R12c (b), closed (owner).** The specified enthalpy -265079.816120794 kJ/kgmole is the converged value of a HYSYS
adjust, not a typed -265079. So HYSYS's T (274.723739862518 C) and H are one consistent state. The engine's lower
state at that H, 274.7298793 C (D104), is the like-for-like comparison: +0.0061 K.

**The A, B, m_hi hypothesis of D106 is rejected.** Out-of-sample test against HYSYS's own water saturation data (batch
1 R5: P_sat, saturated liquid and vapour H, 25 to 300 C, never used in a fit). Script:
`validation/reference/hysys_water_consistency.py`, an offline replica that reproduces the engine's departure to
0.006 J/mol.

| | Liquid H, 2254 points (fitted) | R5 P_sat, relative | R5 saturated liquid H | R5 saturated vapour H |
|---|---|---|---|---|
| Current `PR1980_HYSYS` | -1.3726 to -0.4542 | -1.8e-5 to -4.9e-8 (rms 1.0e-5) | -2.554 to -0.452 | -0.058 to +0.004 |
| A, B, m_hi fitted to the liquid H | -0.030 to +0.046 | -5.3e-6 to +1.85e-4 (rms 7.9e-5) | -1.153 to +0.349 | -0.009 to +0.006 |

The fitted coefficients (A 1.00857138, B 0.821494332, m_hi 0.878626333) flatten the enthalpies they were fitted to,
but they make HYSYS's saturation pressure eight times worse and still leave -1.15 in R5's saturated liquid. The
current coefficients already match HYSYS's P_sat within 1.8e-5 over 25 to 300 C.

**Consistency test: no PR a(T) reproduces both HYSYS outputs.**
- **Method:** P_sat fixes a(T) at each temperature. The scale on the engine's a(T) that makes P_sat equal HYSYS's at
  every R5 temperature is at most 1.55e-6 in ln a. It was fitted smoothly per alpha branch (residual 1e-8) and
  differentiated, which gives the departure enthalpy that a P_sat-consistent PR would produce.
- **Result:** that a(T) explains -0.08 to +0.08 of the liquid offset. The rest, -2.47 (25 C) to -0.52 (300 C)
  kJ/kgmole, is not explained.
- **Without the explained part the step at the switch disappears** (-0.543 at 275 C, -0.542 at 280 C). The remainder
  is a smooth, liquid-only function of T.
- **HYSYS disagrees with itself at low T.** At 25 C its liquid at 10 kPa (R14, T-P specification) and its saturated
  liquid at 3.11 kPa (R5, VF = 0 specification) differ by -1.07 kJ/kgmole. The pressure effect is +0.12 (v (1 - alpha
  T) dP; the engine gives +0.117).
- **Conclusion:** HYSYS's liquid-water enthalpy is not consistent with its own saturation pressure under one
  Peng-Robinson a(T), at the level of 0.5 to 2.5 kJ/kgmole (at most 9e-6 of H). The engine is consistent: H, S and
  ln phi come from one Helmholtz function with analytic derivatives (V019, V020 to 1e-12).
  - Copying HYSYS would mean making the engine's enthalpy inconsistent with its fugacities, so nothing is changed.
  - The offset is classed as HYSYS-side; it is not an engine error.

**V046 tolerances (owner's item 1, left to [Opus]).** Blocking, in V045's form (absolute bound plus span):
- **Vapour:** |delta| <= 0.001 kJ/kgmole (one unit of HYSYS's last printed digit) and span <= 0.002. Observed over all
  24122 R14 vapour points: -0.00046 to +0.00066 (span 0.0011). This guards the ideal gas, offset and reference state
  at HYSYS's print resolution.
- **Liquid:** |delta| <= 1.5 kJ/kgmole and span <= 0.01. Observed over all 2060 R14 liquid points: -1.3726 to -1.3686
  (span 0.0040). The bound covers the HYSYS-side offset above with 0.13 to spare. The span catches any change in the
  engine's liquid T dependence larger than 0.01.
- **V046 passes:** all 534 checks; span 0.0032 (liquid, 43 points) and 0.0011 (vapour, 489 points).
- **Hash unchanged** (3782a5f5054f315b): only check tolerances changed, and the hash covers outputs only.

## D108. Owner's rulings on D105's two points: non-PT streams warned by name; an aqueous phase is always liquid2 (amends D91, D101) (owner's rulings, 2026-11-18; built by [Opus])

1. **Non-PT streams in free-water mode: confirmed.** They use the rigorous flash with a warning that names the object
   and its flash: "free-water mode applies to PT flash only; <id> (<flash>) used the rigorous flash". The flash is PH,
   PS, P-VF or T-VF for a feed stream, and PH for a valve outlet. New task M4-10, after M4-3: free water for PH / PS /
   VF flashes by an outer T loop on `flash_pt_water`.
2. **An aqueous phase is always `liquid2`, in both modes** (overrules D105's point 2; amends D91 and D101):
   - free-water mode: the free-water phase, always;
   - rigorous: the liquid with the most water, when its water mole fraction is above 0.5 (D91's test). This holds
     for any number of liquids, one included.
   - With two or three liquids and none above 0.5, D91 and D101 stand: liquid2 is the densest liquid.
   - `liquid1` is the hydrocarbon-rich liquid, absent when there is none. With three liquids, `liquid1` and `liquid3`
     are the other two by density (D101).
- **What moved** (built by [Opus]; determinism hash unchanged, because it covers numbers, not phase keys):
  - a gas with an aqueous liquid and no hydrocarbon liquid: `vapour` + `liquid2` (was `vapour` + `liquid1`);
  - a single-phase liquid above 0.5 water: `liquid2` (was `liquid1`).
  - Benchmark 02 (pure water at 1 atm, PR in place of IAPWS-IF97): the bubble stream is now `liquid2`. Its five
    recorded `objects.bubble.phases.liquid1.*` checks (from the old engine) now find no value, so 17 of 32 are
    within tolerance, not 20. That count is printed, not asserted.
  - No validation case, benchmark assertion or V-case number moved.
- **Tests:** `crates/api/tests/free_water.rs`:
  - gas / water, rigorous and free water, gives `liquid2`, `overall`, `vapour`;
  - the valve-outlet warning;
  - the new warning text.
  - Benchmark 02's phase-key assertion is now `liquid2`.

## D109. M4-9: two pre-existing two-phase failures fixed in the stability test and the PT Newton (2026-11-18, [Opus])

**1. UV, cyclohexane / benzene 0.183 / 0.817** (case 729 of V041's full pool at 1000 states: 541.54 K, 19.94 MPa;
D101 item 4). The UV bracket passes 307.95 K, where the given volume is two-phase 2.7e-3 Pa below the bubble point
(20 928.43 Pa; vapour fraction 2.7e-4).
- **Cause:** the stability test. Wilson K-values of the two compounds are almost equal, so the vapour- and
  liquid-like trials start at the feed and are trivial. The ideal-gas trial heads for the vapour stationary point,
  which lies 0.009 in mole fraction from the feed with tm near 0 (-1e-8 at 1 - P/Pb = 1e-8). On the way it passes
  tm = +3.7e-5 and Michelsen's ratio test (2 tm / beta within 0.2 of 1, THERMO-DESIGN 7.4) called it trivial. The
  PT flash then returned one liquid down to 1 - P/Pb of about 1e-5, v(P) jumped, and `flash_t_vf`'s own Newton
  solution at the right pressure was rejected as "metastable" because the PT flash there disagreed.
- **Fix** (`stability.rs`): the ratio test is skipped while the trial is on the other root of the cubic (its Z more
  than a factor 2 from the feed's). Michelsen's test assumes the trial is on the feed's branch; a trial on the
  vapour root cannot reach the liquid feed's trivial solution. The trial now converges (tm = -9.9e-9, -9.9e-7 at
  1 - P/Pb = 1e-8, 1e-6), and the PT flash gives two phases at every P below the bubble point tested.

**2. PT, water / methane / n-eicosane 0.2 / 0.5 / 0.3 at 280 K, 8 MPa** (D101 open item; both `max_phases` 2 and
3 failed with "PT flash (Newton) did not converge in 50 iterations").
- **Cause:** the two-phase Newton (8.2 step 5). SS hands over at gmax 0.029; the first Newton step puts phase II on
  its liquid root (Z 0.53 to 0.105, G down 0.27 RT): the aqueous liquid, where n-eicosane belongs at about 1e-103.
  The cut that keeps every amount 10 % from its bound then binds on that trace at every step: each step is about
  2 % of a Newton step, the eicosane amount falls tenfold per iteration, and 50 iterations end at 1e-53 with gmax
  90.
- **Fix** (`pt.rs`): when the bound cut is below 0.1, a successive-substitution step from the current phases
  (ln K = ln phi^I - ln phi^II, Rachford-Rice) is taken instead if it lowers G. One such step brings gmax to 1.7e-4;
  Newton then converges in 2 steps (residual 2.1e-14). Two-phase: hydrocarbon-rich phase 0.80 and aqueous 0.20.
  Three-phase (default): eicosane-rich 0.552, methane-rich 0.248, aqueous 0.200 (water 0.99999991, eicosane
  5.8e-103); balance and fugacities within the V030 limits; G below the two-phase result's.
- Tolerances unchanged; a state that did not converge is still never returned.

**Tests:** `m4_9_near_azeotrope_uv` (`crates/flash/tests/tv.rs`: two phases just below the bubble point, the
`flash_t_vf` state, the UV and TV round trips of case 729), `m4_9_water_methane_eicosane`
(`crates/flash/tests/three_phase.rs`). V041 full pool by hand at 1000 states: passes (266 two-phase; worst dT/T
1.2e-11, dP/P 1.9e-9, d beta 1.2e-9). The 16-compound pool test runs a fixed 100 states, and `NCASES` does not apply to it (correction: an earlier version of this entry said 1000).

**Hash:** unchanged, `3782a5f5054f315b` (215 cases, 18,032 numbers; native and wasm32). No validation output moves.
THERMO-DESIGN 7.6 item 2 and 8.2 step 5 updated.

**Owner's approval (2026-11-18) and follow-up.** The factor-2 Z ratio and the 0.1 cut are approved, on three
conditions:
1. **Named constants:** done. `TRIVIAL_Z_FACTOR` (`stability.rs`) and `SS_CUT` (`pt.rs`), each with a D109 comment.
2. **Trivial check:** a trial that converges to the feed while the ratio test is skipped is still caught at
   convergence by `Problem::is_trivial` (composition distance squared below 1e-10, THERMO-DESIGN 7.4). It runs on
   every trial whose residual is below tolerance.
3. **Sensitivity, one constant at a time.** Each run covers the V041 full pool (1000), the 16-compound pool (its 100)
   and the two M4-9 tests, with Z factor 1.5 and 3 and cut 0.05 and 0.3.
   - **First run:** everything passed except cut 0.05, where the two-phase water / methane / n-eicosane flash failed
     ("Newton did not converge", 16 iterations).
   - **Cause:** the Newton had reached gmax 3.1e-7, and its last step moved only n-eicosane at 1e-103 in the aqueous
     phase. That step would have brought gmax to 3.6e-14, but its predicted decrease of G (4.4e-39) is below the
     rounding of the trapezoidal estimate, which read -3.7e-39. The step was rejected and the trust region shrank to
     nothing.
   - **Fix:** the PT Newton now has the stability test's rule (THERMO-DESIGN 7.6 item 3). An unshifted, uncut step
     whose predicted decrease is below `TINY_PREDICTED` (1e-12) times max(1, |dG|) is accepted when it lowers the
     fugacity residual.
   - **Rerun:** every setting passes, and the pool numbers are identical in every run. Full pool: 266 two-phase,
     worst dT/T 1.15e-11, dP/P 1.89e-9, d beta 1.23e-9. 16-compound pool: its fixed 100 states, worst dP/P 7.7e-10.
     With the final code, the 16-compound pool also passes at 1000 states (run by hand with a temporary edit of the
     count: 285 two-phase, worst dP/P 1.04e-9).
   - **Hash:** unchanged, `3782a5f5054f315b`.

## D110. Plan additions: component library growth, petroleum assay characterisation, black oil; no more [Fable] (owner's rulings, 2026-11-18; recorded by [Opus])

The owner asked why the component library is small and whether black-oil correlations and crude assays are
covered. Rulings:
1. **Component library growth (DQ-5):** a data task run by Claude, not the owner. Target: a few hundred
   compounds, by bulk import from open sources, every value graded as now (D37, D57).
   - **Licences first,** per source, before any value is used. CoolProp is MIT and Wikidata CC0. The ChemSep
     databank's licence has not been read: chemsep.org refused the TLS connection on 2026-11-18. The NIST WebBook
     is for look-ups and cross-checks only.
   - **Excluded:** DIPPR and the simulators' databanks (licensed).
   - **Gaps:** filled only by named estimation methods, graded "estimated".
2. **Petroleum assay characterisation, Milestone 5A:** after M4, before M6. It covers distillation-curve input and
   interconversion, cutting into pseudo-components, the plus-fraction split, and validation on published assays.
   No proprietary crude-assay library is redistributed (the public assays' terms of use generally forbid it); users
   enter their own. It starts with a [Fable] design session (M5A-0).
3. **Black oil, M6-6B:** alongside the pipe segment (M6-6). It is a separate correlation package, not a
   `ThermoModel` (no compositions or fugacities), with validity ranges and warnings.

4. **Models:** no more [Fable]. Only Opus and Sonnet are available. Every pending task tagged [Fable] or
   "[Fable design, Opus implementation]" is now [Opus], design sessions included. A task the session calls
   mechanical (D94) may be run on Sonnet. Past entries keep their tags as history.

Plan only; no code or validation output changes.

## D111. M4-3: water dew point, frost point and water content (W1, B1 + B2); the envelope's three-phase check (2026-11-18, [Opus])

Built to D95 (THERMO-DESIGN 9, "Water dew point") and THERMO-DESIGN 10 (three-phase check), in
`crates/flash/src/water_dew.rs` and `envelope.rs`. Not wired into the API or the flowsheet contract.

- **API:** `water_dew_t` (dew T at P, primary), `water_dew_p` (dew P at T), `water_content` (saturated content at
  T, P of a dry gas), each with `WaterHandling` and `WaterDewOptions`. Below 0 C each also gives the ice (B2)
  result beside the liquid (B1) one. Content is a mole fraction, mg/Sm3 (`ISO_13443`, 15 C, 101.325 kPa) and
  lb/MMscf (`STD_60F`, 60 F, 14.696 psia). Every output names its reference, and `V_std = R T_ref / P_ref` with the
  engine's R.
- **Residual:** positive with no aqueous phase (or ice) possible, zero at the dew (frost) point.
  - Rigorous (W1): `tm` of the aqueous trial, minimised from 0.999 water / 0.001 reference (the M4-1 trial form),
    against the current state's vapour.
  - Free water: `1 - y_w phi_w^V P / f_w`, with `f_w` of pure liquid water.
  - Ice: `1 - y_w phi_w^V P / f_ice`, with `f_ice` exactly as D95 (Poynting integral by Simpson, 40 intervals;
    `phi_sat` from the EOS).
  - A trial that ends trivial, unconverged or non-aqueous (x_w <= 0.5) is refused with the reason, never read as a
    root.
- **Current state, in order:**
  1. The feed as one phase (a gas). This is smooth through the dew point.
  2. The EOS's non-aqueous two-phase split, warm-started from K-values (a hydrocarbon liquid present).
  3. The full flash (`-(aqueous amount)` below the dew point).
  - Each root is confirmed by a flash 1e-3 K (1e-4 in ln P, ln y) on its stable side, else the next reference is
    tried.
  - Why: near the boundary, references 1 and 2 avoid M4-2's free-water flash, whose SS stalls when the free-water
    amount is below about 1e-10 (it converges 0.5 mK away).
- **Aqueous phase:** the free-water phase, or any phase but the first (largest Z) with x_w > 0.5 (D91 applies it to
  liquid-like phases). A water-rich vapour (V042 points up to y_w 0.81) is not aqueous.
- **Bracket:** outward from the Raoult estimate, with IF97 Region 4 taken from the database's water vapour pressure
  (extrapolated below 273.15 K as an estimate only). Brent to 1e-9 K, or 1e-12 in ln P and ln y.
- **B2:** searched between the B1 dew point and 273.16 K (the end of R14-08 Eq. 6); reported when it is below
  273.15 K. A frost point not found, or not below 0 C, is a note on B1, never silent.
- **Three-phase check of envelope points (THERMO-DESIGN 10):**
  - `EnvelopeOptions::max_phases` (default 3) and `Envelope::three_phase`.
  - Each point's bulk phase (`y` for beta >= 0.5, else `x`) gets the stability test with the standard trials and
    M4-1's multiphase trials. These moved, unchanged, into `multiphase::multiphase_trials`.
  - Flagged when `tm < -1e-7` (`BOUNDARY_TM`, the saturation-point rule of THERMO-DESIGN 8), with a note naming the
    count and the T and P range.

**Validation** (blocking checks pass; `tools/check-local.sh` passes):
- **Ice:** R14 Table 3 and R10 Table 6 (v at three points) reproduced to every printed digit. The Gibbs-equality
  check of D95 is not repeated: the engine has no IAPWS-95. It is the owner session's check 2 in ICE-NOTES.
- **V047 (new, 4 cases, the V042 points):**
  - Identity, blocking: the dew T at the two-phase flash's own water fraction returns T within 1e-6 K. Worst case
    5.9e-9 K, all 531 points.
  - Dew T at the measured y against the measured T, printed and not checked (the k_ij fit's own points):

| System | AAD, K | Bias, K | Worst, K |
|---|---|---|---|
| methane | 1.09 | +0.49 | 6.30 |
| ethane | 1.77 | +0.08 | 9.46 |
| propane | 1.33 | -0.08 | 5.46 |
| n-butane | 3.39 | +1.18 | 28.0 |

- **V048 (new, 4 cases; R13 parts 1 and 2):** test reference only (D25), not blocking. Placeholder tolerances 0.01 K
  and 0.1 %. Engine minus HYSYS:

| Gas | Dew T, K | Water content, % |
|---|---|---|
| a | +0.006 to +0.672 (mean +0.263) | -2.81 to +0.09 (mean -1.00) |
| s | +0.11 to +2.86 (mean +1.07) | -11.9 to -0.40 (mean -4.64) |

  - Both grow with P; the sour gas reflects the CO2 / H2S k_ij (SW92, provisional, D90) against HYSYS's own.
  - Gas v is not a case (HYSYS read its hydrocarbon dew point, D102). The engine's water dew point there is
    38.16 C at 1000 ppm and 7 MPa, with a hydrocarbon liquid present.
- **Tests** (`crates/flash/tests/water_dew.rs`, 8):
  - dew T, dew P and content are mutual inverses (1e-6 K, 1e-8 relative) for gases a, s, v in both modes, ice
    included;
  - the B1 / B2 notes;
  - free water inherits the free-water note, sour warning and refusals;
  - sweet gas: rigorous and free water within 1 mK; sour gas at 10 MPa: rigorous +5.5 mK;
  - methanol gas refused in rigorous mode (the first liquid is not aqueous);
  - envelope: on 142 points of gas v's dew lines (100 ppm, 1 %), a point is flagged exactly where its T is below
    the water dew T at its P; a dry methane / n-butane envelope is never flagged.

**Determinism hash:** 3782a5f5054f315b to 160ce5b5d58c9d2c (223 cases, 18165 numbers; +8 cases, +133 numbers).
Only the new V047 and V048 outputs moved: with them removed, the hash is 3782a5f5054f315b.

**For the owner:**
1. **V047:** a tolerance for the dew T at the measured y against the data, or keep it printed only.
2. **V048:** tolerances against HYSYS, or keep it report-only.
3. **B1 / B2 basis near 0 C:**
   - B1 is the EOS liquid; its P_sat is 3.0 % below IAPWS at the triple point (593.41 against 611.657 Pa) and
     +6.2 % at 263.15 K. B2 is IAPWS ice.
   - So near 0 C the frost point can lie above B1 even where real ice would melt.
   - Gas a, 100 ppm, 10 MPa: B1 is 272.52 K, and there is no frost point up to 273.16 K.
   - Keep as built, or put ice on the EOS liquid's basis?
4. **Water content basis:** per standard volume of the wet gas, as built. Is that right, or should it be per dry
   gas?
5. **Contract:** wire the dew point and water content into the API / flowsheet contract now, or later?

## D112. Owner's rulings on D111: hash approved; V047 printed, V048 gas a blocking; ice on the EOS liquid's basis; content basis labelled; contract later (owner's rulings, 2026-11-18; built by [Opus])

Rulings on D111's five questions, and how each was built:
1. **Hash 160ce5b5d58c9d2c approved;** PR #37 merged (875992e).
2. **V047:** the dew T at the measured y against the data stays printed only, until M4-7.
3. **V048:**
   - Gas a is blocking: dew T within 1 K, water content within 3 %. It passes: worst +0.67 K and -2.81 %.
   - Gas s is report-only until M4-7, keeping its placeholder tolerances.
4. **Ice on the EOS liquid's basis, anchored at 273.16 K, with the IAPWS shape below:**
   - Built as `f_ice = A f_ice,IAPWS(T, P)`, with A constant.
   - A makes `f_ice` equal the EOS liquid water's fugacity at the triple point (273.16 K, 611.657 Pa):
     `ln A = ln f_L,EOS(Tt, pt) - ln f_ice,IAPWS(Tt, pt)`, about ln 0.970.
   - The T and P dependence (sublimation curve and Poynting term) stays IAPWS's.
   - Check: below the anchor, the ice / EOS-liquid ratio follows water's enthalpy of fusion. At 272.0 K and
     0.1 MPa it implies 6.06 kJ/mol (test: within 5 % of 6.0).
   - Every dew point below 0 C, B1 and B2, carries the note "ice anchored to the EOS liquid water at 273.16 K ...
     (EOS P_sat at 273.16 K: 593.41 Pa, -2.98 % from IAPWS 611.657 Pa)", computed from the package.
   - Effect on V048: the nine frost points rise by 0.32 to 0.41 K.
   - Gas a at 100 ppm and 10 MPa still has no frost point. Its B1, 272.52 K, is where ice is no longer more stable
     than the EOS liquid; this matches ice melting at about 272.4 K at 10 MPa.
   - At 273.15 K and 0.1 MPa, 0.01 K from the anchor, ice is not quite more stable than the EOS liquid, so no ice
     content is reported (with a note).
5. **Content basis, the one that reproduces HYSYS R13, as default and labelled.**
   - **Not decidable from R13.** The readout's mg/Sm3 and lb/MMscf cells and HYSYS's standard conditions are all
     empty (D102). The mole fraction is the same on either basis.
   - Built: `ContentBasis` (`WetGas`, `DryGas`) in `WaterDewOptions`, carried on `WaterContent` and named in its
     notes. The default stays `WetGas` until a readout decides.
   - Drafted for the owner's approval (not in HYSYS_REQUESTS until approved, as D95): **R15.** Gases a and s,
     saturated (HYSYS's saturate utility) at 25 C and 1 and 7 MPa. Read the water content in mg/Sm3 and lb/MMscf,
     HYSYS's standard conditions for each, the water mole fraction, and whether HYSYS's standard volume is of the
     wet or the dry gas, if it says. The basis is the one of ours (wet or dry, at HYSYS's stated conditions) that
     reproduces HYSYS's numbers from its own mole fraction.
6. **The contract** (dew point and water content in the API / flowsheet contract) is later: task M4-11, after 4 and
   5.

**Determinism hash:** 160ce5b5d58c9d2c to 04ddacffe9c0ec8e (223 cases, 18165 numbers).
- Only the two V048 dew-T cases moved: their nine `t_frost` values.
- Without those two cases, the hash is 73feb75f6defff2b with this code and with main's.
- `tools/check-local.sh` passes.

## D113. M4-11: the water dew point and water content in the flowsheet contract (owner's rulings, 2026-11-18; built by [Opus])

Task M4-11 (D112 item 6), built before the R15 readout at the owner's request, with the content basis's default left
as it is. The owner chose the contract shape (2026-11-18): a structured block, opt-in, the engine's units, a
flowsheet-level basis key. As built (ARCHITECTURE 6):
1. **`waterDew`** (flowsheet level, beside `waterHandling`): null or false, off (the default, so no existing output
   changes); true, every solved material stream (feeds and valve outlets) gets a `waterDew` block, with the
   flowsheet's `waterHandling`.
   - `dewPoint`: `water_dew_t` at the stream's P; `dewPressure`: `water_dew_p` at its T. Each is
     `{ basis, temperature, pressure, notes }` (K, Pa), `basis` `"liquid"` (B1) or `"ice"` (B2).
   - `content`: `water_content` of the stream's dry gas at its T and P, `{ basis, moleFraction, contentBasis,
     contentBasisProvisional, mgPerSm3, mgReference, lbPerMmscf, lbReference, notes }`. Engine units: mg/Sm3 at
     ISO 13443 (15 C, 101.325 kPa) and lb/MMscf at 60 F, 14.696 psia; each reference `{ name, temperature,
     pressure }`.
   - `frostPoint`, `frostPressure`, `iceContent`: only below 0 C (D95 B2). Where none was found, the liquid
     member's notes say why (the engine's notes).
   - `notes` are the engine's: `SUBCOOLED_NOTE`, `FROST_NOTE`, the EOS-basis note (D112), `HC_LIQUID_NOTE`, the
     free-water note and sour warning (free-water mode inherits its refusals and warnings), the content basis.
2. **Two new reason codes** (closed list, D20), in the block's `reasons` for a liquid member with no number:
   - `noWater`: "the stream has no water" (dew point and dew pressure; the content is still given) or "water is not
     a compound of this flowsheet" (all three);
   - `waterDewFailed`: a refusal or no root, with the engine's text, and a warning on the stream.
3. **`waterContentBasis`**: null, the engine default `wet_gas`, **provisional until the HYSYS R15 readout (D112)**:
   `contentBasisProvisional: true`, the note "content basis: engine default, provisional until HYSYS R15 (D112)" and
   the solve's info line say so. `"wet_gas"` or `"dry_gas"` named: not provisional. Any other value: `invalid`.
- **Tests:** `crates/api/tests/water_dew.rs` (7): off by default; every member's basis, references and content
  basis; dew T and dew P at the saturated content return the stream's T and P (1e-6 K, 1e-8 relative); `dry_gas`
  is `y / (1 - y)` per volume; below 0 C B1 + B2 with their notes and the ice content; free water's notes and sour
  warning; a rigorous refusal (methanol-rich liquid) as `waterDewFailed`; `noWater` both ways; a valve outlet.
- **No validation case added:** the engine's numbers are V047 / V048's (D111, D112); the contract only carries them.
- **Determinism hash:** unchanged (04ddacffe9c0ec8e): the block is opt-in and no validation case asks for it.
- **For the owner:** after R15, if the basis is dry gas, the default changes in `WaterDewOptions` and the contract's
  null; `contentBasisProvisional` then goes away (or stays false).

## D114. M4-10: free-water mode in the PH, PS and vapour-fraction flashes and valve outlets (owner's rulings, 2026-11-18; built by [Opus])

Task M4-10 (D108 item 1). The owner's three rulings, asked before any change (2026-11-18):
1. **Vapour fraction:** of the whole stream, the free water included (the PT flash's `beta`; HYSYS's convention).
   VF 1 is the dew point with no liquid at all (hydrocarbon or free water); VF 0 the bubble point.
2. **A PH / PS target inside a jump of h(T) (or s(T)):** the lever rule at the jump (as THERMO-DESIGN 8.5 step 5),
   with a note. The same rule meets a vapour fraction inside a jump of beta.
3. **Where pure liquid water cannot exist** (T at or above water's EOS Tc, no liquid root, or P below its EOS
   saturation pressure): the non-PT flashes give the free-water flash's undersaturated branch (the EOS phases alone,
   water dissolved, no aqueous phase) with a note. **The PT flash keeps its D103 refusal.**
- **As built** (`crates/flash`):
  - `flash_ph_water`, `flash_ps_water` (`ph.rs`): the Stage A solve in T of `flash_ph` / `flash_ps` with each nested
    flash the free-water one; no K-value warm start from a result with free water. The water alpha switch (D71) is
    handled as in the rigorous solve. `WaterHandling::Rigorous` is `flash_ph` / `flash_ps` exactly.
  - `flash_p_vf_free_water`, `flash_t_vf_free_water` (`free_water_flash.rs`): an outer loop in T at fixed P, or in
    ln P at fixed T, on the free-water PT flash. Between 0 and 1, Brent on `beta - VF` (1e-9 K, 1e-12 in ln P);
    at 0 and 1 the phase boundary by bisection, with the state on the specification's side. Search limits 20 to
    3000 K (as 8.5) and 1 kPa to 1 GPa. Note `FREE_WATER_VF_NOTE`.
  - **Lever rule at a jump** (`lever_state`): the phases either side taken together (a phase on both sides with
    the mean of its compositions at T +- 1e-6 K), at the jump's T (or P). At an invariant point their number is the
    number of components present plus one, so the amounts follow exactly from the component balances and the
    specified value. Any other count, or a negative amount, is an error, never a silent answer.
  - **Ruling 3:** `free_water.rs` gained an internal branch with no aqueous phase (`Ctx::aqueous`); the PT path is
    unchanged arithmetic. The refusals by component identity (the hydrophilic set, SO2) are factored out and run
    first in every free-water flash; the free-water note and the CO2/H2S warning carry through.
  - A feed without water: the rigorous result with the no-water note alone (D105), in every flash.
  - **Which solution (D11):** the free-water VF search starts at the rigorous flash's primary solution for the
    same specification (or 298.15 K / 0.1 MPa) and takes the first crossing from there; other solutions are not
    searched for, and no "another state" note is given in free-water mode.
- **API** (`crates/api/src/lib.rs`): feed streams fixed by PH, PS, P-VF or T-VF, and valve outlets, use the new
  flashes under `waterHandling: "free_water"`. The D108 warning "free-water mode applies to PT flash only; ..." is
  gone (it no longer applies anywhere). A valve outlet's free water is `liquid2` with the `freeWater` reason, and its
  flash notes are reported as info lines on the outlet (free-water mode only; rigorous output unchanged). The solve's
  info line names every flash.
- **Tests:** `crates/flash/tests/free_water_energy.rs` (7):
  - PT -> PH -> PT and PT -> PS -> PT in free-water mode on five states (V030's three-phase feed at 313.15 K and
    400 K, methane / water, methane / n-hexane / water at 250 K, pure water): worst |dT| 1.6e-11 K, worst amount
    3.1e-14 (bounds 1e-6 K, 1e-8); same phases and free-water index.
  - Methane / water at 500 K, 1 MPa: the PT flash refuses; the PH flash at the rigorous vapour's h returns 500 K,
    one phase, no aqueous phase, with the note.
  - Propane / water at 1 MPa: a PH target inside the jump gives three phases at 300.606859 K, h within 1e-7, balance
    within 1e-12; the P-VF flash inside the jump and at VF 0 give the same temperature within 1e-6 K; the T-VF flash
    at that temperature gives 1 MPa within 1e-6.
  - Pure water at 1 atm: a PH target between liquid and vapour gives the EOS saturation temperature (lever rule).
  - VF 0.3, 0.55, 0.75 at fixed P and T on V030's feed: beta within 1e-9, and the PT flash at the result gives it
    back within 1e-8.
  - VF 1 equals the M4-3 free-water dew point: `water_dew_t` within 1e-6 K, `water_dew_p` within 1e-6 relative.
  - Refusals (methanol, SO2) in all four flashes; the sour warning; no-water feeds; Rigorous = `flash_ph`.
  - `crates/api/tests/free_water.rs`: PH, PS, P-VF, T-VF feeds and the valve outlet (replacing the two warning
    tests).
- **Determinism hash:** unchanged (04ddacffe9c0ec8e): no validation case uses free water outside the PT flash, and the PT path is unchanged.
- **For the owner:**
  - `water_dew_p` (M4-3) finds no dew pressure for methane with 0.1 % water at 300 K (search to 1e8 Pa); the VF 1
    flash gives one. The test uses 1 % water. Not changed here (M4-3 code).
  - D11 among several free-water VF solutions: only the crossing nearest the rigorous solution is found (above).

## D115. Water dew pressure: no miss, but a content minimum and two dew pressures; the free-water VF flash's false dew point (owner's rulings, 2026-11-18; built by [Opus])

Follows D114's two "For the owner" items.
- **Root cause (D114 item 1 was a false lead):** for methane with 0.1 % water at 300 K, PR, the saturated water
  content of the dry gas has a minimum of 1.1038e-3 near 9.2 MPa (1.236e-3 at 5 MPa, 1.292e-3 at 15 MPa). It never
  reaches 1e-3, so **no water dew pressure exists**, and `water_dew_p` was right to refuse. The free-water T-VF
  flash's 15.4 MPa was false: there the single methane phase's label flips from vapour to liquid (the phase
  identification parameter), and the M4-10 VF 0 / 1 boundary search took that flip for a dew point.
- **Owner's rulings (2026-11-18):**
  1. A VF boundary, or a VF jump, is accepted only where the phases change. A label-only flip gives
     `SpecNotReachable` with the reason. Regression: 0.1 % at 300 K refused by both; the comparison at 0.1 % moved
     to 290 K.
  2. Two dew pressures exist just above the minimum (free water only between them). **The lowest is primary**
     (met on compression from low P, as D11's lowest-pressure rule); the others are listed with a note.
  3. Contract: **note only**. `WaterDewResult::others` in the engine; the flowsheet contract's shape is unchanged,
     and the note naming the other pressure goes in `dewPressure.notes`.
  4. Every free-water VF result carries the note "free-water mode: other states with this vapour fraction are not
     searched" (`FREE_WATER_VF_OTHERS_NOTE`; wording confirmed).
- **As built:**
  - `water_dew_p`: the solve from the Raoult estimate as before, then a scan of ln P over the search range (step
    0.2) for every dry / wet change of the flash, each solved by the same confirmed solver within its interval.
    The roots are merged (1e-6 in ln P) and sorted, the lowest primary. With none, the reason gives the smallest
    saturated content seen on the grid and where. Pairs closer than one grid step can be missed (the Raoult solve
    still runs). Frost pressures are not scanned.
  - The free-water VF flashes: two states either side of a boundary or jump are different phases only when the
    number of phases changes, free water appears or goes, or a paired EOS phase's Z changes by more than 1e-3
    relative (`Z_JUMP`; the two sides are within 2e-6 K or 2e-9 in ln P).
  - `water_dew_t`: no change. The saturated content rises with T at fixed P, so there is one root. The sweep finds
    no state where the VF flash solves and `water_dew_t` misses.
- **Results:** 0.12 % water at 300 K, dew pressures 5.394433e6 and 1.288353e7 Pa (free water), 5.393669e6 and
  1.288655e7 Pa (rigorous); the free-water VF 1 flash gives the lower within 1e-6.
- **Tests:**
  - `crates/flash/tests/free_water_energy.rs`: `vapour_fraction_one_is_water_dew_point` (0.1 %; 5 MPa and 290 K
    agree, 300 K refused by both, both modes); `two_water_dew_pressures` (both modes, wet only between);
    `sweep_vf_against_water_dew`; the new note in `vapour_fraction_interior`.
  - Sweep (methane, 0.01 % to 2 % water, 270 to 350 K and 0.1 to 30 MPa, free water): 28 states agree (1e-6), 14
    have no dew point in either, 12 are found by the water dew point module only. The VF flash fails those 12 in
    two ways, both explained (the test allows only these):
    - The free-water PT flash's successive substitution does not converge just inside the dew point, e.g. 290 K,
      192585.41 Pa, 1 % water (5e-5 above the dew pressure). An M4-2 defect, left for a follow-up.
    - At 30 MPa the dense single phase at the dew point is labelled liquid, so the VF 1 search does not count it
      as vapour (`SpecNotReachable`). The rigorous saturation flashes report such a bulk phase as vapour (D73).
      Whether the free-water VF 1 flash should do the same is a modelling choice for the owner.
- **Determinism hash:** unchanged (04ddacffe9c0ec8e). No validation case uses `water_dew_p` or the free-water VF
  flashes.
- **For the owner:** (1) the free-water PT flash's non-convergence above (follow-up); (2) the VF 1 dense-phase dew
  point (label liquid): count it as vapour, as the rigorous flashes do, or refuse as now.

## D116. Owner's rulings on D115: the free-water PT flash's convergence is task M4-12; the VF 1 dense phase is the gas (owner's rulings, 2026-11-18; built by [Opus])

1. **Free-water PT flash non-convergence: its own task, M4-12, high priority** (ordinary free-water PT results
   fail too, not only the VF flashes). Scope: give the free-water solver (`crates/flash/src/free_water.rs`) the
   rigorous flash's convergence aids (dominant-eigenvalue acceleration and a Newton finish), then make the sweep's
   excused states required passes. Regression case: methane with 1 % water at 290 K, 192585.41 Pa. Not started here.
2. **At VF 1 the single non-aqueous phase is the gas, whatever its label** (D115 ruling 1: a label flip is not a
   phase change, so a label must not decide whether VF 1 is reachable either). It is reported as vapour, as the
   saturation flashes do (D73): re-evaluated on the vapour root, vapour fraction 1, with `DENSE_GAS_NOTE` where the
   phase identification parameter labels it liquid. (D73 itself adds no note; this one names the relabel.)
- **As built:** `free_water_flash.rs`: the VF 1 side test counts one phase with no free water as the gas;
  `as_gas` relabels the result. VF 0 is unchanged.
- **Tests:** `vapour_fraction_one_dense_gas` (methane with 0.01 % water, 30 MPa: the M4-3 free-water dew
  temperature within 1e-6 K, label vapour, vapour fraction 1, the note; the PT flash there labels the phase
  liquid). In the sweep, 34 states agree (was 28), 14 have no dew point in either, and 6 are found by the water
  dew point module only (was 12). All 6 are the free-water PT flash's non-convergence, now the only excuse the
  test accepts (M4-12). Methane with 0.1 % water at 300 K is still refused, now as "no state with vapour fraction 1
  up to the search limit".
- **Determinism hash:** unchanged (04ddacffe9c0ec8e). No validation case uses the free-water VF flashes.

## D117. M4-12: the free-water PT flash's convergence (task M4-12, D116 ruling 1; built by [Opus], 2026-11-18)

- **Root cause** (methane 1 % water, 290 K, 192585.41108604334 Pa, the state the T-VF flash met; free-water dew
  pressure 192576.19 Pa): not slow convergence. Plain successive substitution reached a change of 3e-10 in two steps
  and then cycled with period two at 1.8e-9 in the gas's `ln x_w`, above its tolerance (`0.1 tol` = 1e-11), for all
  2000 steps. The cycle comes from Q's minimisation (`q_rachford_rice`): with the aqueous amount (4.7e-7) below the
  start floor of 1e-6, Newton on Q lands within a gradient of about 2e-9, after which every step's decrease of Q
  (about 1e-20) is below the rounding of Q (2.2e-16) and is rejected. The aqueous amount is resolved only to about
  1e-11; the gas's `x_w` amplifies that by `1 / z_w` = 100. Just inside a dew point only (aqueous amount below 1e-6).
  `q_rachford_rice` is not changed (the rigorous multiphase flash uses it and finishes by Newton).
- **As built** (`free_water.rs`, `Ctx::solve`, `Ctx::newton`): dominant-eigenvalue extrapolation of the EOS
  phases' `ln phi` after every `dem_every` plain steps, accepted only if the Gibbs energy does not rise (8.2 step 4);
  after `max_ss` steps without convergence, or a stall (eigenvalue above 0.95), one Newton finish on G in the EOS
  phases' mole numbers plus the aqueous amount, in a trust region with the multiphase flash's safeguards (each
  component's largest holder dependent, no amount more than 90 % of the way to zero, the gradient decrease below
  1e-9, a phase pinned below 1e-13 three times is lost). The aqueous phase is pure water at fixed fugacity (no second
  derivative). Converged when the largest fugacity residual is below `0.1 tol` (unchanged); without an aqueous phase
  the result must not be supersaturated in water. If the Newton fails, successive substitution goes on; never an
  unconverged state. Diagnostics report the extrapolations and Newton iterations.
- **Tests:** `m4_12_just_inside_water_dew_point` (both pressures: aqueous phase, balance below 1e-12, pure liquid
  water's ln f in the gas within 1e-11, residual below 1e-11; the failing state now 15 steps and 1 Newton
  iteration). `sweep_vf_against_water_dew`: 40 agree, 14 with no dew point in either, none excused (was 6); the
  excuse is removed. All free-water tests pass.
- **Iterations on the M4-2 limit-test states** (24 states): unchanged, 2 to 5 SS steps, no extrapolation, no Newton
  (all converge before `dem_every`).
- **Determinism hash:** unchanged (04ddacffe9c0ec8e).

## D118. Q's minimisation: early stops measured; active set and explicit rounding stop; free-water residual test (owner's request after D117, ruling "fix both", 2026-11-18; built by [Opus])

- **Step 1, measurement** (temporary diagnostic, switched on by an environment variable, not committed). "Early" means `q_rachford_rice` exited without the free
  gradient below 1e-14. Runs: the fs-flash tests (the 1000-state full pool included), the validation cases, and the
  1000-state pool (V041's generator) as rigorous `flash_pt`, and with 1 % to 40 % water in both water modes (3000 flashes).
  - Pool: 508 early exits (multiphase 219 without a move and 2 at the iteration limit; free water 287 without a
    move). Tests: multiphase 1635 and 29, free water about 2360. Validation: 43. Worst gfree 11.7.
  - Two kinds. (a) Rounding: the line search halves to 2^-34 and more because Q's decrease is below its rounding;
    gfree up to about 1e-7. (b) Active-set dead end: a phase at zero with a negative gradient was free, but its
    Newton direction was negative, so the step to the bound had zero length and nothing moved; gfree O(1), beta not
    Q's minimum (e.g. [0, 0.603, 0.114]).
  - Effect, against a run that kept stepping while the gradient fell: the rigorous flash's Newton finish absorbs it
    (pool bit-identical; with water, amounts within 3e-11 and the same worst residual; validation: V042 n-butane
    AAD and bias in the 14th digit). Free water: 2 of the 498 pool results were reported with residual above the solver's
    `0.1 tol` = 1e-11 (9.07e-11, 1.72e-11; below the flash tolerance 1e-10). Its settled-steps test passed on a
    Rachford-Rice result off by the same amount at every step.
  - The owner's step 2 as first written (accept a stop below rounding, else NotConverged) would have left those two
    and turned the dead ends into errors; the owner ruled "fix both".
- **Fix 1 (`free_water.rs`):** successive substitution is converged only when the steps have settled (change below
  `0.1 tol`) and the fugacity residual of the phases with an amount is below `0.1 tol`; settled with a larger
  residual goes to the Newton finish. An extrapolation whose Q cannot be minimised is not taken. Tolerances
  unchanged.
- **Fix 2 (`multiphase.rs`, `q_rachford_rice`):** a phase at zero whose Newton direction points below zero stays at
  zero and leaves the free set; the direction is solved again. Where no step changes Q or beta (or at the
  iteration limit), the stop is accepted only if the predicted decrease `-g.d / 2` is at most `Q_ROUNDING` = 8 ulp
  times `max(|Q|, 1)`; otherwise `FlashError::NotConverged` ("multiphase Rachford-Rice (minimisation of Q)").
  Gradient test unchanged (1e-14). The multiphase caller passes the error on; the 3000 pool flashes and the fs-flash
  tests do not raise it.
- **Result:** pool: only the two free-water states change (worst residual 6.8e-12); all other 2998 bit-identical; no
  new errors. All tests pass.
- **Test:** `free_water_residual_random_pool` (free_water.rs): the pool with water, every converged free-water
  residual below `0.1 tol` (498 solved).
- **Determinism hash:** unchanged (04ddacffe9c0ec8e).

## D119. HYSYS R15: the water content basis is the wet gas; default decided; V049 (owner's readout and task, 2026-11-18; built by [Opus])

R15 received (`validation/hysys/2026-11-18-R15/`, 19 screenshots, SHA-256 table in its README; test reference only,
D25). It settles D112's ruling 5 and D113's provisional default.

- **Basis, as checked:** HYSYS's `Water Content[Gas]` is per standard volume of the **wet** (whole) gas.
  - `y MW 1e6 / WC` (MW_w = 18.0151, HYSYS's, R12) is one standard molar volume at all 8 points (4 gas states, y from
    6.0e-4 to 2.8e-3, and 4 aqueous phases, y 0.9944 to 0.9999), constant to 1e-8 relative.
  - Dry basis (`y / (1 - y)`) gives a different volume at every gas point (23.659 to 23.711 m3/kmol): rejected.
  - HYSYS states no standard conditions and no wet / dry wording; the conclusion is from the numbers alone.
- **Implied volumes and the exact ideal-gas ones (engine standards unchanged: ISO_13443, STD_60F; HYSYS's constants
  not adopted, no fit):**

| Unit | HYSYS implied | Exact ideal gas | Relative |
|---|---|---|---|
| STD_m3 | 23.6444354 m3/kmol (-> 14.9952 C at 101.325 kPa) | 23.6448300 (ISO 13443, 15 C) | -1.7e-5 |
| Nm3 | 22.4139994 m3/kmol (-> 0.0004 C) | 22.4139695 (0 C) | +1.3e-6 |
| MMSCF | 379.45991 scf/lbmol (-> 15.538 C at 14.696 psia) | 379.48276 (60 F) | -6.0e-5 |

  The offsets are HYSYS's own rounded constants; not explained, not fitted.
- **Default:** `ContentBasis` stays `WetGas`, `waterContentBasis` null means `"wet_gas"`. No longer provisional:
  `contract.rs` doc, the contract's provisional note and info text removed, ARCHITECTURE 6 and THERMO-DESIGN 9
  updated. `contentBasisProvisional` stays in the block, always `false`, so the contract's shape is unchanged (say if
  you want the field removed).
- **Unit check, V049 part 1 (blocking, 1e-4 relative):** the engine's `mg_per_sm3` (ISO 13443) and `lb_per_mmscf`
  (60 F) from HYSYS's own y and MW 18.0151, against HYSYS: mg/Sm3 -1.7e-5 at all 8 states (4 gas, 4 aqueous), lb/MMscf
  -6.0e-5 at the 4 gas states (HYSYS gave none for the aqueous phase). Passes.
- **mg/Nm3:** the engine has no 0 C reference, so no unit was added. Open item: HYSYS's mg/Nm3 (2232.25972, 480.332668,
  2266.09411, 548.838915) would be reproduced to 1.3e-6 by one.
- **Parity, V049 parts 2 and 3 (report-only):** engine saturated y_H2O of R13's dry gas at HYSYS's T and P. Rigorous and
  free-water agree to 0.04 %. The dry gas differs from HYSYS's vapour slightly (CO2 and H2S dissolve in the 10 kgmole/h
  water), not corrected.

| State | HYSYS y | Rigorous, engine / HYSYS - 1 | Free water |
|---|---|---|---|
| a, 22.381 C, 1 MPa | 2.77732946e-3 | +0.075 % | +0.075 % |
| a, 24.5587 C, 7 MPa | 5.97619560e-4 | -1.41 % | -1.41 % |
| s, 22.3518 C, 1 MPa | 2.81942549e-3 | -0.53 % | -0.52 % |
| s, 24.5274 C, 7 MPa | 6.82853556e-4 | -6.21 % | -6.17 % |

  Gas a is inside V048's 3 % at both states. Gas s is inside 3 % at 1 MPa and 6.2 % low at 7 MPa, as V048's gas s
  (CO2 / H2S k_ij, report-only until M4-7).
- **k_ij, HYSYS (R15) minus engine default** (engine package of V048, database k_ij, at 295 K; nothing changed):

| Pair | HYSYS | Engine | Diff |
|---|---|---|---|
| N2-CO2 | -0.0200 | -0.0160 | -0.0040 |
| N2-H2S | 0.1676 | 0.1520 | +0.0156 |
| N2-C1 | 0.0360 | 0.0446 | -0.0086 |
| N2-C2 | 0.0500 | 0.0573 | -0.0073 |
| N2-C3 | 0.0800 | 0.0719 | +0.0081 |
| N2-H2O | -0.3156 | 0.4778 | -0.7934 |
| CO2-H2S | 0.1000 | 0.1060 | -0.0060 |
| CO2-C1 | 0.1000 | 0.1146 | -0.0146 |
| CO2-C2 | 0.1298 | 0.1134 | +0.0164 |
| CO2-C3 | 0.1350 | 0.1121 | +0.0229 |
| CO2-H2O | 0.0445 | 0.1896 | -0.1451 |
| H2S-C1 | 0.0850 | 0.0820 | +0.0030 |
| H2S-C2 | 0.0840 | 0.0768 | +0.0072 |
| H2S-C3 | 0.0750 | 0.0708 | +0.0042 |
| H2S-H2O | 0.0819 | 0.1432 (k(T), 295 K) | -0.0613 |
| C1-C2 | 0.00224 | 0.00212 | +0.00012 |
| C1-C3 | 0.00683 | 0.00690 | -0.00007 |
| C2-C3 | 0.00126 | 0.00138 | -0.00012 |
| C1-H2O | 0.5000 | 0.4977 | +0.0023 |
| C2-H2O | 0.5000 | 0.4888 | +0.0112 |
| C3-H2O | 0.5000 | 0.5339 | -0.0339 |

  HYSYS notes some pairs (e.g. CO2-H2O) are temperature dependent; its values are those at the case state. HYSYS's
  N2-H2O is negative: engine +0.478.
- **Hash:** 04ddacffe9c0ec8e to 7c9b607559089c23 (228 cases, 18205 numbers; +5 cases V049, +40 numbers). Only V049 moved it: without those cases it is 04ddacffe9c0ec8e.
- **Open:** mg/Nm3 (above); whether to drop `contentBasisProvisional`; the gas-s differences wait for M4-7.

## D120. `contentBasisProvisional` removed from the contract (owner's ruling on D119, 2026-11-18; built by [Opus])

The member was always `false` since R15 (D119) and nothing reads it. Removed from the `waterDew` content block
(`contract.rs`, `lib.rs`, ARCHITECTURE 6, the API tests; a test asserts it is absent). If a default is ever
provisional again, the engine says so in the `notes`, as absent properties give their `reasons` (D20). Hash unchanged
(7c9b607559089c23).

## D121. mg/Nm3 in the water content: normal conditions, 0 C and 101.325 kPa (DIN 1343) (owner's ruling on D119, 2026-11-18; built by [Opus])

HYSYS R15 shows mg/Nm3 beside mg/STD_m3 and lb/MMSCF (D119). The engine had no 0 C reference; added:
- **Reference:** `NORMAL_DIN_1343`, "normal conditions, 0 C and 101.325 kPa (DIN 1343)", 273.15 K, 101325 Pa. The
  molar volume is the ideal gas's `R T / P` with the engine's R, exactly; no HYSYS constant (D119).
- **Engine:** `mg_per_nm3(y, mw)`; `WaterContent` gets `mg_per_nm3` and `nm_reference`, on the same content basis as the
  other units (wet gas by default).
- **Contract:** the `waterDew` content block gets `mgPerNm3` and `nmReference` (`{ name, temperature, pressure }`,
  ARCHITECTURE 6). The existing members are unchanged.
- **Unit check, V049 part 4 (blocking, 1e-4 relative):** the engine's mg/Nm3 from HYSYS's own y and MW 18.0151 against
  HYSYS's mg/Nm3: +1.3e-6 relative at all four gas states (2232.25972, 480.332668, 2266.09411, 548.838915 mg/Nm3). R15
  gave mg/Nm3 for the gas states only (not the aqueous phase), so there are four values, not eight.
- **Tests:** flash `content_units` (the conversion and the reference name), API `block_and_round_trip` and
  `content_basis_key` (the reference and mg/Nm3 = mg/Sm3 x 288.15 / 273.15).
- **Determinism hash:** 7c9b607559089c23 to 0e41e00b1ced3f1e (229 cases, 18209 numbers; +1 case, +4 numbers). The new
  V049 part 4 case only: without it the hash is 7c9b607559089c23, main's (D119, D120). No existing output moved.

## D122. M4-4: hydrate formation, sI and sII, [MSR88]; V044 (owner's rulings, 2026-11-18; built by [Opus])

Task M4-4 (design D97, D98, D99). Not mechanical.
- **Engine** (`crates/flash/src/hydrate.rs`): `hydrate_t` (formation T at P) and `hydrate_p` (P at T).
  - van der Waals-Platteeuw with [MSR88] Tables 1, 3 and 6 as one set: Eq. 9 with `T0 = 273.15 K`, `Tbar = (T + T0)/2`
    (Eq. 8), C in K/atm (Eq. 4). D98: dmu0(ice) = dmu0(liq); only dCp(ice) = 0.
  - sI and sII both solved; the higher T (lower P) is reported as `structure`, the other in `other`. Also reported:
    `water_reference` (liquid water at or above 0 C, ice below), `ln_a_w`, the cage occupancies of every former, the
    residual, and the notes.
  - Solve: scan up from `t_min` (2 K steps, grid points on both sides of 0 C) or `p_min` (0.2 in ln P), first
    crossing, then Brent. A failing state breaks the bracket. Scanning from the low end is needed: at high P the
    volume term can make the hydrate unstable again (propane), and dense states can fail (CO2 at 100 MPa).
  - At 0 C, where the hydrate is stable against ice but not against liquid water, the result is 0 C with
    `QUADRUPLE_NOTE`.
- **Owner's rulings (2026-11-18):**
  1. Ethane: the reference is rerun at Deaton and Frost's gas (97.1 %, CH4 0.8, C3H8 2.1); the D98 tolerance stays.
     The first run failed (engine 5.19 / 5.75 % against the session's pure-ethane 2.8 / 2.6 %): the 2.1 % propane
     is not an sI former in [MSR88] and only dilutes the ethane. The rerun (`validation/reference/hydrate_ethane_reference.py`,
     the session's method with a mixture) reproduces the session's pure-ethane SRK result first (2.79 %, 2.58 %), then
     gives 4.29 % (liquid) and 5.25 % (ice) with SRK, all points solved. The reference EOS failed 6 of 20 liquid points,
     the session's script limit, so SRK is the reference.
  2. Search ranges T 200 to 320 K and P 1 kPa to 100 MPa (the design's 0.1 MPa lost D&F propane at 261.21 K, 99.77
     kPa). A note for results outside the [MSR88] fitted data range: **open**, since [MSR88] Table 5's ranges are not
     transcribed (HYDRATE-NOTES gives only "489 points"). Needs the owner's transcription.
  3. sH formers: the proposed list (THERMO-DESIGN 9), **provisional**. Only isopentane is in the database. To be cited
     against Sloan and Koh, Clathrate Hydrates of Natural Gases, 3rd ed. (2008), with the exact table, before it is
     final (D99). Open item.
  4. Water side confirmed: the feed's dry gas saturated with water at (T, P), free water present, as HYSYS. Every result
     carries "assumes free water present" (D97 wording). Rigorous: `ln a_w = ln(f_w^gas / f_w^pure liquid)` of the
     saturated state (`water_dew::saturated_feed`, the water content's solve); free water: `a_w = 1`; below 0 C the gas
     is saturated against ice (D112 basis), `ln a_w = 0`. The free-water refusals and warnings carry over. The
     undersaturated-gas hydrate point is an open item, not M4-4.
  5. V044: the pure gases in free-water mode, CO2 rigorous; the mode named in each point.
  6. Wording provisional until hydrates enter the contract: the inhibitor refusal ("hydrate formation refused: {name} is
     a hydrate inhibitor; its effect needs the water-inhibitor k_ij (task M4-7), and no correlation is used in its
     place"), `QUADRUPLE_NOTE`, "no sI or sII hydrate forms between ... at this pressure / temperature", the no-former
     refusal. The sH warning is D99's.
  7. R13 Part 3: report-only, no tolerance: engine - HYSYS in K per point (`dt[i]`). HYSYS uses Ng-Robinson, the
     engine [MSR88].
- **V044** (12 cases; `make_cases_m4.py` `v044`; targets `flash.hydrate_p`, `flash.hydrate_t`, `flash.hydrate_branch`).
  Blocking, all pass (D98 tolerance, 2.0 percentage points):
  - methane: liquid 3.45 % (2.3), ice 5.12 % (3.7); bias +3.39, +5.12;
  - ethane 97.1 %: 5.19 % (4.29), 5.75 % (5.25); bias +5.19, +5.75;
  - propane: 1.47 % (1.3), 4.54 % (5.0); bias +1.34, -4.54;
  - identities: every point solves; |r| at the results <= 3.3e-14 (1e-9 in RT); the branch step at 0 C equals the
    volume term to 5.8e-17 (1e-12), and the misprinted dmu0(ice) = 0 fails it by more than 0.39.
  - Reported, not judged: CO2 (rigorous) AAD 18.0 %, bias -18.0 % (-10 % to -30 %, growing with P): PR with one water
    k_ij dissolves almost no CO2 (ln a_w -3e-5 to -9e-5, against about -0.02 from [MSR88]'s Henry's law), so M4-7.
    Methane binaries: ethane 2.95 % (+2.13), propane 7.47 % (-7.47), isobutane 11.35 % (-11.35), n-butane 2.57 %
    (-1.52). Propane's 6 flagged rows 4.32 % (-4.32).
  - R13 Part 3 (rigorous), engine - HYSYS, K, at 1, 3, 7, 10 MPa: gas a +1.469, +1.664, +2.120, +2.349; gas s -0.007,
    +0.197, +0.869, +1.251. All sII, as HYSYS.
- **Hydrocarbon solubility:** with the D90 k_ij, PR dissolves very little methane in water: rigorous and free water
  differ by `ln a_w` about -1e-7 for methane. A known limit (THERMO-DESIGN 9: gas solubility not fitted).
- **Contract:** not wired (neither the STATUS row nor D97 asks for it).
- **Tests:** `crates/flash/tests/hydrate.rs` (branch identity and the misprint, the methane round trip and identity,
  the water side, refusals and warnings, the quadruple point).
- **Determinism hash:** 0e41e00b1ced3f1e (main, D121) to 48029d36a4fa84bc (241 cases, 18708 numbers; +12 cases, +499
  numbers). The new V044 cases only: without them the hash is 0e41e00b1ced3f1e. No existing output moved.

## D123. Hydrate parity check, gas a: no term error; [MSR88]'s sII methane-propane warm bias a known limit; R16 (owner's task and rulings, 2026-11-18; analysis by [Opus])

Task: R13 Part 3 gas a, engine - HYSYS +1.469, +1.664, +2.120, +2.349 K at 1, 3, 7, 10 MPa (D122), growing with P.
HYSYS uses Ng-Robinson, the engine [MSR88]; only measurements decide. No data or engine change.
- **Step 1, diagnosis (no data change):**
  - Every [MSR88] constant in `hydrate.rs` matches the stored transcription (HYDRATE-NOTES: Tables 1, 3, 6), with
    D98's dmu0(ice) = dmu0(liq). The paper itself is not stored, so the check is against the transcription. The
    volume term is `+dV P / (R Tbar)`, dV in cm3/mol x 1e-6, P in Pa: units and sign right, and it lowers T, so it
    narrows the gap (without it the engine would be warmer still, by 0.14 K at 1 MPa and 1.7 K at 10 MPa).
  - Terms at the engine's gas a result (in RT), 1 / 10 MPa: dmu0 0.3888 / 0.3888; dh0 +0.021 / +0.159; dCp -0.000 /
    -0.012; dV 0.002 / 0.021; ln a_w about -6e-6 / -6e-6; small cavities 0.125 / 0.243; large cavities 0.287 / 0.314;
    dr/dT 0.015 / 0.0125 per K. Propane fills 79 % / 62 % of the large cavities; its f/(yP) falls from 0.87 to 0.32
    (ethane 0.92 to 0.49).
  - An independent [MSR88] in Python with the paper's SRK (CoolProp 8.0.0, k_ij 0) and with the reference EOS, dry gas
    a: - HYSYS +1.54, +1.88, +2.61, +3.01 K (SRK) and +1.55, +1.90, +2.61, +2.96 K (reference EOS). The engine's PR
    result lies inside these, slightly cooler. The gap is [MSR88] against Ng-Robinson, not the implementation.
  - The trend with P comes from the large-cavity side (propane and ethane: their Langmuir constants and their falling
    fugacity coefficients), a difference between the two models' constants, which cannot be split further inside
    HYSYS.
  - Variants (engine, rigorous, 1 / 10 MPa): gas a 2.52 / 20.41 C sII; without propane -9.24 / 16.24 C, still sII
    (ethane); methane / propane 0.97 / 0.03, 2.21 / 19.75 C sII; methane / ethane / propane only, 2.68 / 20.59 C.
    Propane sets most of the result; N2 and CO2 move it by about 0.15 K.
  - **No transcription, units or sign error found.**
- **Measurements in store** (Deaton and Frost 1946 Table 2, free water; engine T at the measured P minus the measured
  T): methane-propane, 25 points, 1.0 to 63.8 % propane, up to 4.4 MPa: **+0.38 to +1.20 K** (2.6 % propane, 1.15 MPa:
  +1.20 K). Methane-ethane: -0.44 to +0.38 K. No HYSYS values at these points; no stored data above 4.4 MPa for sII
  mixtures, so the growth with P is not yet judged.
- **Owner's rulings (2026-11-18):**
  1. Data: Deaton and Frost's natural gases A to L from the owner's copy (Tables 1 and 2), to be transcribed by the
     owner. "Butane and heavier" is modelled as n-butane and re-run as isobutane as a sensitivity check; both are
     reported. Points where the two differ by more than the engine - HYSYS gap are report-only.
  2. R16 drafted (HYSYS_REQUESTS): HYSYS hydrate T at the D&F methane-propane points and at gases A to L.
  3. **Known model limit:** [MSR88] (with PR, as built) is 0.4 to 1.2 K warm for sII methane-propane against Deaton and
     Frost (up to 4.4 MPa). Recorded, not corrected.
  4. No engine change unless the high-pressure data show a term error.
- **Open:** the transcription of gases A to L (owner); R16 (owner's HYSYS run); then a report-only V044 part, engine and
  HYSYS against the data, with a tolerance proposed to the owner before any run is judged.
- **Determinism hash:** unchanged (48029d36a4fa84bc): no case added.

## D124. Deaton and Frost natural gases A to L: transcription, gas L's reading, engine against the data (D123 step 2; owner's rulings, 2026-11-18; built by [Opus])

- **Transcription:** Deaton and Frost 1946 Table 1 p. 13 (analyses of the natural gases A to L) and Table 2 p. 14
  (hydrate t, P; 99 points, all above 32 F), from the owner's screenshots, stored unedited in
  `validation/literature/hydrate/raw/` with SHA-256 (`validation/literature/hydrate/README.md`). Script
  `build_df_natural_gases.py`, output `deaton_frost_1946_natural_gases.csv` (the layout of `deaton_frost_1946.csv`).
  Every value as printed (G and I sum to 100.1 and 99.9). P rises with t in every gas. The pure-gas columns agree with
  the stored transcription. **Owner's spot-check:** 5 random rows (A, E, B, H analyses and t / P; L's t / P) match.
- **Gas L (owner's ruling):** the four values below CO2 (.2, 96.5, .9, 1.8) are N2 0.2, CH4 96.5, C2H6 0.9, butane
  and heavier 1.8, no propane. The printed heating value decides it: the propane reading gives 1036 Btu against the
  printed 1056 (-20); butane and heavier at about 38 Btu per %, the value gases B, J and K imply, gives 1059 (+3); the
  other gases fit within about 5. The column alignment suggests the propane reading, so gas L is report-only and both
  readings are run.
- **Cases (V044, report-only):** `flash.hydrate_t_data`, the engine's formation T at each measured P minus the measured
  T, rigorous, PR with the database k_ij. Butane and heavier as n-butane, re-run as isobutane (D123). Five cases: gases
  A to K and gas L (as ruled), each with n-butane and with isobutane; gas L's propane reading. Identity checks only
  (every point solves; |r| <= 1e-9); no accuracy check until the owner sets a tolerance.
- **Results (engine - measured, K):**
  - Gases A to K, 90 points, n-butane: AAD 0.59, bias -0.47, worst -1.53. Isobutane: AAD 1.97, bias +1.97, worst +3.10.
  - Per gas, n-butane bias: A +0.55, B -0.56, C -0.50, D +0.00, E -0.74, F -0.95, G -0.88, H -0.47, I -1.02, J -0.50,
    K -0.49 (isobutane: +0.74 to +2.90). Every point sII.
  - **By pressure, n-butane** (mean dT): below 2 MPa -0.55 (48 points), 2 to 4 MPa -0.42 (18), 4 to 6 MPa -0.44 (17),
    above 6 MPa -0.17 (7; up to 9.4 MPa). Isobutane: +1.73, +1.80, +2.54, +2.67.
  - Isobutane - n-butane: 1.22 to 4.08 K at every point; this lumping uncertainty is larger than the engine's error.
  - Gas L, 9 points: as ruled, n-butane bias -4.06 (worst -7.20), isobutane +3.46; propane reading +1.87.
- **What this says about D123:** with n-butane, the engine's error against measured natural gases does not grow with P
  (it moves by +0.4 K from below 2 MPa to above 6 MPa), while engine - HYSYS for gas a grows by +0.88 K from 1 to 10
  MPa. No term error is indicated; no engine change (D123 ruling 4). Whether HYSYS's error grows with P waits for R16.
- **The lumping rule (D123):** points where the n-butane and isobutane results differ by more than the engine - HYSYS
  gap are report-only. That gap at these points needs R16; until then every point is report-only.
- **Proposed tolerance (owner to rule; proposed after this run, so the owner should weigh that):** gases A to K with
  n-butane, per gas, |bias| <= 1.0 K and AAD <= 1.0 K, on the points the lumping rule leaves judged. Basis: [MSR88]'s
  own RMS of 0.66 K over 489 points (p. 2665), plus the known sII warm bias of up to 1.2 K (D123); the data's
  accuracy (0.05 F) is far smaller. Gas L stays report-only.
- **Determinism hash:** 48029d36a4fa84bc to dadf89dee3d32aee (246 cases, 19404 numbers; +5 cases, +696 numbers). The new
  cases only: without them the hash is 48029d36a4fa84bc. No existing output moved.

## D127. Tolerance of the Deaton and Frost natural gases: 1.0 K per gas, waiting for R16 (owner's ruling on D124, 2026-11-18; built by [Opus])

- **Ruling:** D124's proposal accepted. Gases A to K, butane and heavier as n-butane: per gas, |bias| <= 1.0 K and AAD
  <= 1.0 K, on the points the lumping rule (D123: n-butane and isobutane results within the engine - HYSYS gap) leaves
  judged. Gas L stays report-only. Basis: [MSR88]'s RMS of 0.66 K over 489 points (p. 2665) plus the known sII warm
  bias of up to 1.2 K (D123). The proposal was made after D124's run; the owner ruled with that known.
- **Built:** 22 blocking checks (`dt_aad[g]`, `dt_bias[g]`, g = A to K, tolerance 1.0 K) in
  `V044-hydrate-deaton-frost-natural-gases-a-to-k-n-butane.json`, status "awaiting": the judged point set needs R16's
  engine - HYSYS gap at each point. When R16 arrives, the checks get expected 0 on those points.
- **Note for then:** on all points (none excluded) every gas passes except I: bias -1.02 K, AAD 1.02 K. The isobutane
  - n-butane difference is 1.2 to 4.1 K at every point, so the lumping rule may leave few points judged.
- **Determinism hash:** unchanged (dadf89dee3d32aee): expected values and tolerances are not hashed.

## D128. Hydrate sources: [MSR88]'s fitted range and the out-of-range note; the sH former list cited (owner's sources, 2026-11-18; built by [Opus])

The owner supplied both sources for D122's open items (relayed by the M4-2 session). Neither PDF is stored: the book
is copyrighted and the paper is the owner's copy (D37). Only values are transcribed, with page and table; no page image
is stored.
- **[MSR88]** (Munck, Skjold-Jorgensen, Rasmussen, Chem. Eng. Sci. 43 (1988) 2661, the owner's copy
  `D:\flowstead\support\papers\munck1988.pdf`):
  - Table 5 (p. 2665) lists the data sets per structure and guest, with no T or P range per set. The range is in the
    text, p. 2665-2666: "between 0 and 500 atm (even higher for N2)", "between 250 and 305 K"; 489 points, RMS
    0.66 K.
  - **Built:** `MSR88_T_MIN` 250 K, `MSR88_T_MAX` 305 K, `MSR88_P_MAX` 500 atm. A result outside them carries
    `MSR88_RANGE_NOTE` ("outside the [MSR88] fitted data range (250 to 305 K, 0 to 500 atm; Munck et al. 1988 p.
    2665-2666): extrapolated"; wording provisional, as D122's). One range for every guest; N2's "even higher" is not
    used.
  - Table 6 (p. 2666) checked against the paper's page: every A and B in `hydrate.rs` and in HYDRATE-NOTES matches.
- **sH formers:** Sloan and Koh, Clathrate Hydrates of Natural Gases, 3rd ed. (2008), **Table 2.7, p. 83** (sH large
  guests, with methane or another help gas in the small cavities). Every compound of the proposed list is in it
  (2-methylbutane = isopentane, 2,2-dimethylbutane = neohexane, methylcyclopentane, methylcyclohexane, cycloheptane,
  cyclooctane). The list is replaced by the table's 28 large guests, with the database's synonyms; no longer
  provisional (closes D99's citation item). Only isopentane is in the database now, so the warning behaviour is
  unchanged.
- **Tests:** `msr88_range_note` (methane at 240 K has the note, at 280 K not).
- **Determinism hash:** unchanged (dadf89dee3d32aee): notes are not hashed, and no number moved.
## D125. M4-6: the IAPWS-IF97 property package, Regions 1, 2 and 4; benchmark 02 solves (task M4-6; owner's rulings "as proposed", 2026-11-18; built by [Opus])

- **Source:** IAPWS R7-97(2012), the Revised Release on the IAPWS Industrial Formulation 1997, PDF from iapws.org
  (`https://iapws.org/technical-guidance/release/IF97-Rev.download`, 2026-11-18), stored in
  `validation/literature/iapws-if97/` with SHA-256 c92f887e989cbf074af1fa982083dc54195d57691eab4fbc950ef6098d4cf1f4.
  Terms (its cover): publication in whole or in part is allowed provided that attribution is given to IAPWS. Class A.
- **Transcription:** no value typed. `validation/reference/if97_tables.py extract` parses the PDF's text (superscript
  exponents kept, Symbol-font minus signs mapped) into `if97-tables.csv`: 376 coefficients in 16 tables (Tables 1, 2,
  6, 8, 10 and its footnote a, 11, 16, 19, 20, 21, 22, 25, 26, 27, 34), each with exactly the rows the release prints;
  `if97_tables.py rust` writes `crates/thermo/src/if97/coeffs.rs`. Table 34 equals the M1-7 coefficients.
- **Built (`fs_thermo::if97`):** Region 1 (Eq. 7), Region 2 (Eq. 15), the metastable vapour (Eq. 18, built and verified,
  not used by `solve`), backward T(p,h) and T(p,s) of Regions 1 and 2 (subregions 2a / 2b / 2c: 4 MPa, the B2bc line,
  5.85 kJ/(kg K)), the B23 and B2bc lines. Region 4 is the M1-7 code (`fs_components` `vp.rs`), called, not repeated.
  Not built: Region 3 and Region 5; states there are refused naming the region. Integer powers by explicit products
  and `fs_numerics::math` (D3).
- **Check (to the printed digits):** Tables 5, 7, 9, 15, 18, 24, 29 and the B23 and B2bc points, all pass (Tables 35
  and 36 are V007). Triple point: h = 0.611783 J/kg as printed; the release's coefficients give u = -1.3e-7 J/kg and
  s = -6.2e-5 J/(kg K), not exactly 0 (an independent Python evaluation of Table 2 gives the same). Backward equations
  against the basic ones on a grid: worst 23.6 mK (Region 1), 23.4 mK (Region 2), inside the release's 25 / 10 / 25 mK.
- **Water states (`if97::state`):** PT; P-VF and T-VF from 273.15 K (611.213 Pa) to 623.15 K (16.529 MPa), the
  saturated liquid by Region 1 and the vapour by Region 2 at (T_s, p_s); PH and PS by the backward equation, then a
  safeguarded Newton step on the basic equation (owner's ruling 6): round trips PT -> PH / PS -> PT within 1e-9 K, the
  rounding of h(T) and s(T) (test bound 1e-8 K); two-phase by the lever rule at T_s.
- **Contract (owner's rulings, all "as proposed"):**
  1. Name "Steam Tables (IAPWS-IF97)", aliases "IAPWS-IF97" and "IF97", case-insensitive.
  2. Pure water only; any other compound, or more than one: the solve is invalid.
  3. Region 3, Region 5, below 273.15 K, above 100 MPa, saturation above 623.15 K: the stream is an object error naming
     the region (solve "failed"); never a fallback or extrapolation.
  4. IF97's own enthalpy and entropy basis (u = s = 0 for the saturated liquid at the triple point), in an info message;
     `enthalpyBasis` other than null is invalid.
  5. Molar mass 18.015268 kg/kmol (IAPWS, consistent with R = 0.461526 kJ/(kg K)).
  6. PH / PS feeds and valve outlets: backward equation, then Newton on the basic equation.
  7. The liquid is `liquid2` (D106), the vapour `vapour` (Region 2's supercritical states too).
  8. `waterHandling`, `waterDew`, `waterContentBasis`, `liquidDensity`, `volumeShift`, `interactionParameters`:
     ignored with one warning naming them.
  9. Properties as the cubic streams; Z = p v / (R T) for the vapour only; viscosity the existing reason.
  10. Eq. (18) not used by `solve`.
  11. V050 blocking; benchmark 02 asserted against its IF97 references.
  Code: `crates/api/src/steam.rs`; valves by (p, h) at the outlet pressure.
- **Benchmark 02 solves:** Tsat 373.124300 K (reference 373.1243 +-0.01), latent heat 2256.541 kJ/kg (2256.4 +-0.1 %),
  both asserted. Against the recorded DWSIM numbers 27 of 32 within tolerance; the 5 others are DWSIM's `liquid1` key
  (here `liquid2`, D106). h' 418990.718 and h'' 2675531.466 J/kg agree with the recorded values to their digits.
- **V050** (blocking, `thermo.if97`): the 82 verification values above, each to half a unit of its last printed digit.
- **Determinism hash:** dadf89dee3d32aee to 5103ce9e99a2a734 (247 cases, 19486 numbers; +1 case, +82 numbers). Without
  V050 the hash is dadf89dee3d32aee: no existing output moved.

## D129. M4-5: water-pair, inhibited-hydrate and Qian data transcribed (task M4-5; built by [Sonnet], mechanical; 2026-11-19)

- **What:** measured data for M4-7 to fit and test, in `validation/literature/water-pairs/`, `hydrate/inhibited/` and
  `kij/`, each row with source, table, printed page and the survey's fit / out-of-sample use; README gives counts,
  the papers' uncertainties and every odd printed value. Papers stay outside the repository (copyright); only values.
- **Method (D124's pattern):** build scripts and CSVs. Born-digital tables (SDS-81, Kim, Horstmann, Yu, Chapoy) by
  script with the exponent sign restored by rule; scans read from page images and compared with the OCR layer;
  Kurihara 1995 by OCR word positions, then read again from the page images (owner's request): the two readings agree
  in all 795 values once the one OCR error (gamma1 1.6623, image 1.0623) is taken from the image; the
  implied-saturation-pressure check stays as a second test. Nothing else corrected; odd printed values are listed.
- **Counts:** equal to the survey except 7 differences, each checked on the page image (README). Checks:
  `check_water_pairs.py`, in `tools/check-local.sh` through `data/tools/test_water_pairs.py`.
- **No fitting.** Hydrate `region_hint` (LW-H-V / LW-H-L) is an inference from the T-P break, not printed in the papers.
- **Owner's rulings (2026-11-19):** (1) `region_hint` stays an inferred column; nothing relies on it; the future
  inhibitor V-case decides each point's region by flash and reports disagreements with the hint. (2) SDS-81 Part 1
  prose-derived flags accepted as marked (`flag_from = prose`); the conservative reading stands, so doubtful points
  never enter the fit.
- **Not done:** Chouireb 2018 SI (owner to fetch), propylene glycol / water (no source), Spycher 2003 Appendix A.
- **Determinism hash:** unchanged (5103ce9e99a2a734); data files only.

## D130. M4-7: water-pair k_ij fitted and tested under the owner's rulings; Spycher Appendix A; neopentane sH (task M4-7; owner's rulings 2026-11-19; built by [Opus])

**Owner's rulings (2026-11-19, on the survey's section 7 and on this task's questions Q1 to Q4):**
- Constant k_ij first (D90 option A); if it fails the out-of-sample test, k0 + k1 T or k0 + k2 / T under the same
  test; a second failure goes on the CPA list (D90 option D, a later task). No tuning to HYSYS.
- **Q1, objective:** hydrocarbon and gas pairs are fitted to the water content of the non-aqueous phase (as D90,
  THERMO-DESIGN 9); the aqueous side is reported only. One k cannot fit both sides (scope check below: at the same T
  they need values 0.3 to 0.9 apart). Chapoy 2004 (N2) and Wiebe and Gaddy 1939 / 1940 (CO2) become report-only.
- **Q2, splits:** SDS-81 water in hydrocarbon (R and T values; D excluded): fit T <= 373.15 K, test above; with no
  value above, leave one reference out; one reference: ruling 2. N2 (Rigby): fit 25, 50 C, test 75, 100 C. H2S
  (Selleck y): fit 100-220 F, test 280, 340 F. CO2: fit Wiebe 1941 Table II, test Spycher 2003 Appendix A
  (transcribed from the page images only). Polar pairs: M4-5's designations.
- **Q3, pass standard (fixed before the fits):** SDS-81: out-of-sample AAD <= 2 x fit AAD (at least 5 %) and <= 20 %;
  gas pairs: the same with <= 10 %; polar pairs: out-of-sample bubble T AAD <= 1.0 K and vapour composition AAD
  <= 0.02.
- **Ruling 2 (C11+, neopentane):** fitted to their own data, accepted only if they continue the C5-C10 trend; never
  the nearest n-alkane's value.
- **Q4:** cyclopentane, methylcyclopentane, methylcyclohexane (water side all D), neopentane, n-tetradecane,
  n-eicosane (no water-side data) keep 0.5 labelled "no accepted water-side data" with the D88 warning; tridecane:
  Schatzberg 1963 transcribed (ruling 2); n-C16 stays labelled (fails the trend test).
- **Neopentane** joins the sH-former list, cited to Sloan and Koh 2008 p. 423 (Tohidi et al. 1997a).
- Glycols: "MEG / DEG / TEG constants missing" is an open item for a separate data task.

**Method.**
- The engine evaluates every point (`fs_validation::water_pairs`, binary `eval-water-pairs`): database constants,
  PR1980 water alpha, the two-phase PT flash, phi-phi bubble P and T, water activity.
- `validation/literature/water-pairs/fit_water_pairs.py` (standard library) searches and computes the statistics:
  - objective: least squares in ln water content (D90) or ln P_bubble (polar pairs);
  - search: a 0.01 grid, a 0.0005 grid and a parabola for the constant; Nelder-Mead from the constant for the
    two-parameter forms;
  - points from `make_fit_points.py` (`fit_points.csv`, column `role`); results in `fit_results.json`.
- Liquid-liquid points are taken at the larger of the printed P and 1.5 times the sum of the pure vapour pressures.
  The printed SDS-81 P is often the three-phase pressure, where a two-phase flash rightly finds vapour and liquid.
- Single-T pairs: the trend band is the adopted constant n-hexane and n-heptane values +- 0.025 (0.4287 to 0.4791).
  [Opus] set this tolerance before fitting the trend pairs; for the owner to confirm.

**Scope check (before the rulings; one constant per side, 0.025 grid):**

| Pair | Water content of the non-aqueous phase | Aqueous side (solubility in water) |
|---|---|---|
| C5-C12 alkanes | +0.45 to +0.48 | -0.25 to -0.40 |
| aromatics | +0.28 to +0.30 | -0.10 to -0.23 |
| N2 | +0.475 | below -0.4 |
| CO2 | +0.20 | -0.08 to -0.10 |
| H2S | +0.175 | +0.025 |

**Results** (AAD: % for water contents and bubble P, K for bubble T, mole fraction for y; points in brackets):

| Pair | k_ij | Fit set, AAD | Out-of-sample, AAD | Verdict |
|---|---|---|---|---|
| benzene | 0.2856 | SDS-81 <= 373 K, 8.18 % (130) | > 373 K, 12.56 % (23) | pass |
| toluene | 0.2788 | 20.91 % (54) | 10.98 % (23) | pass |
| ethylbenzene | 0.2930 | 13.19 % (29) | 9.17 % (6) | pass |
| p-xylene | 0.3033 | 11.70 % (10) | 6.49 % (1 value) | pass |
| o-xylene | 0.2847 | 5.68 % (3) | leave-one-out 8.64 % (3) | pass |
| m-xylene | const 0.2838; k1T best | 8.03 % / 6.48 % | 35.5 % / 16.0 % (limit 13.0 %) | **fail: CPA list** |
| cyclohexane | 0.53295 - 9.53479 / T | 12.49 % (17) | 17.99 % (5); constant 21.3 %, failed | pass (k(T)) |
| isopentane | 0.4660 | 13.03 % (7) | leave-one-out 18.46 % | pass |
| n-hexane | 0.4541 | 15.82 % (14) | 17.42 % (12) | pass |
| n-heptane | 0.4537 | 15.63 % (10) | leave-one-out 18.58 % | pass |
| n-octane | const 0.4531 | 13.92 % (7) | 23.5 %; k(T) 35-41 % | **fail: CPA list** |
| n-decane | const 0.4604 | 2.48 % (4) | 17.3 %; k(T) 16.9 % (limit 5 %) | **fail: CPA list** |
| n-pentane | 0.4798 | 298 K, 1 value | trend band 0.4287-0.4791 | **fail by 0.0007** |
| n-nonane | 0.4567 | 298 K, 1 value | trend | pass, "298 K only" |
| n-undecane | 0.4491 | 298-313 K, 2 | trend | pass, "298-313 K only" |
| n-dodecane | 0.4438 | 298-313 K, 2 | trend | pass, "298-313 K only" |
| n-tridecane | 0.4400 | Schatzberg, 2 | trend | pass, "298-313 K only" |
| n-hexadecane | 0.3361 | 293-323 K, 4 | trend | fail (ruled out, Q4) |
| N2 | 0.4659 | Rigby 25-50 C, 1.19 % (7) | 75-100 C, 1.08 % (6) | pass |
| H2S | 0.1647 | Selleck y <= 220 F, 12.97 % (33) | 280-340 F, 6.86 % (34) | pass |
| CO2 | const 0.1965; k1T 0.11942 + 2.45e-4 T | Wiebe 1941 II, 3.47 % / 2.60 % | Spycher 10.31 % / 9.70 % (limit 6.9 / 5.2 %) | **fail: CPA list** |
| methanol | -0.0729 | Kurihara 1995 P, 1.72 % (52) | Kurihara 1993: T 0.30 K, y 0.011 (20) | pass |
| ethanol | -0.0988; k(T) best | P 2.09 % (107) | T 0.55 K, y 0.0248 | **fail (y): CPA list** |
| MEA | -0.1036; k1T best | Kim P 1.84 % / 1.52 % (86) | Park T 3.14 / 1.57 K, y 0.035 / 0.015 | **fail (T): CPA list** |
| MDEA | -0.2054; k2/T best | Kim P 1.54 % / 0.83 % (58) | Voutsas T 3.32 / 2.03 K | **fail (T): CPA list** |
| sulfolane | 0.015 | Horstmann P 2.65 % (30) | Yu T 3.58 K | **fail; k(T) not identifiable from one isotherm: CPA list** |

- D90's methane k_ij (0.4977) on Rigby's methane (out-of-sample): AAD 2.17 %, bias +1.54 %.
- Aqueous side with the adopted k (report only): hydrocarbon in water -100 % (the model gives almost none); N2
  -99.8 % (Chapoy); H2S -80 % (Selleck x); CO2 -95 to -99 %. THERMO-DESIGN 9's accuracy note stands.
- Not fitted: TEG, MEG, DEG are not in the database (no constants). TEG also has no fit set (Herskowitz is
  out-of-sample only; Yu's second table is TeEG).

**Shipped** (`fs_thermo::kij`, `KijSource::WaterTested`, label "fitted to <data> by the engine, tested on <test>,
D130<note>"):
- the 16 passing pairs above;
- H2S is now a constant (SW92 Eq. 17 stays in the SW92 option);
- cyclohexane is k0 + k2 / T; the API message says "temperature-dependent" and the label gives the form.

Failures keep their earlier value, with a reason:
- n-pentane, n-octane, n-decane, m-xylene: 0.5, `KijSource::WaterPlaceholder`, "the fit failed the out-of-sample or
  trend test; on the CPA list";
- CO2: SW92 0.1896 provisional, "the D130 refit failed the out-of-sample test";
- ethanol, MEA, MDEA, sulfolane: 0, "the fit failed the out-of-sample test (D130); on the CPA list".

The Q4 hydrocarbons and every other hydrocarbon without data (isobutane, the alkenes, acetylene) get 0.5, "no
accepted water-side data". Every such pair with water present carries the D88-family warning: "water / X: water pair
k_ij not available (0.5 placeholder: <reason>, D130); the water content of the hydrocarbon phase and any liquid split
are not validated". The SW92 option (`WaterKij::SoreideWhitson1992`) is unchanged.

**D88 / D86 recheck.**
- No pair on D88's list (propylene glycol, sulfolane) is covered: propylene glycol has no data, and sulfolane
  failed. So the D88 split warning stays, and the D86 water / sulfolane splits are unchanged (test
  `water_pair_split_warned` passes).
- With sulfolane's fitted 0.015 the split would persist: 33 of 72 states (280-360 K, 1-100 bar) give two dense
  phases.
- With k = 0, false two-liquid splits also occur for:
  - methanol 24 / 72 (now gone: 0 / 72 with -0.0729);
  - ethanol 53 / 72, MEA 12 / 72, MDEA 42 / 72. These carry no warning: D88's extension to them was proposed, not
    ruled. Their fitted constants remove the splits (0 / 72), but the fits failed the standard. **Question for the
    owner.**

**Data added (D129's pattern):**
- `spycher2003_appendix_a.csv` (`build_spycher_a.py`): 281 rows, pp. 3028-3030, read from the page images. The
  numbers read equal, as a multiset, the text layer's numbers; the only extras are header and page tokens.
  - 165 water-in-CO2 rows from 13 references are the CO2 out-of-sample set.
  - The 39 rows of reference 2 are Wiebe 1941, the fit paper; their count equals Wiebe 1941 Table I's.
  - Spot-check list for the owner: `m4-7-spycher-spotcheck.md` in the shared session notes. All 25 rows checked
    against the page images by the coordinator (D131 addendum).
- `schatzberg1963_tridecane_water.csv`: SDS-81 Part 11, data sheet 2.7, p. 697 (page image): x_w 6.1e-4 at 25 C,
  12.6e-4 at 40 C.

**Also:**
- `fs-validate --dump FILE` writes every output, one line each, for comparing two builds.
- `data/tools/test_water_kij.py`: the shipped values equal the adopted values in `fit_results.json`.
- Neopentane in `SH_FORMERS` (test in `refusals_and_warnings`).

**Inhibitors (D97): the next task, not wired.**
- Methanol / water is now tested, so `ln a_w` with methanol in the aqueous phase is possible.
- The methanol / hydrocarbon k_ij are still 0 (no source); they set methanol's loss to the gas.
- MEG, DEG and TEG are blocked on their missing constants (and Chouireb's SI).
- The refusal text still says "until M4-7"; reword it in that task.

**Cross-check with Qian 2013 (PPR78 k_ij(T); not shipped).** The values compared are the survey's reproduction with
the engine's constants (`D:\flowstead\support\sources\qian2013-check\qian_repro.txt`). PPR78 fits both phases,
with the PR78 alpha, so it is not interchangeable with these k_ij (survey section 6):
- they agree where the non-aqueous side dominates PPR78's data:
  - n-hexane, n-octane, n-decane, n-dodecane at 470-550 K: PPR78 0.34-0.53, ours 0.44-0.46;
  - N2 at 373 K: 0.480 against 0.466;
- they part where the aqueous side pulls PPR78 down:
  - CO2 -0.10 (298 K) to +0.14 (633 K) against 0.197 (failed);
  - H2S 0.00 to 0.11 against 0.165;
  - benzene 0.59 (298 K) to 0.10 (573 K) against 0.286;
  - N2 0.70 at 311 K.

The sign and size of the gap match the Q1 scope check. No fitted value was changed by the cross-check.

**Moved outputs** (`--dump` diff against main f40372e): 637 of 19486 numbers, in 15 case parts. All come from the
new N2 and H2S k_ij. Non-blocking failures: 506 before and after; no blocking failure.

| Case part | Largest change |
|---|---|
| V048 part 1 gas s, water dew T (17) | t_dew +0.052 K, t_frost +0.046 K |
| V048 part 1 gas a (16) | -0.003 K |
| V048 part 2 gas s, water content (36) | -0.31 % |
| V048 part 2 gas a (36) | +0.015 % |
| V049 part 2 gas s (12) | -0.20 % |
| V049 part 2 gas a (12) | +0.009 % |
| V044 R13 part 3 gas s, hydrate T (12) | +0.0048 K |
| V044 R13 part 3 gas a (12) | 3e-7 K |
| V044 Deaton and Frost A to K and L (5 parts, 550) | at most 1.6e-4 K |

Solver residuals also moved, at the 1e-13 level.

**Determinism hash:** 5103ce9e99a2a734 to 7d79daf6252a8ed2 (247 cases, 19486 numbers). Merge waits for the owner's
OK.

**Open:**
- Data:
  - Chouireb 2018 SI (MEG, DEG / water; free, doi:10.1021/acs.jced.7b00945);
  - propylene glycol / water (no source);
  - MEG / DEG / TEG constants (a data task).
- The CPA list: CO2, ethanol, MEA, MDEA, sulfolane, n-octane, n-decane, m-xylene. n-pentane misses the trend band by
  0.0007.
- For the owner to rule:
  - the trend tolerance (0.025);
  - whether failures that meet the absolute limit and fail only the 2 x fit factor stay failures (CO2 9.7 % <=
    10 %, n-decane 16.9 % <= 20 %);
  - the D88 warning for ethanol, MEA and MDEA.

## D131. Owner's rulings on D130's open questions: the trend tolerance stays; pairs below the 2x factor; ethanol, MEA, MDEA (owner's rulings 2026-11-19; built by [Opus])

PR #59 (D130) was merged by the owner's approval (merge commit 4ae8867, hash 7d79daf6252a8ed2). The rulings on D130's
"Open":

1. **The trend tolerance 0.025 stays** (it was fixed before the fits). n-pentane keeps 0.5.
2. **New rule for pairs that meet the absolute limit but fail the 2 x fit factor.** The fitted value is adopted if
   it also beats the currently shipped value on the same out-of-sample set. Label: "tested; below the 2x standard
   (D130)". The form is chosen as in D130: the constant if it meets the absolute limit, otherwise the two-parameter
   form with the lower fit objective among those that meet it.
3. **Ethanol, MEA, MDEA adopt their D130 constants**, labelled "fitted; below the D130 standard; on the CPA list",
   with a warning. Reason: they remove the false splits and beat k = 0 on every measure. Sulfolane stays 0 with the
   D88 warning.

**Rule 2 applied** (`validation/literature/water-pairs/review_d131.py`, `d131_results.json`; the engine evaluates
the shipped values on the same out-of-sample set):

| Pair | Form adopted | k_ij | Out-of-sample AAD | Shipped value, same set | Verdict |
|---|---|---|---|---|---|
| CO2 | k1T (the constant 10.31 % misses 10 %) | 0.11942 + 2.45014e-4 T | 9.70 % (Spycher, 165) | 0.1896: 9.74 % | adopted |
| n-decane | constant | 0.4604 | 17.31 % (11) | 0.5: 22.97 % | adopted |
| m-xylene | k2/T (the constant 35.5 % misses 20 %) | 0.40734 - 36.5317 / T | 16.75 % (6) | 0.5: 56.55 % | adopted |
| n-octane | none meets 20 % (23.5, 41.3, 35.1 %) | 0.5 stays | | | not changed |

- No other pair is affected: every other D130 failure is polar (rule 3) or failed the trend test (rule 1).
- **CO2's margin is small:** 9.70 % against 9.74 % for SW92's value. The rule is met. It is also the only adopted
  form whose own constant fit (0.1965, 10.31 %) is worse than the old value. The owner may want to look again.

**Rule 3 checked** (k = 0 against the D130 constant; the fit set with its y; the out-of-sample set):

| Pair | k_ij | Bubble P (fit) | y (fit) | Bubble T (out-of-sample) | y (out-of-sample) |
|---|---|---|---|---|---|
| ethanol | -0.0988 | 48.8 to 2.09 % | 0.118 to 0.021 | 9.43 to 0.62 K | 0.124 to 0.026 |
| MEA | -0.1036 | 24.1 to 1.84 % | (not used) | 9.0 to 3.14 K | 0.082 to 0.035 |
| MDEA | -0.2054 | 60.6 to 1.54 % | (not used) | 26.0 to 3.32 K | (no y) |

Each beats k = 0 on every measure. With these values there is no dense-dense split in 72 states (280-360 K, 1-100
bar; D130), and the test `water_below_standard_warned` (300 K, 1 bar) gives one liquid.

**Built:**
- `fs_thermo::kij`: a `D131` table and `KijSource::WaterBelowStandard { verdict, data, test, note }`. The label is
  "<verdict>: fitted to <data> by the engine, tested on <test>, D131<note>"; the test text gives both AADs.
  - `D130_FAILED` is now n-pentane and n-octane (0.5 placeholder); `D130_FAILED_POLAR` is sulfolane (0).
  - CO2's T-dependent value shows as "temperature-dependent" in the API messages.
- `fs_thermo::water_below_standard_reason` and `fs_flash` stream notes: a result with water and ethanol, MEA or MDEA
  carries "water / X: water pair k_ij fitted but below the D130 standard (on the CPA list, D131); bubble points and
  vapour compositions are approximate".
- Sulfolane keeps the D88 warning; n-pentane and n-octane keep the D130 placeholder warning.
- Tests:
  - `water_placeholders_d130` updated (n-octane placeholder, ethanol, CO2 k(T), m-xylene k(T), sulfolane 0);
  - new `water_below_standard_warned`;
  - `data/tools/test_water_kij.py` checks the D131 table against `d131_results.json`.
- The SW92 option is unchanged.
- The helper `package()` in `crates/flash/tests/stream.rs` builds a zero k_ij matrix, so D88's
  `water_pair_split_warned` runs at k = 0; the new test sets the database table, as `solve` does.

**Moved outputs** (`fs-validate --dump`, against main 4ae8867): 625 of 19486 numbers in 16 case parts, all from the
CO2 change. No blocking failure; non-blocking failures 506 before and after.

| Case part | Largest change |
|---|---|
| V048 part 1 gas s, water dew T (17) | t_dew -0.023 K, t_frost -0.018 K |
| V048 part 1 gas a (16) | t_dew +0.005 K |
| V048 part 2 gas s, water content (36) | -0.13 % |
| V048 part 2 gas a (36) | -0.026 % |
| V049 part 2 gas s (12) | -0.045 % |
| V049 part 2 gas a (12) | -0.009 % |
| V044 Deaton and Frost CO2, hydrate P (41) | +0.0015 % (AAD 17.997 to 17.996 %) |
| V044 R13 part 3 gas s / gas a (24) | 6e-6 K / 1e-6 K |
| V044 Deaton and Frost natural gases A to L (5 parts) | at most 2e-6 K |

**Determinism hash:** 7d79daf6252a8ed2 to 346a47a0f5e3e95c (247 cases, 19486 numbers). Merge waits for the owner's
OK.

**D130 addendum:** the coordinator checked all 25 rows of the Spycher spot-check list against the page images
(owner's request, 2026-11-19). Row positions, T, P, y_H2O, x_CO2, both reference numbers, the (g) / (l) marks and the
blank cells all match.
---
## D133. M4-8: the phase-label scope is built; row closed (task M4-8; built by [Sonnet], mechanical; 2026-11-19)

The M4-8 row was written for two phases (D91). Compared with the code (`crates/flash/src/stream.rs` `labels`;
`crates/api/src/lib.rs` `stream_result` phase keys), every part is built or superseded. No code changed.

| Part of the scope | State | Where, and the test |
|---|---|---|
| Each phase of a multi-phase result labelled by the phase identification parameter (4.5 rules 1, 2) | built (D91) | `labels`; `crates/flash/tests/stream.rs` (water / sulfolane split: flash says Vapour, report says Liquid, with the note) |
| Two dense phases: liquid1 and liquid2 | built (D91) | `crates/api/tests/incomplete.rs` (water / sulfolane D91 test) |
| Properties of the new label (liquid density method, no Z; vapour Z) | built (D99, M4-1) | `phase_props_as`; `crates/api/tests/benchmarks.rs` (`zVapourOnly` reason on a liquid) |
| Three phases: liquid1 / liquid2 / liquid3, note "ordered by density" | built (D101) | `crates/api/tests/incomplete.rs` `three_liquids_keyed_liquid1_liquid2_liquid3` |
| Aqueous phase always liquid2, any number of liquids | built (D108; amends D91, D101) | `crates/api/tests/free_water.rs` `gas_and_water_aqueous_is_liquid2` |
| Vapour + two liquids; vapourFraction and every phase's fraction | built | `crates/flash/tests/three_phase.rs` (V030 separator); `phaseMoleFraction` on every phase |
| At most one vapour (two vapour-like phases: the denser becomes liquid, with a note) | built, **no test** | `labels` demotion branch and the "two vapour-like phases" note. D91 already recorded that no case or test reaches it; none is known now |

Superseded: the M4-8 row's "two phases" scope, by D101 (three phases) and D108 (aqueous key).

**Open (not blocking, for the owner):** a unit test of the demotion branch would need a constructed `PtFlash` with
two vapour-like phases, or a state that reaches it. I have not built one. Say if you want it.

**Determinism hash:** unchanged (docs only).

---
## D132. M4-13: methanol inhibition built and tested on Ng and Robinson 1985; methanol stays refused (task M4-13; owner's rulings 2026-11-19, R2 relayed by the coordinator; built by [Opus])

Task M4-13 (new). Not mechanical. Owner's questions and the full tables: `m4-13-owner-questions.md`,
`m4-13-round2.md` in the shared session notes.

**Owner's rulings, round 1 (before any run):**
- **Q1, input:** methanol is given as its mass fraction in the free-water phase (methanol + water basis, dissolved gas
  excluded), as the new option `HydrateOptions::methanol_mass_fraction`. Methanol in z without the option is refused,
  pointing to it. The feed-based reading (flash the whole feed) comes later, with the undersaturated-gas open item.
- **Q2, below 0 C:** the liquid solution is the reference at every T. Where [MSR88]'s ice is more stable the result
  carries `METHANOL_ICE_NOTE`; those points stay judged.
- **Q3, tolerance (fixed before the run):** per (gas, wt %) group, |bias| <= 1.0 K and AAD <= 1.0 K, blocking; the
  0 wt % rows report-only. A failing group whose gas's 0 wt % baseline in the same paper shows the same bias within
  0.5 K is recorded as a base-model failure ([MSR88] / water k_ij), not a methanol failure.
- **Q4, refusal wording** accepted as written (provisional until hydrates enter the contract):
  - MEG, DEG, TEG, DEA: not modelled (no Tc, Pc, omega; no Chouireb 2018 SI);
  - ethanol, MEA, MDEA: water k_ij below the D130 standard (D131);
  - sulfolane: failed (D130), k = 0; propylene glycol: no water-pair data; ammonia: no water-pair k_ij;
  - free water with methanol: refused (D93). Salts are not modelled.

**Engine** (`crates/flash/src/hydrate.rs`):
- The gas is the dry gas in equilibrium with an incipient aqueous solution of the given methanol / water ratio.
  Successive substitution on the gas's water and methanol fractions: flash the gas; the solution's dissolved gas from
  the gas's fugacities (`x_i = f_i / (P phi_i^aq)`); water and methanol share the rest at the ratio; scale the gas's
  water and methanol by the solution's fugacity over the gas's, to 1e-12 in ln f. `ln a_w` is the solution's.
- The reference is `Liquid` at every T; there is no quadruple-point note with methanol.
- `HydrateResult::methanol` (`MethanolSplit`: x in the solution, y in the gas, K = y / x, the gas's water).
- `inhibitor_refusal` gives the Q4 texts.

**V051** (new; `make_cases_m4.py` `v051`; target `flash.hydrate_t_methanol`): Ng and Robinson 1985 Tables 1-3, all
117 rows. That is 100 methanol points, not the brief's 101: the 117 include 17 at 0 wt % (C2H6 8, CO2 9). Engine
formation T at the printed P and wt %, rigorous. Every point solves; |r| <= 2.1e-13.

| Group | n | bias, K | AAD, K | Verdict (Q3) |
|---|---|---|---|---|
| CH4 10.0 wt % | 6 | +0.80 | 0.80 | pass |
| CH4 20.0 wt % | 6 | +3.24 | 3.24 | fail, methanol (no CH4 baseline) |
| C2H6 0 wt % | 8 | +0.19 | 0.23 | baseline, report-only |
| C2H6 10.0 wt % | 16 | +0.97 | 0.97 | pass |
| C2H6 20.0 wt % | 11 | +3.22 | 3.22 | fail, methanol |
| C3H8 5.00 wt % | 8 | +0.70 | 0.70 | pass |
| C3H8 10.39 wt % | 9 | +1.15 | 1.15 | fail, methanol (no baseline) |
| CO2 0 wt % | 9 | +3.94 | 3.94 | baseline, report-only (base model) |
| CO2 10.00 wt % | 10 | +4.55 | 4.55 | fail, methanol: 0.61 K above the baseline, margin 0.5 (R2-Q3) |
| CO2 20.02 wt % | 14 | +6.69 | 6.69 | fail, methanol |
| H2S 10.0 wt % | 12 | +1.48 | 1.48 | fail, methanol (no baseline) |
| H2S 20.0 wt % | 8 | +1.95 | 1.95 | fail, methanol (no baseline) |

- **Cause: the methanol / water k_ij fits bubble P but not the water activity.** D130's -0.0729 passed its standard
  (bubble P, bubble T and y), and none of those tests the water's activity coefficient, which sets `ln a_w`. At
  Kurihara 1995's own states the engine's gamma_w is high:

  | State | printed | engine |
  |---|---|---|
  | 328.15 K, x_m 0.1587 | 1.0022 | 1.0464 |
  | 333.15 K, x_m 0.1686 | 1.0105 | 1.0510 |
  | 323.15 K, x_m 0.2470 | 1.0270 | 1.0972 |

  At 20 wt % the engine's gamma_w is 1.033 and almost independent of T. An error of about +0.03 in `ln a_w` is 2 to
  3 K of hydrate T, the size of the 20 wt % excess. One van der Waals k_ij cannot fit both activity coefficients of
  this asymmetric pair.
- **The error is on the safe side** (owner's ruling R2-Q1): the engine's hydrate T is warm, which leads to
  over-dosing methanol. Recorded as context for a later fallback to lifting the refusal with a warning (option b).
- **Hammerschmidt (sanity only, never a target):** the engine's depression, taken against its own uninhibited T at
  the same P, falls short of Hammerschmidt's (10.1 K at 20 wt %, 4.5 K at 10 wt %, gas formers): by 1.6 to 3.9 K at
  20 wt %, and by 0.1 to 0.9 K at 10 wt % where the uninhibited point is above 0 C. Same direction as the data.
- **Regions (D129 ruling 1):** the flash decides each point (the former's PR vapour pressure). All 9 "boundary?"
  hints are resolved. One disagreement: C2H6 10 wt %, 2.91 MPa, 9.05 C, hint LW-H-L, engine LW-H-V. LW-H-L points
  are computed and judged as the others (M4-4).
- **Ice note:** CH4 10 wt % at -6.92 C and H2S 10 wt % at -7.46 C.

**Methanol partitioning** (methanol / hydrocarbon k_ij = 0, no source), K = y / x at the result:
- gas: CH4 0.003 to 0.026 (rises with P), C2H6 0.008 to 0.017, C3H8 0.023 to 0.044, CO2 0.005 to 0.011, H2S 0.036 to
  0.082; the gas holds under 0.5 % methanol;
- liquid formers: C2H6 0.19 to 0.32, C3H8 0.38 to 0.45, CO2 0.48 to 0.64, H2S 1.6 to 1.9. **Finding (R2-Q2): 1 to
  21 % methanol goes into a liquid former** (most in H2S), which dilutes it. No data are stored to check these K.

**Owner's rulings, round 2 (2026-11-19; delegated by the owner to the coordinator, relayed; the owner confirmed R2-Q1 (a), R2-Q2 and R2-Q3 directly in the M4-13 session):**
- **R2-Q1 (a):** methanol stays refused, with `METHANOL_REFUSAL` ("hydrate formation refused: methanol's water
  activity is not validated: ... up to 3.2 K warm at 20 wt % (D132)"). The solver, the option, the tests and V051 ship.
  V051 is report-only: its 24 accuracy checks are non-blocking. `hydrate_t` / `hydrate_p` refuse methanol; the solve
  runs only in `hydrate_t_report_only` / `hydrate_p_report_only` (doc-hidden; V051 and the tests). The split into
  report-only entry points is [Opus]'s; the owner may prefer another switch.
  New task **M4-14** (STATUS): refit methanol / water with the water activity coefficient (Kurihara 1995 gamma2, in
  the data) in the objective; bubble P must stay within the D130 standard out-of-sample. If one k_ij cannot do both,
  the pair goes on the CPA list.
- **R2-Q2:** every methanol result carries `METHANOL_HC_KIJ_WARNING`: "methanol / hydrocarbon k_ij are 0 (no source):
  methanol's loss to the gas and its solubility in a hydrocarbon or acid-gas liquid are not validated (D132)".
- **R2-Q3:** CO2 10 wt % is a methanol failure, by the rule as written (the margin was fixed before the run).

**Tests** (`crates/flash/tests/hydrate.rs`):
- `refusals_and_warnings`: the methanol refusal, free water, the report-only entry's input checks, the Q4 texts;
- `methanol_solution`: a vanishing fraction equals the uninhibited rigorous result (1e-6 K); 20 wt % lowers T by
  more than 5 K; x_methanol 0.123; liquid reference below 0 C; the warning;
- `methanol_ice_note`: at -5 C the note is given at 5 wt % and not at 20 wt %.

**Determinism hash:** 346a47a0f5e3e95c (main, D131; D133 docs only) to 3013a2066b73252b (252 cases, 20805 numbers; +5 cases, +1319 numbers). The new V051 cases only: without them the hash is 346a47a0f5e3e95c (247 cases, 19486 numbers). No existing output moved. Non-blocking failures 506 to 520 (the 14 V051 group checks); no blocking failure.

---
## D134. M4-14: methanol / water refit on the water activity fails every allowed form; the pair goes on the CPA list; methanol stays refused (task M4-14; owner's ruling 2026-11-19; built by [Opus])

Task M4-14 (D132 R2-Q1). Not mechanical. Owner's questions: `m4-14-owner-questions.md` in the shared session notes.

**Scope check (before the ruling; Kurihara 1995 only, constant k):** at D130's -0.0729, gamma_w is +0.05 to +0.08
high for x_m 0.16-0.35; the constant that zeroes it (about -0.10) puts bubble P 14 % low there.

**Owner's ruling (2026-11-19, fixed before the fit):**
- Objective (A): least squares in ln gamma_w on Kurihara 1995's printed gamma2 (water), x_m <= 0.35 (16 points).
- Pass requires both, out-of-sample on Kurihara 1993: gamma_w AAD <= 0.010 against the printed gamma2, x_m <= 0.35
  (8 points; 0.01 in ln a_w is about 0.7-0.9 K of hydrate T); and D130's bubble T AAD <= 1.0 K, y AAD <= 0.02 (20).
- Forms in D130 order: constant, then k0 + k1 T, k0 + k2 / T. If none passes: CPA list, methanol stays refused,
  record and stop; no further variants.

**Method:** `validation/literature/water-pairs/fit_methanol_gamma_w.py` (D130's searches, imported from
`fit_water_pairs.py`; the engine's `a_w` point kind, gamma_w = a_w / x_w at the printed T and P);
`d134_results.json`.

**Results** (gamma_w absolute; bubble P, y on Kurihara 1995 reported only):

| Form | k_ij | Fit gamma_w AAD | 1993 gamma_w (8) | 1993 bubble T (20) | 1993 y (20) | 1995 bubble P (52) | Verdict |
|---|---|---|---|---|---|---|---|
| constant | -0.10050 | 0.0108 | 0.0068 | 2.31 K (bias +2.31) | 0.0325 | 10.25 % (bias -10.25) | fail (T, y) |
| k1T | -0.42046 + 9.7491e-4 T | 0.0075 | 0.0271 | 0.78 K | 0.0139 | 10.09 % | fail (gamma_w) |
| k2/T | 0.21865 - 104.726 / T | 0.0075 | 0.0248 | 0.77 K | 0.0132 | 10.09 % | fail (gamma_w) |
| D130 shipped (reference) | -0.0729 | 0.0687 | 0.0323 | 0.30 K | 0.0107 | 1.72 % | (fails gamma_w) |

- The constant meets the water activity but not the bubble points. The k(T) forms reach the 1993 bubble points only
  by moving k with T (the 1993 data are at 338-370 K, the fit set at 323-333 K), and then miss gamma_w there.
- One van der Waals k_ij cannot fit both activity coefficients of this pair (as D132 found).

**Outcome (as ruled):**
- Methanol / water goes on the **CPA list** for the water activity. The CPA list is now: CO2, ethanol, MEA, MDEA,
  sulfolane, n-octane, n-decane, m-xylene, methanol (water activity).
- Shipped k_ij unchanged: -0.0729 (D130; it passes D130's bubble-point standard). Methanol hydrate formation stays
  refused (`METHANOL_REFUSAL`, D132); V051 stays report-only and was not re-run (nothing changed).
- The k_ij and every number are unchanged. Outputs that use methanol / water (the D130 false-split check, V051) are
  unchanged.

**Determinism hash:** unchanged, 3013a2066b73252b (text only).

**Owner's ruling 2 (2026-11-19): the CPA-list label and warning, text only.**
- `fs_thermo::kij`: a `D134` table and `KijSource::WaterCpaListed { label }`; methanol keeps -0.0729 with the label
  "fitted to bubble P, tested on bubble T and y (D130); water activity coefficient 4-7 % high (D134); on the CPA
  list". `fs_thermo::water_cpa_listed_reason`.
- `fs_flash` stream notes: a result with water and methanol carries "water / Methanol: water pair k_ij fitted to
  bubble P, but its water activity coefficient is 4-7 % high (on the CPA list, D134); water activities are
  approximate". It has the form of D131's polar-pair warning. D131's own text ("below the D130 standard") is not
  used, because methanol passed D130's standard.
- Tests: `water_placeholders_d130` (label, k, reasons), `water_below_standard_warned` (one liquid at 300 K, 1 bar;
  the warning; no D131 text).

## D135. M4 close-out: every row M4-0 to M4-14 checked; deferred and open items listed; milestone 4 closed after R16 (task M4-close-out; owner's rulings 2026-11-21; built by [Sonnet], mechanical, finished on [Opus]; 2026-11-19 to 2026-11-21)

Docs only. No engine code. Rows checked against their decision entries and the merged PRs (git log of `main`).

| Row | Status | Decisions | PRs |
|---|---|---|---|
| M4-0 | done | D90 to D98 | #16 to #24 |
| M4-1 | done | D100, D101 | #26 |
| M4-2 | done | D103, D105 | #28, #30 |
| M4-3 | done | D111, D112 | #37, #38 |
| M4-4 | done; D127's checks live since R16 (D136), F, G, I known failures, E no judged points (rows 8, 9 of the list) | D122, D123, D124, D127, D128, D136 | #49, #50, #51, #53, #54, #67 |
| M4-5 | done | D129 | #58 |
| M4-6 | done (Regions 3, 5 not built, row 11) | D125 | #56 |
| M4-7 | done (CPA list, placeholders, rows 1 to 4) | D130, D131 | #59, #60 |
| M4-8 | done (one untested branch, row 13) | D133 | #61 |
| M4-9 | done | D109 | #34, #36 |
| M4-10 | done | D114, D115, D116 | #41, #42, #43 |
| M4-11 | done | D113, D119 to D121 | #40, #46, #47, #48 |
| M4-12 | done | D117, D118 | #44, #45 |
| M4-13 | done; methanol stays refused (row 5) | D132 | #62 |
| M4-14 | done; no allowed form passes (row 1) | D134 | #63, #64 |

No row is open. "Done" for M4-4, M4-7 and M4-13 means the task's own scope is built and tested; what each leaves is in
the deferred list (STATUS, "Milestone 4 deferred and open items", 13 rows), with what unblocks it and whether it
belongs to a later milestone or a standalone task.

**Corrections to STATUS (text only):** the M4-7 row said the D131 PR waited for the owner (merged, #60); the M4-5 row
listed Spycher App. A as open (transcribed in D130); the stale "Open items" and "Next step" text is superseded; PR
numbers added to each M4 row.

**Owner's rulings (2026-11-21):**
1. "Finish R16 first": milestone 4 closes after R16, the other items stay deferred.
2. R16 merged (D136, PR #67). Relayed by the main session: "make sure all, in R16 and M4 close out, is merged an
   pushed perfectly without any conflicts". The R16 item leaves the list; D136's known failures (F, G, I), gas E's
   checks with no judged points and the fragile judged sets join it.

**Milestone 4 closed** (2026-11-21) with the 13 deferred and open items in STATUS. Next: milestone 5 (D110 order:
M5, M5A, M6), owned by the M5 coordinator.

**Determinism hash:** unchanged, dc16c678a608b247 (docs only; D136's hash).

## D136. R16 ingested: HYSYS against Deaton and Frost beside the engine; D127's checks live; F, G, I known failures, E no judged points (owner's rulings 2026-11-20 and 2026-11-21, relayed by the main session; built by [Opus])

- **Received:** `validation/hysys/2026-11-20-R16/` (README, SHA-256): HYSYS V15, PR, Hydrate Formation Utility with
  "Assume Free Water", model "Ng & Robinson" on all 227 cases. 208 Type II, 2 Type I (gas L n-butane, 10328.35 and
  10438.66 kPa), 17 n-butane cases "Ice Forms First" with no T (gases B, C, D, F, G, H, I, J, K, L at low P,
  measured 0.56 to 2.17 C; 14 in A to K, 3 in L). No R16-NOTES; test reference only (D25), no tuning.
- **Report-only cases** (`V044-hysys-r16-*`, six; target `flash.hydrate_t_data` with a `hysys` T per point): per
  point `dt` (engine - measured), `dt_hysys` (HYSYS - measured), `gap` (engine - HYSYS); per gas `dth_aad`,
  `dth_bias`, `n_hysys`. HYSYS's type checked report-only. Engine rigorous as D124; methane-propane also rigorous.
  - Methane-propane (24): HYSYS bias -0.16 K, AAD 0.20 K; engine +0.61 K (AAD 0.61); gap +0.33 to +0.98 K.
  - Gases A to K, n-butane: HYSYS bias -2.12 K, AAD 2.12 K on the **76 of 90 points with a value** (n-butane over
    A to L: 80 of 97 with a value, 17 ice-first). Per gas -1.45 (A) to -2.58 (F). This **understates HYSYS's cold
    bias**: its coldest points are the missing ones. Engine -0.48 K (AAD 0.59).
  - Gases A to K, isobutane: HYSYS +1.44 K (per gas +0.36 to +2.31); engine +1.97 K.
  - Gas L: n-butane HYSYS -3.54 K (6 with a value), engine -4.06; isobutane HYSYS +2.91, engine +3.46; propane reading
    HYSYS +0.75, engine +1.87. Report-only (D124).
- **Owner's rulings on the ice-first points (2026-11-20, "yes give it this ruling"):**
  1. They stay in D127's checks, judged against the measurements (liquid water at 0.56 to 2.17 C); HYSYS giving no
     value does not remove a point.
  2. HYSYS column: "Ice Forms First (no value)" (each point's `note`), left out of HYSYS's bias and AAD, with the count
     and the understatement note above.
  3. No engine - HYSYS gap there ("HYSYS ice-first"); no value, never 0 or a substitute (`hysys` null; no `gap[i]`).
  4. No HYSYS re-run, no tuning.
  5. The engine's T at those points must be above 0 C, or the owner is asked. **It is not at 4 of the 14:** F 765.32
     kPa -0.97 C, G 758.42 -0.92, I 792.90 -0.95, J 882.53 -0.26 (the other 10 at 0.03 to 1.23 C).
- **Owner's rulings on that (2026-11-21, "yes do the best"):**
  1. All 4 stay judged. Each carries "engine puts hydrate below the ice point where the data have liquid water
     (measured 0.56 C)". F, G and I fail D127's 1.0 K and are **known failures**. No engine change, no tuning, nothing
     dropped.
  2. Gas E's 2 checks report "no judged points": not a pass, listed beside the known failures.
  3. **Open, not decided:** judged sets of 1 or 2 points make the 1.0 K test fragile; D127's lumping rule may need
     review.
- **D127's 22 checks, live** (moved from the D124 n-butane case to `V044-hysys-r16-natural-gases-a-to-k-n-butane.json`;
  `dtj_aad[g]`, `dtj_bias[g]`, expected 0, 1.0 K, blocking). The judged set is computed in the target: each point
  carries the isobutane composition (`altDry`, `altComponents`); judged when HYSYS gave no T (ruling 1) or
  `|engine iC4 - engine nC4| <= |engine nC4 - HYSYS nC4|` (D123). Outputs `t_alt[i]`, `lump[i]`, `judged[i]`,
  `n_judged[g]`.
  - Judged / points, AAD, bias (K): A 7/9 0.55 +0.55; B 9/9 0.56 -0.56; C 2/8 0.35 -0.35; D 6/6 0.10 +0.00; E 0/4;
    F 1/9 1.53 -1.53; G 1/7 1.48 -1.48; H 5/5 0.47 -0.47; I 2/4 1.22 -1.22; J 4/23 0.67 -0.67; K 1/6 0.44 -0.44.
  - The judged sets of C, F, G, I, J and K are their ice-first points only.
  - Pass: A, B, C, D, H, J, K. **Known failures:** F, G, I (both checks each). **No judged points:** E.
- **Runner:** two check statuses (docs/VALIDATION.md section 3). `"known-failure"`: failing is the expected outcome,
  not a blocking failure; passing is an error, so the ruling is reviewed. `"no-points"` (expected null): no value is
  expected and is never a pass; a value is an error. Report: a summary column and a section "Known failures and
  checks with no judged points". Test `known_failures_and_no_point_checks_are_expected_outcomes`.
- **Determinism hash:** 3013a2066b73252b to dc16c678a608b247 (258 cases, 22436 numbers; +6 cases, +1631 numbers). New
  cases only: every output of the 252 existing cases is unchanged (dump compared). Checks moved between cases are
  not hashed.

## D140. M5-0: transport-properties design note; questions for the owner; the sources to supply (task M5-0; 2026-11-21; [Opus]; plan only, nothing ruled)

**What was done.** THERMO-DESIGN section 12A (plan for M5-1 to M5-4), the section 13 line, an ARCHITECTURE 4.6
cross-reference, planned cases V052 to V061 (VALIDATION section 7). Docs only; hash unchanged, 3013a2066b73252b.
Section 12A is numbered so that sections 13 and 14, cited elsewhere, keep their numbers.

**What was not done.** No equation, constant, mixing rule or validity range is written: none of the M5 sources is
in hand (`D:\flowstead\support\papers\` has none on 2026-11-21), and the task forbids reconstruction from memory.
Each is "source needed" in 12A and is transcribed by the implementing task from the page images. No HYSYS request
(none needed). DWSIM not consulted (D17).

**Questions for the owner** (recommendation first; the ruling goes in D141, quoted with its date):
- **Q1 Contract.** The per-phase `viscosity` key exists (now `NotImplemented`). (a) Add per-phase
  `thermalConductivity`, a `surfaceTension` per liquid phase against the vapour, and an optional request object
  selecting methods; (b) fill `viscosity` only in M5 and decide the other keys later; (c) other.
- **Q2 Default vapour viscosity.** (a) Chung 1988, LGE an option (warned outside natural gases); (b) LGE default;
  (c) Pedersen CS for the vapour too (one method for both phases).
- **Q3 Default liquid viscosity.** (a) Pedersen CS, LBC an option; (b) LBC default; (c) the same method for both
  phases (Pedersen CS or LBC) so values are continuous near the critical point. With (a), V061 reports the jump
  between Chung vapour and Pedersen liquid where the vapour / liquid label changes.
- **Q4 Density input** for LBC, Pedersen CS and Macleod-Sugden. (a) The reported phase density (COSTALD liquid by
  default, D8; EOS vapour), so the transport values match the density the user sees; (b) the EOS density
  (volume-translated if the shift is on); (c) what each source prescribes, where it does.
- **Q5 Aqueous liquid of a mixture** (`liquid2`). (a) Pure-water IAPWS value at the phase's T and P, note
  "dissolved components neglected"; (b) the hydrocarbon method on the aqueous phase; (c) refused with a reason.
  Vapour with water: the gas method with water's dipole and kappa.
  **Q5b** If the IAPWS 2008 / 2011 releases require the IAPWS-95 density (milestone 8): (a) use the IF97 density
  with a note where the release's industrial-use section permits it, else refuse until IAPWS-95; (b) build the
  IAPWS-95 density for this purpose now; (c) refuse until milestone 8.
- **Q6 Water / hydrocarbon-liquid interfacial tension.** (a) `NotApplicable` with a reason in M5; (b) add a method
  (source needed, owner to name it).
- **Q7 Reference data for the out-of-sample tests.** (a) Pure fluids: values computed with CoolProp (MIT; version
  pinned, values stored with the version, as D26 used CoolProp 8.0.0), whose transport correlations are published
  reference correlations; mixtures: measured data from papers the owner supplies (natural-gas viscosity, oil
  viscosity, a hydrocarbon binary's surface tension); (b) NIST WebBook spot values (D110 allows look-ups and
  cross-checks only: are test references allowed?); (c) measured data only, from papers.
- **Q8 Tolerances (proposed in V052 to V061).** (a) IAPWS tables half a unit of the last printed digit;
  implementation checks against a paper's printed results 1e-3 relative; correlations against reference or
  measured data report-only until the source's stated deviation is read, then blocking at that deviation (AAD per
  compound or fluid); identities as V061; (b) fixed numbers now (owner to give them).
- **Q9 Missing component data.** Chung kappa: (a) the published table only, others 0 with a warning (non-polar
  compounds need none); (b) estimated by a named method. Parachor: (a) Quayle 1953 values, others estimated by
  Quayle's increments, graded "estimated"; (b) Quayle only, others refused. LBC Vc for pseudo-components: (a) the
  M1-10 correlations (D53), no tuning; (b) Vc regressed to measured viscosity as a user option (a fit under the
  owner's rule).
- **Q10 Outside validity ranges.** (a) Correlations compute with a warning; IAPWS releases refuse outside their
  range, naming the bound (as D125); (b) both refuse; (c) both warn.
- **Q11 Scaffolding.** (a) A short M5-0b step (mechanical, [Sonnet]) builds `TransportConfig`, the `TransportData`
  fields and the API wiring before M5-1 to M5-4; (b) M5-1 does it.
- **Q12 Ely and Hanley 1983** (listed in DATA_SOURCES, not in the M5 plan). (a) Out of M5; (b) an option in M5-3.
- **Q13 Overall multiphase transport values.** (a) `NotApplicable`, "single-phase property"; (b) a named mixing
  rule.

**Parallelism (12A.9).** After the scaffolding step: M5-1, M5-2 and M5-4 touch separate files and can run in
parallel; M5-3 runs after M5-1 (it shares the Chung core). The data columns, validation files and the determinism
hash are merged one task at a time.

**Sources the owner must supply** (citations from the bibliographic record; each checked against the copy on
receipt):
1. Chung, T.H., Ajlan, M., Lee, L.L., Starling, K.E. Generalized multiparameter correlation for nonpolar and polar
   fluid transport properties. Ind. Eng. Chem. Res. 27 (1988) 671-679. Whole paper (viscosity and conductivity
   equations, constants tables, kappa table, mixing rules, ranges, deviations). ACS, or a library.
2. Chung, T.H., Lee, L.L., Starling, K.E. Applications of kinetic gas theories and multiparameter correlation for
   prediction of dilute gas viscosity and thermal conductivity. Ind. Eng. Chem. Fundam. 23 (1984) 8-13. Whole
   paper (dilute-gas part). ACS.
3. Lee, A.L., Gonzalez, M.H., Eakin, B.E. The viscosity of natural gases. J. Pet. Technol. 18 (1966) 997-1000
   (SPE-1340-PA). Whole paper (equations, range, data). OnePetro.
4. Lohrenz, J., Bray, B.G., Clark, C.R. Calculating viscosities of reservoir fluids from their compositions.
   J. Pet. Technol. 16 (1964) 1171-1176 (SPE-915-PA). Whole paper (polynomial, mixture rules, examples). OnePetro.
5. Jossi, J.A., Stiel, L.I., Thodos, G. The viscosity of pure substances in the dense gaseous and liquid phases.
   AIChE J. 8 (1962) 59-63. The reduced-density polynomial. Wiley.
6. Stiel, L.I., Thodos, G. The viscosity of nonpolar gases at normal pressures. AIChE J. 7 (1961) 611-615. The
   dilute-gas equations LBC uses. Wiley.
7. Herning, F., Zipperer, L. Beitrag zur Berechnung der Zaehigkeit technischer Gasgemische aus den
   Zaehigkeitswerten der Einzelbestandteile. Gas- und Wasserfach 79 (1936) 49-54, 69-73. The mixing rule, or the
   page of [PCS24] that reprints it (owner's choice). Library.
8. Pedersen, K.S., Fredenslund, Aa., Christensen, P.L., Thomassen, P. Viscosity of crude oils. Chem. Eng. Sci. 39
   (1984) 1011-1016. Whole paper. Elsevier.
9. Pedersen, K.S., Fredenslund, Aa. An improved corresponding states model for the prediction of oil and gas
   viscosities and thermal conductivities. Chem. Eng. Sci. 42 (1987) 182-186. Whole paper. Elsevier.
10. Hanley, H.J.M., McCarty, R.D., Haynes, W.M. Equations for the viscosity and thermal conductivity coefficients
    of methane. Cryogenics 15 (1975) 413-417. The methane reference viscosity, and the methane density equation the
    Pedersen papers name if it is a separate source. Elsevier.
11. Pedersen, K.S., Christensen, P.L., Shaikh, J.A. Phase Behavior of Petroleum Reservoir Fluids, 3rd ed. (2024):
    the viscosity chapter (corresponding states, LBC) and the surface-tension pages. Owner's copy (D69); page images.
12. Macleod, D.B. On a relation between surface tension and density. Trans. Faraday Soc. 19 (1923) 38-41.
13. Sugden, S. The variation of surface tension with temperature and some related functions. J. Chem. Soc.,
    Trans. 125 (1924) 32-41.
14. Quayle, O.R. The parachors of organic compounds. Chem. Rev. 53 (1953) 439-589. The parachor tables and the
    increments. ACS.
15. Weinaug, C.F., Katz, D.L. Surface tensions of methane-propane mixtures. Ind. Eng. Chem. 35 (1943) 239-246.
    The mixture form and the data. ACS.
16. IAPWS R12-08, Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water Substance, with its
    industrial-use section and verification tables. Free, iapws.org (Releases).
17. IAPWS R15-11, Release on the IAPWS Formulation 2011 for the Thermal Conductivity of Ordinary Water Substance,
    with its industrial-use section and verification tables. Free, iapws.org.
18. IAPWS R1-76(2014), Revised Release on Surface Tension of Ordinary Water Substance. Free, iapws.org.
19. Validation data (Q7): one set of measured natural-gas viscosities not in [LGE66]; one set of measured oil or
    condensate viscosities with compositional analyses; one measured surface-tension set of a hydrocarbon binary.
    Owner to name them, or to have the next session propose papers.
20. If Q7 (a): the source paper of each pure-fluid transport correlation CoolProp uses (cited in its fluid files,
    MIT); the version to pin.
21. If Q12 (b): Ely, J.F., Hanley, H.J.M. Prediction of transport properties. 2. Thermal conductivity of pure
    fluids and mixtures. Ind. Eng. Chem. Fundam. 22 (1983) 90-97; part 1 (viscosity) 20 (1981) 323-332.

**Check.** Docs only; `tools/check-local.sh` passes; hash 3013a2066b73252b unchanged.

## D141. Owner's rulings on D140 Q1 to Q13: every recommendation (a) approved; M5-0b first (owner's ruling 2026-11-21, relayed by the M5 coordinator; recorded by [Opus])

**Ruling.** The owner, 2026-11-21, replying to the coordinator's table of recommendations (option (a) on every
question): "Yes, send all". This is the owner's approval of the recommendations, not the coordinator's ruling.
- **Q1:** contract keys added in M5: per-phase `thermalConductivity`; `surfaceTension` per liquid phase against
  the vapour; an optional request object selecting methods. (Contract change, built by M5-0b.)
- **Q2:** vapour viscosity default Chung 1988; Lee-Gonzalez-Eakin an option, warned outside natural gases.
- **Q3:** liquid viscosity default Pedersen corresponding states; LBC an option; V061 reports the jump at a
  vapour / liquid label change.
- **Q4:** density input is the reported phase density (COSTALD liquid by default, D8; EOS vapour).
- **Q5:** an aqueous `liquid2` takes the pure-water IAPWS value at its T and P, noted "dissolved components
  neglected"; a vapour with water takes the gas method. **Q5b:** the IF97 density where the release's
  industrial-use section permits it; otherwise refused.
- **Q6:** water / hydrocarbon-liquid interfacial tension is `NotApplicable` in M5.
- **Q7:** pure-fluid reference values from CoolProp (MIT, version pinned, stored with the version); mixture data
  measured, from papers the owner supplies. The NIST WebBook stays look-up and cross-check only (D110).
- **Q8:** tolerances as proposed in V052 to V061 (IAPWS tables half a unit of the last printed digit;
  implementation checks 1e-3 relative; data comparisons report-only until the source's stated deviation is read,
  then blocking at it; identities as V061).
- **Q9:** Chung kappa from the published table only, others 0 with a warning; parachors from Quayle 1953, others by
  Quayle's increments, graded "estimated"; LBC Vc of pseudo-components from the M1-10 correlations, no tuning.
- **Q10:** correlations compute with a warning outside their range; IAPWS releases refuse, naming the bound (D125).
- **Q11:** a short mechanical task M5-0b ([Sonnet]) comes first: `TransportConfig`, the `TransportData` fields
  (`chung_kappa`, `parachor`), the API wiring of the Q1 keys.
- **Q12:** Ely and Hanley 1983 is out of M5.
- **Q13:** overall multiphase transport values are `NotApplicable`, "single-phase property".

**Order.** M5-0b; then M5-1, M5-2 and M5-4 in parallel; M5-3 after M5-1. The sources of D140 are still to be
supplied; each task starts when its sources are in hand.

**Check.** Docs only; hash unchanged, 3013a2066b73252b.

## D142. M5-0b: transport scaffolding; the contract choices ruled (task M5-0b; 2026-11-21; built by [Sonnet], mechanical)

**Owner's approval.** The owner, 2026-11-21, replying to the coordinator's table that recommended the proposals
below: "Yes, all as recommended". This is the owner's approval of the recommendations, not the coordinator's own
ruling.
- **Q-A.** An optional `transport` object on the flowsheet: `vapourViscosity` (`"chung"` default | `"leeGonzalezEakin"`),
  `liquidViscosity` (`"pedersenCs"` default | `"lbc"`), `thermalConductivity` (`"chung"`), `surfaceTension`
  (`"macleodSugden"`, Weinaug-Katz mixing included). Absent or null: the defaults; an unknown value is an error.
- **Q-B.** Per-phase SI keys: `viscosity` Pa s, `thermalConductivity` W/(m K), `surfaceTension` N/m (liquid phases only,
  against the vapour; the vapour gets a reason, not a value).
- **Q-C.** The existing `notImplemented` code with named texts; `singlePhaseProperty` for `overall` and for the
  vapour's surface tension. No new `ReasonCode`.
- **Q-D.** `overall` viscosity changes now from `notImplemented` to `singlePhaseProperty` (D141 Q13).
- **Flat fields.** `chung_kappa` and `parachor: Option<Sourced<f64>>` on `Compound` (no `TransportData` struct exists;
  `dipole` and `vc` are flat). No values; the data files are untouched. ARCHITECTURE 4.6 and the `Compound` sketch updated.

**Built.** `fs-transport`: the four method enums, `TransportConfig` (defaults per D141), `viscosity`,
`thermal_conductivity`, `surface_tension` returning `NotBuilt { method, task }`; no equation, constant or fit.
`fs-api`: `transport` on the flowsheet, the three keys per phase (the Steam Tables package and the aqueous `liquid2`
name the IAPWS release and task: "dissolved components neglected", D141 Q5). Tests: `fs-transport` unit tests
(defaults, every method not built); `crates/api/tests/transport.rs` (keys, defaults, named methods, unknown value);
the benchmark key check now includes the new keys.

**Hash.** Unchanged, dc16c678a608b247 (258 cases); `tools/check-local.sh` passes.

## D143. M5-1: vapour viscosity by Chung 1988 (default) and Lee-Gonzalez-Eakin 1966 (option); rulings Q1 to Q11 (task M5-1; 2026-11-25; built by [Opus])

**Rulings.** The owner delegated the rulings to the coordinator, 2026-11-25, in the owner's words: "Reply to them all
with what is technically right. Do the best and drive them all to the finally perfect merge/push." Rulings by the
coordinator under that delegation (not the owner's own rulings), on the questions of this task
(side-session notes `m5-1-questions-d143.md`; recommendation (a) unless stated):
- **Q1** LGE constants: [LGE66] Eqs. 6 to 9 (p. 999; fitted with Kay's-method densities, sd 2.69 %, max 8.99 %),
  not Eqs. 2 to 5 (p. 997).
- **Q2** No printed worked example exists in [C88], [C84] or [LGE66]: identities only for now; the CoolProp check of
  V055 is the independent check of the implementation. If the owner supplies the Poling, Prausnitz, O'Connell
  (5th ed.) chapter 9 examples, they become a blocking check at 1e-3.
- **Q3** Dipole moments (the database has none): non-polar compounds mu = 0; a polar compound present without a
  dipole moment is refused, `missingData`, naming the compound and "dipole moment". Polar: water, alcohol, glycol,
  amine, refrigerant and "other" families; H2S, SO2, CO, COS, methyl and ethyl mercaptan by CAS. Non-polar:
  paraffins, naphthenes, aromatics, olefins, the other acid gases, inerts and sulfur compounds, and every
  pseudo-component (petroleum fractions). Entering dipole moments is a data task after M5 (named source).
- **Q4** Vc missing (18 compounds): refused, `missingData`, naming the compound and "Vc"; the same data task.
- **Q5** kappa: [C88] Table I only (water, methanol, ethanol of the database); 0 for every other compound, with a
  warning only for a hydrogen-bonding one (water, alcohol, glycol, amine families; ammonia).
- **Q6** Binary parameters xi_ij = zeta_ij = 1 ([C88] Eqs. 23, 24), no user input.
- **Q7** Warnings, value still computed (D141 Q10). Chung: T/Tc,m < 0.4 or rho/rho_c,m > 2.5 ([C88] p. 673, the
  high-accuracy region), T outside 70 to 973 K, P above 344.7 MPa (the tested ranges, p. 673). LGE: T outside
  100 to 340 F (310.93 to 444.26 K), P above 8000 psia (55.158 MPa) ([LGE66] p. 997); non-hydrocarbons
  (anything but paraffins and pseudo-components) above 5 mol %; any compound other than a paraffin,
  pseudo-component, N2, CO2 or He above 1 mol %.
- **Q8** Warnings go to `SolveResult.messages`, level warning, `objectId` the stream, text
  "<phase> viscosity: <method>: <text>"; built in the shared `transport_reasons` (PR #72) for reuse by M5-2, M5-4.
- **Q9** The Steam Tables vapour viscosity is M5-4's (IAPWS R12-08); its reason now names that release and M5-4.
- **Q10** V055: CoolProp 8.0.0, pinned; Chung fed the reference density; blocking at [C88] Table III's AAD per
  compound inside its T and P range, report-only outside it and with the engine's density. **Propane** in range is a
  known failure (ruling 2026-11-25, D136 pattern): 3.31 % against 2.18 %; the in-range grid points sit at 375 to
  400 K near Tc (369.9 K) and rho_r 1.4 to 2.1 (Chung -4 to -5.6 %), Table III's propane data are mostly liquid,
  and the dilute values are +2.2 to +3.2 % ([C84] Table II gives propane 1.48 % AAD). The database Vc and the grid
  are not changed. H2S: refused (Q3), an identity check.
- **Q11** V056: [LGE66]'s own measured data now, report-only (out-of-sample for Chung, in-sample for LGE Eqs. 6 to 9);
  the owner is asked for Langelandsvik et al., Int. J. Thermophys. 28 (2007) 1120-1130, and Schley et al.,
  Int. J. Thermophys. 25 (2004) 1623-1652. Data rulings (2026-11-25): the lumped "pentanes", "hexanes",
  "heptanes plus" of [LGE66] Table 1 are n-pentane, n-hexane, n-heptane, normalised to 100 % (effect below 0.1 % at
  their 0.01 to 0.39 mol %); three printed points non-monotonic in P at fixed T are kept as printed, flagged, and the
  AAD reported with and without them: gas 3, 160 F, 1000 psia, 139.9 uP (below 142.1 at 800 psia); gas 3, 280 F,
  1000 psia, 157.2 uP (below 162.0 at 800 psia); gas 4, 280 F, 2000 psia, 202.3 uP (above 201.3 at 3000 psia).

**Sources read** (page images; values only): [C88] Chung, Ajlan, Lee, Starling, Ind. Eng. Chem. Res. 27 (1988)
671-679: p. 672 Eqs. 2 to 8, 10, 11 and Table I; p. 673 Table II and the range text; p. 674 Table III; p. 675
Eqs. 14 to 27; pp. 676-677 Tables VI, VII. [C84] Chung, Lee, Starling, Ind. Eng. Chem. Fundam. 23 (1984) 8-13:
p. 9 Eqs. 2 to 5, 8, 9, Table I (the same kappa); p. 10 Table II. [C84] Eq. 5 (sigma^3 = 0.3189/rho_c) agrees with
[C88] Eq. 4 when rho_c is a number density in nm^-3. [LGE66] Lee, Gonzalez, Eakin, J. Pet. Technol. 18 (1966)
997-1000: Eqs. 2 to 9, Tables 1 to 5. [LGE66]'s printed calculated values mu_c are reproduced by neither constant
set from the tabulated densities (1 to 6 %), so they are not used.

**Built.** `crates/transport/src/gas_viscosity.rs`: the collision integral ([C88] Eq. 2), Table II, the mixing rules
(Eqs. 14 to 27), the dilute gas (Eqs. 6, 7), the dense fluid (Eqs. 10, 11; (1 - exp(-A4 Y))/Y by `exp_m1` so the
dilute limit is exact), LGE (both printed sets coded, Eqs. 6 to 9 used), and the phase functions with the Q3 to Q7
rules (absent components, x = 0, are left out). `fs-transport`: `TransportComponent` gains `cas`, `family`,
`hypothetical`; the vapour arms dispatch to Chung and LGE. `fs-api`: a refusal's reason is `missingData` for
missing data, `outOfRange` for `Refused` (D145), `notImplemented` for a method not built (`transport_error_reason`, one unit test per variant, with M5-2's LBC
missing-Vc and "no methane reference density" refusals). Data:
`data/transport/chung-1988-table1-kappa.csv` (all 11 values of [C88] Table I) through
`data/tools/generate_compounds.py` into `[chung_kappa]` of water, methanol, ethanol (source `chung-1988`, single
source); `chung_kappa` read by `crates/components/build/datafile.rs`. Tests: `fs-transport` unit tests (dilute and
pure limits, order, refusals, warnings), `crates/api/tests/transport.rs` (value, LGE warning in the messages,
water refused).

**Validation.** V055 (7 parts), V056 (2 parts), V061 (gas part; vapour / liquid jump, 3 parts), 13 new case files, `validation/tools/make_cases_m5.py`; reference values
`validation/reference/coolprop_gas_viscosity.py` (CoolProp 8.0.0, 491 points); data
`validation/literature/gas-viscosity/`. Results (0 blocking failures):
  V055, AAD % inside [C88] Table III's range (blocking at its AAD): methane 1.86 (88 points; limit 2.40), ethane 0.81
  (35; 1.90), n-butane 1.71 (5; 2.13), nitrogen 0.99 (35; 1.24), CO2 1.10 (40; 1.96), propane 3.31 (15; 2.18, known
  failure). Report-only outside the range: ethane 1.20, n-butane 2.49, nitrogen 1.21, CO2 4.01, propane 2.30
  (methane has no point outside). Report-only with the engine's PR density, every point: methane 2.39, ethane 1.58,
  propane 3.23, n-butane 3.39, nitrogen 1.43, CO2 2.42. H2S refused (identity).
  V056, 115 points (112 unflagged): Chung AAD 3.79 % (3.68 without the flagged points), out-of-sample, against
  [C88] Table VII's 9.19 %; LGE Eqs. 6 to 9 AAD 2.20 % (2.12), in-sample, against its 2.69 % standard deviation.
  V061 (gas part): pure limit 0, order 1.6e-15, dilute limit at 1 Pa 1.3e-8, every value positive and finite.
  V061 jump (D141 Q3, report-only; `transport.vapour_liquid_jump`): Chung against Pedersen CS (M5-2, D144) at the
  same T, P, composition and PR density near the critical point, mean / max |difference|: methane 2.4 / 8.3 %
  (12 states, 185 to 200 K, 4.0 to 5.5 MPa); propane 18.4 / 37.3 % (9 states, 360 to 380 K, 3.8 to 5.0 MPa);
  methane 0.6 / propane 0.4 5.6 / 10.8 % (9 states, 300 to 340 K, 8 to 11 MPa). This is the jump a user sees when
  the phase label flips near the critical point (D141 Q3; the M5-2 deferred item on keeping Pedersen CS as the
  liquid default can use it).

**Deferred (M5 list).** Chung near-critical propane 3.3 % vs CoolProp (V055 known failure). Dipole moments and the
missing Vc of 18 compounds (data task after M5): until then Chung refuses phases with water, H2S, alcohols, glycols,
amines and the other polar compounds. Langelandsvik 2007 and Schley 2004 data for V056. The Poling et al. examples
(Q2).

**Hash.** Moves by new cases only. Rebased on main e6e004e (M5-4, hash 72abf5998fcd43f5, 285 cases): with the 13
new case files set aside the hash is 72abf5998fcd43f5, so no existing output moved; with them **300cb0882449800b** (298 cases, 22925 numbers).
`tools/check-local.sh` passes on the final head.

**Deterministic math (D3).** The first build used the platform's `f64::powf`, `exp`, `exp_m1`, `cbrt`, `sin` and
`powi` in `gas_viscosity.rs` (collision integral, mixing rules, dense-fluid terms, LGE). Clippy refuses them under D3
(results must be bit-identical on every platform the hash is checked on); they were replaced by
`fs_numerics::math::{pow, exp, exp_m1, cbrt, sin}`, and `powi` by explicit products. This moved the new cases' hash
(179428076475d264 to 822c762020c582ec before the rebase on e6e004e), not any existing output. Largest relative change
in any V055 or V056 output: 2.1e-14 (CO2 `aad_in`, 1.0966391197391 before and after to 13 digits); 23 of the 46
outputs of V055, V056 and V061 differ, all at round-off; V061 `order` 1.6e-15 to 1.8e-15 (limit 1e-12),
`dilute_limit` 1.3e-8 unchanged to 8 digits.

**Follow-up: V056 on the two supplied papers (2026-11-25; branch `claude/m5-1-v056-papers`).** The owner supplied
Langelandsvik, Solvang, Rousselet, Metaxa, Assael, Int. J. Thermophys. 28 (2007) 1120-1130, and Schley, Jaeschke,
Kuchenmeister, Vogel, Int. J. Thermophys. 25 (2004) 1623-1652; both citations checked against the copies. Transcribed
from the page images into `validation/literature/gas-viscosity/`: Langelandsvik Table 2 (compositions) and Tables 3 to
5 (124 points: 45, 34, 45; the text says 35 for sample 2, Table 4 prints 34; T, P, AGA8-DX92 density, viscosity;
uncertainty +-1 %, Table 1); Schley Table I (compositions; molar mass from them 17.995 and 18.468 against the printed
17.993 and 18.468) and Tables III, IV (448 points, 8 marked "influenced by slip"; density by ISO 12213; uncertainty
+-0.5 % for the natural gases). Checks on the transcription: Langelandsvik's composition sums equal its printed Sum
row; every Schley isotherm is monotone and smooth to 0.2 %; Langelandsvik's viscosities scatter 1 to 3 % along an
isotherm as printed (unsmoothed core data, T drifting up to 0.4 K). Both papers are out-of-sample for both methods;
each method is fed the paper's density. New cases V056-{chung, leeGonzalezEakin}-{langelandsvik-2007, schley-2004}.
Rulings (coordinator under the owner's delegation, 2026-11-25):
- **Q1** Chung: blocking at [C88] Table VII's 9.19 % (the method's stated class deviation, dense nonpolar mixtures,
  not a fit) on each paper's overall AAD without slip points; data uncertainty +-1 % (Langelandsvik), +-0.5 % (Schley)
  recorded beside it. Observed: Langelandsvik 2.94 % (samples 2.21 / 5.56 / 1.70), Schley 2.17 % (H 1.79, L 2.51).
- **Q2** LGE: blocking at [LGE66]'s 2.69 % only on the points where LGE raises no warning (Q7: T 310.93 to 444.26 K,
  P <= 55.158 MPa, natural-gas composition): Schley gas H at 320 K, 1.19 % over 55 points; report-only elsewhere
  (new opt-in output `aad_in_domain`). Langelandsvik (263 to 304 K) is all below LGE's data range: 5.60 %
  (5.16 / 7.43 / 4.64), report-only. Schley gas L (9.75 % N2, 11.3 % non-hydrocarbons) is -4 % biased at every T
  (4.15 % AAD), the case the existing LGE composition warning covers.
- **Q3** Data: hexanes, heptanes, octanes, nonanes, decanes+ / C10 plus taken as n-hexane to n-decane; argon +
  oxygen as argon; xylene(s) as m-xylene; Langelandsvik sample 1's 0.0006 mol % water dropped (Chung refuses water
  without a dipole moment, Q3) before normalising to 100 %; slip points kept and flagged, left out of the headline
  AAD (the authors' rule) and reported with them too.
Hash: 2f3cec2cc512fb27 (main d382d0e) to **1bc74d6d36cdb88d** (303 cases), new cases only; with the four new files set aside 2f3cec2cc512fb27. `tools/check-local.sh` passes on the final head.

## D144. M5-2: liquid viscosity, Pedersen corresponding states (default) and Lohrenz-Bray-Clark (option); cases V057, V058 (task M5-2; rulings by the coordinator under the owner's delegation, 2026-11-25; built by [Opus])

**Rulings.** "The owner delegated the rulings to the coordinator, 2026-11-25, in the owner's words: 'Reply to them all
with what is technically right. Do the best and drive them all to the finally perfect merge/push.' Rulings by the
coordinator under that delegation." They are not the owner's own rulings.
- **Q1** LBC polynomial a4 = -0.040758, as [JST62] p. 61 Eq. 8 and [PCS24] Table 10.3 print it. [LBC64] Eq. 14 prints
  -0.40758, a misprint: [JST62]'s own table of Eq. 8 (14 rows, rho_r 0.10 to 3.00) holds only with -0.040758.
- **Q2** Pedersen CS is [PF87] as [PCS24] sect. 10.1.1 reprints it (Eqs. 10.12 to 10.32, Tables 10.1, 10.2):
  Mmix = 1.304e-4 (Mw^2.303 - Mn^2.303) + Mn; alpha = 1 + 7.378e-3 rho_r^1.847 M^0.5173; the Delta-eta'' term below
  methane's freezing point 91 K, tanh blend. [PF87] received 2026-11-25 and checked against the reprint (below).
- **Q3** The heavy-oil extension ([PCS24] sect. 10.1.2) is not built; a warning when T0 < 65 K.
- **Q4** Pedersen CS takes T and P only (the density is methane's at the corresponding state). D141 Q4 (reported
  phase density) applies to LBC only.
- **Q5** A liquid phase takes the densest mechanically stable root of the methane BWR.
- **Q6** Methane reference constants from [HMH75] Appendix A: 190.55 K, 45.387 atm, 10.15 mol/L, 16.043 g/mol
  (rho_c 0.16284 g/cm3 as [PCS24] p. 282). The database methane is reported against them (below).
- **Q7** [HMH75] densities are g/cm3 (its Table 2); [PCS24] p. 277 says mol/L, which gives 1e14 uP.
- **Q8** Tolerances: [JST62] table, one unit of the last printed digit, blocking; [ST61] Table 1 xi, 1e-4 absolute,
  blocking, methane report-only; [JST62] ethylene example and the BWR critical point, 1e-3, blocking; V061
  identities blocking; [HMH75] Table 3 report-only, beside CoolProp 8.0.0.
- **Q9** Warnings: Pedersen CS when T0 < 65 K or the reference state is outside [HMH75]'s range (T0 > 423 K,
  P0 > 54 MPa); LBC when rho_r > 3.0 ([JST62]) or outside [LBC64] Table 4 (73 to 262 F, to 7015 psia).
- **Q10** Data: [PCS24] Tables 10.4 to 10.7, report-only, Westvik 1997 "out-of-sample", the others "possibly in-sample
  (PF87 development data)"; pure liquids against CoolProp 8.0.0, pinned.
- **Q11** eta1(T) multiplies rho, as [HMH75] Eq. 1 and [PCS24] Eq. 10.6; [PCS24] Eq. 10.29 omits rho, a misprint.
- [HMH75] j1 to j7 at full precision ([HMH75] Table 2; [PCS24] Table 10.1 rounds them); k1 to k7 from [PCS24]
  Table 10.1 (only there). Q12 (file ownership): M5-1 makes the shared `transport_reasons` change.

**Sources** (page images, values only): [LBC64] Lohrenz, Bray, Clark, JPT 16 (1964) 1171-1176, Eqs. 4 to 7, 11,
12, 14, 15, Table 4; [JST62] Jossi, Stiel, Thodos, AIChE J. 8 (1962) 59-63, Eq. 8 and table p. 61; [ST61] Stiel,
Thodos, AIChE J. 7 (1961) 611-615, Eqs. 9, 10, Table 1; [P84] Pedersen et al., Chem. Eng. Sci. 39 (1984) 1011-1016
(read; its variant not used; its Tables 1, 2 give the report-only bands); [HMH75] Hanley, McCarty, Haynes,
Cryogenics 15 (1975) 413-417; [PCS24] sect. 10.1, book pp. 277-291. [HZ36] not needed: [LBC64] Eq. 7 prints the rule.
[PF87] Pedersen, Fredenslund, Chem. Eng. Sci. 42 (1987) 182-186 (received 2026-11-25; checked below).

**Built.** `crates/transport/src/liquid_viscosity.rs`: Stiel-Thodos, Herning-Zipperer, xi, the [JST62] polynomial,
`lbc`; the methane BWR (`methane::pressure`, `methane::density`), [HMH75] Eq. 1, the [PF87] blend; `pedersen_cs`.
SI inputs; `fs_numerics::math` (D3). The liquid arms of `fs_transport::viscosity` (D143 signature) call them; a
missing Vc is `MissingData` naming the compound. The API reports the liquid value (Pa s) through M5-1's shared
`transport_reasons` (PR #72; Q12), its warnings in the solver messages; `crates/api/tests/transport.rs` checks the
liquid value for both methods. Tests: `crates/transport/tests/liquid_viscosity.rs` (printed checks, V061
identities: Pedersen CS on methane equals the reference to 1e-12, order invariance 1e-12, pure limit 1e-9;
warnings). Cases: V057 (a) [JST62] table, blocking; V057 (b), V058 (b) pure n-hexane, n-heptane, n-decane, toluene
(280 to 400 K, saturated, 10 and 50 MPa) against CoolProp 8.0.0; V058 (a) methane reference; V058 (c) the [PCS24]
fluids. Generator `validation/reference/m5_2_liquid_viscosity.py` (asserts CoolProp 8.0.0).

**Results (report-only unless said).**
- [JST62] table: AAD 0.11 %, worst 0.33 % (rho_r 1.75); blocking, passes. BWR critical point 45.3796 vs 45.387 atm.
- [HMH75] Table 3: the engine is low by 2.05 % at 95 K, falling smoothly to 0.0 % at 190 K (AAD 0.96 %); every
  constant re-read from the image; cause not found, not fixed. CoolProp 8.0.0 at the same states: HMH75's table is
  within 0.5 % of CoolProp at 95 to 110 K, where the engine is 1.1 to 2.4 % low; from 150 K up both the table and the
  engine are 3 to 4 % below CoolProp (AAD engine vs CoolProp 2.85 %). So at low T the table is closer to CoolProp
  than the equations as printed; HMH75's equation, not its table, is what the engine uses. Compressed liquid methane
  (100 K, 1 to 30 MPa): [HMH75] vs CoolProp -1.6 to -4.1 %.
- [PCS24] Fig. 10.4 (graph read): methane at 70 K, PF87 1.29 / 0.78 / 0.44 cP at 2000 / 800 / 100 bar against about
  1.32 / 0.80 / 0.45 read off the figure; HMH75 0.96 / 0.69 / 0.47 against about 0.97 / 0.70 / 0.47.
- Database methane against the reference constants (Q6): +0.02 % to +0.03 % at four states.
- Pure liquids, Pedersen CS: bias +23 % (n-hexane), +25 % (n-heptane), +27 % (n-decane), +33 % (toluene); the
  deviation grows with pressure (n-heptane +9 % near saturation, +44 to +51 % at 50 MPa). The [P84] variant, run
  outside the engine on the same states, shows the same trend (n-heptane -2 % at 0.1 MPa, +31 % at 50 MPa), and the
  methane reference agrees with CoolProp there, so the excess is the method's, not the code's. Reported, not fitted.
- Pure liquids, LBC with the engine's COSTALD density: bias -23 % (n-hexane), +3 % (n-heptane, AAD 21 %), -29 %
  (n-decane), -14 % (toluene); [LBC64] states 16 % AAD on oils.
- [PCS24] fluids, Pedersen CS, single-phase points only: Table 10.4 gas condensate +9.1 % AAD (possibly in-sample);
  Table 10.5 oil -25.9 %; Table 10.6 oil (Westvik 1997, out-of-sample) -17.3 %. Caveat: each C7+ fraction is one
  pseudo-component by Pedersen Eqs. 5.1 to 5.5 with no plus-fraction split (the C10+, C11+, C20+ rows lumped), and
  C6 is n-hexane; the lumping lowers Mw and with it the viscosity. The split arrives with M5A.

**Not done.** LBC on the [PCS24] fluids and every point below saturation (need the C7+ split, pseudo-component Vc
from Tb and SG, and the flash of a characterised fluid: M5A). V061's Chung / Pedersen jump at a label change waits
for M5-1's Chung. `data/LITERATURE_CONSTANTS.md` lists the M5-2 constants in its own rows.

**The pure-liquid bias examined (coordinator's checks before merge, 2026-11-25).**
1. Mapping: as printed, [PCS24] Eqs. 10.12, 10.13 and the scheme p. 282 (steps 2 to 6), and [P84] Eqs. 18, 24 alike:
   rho_r for both alphas is methane's at (T Tc0/Tcmix, P Pc0/Pcmix), without alpha, no iteration; T0, P0 carry
   alpha0/alphamix; the viscosity carries (Tcmix/Tc0)^-1/6 (Pcmix/Pc0)^2/3 (Mmix/M0)^1/2 (alphamix/alpha0). Every
   constant re-read from the page images (Eqs. 10.12, 10.13, 10.23, 10.26). An iterated variant (alpha at methane's
   own density at (T0, P0)) is worse: n-heptane 300 K +18 % at 0.1 MPa, +54 % at 50 MPa; n-decane 298 K +20 %.
2. Units: rho_r = rho (mol/L) x 16.043e-3 / 0.16284 g/cm3; BWR pressure and P0 in atm.
3. Pure limit: Tcmix, Pcmix reduce to the component's (V061 test); Mmix = Mn exactly when Mw = Mn.
4. [PCS24] prints no calculated values in Tables 10.4 to 10.7, only the CSP curves of Figs. 10.5 to 10.7 (pp. 290,
   291; the captions of Figs. 10.5 and 10.6 are swapped against the data plotted). Graph read: the Table 10.6 oil
   (Fig. 10.7) CSP curve rises from about 1.8 to 2.6 cP between 61.5 and 304 bar (+44 %) where the data rise +32 %
   (1.866 to 2.468); the engine, with C10+ lumped, gives 1.437 to 2.231 (+55 %). The Table 10.4 condensate
   (Fig. 10.6): CSP about 0.058 at 400 bar and 0.099 at 1035 bar, the engine 0.063 and 0.106 (+7 to +9 %, the same
   slope). The book's own curves thus show the steeper pressure slope; the engine's offsets follow the lumping.
5. n-decane 298.15 K, 0.1 MPa: T' 91.97 K, P' 2.151 atm, methane rho 28.049 mol/L, rho_r 2.763, alpha_mix 1.6267,
   alpha_0 1.2027, T0 68.00 K, P0 1.590 atm, rho0 29.944 mol/L, eta0 0.4459 cP, factor 1.9697: 0.8783 mPa s against
   CoolProp 0.8481 (+3.6 %).
The methane reference at the mapped states agrees with CoolProp 8.0.0 methane (n-hexane 380 K 10 and 50 MPa, n-heptane
400 K 50 MPa map to 112 to 120 K, 13 to 67 MPa: viscosity -0.9 to -4.2 %, density within 0.1 %), while the model is
+17 to +33 % there. The code reproduces the printed model; the excess is the model's at high pressure and at
reference states below about 95 K (the PF87 term), worst where P0 exceeds [HMH75]'s 54 MPa (warned). No page of
[PCS24] or [P84] prints pure-liquid results at pressure ([P84] Table 2 gives AAD only, its data mostly near 1 atm).
Recorded as a method limit, report-only.

**[PF87] checked against the [PCS24] reprint (follow-up, 2026-11-25; ruling (a) by the coordinator under the owner's
delegation of 2026-11-25: the code stays as built).** Matches: Eq. 2 alpha (p. 182) = [PCS24] Eq. 10.26; Eq. 5 Mmix
(p. 182) = Eq. 10.23; k1 to k7 (p. 183) = Table 10.1; Eq. 9 (p. 183) has eta1(T) rho, confirming Q11; F1, F2, HTAN
(p. 183) = Eqs. 10.30 to 10.32. T_F: [PF87] says "freezing point of methane" with no number; the engine uses 91 K as
[PCS24] p. 283 ([HMH75]'s triple point is 90.68 K). Two [PF87] misprints, not followed:
- D1: Eq. 8 (p. 183) prints k3/T^(2/3); [PCS24] Eq. 10.28 and the code have k3/T^(3/2), the form of [PF87]'s own
  conductivity analogue, Eq. 18 (p. 185).
- D2: theta = (rho - rho_c)/rho after Eq. 7 (p. 182) and in the notation (p. 185); [HMH75] Eq. 6 and [PCS24]
  Eq. 10.10 have (rho - rho_c)/rho_c.
Evidence ([HMH75] Table 3 at 95, 110, 130, 150, 170, 190 K; methane cP against [PCS24] Fig. 10.4 read at 70 K 100,
800, 2000 bar and 80 K 2000 bar: 0.45, 0.80, 1.32, 0.92): as built -2.0, -1.6, -1.1, -0.8, -0.4, -0.0 %; 0.444,
0.781, 1.292, 0.906. D2 in both terms: -79.6, -68.1, -52.0, -35.8, -19.6, -1.1 %; 0.007, 0.007, 0.008, 0.012. D2 in
Delta-eta'' only: Table 3 unchanged; 0.007 to 0.012. D1: 0.003 cP at all four states. Either reading collapses liquid
methane viscosity by two orders of magnitude, against [PCS24]'s own figure.
[PF87] prints no calculated viscosities (Tables 1, 2, p. 183: AAD and bias by viscosity band only, 14 oils and the
Baltatu oil fractions), so no new blocking check. It reports no pure-liquid or high-pressure deviations: alpha was
refitted on 93 pure-component points with Tr > 0.4, light components (C2, C3, CO2) improved over [P84], and
mixtures and oil fractions are stated within 10 to 15 %, with no pressure range. This bears on, and does not settle,
the owner's open question on the default liquid method.

**Owner's ruling on the default (2026-11-25).** In the owner's words: "Keep Chung + Pedersen". The defaults stay as
D141 Q2 and Q3: vapour Chung, liquid Pedersen CS; LBC and LGE stay options. Before the owner: the Pedersen CS
pure-liquid bias above (+17 to +51 % at high pressure) and M5-1's V061 jump (mean / max: methane 2.4 / 8.3 %,
C1-C3 5.6 / 10.8 %, propane 18.4 / 37.3 %). The deferred item is closed.

**Hash.** dc16c678a608b247 (258 cases, 22436 numbers) to f96a835051180bea (271 cases, 22621 numbers): new cases only
(V057, V058: 185 numbers); no existing output moves. `tools/check-local.sh` passes.

## D145. M5-4: surface tension (Macleod-Sugden / Weinaug-Katz) and water viscosity and surface tension (IAPWS R12-08, R1-76(2014)) built and tested; two reason codes added (task M5-4; rulings by the coordinator under the owner's delegation, 2026-11-25; built by [Opus])

**Rulings.** The owner delegated the rulings to the coordinator, 2026-11-25, in the owner's words: "Reply to them all
with what is technically right. Do the best and drive them all to the finally perfect merge/push." Rulings by the
coordinator under that delegation (the questions with numbers and page cites were sent to the coordinator; all (a)):
- **Q1.** Weinaug-Katz's printed examples cannot be the 1e-3 check of D141 Q8: the stabilizer example (pp. 245-246) has
  arithmetic slips (propane row with 130.3 for the listed 150.3; the isobutane row, 0.002526 x 181.5 printed 0.3295;
  isopentane 232.0 for 225.0; 1.4179^4 = 4.04 printed 4.05; recomputed from its inputs: 5.94 dyn/cm), and Table IV
  "Calcd." is not reproduced from Table I's printed compositions and densities (AAD 0.19 dyn/cm). The implementation is
  checked by identities and hand cases; the example recomputed is a regression; the observed data are report-only.
- **Q2.** Parachors: N2 41.0, CO2 78.0, H2S 80.1 from Pedersen 2024 Table 10.19 (p. 306; Quayle gives none);
  others Quayle 1953: Quayle's own value (Table 6, n-C5 to n-C12) where given, else the mean of the Table 26 entries
  (methane: the single entry 72.6); H2 34 (Weinaug-Katz p. 245, estimated); water 51.0 by Quayle /
  Mumford-Phillips increments (estimated); pseudo-components Pedersen Eq. 10.85, 59.3 + 2.34 M (estimated); defined
  organics missing from Table 26 by the increments of Table 2 (estimated); every other compound refused, named.
- **Q3.** No range warning (none stated); a Weinaug-Katz sum <= 0 gives 0 with a warning; a liquid with no vapour phase
  has no surface tension (`notApplicable`); water with no vapour still gets R1-76(2014) at T.
- **Q4.** R12-08 refused below 273.16 K at every pressure, above 1173.15 K and inside its Eq. (13) near-critical region;
  an aqueous liquid at a (T, P) where IF97 gives vapour is refused; R1-76(2014) refused below 273.16 K and above Tc.
- **Q5.** CoolProp 8.0.0, pinned, for V060's pure fluids; the out-of-sample binary stays report-only until the owner
  supplies one (candidates sent: Stegemeier et al. 1962 methane / n-decane, preferred; Reno and Katz 1943; Deam and
  Maddox 1970).
- **Q6.** `transport_reasons` keeps its signature; one pass after it fills the values; the vapour viscosity dispatch of
  M5-1 is untouched; `fs-transport` depends on `fs-thermo` (IF97).
- **Q2, methane revised.** First ruled 77.3 (Pedersen 2024 Table 10.19); revised by the coordinator under the same
  delegation, on this task's evidence, to Quayle's 72.6. The parachor is a pure-component constant: on saturated pure
  methane against CoolProp 8.0.0, 77.3 is about +30 % at Tr 0.5 to 0.7 and 72.6 about +1 to +3 %. On the Weinaug-Katz
  mixtures the two differ only slightly (AAD above 50 F 0.0536 dyn/cm with 72.6, 0.0477 with 77.3), and choosing on
  that would be tuning. 72.6 is also D141 Q9's own rule (Quayle values). 77.3 is the rejected alternative.
- **Reason codes.** The owner delegated this ruling to the coordinator, 2026-11-25, in the owner's words: "Do which is
  technically right. Do the best". Ruling by the coordinator under that delegation; it amends D142 Q-C: two
  `ReasonCode` values, `notApplicable` and `outOfRange` (camelCase); a missing parachor is `missingData`.
- **Cross-reference.** D142 Q-C ("no new ReasonCode") is amended by this entry.

**Sources read** (page images; values only): IAPWS R12-08 (Eqs. (1) to (13), Tables 1, 2, 4; section 3, industrial
use: mu2 = 1 and the IF97 density); IAPWS R1-76(2014) (p. 3 equation, Table 1); Weinaug and Katz 1943 (Eqs. 1, 6;
Tables I, IV; parachor list); Pedersen 2024 pp. 305-308 (Eqs. 10.83 to 10.85, Table 10.19); Quayle 1953 (Tables 2,
6, 26). Macleod 1923 and Sugden 1924 give the pure-component form only, as reprinted in Weinaug-Katz Eq. 1. Table 5
of R12-08 (critical enhancement) needs IAPWS-95 (milestone 8): not built, not tested.

**Built.** `fs-transport`: `water_iapws.rs` (R1-76(2014) surface tension; R12-08 viscosity with mu2 = 1; bounds;
the aqueous path with the IF97 Region 1 density); `surface_tension.rs` (Weinaug-Katz sum, `macleod_sugden` on two
`PhaseState`s); `surface_tension(cfg, liquid, vapour)`; `TransportComponent.parachor`. `fs-components`:
`data/transport/parachor.toml` (46 compounds, each with source, grade and note) loaded and checked by
`build/datafile.rs`; hypotheticals get Eq. 10.85. `fs-api`: `surfaceTension` of `liquid1` / `liquid3` against the
vapour; aqueous `liquid2` viscosity and surface tension (pure water, dissolved components neglected); the Steam Tables
phases' viscosity and the liquid's surface tension; `ReasonCode::NotApplicable`, `OutOfRange`. Sources in
`data/SOURCES.toml`: `quayle-1953`, `pedersen-2024`, `weinaug-katz-1943`.

**Tests.** V052 (R12-08 Table 4, 11 points, 5e-7 uPa s) and V054 (R1-76(2014) Table 1, 75 points, 0.005 mN/m), exact,
blocking: pass. V060 (report-only): (a) Weinaug-Katz Table I at the paper's own densities, AAD above 50 F 0.0536
dyn/cm with methane 72.6 (0.0477 with the rejected 77.3; the paper's own 0.05 with its own parachors; a consistency
check, not a fit); (b) saturated pure fluids (PR pressure, COSTALD liquid, EOS vapour) against CoolProp 8.0.0, Tr 0.5
to 0.9: AAD n-C4 to n-C10 0.4 to 4.5 %, ethane 4.5 %, propane 3.4 %, CO2 7.2 %, methane 4.2 % (+3 to -12 %); at Tr 0.95 every
fluid is 19 to 49 % low (method limit near the critical point: the fixed exponent 4). Unit and API
tests: the hand-computed pure limit; the stabilizer example recomputed; equal phases give 0; component-order
invariance (1e-12) through `api.solve`; refusals (no vapour, missing parachor, IAPWS bounds); the database parachor
list. Warnings (sum <= 0) go to `SolveResult.messages` through M5-1's hook (D143 Q8).

**Hash.** f96a835051180bea (main d391a54) to 72abf5998fcd43f5: new cases only. A full output dump against main d391a54 shows
every existing output unchanged and 197 new outputs, all from V052, V054 and V060. `tools/check-local.sh` passes.

**Follow-up (2026-11-25, after #73): V060 (c) and a fix.** Rulings by the coordinator under the owner's delegation of
2026-11-25.
- **Source 19 supplied.** Stegemeier, G. L., Pennington, B. F., Brauer, E. B., Hough, E. W. Interfacial tension of the
  methane-normal decane system. Soc. Pet. Eng. J., September 1962, pp. 257-260 (SPE 327), as the owner's copy prints
  it. This corrects the candidate citation sent earlier ("SPE J. 2 (1962) 257-260, SPE-153-PA"); D140's source list is
  not edited. Table 1 (p. 258) is smoothed data (the paper's label; the raw data are in a dissertation not supplied),
  IFT at 100, 130, 160, 190 F against pressure, with no compositions, no densities and no stated uncertainty.
  Transcribed to `validation/literature/stegemeier-1962/table1.csv` (79 values).
- **V060 (c)**, report-only (no stated uncertainty, so no blocking limit, D141 Q8). The engine's own Peng-Robinson
  flash of methane / n-decane at each (T, P) gives the phases; Weinaug-Katz runs on its two phases whatever their
  labels, the lighter on the vapour side (validation-only), with the reported densities and the database parachors.
  The comparison therefore includes the EOS phase-split and density error. Rules fixed before any result: the
  critical rows and every point within 300 psia of the paper's critical pressure for its isotherm are excluded; points
  where the flash gives one phase for every feed tried (CH4 0.5, 0.6, 0.7, 0.4, 0.8, 0.3, 0.9) are excluded (none
  was). 52 points. AAD and bias (engine minus data), dyn/cm: 100 F 0.768 and -0.768 (17 points); 130 F 0.791 and
  -0.791 (15); 160 F 0.873 and -0.873 (16); 190 F 0.133 and -0.133 (4). The engine is low everywhere: -7 to -16 % at
  1500 psia, -50 to -90 % from 3000 psia up. That range is near-critical: the absolute AAD stays below 0.9 dyn/cm,
  and the relative error is likely dominated by the Peng-Robinson density difference, which enters to the 4th
  power. No change recommended (coordinator, 2026-11-25); report-only. Through the API, 45 of these 52 states have no `vapour` (the engine labels
  the gas-like phase a liquid at high pressure), so `surfaceTension` there is `notApplicable`. Whether the API should
  give the value between two non-aqueous phases with no vapour is a contract question for the owner (touches D133);
  not built.
- **Fix (a bug from #73's wiring).** The transport water path was taken by every `liquid2`; D91 also makes `liquid2`
  the denser of two hydrocarbon liquids. Now, as D141 Q5 is written, only the free-water phase or the liquid above 0.5
  water (D106) is aqueous; any other `liquid2` takes the hydrocarbon methods (Pedersen viscosity, M5-2). Regression
  test `hydrocarbon_liquid2_is_not_water` (methane / n-decane, 100 F, 3000 psia).
- **Hash.** 300cb0882449800b (main 405edba) to 2f3cec2cc512fb27: new case only. A full dump against 405edba shows every
  existing output unchanged and 60 new outputs, all V060 (c) (52 values, 4 AAD, 4 bias); the fix moves no existing
  output (no case has a hydrocarbon `liquid2` through the API).

**Ruling (b): surface tension with no vapour (2026-11-25).** The owner delegated, 2026-11-25, in the owner's words:
"Do the best". Ruling by the coordinator under that delegation. When a result has two non-aqueous fluid phases and
neither is labelled vapour, `surfaceTension` is given on the denser phase against the lighter (Macleod-Sugden /
Weinaug-Katz, the same parachors); the lighter gets `notApplicable`. Contract text: "against the lighter coexisting
non-aqueous phase (the vapour if present)". With three or more non-aqueous phases: each against the vapour if one
exists; otherwise only the densest against the lightest, the others `notApplicable` with a named text. Phase labels
unchanged (D133 untouched). Built: `fs_transport::surface_roles` (unit-tested), the API post-pass, tests
`hydrocarbon_liquid2_is_not_water` (methane / n-decane, 100 F, 3000 psia: `liquid2` has the value, `liquid1` the
reason) and `three_phases_with_water`. V060 (c) now also checks the API path: it gives a value at all 52 points and
equals the validation path's Weinaug-Katz on the same phases to 4.7e-15 relative (not bit-exact: the molar mass
passes through g/mol); two identity checks, blocking (52 points; difference <= 1e-12).
Hash 1bc74d6d36cdb88d (main 750879f) to 353d4ec3fc7bd2ab: a full dump against 750879f shows no existing output moved
and 2 new outputs (V060 (c) `api_points`, `api_max_rel_diff`); no other case asks the API for a no-vapour state.

## D146. M5-3a: thermal conductivity, water by IAPWS 2011 (Huber et al. 2012, default); Chung 1988 and Pedersen corresponding states as explicit options, the hydrocarbon default pending M5-3b; cases V053, V059, V061 (task M5-3; rulings: the owner's on Q1 to Q9 and A to C, the coordinator's under the owner's delegation of 2026-12-07 on the rest; built by [Opus])

**Rulings Q1 to Q9.** The owner approved the coordinator's recommendations, which were (a) on every question, on
2026-12-07, in the owner's words "Yes, send all". This is the owner's own ruling on the recommendation table, not a
delegated ruling.
- **Q1.** [C88] Eq. 9 as printed: beta = 0.7862 - 0.7109 omega + 1.3168 omega^2; Z = 2 + 10.5 Tr^2.
- **Q2.** beta from the mixture omega for every phase; the polar beta goes with the dipole data task.
- **Q3.** Cv of the mixture = sum x_i (cp_ig,i - R), R in SI. A missing cp_ig is `missingData`; outside its range the
  value is computed and warned; a `cp_ig_strict` compound outside its range is `outOfRange` (D86).
- **Q4.** cal/(cm s K) to W/(m K) by 418.4 (the thermochemical calorie).
- **Q5.** Warnings at Tr < 0.4 and rho_r > 2.5 ([C88] p. 673), T outside 80 to 973 K and P above 124.7 MPa ([C88]
  Table V). No near-critical warning; that note is on the deferred list.
- **Q6.** Chung on vapour and liquid with the reported phase density; the refusals of M5-1.
- **Q7.** V059 against CoolProp 8.0.0: blocking at [C88] Table V's AAD inside its range on the points whose CoolProp
  critical part is below 1 % of its total; methane on every in-range point (its CoolProp model does not separate the
  term); CO2 at 300.65 K added; a saturated liquid at or below 1 bar counts as 1 bar. The rule is in the case file,
  written before any result.
- **Q8.** Roder and Friend 1985 requested from the owner; report-only (supplied 2026-12-07, below).
- **Q9.** Identities: pure limit 1e-9, order 1e-12, dilute limit 1e-6, positive and finite.

**Q10 (the V059 failures).** The owner, 2026-12-07: "Do the best. It may not a, b, or even c. You have to think of it.
It is a thermodynamics engine. Errors are not acceptable." The coordinator rules under that delegation. Nothing is
recorded as a known failure. Three steps, each reported:
1. Methane at 0.1 MPa, 250 to 500 K, against CoolProp (Friend 1989): total -1.3 to -3.5 %. Chung's dilute viscosity
   -0.3 to -0.8 %; the database cp_ig within 0.2 % of CoolProp's (no data error); Psi moves <= 0.15 %; [C88] Eq. 9's
   own share -0.3 % (250 K) to -2.8 % (500 K), the dominant part. [C84] Table III gives methane 1.29 % AAD, max 1.88 %.
2. Pedersen corresponding states built (rulings C1 to C15 below) and tested (results below); an option.
3. n-heptane Vc not changed here (to D147, below).

**Rulings C1 to C15 (Pedersen CS conductivity)**, the coordinator under the owner's delegation of 2026-12-07:
- **C1 to C4, misprints** (evidence from the page images): GT(9) = 5.311764e-2 ([HMH75] Table 4; [PCS24] Table 10.16
  prints 1e2, which gives about 7e6 mW/(m K) at 300 K); k7/T^2 ([HMH75] Eq. 5, [PF87] Eq. 18; [PCS24] Eq. 10.72
  prints T_2); F1 Delta-lambda' ([PF87] Eq. 17; [PCS24] Eq. 10.73 prints F1'' lambda'); f(rho_r) = 1 + 0.053432 rho_r
  - 0.030182 rho_r^2 - 0.029725 rho_r^3 ([PCS24] Eq. 10.66; [PF87] Eq. 12 prints 1.0053432 rho_r, which gives f(0) = 0).
- **C5.** alpha by [PCS24] Eq. 10.67 for every component and the reference, mixed by Eq. 10.68 (square root). The
  [PF87] Tham-Gubbins (1970) alternative was not used (not in hand).
- **C6.** The reference state with alpha ([PF87] p. 185), as M5-2's viscosity.
- **C7.** rho_r by [PCS24] Eq. 10.27 for alpha and lambda_int,mix; methane's own rho(T0, P0)/rho_c for lambda_int,o.
- **C8.** eta* = the zero-density limit of the corresponding-states viscosity: [HMH75] eta0(T0) for the reference; for
  the mixture (Tc,mix/Tc0)^-1/6 (Pc,mix/Pc0)^2/3 (Mmix/M0)^1/2 eta0,CH4(T Tc0/Tc,mix), Mmix of Eq. 10.23.
- **C9.** Cp^id from the database cp_ig with Q3's rules; [PCS24] Eq. 10.65 in coherent SI.
- **C10, C14.** The translational molar-mass ratio by [PCS24] Eq. 10.64 applied to the mixture and to the reference.
  As printed (1/16) Eq. 10.64 gives M/2 for a pure fluid; read with 1/8 it gives M. Eq. 10.64 is homogeneous, so the
  ratio Mx/Mo is identical under both readings and exact in the pure limit; no misprint is assumed. Unit test: the
  model on a component with the reference's own constants equals the methane reference to 1e-12.
- **C11.** The critical enhancement is not built; on the deferred list (near Tc of each fluid; HMH75 Table 3 rows
  165 to 190 K).
- **C12.** (a) [HMH75] Table 3, blocking at [HMH75]'s own stated uncertainty, 5 % (p. 415), from 95 to 160 K; the
  near-critical rows 165 to 190 K at its 20 % (critical region), report-only; the limit is HMH75's stated uncertainty,
  not a choice of ours. (b) V059 liquids against CoolProp at [PF87] p. 185's 8.7 % AAD, all 15 points per liquid;
  superseded in step 2b: [PF87] p. 185 Sec. 5 gives 8.7 % for "the oil fractions" only, pooled, and neither [PF87]
  nor [PCS24] gives any per-fluid or pure-liquid AAD. Pedersen CS liquid (an option) is therefore documented with
  its measured per-fluid errors (V059, all 15 points: n-hexane 12.15, n-heptane 10.93, n-decane 13.83, toluene
  12.09 %), with no pass/fail limit taken from [PF87] (coordinator, 2026-12-07).
  (c) [PF87] Table 3 not used (needs Pedersen 1984/85 characterisation and Tham-Gubbins). (d) V061 identities and
  the conductivity jump.
- **C13.** Contract: `thermalConductivity` (vapour) and `liquidThermalConductivity`, each "chung" | "pedersenCs"
  (the vapour "pedersenCs" added with ruling B), mirroring the viscosity keys; unset, pending (M5-3a, below).
- **C15.** The molar mass of lambda_int,mix is the number average sum x_i M_i: Cp is molar, sum x_i cp_i, so the
  per-mass heat capacity needs the number-average molar mass.
- **Christensen and Fredenslund 1979** (CO2 + CH4, [PCS24] Table 10.17): report-only, marked possibly in-sample (the
  Pedersen group's own pre-1987 data).

**Water (IAPWS 2011).** The owner supplied Huber et al. 2012 (J. Phys. Chem. Ref. Data 41, 033102), the published
paper of the IAPWS 2011 formulation, 2026-12-07; it replaces source 17 (R15-11). Its section 5 (p. 19) is the
industrial-use clause: Eq. (24) with lambda2I of Eq. (25), cp, cv and (d rho/d p)_T from IF97, the viscosity from the
R12-08 industrial form, zeta at T_R from Eq. (26) with Table 11; range Eq. (28); section 5.4 (p. 20): zeta and cp
capped at 1e13, lambda2 = 0 in Region 5. Nothing permits dropping the enhancement, so lambda2I is built. Region 3 and 5
are refused (the engine's IF97 has neither, D125). Misprint: p. 13 cites Eq. (6) for lambda1 (it is Eq. (5)).
- **W1 (a).** Table 8's lambda-bar1 at 647.35 K, 322 kg/m3 is a misprint; V053 checks it against Table 14's 4.96819532
  (noted beside the p. 13 misprint).
- **W2 (a).** Table 14's lambda and lambda-bar2 (Region 3 given-inputs checks only) are checked at half a unit plus the
  first-order bound of the inputs' own rounding (cp, cv, (d rho/d p)_T, mu at their printed digits): 1.328e-6 at 222
  kg/m3 and 3.161e-6 at 322 kg/m3, derived by finite-difference partials; formula and numbers in the case.
- **Aqueous rule.** The free-water phase and the liquid above 0.5 water (D91, D106) get IAPWS 2011 as pure water at the
  phase's T and P (dissolved components neglected, D141 Q5); the Steam Tables package fills both of its phases from its
  own IF97 state.

**Step 2b** (the coordinator under the owner's delegation of 2026-12-07; no tuning):
- **Q3, phase-consistent root.** Pedersen CS takes methane's lightest mechanically stable BWR root for a vapour and the
  densest for a liquid (`methane::density_root`); `methane::density` (M5-2's viscosity) is unchanged and no viscosity
  output moved. On the V059 gases the CS AAD went from 46 to 139 % (densest root) to 2.0 to 6.4 %.
- **Q4, methane cp_ig below the database range.** Setzmann and Wagner 1991 (J. Phys. Chem. Ref. Data 20, 1061) Eq. 5.2
  with Table 33 (p. 1091), R_m = 8.31451 J/(mol K) (p. 1064), valid 60 to 3000 K (p. 1086). Table 27 (Eq. 3.8, p. 1086)
  agrees with Table 33 to the printed digits. The paper prints no ideal-gas cp values; against CoolProp 8.0.0's methane
  cp0 (test reference only) 60 to 500 K: within 1.7e-10. Used below the database's 200 K; the step there is -2.2e-4.
  The engine-wide NASA9 extrapolation below 200 K is a deferred item.
- **Diagnosis** (V059 against CoolProp 8.0.0; AAD %):
  - Chung, the paper's inputs: [C88] and [C84] list no constants (they cite Reid et al. 1977), so none can be run.
  - n-heptane Chung: with Ambrose and Tsonopoulos 1995 (Table 2, p. 538: 540.2 K, 2.74 MPa, 0.234 g/cm3, so Vc 428.2
    against the database's 445.5 cm3/mol) 17.67 to 5.07 over all 15 points; a data error, to D147. It does not clear
    [C88]'s 3.85 alone.
  - n-decane Chung: with AT95 (p. 540: Vc 624.1) 13.48 to 22.03; not data. [C88]'s 4.19 is at 1 bar only.
  - toluene Chung 10.81 against [C88]'s own 8.58.
  - [PF87] has no per-fluid table and [PCS24] no worked example of [PF87]'s model; below methane's triple point
    [PF87] Eq. 18 (p. 185) is the only prescription ([PCS24] p. 302 repeats it); built.
  - **[PF87]'s 8.7 % is pooled over oil fractions only** (p. 185, Sec. 5, "The results obtained for the oil fractions
    are presented"); neither [PF87] nor [PCS24] gives a pure-liquid AAD. C12(b) is superseded: Pedersen CS for liquids
    is documented with its measured per-fluid errors, with no pass/fail limit taken from [PF87] (coordinator).
  - CO2 + methane (CF79): Chung 11.31 with its pure endpoints within 1 to 5 % at the same states; the cause is
    [C88]'s mixing rules with kij = 1.

**Owner's rulings after step 2b** (2026-12-07, the owner choosing the coordinator's recommended option on each, quoted):
(A) liquid conductivity "Two-reference CS (Recommended)"; (B) vapour default "Pedersen CS (Recommended)"; (C)
NBSIR 85-3024 "Will attach it".

**Split, M5-3a and M5-3b** (the coordinator under the owner's order of 2026-12-07, "Do what is best for the sake of
perfect engine"). M5-3a (this entry's build) merges the finished, verified work: water and aqueous by Huber 2012
(default), Chung and Pedersen CS (explicit choices), the API wiring and the cases. **No hydrocarbon default yet**:
an unchosen vapour or hydrocarbon-liquid conductivity is `notImplemented`, "default method pending M5-3b (D146)".
Ruling (B) is set aside until M5-3b decides the defaults on the NBSIR 85-3024 mixture data and the reference-correlation
uncertainty limits (R8). The V059 Chung and Pedersen CS comparisons are report-only; M5-3b sets the blocking gas and
liquid limits. No known-failure entries. M5-3b (a fresh session) builds Rice-Teja under the coordinator's rulings R1 to
R7 (references propane and n-dodecane, both reference equations of state built, psi_ij = 1, toluene out-of-sample;
the method paper is Teja and Rice, Chem. Eng. Sci. 36 (1981) 417, not 1982), the NBSIR cases and R8. Its starting notes:
`docs/M5-3B-HANDOFF.md`.

**Built (M5-3a).** `fs-transport`: `thermal_conductivity.rs` (Chung [C88] Eqs. 9, 12, 13 on M5-1's core; Pedersen CS
with the HMH75 / PF87 methane reference, `methane_cp0` (Setzmann-Wagner), `pedersen_cs_parts`, `pedersen_phase`);
`water_iapws.rs` (Huber 2012 industrial form: lambda0, lambda1, lambda2I with zeta from IF97, the R12-08 viscosity;
refusals `AbovePressure`, `NoIf97State`); `liquid_viscosity::methane::density_root`; `Conductivity` and
`LiquidConductivity` each `Pending` (default), `Chung`, `PedersenCs`; `TransportError::Pending`. `fs-api`:
`thermalConductivity` / `liquidThermalConductivity` ("chung" | "pedersenCs"); aqueous and Steam Tables conductivity;
`Pending` is `notImplemented`.

**Tests.**
- V053 (Huber 2012 Tables 7, 8, 12, 13, 14; 88 checks, exact, blocking): pass.
- V059 report-only. Chung against [C88] Table V's per-fluid AAD (blocking set of Q7): methane 3.18 (2.90), ethane 2.47
  (4.23), propane 3.02 (4.30), n-butane 1.12 (4.12), N2 3.49 (7.30), CO2 0.97 (5.49), n-hexane 2.97 (4.92), n-heptane
  15.11 (3.85), n-decane 10.90 (4.19), toluene 10.81 (8.58). Pedersen CS, all points: methane 1.99, ethane 3.39, propane
  3.53, n-butane 4.53, N2 6.43, CO2 5.48; n-hexane 12.15, n-heptane 10.93, n-decane 13.83, toluene 12.09.
- V059 methane reference against [HMH75] Table 3: 95 to 160 K max 0.27 % (blocking at HMH75's 5 %, pass); 165 to 190 K
  max 33.7 % (report-only, the critical term is not built, C11).
- V059 mixtures, report-only: Roder and Friend 1985 Table II zero-density lambda0 (interim until NBSIR 85-3024): Chung
  1.86 / 0.59 / 0.49 %, CS 6.36 / 4.64 / 5.22 % (70-30 / 50-50 / 35-65); CF79: Chung 11.31 %, CS 1.34 %.
- V061 (blocking identities): Chung pure limit 0, order 2.0e-15; CS pure limit 0, order 9.2e-14, CS on methane equals
  the reference to 7.5e-14. The vapour / liquid jump (report-only, Chung vapour against CS liquid): methane 15.5 / 20.2 %,
  propane 10.9 / 21.9 %, methane-propane 7.9 / 13.6 % (mean / max).
- Unit and API tests: the Setzmann-Wagner cp0 against CoolProp; the pending default and its text; each explicit method;
  water through the Steam Tables and the aqueous phase.

**Hash.** 353d4ec3fc7bd2ab (main 428f059; 303 cases, 23053 numbers) to cd3e695b25cf05f8 (335 cases, 23450 numbers):
new cases only. With the 32 new case files set aside, this branch reproduces 353d4ec3fc7bd2ab, so no existing output
moved. 0 blocking failures. `tools/check-local.sh` passes on the final head.

## D147. The repository is licensed under Apache-2.0 and made public (owner's ruling 2026-12-07; recorded by the M5 coordinator, [Opus])

**Decision.** The owner, 2026-12-07: "Modify the github repo to be open source licence". Asked to choose, the owner
picked "Apache-2.0 (Recommended)" for the licence, "Include them" for the HYSYS-derived values, and "Make it public
now" for the repository. So:
- `LICENSE` holds the Apache License 2.0 text (from apache.org); `NOTICE` names the copyright holder; `Cargo.toml`
  `license = "Apache-2.0"`; every file header "All rights reserved. Proprietary." becomes "Licensed under the Apache
  License, Version 2.0 (see LICENSE)." (130 files, including `reference/flowstead/` and the header written by
  `validation/reference/if97_tables.py`).
- Everything in the repository and its history is covered and published as it is, including the owner-supplied
  HYSYS reference values (`validation/hysys/`, VALIDATION section 8) and the per-compound conventions read from HYSYS
  (DATA_SOURCES section 7, D26, D27), and `validation/literature/iapws-if97/IF97-Rev.pdf`. The owner was told that
  publishing HYSYS-derived values may conflict with the AspenTech licence terms (DATA_SOURCES section 6 item 5) and
  chose to include them.
- Third-party data keep their own licences (THIRD_PARTY_NOTICES, DATA_SOURCES); Apache-2.0 covers the owner's work.
**Replaces.** D1's "Why" (the engine is proprietary). The clean-room rule of D1 and D17 stays in force: GPL or LGPL
code still cannot be read, copied or translated, because it could not be relicensed under Apache-2.0. D110 (no
simulator databanks as data sources) and the copyright rule for papers are unchanged.
**Check.** `git grep "All rights reserved. Proprietary"` finds nothing; `tools/check-local.sh` passes; the
determinism hash is unchanged (cd3e695b25cf05f8): only comments, docs and package metadata changed.

## D148. M5-3b: Chung is the vapour thermal-conductivity default (stage 1); Rice-Teja over a 16-member reference library is the hydrocarbon-liquid default (stage 2); NBSIR 85-3024 mixture cases; V059 limits by root-sum-square (task M5-3b; rulings by the coordinator under the owner's orders of 2026-12-07; built by [Opus])

**Owner's orders** (2026-12-07, as quoted by the coordinator): "Errors are not acceptable" and "Do what is best for
the sake of perfect engine".

**Q-D1 (a), vapour default: Chung 1988, fed the engine's phase density.** `Conductivity::default()` is `Chung`;
Pedersen CS stays an explicit option ("pedersenCs"). This replaces the owner's ruling (B) of D146, quoted: vapour default
"Pedersen CS (Recommended)". (B) was set aside pending this evidence under "Do what is best for the sake of perfect
engine". The evidence, AAD %:
- V059 against CoolProp 8.0.0, Chung gases at the reference density: methane 3.18, ethane 2.47, propane 3.02,
  n-butane 1.12, nitrogen 3.49, CO2 0.97. At the engine's PR density: 3.15, 3.11, 3.56, 2.09, 2.98, 4.69.
  Pedersen CS gases pass their RSS limits but run higher.
- NBSIR 85-3024 methane + ethane (counted points, below): Chung 2.05 / 1.85 / 2.94; CS 2.17 / 2.36 / 4.17.
- RF85 at zero density: Chung 1.86 / 0.59 / 0.49; CS 6.36 / 4.64 / 5.22. CF79 (CO2 + methane): Chung 11.31,
  CS 1.34. The cause is [C88]'s mixing rules with kij = 1 (D146).

**Q-D2: no interim liquid default.** An unchosen hydrocarbon liquid is `notImplemented`, "liquid default method pending
the Rice-Teja library (D148)", until that library is built, verified and passes its RSS limits (stage 2). Chung and
Pedersen CS stay explicit options with their documented errors. Rice-Teja with the propane / n-dodecane pair (D146 R1)
is not adopted.

**Q-L1 (c): V059 limits by root-sum-square.** Limit = sqrt(method's published AAD^2 + reference correlation's stated
uncertainty^2). The published AAD is [C88] Table V's per fluid for Chung; for Pedersen CS it is [PF87]'s pooled 8.7 %
(p. 185). Note: this combines a published AAD with an expanded uncertainty (k = 2 where the paper states it). Every
method and fluid is reported pass or fail, and no number was changed to make it pass. The stated uncertainties, each
read on the page image:

| fluid | reference, page | stated uncertainty |
|---|---|---|
| methane | Friend et al. 1989, p. 626 | about 2 %; 5 % near critical and saturation |
| ethane | Friend et al. 1991, p. 333 | gas 200 K to Tc 3 %; compressed liquid 2 %; supercritical 4 % below 2 mol/L, 2 % above; 307 to 360 K at 5 to 8.5 mol/L 5 % |
| propane | Marsh et al. 2002, p. 932 | 3 %; 5 % near critical and dilute gas |
| n-butane | Perkins et al. 2002, p. 1263 | 3 %; 5 % near critical and dilute gas |
| nitrogen | Lemmon and Jacobsen 2004, p. 62 | dilute gas 2 %; vapour above 150 K 2 %; below Tc 3 %; critical region 5 % |
| CO2 | Huber et al. 2016, p. 013102-14, Fig. 19 | 2 % at 300 to 500 K, 0.1 to 30 MPa |
| n-hexane | Assael et al. 2013, p. 013106-1 | < 6 % |
| n-heptane | Assael et al. 2013, p. 023101-1 | < 4 % |
| n-decane | Huber and Perkins 2005, p. 53 | 3 % saturated and dense liquid; 5 % vapour |
| toluene | Assael et al. 2012, p. 023101-1 | < 3 % liquid |

**Q-L2 (a):** where the paper states u by region (ethane, propane, n-butane), each point takes its own region's u, and the
limit is sqrt(AAD^2 + mean(u_i^2)) over the points that the check averages. The region maps, with their pages, are
written in `validation/tools/make_cases_m5.py` (`u_point`). The blocking set (inside [C88] Table V's range, with
crit < 1 %) is written in each case before any result is read.

**Q-L3 (a) with two additions: which checks block.**
- Blocking:
  - Chung `aad_in` on the 6 gases.
  - Chung `aad_engine_density` on the 6 gases, because that is what users get from the default.
  - Pedersen CS `aad_in` on the 6 gases, to guard an option the engine offers where it meets its limit.
- Report-only, each with its RSS limit and pass/fail shown: the Chung and CS liquids. These are documented limits of
  methods that are not the default; they are not known-failure entries.

Limits (%) and results, AAD at the reference density unless marked:

| fluid | Chung limit, aad_in | Chung aad_in | Chung, engine density | CS limit | CS aad_in |
|---|---|---|---|---|---|
| methane | 3.52 | 3.18 pass | 3.15 pass | 8.93 | 1.99 pass |
| ethane | 5.51 | 2.47 pass | 3.11 pass (limit 5.38) | 9.32 | 3.39 pass |
| propane | 5.68 | 3.02 pass | 3.56 pass (limit 5.52) | 9.36 | 3.53 pass |
| n-butane | 5.73 | 1.12 pass | 2.09 pass (limit 5.47) | 9.42 | 4.53 pass |
| nitrogen | 7.57 | 3.49 pass | 2.98 pass | 8.93 | 6.43 pass |
| CO2 | 5.84 | 0.97 pass | 4.69 pass | 8.93 | 5.48 pass |
| n-hexane | 7.76 | 2.97 pass | 10.02 fail | 10.57 | 12.15 fail |
| n-heptane | 5.55 | 15.11 fail | 9.53 fail | 9.58 | 10.93 fail |
| n-decane | 5.15 | 10.90 fail | 7.65 fail | 9.20 | 13.83 fail |
| toluene | 9.09 | 10.81 fail | 7.23 pass | 9.20 | 12.09 fail |

For the liquids, the engine-density column is the one that counts for a default: Chung fails hexane, heptane and
decane there, so the liquid stays pending (Q-D2).

**NBSIR 85-3024 cases (V059, report-only; target `transport.conductivity_mixture_printed`).** These are Roder and Friend,
methane + ethane at 70/30, 50/50 and 35/65. There are 111 rows (39, 36, 36), each cited by table, report page and run.
The selection rule and the CR < 1 % rule were written in `docs/M5-3B-HANDOFF.md` before any data value was read.
- Both methods take the printed density. The Pedersen CS methane root is the densest one when the density is above
  RHOC.
- CR uses the report's own constants. CR3565 C(4) = -0.1753457E-03 was confirmed on a zoomed image.
- 106 of the 111 printed densities are within 1 % of CoolProp HEOS. The 5 outliers are near critical.
- The 35/65 composition is each source's own: the RF85 paper gives 0.34528 and the report 0.34588.

| mixture | n (counted) | Chung all / counted (gas, dense) | Pedersen CS all / counted (gas, dense) |
|---|---|---|---|
| 70/30 | 39 (20) | 3.88 / 2.05 (2.18, 2.03) | 5.23 / 2.17 (4.41, 1.77) |
| 50/50 | 36 (18) | 4.97 / 1.85 (1.62, 1.88) | 5.37 / 2.36 (3.65, 2.20) |
| 35/65 | 36 (13) | 5.81 / 2.94 (none, 2.94) | 6.41 / 4.17 (none, 4.17) |

**Set 1 rulings (for stage 2).**
- Q-RT1 (a): Rice-Teja with a reference library. The two nearest same-family references bracket omega; testing is
  leave-one-out. Each library member is verified to half a unit against its paper's tables, or against CoolProp where
  the paper prints none.
- Q-RT2: matching is at the same Tr and Pr, with the saturated-liquid floor.
- Q-P1: propane's critical enhancement uses the Marsh et al. 2002 Table 5 empirical form. Amended by Q-RT15 (stage 2): Table 6, the form the paper recommends.
- Q-P2: propane's constants are taken as printed (369.82 K, 5.000 mol/L). Marsh prints no check values, so propane
  is verified against CoolProp at CoolProp's constants.

**Set 3 rulings (for stage 2, all (a)).**
- **Rule R-L** (written before any library result): each liquid's family comes from the database `family` field. Its
  pair is the library member with the nearest omega below and the one with the nearest omega above, in that family.
  Testing is leave-one-out. This follows the paper's references "similar to the fluid of interest" (pp. 417-418).
  - Library:
    - paraffin: methane, ethane, propane, n-butane, n-hexane, n-heptane, n-octane, n-nonane, n-decane, n-dodecane;
    - aromatic: benzene, toluene, ethylbenzene, o-, m- and p-xylene.
  - Pairs:
    - n-hexane: n-butane / n-heptane;
    - n-heptane: n-hexane / n-octane;
    - n-decane: n-nonane / n-dodecane;
    - toluene: benzene / ethylbenzene;
    - NBSIR mixtures: methane / ethane.
  - Disclosure: CoolProp scoping (scoping only, not data) had favoured benzene / p-xylene for toluene (1.63 % against
    3.18 %). The rule is applied mechanically all the same, as the coordinator ruled.
- **(i)** An omega outside the family library is outOfRange, with no extrapolation and no silent fallback. The error
  text names Chung and Pedersen CS as explicit alternatives.
- **(ii)** Mixtures use the paper's own choice: the key components (the two largest mole fractions) are the references.
  A component that is not a library member is represented by its family pair (eq 6). If any component cannot be
  represented, the mixture is outOfRange. Mixing uses eqs 7-12 with psi = 1. NBSIR under Rice-Teja is report-only, since
  it is gas-phase.
- **(iii)** A pseudo-component's family comes from M5A's PNA characterisation. Until that exists, its family is "other",
  which gives outOfRange. Heavier paraffin references (C13+) go on the M5 deferred list.
- **(iv)** Each reference uses the EOS its conductivity correlation was fitted with. Propane uses Lemmon 2009 (R3).
  For n-butane, use the EOS that Perkins 2002 names on the page: Buecker-Wagner only if that page names it.
- **Papers:** in `D:\flowstead\support\papers\M5\` (outside the repository), supplied by the owner and the
  coordinator: Assael 2012 (benzene), Thol 2012 (benzene EOS), Zhou 2012, Mylona 2014, Span-Wagner 2003 Part II,
  Lemmon-Span 2006, Buecker-Wagner 2006.

**Check.** `tools/check-local.sh` passes. Hash b2a8a70010b5de1c (was cd3e695b25cf05f8), moved by the 3 new cases only; no
existing output moved. The vapour default was `Pending`, which no case reads.

**Stage 2 (2026-12-07): the Rice-Teja reference library is built and is the hydrocarbon-liquid default.** Rulings by
the coordinator under the owner's delegation of 2026-12-07, recorded as the coordinator's; they implement the owner's
ruling A (two-reference corresponding states for liquids). Code: `crates/transport/src/rice_teja/`.

*The library*, each reference with its own EOS (R-L (iv)), verified to half a unit against its paper's printed values,
or CoolProp 8.0.0 HEOS where the paper prints none:

| member | EOS | conductivity | verification |
|---|---|---|---|
| methane | Friend et al. 1989, 32-term (Tables 1-4, pp. 590-593) | same paper, Tables 8-10 and eq 16 (pp. 596-597) | Table A3 (pp. 632-637): rho, eta, lambda, 278 of 278 single-phase rows, with delta_sigma* = 1 (Q-RT9) |
| ethane | Friend et al. 1991 (Table 1 p. 281) | same paper, Tables 8-10 (pp. 291-292), eqs 18a-20 | Table A3: 385 of 385 rows |
| propane | Lemmon et al. 2009, Table 5 (p. 3154) | Marsh et al. 2002, Table 6 background (Q-RT15) | CoolProp at CoolProp's constants (Q-P2): EOS, and the Table 6 background to 1e-12 |
| n-hexane, n-heptane | Span-Wagner 2003 | Assael et al. 2013, with the paper's empirical enhancement (Q-RT6) | Span-Wagner Table III; the papers' check rows |
| n-octane | Span-Wagner 2003 | Huber-Perkins 2005 | 300 K sample point (printed truncated) |
| n-nonane, n-decane | Lemmon-Span 2006 | Huber-Perkins 2005 | Lemmon-Span Table 10; 300 K sample points |
| n-dodecane | Lemmon-Huber 2004 | Huber et al. 2004 | 300 K, 138.29 |
| benzene | Thol et al. 2012 | Assael et al. 2012, background only | CoolProp; 570 K check row |
| toluene | Lemmon-Span 2006 | Assael et al. 2012 | dilute rows exact; liquid rows 0.008-0.010 low, the size of the crossover (no eta printed) |
| ethylbenzene | Zhou et al. 2012 | Mylona et al. 2014 | CoolProp; 300 K, 60 MPa: 143.0 (Table 21, p. 043104-18) |
| o-, m-, p-xylene | Zhou et al. 2012 (Table 5 pp. 023103-6/-7, Table 6 p. -7) | Mylona et al. 2014 (eqs 12, 14, 16; Tables 3, 8, 13) | CoolProp to 1e-14; check densities to 0.005 kg/m3; Tables 6, 11, 16: 149.8, 166.4, 153.3. o-xylene dilute: eq 12 gives 13.675 against Table 6's 13.68, inside the paper's own 0.05 % fit statement but not to half a unit; kept as reported, nothing adjusted |
| n-butane | Younglove-Ely 1987 MBWR (Q-RT5 (a); eq 1 p. 578, App. J p. 798, App. C p. 582), integrated in closed form | Perkins et al. 2002, Table 6 background (Q-RT14) | App. I: 22 single-phase rows (pp. 762, 789, 793), 20 to half a unit; 716.952 and 585.850 against 716.9 and 585.8 (10 MPa, 160 and 300 K) are 0.002 past half a unit, the mol/dm3 column (12.33, 10.08) agrees and all 32 G were re-read, so those two rows carry 0.055 (accepted by the coordinator); saturation 355 and 360 K to half a unit (the table comes from the paper's ancillary equations, p. 578); background against CoolProp at CoolProp's constants to 1e-12 |

*Rulings.*
- Q-RT5 (a): n-butane uses Younglove-Ely 1987 (JPCRD 16, 577), not Buecker-Wagner.
- Q-RT6 (a), revised: n-hexane and n-heptane take their paper's empirical enhancement. Benzene is background only:
  the empirical form leaves its 570 K check row 0.0026 high, unexplained (the cause is likely C1's 2-figure print,
  unproven); no coefficient is tuned. Every other reference is background only; the worst omission is 0.30 %, reported
  and not added to any limit. Every reference refuses above Tr 0.9. The Olchowy-Sengers crossovers are verified, not
  used in operation; liquid critical enhancement and the crossover are deferred. Not option (c) (Pedersen viscosity).
- Q-RT7 (a): engine database Tc, Pc, Vc, omega and M for the target and the references alike. The critical-constants
  audit (D149) will move these outputs.
- Q-RT8 (a): the method's AAD is 6.0 % (Teja and Rice 1981 Table 1, p. 419); each fluid's margin is reported beside
  its limit.
- Q-RT9 (a): methane eq 16's printed delta_sigma* = 11 is a misprint; the engine uses 1, set by the paper's own
  Table A3 (278 of 278 rows pass with 1, 213 fail with 11, by up to 74 mW/(m K); every liquid row implies 1.000;
  rho_sigma_v/rho_c tends to 1 at Tc, so 1 is continuous). A misprint correction, not a fit; recorded in
  DATA_SOURCES section 3 beside the methane entry. Ethane passes as printed.
- Q-RT10 (a): Pcm = Zcm R Tcm/Vcm with Zcm = sum x Zc,i (database Zc). Chosen on principle, the one-fluid form the
  paper names, not on the NBSIR scores: (a) and the mole-averaged Pc were within 0.3 %, and the NBSIR points stay an
  honest test, not a tuning set. The engine has one mixing rule (no switch); the other rule's numbers are in the
  session notes only.
- Q-RT11 (a): n-octane's lowest temperature is 245 K (`OCTANE_T_MIN`), a data-range limit, not the triple point, which
  no paper in hand prints: Span-Wagner 2003 Part II p. 72, the lowest temperature of the data under the EOS (saturated
  liquid densities from 245 K). Huber-Perkins 2005 states no lower limit; the higher of the two applies. No output
  moved (a dump before and after is identical) and no counted V059 point became refused. To be revisited if a paper
  printing the triple point turns up.
- Q-RT12 (c), amending the crossover ruling: the crossovers are checked in the scratch prototype only (no Rust code,
  Jaeschke-Schley not fetched); the Rust crossover, with the n-hexane, n-heptane and n-octane cp0, joins the deferred
  critical-enhancement item. Checks, against each paper's printed point with its printed viscosity, mW/(m K):
  benzene 570 K 37.7626 (37.763); o-xylene 635 K, 270 kg/m3, 96.41 (96.4); m-xylene 616 K, 220 kg/m3, 82.76 (82.8);
  p-xylene 620 K, 287 kg/m3, 107.75 (107.7); ethylbenzene 617 K, 316 kg/m3, 140.22 (140.2); methane and ethane within
  their Table A3 rows.
- Q-RT13 (a): in operation a pure library member uses its own reference background at its own Tr and Pr, the mixture
  rule's pure limit; validation stays leave-one-out (`rice_teja_leave_one_out`, used by the V059 cases only). Tests:
  a pure member equals its correlation's background to 1e-12; n-heptane with a trace of n-octane falls to pure
  n-heptane in proportion to the trace down to 1e-6, no step.
- Defaults: the hydrocarbon-liquid default is Rice-Teja (`LiquidConductivity::default()`, contract "riceTeja"),
  refusing with its reason (`outOfRange`), no fallback; Chung and Pedersen CS stay explicit options. The three pure
  V059 Rice-Teja `aad` checks block at their RSS limits sqrt(6.0^2 + u^2); the NBSIR liquid blocks at a flat 6.0 %
  per mixture, the stricter limit since the measurements' uncertainty is not added. Merge gate: only former Pending
  errors may move; the merge waited for n-butane.
- Q-RT14 (a), the coordinator's: each reference uses the background of its paper's recommended form. n-butane's is
  Perkins et al. 2002 eq 5 (Table 4) with the Table 6 background (p. 1268), the simplified-crossover form the paper
  recommends (p. 1270), background only under Q-RT6; Tc 425.12 K and 3.920 mol/L as printed (p. 1267), as Q-P2.
  Verified against CoolProp 8.0.0 at CoolProp's Tc 425.16 K to 1e-12; Tc 425.12 against 425.16 moves the background
  by 0.005 % or less. Saturation is tested against App. I (p. 760) at the size measured, citing p. 578.
- Q-RT15 (a), the coordinator's: Q-RT14's principle amends Q-P1. Marsh et al. 2002 recommends the simplified-crossover
  form (p. 939), so propane takes the Table 6 background (p. 937), not Table 5; verified against CoolProp's Table 6 at
  CoolProp's constants to 1e-12. Table 5 against Table 6 on the saturated liquid: +0.18 % at 100 K, within 0.06 % from
  200 to 300 K, +0.42 % at 333 K (Tr 0.90); at 50 MPa -0.23 to +0.12 %. No case output reads it. Library sweep
  before / after, AAD / max %: propane 4.35 / 4.97 to 4.34 / 4.86; n-butane 3.49 / 6.80 to 3.50 / 6.71; ethane (pair
  methane / propane) 3.16 / 6.19 to 3.14 / 6.13. Against Table 6 the Table 5 and Table 7 backgrounds differ by 0.04 % or
  less to 300 K and by +0.58 % and -0.34 % at 380 K (5 MPa). Range 135 K (the correlation's stated lower limit, above
  the EOS's 134.86 K triple point) to 70 MPa.

*Results* (target `transport.conductivity_rice_teja`, cases `V059-riceteja-*`; leave-one-out, from T, P and x only;
counted points as the Chung cases; refusals counted, not left out):

| case | n | refused | AAD % | max % | bias % | limit % | margin | Chung at engine density | CS |
|---|---|---|---|---|---|---|---|---|---|
| n-heptane (pair n-hexane / n-octane) | 15 | 0 | 1.87 | 2.93 | -1.87 | 7.21 | 5.34 | 9.53 | 10.93 |
| n-decane (n-nonane / n-dodecane) | 15 | 0 | 2.25 | 2.88 | +2.25 | 6.71 | 4.46 | 7.65 | 13.83 |
| n-hexane (n-butane / n-heptane) | 15 | 0 | 1.96 | 4.53 | +0.45 | 8.49 | 6.53 | 10.02 | 12.15 |
| toluene (benzene / ethylbenzene) | 12 | 3 | 3.10 | 3.98 | +3.10 | 6.71 | 3.61 | 7.23 | 12.09 |
| NBSIR 70/30 | 11 | 9 | 0.78 | 1.99 | +0.75 | 6.0 | 5.22 | | |
| NBSIR 50/50 | 9 | 9 | 0.65 | 1.47 | +0.34 | 6.0 | 5.35 | | |
| NBSIR 35/65 | 11 | 2 | 0.62 | 0.96 | -0.32 | 6.0 | 5.38 | | |

Toluene's 3 refusals are at 280 K, where benzene would be below its triple point; the NBSIR refusals are above
Tr 0.9. A wider leave-one-out sweep against each member's own correlation (Tr 0.50 to 0.85; saturation, 10 and
50 MPa), AAD / max %: ethane 3.14 / 6.13, propane 4.34 / 4.86 (its V059 case is vapour only), n-butane 3.50 / 6.71,
n-hexane 1.85 / 6.86, n-heptane 1.75 / 3.16, n-octane 3.07 / 7.02, n-nonane 1.76 / 4.89, n-decane 3.15 / 5.51, toluene 3.60 / 4.83,
ethylbenzene 2.12 / 6.52, o-xylene 1.93 / 5.32, p-xylene 2.19 / 3.36; methane, n-dodecane, benzene and m-xylene have
no member on one side (each is its own reference in operation, Q-RT13).

*Corrections and disclosures.* In the stage-2 messages the NBSIR points "19 / 18 / 23 gas-phase" were the points not
counted (CR >= 1 %), not gas. The CoolProp scoping disclosure (set 3) stands.

*Deferred* (M5 list): liquid critical
enhancement with the Rust crossover and the Span-Wagner fluids' cp0; C13+ paraffin references (D148 (iii)).

**Check (stage 2).** `tools/check-local.sh` passes. Hash 4cf000ba80774651 (was b2a8a70010b5de1c), moved by the 7 new cases only (345 cases, 23557 numbers); dumps of every output before and after the default change, Q-RT11 and n-butane are identical outside the new cases: no existing output moved, no former Pending error read by any case.

## D150. M5A-0: petroleum assay characterisation design; Q-A1 to Q-A21 ruled (task M5A-0; 2026-12-08; designed by [Opus]; rulings by the M5 coordinator under the owner's delegation of 2026-12-07)

**Design.** `docs/M5A-DESIGN.md`: two routes to one output. The assay route (TBP, D86, D1160, D2887; bulk SG / API;
optional SG and MW curves; light ends) converts to TBP, builds a working curve, cuts it and gives each cut Tb, SG
and MW, then the M1-10 correlations (D43, D48). The compositional route splits a C(n)+ by Pedersen et al. (2024)
Eqs. 5.10-5.12, 5.20-5.22 and lumps by Eqs. 5.29-5.31, with the built `pedersen_c7plus` and C7+ shift (D69). Both
push `Origin::Hypothetical` compounds. Sources: Riazi, ASTM MNL50 (2005), sections 3.2.2, 3.2.3, 3.5.1, 4.5-4.6,
Table 4.3 (pp. 101-127, 157-187); Pedersen et al. (2024) section 5.1.3-5.5 (pp. 130-147); all read from page
images. The 1966 API Technical Data Book in the folder is not a witness (graphical Edmister methods, replaced in
the 5th edition). Planned cases V062 to V070 (published data only). Tasks M5A-1 to M5A-4 refined, M5A-2b
[Sonnet] (contract wiring) and M5A-5 (stream distillation curves) added.

**Rulings (the coordinator's, 2026-12-08, under the owner's delegation of 2026-12-07, "Do what is best for the sake
of perfect engine"):** (a) on Q-A1 to Q-A15, Q-A17, Q-A18, Q-A20, Q-A21; Q-A16 (c); Q-A19 (a) amended.
- Q-A1: Flowstead's `AssayRequest` / `AssayResult` (D15), missing items added as optional fields (null = default,
  D16); `characterizeFluid` for the compositional route.
- Q-A2: build from Riazi (2005) now; every constant witnessed by it alone is graded single source and flagged
  (D48 item 3) until the second witness arrives. The coordinator has asked the owner for the API Technical Data
  Book 6th edition or later, Procedures 3A1.1, 3A3.1, 3A3.2, 3A2.1, 5A1.13, and Maxwell and Bonnell (1957). Riazi
  p. 107 prints the same Maxwell-Bonnell F for 367-478 K and above 478 K: flagged as a probable misprint.
- Q-A3: D86 to TBP by Daubert (1994) (Riazi Eqs. 3.20-3.22, Table 3.7), Riazi-Daubert (1986) Eq. 3.14 as the
  option. Why, despite Riazi's Example 3.3 (2.2 C against 3.8 C): monotone by construction, the current API
  method, and one example is not a test set. V063 compares both out of sample, report-only.
- Q-A4: D2887 to TBP by Daubert direct (Eqs. 3.23-3.25); via D86 as the option.
- Q-A5: D1160 by Eq. 3.34 at 10 mmHg and Maxwell-Bonnell Eqs. 3.29-3.31, F from the curve's own Watson K when SG
  is known (one more round, Riazi p. 107), else F = 0.
- Q-A6: no D86 cracking correction by default; an input flag says whether the data are corrected; the correction
  (1966 TDB Table 3-0.2 note 2) is an option once a second witness is found.
- Q-A7: monotone cubic (Fritsch-Carlson) inside the data; Riazi Eq. 3.35 at the ends, end point 100 % (closed
  curve) or 99 % (open-ended). The ends are a fit: adopted only after V063 passes out of sample, with the
  consistency test that the working curve reproduces every given point exactly.
- Q-A8: cut Tb is the volume-average temperature of the cut. Q-A9: one Watson K solved to match bulk SG.
- Q-A10: cut MW by the Riazi-Daubert API form (Riazi Eq. 2.51); a bulk MW is compared and warned, never matched,
  not even as an option. Q-A11: Tc, Pc, omega, Vc by the D48 defaults.
- Q-A12: light-end standard liquid densities from Riazi Table 2.1 (SG at 60 F, p. 38), entered under `data/` after
  D149 merges.
- Q-A13: Pedersen split only, C_max 80; no gamma model. Q-A14: equal-weight lumping with the user's group count;
  no count, no lumping; Leibovici deferred. Q-A15: mixed blending by default ([PCS24] Eqs. 5.41-5.43; composite
  TBP on mass basis for assays), weave as an option.
- Q-A16 (c): pseudo-components keep the family "other", so Rice-Teja refuses them (D148 (iii)); PNA (Riazi Eqs.
  3.75-3.82) is computed and reported. The paraffin-family option is re-opened only if the owner supplies
  narrow-fraction conductivity data and it passes on them.
- Q-A17: pseudo-components get hf_ig_298 = 0 and s_ig_298 = 0 by convention (`convention-pseudo-zero`, estimated);
  reactions with them are refused; a test requires a separation's energy balance to be identical on the formation
  and the 298.15 K ideal-gas bases.
- Q-A18: pseudo-components count as hydrocarbons for k_ij (zero, Chueh-Prausnitz option); Nishiumi with CO2, N2,
  H2S by carbon number: the SCN, or for assay cuts the Tb-equivalent n-paraffin carbon number, labelled an
  extrapolation in its method id and graded estimated.
- Q-A19 (a), amended: HYSYS_REQUESTS R17 (one published assay through the Oil Manager, report-only), run by the
  coordinator on the owner's local HYSYS (owner's approval; test reference only, D25) when M5A-4 needs it. No
  `.hsc` committed.
- Q-A20: stream TBP / D86 curves (`PetroleumPropertiesRequest`) are task M5A-5, after M5A-4.
- Q-A21: sulfur and viscosity are accepted, echoed and used only for report-only checks; no tuning.

**Check.** Docs only; `tools/check-local.sh` passes; hash unchanged (4cf000ba80774651).
## D149. Critical-constants audit against the IUPAC review series; rule R-C; n-heptane, methanol, ethanol replaced; water-methanol and water-ethanol k_ij refitted; n-eicosane Vc estimated (task D149; rulings by the coordinator under the owner's orders of 2026-12-07; built by [Opus])

**Audit.** Every compound's Tc, pc, Vc (rho_c) and omega compared with Table 1 of the IUPAC series "Vapor-liquid
critical properties of elements and compounds" (J. Chem. Eng. Data), read from the page images (never the text
layer): Part 2 Ambrose and Tsonopoulos 1995 p. 532 (n-alkanes); Part 3 Tsonopoulos and Ambrose 1995 p. 548
(aromatics); Part 4 Gude and Teja 1995 p. 1027 (alkanols); Part 5 Daubert 1996 p. 366 (branched, cyclo); Part 6
Tsonopoulos and Ambrose 1996 p. 646 (unsaturated); Part 7 Kudchadker et al. 2001 p. 458 (glycols); Part 8
Tsonopoulos and Ambrose 2001 p. 481 (thiols). Omega cross-checked on Ambrose and Walton 1989 Table 1 (n-alkane vapour
pressures). Not covered by any paper in hand (keep their sources): H2, He, N2, O2, Ar, CO, CO2, H2S, SO2, COS, NH3,
H2O, N2O, R134a, CS2, sulfolane, MEA, DEA, MDEA. The owner's earlier transcriptions (`critical-constants.csv`,
`ambrose-walton-1989-table1.csv`) were rechecked against the images: all agree. u below is the paper's stated +-;
for Vc it follows from rho_c's.

**Findings.**
- n-heptane: the database held CoolProp 8.0.0's Tcrit, pcrit, rhocrit for the Span-Wagner short equation, the
  equation's *computed* critical point (541.226 K, 2.7738 MPa, 445.5 cm3/mol), not its adopted reducing point
  (540.13 K, 431.9 cm3/mol): 3.4 u (Tc) and 3.2 u (Vc) from IUPAC (540.2 K, 2.74 MPa, 428 cm3/mol). It was also
  inconsistent with its own omega 0.349. Every other CoolProp compound's values equal its equation's reducing point.
- methanol (de Reuck 1993: 513.38 K, 8.2159 MPa, 113.8 cm3/mol) and ethanol (Schroeder et al. 2014: 514.71 K,
  6.2679 MPa) are 3.5 to 6.6 u from Gude and Teja (512.5 +-0.2 K, 8.084 +-0.02 MPa, 117; 514.0 +-0.2 K, 6.137 +-0.02
  MPa, 168). Each equation's own vapour pressure at the IUPAC Tc meets the IUPAC pc (methanol 8.090 MPa, 0.07 %;
  ethanol 6.19, 0.8 %; n-heptane 2.735, 0.18 %): the IUPAC point lies on the equation's curve.
- Within 1 to 2 u, kept (Q2): n-hexane Tc 1.1 u, pc 1.0 u; cyclopentane pc 1.8 u, Vc 1.0 u; cyclohexane Tc 1.0 u, Vc
  1.0 u; benzene pc 1.9 u; toluene pc 1.8 u; ethylbenzene pc 1.3 u, Vc 1.7 u; p-xylene pc 1.0 u, Vc 1.3 u;
  propylene Tc 1.7 u, pc 1.5 u; isobutene Tc 1.9 u, pc 1.6 u; n-decane, n-undecane Vc 1.0 u. All others within 1 u.
- n-alkane Vc / n dips at C9 to C11 (database 61.38, 60.98, 60.01 against C8 61.55; AT95 61.67, 62.40, 62.64):
  CoolProp reducing densities within 1 u of AT95, kept under R-C (coordinator: data is not changed to pass a test).
  The database Vc itself rises at every step C8 to C20 (tested).
- Omega: database n-alkane omega against Ambrose and Walton's vapour pressures with the database Tc, pc: C1 to C12
  within 0.0009, except n-heptane +0.0025 (the inconsistent set) and n-undecane -0.0021.
- Propylene glycol: D86 stands. Dipole moments: none in the papers in hand; a separate task (coordinator, Q3).

**Rule R-C (coordinator, Q1).** (1) A reference equation's adopted critical point is kept within 2 u of the IUPAC
value (the IUPAC u are "allocated", not statistical, AT95 p. 532). (2) Tc, pc and Vc are replaced together by the
IUPAC set when any is more than 2 u off, or when the database value is an equation's computed rather than adopted
critical point; omega is then recomputed by its definition with the reference equation's p_sat at 0.7 Tc and the new
Tc, pc (`data/tools/d149_constants.py`). (3) Compounds without a reference equation: IUPAC first (as D76). (4)
Standing owner's rulings stay (D86). (5) A model fitted on the constants is refitted by its own procedure; models
that must agree with a reference equation's own constants take them from that equation (Rice-Teja reference
evaluations, the Pedersen methane reference), not from the database.

**Changes** (all through `data/tools/generate_compounds.py`, rows in `data/literature/critical-overrides.csv`):
| Compound | Tc K | pc MPa | Vc cm3/mol | omega |
|---|---|---|---|---|
| n-heptane (AT95 p. 532) | 541.226 -> 540.2 | 2.7738 -> 2.74 | 445.5 -> 428 | 0.349 -> 0.349458 |
| methanol (GT95 p. 1027) | 513.38 -> 512.5 | 8.2159 -> 8.084 | 113.8 -> 117 | 0.564937 -> 0.564625 |
| ethanol (GT95 p. 1027) | 514.71 -> 514.0 | 6.2679 -> 6.137 | 168.6 -> 168 | 0.644 -> 0.644991 |
| n-eicosane | | | (none) -> 1330, estimated | |
n-eicosane Vc (Q4, coordinator): AT95 recommends none above C18. Quadratic in n fitted to AT95's C8 to C16 Vc,
evaluated at 20 (source `at95-vc-extrapolation-d149`, grade estimated). Out-of-sample: C17 +0.40 %, C18 -0.70 %.
Consistency (`data/tools/test_d149.py`): on AT95's C8 to C18 plus the C20 estimate, Vc and Vc / n both rise. MDEA and
sulfolane stay without Vc (no source in hand).

**Refits (rule 5; `validation/literature/water-pairs/refit_d149.py`, `d149_results.json`).** D130's procedure, data,
objective and held-out sets unchanged; the "before" run on the old constants reproduces D130, D131 and D134 exactly.
| Pair | k_ij before -> after | Fit set | Out-of-sample | Verdict |
|---|---|---|---|---|
| water-methanol | -0.0729 -> -0.0780 | bubble P 1.72 -> 1.43 % | bubble T 0.297 -> 0.242 K, y 0.0107 -> 0.0099 | pass (D130 standard); D134 label stays |
| water-ethanol | -0.0988 -> -0.1041 | bubble P 2.09 -> 2.12 % | bubble T 0.622 -> 0.671 K, y 0.0264 -> 0.0272 | below standard, CPA list (D131 rule 3 holds: beats k = 0 on every measure) |
| water-n-heptane | 0.4537 unchanged | 15.63 % | leave-one-out 18.58 -> 18.59 % | pass; trend band unchanged |
- Methanol D134 gamma_w (x_m <= 0.35, Kurihara 1993): 0.0323 -> 0.0316 (the old k on the new constants: 0.0388, and
  bubble T 0.514 K; the refit was needed).
- Ethanol (coordinator's ruling): on the new constants the old -0.0988 scores better on every held-out measure
  (fit P 2.02 %, bubble T 0.541 K, y 0.0254) than the refit -0.1041 (2.12 %, 0.671 K, 0.0272): adopting -0.1041
  costs 0.13 K in bubble T. -0.1041 is adopted because choosing between values by their held-out scores would make
  the held-out set part of the fit; the procedure fixes the value, held-out data only tests it (methanol was adopted
  the same way). No other model was fitted on these constants (COSTALD V* and Chung kappa are tabulated; D90 covers
  C1 to C4).

**Moved outputs** (`fs-validate --dump` before and after; 1053 of 23557 numbers in 19 case parts; 0 blocking failures
before and after; non-blocking failures 781 -> 779):
| Case | Measure | Before -> after |
|---|---|---|
| V059 n-heptane, Chung conductivity | AAD in range (max) % | 15.11 (20.52) -> 3.45 (5.34); out of range 22.78 -> 8.19 |
| V059 n-heptane, Rice-Teja | AAD (max) % | 1.87 (2.93) -> 0.77 (1.63) |
| V059 n-hexane, Rice-Teja | AAD (max) % | 1.96 (4.53) -> 1.71 (6.32) |
| V059 n-heptane, Pedersen CS conductivity | AAD (max) % | 10.93 (15.80) -> 11.72 (16.62) |
| V057 n-heptane, LBC viscosity (report-only) | AAD (bias) % | 20.85 (+3.36) -> 25.32 (-25.32) |
| V058 n-heptane, Pedersen CS viscosity | AAD % | 25.25 -> 23.95 |
| V060 n-heptane, surface tension | AAD (bias) % | 7.67 (-5.95) -> 8.20 (-7.75) |
| V051 Ng and Robinson methanol-inhibited hydrate T, 10 parts | dT AAD K | all 10 better by 0.002 to 0.043 (e.g. CO2 20 wt % 6.688 -> 6.645) |
| V056 Chung gas-mixture viscosity, 3 data sets | AAD % | changes <= 0.002 |
| V038 run 2 (ethanol, methanol, n-heptane), V019 | residual properties, identities | about 1e-6 relative; identity noise |
- LBC (Q1b, coordinator): accepted. LBC's reduced density rho Vc enters to the fourth power; its old near-zero bias on
  n-heptane came from the wrong Vc, not from the method.
- Pedersen CS conductivity reads Tc and pc only; the "15 % CS error" in the task brief was Chung's (V059).
- The ethanol k_ij and the n-eicosane Vc move no validation output (no case covers them).
- Unit test `crates/flash/tests/cp69_tables.rs` (Chueh-Prausnitz 1969 Table 4, n-heptane): the engine follows the
  paper's own deviations within 0.11 % (was 0.35 %); 423.16 K, 5000 bar moves +0.93 -> +1.17 % (paper +1.20 %), so
  the rows above the owner's 1 % go from 1 to 2, both rows the paper itself has above 1 %. The pinned count is 2.
- `data/tools/test_water_kij.py` reads the D149 refits (`d149_results.json`) in place of D130's values for the
  refitted pairs and checks ethanol's rule 3 on the new constants.

**Check.** `tools/check-local.sh` passes. Hash 3a19010304cdf404 (was 4cf000ba80774651); every moved number is in the
19 case parts above. Data tests `test_d149.py` (out-of-sample, the estimate in the database, the series consistency,
database Vc rising).

**Approval.** The owner, 2026-12-08: "Do the best and remember this is a thermodynamics engine. No issues, no errors
acceptable." Under that order the coordinator approved the 19 moved case parts exactly as listed in the coordinator's
notes `d149-final-moved-outputs.md`, hash 3a19010304cdf404 (coordinator's approval, 2026-12-08). Merged as a merge commit.

## D151. M5A-1: distillation-curve interconversion and the working curve; Q-C1 to Q-C12 ruled; Eq. 3.35 ends not adopted by default (task M5A-1; 2026-12-09; built by [Opus]; rulings by the M5 coordinator under the owner's delegation)

**Built.** `fs_components::assay` (docs/M5A-DESIGN.md 3.1-3.3): input normalisation (`normalise`), conversion to
TBP (`to_tbp`), the working curve (`curve::WorkingCurve`). D86 to TBP by Daubert 1994 (Riazi 2005 Eqs. 3.20-3.22,
default) or Riazi-Daubert 1986 (Eq. 3.14); D2887 to TBP by Daubert direct (Eqs. 3.23-3.25, default), or via D86
(Daubert Eqs. 3.26-3.28, or Riazi-Daubert Eqs. 3.18-3.19 then 3.14); D1160 by Edmister-Okamoto (Eq. 3.34) and
Maxwell-Bonnell (Eqs. 3.29-3.30), with the Watson-K correction when SG is given (Q-A5). A curve at other percents
is sampled by the monotone cubic at the method's percents inside the data, never extrapolated by the conversion.
Working curve: Fritsch-Carlson monotone cubic through the given points. Constants transcribed from the page images
to `data/petroleum/riazi-2005-table-3.{2,3,4,5,7,9,11}-*.csv` (test `assay_transcriptions`); worked examples to
`validation/literature/riazi-2005/`. Grades: converted points are estimated; every constant rests on Riazi alone
and carries the D150 Q-A2 flag, except Maxwell-Bonnell (below).

**Rulings (the coordinator's, 2026-12-08/09, under the owner's delegations of 2026-12-07, "Do what is best for the
sake of perfect engine", and 2026-12-08, "Do the best ... No issues, no errors acceptable"):** (a) on every question.
- Q-C1: Riazi Table 3.5, 50 % row, a printed 1.8445 is a misprint for 18.445: only 18.445 reproduces the book's
  Example 3.4 (D86(50) = 166.3 C, p. 105) and Table 3.12 (96.0 C, p. 107); 1.8445 gives -229 C. Flagged.
- Q-C2: second witness for Maxwell-Bonnell found: API Technical Data Book, 1966 edition, Procedure 5A1.13, p. 5-17
  (Eqs. 5A1.13-2 to -4, degR). It agrees term for term with Eq. 3.29 and its K-correction after conversion, gives
  the 200-400 F form (Riazi's 367-478 K -3.2985 + 0.009 Tb exactly) and f = 1 above 400 F: Riazi p. 107's repeated
  form for > 478 K is the misprint. Riazi's Q(P) agrees with the 1966 log p* polynomial within 2 % in P (about
  0.3 K). D48 flag closed for the agreeing ranges. The witnesses disagree below 760 mmHg for Tb <= 478 K (1966:
  f = 1 at every subatmospheric pressure): the K-correction is refused there, the reason naming the
  disagreement; without SG, F = 0 (both).
- Q-C3: one Watson K for a D1160 curve, `(1.8 T50)^(1/3) / SG` from the first-round (F = 0) atmospheric TBP
  50 % point, then one more round.
- Q-C4: Eq. 3.34 is printed TBP(10) = D1160(30) - F2; Table 3.13 disproves it (142.5 C needs TBP(30) - F2; the
  printed form gives 146.6). The cascade form is used; the D1160 0 % point (printed D1160(10) - F3, untestable) is
  refused.
- Q-C5: Table 3.9 segment 7 is printed 10-0 while Eq. 3.25 uses it for TBP(5 %): the D2887 5 % and 0 % TBP points
  are not produced.
- Q-C6: outside a method's printed range: refused (`OutOfRange`), naming the limit and the table. D86(50) 250-315 C
  is accepted with a warning: Riazi p. 104 recommends Daubert's method up to 315 C (600 F), as the API does.
- Q-C7: Eq. 3.35 fit: To maximises R^2 of Eq. 3.36 (Riazi p. 109; reproduces the printed To of Table 3.14 sets A,
  B, C), coarse scan plus golden section on (0.5 T1, T1); refused when the best To is at the lower bound (degenerate
  fit); fit points 0 < x < 1; B fixed at 1.5 only on the request's residue flag.
- Q-C8: V062 band 0.10 C: the book truncates as often as it rounds (Table 3.8 Daubert 50 %: 210.69 printed 210.6;
  Riazi-Daubert 10 %: 160.59 printed 160.6); worst case 0.09 C.
- Q-C9: the D86 cracking flag is echoed; a warning when points above 475 F are declared uncorrected.
- Q-C10: Eq. 3.35 ends take the distribution's own shape beyond the outermost given point, shifted by a constant
  to meet it (continuous); the knot form (fitted T(0), T(99 %) as cubic knots) is dropped: 2-3 times worse out of
  sample.
- Q-C11 (amends D150 Q-A7): the extrapolated ends failed out of sample (V063 leave-one-out on ten published curves:
  worst 58.5 K at the low end and 45.1 K at the high end, means about 18 K; 6 of 20 fits degenerate, To running to
  about 0.05 T1 with B 6 to 46), so they are **not adopted by default**. The working curve spans the given points
  (`Ends::AsGiven`); an assay without its 0 % or end point is refused for cutting, naming the missing end
  (`WorkingCurve::missing_ends`, used by M5A-2). Eq. 3.35 ends only on explicit request (`Ends::Riazi`), graded
  estimated, with a warning quoting V063's error, refused when the fit degenerates.
  Open item for M5A-2: open-ended crude assays (residue). Riazi ch. 4 survey: (1) a residue lump with no
  extrapolation: its yield is 100 % minus the last TBP point, its SG from the bulk SG by volume balance over the cuts,
  its MW from the bulk MW by mole balance when given, its Tb from M and SG (Riazi 2.4.2, p. 58); Riazi Table 4.3
  (pp. 157-159) assays report residue yield and SG, so V069 can test it; (2) the distribution model from bulk
  properties (Riazi 4.5.4.6, Eq. 4.56, p. 181): a fit of the Eq. 3.35 family, would need its own out-of-sample test;
  (3) the general crude-property approach (Riazi 4.8, p. 189). To be designed in M5A-2; nothing built here.
- Q-C12: V063 blocking parts are the consistency checks (the working curve reproduces every point of the eleven
  published curves to 1e-9 K and never falls, as given and with the ends option) and the refusal of the six
  degenerate fits; report-only: the leave-one-out deviations (60 K label), Table 3.14 out of sample, and Daubert
  1994 against Riazi-Daubert 1986. Table 3.14 is report-only because it is not blind: the M5A-1 session's prototype
  printed its predictions while choosing the end shape (disclosed to the coordinator).

**Cases.** V062 (21 files): the book's calculated columns of Tables 3.8, 3.10, 3.12, 3.13, Example 3.4's D86(50),
and Eq. 3.35 at the printed parameters of Table 3.14 sets A-D, blocking at 0.10 C; V062b (measured columns and the
Eq. 3.36 regression at the printed integer To) report-only. V063 (7 files) as Q-C12.

## D152. M5A-3: Pedersen plus-fraction split, lumping, mixing and weaving; characterised-fluid package and `characterizeFluid`; Q-B1 to Q-B13 ruled (task M5A-3; 2026-12-09; built by [Opus]; rulings by the M5 coordinator under the owner's delegation of 2026-12-07)

**Built.**
- `fs_components::plus_fraction`: the split of a C(n)+ ([PCS24] Eqs. 5.10-5.12, Brent on t = 1/B), the density
  line (Eqs. 5.20-5.21, anchored at the last measured SCN or, for a C7+ alone, at C6 = 0.86 rho+), SCN molar
  masses by Table 2.3 to C45 and Eq. 5.22 above, the Pedersen Tc, Pc, omega of every fraction, equal-weight
  lumping (Eqs. 5.29-5.31) and SCN-by-SCN mixing (Eqs. 5.41-5.43). [PCS24] Tables 2.3 and 5.6 in `data/petroleum/`.
- `fs_components::fluid`: `characterise_fluid`, `mix_fluids`, `weave_fluids` give a `CharacterisedFluid`
  (component set, composition, pseudo-components, method ids, warnings). Each pseudo-component is a hypothetical
  through `characterise` with M and SG (rho15 / 1000) given, Tb and Vc by Twu 1984, and Tc, Pc, omega given by
  Pedersen. `fluid::pseudo_conventions(compound, carbon_number)` applies the rules every route shares (D154's assay
  cuts call it with their own carbon number, source and note): hf = s0 = 0 (`convention-pseudo-zero`, D150 Q-A17)
  and `carbon_number` set, rounded (here the SCN, or a lump's mole-mean).
- `fs_thermo::characterised::characterised_package`: the cubic package with the engine k_ij and, optionally, the
  Pedersen C7+ shift (Eq. 5.6 or 5.9 for pseudo-components, Eq. 4.46 / 4.49 for the others; D69 items 3 and 4
  wired). The coefficient set must match the EOS family; `CharacterisedFluid::for_pr78` takes a PR-set fluid to
  PR78 by back-solving omega (Q-B10).
- k_ij: a compound with a carbon number is a hydrocarbon of that carbon number; Nishiumi alkane groups with CO2,
  N2, H2S, extrapolated above C16 with the new source `Nishiumi1988Extrapolated` (label says so).
- `characterizeFluid` (API): `CharacterizeFluidRequest` to `AssayResult` (D150 Q-A1).
- Shared types, merged first and alone (Q-B9): `Compound.carbon_number`, `fs_api::contract::AssayResult` with
  `Hypothetical`, `AssayPoint`, `AssayCut`, `PseudoComponentInfo`.
- Cases V065 (Table 5.8), V066 (Table 5.9), V067 (Table 5.12 gas, oil, weave; blend identities). Tests: the
  shift reproduces each pseudo-component's rho15 at 15 C (singles and lumps, SRK and PR); a heater's and a
  separator's duties are identical on the formation and IdealGas298 bases (Q-A17); Tb < Tc for every SCN C7-C80
  of the V065-V067 fluids, SRK and PR sets (Q-B11); the PR78 m of the back-solved omega equals the Eq. 5.3 m to
  round-off for every pseudo-component of those fluids (Q-B10).

**Findings.** Table 5.8 is built with Table 2.3 M to C45 (C20-C26: 275, 291, ... not 14N - 4); with it every value
of Tables 5.8, 5.9, 5.12 is within one unit of its last printed digit. The book used SRK. Misprints: Table 5.8 C41
and C54 mol %, row labels C28 (C38) and C72 (C73); Table 5.9 iC5 Tc 4604; Table 5.12 oil omega printed three rows
high, gas lump labelled C12-C42. The lumping rule is "an SCN joins the group in which its cumulative weight
starts" (p. 141 text agrees).

**Rulings (the coordinator's, 2026-12-08, under the owner's delegation of 2026-12-07):** (a) on Q-B1 to Q-B8;
Q-B9: M5A-3 owns `AssayResult`, delivered in a separate first PR.
- Q-B1 (a): Table 2.3 to C45, Eq. 5.22 above; Eq. 5.22 everywhere as an option.
- Q-B2 (a): one unit of the last printed digit; misprints excluded with reasons.
- Q-B3 (a): the start-of-SCN lumping rule.
- Q-B4 (a): pseudo-component properties through `characterise` (Tb from M, Vc Riazi-Daubert 1980, cp Kesler-Lee,
  parachor Eq. 10.85), with the SG divisor the book uses, cited by page.
- Q-B5 (a): Eq. 5.6 / 5.9 for a lump itself.
- Q-B6 (a): Nishiumi alkane groups, extrapolated above C16 and labelled; a lump takes its rounded mole-mean carbon
  number.
- Q-B7 (a): `carbon_number: Option<Sourced<f64>>` on `Compound`.
- Q-B8 (a): Rust-level `CharacterisedFluid` and package, and `characterizeFluid`; flowsheet hypotheticals and
  `volumeShift: "pedersen"` go to M5A-2b.

**Rulings, round 2 (the coordinator's, 2026-12-09, under the owner's delegations of 2026-12-07, "Do what is best
for the sake of perfect engine", and 2026-12-08, "Do the best ... No issues, no errors acceptable"):** (a) on
Q-B10, Q-B11 and Q-B12.
- Q-B12 (a): SG = rho15 / 1000 kg/m3, the book's usage: [PCS24] p. 149 (under Eq. 5.55: SG at 60 F / 60 F is
  approximately the density in g/cm3) and p. 224 (under Eq. 8.10, the same). Against the true SG(60/60): the oil
  expands by about 0.04 % from 15 C to 15.56 C, which offsets most of the water's 999.016 kg/m3, so rho15 / 1000
  is within about 0.03 % of SG(60/60), where rho15 / 999.016 is 0.06 % high and rho15 / 999.10 0.05 % high.
- Q-B11 (a): Twu 1984 Tb (from M and SG) and Vc for compositional pseudo-components; Tc, Pc and omega stay
  Pedersen's. Tb above 987.8 K (Twu's data reach Tb 1778 R, Twu 1984 p. 137, abstract) is labelled
  `twu-1984-extrapolated`, grade estimated, Tb and Vc both, with a warning naming the SCNs. Evidence: the Kesler-Lee
  Tb-from-M solve (the D43 default) gave Tb above the Pedersen Tc for the Table 5.11 gas from C69 up (C69 1179.8 K
  against Tc 1179.7 K; C80 1305.5 K against 1263.2 K), where the density line reaches 1.08 g/cm3 and Kesler-Lee
  is far outside its range, so the unlumped gas and every blend with it were refused. Twu: C80 Tb 1077.8 K.
- Q-B10 (a): under PR78 each pseudo-component's omega is back-solved through the PR78 m(omega) ([PCS24] Eq. 4.42
  above 0.49, p. 108) so the EOS m equals Eq. 5.3's (the PR76 m of the PR set's omega). The back-solved omega is
  the omega the rest of the engine sees under PR78 (correlations, reports, `characterizeFluid`, source
  `pedersen-2024-eq-5.3-pr78-backsolved`); above 0.49 it differs from the PR (PR76) omega of the same fluid. Below
  0.49 the two forms agree and omega is kept. PR78 jumps by 0.00425 at omega 0.49, so an m between m_PR76(0.49)
  and m_PR78(0.49+) (PR omega about 0.490 to 0.493) has no PR78 omega: such a pseudo-component is refused with
  that reason (none of the V065-V067 fluids has one; asked as Q-B10b).

**Round 3 rulings** (coordinator, 2026-12-10, under the owner's delegation "Do the best ... No issues, no errors
acceptable", 2026-12-08):
- Q-B10b (a): PR78 is refused for a fluid with a pseudo-component in the jump band, by a typed `FluidError` naming
  it. The band: PR omega in (0.490, 0.49333], m from m_PR76(0.49) = 1.06554 to m_PR78(0.49+) = 1.06979; the PR78
  m jumps by 0.00425 at omega 0.49 ([PCS24] Eqs. 4.40, 4.42, p. 108). Test
  `crates/validation/tests/characterised_fluids.rs::pr78_jump_band_refused` (a synthetic pseudo-component at
  0.4905, 0.4915, 0.4933 refused by name; 0.49 and 0.4934 accepted). (c), a per-component m override in the shared
  cubic `EosConfig` so Eq. 5.3's m holds exactly under any family, is a follow-up task the coordinator proposes to
  the owner.
- Q-B13: not the weight mean. Bulk Watson K is Kw = (1.8 MeABP)^(1/3) / SG_bulk: [R05] Eq. 2.13 (p. 35, "for
  petroleum fractions Tb is the mean average boiling point"; again p. 121), MeABP = (MABP + CABP) / 2 (Eq. 3.5,
  p. 101, which [R05] recommends for Watson K), MABP the mole-fraction mean of Tb (Eq. 3.3, p. 100), CABP the
  volume-fraction cube mean in degrees Fahrenheit (Eq. 3.4, p. 101; the printed 255.37 is 459.67 / 1.8 = 255.3722
  rounded, and the exact conversion is used so a single component gives CABP = Tb). One shared function,
  `fs_components::assay::bulk::bulk_watson_k` (with `meabp`, `watson_k`, method id
  `riazi-2005-eq-2.13-meabp-eq-3.5`), used by `characterizeFluid` and by M5A-2's assay route. For the compositional
  route the parts are the C7+ pseudo-components (mole fraction, volume = mass / rho15), SG_bulk the C7+ mass over
  its volume at 15 C, divided by 1000 (Q-B12). [R05] prints no worked MeABP from component data; tests: Eq. 2.13
  against the p. 113 example (Kw 12.1, SG 0.74, Tb 398.8 K), a single component's MeABP equal to its Tb, and a
  two-part mixture by hand.

**Open.** None.

## D154. M5A-2: cutting, cut properties, light ends, the residue lump and the `assay` API; Q-E1 to Q-E9 ruled (task M5A-2; 2026-12-09; built by [Opus]; rulings by the M5 coordinator under the owner's delegation of 2026-12-08)

**Built.** `fs_components::assay::cut` (docs/M5A-DESIGN.md 3.4-3.7) and the `assay` API method (`AssayResult`,
`Compound.carbon_number` from M5A-3's shared types, D152 Q-B7, Q-B9).
- Cutting: by count (equal TBP widths) or by cut temperatures, on the volume, mass or mole basis of the curve.
  Cut integrals by Gauss-Legendre quadrature on each piece of the monotone cubic (exact for its polynomial parts;
  design 3.3's 0.1 % grid would only add a grid error). Light ends in the curve start the first cut at their share
  (3.6, a fixed point); a curve whose first point is above 0 % but at or below that share is accepted, below it
  refused (D151 Q-C11).
- Cut properties: Tb the volume average over the cut (Q-A8); one Watson K solved so that cuts, residue and light
  ends reproduce the bulk SG by volume (Q-A9), found by a scan of Kw in [5, 25] in steps of 0.01 that collects every
  sign change, then Brent: no root or several roots are refused (the mole basis can have two, e.g. 12.80 and 12.90);
  MW by [R05] Eq. 2.51 (Q-A10: a given bulk MW is compared and warned, never matched); critical constants and omega
  by the D48 defaults (Q-A11). Light-end SG from [R05] Table 2.1 (pp. 38-40, `data/petroleum/riazi-2005-table-2.1-
  light-ends-sg.csv`, hand-transcribed with a transcription test, as M5A-1's tables).
- k_ij and enthalpy basis: M5A-3's pseudo-component rules (Q-A17, Q-A18); only the Tb-equivalent carbon number is
  new here (Q-E6, Q-E8).

**Rulings (the coordinator's, 2026-12-09, under the owner's delegation of 2026-12-08, "Do the best ... No issues,
no errors acceptable").**
- Q-E1 (a): an open-ended curve (last point below 100 %, not extrapolated) ends in a residue lump, no
  extrapolation. Fraction 100 minus the last point on the curve's basis; SG given (`residueSpecificGravity` or
  `residueApiGravity`, required: with one Kw, two unknowns and one equation otherwise); the cuts' Kw solved with the
  residue in the bulk-SG balance. Tb from a given residue MW (Eq. 2.51 inverted, `tb_from_api_mw`), else Kw-equal:
  Tb = (Kw SG)^3 / 1.8, graded estimated, with the warning "residue Tb uncertain by about -14 to +54 K; supply
  residue MW" (the band: Riazi Table 4.3, Arabian Light and Hondo ranges closed at 1500 F, Kw-equal Tb minus the
  measured curve's volume-average Tb). Refused unless the last point's T < Tb_res <= 1500 K. A bulk MW stays
  compare-only. Name `RES[assay]<Tb in C>*`. Rejected: (b) residue MW required: every Table 4.3 residue would be
  refused (none prints an MW); (c) bulk-MW mole balance: it amplifies the bulk-MW error by 1 / x_res, 4.7 to 22
  times on Arabian Light (650 to 1049 F+; a 2 % bulk-MW error gives 9 to 44 % in the residue MW), and would match the
  bulk MW against Q-A10; (d) Riazi 4.5.4.6 Methods A, B (Eq. 4.56 from bulk properties): a fit of the family V063
  rejected out of sample, with no test data.
- Q-E2 (a): opt-in `startAtLightEnds` (TBP curves, light ends beside the curve): the curve's 0 % is the database
  normal boiling point of the heaviest light end given, graded estimated, warned. Refused when the light ends are in
  the curve, when the curve already has its 0 % point, or when that Tb is not below the first point. Wherever a
  published assay prints both light ends and an IBP, report the comparison: Table 4.3 has none (no crude prints an
  IBP temperature); none found elsewhere in hand.
- Q-E3: decided by independent evidence (method selection, disclosed): D48 against Twu 1984 on the heaviest
  compounds with IUPAC critical constants and [R05] Table 2.1 Tb, SG (n-C16 to n-C22, Ambrose and Tsonopoulos 1995
  Table 1 p. 532; naphthalene, 1-methylnaphthalene, diphenylmethane, Tsonopoulos and Ambrose 1995 Table 1 p. 548);
  pinned in `crates/components/tests/assay_residue_method.rs`:
  | set | method | Tc AAD / max K | Pc AAD / max % | omega AAD / max |
  |---|---|---|---|---|
  | all 10 | D48 (Kesler-Lee) | 9.28 / 14.34 | 7.04 / 13.14 | 0.0377 / 0.0572 |
  | all 10 | Twu 1984 | 5.18 / 17.58 | 4.96 / 16.56 | 0.0240 / 0.0383 |
  | n-C16-C22 | D48 | 8.48 / 10.97 | 6.56 / 10.21 | 0.0422 / 0.0572 |
  | n-C16-C22 | Twu | 1.74 / 3.30 | 3.19 / 5.16 | 0.0188 / 0.0291 |
  | 3 aromatics | D48 | 11.12 / 14.34 | 8.17 / 13.14 | 0.0270 / 0.0339 |
  | 3 aromatics | Twu | 13.21 / 17.58 | 9.10 / 16.56 | 0.0360 / 0.0383 |
  Twu's n-alkane win is not independent (its n-paraffin reference was fitted to n-alkane critical data); on the
  aromatics D48 is slightly better; the set reaches Tb 642 K only (residues 800-1000 K have no measured critical
  constants). Neither clearly better: (a), D48 for the residue as for the cuts, with a warning above each
  correlation's stated range ([R05] Table 2.16, p. 83, in M: Kesler-Lee Tc, Pc 70-700; Riazi-Daubert Tc, Pc 70-300,
  Vc 70-350; Twu 70-700; Lee-Kesler omega 70-300) and Eq. 2.51's (M 70-700, Tb 300-850 K), on both sides.
- Q-E4 (a): V069 per crude, cumulative volume yields at the range boundaries, cut at the table's boundaries;
  identities and the table's own sums blocking, comparisons report-only (VALIDATION.md V069).
- Data notes (ruled with Q-E4): Table 4.3 has 7 crudes (Brent, Pennington, Arabian Light, Kuwait Export,
  Fereidoon, Hondo Monterey, Boscan; the design said 6). Kuwait's residuum is printed "Range (VEFV) 1000+ F", a
  vacuum EFV cut point: **excluded** from the TBP curve (not converted: no EFV-to-TBP method for a residue cut point
  is in hand); Kuwait's residue lump is 680 F+ (gas oil 680-1000 F plus the residuum, SG by volume). Pennington is
  excluded: its printed yields sum to 100.0 % with no yield for 300-340 F. Brent's light ends are printed by mass
  only and its non-overlapping ranges sum to 96.6 vol %; Fereidoon's printed yields sum to 104.05 vol % (reported).
- Q-E5 (a), amended by Q-E9 (below): PNA by [R05] Eqs. 3.77-3.78 (SG, m; I by Eq. 2.115, n by Eq. 2.114, m by
  Eq. 3.50), the route of Example 3.16. Recorded: Example 3.16 (p. 126) says M = 84.3 "from Eq. (2.51)"; 84.3 is
  Eq. 2.50 (84.29), Eq. 2.51 gives 76.6, a slip in the example. [R05] p. 125's Eqs. 3.81-3.82 (M > 200) take m and
  CH, not SG. The jump the ruled switch at M = 300 would make (Tb from Eq. 2.51 at M 300; xP, xA): SG 0.82 -0.09,
  +0.15; 0.85 +0.33, -0.30; 0.88 +0.58, -0.55; 0.90 +0.66, -0.62; 0.93 +0.75, -0.73; xN -0.07, -0.02, -0.03,
  -0.03, -0.02 (the heavy side clipped from SG 0.88). Superseded by Q-E9: no switch is built.
- Q-E6 (a), with Q-E8: the Tb-equivalent n-paraffin carbon number by [R05] Eq. 2.49 (p. 55; Table 2.6 n-alkane
  constants, C5-C40), N = (M_P - 2.016) / 14.027, not rounded, method `tb-equivalent-carbon-number-extrapolated`
  (Q-A18). Eq. 2.49 diverges at 1070 K (N 40.5 at 800 K, 62.5 at 900 K, 113 at 1000 K, 460 at 1069 K).
  Q-E8 (a): Eq. 2.49 only inside Table 2.6's range; above n-C40's Tb (Eq. 2.42, 796.8 K)
  the carbon number is 40, method `tb-equivalent-carbon-number-capped-c40`, grade estimated, warning
  `carbon-number-capped-c40`. Reason: M5A-3's k_ij of a pseudo-component with CO2, N2, H2S is 1 - m(Vc ratio,
  Delta omega) (Nishiumi 1988, `kij.rs`); the carbon number only marks the compound an alkane pseudo-component and
  labels the source, so the cap changes the label, never the value, and the k_ij never silently becomes 0. Tests:
  `carbon_number_capped_at_c40`; `crates/thermo/tests/assay_kij_c40.rs`: cuts above n-C40 get, with CO2, N2 and
  H2S, exactly 1 - m(Vc ratio, Delta omega) (Nishiumi 1988 alkane group, labelled extrapolated C40), no pair
  not covered, and the same k_ij when relabelled C62. The compound's carbon number is rounded by the shared
  `fluid::pseudo_conventions` (D152; Q-E6's "not rounded" stays true of `Cut.carbon_number`).
- Q-E7 (not (a)): SG and MW curves are designed inputs (3.5, Q-A9) and measured data: per cut, the average over the
  cut, interpolated between the given points, never extrapolated; cuts outside the curve's range fall back to the
  Kw route with a warning. Sub-choices, the coordinator's, all (a):
  - Q-E10: the `gravity` and `molecularWeights` percents are on the TBP curve's own basis; values linear between
    the given points (`sg_curve`, `mw_curve` in `CutRequest`; at least two points, percents rising inside 0-100).
  - Q-E11: averages consistent in mass and moles: volume basis SG = int s / dx, M = int s / int s/m; mass basis
    SG = dx / int 1/s, M = dx / int 1/m; mole basis M = int m / dx, SG = int m / int m/s (a property without a
    covering curve is the cut's own constant and cancels). Methods `sg-curve-cut-average-d154-q-e7`,
    `mw-curve-cut-average-d154-q-e7` (MW grade single-source). Test `cut_averages_conserve_mass_volume_and_moles`:
    on each basis the cuts' volume, mass and moles equal the curve's analytic integrals to 1e-12.
  - Q-E12: the Watson K is solved over the cuts the SG curve does not cover, with the covered cuts fixed, so the bulk
    SG is still reproduced. Guard: a Kw outside the span of [R05] Table 2.1's hydrocarbons from C5 (naphthalene
    9.34 to n-docosane 13.15, pp. 38-40) is refused as unphysical, naming the cause ("the bulk SG is inconsistent
    with the SG curve"); an uncovered cut whose Kw SG lies outside Eq. 2.51's API 14.4-93 (p. 55) is warned
    (`kw-cut-sg-outside-range`). When the curve covers every cut no Kw is solved (`watson_k` None), the bulk SG is
    compared only (warning `bulk-sg-compared`) and not required; the API reports the cuts' own Kw averaged by volume
    (`CutResult::reported_watson_k`); a Kw-equal residue then has no Kw and is refused unless its MW is given.
    Tests `full_coverage_compares_bulk_sg`, `inconsistent_bulk_sg_is_refused`, `residue_without_kw_needs_its_mw`.
  - Q-E13: a cut not covered entirely by a curve takes the Kw route (SG) or Eq. 2.51 (MW), warned
    (`sg-curve-not-covering`, `mw-curve-not-covering`). Test `partial_coverage_solves_kw_over_the_rest`.
- Q-E9 (a), reopening and amending Q-E5: PNA only for M <= 200 (`PNA_M_MAX`), by Eqs. 3.77-3.78 as Q-E5; above, no
  PNA (method `none-above-m-200-d154-q-e9`, warning `pna-not-reported` naming Table III). Measured accuracy on
  Riazi and Daubert (1980) Table II (p. 291, 42 fractions, M 102-227; mole fractions): AAD xP 0.076, xN 0.131, xA
  0.094 on all 42; on the 40 the engine covers (M by Eq. 2.51 <= 200) 0.075, 0.130, 0.086, max 0.28, 0.43, 0.28
  (pinned, `assay_pna_rd80.rs`; data `validation/literature/riazi-daubert-1980/`). Table III (p. 292, 12 heavy
  fractions with Tb, M 233-523): Eqs. 3.81-3.82 give xP AAD 0.34 against the 0.06 [R05] claims (p. 125); as printed
  they put xP above 1 for every aromatic-rich fraction, as if the m coefficient (0.074855) were about ten times too
  large: a suspected misprint, unproven, no correction made. Eqs. 3.77-3.78 failed [R05]'s "safe up to 300" on
  Table III's seven fractions with M <= 300 (xA AAD 0.43). Open item: Riazi and Daubert 1986 (the PNA original,
  design item 6) would settle it; the coordinator asks the owner.
- Round 3, accepted: item 9, the cut integrals by 5-point Gauss-Legendre (exact to degree 9) on 8 sub-intervals of
  each piece between the curve's knots, tested against analytic integrals (T^3 exact, cube root within 1e-14,
  `integrals_match_analytic_ones`); item 10, light ends covering a curve head with no 0 % point (measured data,
  refused if they do not reach the first point); item 11, Table 2.1 by hand, with a second independent pass from
  freshly rendered page images (pp. 38, 40): all ten SG agree.

**Bulk Watson K (coordinator, 2026-12-10).** The bulk Kw in `AssayResult` has one definition on both routes:
Kw = (1.8 MeABP)^(1/3) / SG ([R05] Eq. 2.13, p. 35; MeABP by Eq. 3.5, p. 101), over the cuts, with their SG
(`assay::bulk::bulk_watson_k`, M5A-3's shared function, method `riazi-2005-eq-2.13-meabp-eq-3.5`; V069's bulk Kw
bit-identical to this task's own version before the switch). The Kw solved for the cuts (Q-A9) stays internal as
`CutResult::cut_watson_k`. On V069 the two differ by 0.33 to 0.50. Found while doing it: the cuts' CABP was
computed on degrees Rankine; corrected to Eq. 3.4 (p. 101, the cube root of degrees Fahrenheit, checked on the page
image).

**Rebase.** Onto main ed8947c (PR #87, M5A-3's shared types, D152 Q-B7, Q-B9; PR #89, M5A-3): the pseudo-component
conventions by `fluid::pseudo_conventions`; the bulk Kw by `assay::bulk`. Sources (generator): the riazi-2005 entry
extended with this task's pages; riazi-daubert-1980 and tsonopoulos-ambrose-1995 added. Merged after M5A-3 by the
coordinator's ruling (b): before it, assay cuts would have had the not-covered 0 with CO2, N2, H2S on main.

**Cases.** V064 (identities, blocking) and V069 (Table 4.3; identities and sums blocking, comparisons
report-only), VALIDATION.md. `validation/tools/make_cases_m5a2.py` writes both; V069 reads the transcription
`validation/literature/riazi-2005/riazi-2005-table-4.3-crude-assays.csv`.

## D155. M5A-2b: the `assay` contract against what Flowstead sends; Q-F1 to Q-F7 ruled (task M5A-2b; 2026-12-10; built by [Sonnet]; rulings by the M5 coordinator under the owner's delegation)

D154 had already built the `assay` API with every field of Flowstead's `AssayRequest` and the D150 Q-A1 additions.
Left, and ruled (a) on every question:

- Q-F1: Flowstead always sends `cuts: 10`. With `cutTemperatures`, 10 or null is ignored; for 10 the result warns
  "cuts ignored: cutTemperatures given". Any other count is still refused.
- Q-F2: Flowstead always sends `basis: "volume"`, which refused every D2887 request. It is ignored for D86, D1160
  and D2887; the other mismatches are still refused. For these curves `methods` records "percent basis: curve
  (mass or volume), TBP and cuts volume" (a converted TBP is on the volume basis).
- Q-F3: bulk sulfur and viscosity (D150 Q-A21) go to M5A-4; no request fields yet.
- Q-F4: `AssayRequest` and `AssayMethods` refuse unknown fields. A request with every field set parses (test).
- Q-F5: PNA is `paraffinsVolumeFraction`, `naphthenesVolumeFraction`, `aromaticsVolumeFraction` on
  `pseudoComponents[]`, numbers, null where not reported (M > 200, D154 Q-E9, and `characterizeFluid`); the formatted
  strings in `methods` are removed.
- Q-F6: light ends keep the requested names in `composition`, as `characterizeFluid` does.
- Q-F7: no request field for D151 Q-C7's residue flag; open curves use the D154 residue lump.
- `startAtLightEnds: null` is false (D16); it was a parse error.

Not built here: flowsheet hypotheticals and `volumeShift: "pedersen"`, which D152 Q-B8 sent to M5A-2b but this
task's brief did not carry; open.

**Check.** `crates/api/tests/assay_contract.rs` (round trip, null = default for every optional field of both
requests, effects and refusals). `tools/check-local.sh` passes; hash unchanged (1fa0032bf2423544).

## D153. Dipole moments from NSRDS-NBS 10 (1967); Chung's dense-fluid singularity guarded (fluid-level refusal, pole proximity, point check); helium refused; Chung conductivity refused for polar components; pure-water vapour by IAPWS (task D153; rulings by the coordinator under the owner's delegation of 2026-12-08; built by [Opus])

**Source.** Nelson, Lide and Maryott, *Selected Values of Electric Dipole Moments for Molecules in the Gas Phase*,
NSRDS-NBS 10 (1967), US Government work (licence class A; the report is cited, not stored). Every value read from
the page images (170 dpi), never the OCR layer. Transcription `data/transport/nsrds-nbs10-dipoles.csv` (compound,
CAS, debye, accuracy class, printed page, row), read by `data/tools/generate_compounds.py`, which writes the
`[dipole]` blocks (unit debye) and the source entry `nsrds-nbs-10`. Accuracy classes (p. 2): A +-1 % (0.01 D below
1 D), B +-2 %, C +-5 %, S zero by symmetry, i conformer ambiguity.

**Rulings (the coordinator's, 2026-12-09, under the owner's delegation of 2026-12-08: "Do the best and remember this
is a thermodynamics engine. No issues, no errors acceptable.").**
- Q-D1 (a): 0 with class S stored for the 9 symmetric compounds (methane, ethane, ethylene, CO2, CS2, benzene,
  1,3-butadiene, neopentane, p-xylene); empty where the report has no row (H2, He, Ar, N2, O2, m-xylene, the
  cycloalkanes, C9+ n-alkanes).
- Q-D2 (a): the 9 class A to C values of engine non-polar hydrocarbons entered (propane 0.084, propylene 0.366,
  1-butene 0.34, isobutene 0.50, isobutane 0.132, isopentane 0.13, toluene 0.36, ethylbenzene 0.59, o-xylene 0.62 D).
  `polar()` stays family-based.
- Q-D3 (a): bounds and Q values (n-butane to n-octane, methylcyclohexane) left empty (mu = 0).
- Q-D4 (a): grade "single source", class, page and row in the note.
- Q-D5 (a): CSV plus generator route. Q-D8 (a): no harness change (it reads the stored dipole).
- The 9 engine-polar values: water 1.85 A, methanol 1.70 A, ethanol 1.69 Bi, ammonia 1.47 A, H2S 0.97 A, SO2 1.63 A,
  N2O 0.167 A, CO 0.112 A, COS 0.712 A. MEA, MDEA, propylene glycol, R134a, sulfolane are not in the report: they
  stay empty and refused (`missingData`, D143 Q3).
- Q-D6, rules (i) to (iii), adopted; Q-D10 (a) with the r < 0.9 warning. See below.
- Helium newly refused: accepted. Hydrogen (42 % AAD against CoolProp) and the non-polar omega window: not D153; the
  coordinator proposes a separate task.
- Q-D7 (Chung's polar beta for the conductivity, [C84] Table III): a separate decision, open; it is what lifts the
  Q-D12 refusal.
- Q-D11 (a), then replaced by Q-D12 (a): V059 H2S was first to be retired as computed; with Q-D12 it stays, refused.
- Q-D12 (a): Chung conductivity of a phase with any polar component at x > 0 is refused (below).
- Q-D13 (a): a pure-water phase in any package takes IAPWS (below).
- Flag 1 (accepted): the conductivity guard is the point-level check only (below).
- Flag 2 (accepted): the r < 0.9 warning on pure hydrogen is true and stays until the H2 / He follow-up task. Pure
  water does not reach Chung at all after Q-D13 (the check of this flag found that it did; Q-D13).

**Finding: Chung's dense-fluid term is singular for some reduced dipoles.** [C88] Eq. 10's G2 = N(y)/N(0), with
N(0) = A1 A4 + A2 + A3 independent of y (y = rho Vc / 6). With mu_r^4 in Table II's A_i, G2 goes through zero or
through a pole for a narrow band of mu_r (kappa = 0: 0.48-0.54 at omega 0, 0.66-0.68 at omega 0.1, 0.78-0.79 at
omega 0.25). H2S (mu_r 0.666, omega 0.1005) is inside it: G2 <= 0 from y = 0.244, so Chung gives negative and
infinite viscosities on its liquid and near-critical states (an independent Python re-implementation agrees: AAD
349 % against CoolProp, 16 of 45 grid points with G2 <= 0, against 5.7 % with mu = 0). In mixtures with methane
([C88] Eqs. 14-27) N(0) changes sign at x = 0.286 water, 0.289 ammonia, 0.44 SO2. For the other polar fluids the
dipole is right and needed (CoolProp density fed, T 0.6-1.6 Tc, 1-300 bar; AAD mu = 0 -> NSRDS mu): water 104 ->
13.6 %, methanol 344 -> 8.2 %, ethanol 129 -> 8.5 %, ammonia 27.6 -> 3.8 %.

**The guard (`crates/transport/src/gas_viscosity.rs`, `viscosity_singularity`).**
- (i) Fluid-level root scan: G2 positive and finite at every y on 0 < y <= max(5/12, y of the state), 1000 steps.
  5/12 is [C88] p. 673's reduced-density limit rho Vc = 2.5 (the existing warning bound). Inside Chung's range the
  verdict depends on the fluid or composition only, not on the state asked for.
  The scan samples the end point itself, and refines every sampled local minimum of G2 by golden section over
  its two neighbouring steps, so a negative stretch narrower than a step is caught (coordinator's review, 2026-12-10):
  at the methane + water band edge G2 falls monotonically in y (checked on a 400 000-point grid for x_water 0.24 to
  0.26) and first goes negative at y = 5/12 itself, so the negative stretch is [y_root, 5/12], which holds the
  sampled end point however narrow it is. Unit test `narrow_negative_stretch_refused` bisects to the composition
  whose stretch is under 1e-7 wide (a step is 4.2e-4), checks it is refused and the one just beside it is computed.
- (ii) Pole proximity r = |N(0)| / (|A1 A4| + |A2| + |A3|) < 0.7 -> refused. 0.7 is a guard value, not a fit: it
  sits between the healthy fluids (r = 1.000 for every pure fluid in the database except water 0.751, AAD 13.6 %,
  and hydrogen 0.723) and the singular ones (H2S 0.664, helium 0.060, AAD 1117 %).
- (iii) Point check kept: G2 <= 0 or non-finite at the state -> refused.
- Reason text (`outOfRange`): "Chung dense-fluid term singular for this mu_r (mu_r = .., r = ..)".
- Q-D10 (a): a composition with 0.7 <= r < 0.9 is computed with the warning "near Chung's dense-term singularity
  (r = ..)". Pure water (0.751) and pure hydrogen (0.723) carry it. [C88] p. 672 itself excludes "highly polar
  mixtures" from its mixing rules. Why not (b), refusing every mixture with a kappa = 0 polar component: it would
  refuse every wet or sour natural gas.
- Refused bands with methane (r < 0.7 or a root): x = 0.249-0.297 water, 0.256-0.300 ammonia, 0.406-0.447 SO2,
  0.927-1 H2S. None for methanol, ethanol, COS.
- Why not a universal y_max: the densest states the engine can be asked for reach y = 0.573 (saturated liquid at the
  triple point, 1-butene) and 0.607 (n-dodecane at 124.7 MPa); a y_max of 0.6 or 0.65 refuses hydrogen, whose first
  G2 root (y = 0.576) lies beyond its own densest state (0.558).

| fluid | mu_r | r | own max y | first root y | min G2 to 5/12 | verdict |
|---|---|---|---|---|---|---|
| water | 1.277 | 0.751 | 0.546 | none | 1.001 | computed, warned |
| methanol | 0.912 | 1.000 | 0.565 | none | 0.337 | computed |
| ethanol | 0.755 | 1.000 | 0.564 | none | 0.295 | computed |
| ammonia | 1.122 | 1.000 | 0.551 | none | 1.000 | computed |
| sulfur dioxide | 0.927 | 1.000 | 0.554 | none | 0.721 | computed |
| nitrous oxide | 0.126 | 1.000 | 0.497 | none | 0.642 | computed |
| carbon monoxide | 0.133 | 1.000 | 0.479 | none | 0.727 | computed |
| carbonyl sulfide | 0.413 | 1.000 | 0.533 | none | 0.701 | computed |
| hydrogen sulfide | 0.666 | 0.664 | 0.509 | 0.244 | -0.773 | refused |
| hydrogen | 0 | 0.723 | 0.558 | 0.576 | 1.001 | computed, warned |
| helium | 0 | 0.060 | 0.647 | none | 1.003 | refused (new) |

**Conductivity (`thermal_conductivity.rs`).** Q-D12 (a): a phase with any polar component (`polar()`, D143 Q3) at
x > 0 is refused (`outOfRange`): "<name> is polar: Chung's polar beta not in the engine (D153 Q-D7)". Chung's dilute
conductivity takes beta from omega, the non-polar form; [C88] p. 672 gives polar beta in [C84]. Evidence, the
engine's Chung with the NSRDS-NBS 10 dipoles (PR vapour, 1 bar) against CoolProp 8.0.0: water +35.8 % (400 K),
+35.0 % (450 K), +31.2 % (600 K); ethanol -17.1 % (400 K); ammonia +13.9 % (300 K); methanol -2.7 % (400 K). This
keeps the outcome before D153 (every polar compound refused, then for want of a dipole): wet-gas and sour-gas
conductivity stays refused, as it was. The hydrocarbon dipoles (Q-D2) are not polar() and are computed.
Flag 1: the guard of rules (i) and (ii) is not applied to the conductivity; only the point check (iii) (H2 <= 0 or
non-finite -> refused). r is not a usable measure for Table IV's H2 (pure water 0.225, ammonia 0.177, while H2 >= 1),
and H2 has no pole or root on y <= 5/12 for the polar fluids and their methane mixtures (min H2 over y <= 0.5: H2S
0.62, SO2 0.94, methanol 0.088); methanol's H2 root, between y = 0.5 and 0.6, is caught by (iii). With Q-D12 the
polar fluids do not reach H2 at all; (iii) stays as the second line.

**Pure-water vapour (`water_iapws.rs`, `crates/api/src/lib.rs`).** Q-D13 (a), THERMO-DESIGN 12A.6 as designed: a
phase of pure water, defined exactly as x_water = 1 (water the only component at x > 0), takes IAPWS R12-08 viscosity
and IAPWS 2011 conductivity at the IF97 density at its T and P, in every package. The Steam Tables package and the
aqueous liquid (liquid2) already did; the vapour of a cubic package went to Chung (refused before D153 for want of a
dipole; computed with it, viscosity +4.6 to +11.7 %, conductivity +31 to +36 % against IAPWS). Now its vapour takes
the IF97 Region 2 state, equal to the Steam Tables vapour to round-off (test `pure_water_vapour_is_iapws`, 1e-12);
where IF97 has liquid at that T and P (a cubic package's vapour between its own and IF97's saturation line) it is
refused, naming it (`PureWaterIsLiquid`). Water in a mixture is not pure: the gas method (12A.6).

**Cases.** V055 H2S stays `refused = 1`; only the reason text changes (D153 Q-D6). New V055 parts
`methane-water-0.27/0.29`, `methane-ammonia-0.27/0.295`, `methane-sulfur-dioxide-0.42/0.443` (target
`transport.gas_viscosity_mixture_refusal`, refused at 350 K 1 bar and 400 K 5000 mol/m3; one root-side and one
pole-side composition each) and `methane-water-0.1` (computed). V059 H2S stays `refused = 1`, reason text Q-D12. Tests:
`singular_dense_term_refused`, `mixture_pole_band`, `pole_proximity_nonpolar`, `polar_refused`,
`h2s_conductivity_refused`, `pure_water_vapour_path` (transport); `chung_refuses_singular_polar_mixture`,
`chung_refuses_polar_compound_without_dipole`, `pure_water_vapour_is_iapws` (API).

**Moved outputs** (`fs-validate --dump` on main 92399a0 and on this branch; re-checked on e9c7dbc): 69 of 23759 existing numbers in 12 case
parts, all non-blocking; 0 blocking failures before and after; non-blocking failures 787 -> 787; 7 new case parts
(21 numbers).
| Case | Measure | Before -> after |
|---|---|---|
| V059 toluene, Chung conductivity (0.36 D) | AAD engine density; AAD in range (max) % | 7.234 -> 7.216; 10.814 (12.448) -> 10.781 (12.410) |
| V059 propane, Chung conductivity (0.084 D) | AAD in range % | 3.01995 -> 3.01990 (6e-5 rel) |
| V055 propane, Chung viscosity (0.084 D) | AAD in range % | 3.30689 -> 3.30692 (4e-5 rel) |
| V056 Chung natural gases (Langelandsvik, Lee, Schley) | AAD % | <= 3.5e-7 rel |
| V061 Chung identities and vapour / liquid jumps | identities; jump means | round-off (1e-15 order); jumps <= 1.1e-5 rel |
| V055 methane + water 0.27, 0.29; + ammonia 0.27, 0.295; + SO2 0.42, 0.443 (new) | refused | 2 of 2 states each |
| V055 methane + water 0.10 (new) | computed | 2 of 2 states |
| V055 H2S, V059 H2S | refused | 1 -> 1 (reason text only) |
Outside the cases (API, no case covers them): helium Chung viscosity computed -> refused (r 0.060); water,
methanol, ethanol, ammonia, SO2, N2O, CO, COS Chung viscosity refused (no dipole) -> computed; a cubic package's
pure-water vapour viscosity and conductivity refused (no dipole) -> IAPWS (equal to the Steam Tables); methane with
water, ammonia or SO2 Chung viscosity refused (no dipole) -> computed outside the refused bands, refused (singular)
inside; polar-component Chung conductivity refused -> refused (reason: polar beta, was: no dipole), R134a's
included (`missingData` -> `outOfRange`).

**Approval.** The owner, 2026-12-10: "Check again if all is perfect, go ahead with merge." The coordinator approves
the moved list above (notes `d153-final-moved-outputs.md`), under the owner's delegation of 2026-12-08.

**Check.** `tools/check-local.sh` passes. Rebased on main e9c7dbc (D155, hash 1fa0032bf2423544): hash
1fa0032bf2423544 -> 611a4d3c2cf344db (388 cases, 24696 numbers). The dump diff against e9c7dbc moves exactly the parts
above, with the same before and after values, and nothing else.

**Open.**
- Validate Chung on a polar-gas mixture viscosity reference (methane-water, methane-ammonia) when one is in hand;
  until then the r < 0.9 warning stays.
- Q-D7, Chung's polar beta for the conductivity: lifts the Q-D12 refusal (wet-gas, sour-gas and polar-compound
  conductivity) when built and validated.
- H2S conductivity: no reference in hand (CoolProp 8.0.0 has none); validate when one is.
- Hydrogen and the non-polar omega window [-0.364, -0.038] (G2 <= 0 at y <= 0.65): separate task.

## D156. M5A-4: characterised fluids in use, assay blending, flowsheet hypotheticals, Pedersen volume shift, bulk sulfur and viscosity; Q-G1 to Q-G13 ruled (task M5A-4; 2026-12-10; built by [Opus]; rulings by the M5 coordinator under the owner's delegation of 2026-12-08; Q-G1 amended by D190)

Questions and findings: the M5A-4 design pass (Q-G1 to Q-G13). Every ruling below is the **coordinator's**, under
the owner's delegation of 2026-12-08: all (a), with the conditions recorded against each.

**PR 1, contract and engine.**

- **Amended by D190 (owner, 2026-12-24, O6): `solve` will estimate what is missing and name each estimate; the refusal below stands until M6-1A builds it.**
- Q-G1 (a), condition: a hypothetical missing any property the package needs is refused with the property named,
  never defaulted. `Flowsheet.hypotheticals[]` takes Flowstead's NBP, MW, SG, Tc, Pc and omega plus
  `criticalVolume` (m3/mol), `carbonNumber`, `density15C` and `eosSet`; all eight are required. Each name must also
  be in `compounds`, appear once, and not be a database name. Every flowsheet hypothetical gets the pseudo
  conventions (hf = s0 = 0, D150 Q-A17). `assay` and `characterizeFluid` emit the new fields. Round trip (the
  condition's test): assay result or characterised fluid -> `Flowsheet.hypotheticals` -> solve gives bit-identical
  component properties, k_ij, shift parameters and a bit-identical PT flash, in memory. Through JSON text the
  round trip holds to 1e-14, not bit for bit: serde_json's default float parser is off by about one ulp; its
  exact `float_roundtrip` feature moves 801 of 24,696 validation numbers at round-off and is left as a follow-up.
- Q-G2 (a): `eosSet` must match the package (SRK "srk", PR "pr", PR78 "pr78"), or `solve` is invalid and names it.
- Q-G3 (a), condition: "pedersen" (Eq. 5.6 constant for hypotheticals, Eq. 4.46 / 4.49 for database compounds)
  and "pedersenT" (Eq. 5.9) are offered on cubic packages, with an `info` note that the default COSTALD liquid
  density is not shifted. "pedersenT" is adopted because both consistency tests pass
  (`characterised_fluids.rs`): S, v and Cp from the shifted EOS agree with central differences of G and H
  (1e-6) at 260-580 K and 0.5-50 MPa, both roots, SRK and PR, lumped and unlumped; and the liquid volume rises with
  T on 250-600 K at 0.1-100 MPa, so no isotherm crosses (smallest dv/dT found +2.7e-4 per K, C7 at 250 K and
  100 MPa).
- Q-G4 (a), condition: the `phaseEnvelope` API is on the follow-up list; not proposed by this task.
- Q-G7 (a), condition: weave defaults to off. Mixed blending as Q-G7 (a): each part cut at the blend's
  boundaries, pieces assigned to slices by midpoint, slice SG volume-additive and MW mole-additive, Tb volume
  average; above the lowest open end one residue lump with Tb by the volume-mean Kw (warned). A blend of one part is
  that assay renamed.
- Q-G8 (a): `blend: [{assay, fraction}]`, `blendBasis` (volume default, mass, mole), `blendMode` ("mix" default,
  "weave"). Fractions sum to 1 within 1e-9. Nested blends, inner viscosities and inner cut counts other than
  Flowstead's 10 are refused; outer curve fields with a blend are refused.
- Q-G9 (a): `bulkSulfurWeightPercent` echoed as `properties.sulfurWeightPercent` (mass-weighted over a blend);
  `kinematicViscosities` (1 or 2 points) echoed as `kinematicViscosity40C` / `100C` and checked against a PR
  flash of the sample at T and 101.325 kPa, Pedersen CS over COSTALD; warnings `bulk-viscosity-compared` always and
  `bulk-viscosity-mismatch` above 30 %. No tuning.

**Check (PR 1).** `crates/api/src/hypo_tests.rs`, `crates/api/tests/assay_blend.rs`,
`crates/api/tests/assay_contract.rs`, `crates/validation/tests/characterised_fluids.rs`. `tools/check-local.sh`
passes; hash unchanged (611a4d3c2cf344db).

**PR 2, validation.** Rulings Q-H1 to Q-H5, the **coordinator's**, under the owner's delegation of 2026-12-08
(questions in the M5A-4 PR 2 findings note). Recorded as they are ruled, before the runs they govern.

- Q-H2, the coordinator's (second ruling, 2026-12-10; replaces the first, which compared saturation pressures at
  fixed T: ill-conditioned on near-vertical dew lines). Registered before measuring: at 10 pressures evenly spaced
  from 1 MPa to 0.9 x the lower of the two lines' highest pressure at T <= (lumped cricondentherm - 10 K), the
  crossing temperatures of each line are compared, |T_lumped - T_unlumped| in K, branch by branch in tracing order;
  a pressure where the two lines cross a different number of times does not count and is reported. The band is
  the measured maximum x 1.5 in K, ruled by the coordinator after the maxima are sent; the P ratio at fixed T and
  the critical points stay report-only. Table 5.4 is run only after the band is ruled. (First measurement on the
  P metric, report-only: max |P ratio - 1| 0.77 to 1.41 at the window edges.)
- Q-H1 (a), on proof that the open envelope is the EOS and not the tracer: the Table 5.4 dew line (all four fluids,
  SRK and PR, C80 and three groups) rises to the 1 GPa p_max with T nearly flat (SRK C80: 672 K at 8.8 MPa, 368 K
  at 99 MPa, 306 K at 988 MPa) and stops only there (304.6 K at 1.63 GPa). At the traced dew points nearest 10, 100
  and 1000 MPa the stability test finds the feed stable 0.05 K above and unstable 0.05 K below; an independent P-VF
  flash from Wilson agrees within 1e-9 K at 10 and 100 MPa (near 1 GPa it starts from the traced crossing, so the
  stability bracket is the independent check there). These are blocking checks; `complete`, the critical point and
  the cricondenbar are report-only for Table 5.4; the critical-point identity stays blocking on Hondo. The Table 5.4
  envelope is in R17b, report-only.
- Q-H4, mine: V068 ran in 41 min; now 3.6 min in release. Cut: Heidemann-Khalil on the C80 fluids (388 s each; an
  open line has no critical point to compare it with); kept: every fluid, every state, every envelope point's
  saturation identity, the stability stride of 5, the dew-line checks on all four fluids.
- Q-H5: Table III's light-set statistics (M 78-214, 85 fractions; [R05] p. 125 the same) include row 42 (M 214),
  so the reproduction applies the same set. Rows 42, 84, 85, 34 and 79 re-read from the page images: clean. The
  printed A max 14.0 equals row 34's 14.01 (ours 23.94 at row 42), and Eq. 13's printed P max 12.1 equals row 72's
  12.07 (ours 12.46 at row 79): the paper's maxima leave out a few rows. A max is a known failure, non-blocking,
  with this evidence; the averages reproduce within 0.05 vol %. G10's wording stands: "reproduction of the paper's
  own statistics on its fitting bank (consistency), not out-of-sample validation". PNA above M 200 stays refused.
- Example 3.16 m: tolerance one unit of the last printed digit (1e-3): the book carries m from the rounded n.
- Q-H5, P max, recorded as the coordinator asked: the Eq. 13-14 row of Table III prints P max 12.1, which is row
  72's 12.07; ours is 12.46 at row 79. Report-only; the same pattern as A max (the paper's maxima leave out rows).
- Q-H3, the coordinator's (2026-12-10), on the cause of 8.2e6 Pa s and -327 W/(m K) for Hondo's heavy liquid at
  300 K: the methane reference state of Pedersen corresponding states lies far below the reference equations
  (viscosity T0 = 23.7 K; conductivity T0 = 10.8 K at 3.42 rho_c). Bounds measured over all 388 cases with the
  refusals switched off; no existing output moves (full dump diff empty):
  - viscosity refused below T0 = 61.37 K, the lowest validated (V058 (b), n-decane 280 K 50 MPa, T0 61.3717 K):
    an evidence bound, not a source limit. Warned below 65 K, which is PCS24 p. 285's switch to Lindeloff's
    heavy-oil correlation (Eqs. 10.33-10.37, a weighted average between 65 and 75 K), not a validity limit; D144
    Q3 recorded it as a warning bound.
  - conductivity refused below T0 = 42.58 K, the lowest validated (V059, n-decane 280 K 50 MPa, T0 42.5869 K):
    evidence bound (the coordinator's (x), at the value measured with the refusal switched off; 45.75 K was the
    first refused point, not the lowest). Warned below methane's triple point, 90.6941 K (Setzmann and Wagner 1991, J. Phys. Chem. Ref.
    Data 20, p. 1064, read from the page image), and above about 2.7 rho_c (HMH75 p. 414). V059's validated points
    at 2.74 to 3.12 rho_c are the evidence that the method holds past that approximate limit.
  - every transport value must be finite and positive, or it is `notFinite` (new `TransportError::NotFinite`).
  - V068 counts every transport case as computed, warned or refused with its reason (blocking counts).
  The heavy-oil extension (Lindeloff et al. 2004) is a high-priority follow-up (STATUS).
- Q-H2, the SRK-oil finding (reported 2026-12-10): the lumping is as the book specifies (V066 reproduces Table 5.9,
  Eqs. 5.29-5.31). The deviation is the k_ij: D63's Chueh-Prausnitz n = 1 hydrocarbon k_ij on Pedersen
  pseudo-components, where Pedersen's model has hydrocarbon-hydrocarbon k_ij = 0 (PCS24 p. 138, Fig. 5.7). With
  those k_ij zero on both fluids the oil SRK lines match in shape (mismatched crossings 9 of 10 -> 1 of 10) and the
  V067 gas and Table 5.4 envelopes close (Table 5.4 cricondenbar 43.7 to 47.3 MPa; open to 1 GPa under D63). PCS24
  chapter 5 has no lumped-against-unlumped envelope example; p. 143 says lumped results match only if each group's
  members split alike, "seldom the case". The coordinator recommends hydrocarbon k_ij = 0 for characterizeFluid
  fluids (both routes; assay pseudo-components keep D63); it moves outputs, so the owner decides. The band waits
  for that ruling.
- Envelope tracer fault found and fixed (Q-H2 follow-up, the coordinator's request): with k_ij = 0 the Table 5.4
  envelopes stopped ("the step fell below 1e-10") at 171.48 K, 1.2 MPa (SRK, three groups). Past the critical
  point the incipient phase was dense (Z 0.042) under the vapour label; 0.1 % lower in P it gains three roots and
  the label jumps to Z 0.48, so the residuals jump and the corrector fails. Now a phase with three roots takes the
  root nearest its Z at the last converged point on the same side of the critical point (labels decide across the
  crossing; without that, V026's critical point moved 1.6e-4 K). All four Table 5.4 envelopes close with k_ij = 0;
  the 388-case dump is unchanged. Blocking check `kij0.complete` on the Table 5.4 identity cases. Unit test
  `crates/flash/tests/envelope_root_branch.rs` (the SRK three-group fluid with k_ij zero): the line passes the old
  stop on the dense roots and closes; it fails without the fix. Accepted by the coordinator with the same-side rule.
- R17: pending, coordinator (HYSYS stalls when a k_ij is written through COM); PR 2 is not held for it (D25).
- k_ij for Pedersen-characterised fluids, option (a). Owner, 2026-12-10: "Yes go ahead", on the coordinator's
  recommendation (the coordinator's): `characterizeFluid` fluids and flowsheet hypotheticals derived from one take
  PCS24's whole set (p. 138): zero between all hydrocarbons, and Table 4.2 (p. 107) for N2, CO2, H2S; assay cuts and
  ordinary mixtures keep D63; user overrides win. PR78 takes the PR block and water pairs keep the engine's
  (coordinator). Misprints (coordinator): CO2-C7+ = 0.1000, not Table 4.2's 0.0100 (in-book witnesses: Tables 7.12
  p. 210, 7.16 p. 213, 9.16 p. 264, 9.23 p. 273; Table 7.16 reprints the SRK block with only this digit different);
  PR N2-CO2 = -0.0170, not +0.0170 (Table 7.12's PR block; the SRK value negative in both tables; the engine's -0.016
  from Nishiumi, Arai and Takeuchi 1988, group 12); H2S-C7+ = 0, the book's choice. The moved-output list is ruled by
  the coordinator under the owner's delegation 2026-12-10 ("Do the best whenever it comes"). Built 2026-12-15 (owner
  "Continue"; branch `claude/m5a-4-kij-pedersen`, not merged before the coordinator's ruling):
  `HydrocarbonKij::Pedersen2024 { family }` in `fs_thermo::kij` (rows: the gases and C1 to nC5 by CAS, any C6
  hydrocarbon the C6 row, pseudo-components and C7+ hydrocarbons the C7+ row; pairs the table does not cover keep the
  engine's); the flowsheet takes it when every hypothetical has an `eosSet` (with both kinds, D63 and an info line).
  Transcription `validation/literature/kij/pedersen-2024-table-4.2.csv`, read back by `pedersen_2024_table_4_2`.
  Consistency (`crates/flash/tests/characterised_pedersen_kij.rs`): Cp = dH/dT, Cp/T = dS/dT, V = dG/dP within 1e-6
  relative, isotherms of V do not cross. Dump: only `characterizeFluid` cases move (V068 Table 5.4 identities,
  transport, lumping); Hondo (assay) gains only the new `n_three_phase` count. The Table 5.4 envelopes close, except PR
  C80: the corrector stalls at 176.48 K, 2.82 MPa, short of the critical point Heidemann-Khalil gives (176.13 K,
  2.657 MPa), with both phases dense and Newton at a 1e-8 residual floor. Ruled (the coordinator, 2026-12-15): (b),
  never a looser tolerance: `complete` of Table 5.4 PR C80 is a known failure, non-blocking, for that reason; the other
  three envelopes' complete, critical-point (lumped, Heidemann-Khalil, V026 tolerance) and cricondenbar checks are
  blocking (the feed stable 0.1 % above the cricondenbar pressure, unstable 0.1 % below); follow-up (high priority):
  step the tracer over the critical point by ln K sign-change extrapolation (Michelsen) and report Heidemann-Khalil's
  critical point. Envelope points flagged three-phase are skipped by the saturation identities and counted, accepted
  (the coordinator) because each is flagged by the stability test of the bulk phase with tm < -1e-7; a point whose test
  failed (tm NaN) is not skipped.
  Q-H2 on the new k_ij (2026-12-15), before the band is ruled:
  - The large differences are on the hot dew branch at low pressure (gas PR 43-69 K, gas SRK 26-63 K, oil PR 2-30 K,
    oil SRK 8-42 K; the lumped gas cricondentherm about 64 K below the unlumped); the cold branch agrees within 0.02 to
    10.8 K. Not the solver's: at each window pressure, on both lines, an independent P-VF flash dew point near the hot
    crossing has the feed stable 0.05 K above it and unstable (tm < -1e-7) 0.05 K below it, 80 of 80 (blocking,
    `hot_bracket.*`). The interpolated crossings of the metric lie up to 4.66 K from those dew points.
  - PCS24 prints no lumped-against-unlumped envelope or cricondentherm for these fluids; p. 143 states that two-phase
    results are independent of the number of pseudo-components only if a pseudo-component's members split with the
    same K-factors.
  - The V067 gas SRK lines (lumped and unlumped) have no critical point, and Heidemann-Khalil finds none: the cold side
    is a second dew branch reaching p_min at 161-162 K with K far from 1 (ln K +0.45 for N2 to -7.0 for the heaviest);
    `complete` there is real.
  - Lines that close: Table 5.4 SRK C80, SRK and PR three groups; V067 oil (all four), gas SRK (both), gas PR lumped.
    Not closed (tracer stall, the Michelsen follow-up): Table 5.4 PR C80 (known failure) and V067 gas PR unlumped
    (183.74 K, 1.61 MPa, inside a region flagged three-phase at 33 of 80 points; the lumping target has no `complete`
    check, the stall is recorded here); its 1 MPa point is the one mismatch.
  Ruling (the coordinator, under the owner's delegation 2026-12-10 "Do the best whenever it comes"; 2026-12-15):
  - The moved set is approved: 194 moved, 93 removed and the added outputs of the support file
    (`D:\flowstead\support\m5a-4-kij-a-dump-diff.md`), with the bracket outputs (additions): only V068
    characterised-fluid cases move, the removed keys are explained, the consistency tests and the Table 4.2 read-back
    pass, the hot-branch gap is the model's (80 of 80 brackets), PCS24 has no quantitative comparison and its p. 143
    statement fits the direction.
  - Q-H2 band, on flash-refined saturation temperatures (`band.*`), per fluid and branch, 1.5 x the measured max:
    cold or bubble branch, lumping accuracy (blocking): gas PR 11.03 K (max 7.35, 8 points tested, 1 excluded as
    three-phase, 1 mismatch), gas SRK 9.63 K (6.42; 9, 1), oil PR 14.94 K (9.96; 7, 3), oil SRK 16.24 K (10.82; 10, 0);
    points on segments flagged three-phase are metastable VLE boundaries, counted not tested; every tested point has
    the +-0.05 K TPD bracket. Hot dew branch, a regression lock on the measured lumping effect, not an accuracy claim:
    gas PR 123.43 K (max 82.28), gas SRK 93.95 K (62.63), oil PR 45.50 K (30.33), oil SRK 63.16 K (42.10). The gas PR
    1 MPa mismatch is metastable, counted. A refined point is the flash's saturation point within 6 K of the crossing
    (the interpolation error is at most 4.66 K), else the stability change bisected over the crossing +- 6 K (one
    point, oil PR 21.6 MPa, where the flash's nearest saturation point was 177 K away).
  - V067 gas SRK: `complete` accepted; below about 1.4 MPa the cold side is the metastable boundary of a two-phase
    region where the stable state has three phases (VLLE); ln K at the lowest point +0.451 (N2), +0.136 (C1), -7.03
    (heaviest) unlumped, +0.317, +0.091, -1.31 lumped.
  - Known failures, both in the Michelsen follow-up: Table 5.4 PR C80 and V067 gas PR unlumped.
  - PCS24's PR characterisation is PR76 (accepted by the coordinator, 2026-12-15): p. 129 relates the characterisation's
    m to omega by Eq. 5.5, m = 0.37464 + 1.54226 omega - 0.26992 omega^2 (the 1976 form), and Table 5.3's PR
    coefficients give m by Eq. 5.3; the 1978 form (Eq. 4.42, p. 108) is only mentioned in Chapter 4. The engine's
    pairing (Pedersen's PR set with PR76; PR78 with omega back-solved, D152 Q-B10) agrees.
  Check (k_ij (a); 2026-12-22). Not one uninterrupted `tools/check-local.sh` run; the parts, all on the committed code,
  data and cases (no file in `crates/`, `data/`, `validation/cases` or Cargo file is newer than the determinism test
  binary of 2026-12-15 16:16):
  - `check-local.sh`, started 2026-12-15, stopped 2026-12-20: fmt, clippy, native tests (determinism and the repository
    cases included), validation, data tests, wasm32-unknown-unknown build and wasm library tests passed; it stopped in
    its last step, the wasm determinism hash (a debug build), without a result. A second run was stopped by the
    coordinator's instruction in the native tests, with no failure up to there.
  - The missing step, run by the coordinator on 2026-12-22 from the same worktree as release builds in a separate target
    folder: determinism on wasm32-wasip1 (wasmtime) and native, both 1bf3682f21dd0d24 with 25264 numbers, equal to
    `validation/determinism.hash`; `fs-validate --check` in release: 404 cases, 11603 checks, 0 blocking failures.
  - fmt, clippy and the 57 data tests repeated on 2026-12-22 on the final tree: pass.
  - Against main (hash 2f156e37efc4b995): 194 outputs moved, 93 removed, 203 added (97 of the ruled list, 106 `band.*`),
    all in V068.
- R17b, report-only (D25; HYSYS V15 run 2026-12-15, recorded 2026-12-22; `validation/hysys/2026-12-15-R17/`), engine -
  HYSYS on the same constants and k_ij: dew temperatures 0.5 to 40 MPa, -5.5 to -20.1 K with PR76, 0.00 to -0.39 K with
  the standard 1978 m(omega); so the gap is HYSYS's m(omega) for omega > 0.49, and the engine keeps PR76 for Pedersen's
  PR set (above). Bubble temperatures (PR78) agree within 0.03 K at 0.5 and 1 MPa; from 2 to 35 MPa HYSYS's are 4 to
  35 K higher and lie inside the engine's two-phase region (feed unstable on both sides). VF at 300 K, 10 MPa: -0.0018
  (PR76), +0.0007 (PR78). HYSYS's envelope utility stops short of its own flashes: not compared.
- V064 blend part (`fluids.blend`, Arabian Light and Hondo Monterey of Riazi Table 4.3): a blend of one is the
  assay bit for bit, a blend with itself within 4.4e-16, the two on each basis conserve volume, moles, SG and MW at
  round-off.

## D157. M5A-5: a stream's TBP, D86, D2887 and D1160 curves and bulk petroleum properties (`petroleumProperties`); Q-I1 to Q-I11 ruled (task M5A-5; 2026-12-22; built by [Opus]; rulings by the M5 coordinator under the owner's delegation of 2026-12-07)

**Built.** `fs_components::assay::stream` (`StreamTbp`: the TBP of a composition), the inverse conversions in
`assay::interconvert` (`daubert_tbp_to_d86`, `riazi_daubert_tbp_to_d86`, `daubert_tbp_to_sd`, `tbp_to_d1160_10mmhg`),
and the API method `petroleumProperties` (Flowstead `Petroleum.cs` `PetroleumPropertiesRequest` / `Result`, D150
Q-A20). No fit is made and no existing output moves.

**Rulings (the coordinator's, 2026-12-22).** Each question with the choice taken and what was rejected.
- Q-I1 (a): the contract's fields `flowsheet`, `composition` (mole fractions, summing to 1 within 1e-6, then
  normalised) and `tbpBasis` (volume, mass, mole; TBP only), plus optional `methods.d86`; null is the default; unknown
  fields refused; the result has an added `methods`. Rejected: contract fields only.
- Q-I2 (a), with the coordinator's condition that the curve is always built on liquid volume and a mass or mole
  `tbpBasis` only converts the axis. A cut's Tb is the mean of T over the cut, so the integral of T over volume is known
  exactly at every cut boundary. T at an interior boundary is the slope there of the polynomial through that integral at
  the nearest boundaries (up to two each side); if it is not strictly between the two cuts' Tb, the line between the
  cuts' mid-volumes. Inside a cut: the parabola with those ends and that mean where monotone, else a power law with the
  same ends and mean. Rejected: a monotone cubic through (mid-percent, Tb), which does not return the cuts' Tb.
  Correction to the premise: `cut_curve` averages Tb on the curve's own basis (mass on a mass curve), not always on
  volume. A cut has one SG and one M, so inside it the three axes are proportional and the three means are the same
  number; building on volume is exact either way.
  Components are sorted (Tb, kind, SG, M, amount) before any sum, so their order changes no bit; equal Tb are one cut;
  interleaved Tb (blended assays) sort like any others.
- Q-I3 (a): a database compound is a plateau at its Tb; at a jump the reported value is the mean of the two sides.
  Refined while building: a plateau is put where the cuts' own curve reaches its Tb (volumes distilled below T add up),
  so a trace of toluene inside a cut does not split or bend the cut. Rejected: giving compounds a boiling range.
- Q-I4 (a): the outer edge of the first and last cut closes the mean linearly (2 Tb minus the inner edge), graded
  estimated; it is not the Eq. 3.35 fit of D151 Q-C11. Inside an end cut whose implied span is above **100 K** the points
  are left out and named. The 100 K is a reporting limit **chosen by the coordinator, with no source; it is not a
  correlation** (`END_SPAN_MAX_K`). Each point kept inside an end cut is warned with the range a rising curve allows:
  for inner boundary T0, mean M and fraction f from the inner side, T0 to T0 + (M - T0) / (1 - f) at the heavy end,
  mirrored at the light end; there is no bound at 0 and 100 % themselves, and T0 is itself reconstructed. A stream with
  one pseudo-component has no known boiling range: its points are left out. Rejected: never reporting inside end cuts.
- Q-I5, changed by the coordinator: water, methanol, glycols, amines, H2, He, Ar, O2, CO and every other compound that
  is not a hydrocarbon are left out, each named with its mass fraction of the stream; the curves and bulk properties are
  of the remaining petroleum material. N2, CO2 and H2S stay as light ends, as `assay` has them. Refused only when no
  hydrocarbon remains. Rejected: refusing chemicals. CO2 has no normal boiling point: it is placed at -78.5 C, the
  1 atm temperature [R05] Table 2.1 prints for it (p. 40).
- Q-I6 (a): SG at 60 F of 23 more database hydrocarbons from [R05] Table 2.1 (pp. 38-40; two passes from separately
  rendered page images; the printed Tb agree with the database within 0.6 K). Not in the table: neopentane, isobutene,
  1,3-butadiene (COSTALD at 60 F); ethylene's printed 0.1388 is not a liquid value (the database's standard density).
  Labelled in a warning. COSTALD agrees with Table 2.1 within 1 % on every hydrocarbon that has both below Tr 0.95.
  Rejected: COSTALD for all, which would differ from the SG `assay` uses.
- Q-I7: the whole stream as sent (the contract has no T, P or phase; for one phase send its composition). A warning when
  the lowest reported point above 0 % lies on a light-end plateau (n-pentane and lighter, N2, CO2, H2S), with their
  volume percent and that D86 does not apply to an unstabilised stream. Rejected: a fixed limit; a flash inside.
- Q-I8 (a): D86 by Eqs. 3.20-3.22 inverted (option: Eq. 3.15, the Riazi-Daubert inverse [R05] prints, p. 102) and D2887
  by Eqs. 3.23-3.25 inverted, from the volume TBP whatever `tbpBasis` is. The forward limits are checked on the inverted
  values: a 50 % point out of range leaves the curve out, a difference out of range the points beyond it, with the limit
  named; the TBP and properties are still given. Rejected: failing the request.
- Q-I9 (a), the contract having `d1160` among its curve kinds: D1160 at 10 mmHg by Maxwell-Bonnell and Eq. 3.34
  inverted; points at or below 478 K are left out (D151 Q-C2). No EFV curve: the engine has no EFV method.
- Q-I10 (a): molecularWeight, specificGravity, apiGravity, watsonK, meanAverageBoilingPoint. The contract's other
  properties are absent and one warning names them. Rejected: density15C as SG x 1000.
- Q-I11: the bands were accepted blind, before any run: 0.5 W in interior cuts and 1.0 W in end cuts (W the cut's TBP
  width), D86 by propagating them through the inverse, 1e-9 K for inversions and cut means. **0.5 W is an acceptance
  criterion, not a proven bound.** Added by the coordinator: convergence over 5, 10, 20, 40 cuts; order; one place, three
  bases; one- and two-compound plateaus. Riazi Tables 3.6, 3.8, 3.10 and withheld Table 4.3 boundaries report-only.

**Measured (V071, first run, nothing tuned afterwards).** Eight closed curves (four synthetic crude, kerosene, Table
3.14 gas oil, Arabian Light, Hondo), 5 to 40 cuts:
- interior error at most 0.169 W, end cuts 0.168 W (both the gas oil at 5 cuts, 4.1 K); the largest in K are 9.3 K
  interior and 17.8 K end, at 5 cuts; at the default 10 cuts 3.9 K and 4.3 K; the interior error falls at every step;
- cut means 1.6e-12 K, the three bases 1.1e-12 K, inversions 1.2e-13 K, no bit changed by order;
- D86 of the rebuilt TBP: at most 1.6 K (kerosene), 3.2 K (gas oil), 7.5 K (Arabian Light) and 14.0 K (synthetic crude;
  D86 is not a test for whole crudes, the last two are the wide-curve worst case). The propagated band is loose (the
  worst point uses 9 % of it): it stays as the blind criterion, and by the coordinator's ruling (2026-12-22, after the
  run) each curve also has a blocking lock at 1.5 times its measured maximum (2.4, 4.8, 11.25 and 21 K). The locks catch
  a regression; they are not accuracy claims;
- open crudes (Brent, Kuwait, Fereidoon, Boscan), below their residue: interior at most 0.222 W, ends 0.173 W, 14.4 K.
  These checks were added after the closed curves had run and are **not blind**; they use the ruled bands, because the closed curves do not test the
  boundary beside a residue;
- withheld printed boundaries: Arabian Light +4.7, -10.8, -4.7 K; Hondo +3.8, +6.1, +1.6 K;
- measured TBP to D86: AAD 8.4 K (max 18.1) on Table 3.6, 2.8 K (max 8.1) on Table 3.8; to D2887 2.9 K (max 4.6) on
  Table 3.10. Riazi quotes 4.6 C and 7.5 C for the forward methods (p. 104). The 18.1 K is Table 3.6's 10 % point, then 13.5 K
  at 0 %. It is the correlation's error, not the inversion's: forward on the same table (V063) Daubert's AAD is 8.0 K, and
  the two miss at the same points with opposite signs:
  | Table 3.6, K | 0 % | 10 % | 30 % | 50 % | 70 % | 90 % | AAD |
  |---|---|---|---|---|---|---|---|
  | D86 to TBP (forward), minus measured TBP | -13.5 | -17.0 | -5.6 | +1.1 | -4.2 | -6.8 | 8.0 |
  | TBP to D86 (inverse), minus measured D86 | +13.5 | +18.1 | +5.8 | -1.0 | +4.4 | +7.5 | 8.4 |
- Reported-grid points the end-span limit leaves out (13 points per curve; closed curves summed over the four N):
  at 50, 100 and 150 K, 62, 17 and 6 of 416 on the closed curves; of 13 each on the open crudes: Boscan 10, 10, 10; Brent Blend 6, 3, 0; Fereidoon 9, 6, 6; Kuwait Export 7, 6, 6.

**Gaps between pseudo-components (the coordinator's ruling, 2026-12-22, second round).** The composition gives only mean
boiling points. Where two neighbouring pseudo-components have nothing between them (a naphtha blended with a residue),
the curve slopes across a gap that a distillation would show as a step: with cuts at 400, 450, 500 K beside a residue at
850 K, in about equal volumes, the 500 K cut is drawn up to about 627 K. The composition cannot tell that gap from a wide
cut, so the slope is accepted but never silent. A reported point between two neighbouring pseudo-components whose Tb
differ by more than the Q-I4 limit (100 K, the same coordinator's choice), or in an interior cut whose implied span is
above it, is kept as an estimate and warned (`tbp-gap`): the point, both neighbours and their Tb, that they
are wide apart, and that if there is a real gap in the boiling range the true curve has a step there. D86, D2887 and D1160 points built from such points carry the same warning (`d86-gap`, ...).
Contiguous assay cuts also trigger it when they are themselves wide: accepted by the coordinator (2026-12-22), the limit
unchanged, because inside such a cut the curve is an estimate too.
Points of the 13-point grid marked: at 5 cuts, synthetic crude 8 (volume, mass, with light ends) and 7 (mole; cuts 110 K
wide), Arabian Light 7 and Hondo 6 (164 K wide); at 10, 20 and 40 cuts none on any closed curve; kerosene and gas oil
none at any N; open crudes cut at the table's own boundaries: Brent 5, Kuwait 4, Fereidoon 2, Boscan 0.

**Check.** V071 (13 files, 97 checks, all blocking ones pass). `crates/components/tests/assay_stream.rs`,
`crates/api/tests/petroleum_properties.rs` (round trip with `assay`, null = default, every refusal and warning).
Hash 1bf3682f21dd0d24 to c4797c83024e09a3 (404 to 417 cases, 25264 to 25533 numbers), new cases only: without V071
the build gives main's hash and an identical REPORT.md.

## D158. `tools/check-local.sh` faster without dropping a check (2026-12-22; built by [Opus]; asked for by the M5 coordinator)

**What changed.**
- The parts that run every validation case are release builds: the determinism test (native and wasm32), the
  repository-cases test, `fs-validate --check`. Every other test stays a debug build, for the debug assertions; so the
  validation cases themselves no longer run with debug assertions. The hash is the same in both builds.
- `fs_validation::parallel`: cases run on several threads (native) and results return in case order. The determinism
  test keeps its repeat pass and its second-thread pass. `FS_VALIDATION_THREADS` caps the threads.
- The three slowest cases (V068 lumped against unlumped: V067 gas PR, oil PR, oil SRK) also split their own work: the
  two envelopes, and the window pressures (`fluids_in_use::lumping`, `band`). No output and no order changed: hash
  1bf3682f21dd0d24, 404 cases, 25264 numbers, native and wasm32, as before.
- wasm32-wasip1 has no threads: five processes share the cases, each runs its share twice and compares, and a last step
  hashes all the bytes in case order against `validation/determinism.hash`. CI's one-process form is unchanged.
- Three lanes run side by side, at most 14 computing threads of 16, at below-normal priority. A step that fails or
  never runs is named at the end and the script exits 1 (tried with a stub cargo: a failing step, a failing wasm
  part, and a test filter that matches nothing).

**Times (this PC).**
- After: **1053 s (17.6 min)** for everything with the builds up to date; a changed crate adds its compile time. Longest
  steps: the wasm part holding V067 gas PR 1049 s (one case, serial, twice), determinism native 665 s, repository cases
  262 s, validation 252 s, debug tests 175 s.
- Before: hours. In the run of 2026-12-15 the debug repository-cases test alone took 9372 s (2.6 h), and the debug
  determinism test makes three such passes; its logged 421407 s spans days in which the PC was probably asleep, so it
  is not a usable time. No clean total exists for the old script.

**Check.** `tools/check-local.sh` (this version) passes: 499 native tests (497 debug, 2 release), 77 wasm library tests,
11603 checks with 0 blocking failures. Afterwards only this text and the summary line that prints the wasm hash changed.

## D159. The envelope tracer steps across a critical point it stalls next to (2026-12-22; built by [Opus]; rulings by the M5 coordinator)

**Cause** of the two stalls (Table 5.4 PR C80 at 176.48 K, 2.82 MPa; V067 gas PR unlumped at 183.74 K, 1.61 MPa):
- Both are at a critical point. There ln P changes fastest and is the specified variable, so the rule that steps across
  (THERMO-DESIGN 10 step 7, written for a specified ln K) does not apply. The line creeps to |ln K| 0.027 and 0.009,
  where the corrector is ill-conditioned: that is the 1e-8 residual floor. Between |ln K| 0.05 and 0.0125 the critical
  pressure interpolated from the closest pair scatters by 0.3 to 40 kPa (gas); at 0.2 it repeats within 6 Pa.
- The gas line has a second cause: both phases have three roots there, and the labels jump to the vapour root across the
  sign change of ln K.

**Rulings** (the coordinator, 2026-12-22):
1. On a stall only, four points with an ln K specified, at +-0.4 and +-0.2, the dense root held (THERMO-DESIGN 10, "Step
   across a critical point"). Not chosen: always switching to ln K near a critical point (moves lines that close); only
   reporting Heidemann-Khalil's point (the line stays open). Described as this project's derivation; no paper cited.
2. Any accepted point with a phase off its root of lowest Gibbs energy is flagged metastable; so is a critical point.
3. Limits of agreement with Heidemann-Khalil 0.05 K and 0.5 kPa: V026's are the same, so neither is stricter.
4. `Envelope::critical` is the mixture's critical point, with its origin. The known difference of an interpolated one is up
   to 2.0 kPa and 0.0075 K (Table 5.4 PR, three groups), not the 4 Pa of the V040 fluids first reported.
5. A failed trial of the three-phase check is counted and noted; the other trials decide.
6. The Heidemann-Khalil scan's spurious points (V067 gas PR unlumped) are D161, straight after this.

**Built.** `crates/flash/src/envelope.rs`: `cross_critical`, `critical_point_near` (Heidemann-Khalil in brackets around a
start: inverse iteration for the eigenvalue, 1e-4 relative difference step for every component, the smallest eigenvalue
checked at the solution), `stability_limit`, `EnvelopeOptions::critical_step` (0.2), `CriticalPoint`, `MetastableRoot`,
`Envelope::failed_trials`; `ThermoModel::helmholtz`. No tolerance changed.

**Results.** V072 (VALIDATION).
- C80: critical point 176.12357 K, 2654.823 kPa (this replaces 176.13 K, 2.657 MPa of D156), crossing 2.0e-5 K and 9.6 Pa
  away; the line ends by the normal rule, from 143 to 87 kPa across p_min in a point converged in 3 iterations.
- V067 gas PR unlumped: 183.76485 K, 1616.164 kPa, crossing 3.3e-6 K and 1.2 Pa away. The critical point is metastable: a
  third phase is more stable there. 7 of its 60 points are on a metastable root.
- V067 gas SRK unlumped has no critical point, shown without the scan: the criticality form does not change sign at positive
  pressure along the stability limit (181 volumes).
- `critical_step` 0.1 and 0.4 give the same critical points within 1e-6 K and 0.1 Pa.

**Moved outputs** (approved: two cases). V068 identities Table 5.4 PR C80: `complete` 0 -> 1 (now blocking), the critical
point added, 85 -> 50 points, 5 flagged three-phase, the open-line diagnostics gone. V068 lumping V067 gas PR: the 1 MPa
mismatch becomes a second excluded three-phase point (`band.cold.n_excluded` 1 -> 2), `max_dt` 68.8 -> 82.2 K (a hot-branch
point now compared, inside the ruled 123.43 K). List: `D:\flowstead\support\m5a-d159-critical-step.md`.

## D161. Heidemann-Khalil's critical point is the one an envelope reports; its scan returns no spurious points (2026-12-22; built by [Opus]; rulings by the M5 coordinator)

**Faults.**
- The scan (`critical_points`) took a difference step of 1e-4 of the smallest mole fraction. On trace pseudo-components that
  is below rounding: the cubic form came out 0 or noise, and its sign changes were returned as critical points (four, 276 to
  286 K, for the V067 gas PR unlumped, where the form is -2).
- The critical point of an ordinary crossing was interpolated from the closest pair of points, where the corrector's noise
  is largest (D159): 2.02 kPa and 0.0075 K off on Table 5.4 PR, three groups. V068 passed it with 5 kPa, called V026's
  tolerance; V026's is 0.5 kPa.

**Rulings** (the coordinator, 2026-12-22; replace D159's ruling 4):
1. `critical` is the converged local Heidemann-Khalil point at every crossing; the interpolated one is its start and
   stays in `crossing`. Where the local solution fails or disagrees, the interpolated point is reported, labelled, with a
   warning.
2. V068's limit is 0.5 kPa; V072's known failure is blocking.
3. The scan's step is scaled to each component's amount; spurious roots are rejected.

**Built** (THERMO-DESIGN 10). The crossing is now interpolated from four points at |ln K| 0.2 and 0.4 (else half, else a
quarter), as after a step across. It agrees with Heidemann-Khalil within 4.0e-5 K and 10 Pa on every validation fluid, so
the plain 0.05 K and 0.5 kPa is the limit; the allowance for a known interpolation error that the ruling permits is not
needed. The scan finds the stability limit by Cholesky and bisection: seconds, not 388 s, on 84 components, so V068 runs
it on the C80 fluids too.

**Moved critical points**, with the residuals of the two conditions (eigenvalue nearest 0, cubic form):

| Fluid | Old T K, P kPa | New T K, P kPa | Change K, Pa | Old residuals | New residuals |
|---|---|---|---|---|---|
| V026 C1/nC4 | 374.15818, 9853.708 | 374.15817, 9853.707 | -1.0e-5, -0 | +5.9e-8, -2.0e-7 | +1.1e-15, +3.0e-12 |
| V040 lean gas | 215.96233, 6549.574 | 215.96233, 6549.573 | -3.7e-7, -0 | +2.7e-9, -1.3e-8 | +8.6e-16, -6.4e-12 |
| V040 C1/C2/C3 | 234.39714, 7421.808 | 234.39712, 7421.804 | -2.3e-5, -4 | +2.4e-7, -4.9e-7 | +6.4e-16, -1.3e-11 |
| V068 Hondo PR | 910.44383, 4199.641 | 910.44383, 4199.641 | -1.1e-6, +0 | +1.8e-9, -2.5e-8 | +2.2e-16, +0.0e0 |
| V068 T5.4 PR, 3 groups | 230.63054, 23666.173 | 230.63807, 23668.191 | +7.5e-3, +2019 | +3.4e-6, +2.6e-5 | -3.7e-16, -3.1e-14 |
| V068 T5.4 SRK, 3 groups | 257.60097, 33615.922 | 257.60096, 33615.866 | -7.3e-6, -56 | +8.6e-7, -2.9e-6 | -5.7e-16, -2.1e-12 |
| V067 gas PR, 3 groups | 190.57337, 4003.078 | 190.57337, 4003.027 | +1.6e-7, -51 | +3.3e-6, -2.3e-5 | -1.2e-15, -2.3e-11 |
| V067 oil PR, unlumped | 611.63147, 23614.415 | 611.63146, 23614.415 | -4.8e-6, +0 | -3.4e-9, -4.6e-8 | +3.3e-15, -5.0e-12 |
| V067 oil PR, lumped | 628.97464, 23852.397 | 628.97465, 23852.400 | +1.0e-5, +4 | -1.5e-7, +3.6e-7 | +1.1e-15, +1.8e-12 |
| V067 oil SRK, unlumped | 591.97907, 22427.459 | 591.97904, 22427.459 | -2.5e-5, +0 | +1.3e-8, -2.9e-7 | +3.5e-15, -2.1e-12 |
| V067 oil SRK, lumped | 619.87498, 21627.913 | 619.87498, 21627.913 | +7.1e-7, +0 | -6.8e-9, +1.8e-8 | +2.8e-15, +8.9e-12 |
| V067 gas PR unlumped, old scan (no critical point) | 275.97160, 18924.091 | 183.76485, 1616.164 | -9.2e1, -17307927 | +8.4e-16, -2.0e0 | +3.5e-15, +9.3e-11 |
| V067 gas PR unlumped, old scan (no critical point) | 275.97160, 18924.091 | 183.76485, 1616.164 | -9.2e1, -17307927 | +7.3e-16, -2.0e0 | +3.5e-15, +9.3e-11 |
| V067 gas PR unlumped, old scan (no critical point) | 285.58874, 18962.064 | 183.76485, 1616.164 | -1.0e2, -17345900 | -9.4e-17, -2.1e0 | +3.5e-15, +9.3e-11 |
| V067 gas PR unlumped, old scan (no critical point) | 285.76383, 18958.934 | 183.76485, 1616.164 | -1.0e2, -17342771 | +2.8e-16, -2.1e0 | +3.5e-15, +9.3e-11 |

Independent check (the coordinator, 2026-12-22): Heidemann-Khalil solved by separate code at 30 to 40 digits agrees with the
new points within 2e-7 K and 0.02 Pa (C1/nC4), 1e-7 K and 0.01 Pa (V040 lean gas), 2.5e-6 K and 0.7 Pa (Table 5.4 PR, three
groups). Script: `D:\flowstead\support\coordinator-review-2026-12-22\hk.py`.

The oil and lumped gas points appear in the cases only as differences between two lines. No envelope point, cricondenbar or
cricondentherm moved.

## D160. A saturation solution past the alpha function's zero is refused (2026-12-22; built by [Opus]; ruled by the M5 coordinator)

**Defect.** At 1000 MPa and vapour fraction 0 `flash_p_vf` returned 111,491 K (R17b fluid, PR76) and 62,390 K (PR78);
through the API methane / n-decane with SRK at 2 GPa was "solved" at 173,863 K. `flash_t_vf` did the same only where the
given temperature was itself absurd (50,000 K and up).

**Cause.** A real solution of the equations, neither trivial nor the ideal-gas limit. Soave's
sqrt(alpha) = 1 + m (1 - sqrt(Tr)) is zero at Tr = (1 + 1/m)^2; past it alpha rises again without limit. For the R17b
fluid a/(bRT) is 1.13 at 700 K, 0.002 at 2500 K and 1.17 at 111,490 K, so the EOS splits the fluid again. These
solutions have distinct phases (max |ln K| 0.58 to 4.3) and pass the tangent-plane test, so neither check could refuse
them. With alpha held at about zero past its zero (a scratch copy), all 7 found on a grid of 15 pressures and 15
temperatures disappear.

**Ruling (the coordinator, 2026-12-22).** A solution is reported only up to the alpha zero of the present component
(mole fraction above 0) with the highest Tc: primary and others, P-VF and T-VF. If that component's alpha has no zero
or is another form (hydrogen and helium as quantum gases, D75; m <= 0; the Soreide-Whitson water alpha), the next
highest Tc that has one; if none has, no limit. The limit is the model's own, not a chosen number.
- It cannot cut an ordinary state: (1 + 1/m)^2 > 1 for every m > 0, so it is always above that component's Tc.
  Smallest limit / Tc: 2.51 over the 53 database compounds with a zero (n-eicosane, SRK; PR 2.77, PR78 2.70); 2.05 over
  the components of the V068 fluids split to C80 (C47, SRK; PR C40 2.32).
- Every mixture saturation point the validation cases compute (814): the closest to its limit is 766.1 K against 2028.1 K,
  a margin of 1262 K (T / limit 0.378); none was dropped.
- The limit is loose where the heaviest component's m is small: Pedersen's C80 with PR has omega near 0, so 19,450 K. On
  30 temperatures from 1500 to 40,125 K at 0.1, 0.5, 1 and 2 GPa the PR C80 fluid never splits; the SRK one splits from
  25,500 K, its limit is 3471 K.

**Built.** `ThermoModel::alpha_zero`, `fs_flash::alpha_limit`, `FlashError::NoPhysicalSaturation`. Solutions past the limit
are dropped before the scan of D68 and before the primary is chosen, so a physical one is returned if there is one.
The object's error says what was asked and that no physical saturation state was found; an info message gives the
temperature found and the component. A PT flash at a given temperature past the limit keeps its result, with an info
message.

**The coordinator's conditions.**
- The search did not miss an ordinary root: the 7 feeds are stable from 50 K (condensate) or 20 K (methane / n-decane,
  k_ij 0) up to the limit, on 464 to 473 temperatures 1 % apart. Below 50 K the condensate's trial phases give tm near -1e12:
  not judged. With the engine's k_ij methane / n-decane splits below about 102 K at 2 GPa into two liquids; neither has
  a vapour fraction, so the refusal stands.
- PH and PS at 1 and 2 GPa (R17b and methane / n-decane): one phase up to the 3000 K cap; from 20,000 and 120,000 K
  refused. Nothing to fix there. Free-water mode gives the same refusal for these feeds (no water in them); with water
  its search stops at 3000 K.
- A physical and an unphysical solution at one pressure: nitrogen with 10 % of a heavy component (Tc 900 K), SRK, at 20 MPa,
  vapour fraction 0.965, 883.0 K and about 14,115 K; the second found from a warm start. 883.0 K is returned. (Corrected
  2026-12-23: the pair first given, ethane at 19,240 K, was a collapsed solution, D168; the next, at 100 MPa, had the
  phases' names swapped, D163.)

**Found, not changed** (corrected 2026-12-23: this first said that a real root was missed; see D168). Near a critical point a
collapsed solution can be accepted: nitrogen with 10 % of the same heavy component, SRK, 30 MPa (critical point 881.73 K,
29.65 MPa), vapour fraction 1, gives 881.494 K with the feed 1 - 0.9 and is refused with 0.1. The refusal is right. It is the
same without D160.

**Tests.** `crates/flash/tests/alpha_limit.rs`, `crates/api/tests/alpha_limit.rs`.

**Check.** The full `tools/check-local.sh` passes on the D160 code on main 82c0430 (hash c4797c83024e09a3 unchanged, native and
wasm32). After the rebase onto 01fc76e (D159, D161; a few lines of `flash/src/lib.rs` and `thermo/src/model.rs` shared),
by the coordinator's ruling only: fmt, clippy, the 531 debug tests, native determinism (352136738d2a8f1a unchanged, 422
cases) and `fs-validate --check` (0 blocking failures); wasm32 not repeated. The dump of every output (25,695 numbers) is
byte-identical before and after.

## D162. Heavy-oil liquid viscosity: the Lindeloff et al. 2004 extension of Pedersen corresponding states, both published forms by name; case V073 (2026-12-22; built by [Opus]; rulings by the M5 coordinator under the owner's delegation)

The paper was supplied by the owner on 2026-12-22. [L04] = Lindeloff, Pedersen, Ronningsen, Milter, J. Can. Pet. Technol. 43(9)
(2004) 47-53; [PCS24] sect. 10.1.2, pp. 284-285; [R93] = Ronningsen, Energy Fuels 7
(1993) 565-573, supplied the same day, the source of the base equation. Page images only. The rulings below are the coordinator's, not the owner's.

**The two sources are different models.** Same base equation; [PCS24] changes the molar-mass rule (Eqs. 10.34 to 10.36
against Eqs. 16, 17) and the pressure term (Eq. 10.37 against Eq. 18). Side by side in
`validation/literature/lindeloff-2004/README.md`. [PCS24] Eq. 10.33 prints 0.1101; [R93] Table V, [L04] and its own text say 0.01101.

**Final ruling on the default (coordinator, 2026-12-22), after the ADIOS score below.**
1. `pedersenCs` is [L04] with its average zone only for a phase whose petroleum part has API 20 or above. The API is that of the pseudo-components' own SG at
   60 F (ideal volume addition), so dissolved gas does not change it. API 20 was a class limit fixed before any score, not tuned to it.
2. Below API 20 the default is what it was: corresponding states down to T0 = 61.37 K, then refused. An evidence bound, not a switch between forms:
   there [L04] was within a factor of 2 on 19 % of the crudes and 8 times too low on average, the unsafe side, and a refusal is better than that number.
3. The refusal says that no method here is reliable for such an oil, what the two named forms did on it, and that one can be chosen by name.
4. `pedersenCsLindeloff2004` and `pedersenCsPedersen2024` are not limited by API; they carry the class warning.
5. Hondo and Boscan stay refused by default. So do most states of [L04]'s own development data: oils 2, 5, 6, 7 and 8 at every state, oils 1 and 4 at 9 of 16 and
   13 of 18 (computed where T0 allows corresponding states), although [L04] fits oils 1, 2, 4 and 8 well.
6. The value steps at API 20 where T0 is below 75 K: from a [L04] value to corresponding states, or to a refusal.

**Rulings on the way.**
- **Q1** Both forms are built, unmodified, chosen by name: `pedersenCsPedersen2024`, `pedersenCsLindeloff2004`; `pedersenCs`
  takes the default form. No switching by value, no tuning.
  **[L04] was then the default for every phase in scope**, ruled by the coordinator on 2026-12-22 under the owner's delegation of 2026-12-07; the owner had been
  asked, had not answered and may still change it (one line: `#[default]` in `HeavyOilForm`). It passes the consistency test, has
  the lower error over the 12 independent fluids and little overall bias, and needs no exception to the owner's rule on fits.
  **Reversed on the evidence:** [PCS24] was first recommended by this session and ruled provisionally (bounded pressure
  term, later version, closer on heavy crudes, lower RMS on the first nine fluids). It then failed the consistency test with
  [R93], and the measured residues turned the independent score. Caveat: the residues were looked at after the earlier
  scores, to settle the Mn limit; all with a printed viscosity were scored.
  The evidence, for [PCS24] / [L04]:
  - Consistency with [R93], who fitted the base equation with M = the number average Mn, on 38 stabilised oils (each one C7+ fraction
    of its molar mass and density, Mw/Mn 1.06 to 1.44): [L04] M = Mn exactly; **[PCS24] fails**, M/Mn 0.944 to 1.124, viscosity
    changed 0.90 to 2.19 times, by more than the paper's largest deviation (36 %) in 68 of 176 states.
  - Independent fluids, RMS factor (bias): the nine first scored 2.70 (1.52) / 3.22 (0.82); with the three residues inside
    Mn 533, scored later to settle the Mn limit, 4.07 (2.35) / 3.16 (1.11).
  - Asphaltic heavy oils: [PCS24] closer (Hondo 0.43 / 0.15, Boscan 0.38 / 0.08, [L04] oils 5 to 7 RMS 1.85 / 3.77).
    Ordinary residues: [L04] closer (Brent 350 C+ 17 / 4.4, Arabian Light 650 F+ 12.6 / 3.5, Pennington 650 F+ 4.6 / 1.7).
    Molar mass alone cannot tell the two kinds apart, so neither form is accurate for heavy oils.
  - Pressure factor at 50 MPa: 2.1 / 4.9. [L04] Eq. 18 as printed, (1/eta) d eta/dP = 0.008 per atm, integrates to an
    exponential (51 at 50 MPa). The linear 1 + 0.008 (P - 1) is **inferred** from the paper's own predicted curves: oil 5 rises
    1.44 to 1.45 times from 55 to 138 bar (linear 1.46, exponential 1.92), oil 2 1.67 (1.66, 2.79), oil 8 1.90 (1.91, 3.57).
  - [PCS24] prints no worked check of Eqs. 10.34 to 10.37 (its Figs. 10.8 to 10.12 are [L04]'s curves). [L04]'s curves were not
    reproduced, since its characterisation (SPE 88364) is not available, but its equations are confirmed: one M per oil fits the
    curves at three temperatures.
- **[R93] checks.** Its Table V statistics are reproduced and blocking (average deviation 11.26 % against 11.39, largest -36.1 % against
  -36.2). Its Table VI "calcd eq 13" column does not follow from its Table V constants (oil 36 at 80 C: 2.85 against 3.10), so it is
  printed only. Oil 35 is left out: MW 198 as printed contradicts Figs. 1 and 3, where it lies near 268.
- **Q2** Only phases with at least 50 % by mass petroleum pseudo-components: the coordinator's limit, not from a source. At 30 % and
  70 % the results are the same on every fluid run: the oil phases of V073 are at least 93 % (by mass), and every phase of the V068
  transport states with T0 below 75 K at least 96 %. Other phases keep their values bit for bit.
- **Q3** The average is linear in T0 on the viscosities. Values computed before for characterised fluids with T0
  from 61.37 to 75 K move. Warned when the two values differ by more than a factor of 2, and where the average
  rises with temperature.
- **Q4** Warned above 34.58 MPa. The [L04] slope, 0.0026 to 0.0054 per atm above the bubble point, is steeper than measured on every oil
  but 5 and 6, up to twice (oils 2, 7, 8), so the warning stays. [PCS24]'s is too flat for the heaviest oils: 0.0017 to 0.0019 per atm against
  0.0033 to 0.0066 measured on oils 5 and 6 (0.0014 to 0.0016 against 0.0016 to 0.0024 on the others).
- **Q5** Refused below T0 = 61.37 K, and corresponding states with a warning above it, where T is over 564.49 K or Mn over 533.3.
  Range warnings from the base equation's data: Mn 115 to 315, 40 to 80 C.
  - The step at 564.49 K, 20 MPa, [L04] (in brackets [PCS24]): oil 5 0.47 (0.26) to 4.7 mPa s, oil 6 0.47 (0.26) to 5.4, oil 7
    0.97 (0.80) to 3.8; none where T0 is above
    75 K (oils 4 and 8). The warning gives both values and calls the accuracy above the limit unknown.
  - Mn stays 533.3 ([L04] oil 6). No whole crude measured is above it (Boscan 497). Of the measured residues above it, only
    Hondo's (Mn 611 to 767) fit [PCS24], within a factor of 2; the others are 10 to 1900 times too high with it and 1.6 to 166 times
    with [L04]. Moving the limit on Hondo alone would be picking the fluid that fits.
- **Q6, C80 against C200** Ending the split at C80 lowers the result on oils 5 to 7 by a factor of 2.6 to 3.1 with [L04] and 3 to 4 with
  [PCS24] (oil 5, 38 C, 137.9 bar: 988 against 3109, and 2300 against 8377; measured 8500 mPa s), and by up to 1.6 on the others. The engine cannot characterise these
  oils unlumped to C200 (no Tb gives M above about 1580). `characterizeFluid` warns when a C7+ plus fraction has M above 413,
  where the factor passes 2 at 300 K with [PCS24] (413 to 425 with the light ends of the eight oils; [L04] 431 to 457, so the
  warning comes a little early with the default). For a plus fraction that starts later the
  level depends on the fluid (C10+: about 480 to 490), so there is no warning there: a limitation. Three groups instead
  of C80 lower the undersaturated oils by 9 to 16 % ([L04]) or 12 to 18 % ([PCS24]).
- **Q7** Table 2 comparison report-only, with blocking regression locks that claim no accuracy.
- **Q8** Heavy oil labelled vapour at high pressure is D163, not this task; V073 takes the heavier phase of the flash.

**Accuracy, measured, full scheme (V073).** Calculated / measured; the other two columns are a scratch comparison:

| fluid, not in [L04] | T0, K | part | [PCS24] | [L04] | corresponding states alone |
|---|---|---|---|---|---|
| Brent, 20 C | 51.0 | heavy | 1.71 | 1.11 | 1.38 |
| Pennington, 40 C | 58.8 | heavy | 1.11 | 0.88 | 0.88 |
| Arabian Light, 60 F | 45.9 | heavy | 2.33 | 1.25 | 2.1 |
| Kuwait Export, 100 F | 44.4 | heavy | 4.42 | 2.19 | 4.3 |
| Fereidoon, 68 F | 41.0 | heavy | 6.90 | 2.96 | 8.3 |
| Hondo, 60 F | 34.9 | heavy | 0.43 | 0.15 | 2.6 |
| Boscan, 100 F | 29.7 | heavy | 0.38 | 0.08 | 11 |
| PCS24 Table 11.17, 40 to 80 C | 54.3-62.3 | heavy | 1.24-1.61 | 0.96-1.07 | 0.85-0.93 |
| PCS24 Table 10.6, 100 C (Westvik 1997) | 66.2-68.4 | average, weight 0.12-0.34 | 1.22-1.54 | 1.27-2.32 | 0.87-1.05 |
| RMS factor, by fluid | | | 2.70 | 3.22 | 3.47 |
| the three residues below Mn 533, by fluid | | heavy | 9.22 | 2.98 | - |
| RMS factor, all 12 | | | 4.07 | **3.16** | - |

- Weak points: Kuwait, Fereidoon and Boscan are 46 to 83 vol % one residue cut whose molar mass is estimated from its SG;
  Brent is printed 6.07 cSt at 20 C and 14.673 at 30 C, which cannot both be right, and only the first is compared;
  the Table 11.17 oil is from the same laboratory but is none of [R93]'s 35.
- [L04]'s eight oils (its development data, so not a test): RMS factor by oil 1.15 to 4.27 ([PCS24] 1.26 to
  1.94), worst point 8.8 (3.7). Below 20 mPa s 58 % (41 %) of 59 points are within the paper's 25 %; above, 46 % (93 %) of 70 within a
  factor of 3.
- Average zone, 65 to 75 K: corresponding states alone is better on Westvik's oil (RMS 1.07 against 1.41), worse on
  [L04] oil 3 (2.5 against 1.6, 9 points). Two oils, opposite signs: no case for changing the published zone.
- Disclosure: the forms were compared on Table 2 before any band was ruled, and the residues were scored after the first
  independent table; no band here was set blind.

**The large independent set: NOAA's ADIOS oil database** (commit 37303bd; supplied by the owner's permission to search for data). Its repository has no
licence file, so only the method (`validation/reference/v073_adios_scoring.py`, scorer `score-viscosity`) and these aggregates are kept; eight records of Environment
and Climate Change Canada, under the Open Government Licence - Canada, are in V073. Rules fixed by the coordinator before any score: whole crudes, fresh
sample, density, 5 cuts to 40 %, a viscosity at 15 C or above, one record per crude; main score at 30 C and above where the heavy-oil part has weight; stop if
another method beats [L04] by more than 10 %. RMS factor by crude (bias):

| set | crudes | [L04] | [PCS24] | corresponding states alone |
|---|---|---|---|---|
| all | 154 | 2.98 (0.71) | 2.89 (1.16) | 2.69 (1.25) |
| API 20 and above, engine density: the default's scope | 138 | **2.26** (0.87) | 2.60 (1.36) | 2.53 (1.26) |
| API below 20 | 16 | 11.1 (0.12) | 5.6 (0.29) | 4.1 (1.12) |
| 15 to 30 C, all but ASTM D2887 curves (wax possible) | 253 | 4.53 (0.53) | 3.73 (0.96) | 4.35 (1.29) |

- Over all 154 corresponding states alone is 9 to 11 % better, at the stop limit, which led to the final ruling. In the default's scope [L04]'s lead is firm:
  of 10,000 resamplings corresponding states wins 0.3 % and [PCS24] 0.1 %. One crude of 154 changes class between whole-crude API (19.93) and the engine's
  (20.08).
- For information, not the stated accuracy: nine of the 154 crudes are missed by more than a factor of 4 by all three methods, several of them doubtful records.
  Without them, API 20 and above (132 crudes) gives 1.61 / 1.96 / 1.95. The coordinator re-read every measured value from the raw records with separate code and
  reproduced every RMS factor and bias of the 154.
- No record gives a residue gravity or a 0 % point, which the engine's assay default needs. Two routes, fixed before the score: A, the engine's option
  `ends` = riazi (73 of 342 crudes refused); B, the curve closed at 68 F and 1500 F as [R05] Table 4.3 closes Hondo and Arabian Light (3 refused). Main:
  A, else B. A alone: 2.53 / 2.57 / 2.42; B alone: 3.03 / 3.14 / 2.86.
- Two corrections after the first run: one record excluded for impossible units (NO00118, 6e-6 cSt), and each crude counted once whatever
  company follows its name, as the rules said and the first run missed. Before the second the scores were 2.83 / 2.83 / 2.69.
- Excluded for data faults: 8 records (4 with viscosity rising with temperature, 3 with a falling curve, 1 with impossible units). Kept though doubtful: AD01432 (viscosity falls 120
  times in 10 K) and AD01233; without them 2.68 / 2.60 / 2.38.
- Most records name no distillation method and were entered as true boiling point curves on their stated basis. The 21 ASTM D2887 curves leave the
  residue out, all three methods read 100 times or more too low there, and they are reported apart; they have no point at 30 C or above.
- Between laboratories, the same crude at the same temperature: median ratio 1.17, below 2.1 for 90 % of 131 pairs.

**The accuracy the result states**, from this set, by the class of the phase: share of crudes within a factor of 2 and of 5, and bias.

| class | crudes | [L04] | [PCS24] |
|---|---|---|---|
| ordinary: Mn 115 to 315, Mw/Mn <= 1.5 | 52 | 79 %, 90 %, 0.70 | 71 %, 92 %, 0.96 |
| broad: Mw/Mn > 1.5 | 80 | 88 %, 100 %, 0.92 | 75 %, 100 %, 1.50 |
| extrapolated: Mn outside 115 to 315 | 6 | 33 %, 83 %, 2.8 | 0 %, 33 %, 8.0 |
| heavy: API below 20 | 16 | 19 %, 31 %, 0.12 | 31 %, 50 %, 0.29 |

**Hondo and HYSYS (report-only), [PCS24]; [L04] in brackets.** 300 K: 224 (84) mPa s against 44.2, a factor of 5. HYSYS is a program, not a measurement,
and there is no measurement at 300 K. At 60 F (288.7 K) the crude was measured at 1034 cSt, 969 mPa s; the engine gives 412 (141)
there and falls to 224 at 300 K, so HYSYS looks low rather than the engine high. Nothing is tuned. As a flowsheet stream at 300 K and 1 atm
Hondo splits into two liquids (known, D156; HYSYS gives one; listed for D163 and R17a): the lighter one (Mn 224, API above 20) gets
a value, the heavier (Mn 574, T0 23.7 K) is still refused. The class belongs to the
phase, so this follows the ruling (coordinator); but that liquid exists only through the false split, which D165 deals with, so the value may go away again.

**The unsafe side.** [L04] reads low by more than a factor of 2 on 28 of the 154 crudes, and low viscosity is the unsafe side for pumps and lines, so every
heavy-oil or averaged result says so. The Watson K (MeABP) of the petroleum part is the better sign: below 11.2 it happens on 19 of 30 crudes, above on 9 of
124; as a ranking it does slightly better than API (0.85 against 0.81, 0.5 is chance; before the repeats were removed). The limit was read off these same
data, so it only words the warning, and the warning says that. An earlier 11.5 from the small set is dropped.

**Conductivity** stays refused below 42.58 K: no heavy-oil counterpart is known.

**Follow-ups.** An input for a measured viscosity (the engine has none; `kinematicViscosities` of an assay is only echoed and compared); the assay's
residue without a given SG.

**Result.** Hash 352136738d2a8f1a (422 cases, main 01fc76e) to cb322dfb2bb9830e (463 cases, 28549 numbers; 13531 checks, 0 blocking failures). Against main only V068's transport
cases move, as approved by the coordinator (2026-12-22): Pedersen liquid viscosity computed 3 to 4 on Hondo (its lighter liquid at 300 K), 10 to 11 and 11 to 12
on Table 5.4, refused 4 to 3 and 1 to 0 twice, the warning counts, and LBC over Pedersen new at Table 5.4's 280 K state (0.2227 PR, 0.1180 SRK). V073 is new.

## D164. The density of phases with pseudo-components from their own SG: COSTALD with solved V*, Thomson 1982, a stretch to the EOS critical volume, by state and not label (task D164; 2026-12-22; built by [Opus]; rulings by the M5 coordinator under the owner's delegation)

**The defect.** Pseudo-components had no COSTALD characteristic volume, so every liquid of a flowsheet with one took the
raw EOS volume. Hondo (SG 0.9377) was reported at 777 kg/m3 at 60 F (-17 %), a kerosene of SG 0.80 at 759 (-5 %), the
Table 5.4 condensate's liquid 6 % low at 15 C. LBC viscosity (-45 to -56 % on Hondo), Chung liquid conductivity (-31 %) and
Weinaug-Katz surface tension (-55 to -61 %) take that density. Found with HYSYS R17a, shown without it. One message said
COSTALD was used, another that it was not.

**Built** (`fs_thermo::pseudo_density`), with the default liquid density method, in phases that hold a pseudo-component
and are not aqueous. No constant is fitted; H, S, G, U, Cp and fugacities do not change.
1. V* of each pseudo-component is solved so that COSTALD gives back its own density at its datum (SG at 60 F, or the
   density at 15 C) and 1 atm.
2. One factor on the V* of a phase's pseudo-components makes them, by themselves at 60 F and 1 atm, have the sum of their
   own volumes, as an assay defines its bulk SG. The mixing rules alone miss Hondo by 2.65 %.
3. The pressure effect is Thomson et al. 1982's. The default elsewhere (Chueh-Prausnitz 1969, D65, D70) carries the factor
   `1 - 0.89 sqrt(omega)`, which changes sign above omega 1.26: density then falls with pressure. Measured bitumens
   confirm that it fails on heavy liquids: there it gives 0.17 to -0.12 of the measured pressure rise.
4. Above `Tr_m` 0.90 the EOS volume is stretched linearly: its value at `Tr_m` 0.90 and the same pressure maps to COSTALD's,
   the EOS critical volume of the composition (3.951 b PR, 3.847 b SRK) to itself.
5. It applies by state: to any phase denser than that critical volume, whatever its label. Z of such a phase labelled
   vapour is P v / (R T) of the reported volume. No phase that a stream reports as vapour was found to change (its label,
   D91, already follows the density).

**Why not a fade in Tr.** The coordinator asked for a form continuous at Tr 0.90, equal to the EOS where phases merge or
the label changes, with density never rising with T nor falling with P. A constant offset jumps by up to 5.3 % at the
label change. An offset fading to zero at Tr 1 makes density rise with T (kerosene, PR, 500 bar): where COSTALD's volume at
Tr 0.90 exceeds the EOS's at Tr 1, no form that ends at Tr 1 can work. The stretch on liquids only leaves up to 5.4 %
between the phases at a critical point. The stretch by state meets all three (tests `density_is_monotonic_and_continuous`,
`merging_phases_meet`). It would run backwards if COSTALD's volume at Tr 0.90 were not below the critical volume: not
reached by any cut of Tb 300 to 1150 K and Watson K 9.5 to 13.5 (PR, SRK, to 1000 bar) nor by the test fluids; a given
density far too low for its critical constants reaches it and falls back to the EOS volume with a warning.

**Against measured densities** (average / maximum error, %, except crudes)
| Data | Points | EOS before | Pedersen c0 | Pedersen c(T) | D164 |
|---|---|---|---|---|---|
| 168 oils, NOAA ADIOS, 5 to 50 C, RMS kg/m3 | 55 | 132 | 6.6 | 7.4 | 2.2 (ASTM D1250: 2.1) |
| the same at 0 C, RMS kg/m3 | 164 | 132 | 11.9 | 7.6 | 1.9 (ASTM D1250: 2.1) |
| 3 Jet A, JP-8, S-8 to 40 MPa, NISTIR 6659 | 623 | 1.4 to 7.4 / 10.9 | 2.2 to 2.3 / 5.5 | 0.3 to 1.0 / 3.6 | 0.5 to 0.6 / 1.6 |
| 2 bitumens to 10 MPa, Saryazdi 2012 | 73 | 17 to 18 / 20 | 3.2 to 3.5 / 6.9 | 0.3 / 0.7 | 0.5 / 1.3 |
| 12 pure C6 to C12 from Tb and SG, reference EOS | 360 | 4.4 / 14.6 | 2.1 / 8.1 | 1.9 / 11.7 | 0.5 / 4.0 |
| live oil, [PCS24] Table 3.13, PR | 8 | 0.9 / 1.1 | 0.5 / 0.7 | 1.3 / 1.5 | 0.8 / 1.4 |
| the same, SRK | 8 | 5.1 / 5.5 | 0.7 / 1.2 | 0.7 / 1.1 | 0.8 / 1.4 |
| gas condensate, [PCS24] Table 3.9, PR | 13 | 5.1 | 0.6 | 0.5 | 3.1 / 4.2 |
| the same, SRK | 13 | 2.1 | 1.2 | 1.0 | 0.8 / 1.5 |
| hot naphtha, API TDB 1966 p. 6-42 | 2 | 2.5 / 2.8 | 2.3 / 3.8 | 4.4 / 6.9 | 1.6 / 2.7 |

**The rival's strong side, said plainly.** The Pedersen volume shift is better on the Table 3.13 live oil (by at most 0.3 points of the average), on the Table 3.9
condensate with PR (0.5 against 3.1 %), on the bitumens and on one Jet A. COSTALD is taken because it returns the given SG,
is better on most of the independent data, crudes above all (the shift's cuts do not add their volumes: -5 to -7 kg/m3
even near 15 C), and leaves H, S and G alone; the shift moves H and G by -c P. The shift stays an option (D156 Q-G3).

**Weak spots.**
- Above omega about 1.1 the pressure effect is 55 to 79 % of the measured one (bitumens), a density up to 1.5 % low at
  10 MPa. A warning says so when a pseudo-component has omega above 1.
- The hot naphtha at Tr 0.92 is at -2.7 %; the plain blend D9 uses gave -1.9 %.
- **A step when a pseudo-component goes to nothing** (known limit; made smaller by D167). A liquid without pseudo-components
  keeps the default method, so any amount of one, however small, moves the density by the difference between the
  methods. Main before D164 stepped there too, to the raw EOS volume. Largest step for 1e-6 of a kerosene cut, 50 to
  1000 bar, %:
  | Mixture | PR, Tr <= 0.89: before / D164 | PR, Tr 0.92 to 1.05 | SRK, Tr <= 0.89 | SRK, Tr 0.92 to 1.05 |
  |---|---|---|---|---|
  | C1 0.1 / nC10 0.9 | -8.2 / +1.4 | -2.0 / +4.0 | -17.5 / +1.3 | -8.4 / +14.8 |
  | C1 0.4 / nC10 0.6 | -10.5 / +6.8 | -3.0 / +7.6 | -19.6 / +6.7 | -8.7 / +19.2 |
  | C1 0.7 / nC10 0.3 | -9.7 / +7.3 | -2.5 / +8.5 | -18.8 / +7.5 | -8.2 / +20.2 |
  | natural gasoline | +5.2 / +1.1 | +3.3 / -5.3 | -11.0 / +1.1 | -7.2 / +9.9 |

  *Since D167* (2026-12-23) the same steps are:
  | Mixture | PR, Tr <= 0.89 | PR, Tr 0.92 to 1.05 | SRK, Tr <= 0.89 | SRK, Tr 0.92 to 1.05 |
  |---|---|---|---|---|
  | C1 0.1 / nC10 0.9 | +1.1 | +2.2 | +1.1 | +2.1 |
  | C1 0.4 / nC10 0.6 | +3.3 | +4.3 | +3.3 | +3.8 |
  | C1 0.7 / nC10 0.3 | +3.2 | +4.1 | +3.2 | +3.9 |
  | natural gasoline | +1.1 | +2.2 | +1.1 | -3.7 |

  D164's step is the smaller below Tr 0.90 and the larger above it. This does not show which method is right there. A
  warning is given when the pseudo-components are less than 10 % of the phase by mass, where the method and not the fluid
  sets the difference: below a tenth, a component 20 % lighter or heavier than the rest moves the density by about 2 %.
  The 10 % is a reporting limit with no source.
- **Components without COSTALD constants.** As first built, one of them sent the whole phase to the EOS volume, so 1e-6 of
  dissolved hydrogen gave Hondo its -16.9 % back (300 K; -9.1 % at 500 K; kerosene -4.6 to +5.4 %). Found by the coordinator
  in review and cured before the merge:
  - hydrogen, helium, methanol and ethanol take V* and omega_SRK from Hankinson and Thomson 1979, Table 6 (p. 660, page image
    read twice), hydrogen and helium with the temperature-dependent critical temperature the paper used (p. 658; the
    engine's `QuantumGas`). These constants serve this method only: the database and mixtures without pseudo-components are
    unchanged (D167).
  - any other (propylene glycol, the amines, R134a) adds x_i times its EOS partial molar volume in the phase, its volume
    shift included, to COSTALD of the rest. No constant, and continuous as x_i goes to 0.
  - A trace of any of them now moves the density by less than 0.001 % (1e-6), and 2 % of hydrogen by -0.2 to -0.8 %.
  - Above half of the phase (mole) in such components the EOS volume stands, with a warning. The limit is a choice with no
    source (accepted by the coordinator, 2026-12-22). Known limit, the step there, largest over 300 K 10 bar, 500 K 50 bar and
    600 K 150 bar with propylene glycol, monoethanolamine or R134a: Hondo 15 % (PR, PR78), 22 % (SRK); kerosene 11 % (PR,
    PR78), 12 % (SRK). (An earlier version of this record gave PR with glycol only.) A single liquid half glycol and half crude
    is not a state a flash gives, so it is not expected in use. Above a quarter a warning tells the reader of the limit and the
    size of the step before it is reached (coordinator's ruling).
  - The T, P, step and critical-point tests pass with 0.02 and 0.15 hydrogen, 0.01 helium, 0.05 methanol, 0.02 propylene
    glycol, 0.02 monoethanolamine and 0.10 R134a. No measured density of such mixtures was used.

**Critical constants for density only.** COSTALD, its pressure term and its vapour pressure read Tc, Pc and omega. For every
pseudo-component with a boiling point and an SG they now come from those two (Kesler-Lee, with the Lee-Kesler omega), so the density
of a cut depends on no equation of state and no characterisation set (coordinator's ruling, 2026-12-22). The EOS keeps its own set, and all
phase-equilibrium and energy results are unchanged. A user who gives Tc, Pc and omega for a hypothetical changes the EOS, not the
density. Without a boiling point or SG that gives constants, the density uses the EOS's, with a note.

What showed the need: Pedersen's omega is back-solved from m and belongs to its EOS. Unlumped to C80 it turns: PR 0.33 (C7), 1.29
(C40), 0.00 (C80); SRK 0.47, 1.34, 0.70, where the omega from Tb and SG rises from 0.31 to 1.77. The given density still came back, since V*
absorbs it, but the effect of T and P did not follow: a single C80 cut was up to 14 % off (450 K, 500 bar), the whole liquid at 280 to 450 K and up
to 500 bar at most 0.3 % (PR) and 2.0 % (SRK, mostly from the light cuts).

Three sets were compared: (a) own Tc and Pc, omega from Tb and SG; (b) Kesler-Lee; (d) Twu 1984 with the Lee-Kesler 1975 omega at every
Tbr. RMS error in %, nine sets, live oils and condensate averaged over PR, PR78 and SRK; for the first seven the EOS set is Kesler-Lee, so (a) = (b):
| Set | Points | (a) | (b) | (d) |
|---|---|---|---|---|
| ADIOS 5 to 50 C / 0 C | 55 / 164 | 0.26 / 0.21 | 0.26 / 0.21 | 0.25 / 0.22 |
| 53 Canadian crudes, 0 C (also in ADIOS) | 53 | 0.21 | 0.21 | 0.22 |
| five NIST fuels | 623 | 0.65 | 0.65 | 0.42 |
| two bitumens (Tb assumed 850 K) | 73 | 0.62 | 0.62 | 0.40 |
| naphtha | 2 | 1.96 | 1.96 | 0.91 |
| 12 pure hydrocarbons | 360 | 0.82 | 0.82 | 0.73 |
| live oils ([PCS24] Tables 3.13, 3.26, 9.19) | 10 | 0.75 | 0.88 | 1.83 |
| condensate (Table 3.9) | 13 | 2.44 | 2.45 | 2.52 |
| average | | 0.880 | 0.895 | 0.834 |

The rule, fixed by the coordinator before the run: of (b) and (d) the lower average, unless worse than (a) by more than 0.3 % on a set. (d) has the
lower average and is better on fuels, bitumens and naphtha, but is 1.08 % worse on the live oils (all three 1.2 to 2.5 % too dense); its lead
rests on two naphtha points (without them 0.76 against 0.82); and Twu's omega turns down above Tb 1063 to 1102 K. (b) was adopted: within
0.3 of (a) on every set, the closest the SRK live oils (+0.29). Its weak corner: on the Table 3.13 oil alone with SRK it is 0.41 worse than (a)
(0.45 to 0.86). Also rejected: the Lee-Kesler omega on Pedersen's own Tc and Pc (live oil -15 % with SRK).

The stretch joins a COSTALD volume that no longer uses the EOS constants, so the check that it lies below the EOS critical volume at Tr_m 0.90
was repeated: EOS constants by Kesler-Lee, Twu and Riazi-Daubert on PR, PR78 and SRK, Tb 300 to 1150 K, Kw 9.5 to 13.5, 12,879
states, and every single Pedersen cut to C80 of Table 5.4 and of the V067 oil. It fails at one corner only, accepted: Riazi-Daubert's constants on PR
and PR78 at Tb 1150 K and SG 1.34 (12 states), where the EOS volume stands with the warning. Kesler-Lee is stated for M 70 to 700; the warning
for heavy cuts names those above it, for which the T and P effects are extrapolated.

**Hondo's two liquids change names.** At 300 K the (false, D165) two liquids of the Hondo assay were ranked by the EOS density: the
heavy one (M 574) at 757 kg/m3 was `liquid1`, the lighter. It is now 1005 and `liquid2`; the one of M 224 is 881 and `liquid1`.

**The crude-oil test's rules**, fixed before it ran: fresh samples; the engine gets the distillation and the density at 15 C;
0 % at 20 C and 100 % at 1500 F; ten cuts. The proposal was to stand unless Pedersen c(T) had an RMS error more than 10 %
lower on the 15 to 50 C points (2.17 against 7.35). Excluded for faults of the data: 42 records without a usable distillation
curve, 7 whose density does not fall with temperature (AD01119, AD01978, AD02189, AD02266, AD02294, AD02364, AD02367), 4
without a value at 15 C (AD01429, AD01430, AD02014, AD02026), 2 duplicates (AD02121, AD02212), and 8 points with an impossible
expansion. After the first run the "Generic" records were also removed (composites, not samples): RMS 2.26 to 2.22. The
coordinator's independent calculation (one pseudo-component per crude, other Tc and omega) gives 2.0.

**Data committed:** 100 points of NISTIR 6659 (a US government report) and the 53 Canadian records (Open Government Licence -
Canada). NOAA's other records and the Calgary thesis: the aggregates above only.

**Cases.** V074 (5 files): the given SG to 1e-6 (measured 1e-15) on PR, PR78, SRK; jet fuels, reservoir fluids, naphtha and
Canadian crudes with locks at 1.5 times the first measured error, which claim no accuracy.

**Moved outputs** (pattern approved by the coordinator, 2026-12-22; measured on main 2897383): 20 values of the three V068
transport cases, nothing else. 19 are LBC over Pedersen CS viscosity ratios; two of them and one new ratio are states that D162 made
computable. One is a blocking count, changed from 1 to 2: warnings of Chung's liquid conductivity on Hondo. At 300 K the lighter
liquid has its right density (881, not 787 kg/m3), which puts its reduced density at 2.705, above the 2.5 of Chung et al. 1988, p. 673; the
low density hid it.
Ruling on the step at a trace: merged with it, because crudes gain far more than trace mixtures near the critical region lose,
and D167 follows before M5 closes.

## D166. Petroleum liquid viscosity cut by cut, from boiling point and specific gravity (Twu 1985, Chevron blending index): the default from API 20 up; case V076 (2026-12-22; built by [Opus]; rulings by the M5 coordinator under the owner's delegation)

D162's forms see essentially the molar mass of the phase, which cannot tell an asphaltic oil from a paraffinic one. Sources, page images only: [T85] Twu, Ind. Eng.
Chem. Process Des. Dev. 24 (1985) 1287-1293; [R05] Riazi 2005 pp. 335-338 and 157; [PCS24] Eq. 5.7.

**The method.**
- Each pseudo-component: kinematic viscosity at 100 and 210 F by [T85] Eqs. 3 to 8 and 12 to 16, at T by Eqs. 17 to 22 (Wright's form of the ASTM chart).
- Defined compounds: [R05] Eq. 8.17 with Table 8.2 inside its temperatures, else [T85] Eq. 9; propane and the butanes keep the table's last value above it.
  n-Dodecane's row is misprinted (A) and not used, nor 2-methylpentane's (B).
- Blend: Chevron index by volume, [R05] Eq. 8.20. To mPa s with SG by ideal volume and [PCS24] Eq. 5.7.
- Dissolved gas (methane, ethane, nitrogen, carbon dioxide, hydrogen sulfide and the like): [R05] Eq. 8.23, first line, with the content of Eq. 8.24. The line is
  printed for 100 F, with a second line to other temperatures; it is used here at T itself, on the gas-free viscosity at T (this module's arrangement). Its value
  then rises with the gas-free viscosity at any content, so it falls with T, and it falls with gas above 0.0385 mPa s: both follow from the equation. Pressure:
  Kouzel, [R05] Eq. 8.22, from 1 atm.
- Dissolved water, methanol and other components with no SG in hand: left out at any content, with a warning that gives their share. No measured crude with dissolved water
  is in hand; the sign expected is a small fall, and the 2004 form's ratio gave a median of 0.81 for 10 mol %, which is not evidence.
- No hand-over by T0. Corresponding states come in by composition alone, averaged in ln viscosity: from 70 to 90 mol % dissolved components, and from 50 down to 30 % by
  mass of petroleum pseudo-components (the builder's choice, so that the class limit of D162 is no step).
- Viscosities are carried as logarithms. The first run of the prototype gave non-finite values, because trace cuts far beyond the range pass 1e200 cSt by the
  printed equations; no finite value moved by more than 6e-11, and no score had been seen.

**Rulings.** The adoption rule was fixed before the scores: a lower RMS factor than the present default in a class, at least 95 % of resamplings, and the
consistency tests.
- **Default** (`pedersenCs`) for petroleum phases of API 20 and above. The class passes; its ordinary sub-class alone reached 94.6 %. By name:
  `pedersenCsTwu1985`, for any petroleum phase. Below API 20 the refusal of D162 stays: within a factor of 2 on 25 % of 16 crudes, 4 times too low on average.
- Propane and butanes are liquids, not gas: 0.2 to 3.4 % for 2 to 10 mol % at 311 K. Holding the table's last value above its range makes no fluid rise with T.
- **Second ruling (coordinator, 2026-12-23)**: no hand-over by T0, and one by gas content for very gas-rich liquids. It replaced the form first approved.

**Rejected forms.**
- The hand-over by T0, 65 to 75 K, as D162, first approved here: corresponding states often read higher there, so gas-free crudes became more viscous on heating between about
  400 and 512 K: 143 of the crudes run, up to 18 % in 8 K. An earlier test of continuity had missed it. The 2004 form by name, and D162's default, do the same on 44 (8.5 %).
- For live oils, the lower of this and the 2004 form from 4 to 8 mol % gas: rose with methane on 172 of 1180 states, by up to 70 %.
- This on the gas-free oil times the 2004 form's ratio live / gas-free: 2.2 times too low on the Gulf of Mexico oil, and rising with T.
- Eq. 8.23's second line as a ratio: rose with T near 70 mol % gas below 300 K. Chew and Connally's form (Whitson and Brule Eq. 3.127): 1.31 on the six live oils.
- A linear average in the gas hand-over: with carbon dioxide it rose on 76 of 264 fluids, by up to 21 %, against 54 and 13 % for the average in ln viscosity.

**Scores** (RMS factor by crude, bias in brackets; ADIOS as D162, 30 C and above; not blind for [T85], since the coordinator had run it in an exploratory form).

| class | crudes | as first approved | 2004 form | 2024 form | corresponding states | beats the 2004 form in |
|---|---|---|---|---|---|---|
| API 20 and above | 138 | **1.99** (0.85) | 2.26 (0.87) | 2.60 (1.36) | 2.53 (1.26) | 100 % |
| ordinary | 52 | 2.87 (0.69) | 2.98 (0.70) | 2.94 (0.96) | 2.94 (0.82) | 94.6 % |
| broad | 80 | 1.35 (0.97) | 1.58 (0.92) | 1.85 (1.50) | 1.89 (1.47) | 100 % |
| extrapolated | 6 | 1.36 (0.81) | 4.28 (2.78) | 11.2 (8.0) | 8.1 (7.1) | 99.9 % |
| below API 20 | 16 | 4.84 (0.26) | 11.1 (0.12) | 5.6 (0.29) | 4.1 (1.12) | 100 % |

The final form on the same states: **1.98** (0.85) for the class, 2.84 / 1.35 / 1.36 for its three sub-classes; better than the form first approved in 95.6 % of
resamplings and than the 2004 form in 100 %. With the states of T0 above 75 K too: 1.95 against 1.97 and 2.22 (146 crudes).

**Live oils** (RMS factor; six of API 24 to 35, sources in V076 and V073).

| oil | this | 2004 form | corresponding states |
|---|---|---|---|
| Whitson and Brule, Well 4 | 1.14 | 1.17 | 1.15 |
| [PCS24] Table 10.5 | 1.23 | 1.26 | 1.29 |
| [PCS24] Table 14.8, reservoir 1 | 1.12 | 1.04 | 1.04 |
| [PCS24] Table 10.14, Gulf of Mexico | 1.09 | 1.13 | 1.13 |
| [L04] oil 3 | 1.39 | 1.33 | 2.29 |
| [PCS24] Table 10.6 | 1.13 | 1.78 | 1.08 |
| **the six** | **1.20** | 1.34 | 1.44 |

Two condensate-type fluids ([PCS24] Table 10.12, C7 to C11 properties assumed): 1.77 and 1.73, corresponding states 1.95 and 1.87. Lindeloff's oils below API 20 stay outside the default.

**Light liquids, hot and under pressure.** Jet A 3638 and 4658 and JP-8 3773 (NISTIR 6659 Tables 25 to 27, 263 to 373 K, near 1 atm): 1.06, 1.02, 1.10; corresponding states 1.24, 1.17,
1.23. That report has no viscosity under pressure and none for S-8. RP-1 to 68 MPa (NISTIR 6646 Table 12; its boiling range is not given, so 485 K was assumed): 1.07 against 1.48,
and the rise with pressure at 400 K is 1.72 times, measured 1.89, corresponding states 2.95.

Blind sets, this against the 2004 form: ADIOS 15 to 30 C without ASTM D2887 curves 3.40 / 4.53 (253 crudes); Canadian subset 1.74 / 2.88 (8); Riazi's crudes the default answers
1.86 / 1.84 (5); [R93] Table I 1.26 / 1.23 (34) and oils 36 to 38 1.17 / 1.22 (3). So the gain is clear on ADIOS and there is no real difference on Riazi and
Ronningsen. Without the crudes named in [T85]'s fit 2.30 / 3.02 (149). The coordinator recomputed the main score with separate code: 2.00 against 2.26.

**Other evidence.**
- Blending rule, on measured cuts, not on crudes: residues rebuilt from their own cuts, Brent ([R05] Table 4.3) and Oman and Lapa (TotalEnergies' public assay sheets,
  read once, values not kept), 12 comparisons: Chevron within 1.03 RMS, Walther by mass 1.02, by volume 1.11, ln v 1.72. On ADIOS, beside the candidate and
  not used to choose: 2.28, 2.23, 2.62.
- Pure liquids at 100 F, Eq. 9 against Table 8.2: n-alkanes and alkylbenzenes 2.4 % on average (limit 6.8 %, the paper's own). A stated weakness: benzene -23 %,
  cyclohexane -49 %, methylcyclohexane -27 %, methylcyclopentane -14 %; as defined compounds these take their measured viscosity.
- The last cut split in two changes the result by at most 1.3 %; 10, 20 or 40 cuts give the same score. No loss with up to 25 % of the volume above 1800 R.
- Kouzel's slope: 0.0015 to 0.0062 per atm against 0.0016 to 0.0045 measured on Lindeloff's oils; up to 1.5 times too steep on the heaviest (warned).
- Live oils: Lindeloff's oils 5 to 7 are 3 to 26 times too high even at their lowest pressure, so the heavy cuts are the main cause, not the gas relation.

**No rise on heating.** Swept on 264 fluids (crudes of API 20 and above, the live oils, the jet fuels): 280 to 520 K, 1 to 500 bar, 0 to 99 mol % of methane, carbon dioxide or
nitrogen; tolerance 0.1 %, each grid also at half steps.
- The cuts, to 70 mol % dissolved: none rises with T or gas, none falls with P, on 6.4 million states, with those that no liquid can reach.
- The hand-over, 70 to 90 mol %, on the states that the engine's flash finds to be one liquid: no fall with P. With T, 2 fluids for methane and 2 for nitrogen rise by up to
  0.6 % per 8 K at 520 K and 200 bar, where corresponding states alone, near-critical, does the same. With methane none rises.
- **Not met: carbon dioxide.** Between 70 and 85 mol % it raises the viscosity of 70 fluids, 3 % in the median, 1.7 times at worst (API 61, 280 K, 500 bar), because corresponding states
  read about twice the cuts there. Corresponding states are not
  too high for pure carbon dioxide: against the NIST WebBook at 280 to 330 K and 100 to 500 bar (25 states) they are 7 % high on average, -2 to +23 %, and 2 % low at the worst
  state. The cause is the gas relation, which lets a light oil rich in it fall below the viscosity of liquid carbon dioxide itself. Accepted as a limit (coordinator). An end at 95 or 100 mol % changes little (51 and 54 fluids against 54 on the first grid). Warned.
- The end of the hand-over: 80 mol % also rises with methane, 90 to 100 do not; the two condensate-type fluids change by 0.004 at most in the RMS factor.

A step stays at API 20: from a value to a refusal where T0 is below 61.37 K, to corresponding states above. API 20 to 23 scores 1.39 (10 crudes), 17 to 20 scores 4.06 (7).

**Hondo** at 300 K is one liquid since D165, of API below 20: refused by default (its false lighter liquid, which had a value, is gone).

**Messages (coordinator, 2026-12-23).** Inside its class the accuracy of the method is information (`Transported::info`, level info in the API), not a warning. Warned: a class without
good accuracy, Watson K below 11.2, outside 303.15 to 437.15 K (the measured oils), more than 25 % of the volume above 1000 K, more than 70 mol % dissolved, and the pressure limits. The
class is judged on the phase without its dissolved components, as the crudes were. The fade from 50 to 30 % petroleum by mass is accepted as a choice without a source.

**Result.** Measured on main 6174c66: 17 outputs move, none disappears, no blocking failure in 543 cases; hash 2ff17a6f395c2730. All are in V068 transport, Table 5.4 PR and SRK: fifteen LBC over
Pedersen ratios and two counts of warned liquids, 1 to 3 and 1 to 4. In states 2, 3 and 7 the same liquid, with the same viscosity to the bit, was liquid2 before D163 and D170, which
the case does not read. A dense petroleum fluid above its critical temperature is a gas since D170 and takes the gas viscosity method, not this one.
D165's constants change no value of this method, which uses boiling point and gravity only. The scores of the other methods above are with the constants before it; with them, on
138 crudes: this 1.97, the 2004 form 2.27, corresponding states 3.00 (2.53 before).

**How many crudes were run.** Of the 165 with a measurement at 30 C or above, 162 were run before D165 and 161 after it. The 161 are 145 of API 20 or above (138 with a state below T0 75 K, the
scored set, and 7 only above it) and 16 below API 20. Not run: Hoops Blend, Medanito and Cruz del Sur, whose curves the assay step refuses, and since the last rebase Escalante, a failure of the
density code (`invalid COSTALD Tait B + P`, D173). Escalante left the 138 and Badak joined them, by a changed T0; on the 137 in both sets the scores are the same, 1.97 and 2.27.


## D168. Beside a critical point a saturation solution counts only if its two phases can be told apart (2026-12-23; built by [Opus]; ruled by the M5 coordinator)

**Fault.** The P-VF and T-VF flashes stopped at a residual of 1e-10. Beside a critical point the residual falls as the cube of
ln K, so with |ln K| of 1e-4 to 1e-3 it passes whether or not there is a second phase. Nitrogen with 10 % of a heavy component
(Tc 900 K, Pc 0.7 MPa, omega 1.2; SRK, k_ij 0; critical point 881.7295 K, 29.6525 MPa) at 30 MPa and vapour fraction 1 gave
881.494 K for the feed 1 - 0.9, with nitrogen 0.89999 and 0.90000 in the two phases, and a refusal for 0.1. There is no dew
point there: up the isobar the vapour fraction falls, to the bubble point at 881.502 K. D160 first recorded the refusal as
the error.

**Rule** (THERMO-DESIGN 8.4). The Newton step J^-1 F, the error left in ln K, must also be at most 1 % of the largest |ln K|
(`SaturationOptions::resolved`), and so must the step after it. Else the iteration goes on, and a collapsed solution shrinks
to the trivial one: at a triple root each step is a third of the distance. The first state that passes is returned, so an
ordinary result keeps its bits. The residual tolerance is unchanged.
- The 1 % is a control parameter without a source. On two fluids at 10 to 15 pressures around the critical one the step was at
  most 0.02 of |ln K| at real roots (mostly below 1e-5) and 0.065 to 4 at unresolved ones.
- The second step is needed: by one step alone a false root passed.

**Refusal.** `FlashError::NearCritical`: too close to the critical point to resolve, with its T and P; whether the state exists
is not known. Given where the traced line says that the phases must be about as
alike there: |ln K| estimated from the line at most twice the largest one the solver could not resolve, or the cube root of
the residual tolerance (4.6e-4). If another state is returned, a note says that one beside the critical point may be
missing. Elsewhere the refusal is as before and adds that a collapsed solution was not accepted. If no critical point
was traced, none is named.

**Price.** Next to the critical point a real root is refused too, where |ln K| is below about 1.0e-3 to 1.4e-3. The largest
|P / Pc - 1| refused, on steps of 12 %:

| fluid, line | limit 0.5 % | 1 % | 2 % |
|---|---|---|---|
| N2 / heavy, SRK, dew | 8.3e-4 (25 kPa) | 8.3e-4 (25 kPa) | 7.4e-4 (22 kPa) |
| C1 / C2 / C3, PR, bubble | 9.6e-5 (0.7 kPa) | 9.6e-5 (0.7 kPa) | 8.6e-5 (0.6 kPa) |
| C1 / C2 / C3, PR, dew | 1.2e-4 (0.9 kPa) | 1.1e-4 (0.8 kPa) | 7.7e-5 (0.6 kPa) |
| C1 / C2 / C3, PR, vapour fraction 0.5 | 7.7e-5 (0.6 kPa) | 7.7e-5 (0.6 kPa) | 7.7e-5 (0.6 kPa) |

The design gave 3e-4 (9 kPa) for the first fluid, from a coarse grid; the coordinator approved the corrected figure.

**Rejected.**
- The coordinator's square root of the distance for the smallest ln K: at the end of a line of a fixed feed |ln K| is
  proportional to |P / Pc - 1| (0.0016 at 1e-3, 0.016 at 1e-2).
- The coordinator's check by a PT flash just inside the boundary: real roots fail it. At 1 % below the critical pressure
  the flash 0.05 K inside the dew point gives a vapour fraction of 0.62.

**Until D163** the bubble point at 881.502 K is refused: beside this critical point the liquid has the larger Z, so the PT flash
calls it the vapour and the vapour fraction does not fit. With the order by v / b it is found; its test comes with D163.

**Not affected.** The envelope tracer: its corrector is its own (`envelope.rs`), and takes only the Wilson start from this
module. Pure compounds: their own route (tested at 0.999 and 0.9999 of Pc).

**The PT flash's one-phase strip** inside a boundary is its resolution limit, not changed: tm there is about -5e-10 or
smaller. For the fluid above it is 0.02 K wide at 0.02 K from the critical temperature, 0.010 K at 0.19 K, 0.0003 K at 2.2 K.

**Existing results.** No output of the validation cases moves: 28,549 of main 2897383, also with the limit at 0.5 % and 2 %. No
reported saturation point there has a sum of (ln K)^2 within a factor of 1e4 of the triviality limit of 1e-8. Before this
rule 70 collapsed candidates passed Newton in the cases, all dropped afterwards by the stability test.

**Tests.** `crates/flash/tests/near_critical.rs`. D160's test of a physical beside an unphysical root used a collapsed solution;
it now uses a real pair.

**Check.** The full `tools/check-local.sh` passes on main 2897383 (hash cb322dfb2bb9830e unchanged, native and wasm32). After
the rebase onto 84e585b (D164, only documents shared), by the coordinator's merge rule: fmt, clippy, 558 debug tests, native
determinism (e96c5869220ef43b unchanged), `fs-validate --check` (468 cases, 13570 checks, 0 blocking failures) and the dump of every
output (28590 lines) identical to main's; wasm32 not repeated.

## D169. A compound listed with an amount of zero changes nothing; traces of compounds without COSTALD constants (2026-12-23; built by [Opus]; ruled by the M5 coordinator)

**Fault.** A compound that is only listed, at x = 0, changed results of streams without it, or stopped them. Found by the D164 session in the
liquid density; the rest by comparing whole `solve` results with and without such a compound.
- **Liquid density.** One listed compound without COSTALD constants (hydrogen, helium, methanol, ethanol, a glycol, an amine, R134a) sent every
  liquid to the EOS volume: -14 to +6 % (PR), -23 to -6 % (SRK) at 300 K, 100 bar; liquid water at 300 K, 5 bar 1006 to 846 kg/m3.
  Volume flow, viscosity by LBC, liquid conductivity by Chung and surface tension followed. The same for Rackett.
- **Energy and volume flashes.** A PH, PS, TV or UV flash that met two phases failed ("invalid warm-start K-values"): the K-value of the
  absent compound is 0 / 0. A valve with a two-phase outlet did not solve.
- **LBC viscosity** was refused for a listed compound without a critical volume (sulfolane).
- **Saturation points** moved by up to 1e-10 relative: the absent compound's K-value counted in the convergence test and the step limits.
- **Phase envelopes** could stop: the absent compound's ln K was extrapolated from point to point without bound (methane + n-decane with
  hydrogen at 0 stopped at 304 K instead of closing).

**Ruling.** Such a compound must leave every result bit-identical to the feed without it.

**Built.** Density: the components present only (`density::present`). Saturation Newton and envelope tracer: the row of an absent component is
the identity, its ln K is not an unknown (0 in `EnvelopePoint::ln_k`). Warm-start K-values: 1 for an absent component, not used. LBC: no critical
volume needed at x = 0. No method, constant or tolerance changed.

**Tests.** `crates/api/tests/zero_amounts.rs`: 12 compounds at 0 in five feeds at three states, PR and SRK, rigorous and free-water, a stream and a
valve, every transport method selection of V068, and `petroleumProperties`: no number or status differs (9540 differed before).
`crates/flash/tests/zero_amounts.rs`: PT, PH, PS, TV, UV, saturation, envelope, critical points, water dew point and hydrate point, 7 compounds
first and last in the list. One wording stays different on purpose: the water dew point says whether water is a listed compound.

**Part 2: compounds without COSTALD constants** (built on D167; rulings by the coordinator).

**Fault.** Any amount of one, down to a trace, sent the whole phase to the EOS volume: 5 to 25 % off for aqueous methanol, ethanol, glycol and amines.

**Built.** Every compound of the database now has constants; no phase of database compounds falls back to the EOS volume, and nothing steps with composition (1e-6 of any of
them moves the density by less than 0.001 %).
- Hydrogen, helium, methanol and ethanol: V* and omega_SRK of Hankinson and Thomson 1979, Table 6 (p. 660), hydrogen and helium with the paper's temperature-dependent
  critical temperature. D164 had them for phases with pseudo-components only.
- Monoethanolamine, methyl diethanolamine, propylene glycol, R134a: V* solved from one density of the pure liquid at 298.15 K (`ONE_DENSITY`, each cited; three measured, R134a's
  from its reference equation), with the compound's true acentric factor. Nothing is fitted.
- A user's component that is no liquid at 60 F keeps D164's rule in phases with other pseudo-components. One near its critical temperature there (boiling point 170 K, SG 0.35)
  stopped the calculation ("invalid COSTALD Tait B + P"); cured, and since D173 it has a volume.

**Choice.** First built with EOS partial molar volumes for the last four, up to half of the phase (D164's cure). Against it, over the seven measured mixtures and three pure liquids that hold them:

| RMS error %, mixtures weighted equally, PR and SRK averaged | partial volumes | one density |
|---|---|---|
| seven mixtures | 5.2 | 2.4 |
| pure monoethanolamine / methyl diethanolamine / propylene glycol | 5.7 / 11.9 / 7.9 | 1.1 / 0.3 / 0.4 |
| largest step at half of the phase | 15 % | none |

Worse in one place: monoethanolamine + water with PR, 0.4 to 1.8 % before, now 4.0 to 5.3 % too light: the mixture contracts, and no COSTALD mixing rule shows that. SRK there improves (4.9 to 11.8, now
the same 4.0 to 5.3 %).

**Out of sample.** 140 densities of monoethanolamine of Scholz and Span 2021 (293 to 423 K, to 90 MPa): mean -1.7 %, worst -3.5 %; the PR volume used before +3.7 and +5.4 %.

**Measured** (NIST ThermoML, 2966 points of the ten mixtures of V075; RMS error %, by mole fraction of the alcohol, amine or glycol to 0.25 / 0.5 / above; now the same with PR and SRK where no EOS volume enters):

| | PR, main | SRK, main | now |
|---|---|---|---|
| methanol + water | 16.5 / 17.3 / 16.2 | 25.6 / 26.4 / 25.6 | 2.3 / 4.2 / 2.8 |
| ethanol + water | 15.5 / 12.7 / 9.1 | 24.7 / 22.2 / 19.1 | 2.7 / 4.6 / 2.1 |
| monoethanolamine + water | 10.5 / 6.0 / 1.8 | 20.4 / 16.3 / 11.8 | 4.0 / 5.3 / 4.6 |
| methyl diethanolamine + water | 15.0 / 12.3 / 9.1 | 24.2 / 21.8 / 18.8 | 1.9 / 3.2 / 2.3 |
| propylene glycol + water, to 0.25 | 11.2 | 20.6 | 2.5 |
| ethanol + n-heptane | 1.4 / 2.7 / 4.9 | 12.0 / 13.1 / 15.1 | 1.9 / 3.7 / 3.9 |
| ethanol + toluene | 0.8 / 2.3 / 4.9 | 11.3 / 12.8 / 15.2 | 1.6 / 2.5 / 2.4 |
| ethanol + methylcyclohexane | 3.5 / 1.2 / 3.2 | 7.9 / 10.1 / 13.5 | 1.9 / 3.7 / 3.6 |
| ethanol + n-decane | 8.0 / 8.4 / 7.9 | 18.0 / 18.4 / 18.0 | 2.4 / 5.8 / 6.8 |
| pure ethanol / methanol | 7.7 / 17.0 | 17.7 / 26.1 | 2.9 / 5 |
| pure hydrogen / helium (reference equations) | 21.0 / 22.0 | 8.9 / 10.4 | 2 / 3 |

Worse than main, with PR: monoethanolamine + water above 0.5, and ethanol + hydrocarbons in part (at most 1.2 to 3.7 %), where the EOS volume's errors cancel.

**Ethanol from its own density** (298.15 K; V* 0.1806 L/mol, Table 6 0.1752; tested, not built). Better with hydrocarbons, RMS above 0.5 ethanol 3.6 to 2.1, 3.9 to 2.3, 2.4 to 1.2, 6.8 to 5.1 %; worse with
water, 2.7 to 3.3, 4.6 to 6.3, 2.1 to 4.3 %, and for pure ethanol to 1000 bar, 2.7 to 3.6 %. The choice of omega (true or Table 6) makes no difference. Methanol the same. Table 6 stays.

**HYSYS** (R19, V15, the coordinator, 66 of the points) uses COSTALD for all of them, with constants of its own for methanol (omega 0.115, V* 0.110 L/mol), ethanol, amines and glycol. Against the measured densities it is 0.0 to -2.6 % off for
methanol + water, -1.0 to +2.2 % for ethanol + hydrocarbons, +2 to +15 % for hydrogen and helium. Its PR splits the aqueous ethanol, amine and glycol liquids in two, so
they cannot be compared. Its constants are not used.

**Moved outputs.** 74 values of V077 "Lee et al. 1966" (D171), 37 each with PR and SRK; approved by the coordinator. Gases 2 and 3 of that paper hold 0.03 % helium, which sent the whole gas to the
EOS volume; gas 2 alone has points in the case (gas 3 has none denser than the EOS critical volume). Mean viscosity error 2.54 to 1.92 % (PR), 2.16 to 2.18 % (SRK). Conductivity, without a measured
value, changes by up to -12.9 % (PR) and +1.1 % (SRK), and the two equations of state come closer: 0.128 against 0.107 W/(m K) at the farthest point, now 0.112 against 0.108. No other
value moves.

**Tests.** `crates/flash/tests/density_without_constants.rs` (traces, T, P, critical points), `amine_density.rs`; V075: 60 cited points of ten mixtures and 12 of hydrogen and helium,
regression locks.

## D167. The density of dense phases: HYSYS's rule up to Tr_m 0.95, the EOS volume stretched to it above, by state (2026-12-23; built by [Opus]; rulings by the M5 coordinator)

**Faults of the method before** (D9, D70), on 23 pure compounds and 14 mixtures of defined compounds, Tr_m 0.4 to 1.2, 1 to 1000 bar:
1. Density rises with T inside the blend with the EOS volume (Tr_m 0.90 to 0.95), PR: 2 to 6 % at 200 bar, 5 to 11 % at 1000 bar for
   light fluids; hardly with SRK, not from n-decane up.
2. The pressure correction vanishes where no bubble point is found: jumps of 1.7 % at 200 bar, 8 to 11 % at 1000 bar.
3. It stops below Tr 0.40: a step of 4 to 8 % at 1000 bar.
4. A liquid at its bubble point gets none: methane + n-decane there is 5.7 % too light on average, 12.2 % at worst (PR).
5. Liquid and vapour volumes do not meet at a mixture critical point below Tr_m 0.95 (CO2 + methane, CO2 + n-decane).

**Evidence.** 7886 measured points of 30 mixtures denser than the EOS critical volume (18 papers in NIST's ThermoML archive and the thesis of
Saryazdi 2012; list in `validation/literature/mixture-density/README.md`), the reference equations of 18 pure fluids, and HYSYS's densities on
573 points (R18, `validation/hysys/2026-12-23-R18/`). CoolProp's multi-fluid model was used first and dropped as a judge: it is not data.

**The path to the ruling** (M5 coordinator; the owner's ruling of 2026-12-23: match both HYSYS and the measured base).
1. First verdict: the smallest change, with V024 unmoved, judged on one system, methane + n-decane. Withdrawn: one system does not decide.
2. A fixed rule: among the forms without faults 1 to 3 and 5 the lowest RMS error over the measured mixtures, systems weighted equally, PR and SRK
   averaged; within 0.10 of the best, the one that leaves HYSYS's V024 unmoved. It chose W95.
3. W95 raised the error of Stegemeier's measured surface tension (V060 c), and is up to 19 % too light on liquids at their bubble point (measured isotherms
   of methane + n-decane extended to it; checked by a second extrapolation, 0.5 kg/m3 apart). The tie-break was dropped and G95 chosen, though it leaves V024
   by 1.1 %. Neither was merged.
4. The coordinator then ran HYSYS on the same points (R18) and identified its rule, form H: main was not HYSYS parity (D70). H is more than the 0.5 % worse
   than G95 that the ruling allowed, all of it above Tr_m 0.95. **HS, H up to 0.95 and G95's stretch above, is the default.**

| RMS %, systems weighted equally | mixtures, PR | mixtures, SRK | average | to Tr 0.90, PR | 18 pure fluids, PR / SRK |
|---|---|---|---|---|---|
| before D167 | 3.74 | 4.20 | 3.97 | 1.94 | 3.60 / 4.50 |
| W95: sum of Wilson's vapour pressures, stretch from 0.95 | 2.54 | 2.65 | 2.59 | 2.08 | 1.60 / 2.35 |
| G95: vapour pressure of the mixture by [T82], stretch from 0.95 | 2.53 | 2.56 | 2.55 | 2.16 | 1.60 / 2.35 |
| S95: saturation pressure of the EOS, stretch from 0.95 | 2.46 | 2.77 | 2.61 | 1.97 | density rises with T by up to 8 % |
| H: HYSYS | 3.49 | 3.79 | 3.64 | 1.88 | 3.22 / 3.98 |
| **HS** | **2.30** | **2.46** | **2.38** | 1.88 | 1.60 / 2.34 |

**HYSYS's rule, H.** COSTALD's saturated volume with the [HT79] mixing rules; Chueh-Prausnitz 1969 (n = 9) with V* and omega_SRK, without its lower limit of
Tr 0.40; Ps = sum of x_i min(Psat_i(T), 5 Pc_i), Psat_i by the generalized vapour pressure of [T82] with the component's own constants, above its Tc too;
none for P <= Ps; a blend, linear in Tr_m, from Tr_m 0.95 to the EOS volume at 1.0 and above.
- The formulas are published; the cap of 5 Pc and the range of the blend are identified from HYSYS's results, as V* and omega_SRK were in D70. No value of a HYSYS table is used.
- Checked by two independent codes and the engine: 573 points, largest difference 0.040 %, RMS 0.015 %; V024 471.37 (HYSYS 471.3), V039 0.021 kg/m3. The
  neighbours fit clearly worse: a cap of 4.9 or 5.1 gives 0.034 and 0.049 %, a blend from 0.94 or 0.96 gives 0.14 and 0.18 %.
- At the cap (methane: 244 K) only the slope changes.

**Why not H above 0.95.** At high pressure the EOS volume at Tr_m 1.0 is smaller than COSTALD's at 0.95, so the density must rise with T in between: with PR by up
to 5.2 % at 100 bar, 14 % at 150, 8 % at 300, 12 % at 1000 bar; with SRK by up to 7.7 %. HYSYS's own density of methane at 300 bar rises from 368 to 387 kg/m3 and
is 10.8 % above the reference equation at Tr 1.01, where HS is 1.5 % above it. No form that keeps both ends can avoid it.

**Built.** `fs_thermo::density::dense_volume`, the default (`LiquidDensityMethod::Costald`): a phase denser than the EOS critical volume of its composition,
whatever its label. Up to Tr_m 0.95 H; above, the EOS volume stretched linearly along the isobar from H's at 0.95 to the EOS critical volume, unchanged there. No
constant is fitted. No bubble point is solved for it any more. `liquidDensity: "costaldHysys"` is H at every temperature; its message states the rise.
The method before is dropped: it matched neither.
- Eq. 6 of Chueh and Prausnitz is held below Tr_m 0.34. HYSYS's rule is confirmed down to 0.346; further down the polynomial turns away from
  measured compressibilities (propane at Tr 0.25, 500 bar: effect of pressure 5.4 % too strong, held 1.7 %). Accepted by the coordinator.
- Water's vapour pressure takes its real acentric factor: its omega_SRK (-0.654) is fitted to volumes and gives about 2000 times its vapour pressure at 300 K. What HYSYS does
  with water in a hydrocarbon phase is not known. Accepted by the coordinator.
- Phases of more than half water keep the bubble pressure (D70); components without COSTALD constants: D169;
  phases with pseudo-components keep D164.

**Distance from HYSYS above Tr_m 0.95** (R18, PR): RMS 3.3 % at 0.95 to 1.0, 5.4 % at 1.0 to 1.05, 4.1 % at 1.05 to 1.2, 2.2 % above; largest 8.4 %, methane at 300 bar.

**Limits.**
- Methane + n-decane: above Tr_m 0.95 HYSYS is closer to the measured densities, RMS 1.7 % against 2.4 %, and at the bubble point 3.05 % against 3.43 % (HYSYS's constants;
  with the engine's 3.07 and 3.36 %). Compressed, the method before was a little better over all points (2.05 against 2.41 %, PR).
- CO2: + n-decane 3.6 % too dense at 0.24, 6.3 % at 0.45 CO2; + n-dodecane 9 % at 0.6 to 0.7; + n-hexadecane 6 to 7 %, at most 12 %: COSTALD's mixing rule.
  Close to the critical point of CO2 + n-pentane or methane up to 13 % too light. A stream with 30 to 97 % CO2 gets a warning.
- Methane + n-hexadecane 4.2 % (before 4.9), too light.

**D164's method beside it** (reported, not changed). The step in density at a trace of a pseudo-component, 1e-6 of a kerosene cut in four mixtures to 1000 bar, was up
to 8.5 % (PR) and 20 % (SRK), and is now up to 4.3 and 3.9 %. Its stretch starts at Tr_m 0.90; from 0.95 the hot naphtha (2 points) improves from
1.6 to 0.8 %, the gas condensate (13 points) worsens from 3.1 to 3.4 % (PR) and 0.8 to 1.0 % (SRK), and the step grows to 5.6 %; the other evidence does not
move. Kept at 0.90 (coordinator's ruling).

**Moved outputs.** 1149 of 28590, none blocking; V024 does not move. V039 984 values, by at most 0.00006 %. The others follow from the density, against measured or reference values, on
the points that move:

| Mean error | points | before | after |
|---|---|---|---|
| LBC viscosity to 500 bar, V057: n-hexane, n-heptane, n-decane, toluene | 55 | 15 to 29 % | 5 to 12 % |
| Surface tension of 11 pure fluids, V060 b, every one better | 45 | 10 to 16 % | 1 to 11 % |
| Surface tension of methane + n-decane (Stegemeier), V060 c | 52 | 53 % | 46 % |
| Conductivity, V059, n-hexane, n-heptane | | 10.0, 7.2 % | 4.7, 4.2 % |
| Conductivity, V059, n-decane, toluene | | 7.6, 7.2 % | 14.0, 12.1 % |

- Stegemeier: 0.77, 0.79, 0.87, 0.13 to 0.60, 0.61, 0.69, 0.13 on its four isotherms. Surface tension goes with the fourth power of the density difference, and
  HYSYS's rule leaves the liquid at its bubble point 2 to 3 % too light. G95 gave 0.30, 0.25, 0.29, 0.02: the price of matching HYSYS there.
- Conductivity: with the reference density the method is itself 10.9 to 14.8 % off for n-decane and 10.8 to 11.0 % for toluene; the smaller errors before were two
  errors cancelling.

**Tests.** `crates/flash/tests/dense_density.rs`: falls with T, rises with P, no jump at Tr_m 0.34 and 0.95, one volume at critical points, `costaldHysys` equal to the
default up to 0.95, warnings. Outside the suite, 32 fluids with PR and SRK: joins below 1.2e-8; at every critical point found (12 or so compositions of each of 7 binaries)
the liquid and vapour volumes are the same bits. V075: 573 HYSYS points (blocking, 0.05 %), 69 cited measured points in 12 systems and 17 saturated liquids (regression locks).

## D163. Which phase is the vapour: the loosest packed one, if it is a gas; with D170, a dense fluid above its critical temperature is a gas (2026-12-23; built by [Opus]; rulings by the M5 coordinator under the owner's delegation; amends D91)

**Faults.** Found by D162 on oil 1 of Lindeloff et al. 2004 (SRK, 328.15 K), and by D170's measurement on a lean gas:
- The flash called the phase of larger Z the vapour. At one T and P that is the larger molar volume, so from about 115 bar the
  oil was the "vapour" and `beta` its fraction. The reported labels (D91) corrected the names up to 160 bar.
- The vapour-fraction flashes accept a state only if the PT flash gives the same fraction there, so 0.02 to 0.2 were refused
  as "no stable state". They exist.
- From about 200 bar the gas has a phase identification parameter Pi above 1: reported as a second liquid, vapour fraction 0.
- Alone, a lean gas (88 % methane) was a liquid from 150 bar at 280 K. The default conductivity method then refuses it, and
  the viscosity moved by -16 to +5 % with the name alone (Table 5.4 gases up to +74 %; density not at all).

**Rule**, one for single phases, the phases of a split and the vapour-fraction flashes (THERMO-DESIGN 4.5):
1. The flash orders its phases by v / b, EOS molar volume over covolume, the largest first. Pedersen et al. (2024), p. 194,
   tell a gas from a liquid by V / b; only the order is used, not their constant 1.75.
2. Only that first phase can be the vapour. It is, if it is a gas by D91 (roots, or Pi <= 1), or if it is above its critical
   temperature (their p. 193 criterion). All others are liquids.
3. Above or below is told by expanding the fluid at its temperature to its limit of stability: if the new phase is the looser
   one it boils, a liquid; if the tighter, it condenses, a gas; if there is no limit, a gas. The sign is that of Heidemann
   and Khalil's cubic form, 0 at a critical point (`fs_flash::expansion`).
4. Guard: T must be above the mole-fraction average of the critical temperatures, or above an exact critical temperature
   (`critical_temperature_below`: the nearest one, solved exactly from where the fluid begins to boil on cooling). Without it
   the Table 5.12 gas with SRK is a "gas" at 120 K and 500 bar, because a heavy liquid drops out before it boils.
5. A vapour fraction with no vapour is refused: two liquids, or, below the average, a fluid without a critical point. The text
   says which.

Supercritical carbon dioxide beside water is then the vapour, also at 310 K and 1000 bar: the usual convention above the
critical temperature.

**The test against the exact critical temperature.** 13 fluid and EOS pairs (lean, rich and condensate gases, live and heavy
oils, PR and SRK), 88 states each at 500 bar from 120 to 990 K: no disagreement with Heidemann and Khalil's scan. The exact
temperature of rule 4 equals the scan's to 1e-11, and there is none where the scan finds none. Of several critical points the
nearest below T is taken; the fluids tried have one or none.

**Cost.** Expansion 0.2 to 1 ms (13 components or fewer), 20 to 45 ms (84), for a dense phase only. The exact temperature,
needed only below the average: 3 to 25 ms, and about 0.4 s with 84 components; the full scan took 60 to 280 ms, and with 84
did not end in 45 s. It is asked once per reported phase and per solution of a vapour-fraction flash, so no cache was built.
The envelope tracer does not use it.

**Rejected**, with tables in `D:\flowstead\support\d163-moved-outputs.md`, `d170-critical-temperature.md`, `d163-d170-moved.md`:
- The larger Z: wrong for heavy oils, for nitrogen or hydrogen with a heavy oil, for liquid carbon dioxide with an oil.
- The lower mass density (Pedersen et al. p. 192, "usually"): wrong for carbon dioxide with water (300 K, 200 bar, PR: 913
  against 848 kg/m3).
- The mole-fraction average alone: it calls live oils a gas at reservoir conditions (Table 5.12 and Table 3.6 oils, SRK, 400 K,
  300 bar), and the light liquid of methane / propane / n-hexane / water at 313 K, 300 bar.
- V / b against 1.75: the book's constant "of convenience".
- **HYSYS's rule** (V15, PR, read by the coordinator, `D:\flowstead\support\hysys-R18\`). At 300 bar and more a dense phase is a
  vapour above the EOS pseudo-critical temperature, a_mix / (b_mix R T) = Omega_a / Omega_b (535 of 547 states; not pure
  n-heptane at 300 bar). At 80 to 200 bar the same gas is a liquid when dense, up to 1.3 times that temperature. So
  along one isotherm the name goes gas, liquid, gas, and the transport properties jump with it (carbon dioxide at 305 K:
  0.059 cP at 300 bar, 0.147 at 500). Not followed: a fault there, not measured behaviour. Of 238 one-phase states (lean and rich gas, carbon
  dioxide, carbon dioxide with 5 % nitrogen) 179 have the same name. Where not: dense gas above its critical temperature,
  HYSYS liquid (80 to 200 bar, carbon dioxide to 300); and just below the critical temperature at 300 and 500 bar, HYSYS
  vapour (rich gas 250 to 270 K, lean gas 210 K, carbon dioxide with nitrogen 298 and 300 K).

**What depends on a label.** Density only of a phase of more than half water (else by state: D164, D167), reported Z, transport methods, surface tension,
phase keys, `vapourFraction`, the vapour-fraction flashes, the free-water lever. Not h, s, u nor the equilibrium. The comment of
`ThermoModel::label` ("cosmetic") and THERMO-DESIGN 4.5 said otherwise and are corrected.

**Tests.** `crates/api/tests/phase_order.rs` (both sides of the swap; the refused vapour fractions; nine hard cases; the lean gas
and its conductivity; the gas beside an oil; the name at the critical temperature; two liquids; rule 4 on both sides),
`crates/flash/tests/near_critical.rs` (the 881.502 K bubble point of D168). Changed because they held the old names: `pt.rs` (order by
v / b), D164's `reported_vapours_keep_the_eos_density` (a vapour can now be denser than the critical volume: its density is
that of the state, its Z that of the volume), `hydrocarbon_liquid2_is_not_water` (now carbon dioxide / n-hexadecane), D160's
pair of roots (now at 20 MPa).

**Density keeps to the state.** With D164 and D167 a name does not change a density: 379 renamed phases (Table 5.4 PR and SRK, lean gas, carbon
dioxide, with water, methane / n-decane, water; 250 to 700 K, 50 to 600 bar) have the same one, bit for bit, under both names.

**Open.** At T = Tc a dense fluid changes from the liquid to the vapour transport methods: a step there remains, D171.

**Moved outputs.** Main eeaf81d to this: 49 moved, 5 removed, none added, of 28,998 (the same as
against 6459fec, before D167), all V068, inside the list the coordinator
approved (2026-12-23):
- 34 in the two Table 5.4 transport cases: eight states with a vapour instead of four, in each. 22 blocking counts
  re-measured, four checks of refused surface tensions dropped, as they are computed now. Every phase that changed its name is a gas:
  with PR at 1.30 to 1.87 times its exact critical temperature; with SRK unlumped these gases have no critical point, do not boil on
  expansion and are at 1.2 to 1.7 times the average. The average names them all the same. The fractions sum to 1.
- 7 in V067 gas SRK, lumping: 12 dew points at vapour fraction 1 are refused now, at 171 to 217 K, where this fluid is dense, below the
  average (221 K) and without a critical point. The case bisects instead: at most 0.0003 K.
- 3 in V067 oil PR, lumping: at 21.6 MPa the flash finds the point that needed bisection.
- 10 round-trip residuals of PH and PS, changed by less than 1e-12: the order of summation.

**Check.** The full `tools/check-local.sh` passes on main fd70a32 (hash 3e1b4a94c4d78a34, native and wasm32). After the rebase onto
eeaf81d (D167; `stream.rs`, one of its tests and `targets.rs` shared), by the coordinator's merge rule: fmt, clippy, 575 debug tests,
native determinism, `fs-validate --check` (498 cases, 13,720 checks, 0 blocking failures) and the dump above; wasm32 not repeated.
Hash 29c5069b5a10aa53 to **079e4675f05da86c**.

## D165. Critical constants of cuts: Twu 1984 with the Lee-Kesler 1975 omega by default, continued above 1060 K (2026-12-23; built by [Opus]; rulings by the M5 coordinator under the owner's delegation; amends D48 and D150 Q-A11)

**The defect.** With the defaults of D48 (Kesler-Lee Tc and Pc, a Watson-K omega above Tb/Tc 0.8) the EOS split 16 (PR), 13 (PR78) and 14 (SRK)
of the 21 assays in the validation cases into two or three liquids at 300 K and 1 atm. A stable crude is one liquid there. Hondo Monterey was one
of them; HYSYS gives one (R17a). Its cause is Kesler-Lee's Pc of heavy cuts, 0.66 of HYSYS's for the last cut: with HYSYS's Pc alone put in,
the engine gives one liquid; with its Tc, omega, k_ij or composition alone it does not. The EOS also boiled the cuts up to 24 K too low.

**Built.**
1. The default is Twu 1984 (Tc, Pc, Vc, M) with Lee and Kesler's 1975 omega ([R05] Eq. 2.105) at every Tb/Tc. An assay's M stays
   Eq. 2.51's (D150 Q-A10). `leeKesler`, `riaziDaubert` and `edmister` stay selectable; the Watson-K omega no longer applies to any of them.
2. Twu's n-alkane reference ends at 1112.2 K, where its Tc meets Tb. Above `TWU_TB_MAX` = 1060 K, Tc = Kesler-Lee's (Tb, SG) times Twu / Kesler-Lee at
   1060 K on the cut's own Watson K line; Pc the same. Published formulas and one joining point; continuous. Vc and M stay
   Twu's, which run on (the solve for his M0 now goes past 3000). Source id `twu-1984-continued-by-kesler-lee-1976`, assay warning
   `critical-constants-continued`.
3. Above `OMEGA_TB_MAX` = 1150 K omega keeps its value at 1150 K on the same Watson K line: warning `acentric-factor-held`.
4. The density of phases with pseudo-components keeps the constants it was tested with (D164): `OmegaMethod::LeeKeslerWatson`, not in the API.
5. Solver: the boiling point of a pure heavy cut was refused when the first probe, at 0.5 Tc, had a pressure too small to tell from rounding
   (about 1e-6 Pa). The search now goes on upward. It failed for 78 of 600 trial cuts with the new omega and for 4 with the old.

**Joining point** (ruled: the smaller boiling-point error with a smooth trend). Boiling-point error in K, RMS, PR / PR78 / SRK, omega held from 1150 K:

| join | 25 real cuts above 1000 K | grid to 1400 K, Kw 10.5-12.5 | HYSYS R18: largest Tc, Pc difference |
|---|---|---|---|
| 1000 K | 15.99 / 5.74 / 9.80 | 17.8 / 7.5 / 11.6 | 0.61 %, 12.7 % |
| **1060 K** | 15.84 / 5.64 / 9.66 | 18.0 / 7.6 / 11.6 | 0.21 %, 8.1 % |

**Omega above the join.** On the continued constants Lee-Kesler's form turns down at 1160 K (Kw 13) to 1349 K (Kw 10.5), as its denominator goes
to zero with Tb/Tc going to 1. Holding it from 1060, 1105, 1150, 1200 K or not at all gives, on the real cuts and PR78, 6.9, 6.1, 5.6, 5.6, 5.7 K;
1150 K is below every turning point. HYSYS's omega goes on rising (2.27 at 1346 K, here 1.8 to 1.9): its constants boil the cut better on PR78,
0 to -7 K; no published form for it is in hand.

**Pure compounds** (48 of C5 to C22, [R05] Table 2.1 and IUPAC; ruled limit: not worse than Kesler-Lee by more than 10 % in RMS over those of M
below 300). RMS, before to now: Tc 1.09 to 0.75 %, Pc 6.35 to 6.83 % (ratio 1.08; 1.09 below M 300), omega 0.054 to 0.030. By class the Pc ratio is
0.46 for n-alkanes, 0.61 for alkylbenzenes, 1.32 for naphthenes (many of their heavy Pc values are API estimates) and 1.19 for the three diaromatics.
Riazi-Daubert fails the limit on omega (1.22). Kesler-Lee with the 1975 omega passes it, but still splits 14, 12 and 12 of the 21 crudes.

**Crudes at 300 K, 1 atm, more than one liquid of 21:** PR 5, PR78 4, SRK 4; at 350 K 4, 4, 4. Hondo is one liquid at both, on all three.
**Known limit:** the four that split on every EOS (ECCC EC00506, 511, 517, 523) end in cuts of M 1600 to 3800 at 1126 to 1384 K, extrapolated by
Riazi's Eq. 3.35 from curves that stop at 923 K. They leave as one or two phases, together 0.7 to 1.5 mol % and 3.7 to 8.5 % by mass (PR). The fifth, EC00552,
splits on PR only (0.15 mol %). What decides it, at 300 K:
- the end of the curve: with 100 % at 1088.7 K (last cut 1047 K) all five are one liquid on all three EOS; at 1150 K (last cut 1105 K)
  five split on PR and four on PR78 and SRK; from 1200 K on, all on all;
- not a few percent in Pc: the cuts above 1060 K would need 1.5 to 2.8 times theirs, and no change of their omega up to 1.5 does it.
  EC00552 alone needs 2 %.

It is a limit of the EOS and of the extrapolated curve end, not of the constants (coordinator). HYSYS V15 (R18, PR, two test crudes of 20 cuts
ending at 1300 and 1400 K) gives one liquid at 300 and 350 K, but vapour and two liquids at 400, 450 and 500 K. Its composition and constants in this
engine, 1 atm, moles of the second liquid per mole of feed (PR):

| crude | 300 K | 400 K | 450 K | 500 K |
|---|---|---|---|---|
| dense: HYSYS | none | 0.043 | 0.037 | 0.033 |
| dense: here, k_ij 0 / estimated | two, 0.055 / 0.111 in all | 0.043 / 0.054 | 0.038 / 0.047 | 0.032 / 0.040 |
| waxy: HYSYS | none | 0.044 | 0.037 | 0.031 |
| waxy: here, k_ij 0 / estimated | two, 0.048 / 0.108 in all | 0.041 / 0.052 | 0.035 / 0.044 | 0.027 / 0.038 |

HYSYS's k_ij are not in the file: zero, or estimated here from Vc = 0.26 R Tc / Pc. The vapour at 400 K (HYSYS 0.057 and 0.047) appears
with k_ij only (0.070 and 0.059). So at 300 K HYSYS may not look for the split. A solved stream with such a liquid, more than half its mass in
pseudo-components boiling above 1060 K, carries a warning that no measurement confirms it.

**Range.** Boiling points on all three EOS are found for Kw 9.5 to 12.5 to 1400 K. At Kw 13 Pc falls below 1 atm from 1345 K (no normal boiling
point), and from 1385 K the cut is refused, its Tc below its Tb.

**HYSYS** (R17a, R18; test reference only, D25): its default is this set to within 0.5 K and 0.6 % on nine of Hondo's ten cuts.

**Moved outputs** (approved by the coordinator): 78 of 28,993, one gone; no value of the Pedersen route. V068 Hondo 35 (envelope, critical point 910.4 to 921.0 K and 4.20
to 5.00 MPa, false three-phase states 2 to 0, transport counts one lower for the second liquid that is gone, 3 LBC / Pedersen ratios);
V073 41 locks of the corresponding-states temperature T0 (at most 2.8 %; no viscosity moves); V074 2 (naphtha: average error 1.64 to
1.51 %). The naphtha's point at 533 K is above Tr_m 0.90, where D164 stretches to the EOS critical volume and so follows the EOS
constants; no other V074 value moves.

**Tests.** `default_constants_are_smooth_to_1380_k`, `a_heavy_cut_boils_whatever_is_lost_far_below_tc`,
`hondo_is_one_liquid_and_heavier_crudes_are_accepted`; the pinned comparison of D154 Q-E3 has new omega columns.

**Check.** The full `tools/check-local.sh` passed on main fd70a32 (hash 69f26ef056bfa107, native and wasm32). After the rebases onto eeaf81d (D167) and
db8e616 (D163, D170), by the coordinator's merge rule: the dump of every output against each main gives the same 78 and one, with the same new
values; then fmt, clippy, the debug tests, the data tests, native determinism and `fs-validate --check`. wasm32 not repeated.

## D174. A refusal of an assay names the cut, the cause and what to check; no cut without a normal boiling point (2026-12-23; built by [Opus]; ruled by the M5 coordinator)

**Fault.** AD02616 (NOAA ADIOS) was refused with "the correlations give an unphysical critical temperature (not above Tb): 1148.9": no boiling point, no
SG, no advice. D165 was first suspected. It is not the cause: the record's degrees F were converted a second time as if they were degrees C. Undone, its cut points are
round and end at the limits its own method line gives (698 and 1022 F), and it passes. A second record, AD02547, has degrees F labelled C, shown by its twin
EX00026. The refusal is right; the message was not.

**Where D165's constants end.** Its continuation above 1060 K has Tc rise more slowly than Tb. First Tb in K along constant Watson K: Pc below 1 atm
at 1703 (Kw 11), 1519 (12), 1345 (13), 1269 (13.5); Tc not above Tb at 1960, 1643, 1385, 1284. Pc is never zero or negative, and Tc, Pc and M never step the wrong way.

**Built.** No number changes, nothing is converted, capped or fitted.
1. A refused cut is named with its Tb, SG and Watson K, the reason, and advice by its place: inside the given curve, check the unit of the
   temperatures and the bulk SG; beyond the last given point (named), the Eq. 3.35 end is an extrapolation, so give a 100 % point, or a 0 % point and the residue's SG;
   the residue; a blend.
2. A cut whose Pc is below 1 atm is refused, wherever it lies, with every critical method: it has no normal boiling point, so its Tb contradicts it. At exactly 1 atm
   it passes. Before, only Tc not above Tb was refused.
3. The refusals before any cut say which they are and the way out: the points do not follow Eq. 3.35; the curve has no 100 % point; no Watson K gives
   the bulk SG. A curve that ends at 99 % or above was told to turn on the ends option, which does not extend it; now it is not.
4. Warning `watson-k-outside-range`: the bulk Watson K is outside 8.5 to 13.5, the rough range of petroleum by Whitson and Brule, SPE Monograph 20 (2000), ch. 5 p. 10, at
   Eq. 5.34 (read on the page image). Never a refusal.

**On 882 records** (571 AD, 135 NO, 67 EC, 58 EX, 30 IM, 11 LS and 9 GN records of the NOAA repository, and Hondo; statistics only):

| setting | refused before | now | why |
|---|---|---|---|
| 100 % point set at 1088.7 K | 1 | 1 | AD02616 |
| measured curve, `ends: riazi` | 232 | 245 | 158 Eq. 3.35 does not fit, 46 end at 99 % or above, 2 no Watson K, 39 in the constants (25 Pc below 1 atm, 14 Tc) |

Of the 39, 38 lie beyond the last given point: curves that stop at 486 to 1270 K and are put at 1300 K and more. No accepted record changed.

**Left out.** The single hypothetical (`estimateHypotheticals`) keeps its rules: it may be given a boiling point and constants of its own.

**Ruled (coordinator, 2026-12-23).** A curve that ends between 99 and 100 % (46 records) stays refused until a 100 % point is given. Closing it at its last point
would put an end point into the user's data without their knowing, and the end point sets the heaviest cut.

**Tests.** `crates/api/tests/assay_refusals.rs`, made-up curves; the limit at 1 atm in `assay/cut.rs`.

## D171. Viscosity and conductivity of a dense fluid go by its density, not by its name (2026-12-23; built by [Opus]; rulings by the M5 coordinator under the owner's delegation)

**Fault.** The vapour and the liquid methods meet nowhere, so both properties jumped where the name changes (D170). Across the critical temperature (0.999 to
1.001 Tc, at 1.1 to 3 Pc) the viscosity of CO2 fell by 6 to 39 %, of ethane by up to 30 %, of a rich gas by up to 21 %; the reference equations change by 0.5 to 3 %.
The conductivity had no value at all below it: Rice-Teja stops at 0.90 Tc and refuses any phase with CO2, N2 or a pseudo-component.

**Rule.** `ln y = w ln y(liquid method) + (1 - w) ln y(Chung)`, whatever the name of the phase.
- `w` is linear in the EOS density (untranslated, both ends being EOS states): 0 at the EOS critical volume and looser, 1 at the saturated liquid at 0.90 Tc and denser.
- For a mixture that liquid is of one fluid with the mixture's own a(T) and b: its critical temperature is where a / (b R T) = Omega_a / Omega_b, its saturated
  volume follows from equal fugacity. Exact for a pure compound, smooth in composition, no flash. It sets the weight only; names stay with D170.
- Viscosity: Pedersen corresponding states (D144), with D162 and D166 for petroleum phases.
- Conductivity: Rice-Teja where it applies. Outside its temperatures and pressures Pedersen, times Rice-Teja / Pedersen at the nearest state it covers (0.90 of its
  own critical temperature, its highest pressure), same composition. Where it refuses the composition, Pedersen as it is, with a note on a liquid that names the
  component, **only if every component present is carbon dioxide, nitrogen or methane**.
- Any other composition Rice-Teja refuses, one with a pseudo-component among them, stays as before: a liquid has no value, a vapour Chung's. So does a phase with a polar
  component (H2S and water among them).
- When one of the two methods refuses, the phase takes the method of its name alone. Methods other than these, chosen explicitly, go by the name as before.

**Which alkanes.** Pedersen's mixing is wrong for light beside heavy components: at 300 K and 200 bar n-decane has 0.120 W/(m K), with 20 % methane 0.170, with 40 % 0.190
(Rice-Teja 0.136, 0.135, 0.130); the code agrees with [PCS24] Eq. 10.64 on the page image. Table 5.4's liquids would have had 1.9 times HYSYS's value. The coordinator fixed the test before
the results: alkanes up to the longest Cn for which Pedersen stays within 10 % of Rice-Teja for pure Cn and methane + Cn (10, 20, 40, 60 and 80 % methane; 0.6, 0.7 and 0.8 of
Rice-Teja's critical temperature; 200 bar), every shorter one passing too. Largest difference, %:

| | ethane | propane | n-butane | n-pentane | n-hexane | n-octane | n-decane | n-dodecane | isobutane | isopentane |
|---|---|---|---|---|---|---|---|---|---|---|
| pure | **11.2** | 5.5 | 6.1 | 11.8 | 14.9 | 14.6 | 16.3 | 19.2 | 1.4 | 4.2 |
| with methane | 9.2 | 8.6 | **15.9** | 21.1 | 26.9 | 43.2 | 55.8 | 64.6 | 19.6 | 25.7 |

Pure ethane fails, so methane alone passes.

No constant is fitted. Moving the change of method to Pi = 1 was tried and only moves the step (CO2 at 1.1 Pc: still -40 %). Pedersen alone is up to 82 % too viscous for CO2 beside
the critical point.

**Evidence**, average error % against the reference equations (CoolProp 8.0.0), T / Tc 0.9 to 1.5, P / Pc 1.1 to 6, before and now:

| | viscosity, PR | viscosity, SRK | conductivity, PR (no value before) | conductivity, SRK |
|---|---|---|---|---|
| CO2 | 6.0 to 5.7 | 7.0 to 4.9 | 13.6 to 7.0 (16 of 48) | 12.6 to 7.3 |
| Methane | 2.4 to 2.4 | 2.3 to 2.1 | 10.9 to 6.5 (16 of 48) | 13.3 to 7.2 |
| Ethane | 2.4 to 1.1 | 3.9 to 1.8 | 8.0 to 4.8 (16 of 48) | 9.8 to 5.3 |
| Nitrogen | 4.0 to 2.7 | 5.0 to 2.8 | 11.7 to 6.7 (16 of 48) | 14.3 to 7.7 |
| Propane | 5.2 to 3.1 | 6.2 to 2.8 | 7.6 to 4.1 (16 of 48) | 8.8 to 4.4 |
| n-Butane | 11.3 to 10.8 | 11.8 to 9.8 | 7.7 to 4.0 (12 of 33) | 8.9 to 4.5 |
| IsoButane | 7.9 to 2.6 | 9.3 to 2.9 | 5.7 to 3.8 (16 of 44) | 6.6 to 4.1 |
| n-Hexane | 16.2 to 14.1 | 17.9 to 14.7 | 9.0 to 3.7 (16 of 36) | 10.0 to 3.9 |
| n-Heptane | 20.0 to 16.2 | 21.6 to 16.8 | 5.5 to 2.8 (16 of 36) | 4.7 to 2.7 |
| n-Octane | 18.7 to 23.4 | 19.8 to 23.5 | 13.9 to 5.9 (16 of 40) | 12.8 to 5.5 |

- **n-Octane's viscosity is worse** with both equations, 18.7 to 23.4 % and 19.8 to 23.5 %; Pedersen's own error there is 23 %.
- Hotter gas, T / Tc 1.5 to 9 and up to 80 Pc, wherever it is denser than the critical volume (PR, T / Tc up to 2): viscosity methane 24.9 to 3.4 %, argon 17.1 to 10.5 %, nitrogen 9.3 to 8.9 %; conductivity
  nitrogen 13.9 to 5.2 %, argon 28.1 to 8.9 %, CO2 44.7 to 11.2 %. (Argon is measured with Pedersen; Rice-Teja and the list above refuse it, so its conductivity stays Chung's.)
- **Worse: hot dense ethane and propane.** T / Tc 1.5 to 2, PR, before / now, to 20 Pc: ethane viscosity 2.1 / 2.4 %, conductivity 2.1 / 3.8 %; propane 2.6 / 7.8 and 2.5 / 2.3 %. Above 20 Pc:
  ethane 4.9 / 22.4 and 3.1 / 5.2 %; propane 12.5 / 6.0 and 1.9 / 9.4 %. Averaged over the five fluids with a reference there: viscosity 9.4 / 7.8 %, conductivity 15.3 / 5.9 % (SRK 8.2 / 7.6,
  13.0 / 5.5). One change was tested, fixed by the coordinator beforehand: the weight times a factor falling from 1 at 1.5 to 0 at 2.0. Viscosity 6.9 %, but conductivity 9.4 %, and methane, CO2 and nitrogen
  worse by 2.8 to 14.4 points: not adopted.
- HYSYS (R18, 56 states of pure CO2, 290 to 350 K): its viscosity is 22.6 % and its conductivity 40.6 % from the reference equations; the engine's was 7.4 and 13.7 %, now 6.0 and
  6.2 %. The engine therefore does not follow HYSYS on CO2, on purpose (coordinator's ruling): the reference equations rest on measurements.
- Rice-Teja's hand-over without the ratio would step by 1 % (methane), 3 to 8 % (ethane, propane, n-butane), 9 to 17 % (n-hexane to n-octane). With it the dense average of n-hexane is 3.7 %, not 15.5 %.
- Sweeps: 13 fluids and mixtures, PR and SRK, 50 to 500 bar, 250 to 350 K (heavier ones to 650 K), 138,881 single-phase states. No step over T or P but at a phase change; where Rice-Teja refuses
  the composition the conductivity of a liquid still has no value up to the point where the name changes.
- **Measured natural gases** (Lee et al. 1966, Langelandsvik et al. 2007, Schley et al. 2004): every point denser than the EOS critical volume, engine flash and density, 120 to 552 bar,
  `w` to 1.00, mean 0.33. Average viscosity error % (bias), before / now:

| | points, PR | PR | points, SRK | SRK |
|---|---|---|---|---|
| Lee 1966 | 31 | 3.99 (+3.99) / 2.54 (+2.11) | 31 | 3.24 (-3.24) / 2.16 (-0.66) |
| Langelandsvik 2007 | 75 | 1.75 (-0.43) / 1.76 (-1.47) | 77 | 8.29 (-8.29) / 5.55 (-5.55) |
| Schley 2004 | 63 | 5.46 (+5.46) / 4.76 (+4.76) | 66 | 0.98 (-0.80) / 0.41 (-0.09) |
| all | 169 | 3.54 (+2.57) / 3.02 (+1.51) | 174 | 4.62 (-4.55) / 3.00 (-2.61) |

  Both EOS averaged 4.08 to 3.01 %; the coordinator's limit, fixed before, was at most 1 point worse. The largest error falls from 19.7 to 6.6 % (PR) and 15.8 to 8.2 % (SRK). So the distance from HYSYS grows on
  the R18 lean gas (14.4 to 15.4 %) and rich gas (14.1 to 17.1 %) where the measured gases say the blend is better.
- Table 5.4's dense gas (57 states) against HYSYS: viscosity 10.7 to 8.2 %, largest 24.2 to 20.0 %; its conductivity does not move.
- **Petroleum phases with D166**: Table 5.4 lumped, the Gulf of Mexico oil with 0 and 18 % N2 and jet A 3638, swept in T, P and by adding methane to 97 %, 300 to 900 bar and 300 to 750 K, 3608
  states. All 1959 named liquid with w = 1 have D166's viscosity bit for bit. The name changes 16 times and the viscosity moves by 0.000 % there; by name it would fall 70 to 83 % on the
  Gulf of Mexico oils. **So a dense petroleum fluid named vapour now has up to 3 to 6 times the viscosity it had, that of the same fluid named liquid. No measurement stands behind these states**; the
  messages of D166's method are passed on and say from which part of the blend they come. In V068 one state of each Table 5.4 case (300 K, 400 bar) is warned now.

**Known limits.**
- Hot dense fluids, T / Tc 1.5 to 2 (PR): the viscosity of propane up to 20 Pc, 2.6 to 7.8 %, and of ethane above 20 Pc, 4.9 to 22.4 %. n-Butane, isobutane, n-hexane, n-heptane and n-octane
  have no reference values there.
- Not of this rule: 103 points of measured one-phase gas (Schley et al. 2004 at 260 K, 4 to 75 bar; one of Langelandsvik et al. 2007 at 263 K, 50 bar) are two-phase in the engine's flash and
  were not scored. The liquid is 0.0003 to 0.06 % by mole, and the calculated dew temperature lies above the measured state by 0.6 to 13 K with PR (48 points, median 9 to 10) and 0.8 to 16 K with SRK (55,
  median 12 to 13), most at about 30 bar. A limit of the calculated dew points of these gases, whose heaviest components are a few parts per million.
- Beside the critical point the conductivity has a peak neither method has in full: up to 49 % too low there (methane, 1.1 Pc), as before.
- **A component Rice-Teja cannot treat, at any amount above zero, changes the method: a step.** For 1e-6 of N2 or CO2 (PR, T / Tc 0.6 to 1.4 of the one fluid, 100 and 300 bar): in
  carbon dioxide, nitrogen and methane, which keep Pedersen, -1.6 to +0.9 %. In any other fluid a liquid loses its value, as before, and a dense gas goes to Chung's: -9 to +7 %
  for ethane to n-hexane and a rich gas, up to +15 % for n-heptane, +23 % for n-octane, +35 % for n-decane, +63 % for methane / n-dodecane 40 / 60. 1e-6 of ethane in carbon dioxide or nitrogen does the
  same: the dense gas conductivity of carbon dioxide changes by up to 28 %. Before D171 there was no such step, because pure carbon dioxide had the same poor value; real CO2 streams do
  contain ethane. D172 (b): the measured data are too few to change it. An amount of exactly zero changes nothing (D169; tested).
- Rice-Teja's references are the two most abundant components (D148), so its value steps where the second place changes: 10 to 14 % in a rich gas and an NGL, as before in
  liquids, and now 3 to 11 % in their dense gas. Solved by D172.

**Tried and not adopted: a rule for the composition step.** `ln k = ln k(Pedersen, whole) + phi ln [k(Rice-Teja) / k(Pedersen)]` of the part Rice-Teja can treat, phi its mole fraction; our own
form, without a source. The coordinator fixed the test before the results:
1. Measured liquids with CO2 or N2, at most 0.5 points worse than plain Pedersen: none available (V059's CO2 / methane is dilute gas).
2. Hidden component, better on the average: methane / ethane (NBSIR 85-3024), 3 compositions, 31 liquid points. Rice-Teja 0.68 %, plain Pedersen 2.78 %, the rule 2.55 % (ethane hidden
   2.28 %, methane hidden 2.82 %). A first run had let in 7 gas points at 3 to 12 bar, where every method is 350 to 580 % off; with them the rule fails, 88.3 against
   86.2 %. The filter (denser than the mixture's critical density) was set after that run, and it decides the result.
3. Continuity: not run for the rule.
One light binary, with one of its two cases worse, does not carry it (it was judged against plain Pedersen for every composition, before the rule above). Measured conductivities of hydrocarbon liquids with dissolved N2 or CO2 would settle it.

**Built.** `fs_thermo::dense` (the weight), `fs_transport::{viscosity_by_density, thermal_conductivity_by_density}`; `PhaseProps::eos_volume` is new.
Tests: `dense/tests.rs` in both crates, `crates/api/tests/dense_transport.rs` (no step at the change of name; CO2 against the reference equations). No earlier
output moves; V077 (8 cases, through the API) is new, so that the determinism hash sees the rule.

**Check.** The full `tools/check-local.sh` passes on the commit before the rebase onto D166 (30bf8b8, hash 13e3ad3bc9074a70, native and wasm32). After it, by the coordinator's merge rule:
fmt, clippy, 601 debug tests, native determinism, `fs-validate --check` (551 cases, 14,687 checks, 0 blocking failures) and the dump against main: 0 of 30,386 values moved, 338 new. After D174
(messages of assay refusals): the dump, the hash and the tests of its files again. wasm32 not repeated.
Hash 2ff17a6f395c2730 to **d4a37e6601e7b073**.

## D173. A density that cannot be computed never stops a calculation, and is never silent; the volume of a very light cut (2026-12-23; built by [Opus]; ruled by the M5 coordinator)

**Fault.** A crude whose distillation curve was extended to 133 K (found by the D166 session) stopped with "invalid COSTALD Tait B + P" at every temperature and
pressure, because the property package could not be built. D164 brought it; D163, D165, D167 and D170 have no part in it.

**Cause.** D164 solves V* of each cut from its density at 60 F and 1 atm, with the pressure term of Thomson et al. 1982. The curve's cold start makes a first cut boiling near
181 K, whose critical temperature by Kesler-Lee puts it above Tr 0.93 at 60 F, and 1 atm far below its vapour pressure. Thomson's B passes zero there, B + P is negative and
its logarithm does not exist.

**Built.**
1. The volume of a pseudo-component at its datum is that at 1 atm or at its vapour pressure, whichever is higher: the saturated COSTALD volume, without a pressure term. This is what
   the specific gravity of a light end means.
2. From Tr 0.98 at 60 F on a cut has no liquid volume there: no constants, and it adds its EOS partial molar volume (D164, D169). The 0.98 is a choice without a source.
3. No error of a density method leaves a phase. A volume that is an error, not finite or not positive is replaced by the EOS volume; a cut whose V* cannot be solved enters by its EOS
   partial molar volume. Both give a warning that begins "density method failed:", names the component or the phase, the cause, and the properties affected.
4. Such a replacement is counted (`fs_thermo::density::fallbacks`). The validation harness fails a case that has one, unless the case says `expectsDensityFallback`, and fails that case when
   there is none.

**The join between 1 and 2.** A made-up crude of SG 0.90 with a first cut of 170 to 191 K: V* falls from 89.6 (Tr 0.918) to 74.3 cm3/mol at Tr 0.98, and there is none beyond. The
density of the crude steps there, over 289 to 500 K and 1 to 300 bar, by at most:

| light cut, mole fraction | PR | SRK |
|---|---|---|
| 0.11 | 0.37 % | 0.19 % |
| 0.03 | 0.09 % | |

It is a step between crudes with different curves, not along T, P or composition of one.

**Rejected.** Holding a lighter cut at its volume at Tr 0.98 has no step and gives every SG back, but is wrong for a real gas: methane entered as a cut in n-decane, 231 measured points, RMS 7.2 %
(PR) against 2.5 % with rule 2 (SRK 6.9 against 8.7).

**Measured mixtures** with the light component entered as a cut (PR, RMS): ethane + n-decane 2.29 % (38 points), propane + n-decane 1.44 % (281), as before.

**Sweep** (PR, PR78, SRK; 250 to 500 K by 25 K; 1, 10, 50, 100, 300 bar; `D:\flowstead\support\d173`; no ADIOS value is in the repository). Failures counted: any error, any missing density, any
fallback, density rising with T or falling with P in one phase.

| Set | states | failures before | failures now | the crude's own SG at 60 F |
|---|---|---|---|---|
| 881 ADIOS records with a usable curve (67 of ECCC) and Hondo | 145365 | 0 | 0 | within 0.00001 % |
| 1115 curves of these started at 230, 190 or 150 K | 183975 | 825, five curves | 0 | within 0.00001 %, but four curves |

One more ADIOS record, AD02616, is refused by `assay`: its temperatures are faulty, as are those of AD02547 and one of AD02217 among the 881 (D174). The four curves have a cut above Tr 0.98 at 60 F (rule 2) and give their SG to 0.05, 0.08, 0.15 and 0.22 %.

**Existing results.** None of the 30706 validation numbers moves.

**Tests.** `crates/thermo/tests/density_fallback.rs`, two in `crates/api/tests/pseudo_density.rs` (a made-up crude with a curve from 140, 133 and 100 K; a component whose density data give nothing usable),
two in `crates/validation/src/parallel.rs` (fallbacks counted across threads, and a case failed by one).

## D172. Rice-Teja for more than two components: every component's reference, weighted by its mole fraction; CO2 and N2 with hydrocarbons on measured data (2026-12-23; built by [Opus]; rulings by the M5 coordinator under the owner's delegation; amends D148)

**Fault.** D148 (ii) took the two components of largest mole fraction as references. Where the second place changes the conductivity stepped: 10 to 14 % in a rich gas and an NGL, and through D171 3 to 11 %
in their dense gas. Two keys of equal acentric factor were refused.

**Rule.** `(lambda phi) = sum x_i (lambda phi)_i`, each component's own value (its reference, or its family pair of rule R-L) at the mixture's reduced state. For two components it is Eq. 6 between
them, since the acentric factor is averaged by mole fraction too; for more it is our extension, without a source. No constant.
- A component whose references do not cover the state is held at the nearest state they cover. The limits of the mixture are averages by mole fraction, so a trace sets none: of the lowest reduced
  temperatures as they are, of the highest pressures as reciprocals. Outside them D171 carries on. The plain average of the pressures was built first and dropped: the references of n-decane and
  n-decane reach 800 MPa and carried methane and propane hundreds of MPa beyond theirs.
- What this allows, for components of 5 % and more in ten mixtures: by temperature at most 69 K below the own limit (benzene at 12 % in a naphtha, at 200 K), methane up to 55 K (10 % in n-hexane, at 175 K);
  by pressure 25 MPa in a rich gas, 49 in methane / propane / n-hexane / n-decane, 81 in methane / n-decane 40 / 60, 406 in 5 / 95.

**Checks**, fixed by the coordinator before the build.
- Binaries: 18 components in pairs, more than 350 states, equal to D148's value to 1e-12 **where both references cover the state**; above that methane / n-decane 40 / 60 changes by at most 2.2 % (0.75 Tc, 620 to 2000 bar). NBSIR 85-3024 (31 liquid points of methane / ethane) stays at 0.68 %.
- A component split into two identical ones changes nothing, to 1e-12. The hold is continuous. A trace of methane neither refuses nor moves cold n-hexane.
- Sweeps in T, P and composition: 27,574 single-phase states of five fluids of two EOS, those that stepped before among them: no step above 0.05 %, the limit, but at a phase change.
- Change from D148's value (PR, T / Tc 0.5 to 1.15, 100 and 300 bar), **with no measurement behind any of them**: rich gas -1.3 to +4.0 %, the same with 12.1 % n-hexane -4.2 to -1.4 %, NGL +1.0 to +4.3 %, n-pentane to n-octane -5.4 to
  +0.1 %, LPG +0.1 to +0.3 %, methane / propane / n-hexane / n-decane -4.3 to -3.7 %, a light naphtha -3.2 to -0.8 %. No value is lost. Cold liquids of a heavy alkane with
  some methane have one now: n-dodecane with 5 % methane at 290 K, 100 bar, was refused because methane's reference would be at 86 K.
- Pressure to 2000 bar, 16 mixtures, methane with n-hexane, n-decane and n-dodecane among them, 69,977 states, T / Tc 0.42 to 1.2: no step in P or composition; the conductivity rises with pressure in every liquid.
  It falls in four windows of hot dense fluid, the same on main: D171's, not this rule's. Methane / n-dodecane 5 / 95 at 773 K, 120 to 190 bar, 0.76 %, and 40 / 60 at 638 K, 110 to 200 bar, 0.37 %, methane /
  n-decane 5 / 95 at 725 K, 130 to 210 bar, 0.66 % (Chung's value is above Pedersen's there, and the weight passes from one to the other); methane / n-dodecane 5 / 95 at 677 K, 1740 to 1930 bar, 0.49 % (Pedersen's
  method alone).

Candidate B, the two library members on either side of the mixture's acentric factor, was not built: A holds, and B would change the binaries.

**Part (b): the conductivity of carbon dioxide or nitrogen with hydrocarbons, on measured data. Nothing changes.** Test and limits fixed by the coordinator before scoring; states denser than the EOS critical volume, engine
flash and density, average error % (bias):

| | points | Chung | D171 |
|---|---|---|---|
| CO2 + 4.9 % N2 [Kim 2021], PR | 11 | 13.5 (+11.9) | 10.5 (-9.6) |
| the same, SRK | 11 | 13.7 (+10.6) | 10.6 (-9.9) |
| CO2 + 4.8, 9.9 and 19.9 % CH4 [Kim 2021], PR | 33 | 14.9 (+14.9) | 6.6 (-3.9) |
| the same, SRK | 33 | 14.1 (+13.9) | 6.4 (-4.2) |

- D171's rule holds for both: 13.6 to 10.5 % with nitrogen, 14.5 to 6.5 % with methane, both EOS averaged. The data scatter: two states 0.04 K and 1.3 bar apart give 0.127 and 0.147 W/(m K), 15 %, and
  their stated uncertainty is 4 to 18 %, so small differences mean nothing.
- **Ethane is not judged and stays out** of the components Pedersen is used alone for. [Mostert 2008] lies around the critical point: with T within 3 % of the critical temperature and the density at 0.5 to 1.5 times critical left out, 20
  (PR) and 18 (SRK) of 157 and 162 dense points remain, and 30 were asked for. On them Chung has 14.7 % and the blend with Pedersen 13.3 %, above the limit of 10 %. With the engine's own critical volume for the
  critical density 23 and 21 remain, 14.0 and 11.6 %: the same verdict. On all dense points, the critical peak included, both are about 40 % low.
- So the step for a trace of ethane in carbon dioxide stays (D171: up to 28 %).
- [Patek 2005], CO2 + methane, 180 points to 120 bar at 300 to 425 K: none is denser than the EOS critical volume, so it says nothing here.
- **The pressures of [Mostert 2008] are calculated, not measured**: it gives density; the pressure is CoolProp 8.0.0's at the measured T and density (written down before scoring).
- Not found: measured conductivities of N2 with ethane or heavier but one paper not in hand (Gilmore and Comings 1966, dense gas at 348 K, CO2, N2 and ethane), none of CO2 or N2 with propane or heavier or
  dissolved in a liquid alkane. **Corrected by D178:** Kian and Scurto 2017 measured carbon dioxide dissolved in n-hexane, n-decane and n-tetradecane.

[Kim 2021]: Kim, Lovseth, Arami-Niya, May, J. Chem. Eng. Data 66, 4018, doi 10.1021/acs.jced.1c00270, CC BY 4.0 (logos on its first page; Curtin University repository, record 31719973, read 2026-12-23), Table 7, transcribed from the page
image and read twice. Its pure CO2 (Table 6) is no independent check: the instrument was fitted to the equation of Huber et al. [Patek 2005]: Int. J. Thermophys. 26, 577; [Mostert 2008]: Mostert and Sengers, Int. J.
Thermophys. 29, doi 10.1007/s10765-008-0482-1; both from NIST's ThermoML archive. Statistics only are kept here, no data.

**Check.** On main eef673e (D173), by the coordinator's merge rule: fmt, clippy, 622 debug tests, native determinism, `fs-validate --check` (575 cases, 14,807 checks, 0 blocking failures) and the dump: 29 of 31,044 values
move, 16 of them the conductivity of V077's rich gas by +1.3 to +2.8 %, the others by rounding. wasm32: the coordinator's complete check on main.
Hash 2006af3685379490 to **a14da22862d94377**.

## D175. Milestones 5 and 5A closed: every row checked, the complete check on the final main (2026-12-23; closed by the M5 coordinator under the owner's delegation; docs only)

Docs only. Every task is merged; each merge from PR #94 on was checked on `main` by the coordinator (tree equal to the branch's, no proprietary file, hash, blocking failures).

| Row | Decisions | PRs |
|---|---|---|
| M5-0, M5-0b | D140, D141, D142 | #68 |
| M5-1 gas viscosity | D143 | #69, #72, #76, #79 |
| M5-2 liquid viscosity | D144 | #71, #74, #77 |
| M5-3 thermal conductivity | D146, D148 | #80, #82, #83 |
| M5-4 surface tension | D145 | #70, #73, #75, #78 |
| Component data: critical constants, dipole moments | D149, D153 | #85, #88 |
| M5A-0 to M5A-3 assays and characterisation | D150, D151, D152, D154, D155 | #84, #86, #87, #89, #90, #91 |
| M5A-4 characterised fluids in use | D156 | #92, #93, #94 |
| M5A-5 a stream's distillation curves | D157 | #97 |
| Envelopes and critical points | D159, D160, D161, D168 | #98, #99, #102 |
| Petroleum viscosity | D162, D166 | #100, #108 |
| Density of petroleum and dense phases, traces | D164, D167, D169, D173 | #101, #103, #104, #113, #114 |
| Phase names; dense-fluid transport | D163, D170 (one entry), D171, D172 | #105, #112, #115 |
| Critical constants of cuts, assay refusals | D165, D174 | #106, #110 |
| HYSYS records R17a, R17b (report-only) | in `validation/hysys/` | #96, #107, #109 |
| Tools and upkeep | D147, D158 | #81, #95, #111, #116 |

**The complete check** (`tools/check-local.sh`) on main c67903c, 2026-12-23: all 16 steps passed in 1205 s; 575 cases, 14,807 checks, 0 blocking failures; hash **a14da22862d94377** over 31,044
numbers, the same on x86_64 and wasm32. It is the first wasm32 run with D172 and serde 1.0.230. The non-blocking failures (956 checks outside their tolerance: black-box comparisons with HYSYS and
accuracy against measurements) are listed in `validation/REPORT.md`; closing the milestone does not mean that they are solved.

**What stays open** is in STATUS, "Open limits and follow-ups of milestones 5 and 5A". The first follow-up is an input for a measured viscosity. Next: milestone 6 (D110).

## D176. A user's measured viscosities correct the viscosity of the pseudo-components; case V078 (2026-12-23; built by [Opus]; rulings by the M5 coordinator under the owner's delegation)

No calculated method is reliable for heavy oils (D162, D166). The `assay` took one or two measured kinematic viscosities and only compared them (D156 Q-G9).

**Sources**, page images. Motahhari 2013 (PhD thesis, University of Calgary) Eq. 7.1, p. 151: one common multiplier on a viscosity parameter of all pseudo-components. Ramos-Pallares 2017 (same) sect.
7.8 with Table 7.10, pp. 205-206: the same on Walther's B from one point at 1 atm, 14 oils, average deviation 8 %, worst 67 %. No page in hand spreads a bulk viscosity over Twu's cuts with the Chevron
index: that step is this project's arrangement. No constant is fitted.

**Method.** Each cut's line W = ln ln Z against ln T (Twu, D166) gets a correction dW(T), stored with the cut as knots (T, dW), linear in ln T between them and constant outside. Defined compounds
keep their own viscosity; blend index, dissolved gas and pressure are D166's.
- One point (form L): the same dW for every cut, one multiplier on ln Z. Each cut keeps Twu's slope.
- More (form BC): every point is returned; between neighbours the change of every cut's W is multiplied by one common factor above 0, so no cut can rise with T; Twu's slope outside.
- What is matched is what `solve` reports: viscosity over density of the liquid of the flash at T and 101.325 kPa, in Peng-Robinson. Warned where part of the sample is vapour there.
- A blend's cut gets W of the Chevron blend of its assays' cuts with their corrections, less the same without. A point of the blend itself goes on top.

**The test was written with its limits before any score.** Prediction at temperatures the method was not given, RMS factor, a crude counts once. ADIOS as D162 (statistics only).

| | crudes | untuned | corrected | best bulk line of the same points |
|---|---|---|---|---|
| API < 20, one point | 18 | 5.34 | **1.68** | 1.67 |
| API < 20, two points | 6 | 3.59 | **1.10** | 1.10 |
| API >= 20, one point, the set as fixed | 163 | 2.52 | **2.64, FAILED** | 2.58 |
| the same, without states below the pour point and one record | 161 | 1.78 | 1.29 | 1.31 |
| API >= 20, two points | 72 | 1.50 | 1.25 | 1.21 |
| live oils below API 20, from the lowest pressure | 7 | 5.04 | 1.40 | |
| live oils of API >= 20 | 6 | 1.19 | **1.29, FAILED** | |

- **First failed limit.** For API 20 and above one point had to beat no point in 95 % of resamplings; it did in 38.8 %. The cause: waxy crudes measured as a gel (Taching, Sumatran Light),
  below the pour point that their records state, and Qatar/Dukhan, whose two values cannot both be right, a data error that was seen in the results. The exclusion was made after the first look. Without them it wins
  in 100 %. The coordinator reproduced the bulk-line scores with separate code (1.65, 1.10).
- **Second failed limit.** With the gas-free viscosity right, the gas relation (D166) is seen to lower light oils too much: 0.5 to 0.85 of the measured value, less the more gas. Accepted; follow-up 2.
- Form BC was made after the first look, from two forms of the plan, so that no cut can rise with T; it scores as the plan's form with constant ends (1.25, 1.10). The plan's straight line through the points and beyond failed its
  limit below API 20 (1.125 against 1.110 from the nearer point alone).
- Tuned on the whole crude, its residues: Hondo 12.9 to 2.35, Fereidoon 17.5 to 1.18, Arabian Light 1.79 to 1.47, Pennington 1.55 to 1.31; **worse** for Boscan (6.3 to 12.4) and Brent (1.22 to 1.57).
- Rejected: correcting the heaviest cut alone (impossible for most crudes; five crudes' residues 1.1 to 14 times off); a multiplier on Walther's B (below API 20 L is better in 99.7 %); blending dW by volume (23 % off the woven blend, against 10 %).

**Consistency.** 339 crudes: every used point is returned (6e-13 through `solve`); no rise with T from 250 to 700 K for the oil or any cut; none with methane, no fall with pressure; dilution with n-heptane falls to n-heptane's own value.
Mixed and woven blends of 40 pairs, where the flash finds one liquid in both: at most 3.5 % apart with both oils corrected, 9 % with one, 17 % with none. 20 or 40 cuts against 10: 3.6 % at most; with 5 cuts 2 of 2658 states are over the 5 % limit (5.7 %).

**Rulings (coordinator).**
- Used whenever given, at any API gravity; no switch.
- Below API 20, where the default refuses, a phase answers when at least 90 % of its petroleum volume carries measured viscosities, or when the rest alone has API 20 or above. With at most 10 % it is treated as before D176; between, it is
  refused, so that no number steps. The 90 % is a choice without a source.
- Range. Hotter than the points: the corrected value at every temperature, never corresponding states below 70 mol % dissolved and above 50 % petroleum by mass; information beyond 33 K, a warning beyond 60 K. Colder: warned beyond 33 K, and
  below API 20 refused beyond 60 K, the farthest tested. That limit is the coordinator's choice and thin: 2 crudes (60 and 61 K; API 19.5 and 14.5; within 1.5), where the plan asked for 5. Between 33 K (4 crudes) and 60 K nothing is measured below
  API 20; the crudes of API 20 and above at 60 to 90 K (9 by the coordinator's selection, 5 by the builder's), all within 2, support it but are lighter. The first ruling was 45 K, on "33 to 45 K, 4 crudes": those four pairs
  are all exactly 33.0 K apart, so it rested on nothing and was corrected. `pedersenCsTwu1985` by name has no limit.
- Points whose viscosity does not fall with T: none of the set is used, a warning names the pair, the assay is calculated. A point is never altered.
- Warned, and used as given: a point below 303.15 K; a single point below 288.15 K of an oil of API 20 or above, which predicts other temperatures no better than no point (V078); one of an oil of API 20 or above more than a factor of 3.3 from the calculated value (95 % of 516 sound points of 284 crudes are within); a slope factor outside 0.70 to 2.27 (5th and 95th
  percentile of 291 pairs).
- The other methods by name ignore the correction and say so.
- Cuts and residue with viscosities of their own: later. The knots of a cut can hold them.

**Contract**, additions only: any number of `kinematicViscosities`, also on the assays of a blend; `viscosityCorrection` on a hypothetical; `untuned`, `used`, `assay` in `viscosityChecks`. **The caller must send `viscosityCorrection` back with the
hypotheticals**: without it the correction is lost, and the result warns of that. Flowstead's `Hypothetical` has no such field yet (the coordinator tells the owner).

**V078** (limits fixed before its first run). Canadian crudes (ECCC), 0 and 15 C, each point from the other, through `assay` and `solve`.

| | crudes | limit, RMS and worst | one point | untuned |
|---|---|---|---|---|
| API >= 20 | 8 | 1.29, 2.0 | **1.78, 3.27: FAILED** | 1.71 |
| API < 20 (EC02427, EC03288) | 2 | 1.68, 1.5 | 1.16, 1.24 | 1.80 |
| EC00647, API 16, 5 mPa s at 15 C and 90 at 0 C | 1 | report-only, known before | 11 | 12.8 |

The limit 1.29 was scored at 15 C and above, the builder's error; for targets below 15 C the score was 2.04. Four crudes (EC00511, 512, 523, 552) thicken 1.6 to 3.3 times more than calculated from 15 to 0 C, above their stated pour points (one states none). Ruled: the limits stay, the two
checks stand as failed and do not block; returned points and the fall with T block. ECCC has no crude with two temperatures at 15 C and above, so no committable data tests the 1.29.

**HYSYS** V15, for the record (the coordinator; reference only). Hondo, 10 cuts, PR, 1 atm, mPa s; "15" is **made up**, not a measurement.

| | 288.71 K | 300 | 333.15 | 373.15 |
|---|---|---|---|---|
| HYSYS, no measured value (R17a) | | 44.2 | | |
| HYSYS, 969 at 288.71 K | 969 | 91.1 | 3.16 | 0.402 |
| HYSYS, 969 and 15 (made up) at 373.15 K | 969 | 360 | 53.6 | 15.0 |
| here, no measured value (by name) | 363 | 182 | 35.6 | 8.8 |
| here, 969 at 288.71 K | 969 | 448 | 72.5 | 15.1 |
| here, 969 and 15 (made up) | 969 | 447 | 72.0 | 15.0 |

From one point HYSYS falls far too steeply: 3.2 mPa s for the whole crude at 60 C, where its 650 F+ residue is measured at 17,121 cSt, and 0.40 at 100 C, where the 761 F+ residue has 2,028 cSt ([R05] Table 4.3). Not matched, on purpose. With two points it lies
19 to 26 % lower between them than this method, and 10 to 13 % below the straight Walther line (402 and 62); no measurement decides between the two there.

**Limits.** No measured crude below API 10 with one point, but Lindeloff's oils 5 and 6. A very gas-rich phase (carbon dioxide above 70 mol %) can still be refused, corresponding states giving no finite number there. The prototype, the scoring scripts
and their output are not in the repository (`D:\flowstead\support\d176`): the scorer needs ADIOS records.

**Existing results.** All 31,044 numbers of main d418bc4 are the same to the byte. With V078: 578 cases, 14,818 checks, 0 blocking failures (959 not blocking, 3 of them new, V078's); hash **004d6a78e1b132cb** over 31,103 numbers. The full `tools/check-local.sh` passes: 16 steps, 1126 s, the same hash on x86_64 and wasm32 (only this record was edited after it).

## D177. Four faults of milestone 5 fixed after an independent audit: the D86 end constant, complete D2887 and D1160 curves, solvents, traces (2026-12-24; built by [Opus]; the owner: "Fix all four")

The audit's report is kept outside the repository (`D:\flowstead\support\m5-audit\AUDIT-M5.md`, findings 1, 2, 3, 5). The criteria for every limit below were written before any score
(`fix\RULES.md` there); nothing is fitted.

**1. D86 to TBP, 100-90 %.** Riazi Table 3.7 prints A = 0.1403, a misprint for **0.1740**. The API Technical Data Book, Procedure 3A1.1 (TDB-3 ballot draft, p. 11), has 0.11798 for degrees F, and
0.11798 x 1.8^0.6606 = 0.1740 in K. A second textbook prints 0.1180. The API's other five constants convert to Riazi's to every printed digit. End points were 7 to 22 K too low, the
D86 end point of a stream 4 to 9 K too high. No test saw it: the book's examples have no 100 % row, and V071 used the constant both ways. The API's worked example is now blocking.

**2. Complete curves.** A D2887 or D1160 curve from 0 to 100 % was refused with "no 0 % point".
- **D2887 is the TBP itself, on its mass basis, by default** (`asTbp`), with every point: Procedure 3A3.4 of the same draft, which retires the Daubert conversion. `daubertDirect` stays by name.
  `petroleumProperties` gives D2887 the same way (new `methods.d2887`), so a curve comes back as it went in.
- The evidence in hand is thin and mixed. Average error: on the draft's kerosene (p. 33) 5.6 F as it is against 12.4 F converted; on Riazi Table 3.10, the API's own example from the
  conversion's fitting bank, 4.9 against 2.6 C. The draft cites a study of 26 fractions for its choice, not in hand. It is a draft: check it against the published edition.
- **D1160 keeps its 0 % point** by Riazi Eq. 3.34's F3, not used before for want of a witness (D151 Q-C4): it follows the API's Figure 3A2.1 within 1 F at six points from 20 to 120 F. Beyond 120 F, or where the
  Watson-K correction is refused (D151 Q-C2), the point is dropped with a warning.

**3. Solvents** (amends D141 Q5 and D144). An aqueous phase had pure water's viscosity, conductivity and surface tension whatever it held, without the note D141 asked for: 37 mass % monoethanolamine 0.89 mPa s, 50 % propylene glycol
0.89 against 5.1. Pure methanol and ethanol took the hydrocarbon method, 2 to 6 times too low.
- Alcohols, glycols, amines and sulfolane above **2 mass %**: refused (`outOfRange`), in water for all three properties, and with water in a non-petroleum liquid for viscosity. 2 % is the largest whole per cent at which water's viscosity is within
  10 % of the solution's for propylene glycol, methanol and ethanol at 293 to 308 K (8.0 %; 11.8 % at 3 %; CoolProp 8.0.0).
- Below it a value and a warning. Dissolved gas and the like never refuse; what is neglected is said. Liquids with ammonia, sulfur dioxide or R134a are warned; hydrogen sulfide is no worse than a hydrocarbon (10 % on 15 states).
- Petroleum phases keep D166's rule: water and solvents left out at any content, and said.

**4. Traces** (amends D148 (ii), D153 Q-D12, D145 Q2). 100 ppm of hydrogen sulfide or 200 ppm of water or helium took the conductivity of a gas and its liquid away.

| Property | Component | Up to | What is done | Largest error by the test |
|---|---|---|---|---|
| Gas conductivity (Chung) | polar | 5 mol % | the non-polar beta | 1.8 % (water, 36 % off alone, by its share) |
| Liquid conductivity | without a Rice-Teja reference, at most 100 g/mol | 2 mol % | left out | 0.80 % (methane, ethane or propane hidden in four liquids; 2.07 % at 5 mol %) |
| Surface tension | without a parachor | 0.5 mol % of either phase | left out | 1.5 % beside propane, about 3 % in a methane-rich liquid; more close to a critical point |

- The criterion was 2 %. For the surface tension **no candidate (1, 2, 5 mol %) met it**: carbonyl sulfide 3.0 % at 1 mol %. 0.5 % was chosen after that, below every candidate.
- No measured conductivity of a wet or sour gas is in hand, so the 1.8 % is an estimate. Each value carries a warning that names what was left out.
- The step at the first molecule is gone; the change to a refusal, or in dense gas to Chung's value, is now at the limit.

**Moved outputs.** 15 of 31,103 numbers, all V071: the gas-oil D86 round trip (largest D86 error 3.23 to 3.73 K, lock 4.8) and two counts of D2887 points (to 13). No viscosity, density, conductivity or equilibrium value of a case moves. New: 2 parts of V062, V079.

**Open.** A viscosity method for amine, glycol and alcohol solutions, on measured data; Chung's polar beta (D153 Q-D7); the published edition of the API's Chapter 3; nitrogen's parachor (41 against about 60 for pure nitrogen: its surface tension is about 80 % low).
A polar compound without a dipole moment (amines, glycols, R134a) still refuses the gas viscosity and conductivity at any amount.

## D178. Water's tension against gas and oil, nitrogen's parachor, and the limits of D177 on measured data (2026-12-24; built by [Opus]; rulings by the M5 coordinator under the owner's delegation; amends D141 Q5 and Q6, D145 Q2, D153 Q-D12 and D177)

Findings 4, 10 and 11 of the audit of milestone 5, and one it did not see. The rules for every score were written before the scores, but where it says **not blind**. Data: measured points of NIST's ThermoML archive
(doi 10.18434/mds2-2422) and CoolProp 8.0.0 for pure fluids. Nothing is fitted.

**1. Water beside a gas or an oil.** The engine gave pure water's tension at any pressure and beside any phase: 67.9 mN/m at 323 K under 100 bar of carbon dioxide, measured 31; 72 beside n-hexane, measured 51; no message under methane. Now, by class, average error on all
points through the API (PR / SRK), and points within 20 %. Limits: 10 %, and 95 % of the points within 20 %.

| Beside water | Points, papers | Before | Now | Within 20 % |
|---|---|---|---|---|
| Methane, to 898 bar | 101, 2 | 12.7 % | 5.9 / 6.1 % | 100 % |
| n-Hexane to n-dodecane, benzene, toluene | 131, 13 | 58 % | 3.0 / 3.0 % | 98 % |
| Carbon dioxide, 278 to 400 K, to 200 bar, more than 10 % off its saturation pressure (range not blind) | 460, 6 | 83 % | 8.3 / 8.4 % | **92 %, failed limit** |
| Nitrogen | 24, 1 | 8.9 % | 6.1 / 5.6 % | 100 % |
| Hydrogen (unchanged, a note) | 52, 2 | 1.2 % | 1.1 % | 100 % |
| Argon (unchanged, warned) | 44, 1 | 11.3 % | 11.7 % | 86 % |
| Crudes, water interface, ADIOS records, statistics only | 333 | - | median 16 %, bias +5 % | 60 % |

- **Rule** (THERMO-DESIGN 12A.5): a sum over the mole fractions of the other phase. Hydrocarbon gas and nitrogen by Whitson and Brule Eq. 9.26 with pure water's tension at T for the printed 72 (with 72: 16.2 % on methane); hydrocarbon liquid by the curve of Firoozabadi and Ramey 1988, Fig. 9; petroleum by
  Whitson and Brule Eq. 9.27; carbon dioxide by Hebach 2002 as Cui and Li 2021 print it; water, hydrogen and the rest leave water as it is. None may give more than pure water's own tension (not blind; it binds for liquid propane from about 320 K).
- **Carbon dioxide's failed limit** is recorded as such. Three of its six papers (305 points) are met within 12 %; the others scatter, and papers disagree at the same state by up to 30 % (90 % of pairs). Cui and Li name parts of two of them as outliers; without those regions
  94.0 % of 451 points (the coordinator's own code). It is given with a warning (coordinator).
- **The oil curve** is read from the figures themselves: the pixels of Figs. 6, 7 and 8, which magnify three parts of Fig. 9, and of Fig. 9 between them; 25 points, a monotone cubic through the fourth root of the tension. Reading error of the tension 1 to 3 % on the magnified parts (0.12 to 0.15, 0.25 to 0.32, 0.70 to
  1.0 g/cm3), 3 to 6 % between. The magnified figures agree with Fig. 9 within 2.5 %. Checks fixed before: the paper's own reading 6.95 at 0.3174, here 6.99; its Table 5, n-decane, which the authors did not use for the curve: 5.2 % on 31 values (theirs 1.5, 5.8 and 7.0 % at three temperatures). The three power laws that
  Pedersen 2024 prints for the curve (Eq. 16.31) step by 23 % at 0.5 g/cm3, where they lie 6 % below it on one side and 3 % on the other; they were built first and dropped when the paper came. It also settles their misprinted exponent (1 + b1). Propane, n-butane and n-pentane are in the curve, so they are no independent test.
- **From gas to oil by the reduced temperature alone:** the oil rule up to Tr 1, the gas rule from 1.4 (just below the lowest measured methane), linear between in the logarithm. No density and no name in it, so nothing steps where a name changes, and since both rules fall as the other phase gets denser the tension only falls with
  pressure. Two earlier forms were dropped: D171's density weight failed for methane (89 % within 20 %), and with this fade on it, it passed every score but gave propane at 372 K a hump, 49.6 to 57.5 mN/m between 45 and 150 bar (**not blind**; the scores are the same without it). Sweeps of propane, n-butane, a rich gas, an LPG, a gas with
  20 % carbon dioxide and methane, PR and SRK, 18,468 states, 280 to 450 K, 5 to 300 bar: at a change of name at most **0.001 %** without a change of density, over 1 K in one phase at most 0.7 %; along pressure, 1 to 300 bar, 6,893 pairs of states of the first four: no rise in one phase. Where a liquid boils the tension follows the density: at most
  20 % (n-butane, 5 bar). **Weakness:** near and above the critical point of propane to n-pentane nothing is measured and the two rules differ by up to a half; the curve is at its limit there, pure
  water's own tension (propane at 372 K: 59 mN/m to 100 bar), probably too high, since methane as dense lowers it by 9 to 28 % (12 measured points, 150 to 600 bar). It is warned with that size.
- **Known weakness: much gas in a liquid.** The paper's Table 6, 46 mass % methane in n-decane: about 50 % too high at 296 K (the authors' own curve 30 %), 13 and 11 % at 373 and 450 K. The message says so.
- **Mixtures.** Tr is on the mole-fraction average of the critical temperatures. Carbon dioxide's part takes the density of the mixture and not its own, although its own scores better with hydrogen (2.6 against 9.8 %; with nitrogen 3.6 and 3.9 %): pure carbon dioxide condenses below 304 K
  where a gas with some of it does not, and that would step.
- **Petroleum.** The curve is 2 to 2.7 times too high for crudes, whatever critical temperature is taken; Eq. 9.27 has half the points within 16 % and 89 % within 50 % (heavy crudes, 0.94 g/cm3 and up: 33 points, median 13 %; 0.98 and up: 9 points, median 25 %).
  On the 56 points of real oils with distilled water in Firoozabadi and Ramey's Table 8 it is 11.1 % off on average (coordinator), but Eq. 9.27 was most likely fitted to them; of their three oils with brine two are within 5 % and one 35 to 45 % too high. **A real crude can be far lower: its surface-active
  components are not modelled**, and the message says so. Oils as dense as water or denser give 20 to 22 mN/m. The pseudo-components' mass fraction joins the two rules.
- The other phase is the vapour, or without one the lightest non-aqueous phase; **the message names it**, with the size of the error and what is untested (hydrogen sulfide, ethane and heavier gases, LPG).
- **HYSYS** (V14, Peng-Robinson, 11 states, reference only) gives pure water's own tension everywhere: 66.4 mN/m where 31 is measured, 72.1 beside n-hexane. The engine differs on purpose: measurement decides.

**2. Nitrogen's parachor**, 41, is that of nitrogen dissolved in oil; pure nitrogen needs 60.5 and was 79 % low. Average error, PR and SRK together:

| | 41 | 60.5 | linear in the liquid's nitrogen share |
|---|---|---|---|
| Methane + nitrogen (99 points) | 19.6 % | 13.2 % | **4.8 %** |
| Ethane + nitrogen (143) | 22.5 % | 23.9 % | 22.6 % |
| n-Decane + nitrogen (90) | 9.0 % | 23.9 % | 11.1 % |
| Six mixtures, mean | 16.6 % | 17.4 % | **14.5 %** |

The linear rule is taken (coordinator). It is **our own form, without a source, and not blind**: methane and n-decane suggested it; ethane, n-heptane and the three with carbon dioxide are within 0.6 points of 41, no support and no contradiction. Ethane stays 22.6 % off and
n-decane loses 2 points. Consistency: bubble points of methane + nitrogen at 95, 110 and 120 K, 0 to 100 % in 1 % steps, PR and SRK: falling throughout, no extremum, no step.

**3. Limits of D177.**
- Solvents in water: **1 mass %** for all three properties (2 % before). At 2 % ethanol is 12.0 % off in viscosity at 273.5 K and about 11 % in surface tension; at 1 % about 6 and 5 %. No solvent is measured below 5 %: slopes carried down.
- Alcohols and sulfolane in hydrocarbons: a value and a warning to **10 mol %**, at most 10 % off on 31 measured points with ethanol; methanol and sulfolane rest on 4 and 5. Nearly pure sulfolane (90 mol % and up) has its viscosity again, 5 to 7 % low on 6 points.
  **Note (2026-12-24, D179):** the 10 % is what the solvent adds, not the error of the value. On 49 measured mixtures the value is up to 45 % low (cyclohexane) and 34 % high (ethylbenzene), because the method misses the pure hydrocarbon by as much. The message says so now.
- Polar components in gas conductivity: stays **5 mol %** (coordinator: the first rules, written before any score, allow a warned effect of 5 %). Water is 3.1 % off there, hydrogen sulfide 3.9 % if its true value is twice Chung's: **D177's own 2 % criterion fails**, its stated 1.8 % was too low. The
  message now says up to 4 %.
- A polar compound without a dipole moment (amines, glycol, R134a) is taken with 0 up to 5 mol %, for viscosity and conductivity: at most 0.33 % on five compounds that have one, 0.5 % with an assumed 2 to 3.5 debye. Methyl diethanolamine and sulfolane, without Vc, are left out up to 0.5 mol %.
- Holds as it was: 2 mol % left out of a liquid's conductivity, 0.5 mol % without a parachor (1.7 % at most).

**4. Carbon dioxide in a liquid's conductivity** is left out up to **20 mol %** (2 % in D177), with a warning of up to about 5 %. Kian and Scurto 2017 (doi 10.1021/acs.iecr.7b03513) measured n-hexane, n-decane and n-tetradecane saturated with it at 25, 40 and 55 C; D172's sentence that no such
measurement exists is corrected. On the nine points of n-hexane and n-decane up to 20 mol % the engine is 1.5 % off on average, 3.2 % at worst, PR and SRK alike; the measured effect of carbon dioxide itself there is at most 4.3 %. Chung reaches 10 % and Pedersen 17 % on these and two more points (coordinator's own
code). The compositions are the authors' equation-of-state values, not measured. Nitrogen and the rest keep 2 mol % beside it; no measurement supports more. A phase of only carbon dioxide, nitrogen and methane keeps its own method (D171). Dense gas with 2 to 20 mol % carbon dioxide now takes D171's blend like the
gas without it: 310 K and 150 to 300 bar, no step at 0 or 2 %, 1 % at 20 %. **n-Tetradecane has no conductivity by any method**: no Rice-Teja reference above n-dodecane, no ideal-gas heat capacity.

**5. Densities.** The seven points of an unpublished thesis in V075's data are replaced by published ones, chosen before the engine's error was looked at. The lock of propane + n-decane widens from 2.8 to 5.3 % (one point is 7.1 % off); ethane + n-decane gives way to ethane + n-tetradecane.

**6. Found on the way.** D177 had typed its API source into the generated `data/SOURCES.toml`; the next generation would have dropped it. It is in `generate_compounds.py` now.

**Moved outputs.** 62 conductivities of V077, the natural gases of Lee et al. 1966 denser than their critical volume: they hold more than 2 mol % of carbon dioxide and nitrogen together, and take D171's blend now, as they do without them, instead of Chung alone. PR 0.8 % on average, -2.2 % at most; SRK 1.2 and +4.7 %. **No measurement stands behind either value.**
No other value of the engine in an existing case moves. 23 numbers of V075's propane + n-decane move because its data changed, 24 of ethane + n-decane are gone. New: V080 and V075's ethane + n-tetradecane. V079's 1 mass % methanol is now 0.9 and its liquid with 3 % carbon dioxide has 21 % (one number). Outside the cases: every aqueous phase beside a gas or an
oil, and every liquid with nitrogen.

**Open.** A viscosity method for alcohol, glycol and amine solutions, the first follow-up: a trial (not blind) held on papers it had not seen for methanol, ethanol and monoethanolamine (2.4 to 7.4 %) and failed for propylene glycol (18.5 %) and methyl diethanolamine. Measured tensions of water with
hydrogen sulfide, ethane, propane and natural gas. Carbon dioxide with alkanes is 26 to 43 % too high in surface tension: its parachor or its density.

**Check.** Hash 697bde77afdef2ec to **e29eb929c42022e5**; 593 cases, 14,856 checks, 0 blocking failures. 960 others fail, one more than before: carbon dioxide's limit above.

## D179. Liquid viscosity of alcohols, glycols, amines and sulfolane, pure, mixed and with water (2026-12-24; built by [Opus]; the owner ordered the method; rulings by the M5 coordinator under the owner's delegation; amends D141 Q5, D144, D177 and D178)

The rules for the scores were written before the first score, with two addenda that are **not blind** (below). The six solvents of the database were not fully blind either: a trial of D177 had been read. Ethylene and diethylene glycol,
triethylene glycol and diethanolamine had never been tried and were the blind test of the procedure. Scripts, rules and the full design are outside the repository (`D:\flowstead\support\d179\`).

**Method** (`crates/transport/src/solution_viscosity.rs`; w mass fractions of solvents and water, S = 1 - w_w):

`ln eta = ln eta_w + sum_i w_i [ln eta_i - ln eta_w + w_w sum_k (c_ik + d_ik 300/T)(S - w_w)^k] + 0.0699 S^2 P/100 bar`, `ln eta_i = a_i + b_i/(T - t0_i)`

- Grunberg and Nissan's form with Redlich-Kister terms, on mass fractions; eta_w is the engine's IAPWS value. **Every constant is our own regression, no paper's** (`data/transport/solution-viscosity.csv`). A new solvent is a new row.
- Below 273.16 K water keeps the density of the triple point; where water alone would boil it is the saturated liquid. Both join without a step.
- **One function whatever the phase is called:** an aqueous phase with a solvent in it, and any other liquid of at least 90 mol % solvents and water.
- **(S - w_w), not (w_i - w_w)** (coordinator). With the solvent's own share, one solvent split into two alike changed the result by -16 % (monoethanolamine, 70 mass %), -24 % (methyl diethanolamine) and up to +7 % (ethanol). Now by nothing. For
  one solvent the two are the same, so no score of a pair moves. Not blind.

**Scores: one paper left out at a time**, pure curve, terms and their number refitted without it. Limits: average 5 %, 90 % of points within 10 %, 95 % within 15 %, no paper above 10 %.

| With water | Points, papers | Average | Worst point | Within 10 / 15 % | Worst paper | | With every paper |
|---|---|---|---|---|---|---|---|
| Methanol | 46, 3 | 2.6 % | 8 % | 100 / 100 % | 3.0 % | pass | the same |
| Ethanol | 302, 11 | 2.5 % | 12 % | 99 / 100 % | 5.2 % | pass | the same |
| Propylene glycol | 65, 3 | 4.8 % | 16 % | 92 / 98 % | 8.8 % | pass, one paper left out | 9.0 %, **fails** |
| Monoethanolamine | 390, 15 | 4.4 % | 26 % | **84 / 91 %** | **18.1 %** | **three failed limits** | the same |
| Methyl diethanolamine | 322, 18 | 2.8 % | 19 % | 96 / 99 % | 7.5 % | pass, two papers left out | 4.1 %, a paper 41 % off, **fails** |
| Ethylene glycol (blind) | 199, 6 | 4.0 % | 19 % | 98 / 99 % | 6.6 % | pass, one paper left out | 6.9 %, **fails** |
| Diethylene glycol (blind) | 240, 4 | 2.0 % | 10 % | 100 / 100 % | 2.3 % | pass | the same |
| Diethanolamine (blind) | 102, 5 | 3.2 % | 13 % | 95 / 100 % | 5.9 % | pass | the same |
| Triethylene glycol (blind) | 117, 3 | 30.7 % | 397 % | 21 / 37 % | 86 % | **fails** | the same |

The coordinator's own fit gives the same passes and fails (averages 2.6, 2.3, 3.8, 4.6, 2.8, 3.1, 1.8 and 2.8 % in this order; triethylene glycol not run).
- **Papers left out**, by a comparison of measurements alone: more than 15 % from two or more others at the same states: 10.1016/j.fluid.2014.11.009 (+30 %) and 10.1021/je300628e (-52 %), methyl diethanolamine; 10.1021/je800271e, whose pure ethylene glycol is 20 % low.
  Or contradicting itself: 10.1021/je0340755 (propylene glycol, 125 points) lies 0, -16, -39, -17 and -11 % from the others at its five temperatures at 77 mass %, which no smooth curve does. **That second rule was written after the paper had missed: not blind.** A third
  rule, on stated uncertainties, was tried and withdrawn. 10.1016/j.jct.2016.06.007 was left out on one common state and is back (coordinator); it is 2.5 % off.
- **Monoethanolamine** fails because of 10.1021/acs.jced.8b00070 (18 % off) and 10.1016/j.jct.2004.06.004 (9.5 %); no rule removes them. Built with a warning (coordinator).
- **The trial's failures**, explained: propylene glycol, that paper and mole fractions; methyl diethanolamine, two bad papers and a pure curve extrapolated from too few.
- Pure solvents, unseen papers: 1.7 to 2.7 % (limit 3), at least 97 % of the points within 10 %.
- **Alternatives**, same test: McAllister's four-body form 3.0, 3.7, 7.8, 5.5, 3.7 % (first five rows); Teja and Rice 1981 with one constant 3.6, **13.7**, 10.8, 6.2 %. Their own Table I has water + ethanol 10 to 16 % off. Weiland et al. 1998 and Teng et al. 1994 are paid papers,
  not in hand, and were not tested.

| Other tests | Result | Limit |
|---|---|---|
| Two solvents with water, nothing fitted, 411 points | 5.2 %, worst 20 % (5.1 with the first form) | 10 %, 90 % within 20 %: pass |
| Two solvents without water, 811 points | 25 %, worst 132 % | **failed: refused below 10 mass % water** |
| Solvent with hydrocarbon at any share, 913 points | 22 %, worst 87 % | **failed: refused between 10 and 90 mol %** |
| Up to 10 mol % gas or hydrocarbon in a solvent, taken as 0.3 mPa s, 156 points | 5.5 %, worst 18 % | 10 %: pass, not blind |
| Pressure to 420 bar, 625 points | 1.4 %, worst 9 %; pure solvents rise 4 to 9 % per 100 bar, aqueous amines about 1 % | pass; S^2 not blind |
| Monoethanolamine and methyl diethanolamine fitted to 333 K, at 354 to 364 K | 2.2 and 4.5 % | 10 %: pass |
| Methanol + water, 243 to 273 K, against Melinder's correlation (CoolProp 8.0.0) | 1.1 to 1.5 % | 10 %: pass |
| Propylene glycol, the same | 253 to 263 K **10.8 %** | **failed limit**, given with a warning (coordinator) |
| Ethanol, the same | 12 to 24 % | **failed: refused below 268 K** |
| Methanol, 354 to 373 K, to 400 bar | 8.9 %, worst 15 % | 10 %, none beyond 25 %: given, warned |
| Ethanol, the same | 13.1 % | **failed: refused above 353 K** |

**Ranges** (value; with a warning): methanol 273 to 328 K (243 to 373); ethanol 268 to 328 (to 353); propylene glycol 273 to 450 (from 253); monoethanolamine 293 to 363 (283 to 393); methyl diethanolamine 288 to 363 (278 to 393); sulfolane 298 to 423.
- **Traces.** A solvent of at most 1 mass % takes no value away: outside its range its share of ln(solution / water) is held at the nearest end of it (coordinator: pure water there would step by up to 5.6 %).
- **Sulfolane** with more than 1 mass % water is refused: one paper, to 16 mass %. Pure, it has its own curve now (2.7 % off, before 5 to 7 % low, and only from about 357 K); above 423 K it has no value any more. To 1 mass % in water it counts as water.

**Acid gas.** Monoethanolamine with carbon dioxide: `+ 6.813 z + 18.808 z^2`, z in mol per mol of solvents and water: the form of Karunarathne et al. 2020 (doi 10.3390/fluids5010013) Eq. 13 without its temperature term, our constants; **2.7 % off on 330 points of six papers,
each unseen, worst 14 %**. The effect is 1.55 times at 30 mass % and 0.5 mol/mol, 2.7 at 50 %. Given to 0.55 mol/mol and 50 mass %.
- Carbon dioxide in methyl diethanolamine and in blends raises the viscosity up to 2 times and no measurement in hand gives the loading: refused above z = 0.015, below it left out with a warning (about 10 %). Hydrogen sulfide: at most 4 % in methyl diethanolamine to 1.1 mol/mol (one
  paper), left out and said; in monoethanolamine nothing is measured, refused above z = 0.015.
- **The flash has no amine chemistry**: the loading it finds may be far too low, and with it the viscosity. Every message on a loaded amine says so.

**Conductivity and surface tension** of these solutions stay refused above 1 mass % (D178). The archive would support a surface tension for monoethanolamine (99 points, 5 papers), perhaps methyl diethanolamine (21, 4); a conductivity at most for ethanol (131, 2).

**A new solvent** needs a compound in the database, pure viscosities of two or more papers and viscosities with water of two or more. Constants in hand for three that are not in the database (coordinator: here only): a, b, t0; then c0 d0, c1 d1, ...
- Ethylene glycol: -10.3180, 923.8514, 150; 1.0248 -1.8527, -0.0459 -0.4928. 293 to 450 K. Its pure curve misses the limit of 3 % (3.4).
- Diethylene glycol: -10.1224, 904.9467, 160; 0.7430 -1.3346, 0.6952 -0.2042, -5.1753 6.0913. 293 to 448 K.
- Diethanolamine: -11.5472, 1463.0160, 165; 7.0371 -10.2815. 293 to 353 K, with water measured to 40 mass %.

**For an engineer:** 10 % on viscosity is about 2 % on a turbulent pressure drop, 10 % on a laminar one and 5 % on a film coefficient.

**D178's message corrected** (no number changes): on 49 measured mixtures with up to 10 mol % of alcohol or sulfolane the hydrocarbon method is up to 45 % low (cyclohexane) and 34 % high (ethylbenzene), because it misses the pure hydrocarbon by as much. D178 has a note.

**Moved outputs.** 2 of 31,287 numbers of the existing cases, both of V079: water with 0.9 mass % methanol, 0.8900 to 0.9142 mPa s (+2.7 %: the solution's own value for pure water's), and the count of its states with a viscosity, 1 to 5. No other number moves. New: 4 in V079, 417 in V081 to
V084. Outside the cases: every aqueous phase with an alcohol, glycol or amine in it, and a small hydrocarbon or gas share in a solvent.

**Found on the way, not touched: propylene glycol with water splits in two by the flash** below about 330 K (Peng-Robinson and SRK, k_ij 0 for want of data, D130), where the real pair mixes in all proportions. At 298 K and 50 mass % the stream has two liquids, 58 and 96 mol % water, each with its own viscosity, and not the 5.3 mPa s of the
solution. The messages say that the split may be false. The method is right on the phase it is given.

**Sweep** through the API: five solvents, 0.1 to 100 mass %, their whole ranges in steps of 3 K, 20, 100 and 300 bar, 15,408 states, 978 of them split in two (969 of propylene glycol): every one-phase state has a value, none rises with temperature, no step at 273.15 K, at 1 mass % or where the aqueous phase loses its name.

**Open.** Weiland et al. 1998 (doi 10.1021/je9702044) for carbon dioxide in methyl diethanolamine and blends; a second paper on sulfolane + water; a third on triethylene glycol + water. The hydrocarbon method on pure cyclic and aromatic liquids (43 % low to 44 % high).

**Check.** Hash e29eb929c42022e5 to **47ad3a6c8d1ba93b**; 603 cases, 14,882 checks, 0 blocking failures. 961 others fail, one more than before: monoethanolamine's limit above. `tools/check-local.sh` runs the tests of `fs-transport` on wasm32 too now.

## D180. Ethylene, diethylene and triethylene glycol enter the database; propylene glycol with water is one liquid (2026-12-24; built by [Opus]; rulings by the M5 coordinator under the owner's delegation; amends D66, D76, D86, D88, D130 and D179)

Rules and limits were written before the first score, with five addenda; the first and the fifth (triethylene glycol) and the third (gases) are **not blind**. Rules, scripts and the full design are outside the repository (`D:\flowstead\support\d180\`).

**Gas drying with triethylene glycol is not for final design.** Against 59 measured states of two natural gases dried by it (Qvistgaard et al. 2023; 15 to 40 C, 60 to 125 bar), water in the gas, average error and bias:

| Water in the glycol | States | Error (bias) |
|---|---|---|
| All | 59 | 9.2 % (-1.0) |
| 5 mass % | 43 | 6.4 % (+4.8) |
| 2 mass % | 8 | 9.7 % (-9.7) |
| 1 mass % | 8 | **23.6 % (-23.6)**, 33 % at worst |

**Above 98 mass % glycol the engine's gas is about 25 % too dry, the unsafe side:** a real unit would miss a specification that the engine shows as met. Dew point 1.3 K off on average, 5.5 K at worst (**limit 4 K, failed**).
**Why it is driest at 1 mass % is not known.** Every model compared, with whatever k_ij, is relatively driest there, so the cause is common: either the cubic form, or the measured gas itself (eight states, repeats 11 to 17 % apart at 60 bar). The k_ij was not bent to fit it.
HYSYS was run on the same states as a reference only (D25): a user of its Glycol package sees wetter gas and a higher dew point here, and the measurement is on the engine's side.

**Constants**

| | Tc, K | pc, MPa | omega | Source |
|---|---|---|---|---|
| Ethylene glycol | 720 +-10 | 8 +-2 | 0.5007 | IUPAC Part 7 |
| Diethylene glycol | 753 +-11 | 4.83 +-0.19 | 0.5640 | Nikitin 2018 |
| Triethylene glycol | 788 +-12 | 3.57 +-0.14 | 0.6484 | Nikitin 2018 |

- **Q1:** Nikitin 2018 in place of IUPAC for two of them: later, more certain in both values, inside IUPAC's range. All three decompose near Tc.
- omega is ours, by its definition from measured vapour pressures (`data/tools/d180_glycols.py`). For ethylene and diethylene glycol 0.7 Tc lies above the vapour pressures: extrapolated.
- **Q6:** ideal-gas Cp of ethylene glycol from Chao et al. 1986; the other two **estimated** by additivity (3.0 to 3.7 % high on ethanol). Yeh 1994 is 6 to 8 % lower for ethylene glycol.
- Heat of formation and entropy: HYSYS batch 2, as D66 ruled for compounds that enter later. **No critical volume: a gap**, so gas viscosity and conductivity stay refused. No parachor: no surface tension.

**Vapour pressure and the alpha function (Q2, with change 1).** Peng-Robinson misses the limit of 5 % for ethylene glycol (18 %) and diethylene glycol (18 %); triethylene glycol meets it (3.8 %), but is 78 % off below 1 kPa. **Diethylene glycol alone** gets one more
constant in sqrt(alpha): `k1 (1 - Tr)(0.7 - Tr)`, of the form of Stryjek and Vera 1986, k1 0.2721 (PR), 0.2534 (PR78), 0.2000 (SRK): 3.5 %. That form stops at Tc with a slope, and the enthalpy would jump there (560 J/mol at 40 bar). Above Tc it goes on
as `k1 u (0.3 + (1 + 0.3 g) u) exp(-g u)`, u = Tr - 1, **g = 4, our choice, no source**: alpha, its slope and its second derivative have no step, and alpha stays positive and falls. Test: enthalpy, entropy and Cp across Tc at 20, 40 and 80 bar, and PH and PS flashes that land there.

Rejected: the same constant k1 for ethylene glycol (0.2069: vapour pressure 2.8 %, but the water activity then misses its limit, 0.028 against 0.02, and Cp goes from 3.9 to 12.6 % off) and for triethylene glycol (0.0752: 2.9 %, and with the first water k_ij a dried gas 8 to 11 % too wet
instead of 10 to 13): it meets the vapour-pressure limit without it, and the rule written beforehand opens the alternative only where that limit is missed.

**With water** (Peng-Robinson; D130's standard: bubble temperature 1.0 K, y 0.02, water activity 0.02, no false split)

| | k_ij | On data the fit had not seen | Verdict |
|---|---|---|---|
| Ethylene glycol | -0.00820 - 22.172/T | bubble T 0.87 K (three papers), y 0.017, water activity 0.008 | meets all |
| Diethylene glycol | -0.1560 | 0.87 and 0.90 K, **one paper**, other pressures | meets, one paper |
| Triethylene glycol | -0.1364 - 35.09/T | 8.6 % on a source left out, pooled over six; all fitted: bubble T 1.76 K, water activity 0.024, infinite dilution 5.7 and 10.2 % | **fails three limits**, shipped below the standard |
| Propylene glycol | -0.10762 + 1.4125e-4 T | water activity 0.010 at 298 K, 0.015 at freezing points | meets all (Q4) |

- With k = 0 all four split falsely (24, 48, 40 and 27 of 72 states, to 320, 480, 480 and 330 K); now none does, 864 states each. Propylene glycol leaves the D88 warning.
- **Triethylene glycol (Q3, replaced on 2026-12-25; not blind).** The first ruling was the constant -0.2399, fitted to bubble points alone. When a measured dried gas came to hand, each of six sources (that gas, Herskowitz, Parrish, Bestani, Chouireb, Aniya above 30 mol % water) was left out in turn,
  equal weights: the constant is 10.6 % off on average (RMS 14.2), k0 + k1 T 8.8 (12.4), **k0 + k2/T 8.6 (12.1)**; the dried gas when left out 17.1, 9.0 and 9.0 %. No fit splits. The lowest is shipped, fitted to all six. The heat of mixing, fitted to nothing, now has the right sign (-1.1 kJ/mol, measured -1.8).
  Its price: bubble pressures 4.6 and 7.9 % off (Chouireb, Aniya) instead of 3.1 and 5.2.
- **Correction (2026-12-25).** The first design rejected a k0 + k1 T fitted to the water activity because it split the liquid at 260 to 270 K. It does not: the script judged trial phases that had not converged (found by D181). Every count was repeated without iteration, by the lower
  convex hull of the Gibbs energy of mixing, and agrees with the engine's own flash. One verdict changed, that one; the cases V086 to V089 always used the engine's flash.
- Failed and recorded: the paper named beforehand for the triethylene glycol fit (Mostafazadeh 2009) contradicts five others and was dropped. The heat of mixing of diethylene glycol with water comes out near zero, measured -1.2 kJ/mol.
- The same k_ij are used with SRK, as for every water pair: no false split, bubble temperatures 1.6 to 3 K off.

**Gases (Q8, with change 3).** Limit 15 % on unseen data.

| In | Meets it | Below it, shipped with a warning | Stays 0 |
|---|---|---|---|
| Ethylene glycol | H2S 0.0781 | CH4 0.108 (16 %), CO2 0.0966 (34 %), C2H6 0.1365 (57 %) | the rest |
| Diethylene glycol | | C2H6 0.1687 (41 %) | CO2, the rest |
| Triethylene glycol | H2S 0 (9 %), CO2 0.0957 (14 %), **CH4, C2H6 and C3H8 0.208** (one value; 5 % on a second natural gas) | | the rest |
| Propylene glycol | CH4 0.0669 (12 %), H2S 0.0347 (3 %) | CO2 0.0617 (31 %) | the rest |

- **The middle column was ruled after the scores.** The limit failed; k = 0 is 1.4 to 4.4 times too high, and each value beats it on every set left out.
- CO2 in diethylene glycol stays 0 (about twice too high at 303 K, warned): solubility at one temperature only, and a fitted 0.083 takes two unseen papers on the gas phase from 12 and 23 % to 63 and 67 %.
- With k = 0 the natural gas dissolved in triethylene glycol was 151 to 169 % too high, and with the constant water k_ij the water in the gas was 30 % too high, with them 15 %: the k_ij of the gases matter for drying.
- **Benzene, toluene and ethylbenzene: no value.** None fits both dilute and two-liquid data; the activity is up to 97 % too low. Not usable for emissions.
- **Glycol lost to the gas is far too high:** ethylene glycol about 5 times, triethylene glycol 1.5 times (methane, one paper) to 7 times (natural gas at 125 bar). Water in methane above aqueous ethylene glycol: 11.5 % (limit 10 %, **failed**).

**Liquid heat capacity** (limit 5 %): ethylene glycol 3.8 %, with water 5.5 % (**failed**); diethylene glycol 3.5 and 1.6 %; triethylene glycol 10.5 and 10.0 % too low (**failed**, warned).

**Liquid density (Q7).** V* of the three new glycols from one measured density at 298.15 K (D169): 1109.88, 1113.03 and 1119.66 kg/m3; the constants of Hankinson and Thomson's own Table 6 are 8 to 19 % off. With water COSTALD's mixing rule fails (ethylene glycol 2.2 % on average, 5.8 % at worst; limits 2 and 4).
**For these three and propylene glycol the volume of the water is added to that of the rest**, each by the same method on its own (`water_added`, `density.rs`):

| Error at 1 atm | Points | Mixing rule | Water's volume added |
|---|---|---|---|
| Ethylene glycol + water | 565 | 2.2 %, worst 5.8 | **0.6 %, 3.1** |
| Diethylene glycol + water | 533 | 1.7 %, 5.0 | **0.9 %, 2.9** |
| Triethylene glycol + water | 718 | 1.2 %, 3.9 | **0.8 %, 2.2** |
| Propylene glycol + water | 455 | 3.3 %, 7.6 | **1.2 %, 3.7** |

- The water's volume is COSTALD's own for pure water, not IAPWS's: that is 1.0 % denser than water at 298 K, but the sum is as good, and it joins the plain rule without a step where the water or the glycol goes to nothing. Beside another solvent the rule counts by the glycol's share of what is not water;
  it fades out from 0.90 to 0.95 of water's critical temperature. Tests: water to 1 and to 0, glycol to 0 beside methanol, two glycols together, half water, the fade.
- Pure, to 1000 bar: 0.4 to 1.1 % on average. At 60 F the four are within 0.25 % of the measured densities, so none needs an entry in D191's table.

**Viscosity.** Ethylene and diethylene glycol take D179's constants (4.0 and 2.0 % on unseen papers). **Triethylene glycol stays refused:** Neerup and Fosbol 2025 (doi 10.1007/s10953-025-01486-9, open) could be the third set it needs, but the publisher's site answered 503 on every try of
2026-12-24. A blend with monoethanolamine and a little carbon dioxide got two messages that contradicted each other; now one, the value unchanged.

**Warnings** (`crates/flash/src/glycol_warnings.rs`), one per cause, each with its size, at the level of a warning in the result. (The older ones of the water pairs, D88, D130, D131 and D134, reach the user as information only: not changed here.) HYSYS marks propylene glycol and diethanolamine "not recommended" with PR and says nothing of the other three. Hydrates stay refused for every inhibitor but methanol.

**Diethanolamine waits (Q5):** no open measured critical pressure; estimates of it were 1 to 22 % off on known compounds. Wanted: 10.1016/j.fluid.2025.114343. In hand for that step: Tc 736.5 K and critical density 3.3 mol/dm3 (Kortmann's equation, Herrig 2018 Table 6.1), and points with water read from
Herrig's Figures 6.57 and 6.58: k near -0.19, 0.5 K off at 373 K, +8.8 K at 473 K, -12.7 K at 6.7 kPa, no false split.

**Moved outputs: 39 of the 32,618 of main 2928c2f.** None disappeared; 2,134 are new (V085 to V093, and 8 of V075).

- V005 (1): counts the compounds with a Cp, 47 to 50. V019 (11) and V020 (7) draw random mixtures from the whole database, so three more compounds change every draw. Accepted by the coordinator.
- **V019 failed on one of its new 1500 states**, isobutene + 1-butene at 123 K, no glycol in it: rounding noise, not a wrong derivative. The allowance for the rounding of ln phi was 16 ulp of 1; by D46's own rule it is 16 ulp of the size of the term, here 15.6.
  Corrected (coordinator's ruling), no limit changed; the symmetry check gets the same allowance without the 1/(2h) of a quotient. One verdict of 1500 changes. The state is now checked against 60-digit values. Planted errors are still caught: 1e-5 in d ln phi / dn, and an asymmetry of 1e-9.
- V075, propylene glycol + water (20): with the false split gone all six points have a density. **The old lock of 1.2 % rested on two of the six**, because the false split hid the other four; COSTALD's mixing rule gives 2.49 % on all six, water's volume added 0.97 %. The new lock is 1.5 %, by V075's own rule.

**Open.** Neerup 2025. Papers asked for: Steele 2002, Jou 1987, Parrish 1986, Bestani and Shing 1989, Horstmann 2002. Neumann et al. 2022 gives methyl diethanolamine a critical volume and an ideal-gas Cp, two gaps of a shipped compound.

**Check.** Hash 70a6d29b0a62f61e to **eb9bc16abe4202be**; 664 cases, 15,329 checks, 0 blocking failures. 972 others fail, 9 more than before: the failed limits above.
## D181. Design of three property packages, CPA, GERG-2008 and Lee-Kesler-Plöcker, brought forward from milestone 8 (2026-12-24, approved by the owner 2026-12-25; designed by [Opus]; plan only; rulings by the M5 coordinator under the owner's approval, the interface agreed with the M6 coordinator)

The owner wanted these packages now instead of in milestone 8, and approved the design ("Approve the design", 2026-12-25). The design is `docs/PACKAGES-DESIGN.md`. No code; no number moves.

**What it decides**
- **Interface.** No second interface above the flashes. The three packages reach the unit operations through the implementation of `Fluid` that M6-1B builds (`EosFluid`); below it one trait, `PropertyPackage` in `crates/thermo`, replaces `&CubicPackage` in the energy, volume, stream and water functions of `crates/flash`. PR and SRK keep every bit.
- **CPA**: SRK with association and the simplified radial distribution function. Compounds that do not associate keep the engine's SRK constants, so CPA without water, alcohols, glycols or amines is SRK to the last bit; k_ij are our own.
- **GERG-2008**: its 21 compounds; 34 of our 55 and every hypothetical are refused by name, with no silent lumping.
- **Lee-Kesler-Plöcker**: both reference fluids always on the same side, vapour or liquid. No critical point, no water.
- **One ideal gas**, the engine's, for every package.

**Result against Peng-Robinson, on data neither was fitted to**
- CPA is better for gases and hydrocarbons dissolved in water (CO2 3.9 % off against 97 %, H2S 12.7 against 69 %, benzene 11.8 against 99 %), for methanol (Elliott's rule, k -0.09 as published: water activity coefficient 0.002 off against 0.032; it passes D134's standard, which no form of PR did), for ethanol, and for ethylene glycol lost to the gas (8 to 21 % off against about 5 times).
- **For drying gas with TEG, Peng-Robinson is the better package.** Measured water in gas over TEG (Qvistgaard 2023, 59 states, 60 to 125 bar): Peng-Robinson 13 to 17 % off when these data are left out of its fit, the best published CPA set 41 and 55 % (its authors' own figures), too dry; the limit is 10 %. On five sources of the liquid alone the two are equal (14.5 against 14.4 to 14.7 %). Our own CPA sets are not scored on the gas yet: the first TEG job of D185, with six sources and both models.
- Ethylene, diethylene and propylene glycol with water: equal, both pass.
- Failed limits are listed in section 8 of the design.
- Lee-Kesler-Plöcker: natural gas Z 0.20 % off the reference (PR 1.90 %).

**Checked by the coordinator** with a CPA of its own that codes only F(T, V, n) and takes P and ln phi from numerical derivatives: TEG with k -0.211 (CR-1), water activity 6.1 and 3.5 % off, infinite dilution 32.4 and 40.7 % low; MEG (Elliott, -0.1155) water activity 0.0124 off; CO2 in water 0.0204 at 323 K and 100 bar. Lee-Kesler-Plöcker Z of the natural gas 0.20 %, worst 0.73 %; two other gases 0.24 and 0.32 %.

**Rulings on the design's questions**
- Hydrocarbons in CPA: the engine's constants as the default. The first job of D185 scores the published fitted constants (Kontogeorgis 2006, Part 1, Table A2) against them.
- Published constants ship only when read in an original paper. Met on 2026-12-25 for water, methanol, ethanol and the glycols.
- TEG in CPA: not as a dehydration package. It ships "below the standard", and its message points to Peng-Robinson for TEG drying.
- CO2 (gas side), MEA, cyclohexane, m-xylene, decane and the alkanes in water miss a limit: "below the standard" with a warning (D131, rule 3). Aromatics in TEG are refused for emissions.
- The app's "Peng-Robinson / Lee-Kesler (PR/LK)" stays refused: it is another method.
- Hydrates with CPA: a separate later task. No HYSYS run of CPA now.
- **Open, the owner's decision:** whether GERG-2008 gives the bubble and dew points of every stream (`saturationFor` null, as approved) or only when asked, with times measured in the engine (D189).

**The original papers (2026-12-25)**, read from page images: Kontogeorgis 1999, Derawi 2003 (glycols with water), Kontogeorgis 2006 Parts 1 and 2, Avlund 2008, Qvistgaard 2023.
- Our fits agree with the published k_ij: MEG -0.1155 (printed -0.115, Elliott), DEG -0.1153 (printed -0.115, CR-1). Propylene glycol with water is in none of them.
- **Corrected:** the first score of methanol joined k -0.094 with Elliott's rule. The paper prints -0.094 for CR-1 at 298 K. Published pairings on the same test: Elliott -0.09 passes (0.53 K, y 0.011, gamma_w 0.0018) and is taken; CR-1 -0.094 fails (1.71 K, y 0.024).
- Ethanol: our own set stays; on the unseen paper 0.28 K against 0.62 K with the published set.
- TEG's k -0.211 was fitted by its authors to the activities at 297.6 K, so its 6 % there is a fit.
- Avlund 2008 gives sets for MEA, DEA and MDEA with their k with water: D185 scores them; for MEA against our own. Qvistgaard 2023, Table 2, gives k of water and TEG with the gases: scored in D185 against our own fits.
- With the published methanol k, the estimate for hydrates with 10 wt % methanol and H2S is 1.01 K, over the limit of 1.0.

**Tasks:** D182 CPA model, D183 Lee-Kesler-Plöcker model, D184 GERG-2008 model, D185 CPA data, D186 the interface (merges after M6-2), D187 CPA, D188 Lee-Kesler-Plöcker and D189 GERG-2008 in the engine. Cases V095 to V099 and V200 to V219. A package's name enters the contract only with the package.

**Found on the way**
- Plöcker's Table A-I prints d1 of the simple fluid as 0.155428e-4; Lee and Kesler's 0.155488e-4 is right (their own tables reproduce with it).
- CoolProp 8.0.0 does not contain GERG-2008's own pure equations: it checks to about 1e-4; the exact check is NIST's test point.
- In water with glycol, plain substitution in the stability test swings for ever between two states. An unconverged trial must be an error, never a split.

## D182. The CPA kernel: SRK with hydrogen bonds, in the crate only (task K1; 2026-12-25; built by [Opus]; design D181 approved by the owner; rulings by the M5 coordinator)

**Status.** `fs_thermo::cpa::CpaEos`: the equation, all first and second derivatives, site fractions and volume roots, behind the existing `ThermoModel`. **No package, no contract, no data file, no output changes: the hash is main's, eb9bc16abe4202be (664 cases), confirmed by the one full check together with D183; before the merges it was measured unchanged against main's 47ad3a6c8d1ba93b (603 cases).** Method: `docs/THERMO-DESIGN.md` 1.7. The code was written new, from the equations.

**What it holds**
- SRK plus association in the simplified form, g = 1 / (1 - 1.9 eta). Sets of the 1996 form or of Peng-Robinson CPA do not belong in it.
- Schemes 2B and 4C, and one solvating site **with its kind** (ruling of the coordinator): carbon dioxide and hydrogen sulfide bond to the lone pairs (acceptors) of water, alcohols and glycols, an aromatic ring, which gives electrons, to their hydrogens (donors). So the two do not take each other's sites. Rules CR-1 and Elliott, or a solvation beta, stored with the k_ij of the pair. **A pair that can bond and has no rule is an error**, not a default.
- With nothing that can bond, the engine's SRK alone runs. An absent compound (x = 0) that would bond to a present one, as water in carbon dioxide, gets the value a trace of it has; the present compounds keep SRK's bits.
- Site fractions or a volume that do not converge are an error (`InvalidInput` with its own text: a variant of its own in `ThermoError` is left to step P1).

**Results.** The limits were fixed before the first run (D181 and the task).

| Test | Result | Limit | |
|---|---|---|---|
| No association: every method against the engine's SRK, 2,000 states, 3 root choices | 0 bits differ | 0 | met |
| F against an independent F, 900 states | 3.4e-13 | - | |
| First derivatives of F against differences of the independent F | 5.4e-11 | 1e-8 | met |
| Second derivatives against differences of the first | 3.0e-7, rounding of the quotient in a thin gas | 1e-6 | met |
| Derivatives of ln phi and v at T, P, 1,800 states | 1.6e-8, the rounding of ln phi (16 ulp) allowed for | 1e-6 | met |
| Gibbs-Duhem; homogeneity of F | 1.5e-13; 2.8e-11 | 1e-10 | met |
| 11,200 site fractions against a solution in twice the precision, solvating compounds included | 8.1e-15 relative | 1e-12 | met |
| Volume roots, 10,000 random states, 3,549 of them with three roots, against a scan with bisection | none missed, none extra; 3.4e-14 | none missed | met |
| Water, methanol, MEG, TEG with a solvating compound, 1,920 states: site of one kind against the other | 1.4e-14 on ln phi and v; 1.4e-13 on derivatives | 1e-12; 1e-10 | met |
| Water + benzene + carbon dioxide, liquid, 323 K, 100 bar: site fractions against a solution in twice the precision | 4.4e-16 | 1e-12 | met |
| The same: neither takes the other's sites | free share of CO2 0.6441, and 0.6732 when benzene has no site; of benzene 0.6451 and 0.6742 (both of one kind: CO2 0.7027) | does not rise | met |
| Derawi 2003, Table 5: vapour pressure MEG, DEG, TEG | 0.91, 1.85, 3.02 % (printed 0.90, 1.77, 3.04) | 0.5 points | met |
| **The same, propylene glycol** | **1.89 % (printed 4.78)** | 0.5 points | **failed**, as D181 recorded; the print contradicts itself (D185) |
| Table 5: density MEG, PG, DEG, TEG | 1.58, 1.51, 1.59, 1.61 % (printed 1.58, 1.50, 1.58, 1.61) | 0.3 points | met |
| Table 6: heptane in MEG, DEG, TEG | 908.5, 121.6, 68.1 (printed 922, 123, 69) | 5 % | met |
| **Derawi 2003 (glycol + water), Tables 3 and 4**, dP: methanol 333.15 K, CR-1 k -0.055 and 0; Elliott -0.088 and 0 | 0.54, 7.73; 0.75, 13.73 % (printed 0.57, 7.66; 0.72, 13.65); 100 dy within 0.01 | 0.5 points; 5 % for k = 0; 100 dy 0.1 | met |
| TEG 332.6 K: CR-1 k -0.201 and 0; Elliott -0.337 and 0 | 3.78, 53.64; 10.33, 106.50 % (3.77, 53.56; 10.35, 106.39) | the same | met |
| TEG 297.6 K, CR-1 k -0.211 | 6.02 % (5.62) | the same | met |
| **TEG 297.6 K: CR-1 k 0; Elliott -0.372 and 0** | **75.51; 14.20, 190.01 % (70.25; 13.64, 170.03)** | the same | **failed**; one point is missing in the print (D185) |
| Kontogeorgis 2006, Table A1, monomer Tc, Pc, m of 14 compounds | 13 inside the rounding of the printed inputs | all | |
| **The same, pentanol** | **577.49 K, 42.711 bar, 0.92246 (577.32, 42.674, 0.92220)** | | **failed**; b is printed cut off (D185) |
| The coordinator's own program, with its inputs (water of the thesis): TEG + water, activity at 298, 333 K; infinite dilution, two sources | 6.05, 3.47 %; 32.43, 40.69 % low (6.1, 3.5; 32.4, 40.7) | last digit | met |
| MEG + water, activity; CO2 in water at 323.15 K, 100 bar | 0.01243; 0.02039 (0.0124; 0.0204) | last digit | met |
| The same with the first-hand water | 6.04, 3.45; 32.45, 40.70; 0.01239; **0.02054** | not judged | |
| Stability of TEG + water and MEG + water, 250 to 480 K, 5,850 feeds each | no split; every trial converged | none | met |
| The same feeds in part, trials stopped early on purpose: 942 unconverged | none counted as a split | none | met |
| PT flash, 192 states, one to three phases, `fs-flash` unchanged | ln f 5.7e-11 | 1e-9 | met |
| Bubble and dew points, four mixtures, `fs-flash` unchanged | ln f 2.8e-11 | 1e-9 | met |

**The failures.** TEG at 297.6 K: the four differences, times 24 points, are 10, 126, 13 and 480, near what one measured point at x_water 0.33 adds (11, 122, 15, 473), as if the paper had counted it as zero; not proved. The points (Herskowitz 1984) are smooth, and 332.6 K agrees. Pentanol: its printed Pc and Tc need b = 0.09745, which the paper's Table 4 prints as 0.0974, cut off and not rounded, as it does with methanol (0.030978 as 0.0309).

The agreement with the coordinator's program is a check of the code. The same rows say what D181 said of the model: for TEG with water it is **not** good (water at infinite dilution a third too low).

**Speed**, ln phi with the choice between both roots, 320 K and 50 bar, this computer while other work ran, against the engine's SRK in the same run:

| Compounds | Engine's SRK | CPA, none associating | One | Two | Three |
|---|---|---|---|---|---|
| 3 | 1.25 us | 1.35 | 12.6 (10 times) | 22.2 (18) | 22.0 (18) |
| 10 | 3.92 | 3.87 | 9.8 (2.5) | 17.0 (4.3) | 26.4 (6.7) |
| 3, with derivatives | - | 3.85 | 18.8 | 31.9 | 35.5 |
| 10, with derivatives | - | 9.19 | 19.0 | 35.7 | 45.0 |

Noted by the coordinator: 18 times SRK for three compounds. D181's limit of 8 is one of a PT flash and is judged in step P3a.

**Where the time goes** (measured apart; three compounds, then ten): the volume roots 80 to 88 %, then 50 to 77 %; the strengths at T 4 to 8 %; the SRK sums 3 to 5 %, then 11 to 27 %. Both roots together take 6 to 13 volume steps, each with a solution of the site fractions (2 to 4 second-order steps with more than one associating compound, the closed form with one). The derivatives are apart: 6 to 19 us on top. The two cheapest improvements, **not done, their gain not measured**:
1. Work arrays kept through one call. Each volume step now allocates about six small vectors; with one associating compound, where the fractions are a closed form, a step still costs 0.8 us.
2. A loose tolerance for the site fractions while the volume is still far off, and the full one at the last step only: probably one second-order step less per volume step.

**Found on the way**
- **An unconverged stability trial** counts in the engine as proof of a split when its tangent plane distance is below -1e-6 (THERMO-DESIGN 7.5, D59). Ruled right by the coordinator, and unchanged: a negative distance, computed with the model's own ln phi at the trial's composition, proves the feed unstable at **any** composition, converged or not. The false splits of D181's scripts came from judging by `1 - sum W`, which is the distance only at a stationary point. Here every trial converged, and 942 stopped early on purpose gave no false split.
- The first run of the difference tests failed on the test's side: steps too long next to a limit of stability, and the reference's F losing digits in a thin gas. Step choice and reference were corrected, no limit was.

**Sources**, all read from page images: water and methanol, Kontogeorgis et al. 1999, Table 1 (they replace the second-hand values of D181, which now only repeat the coordinator's check); glycols, Derawi et al. 2003 (*Fluid Phase Equilib.* 209, 163), Table 5; the Tc of each set, Kontogeorgis et al. 2006, Table A1 (water 647.29 K); the equation, Derawi et al. 2003 (*Ind. Eng. Chem. Res.* 42, 1470), Eqs. 4 to 9. They stand as test inputs only. The infinite-dilution values of Parrish and Bestani were read from a figure (D180). Michelsen and Hendriks 2001 was not in hand: the derivatives were derived here.

**Methanol + water.** Two pairings are published: Elliott with -0.09, 298 to 523 K (Kontogeorgis et al. 2006, Part 2, Table 2), which `docs/PACKAGES-DESIGN.md` adopts and the test sets use, and CR-1 with -0.094 at 298 K (Derawi 2003, Table 3). Derawi's tables also confirm D181's own fits: MEG Elliott -0.115 (own -0.1155), DEG CR-1 -0.115 (own -0.1153).

**Settled in D185:** the TEG rows at 297.6 K, pentanol and propylene glycol are faults of the print.

**Open.** The design's refusal below 200 K and its warnings belong to the package (P3a), not to the kernel.

**Check.** `fs-thermo` tests and the CPA tests of `fs-flash` in debug and release, library tests of `fs-thermo` on wasm32-wasip1, clippy of both crates; the 603 validation cases gave the hash of main of that day on x86_64. `tools/check-local.sh` waits for the coordinator. In debug the difference tests take a quarter of their states (time).

## D183. The Lee-Kesler-Plocker model, pure kernel (task K2 of D181; 2026-12-25; built by [Opus]; design approved by the owner; rulings by the M5 coordinator)

**Status: a model without a user.** `crates/thermo/src/lkp/` implements `ThermoModel`; no package name, flash, contract or output uses it. The trait did not change. Hash unchanged (eb9bc16abe4202be, that of D180).

**What it is.** Lee and Kesler 1975 (Eq. 2 to 16, Table 1) with the mixing rules of Plocker, Knapp and Prausnitz 1978 (Eq. 9 to 14), written from the page images. v_c = (0.2905 - 0.085 omega) R Tc / pc. d1 of the simple fluid is 0.155488e-4; Plocker's Table A-I misprints it. Equations: THERMO-DESIGN 6A.

**Choices**
- **Roots.** Both fluids on the vapour side or both on the liquid side; of two sides the lower Gibbs energy. Below Tr 1 Newton's method starts at the outer end of each branch, where the isotherm is concave (gas) or convex (liquid), so it either finds the root or proves there is none. Below about Tr 0.5 both equations have **a false stable branch** between gas and liquid; it is excluded by density. Checked against a scan, 40,000 states of each fluid and side.
- **A missing side is reported** (`LkpEos::sides`, `n_roots` 1). An evaluation that asks for it gets the other side, as a cubic with one root answers. Where the two fluids share no side (a gap in pressure of at most 0.16 %, between Tr 0.9956 and 1; Pr 0.9850 to 0.9866 at Tr 0.998) it is an error and stays one (ruling 6).
- **Hydrogen and helium** take the effective constants of Gunn, Chueh and Prausnitz 1966 and, as that paper says (pp. 937, 938), acentric factor 0. h, s, Cp include dTc/dT (their Eq. 7). The cubic does neither, for HYSYS parity (D75).
- **Cv** follows from Cp and the model's own volume, not from Eq. 13 mixed between the fluids, which would contradict Cp and the volume.
- **K_ij.** Table I: 142 pairs, typed twice, no difference. **Every other pair is an error that names it**, unless one of these estimates holds or the caller gives a value (ruling 1); an estimate is named in a warning of the state.

| Pair not in Table I | Source | Drawn to a ratio of Tc vc of | Reading error; Table I about the curve | Refused beyond it |
|---|---|---|---|---|
| two hydrocarbons | Figure 10 | 20 | 0.004; 0.010 (standard deviation), 0.06 at worst | methane with n-undecane (21.9) and heavier |
| nitrogen + hydrocarbon | Figure 11 | 20 | 0.004; 0.014 at worst | n-heptane, ethylbenzene, xylenes (20.6 to 21) and heavier |
| carbon dioxide + hydrocarbon | Figure 12, dashed from n-decane (13.3) | 20 | 0.004; 0.05 at worst | n-tetradecane and heavier |
| hydrogen + hydrocarbon | Figure 13 (ratio with hydrogen's classical constants) | 109 | 0.008; 0.064 at worst | n-octane and heavier |
| hydrogen sulfide + hydrocarbon | carbon dioxide's value, Table I or Figure 12, as Plocker et al. advise (p. 328) | as Figure 12 | - | as carbon dioxide |

  Still refused: hydrogen sulfide with hydrogen, and any other pair of gases Table I lacks.
- **Refused by name:** water, alcohols, glycols, amines, sulfolane, ammonia. **Range:** `state_notes` refuses a final state outside Tr 0.3 to 4 or Pr above 10; an evaluation does not, because a search may pass there (D181, interface, item 7). Warned: omega of the mixture above 0.6; Tr 0.96 to 1.04 with Pr 0.7 to 1.4.
- **No F(T, V, n):** `pressure` and `helmholtz` are errors that name the package. The errors use `InvalidInput`; `NotAvailable` comes with step P1.
- **`covolume`** cannot return an error in the trait, so it gives 0.0778 R Tc / pc at the pseudo-critical constants, only a scale (ruling 2). Its readers:
  - `pt::looseness` (`pt.rs`, `multiphase.rs`, `saturation.rs`, `stream.rs`, `free_water.rs`, `free_water_flash.rs`): compares v / b of two phases to tell the gas. **A scale is enough**; at every bubble point the tests solve, the vapour has the larger ratio.
  - `gas_or_liquid.rs`: the end (100 b) and the start (b / 0.95) of an expansion. This does read a volume, but the expansion needs `helmholtz`, which refuses, so no result of this model depends on it.
  - `dense.rs`: takes a `CubicEos`, never this model.

**Check** (`crates/thermo/tests/lkp.rs`; limits fixed before the first run)

| Test | Result | Limit | |
|---|---|---|---|
| Tables 5 to 7, 240 values | 238 within one unit; the critical point misses (Z 0.2918 for 0.2901, H 2.574 for 2.584) | one unit, but for that point | met |
| Tables 8 to 14, 420 values (Tr 0.30, 0.70, 1.30, 2.00) | 353 within one unit, 67 not | one unit | **failed**; the print is at fault, D230 |
| ln phi_i; h; s; Cp against numerical derivatives | 4e-11; 5e-12; 4e-12; 2e-11 | 1e-7 | met |
| Derivatives of ln phi by T, P, n; of v | 3e-11, 3e-12, 9e-11; 5e-12 | 1e-7 | met |
| sum x_i ln phi_i; Gibbs-Duhem | 3e-15; 8e-15 | 1e-10; 1e-9 | met |
| Order of compounds; two halves | 4e-15; 0 | 1e-12; 1e-10 | met |
| Z of natural gas against CoolProp, 16 states | 0.20 % on average, 0.73 % at worst (Peng-Robinson 2.06, 4.98) | as D181 found | met |
| **Measured bubble points**, 41 binaries, 57 papers from 2003 on | **6.5 %** on 485 points both models solve; Peng-Robinson 5.4 % | 5 % | **failed**; 5.4 % since D230, still failed |
| Hydrogen at 125 K, 15 to 150 atm (own check) | 0.1 to 0.7 %; 1.4 % at 150 atm | 1 % | **failed** at 150 atm; cause in D230 |
| Estimated pairs, 12 binaries with measured points | 5 within 10 %, 7 within 20 %, none above | ruling 1 | see below |

- **The 67 table values** (checked on the coordinator's order): deviation terms and heat capacities, 55 of the cold liquid at Tr 0.30, at most 0.9 % off. **The first guess, a volume not converged in 1975, is wrong:** no single error of the reference fluid's volume brings h, s, ln phi and Cp of any missed state at Tr 0.30 up to Pr 3 within the limit, at Pr 3 the printed Z allows an error of 5e-5 only, and the simple fluid's own h and s (Tables 7 and 9) reproduce.
  **The printed tables contradict each other instead.** At Tr 0.30, d(ln f/P)/d(ln P) = Z - 1 turns the printed Z1 into log(f/P)1; the printed log(f/P)1 leave that line by 2.9 to 3.9 units between Pr 0.4 and 3 (0.9 to 1.6 below Pr 0.4, 0.3 to 0.6 from Pr 5), ours by 0.5 units everywhere (a test). Printed h1, s1 and log(f/P)1 fit each other, so h1 and s1 carry the same fault. No error was found on our side: the derivatives agree with numerical ones to 1e-10, and our curve is smooth from Pr 3 to 5, where the misses stop at once. For the 12 misses at Tr 0.70 and 1.30 (at most 0.1 %) the cause is not known (D230: our values hold at 40 digits).
- **Bubble points:** 3 of 491 points have no bubble point in the model (Peng-Robinson 6), all close to the critical point; see "The search corrected" below. 23 of 41 pairs are within 5 % (Peng-Robinson 27). Worst among pairs Peng-Robinson fits: benzene + n-nonane 24 %, carbon dioxide + cyclohexane 22 %, both too low. Looked at afterwards, so not a score: carbon dioxide with C6 to C10, cyclohexane and benzene is 13.6 % off (Peng-Robinson 5.8), mostly too low; the other 34 pairs 5.0 % (5.3). No K_ij was changed.
- **Speed**, one ln phi of the stable phase: 3 compounds 2.7 us (Peng-Robinson 1.0), 10 compounds 2.8 us (2.9); with derivatives 3.8 (2.5) and 5.6 (6.8). Other sessions shared the computer.

**Estimated pairs on measured bubble points** (138 points, 15 papers; rule of ruling 1 fixed before the scores). Average error in P, %, Peng-Robinson beside it:

| Adopted | LKP | PR | Adopted with a warning that gives the error | LKP | PR |
|---|---|---|---|---|---|
| hydrogen sulfide + methane | 4.7 | 10.8 | hydrogen sulfide + ethane | 17.4 | 6.1 |
| hydrogen sulfide + propane | 3.1 | 2.8 | hydrogen sulfide + n-pentane | 17.1 | 5.2 |
| hydrogen sulfide + n-butane | 7.2 | 5.0 | hydrogen sulfide + n-heptane | 14.0 | 2.7 |
| carbon dioxide + cyclopentane | 6.7 | 9.9 | carbon dioxide + isopentane | 11.1 | 2.4 |
| carbon dioxide + ethylbenzene | 2.5 | 1.2 | carbon dioxide + n-undecane | 13.7 | 5.9 |
| | | | carbon dioxide + n-dodecane | 17.4 | 4.2 |
| | | | carbon dioxide + toluene | 14.3 | 5.8 |

Hydrogen sulfide + carbon dioxide (Table I): 1.2 (1.7). Every other estimate of a gas with a hydrocarbon is labelled "not tested": no nitrogen pair within Figure 11 has data, and nitrogen with n-heptane, n-octane, n-decane and n-dodecane, which have, lies past its end.

**The search corrected** (coordinator's question: why were 10 of 12 points of carbon dioxide + methane unsolved?). Every unsolved point was judged by a scan that shares nothing with the search: at fixed T and x, pressure by pressure, the lowest tangent-plane distance over **all** compositions of a second phase.
- **Seven of the ten were wrong data.** The archive's record of 10.1016/j.fluid.2013.11.009 gives methane's mole fraction as carbon dioxide's (evidence in the README of the data). Both models rightly find one phase there. Corrected in our file; no other paper of the set shows such a swap.
- **The other three were the search of the test** (236.36, 238.36 and 263.34 K): bubble points exist, 4.5, 6.0 and 8.8 % above the measured pressure; near the critical point substitution drifted to the trivial solution. The test now falls back on the scan.
- **Carbon dioxide + methane now: 11 of 12 points, 4.5 %** (Peng-Robinson 10 of 12, 2.3 %), so no warning. The twelfth (302.15 K, 97.4 % carbon dioxide) has one phase at every pressure in both models: 2 K below the critical temperature of pure carbon dioxide, their two-phase region already ends.
- All points: before 6.50 % (Peng-Robinson 5.46) on 469 points, unsolved 17 and 22; **after 6.52 % (5.40) on 485, unsolved 3 and 6.** The three left for this model: that point, and n-butane + n-decane at 454.77 and 477.56 K, where the model has a dew point instead, 14 and 9 % above the measured pressure: its critical composition lies on the other side.
- Of the 1,227 points that substitution solved in both files, the scan confirms all but 28. Twenty are azeotropes, where the split is narrower in pressure than the 0.1 % step of the check. At eight (one of this model, methane + n-hexane at 183 K; seven of Peng-Robinson) the model also splits into two liquids, so the bubble point is metastable; they stay in the scores.

**Rulings of the M5 coordinator (2026-12-25):** 1. the estimates above, with a label each; average error up to 10 % adopted, up to 20 % with a warning, above refused; without data "not tested"; beyond a figure refused. 2. `covolume` as a scale, if no reader needs a volume. 3. The range is refused by `state_notes`, not by an evaluation. 4. `InvalidInput` until P1. 6. The gap near Tr 1 stays an error. Peng-Robinson is the better choice for bubble points, this model for density and heat of gas and light hydrocarbons.

**Printed pairs that miss** (ruling of the coordinator of 2026-12-25, **made after the scores were known**): a pair of Table I with a measured error above 10 % keeps its printed K_ij and gets a warning with the error; above 20 % it is still used, being the authors' own, and the text says "more than 20 % off: use Peng-Robinson for its bubble points". Refusal above 20 % holds for estimates only. Average error, %: carbon dioxide + n-octane 26.9, benzene + n-nonane 24.0, carbon dioxide + cyclohexane 22.0, benzene + methane 19.1, carbon dioxide + n-decane 15.6, ethylene + n-heptane 11.4, methane + n-decane 10.2 (8.3 before the search was corrected). In carbon dioxide + n-octane one paper (10.1016/j.fluid.2006.05.014) is far off with Peng-Robinson too; no paper was left out. A value given by the caller is not judged.

**Settled by D231 (2026-12-25), was BLOCKING for P1.** `flash/gas_or_liquid.rs` needs F(T, V, n). With this model its search fails, and **every phase whose label is not vapour is then called a liquid, without a message: a wrong label without a word.** D231 names the phases of this model by its own ln phi at T, P instead (not by the pseudo-critical temperature, which is wrong for 24 % of the states tested). **Still to do in P1:** `stream.rs` must ask `name_phase`, not `label`, which calls every fluid above the pseudo-critical temperature a vapour, also a bubble-point liquid.

## D184. The GERG-2008 model, pure kernel (task K3 of D181; 2026-12-25; built by [Opus]; design approved by the owner; rulings by the M5 coordinator)

**Status: a model without a user.** `crates/thermo/src/gerg/` implements `ThermoModel`; no package name, contract or output uses it. The trait and `crates/flash/src` did not change. Hash unchanged (eb9bc16abe4202be).

**What it is.** Kunz and Wagner 2012, Eq. 8 to 17: the residual Helmholtz energy of 21 compounds, 7 binary specific departure functions and the generalised one for 15 pairs, reducing functions of 210 pairs. R = 8.314472 J/(mol K) inside the model only. Equations: THERMO-DESIGN 6B.

**Transcription** (Tables A1 to A8, page images at 300 dpi). Typed twice in separate passes, the second from other crops, by columns or in reversed order: 1955 values compared by script, **no difference**. Terms counted against every footnote; carbon dioxide has 22 (Table A4; Table 1 says 24).
- Pairs against CoolProp 8.0.0: 198 of 210 agree to nine decimals. 16 pairs are of newer sources there, 12 with other values (4 kept Kunz's); all 16 read a third time.
- A second program (Python `decimal`, 60 digits, the second typing, Eq. 10 to 17 term by term, derivatives by differences) gives NIST's density to 7e-16. Its first run missed by 4e-6: it had assigned the nitrogen rows in the order of Table A5, and Table A8 prints them H2, CO, H2O, O2. The engine's tables carry the printed labels.
- **Table A1 has a flaw in print:** n1 and n2 of n-pentane, isopentane, n-hexane to n-decane and water leave the term k = 4 out of the reference state (h = 0 at 298.15 K). NIST computes them anew. The engine does not use this table.

**Choices**
- **Mole numbers.** F(T, V, n) = sum n_i a_i + (1/N) sum n_i n_j F_ij a_ij, with N^2 / rho_r and N^2 T_r homogeneous of degree 2: no constraint on mole fractions in any derivative.
- **Cost independent of the number of compounds.** Only 15 functions of density occur (1, exp(-delta^c), nine bells). At one T and x all terms with the same function and power are added once; the density search then costs the same for 3 compounds and for 21.
- **Density** (design 4.3): the gas branch from the ideal gas up, the liquid branch from delta 3.52 down (higher if P is not reached), each to its first dP/drho = 0. The walk takes the smallest of Newton's step for P, Newton's step for the slope and a limit; every step is checked for a dip of the slope inside it. Then Newton in ln rho, with bisection. The first liquid
  density is the design's 1.1 times 3.2 rho_r, not COSTALD's or Peng-Robinson's. No state is kept.
- **Between the branches** (ruling 1). The gas branch of a mixture can end at a lower pressure than its liquid branch begins. When neither reaches P and exactly one root with rising P lies between, that root is used, so a flash can start; with none or several it is an error. The search walks from one branch's end to the other's with the same check of every step. Only from T / T_r = 0.9 up.
  A phase of a **result** on such a root is refused by `state_notes` unless the stability test passes with it; `between_branches` tells.
- **Label.** On an isotherm with a gas and a liquid branch the branch of the root, also when only one reaches P; without branches rule 2 of THERMO-DESIGN 4.5. Rule 2 alone called water at 300 K and 100 bar a vapour: its parameter divides by dP/dT, near zero in cold water.
- **Refused by name:** the 37 other compounds of the database and every hypothetical. **`state_notes`** refuses a final state outside 60 to 700 K or above 70 MPa, warns outside 90 to 450 K or above 35 MPa, and warns when an aqueous phase forms. An evaluation may pass outside.
- **`covolume`**: Peng-Robinson's, linear in x; a scale, as in D183.

**Check** (`crates/thermo/tests/gerg*.rs`, `crates/flash/tests/gerg*.rs`; limits fixed before the first run)

| Test | Result | Limit | |
|---|---|---|---|
| NIST point, 21 compounds: density, Z, dP/dD, d2P/dD2, dP/dT, cv, cp, w, s, Joule-Thomson, isentropic exponent, molar mass | 8e-10 at worst (s); density 1e-15 | 1e-9 | met |
| NIST point: u, h, g | 1.1e-8, 2.7e-8, 2.6e-9: a constant 3.1e-5 J/mol of the ideal gas | 1e-9 | **failed** |
| Second route: F and all first and second derivatives, 271 states (21 compounds, 210 pairs, 4 mixtures), 3940 values | 5e-14 | 1e-12 | met |
| CoolProp, 5 compounds with GERG's equation, their pairs: density, 20 states | 5e-13 | 1e-9 | met |
| CoolProp, departure functions of the 15 pairs, 45 states | 9e-14 | 1e-9 | met |
| CoolProp, the other compounds and pairs: density, 216 states | 0.16 % on average, 1.17 % at worst | 0.2 % (own) | **failed** |
| First derivatives (ln phi_i, h, s, Z); second (by T, P, n; volume; Cp) | 1e-10; 3.5e-8 | 1e-8; 1e-6 | met |
| Gibbs-Duhem; order of compounds | 3e-14; 8e-15 | 1e-10; 1e-12 | met |
| One compound in two halves, beta = 1 | 5e-15 | 1e-10 | met |
| **One compound in two halves, beta not 1** | 0.002 to 0.02 in ln phi | 1e-10 | **failed, cannot be met** |
| Trace of 1e-12 | others 1.5e-11, its own ln phi 2.4e-11 | 1e-9 | met |
| Roots: 10,000 random states of 20 mixtures, 10,000 more near the reducing temperature; once 200,000 | none missed, none inside the spinodals of the scan | none | met |
| No outer root: 710 of those 200,000 (kept as a file) | 513 beside the critical region: the one root a scan finds; 197 of carbon dioxide + water below 83 K: an error | ruling 1 | met |
| PT flash, 6 feeds, 3,600 states | no error; ln f 1e-10; balance 2e-16 | 1e-9; 1e-12 | met |
| Bubble and dew points, 5 feeds, 3 pressures | ln f 1.1e-10; T to P and back 6e-11 | 1e-9 | met |
| PT flash in three windows without an outer root, and 30 % around them, 7,803 states | two phases everywhere, ln f 7e-13; no phase of a result has a root between the branches; the feed as a final phase is refused | 1e-9 | met |
| The same along T through the windows | vapour fraction and volumes bend no more at an edge than elsewhere | no jump | met |
| Vapour pressure against CoolProp: methane, propane, carbon dioxide; water | 0.01, 0.08, 0.00 %; 0.18 % | 0.1 % (own) | water **failed** |
| **Measured gas density, normal range**: a natural gas, two papers, 265 points | **0.160 %**; Peng-Robinson 2.48; Lee-Kesler-Plocker 0.52 | 0.2 % | met |
| The same, five natural gases of 11 to 13 compounds, 483 points (not published here) | **0.03 to 0.11 %**; 1.9 to 4.0; 0.2 to 1.0 | 0.2 % | met |
| The same, methane + nitrogen and carbon dioxide + nitrogen + argon, 5 gases, 178 points | 0.04 to 0.10 %; 1.2 to 2.4; 0.3 to 0.9 | 0.2 % | met |
| Engine's ideal-gas Cp against Table A1, 21 compounds, 250 to 450 K | 15 within; n-C5, C6, C7, C9, C10, hydrogen sulfide 0.25 to 0.36 % | 0.2 % | **failed** for 6 |
| Two states of methane + hydrogen sulfide + carbon dioxide at 130 K | a phase stays unstable: a fourth phase; Peng-Robinson the same at one | - | the flash's limit |

- **CoolProp, other compounds:** it has newer equations for them. 61 of the 216 states miss 0.2 %, 49 of them with n-pentane, n-hexane or n-octane, whose equations are of 2019 there; the coefficients of 2003, which it also keeps, are GERG's to eight decimals.
- **Two halves:** n_i n_j (n_i + n_j) / (beta^2 n_i + n_j) is not the sum of its halves (Michelsen and Kistenmacher 1990). A property of the published equation; a list of compounds never holds one twice.

**Measured densities.** Average error, %; bias: measured above calculated. Normal range (to 35 MPa, 90 to 450 K), all points of the papers. The first block is in the repository (`validation/literature/gas-density`, open data) and tested; the second was scored once: the licence of its papers (CC BY-NC-ND) keeps the numbers out (ruling 2).

| Gas | Source, doi | Points | GERG (bias) | Peng-Robinson | Lee-Kesler-Plocker |
|---|---|---|---|---|---|
| methane, ethane, propane (natural gas) | 10.1021/acs.jced.6b00137, je100500t | 265 | 0.160 (-0.02) | 2.48 | 0.52 |
| the same, 35 to 200 MPa or above 450 K | the same | 164 | 0.152 (+0.10) | 8.80 | 1.71 |
| methane 75, 50, 25 % with nitrogen | 10.1021/acs.jced.6b00138 | 9, 10, 9 | 0.061, 0.057, 0.044 | 2.39, 2.27, 2.41 | 0.63, 0.46, 0.35 |
| the same, 35 to 138 MPa or above 450 K | the same | 117 | 0.04 to 0.08 | 7.4 to 7.6 | 0.5 to 0.8 |
| carbon dioxide 95, 90 % with nitrogen, argon | 10.1021/acs.jced.5b00625 | 75, 75 | 0.054, 0.096 | 1.75, 1.21 | 0.68, 0.89 |
| **not in the repository:** 11 compounds, conventional | 10.1016/j.ijhydene.2018.10.027 | 94 | 0.032 (-0.03) | 1.93 | 0.18 |
| 13 compounds, 12 % nitrogen, 3 % hydrogen | the same | 99 | 0.105 (-0.10) | 2.34 | 0.48 |
| high-calorific, 9 % ethane, 3 % propane | 10.1016/j.ijhydene.2025.05.173 | 93 | 0.043 (-0.03) | 1.88 | 0.25 |
| the same with 10 % hydrogen | the same | 98 | 0.111 (-0.08) | 3.21 | 0.59 |
| the same with 20 % hydrogen | the same | 99 | 0.095 (-0.01) | 4.00 | 0.96 |

Peng-Robinson is the equation's own density, as the engine reports it for a gas. The two papers of the second block print their own deviations from GERG-2008 for its 483 points: met within 0.054 %, most within 0.02. Lee-Kesler-Plocker has no K_ij for oxygen and helium with hydrocarbons and for argon with carbon dioxide: 1 taken for these scores. Its scores here are with the K_ij of D183; D230 has fitted those of hydrogen since.

**Measured bubble points** (37 pairs, 437 points of `bubble-points`; no limit was set). Average error in P: **GERG 6.5 %, Peng-Robinson 4.5 %, Lee-Kesler-Plocker 6.4 %** (6.3 with D230's K_ij). GERG is better for the light gases (argon + methane 0.8 against 5.3, methane + nitrogen 3.4 against 6.9, carbon dioxide + nitrogen 2.8 against 5.2) and worse with heavier alkanes: methane + n-hexane 11.6 against 2.5,
methane + n-butane 8.8 against 1.4. **n-Butane + n-nonane 55 %** against 4.7: its gamma come from Eq. 39, without data; CoolProp with the same constants gives 54.5 %. GERG is a reference for density, not for the phase equilibrium of heavier mixtures.

**Hydrogen** (asked by D230; scored once, 2026-12-25). Pure, density against CoolProp's reference equation, 70 to 400 K and 1 to 35 MPa, 28 states: GERG 0.26 % at worst, Lee-Kesler-Plocker 2.6, Peng-Robinson 18. So GERG is the better model for pure or nearly pure hydrogen, but only from 60 K, its lower limit. Bubble pressure of hydrogen + methane, 23 points of D230's file: GERG 5.0 %, Lee-Kesler-Plocker 4.1 (its K_ij was fitted to them), Peng-Robinson 38.

**Speed**, final code, release build, shortest of nine batches, both models in the same run (`gerg_speed`, run by hand, 2026-12-25). Load of the computer just before 13 to 18 %, just after 8 to 19 % (16 threads; the test uses one). Second of two runs; the first differs by 3 % at most for GERG but for the one-phase flash of 3 compounds (7 %) and the bubble and dew points (up to 9 %).

| | GERG, us | Peng-Robinson, us | Times |
|---|---|---|---|
| ln phi, 3 compounds: 300 K, 50 bar; 220 K, 30 bar | 8.4; 5.9 | 0.72; 0.74 | 12; 8 |
| ln phi, 10 compounds, the same states | 23; 11 | 2.1; 2.1 | 11; 5 |
| ln phi, 21 compounds, the same states | 26; 14 | 7.3; 7.3 | 4; 2 |
| ln phi with all derivatives, 3; 10; 21 compounds, 300 K | 9.3; 26; 36 | 2.0; 5.4; 18 | 5; 5; 2 |
| PT flash, two phases, 3; 10; 20 compounds | 473; 926; 1469 | 87; 231; 730 | 5; 4; 2 |
| PT flash, one phase, 3; 10; 20 compounds | 340; 477; 636 | 36; 83; 266 | 9; 6; 2 |
| The four bubble and dew points of one stream (`saturation_points`), 10 compounds | 65,000 | 26,000 | 2.5 |
| The same, 20 compounds with hydrogen and helium | 791,000 | 1,869,000 | 0.4 |

The design's limit was 80 times Peng-Robinson; it estimated 20 to 60 for a flash. The first version took 6 to 27 times for a flash: longer steps where the slope is far from zero, and two exponentials for the nine bells, made it 3 to 4 times faster. The last row is slow for both models: with these gases the bubble temperature at 30 bar lies at 150 K or does not exist, and the flash traces a line or scans for it.
Most of a ln phi of 10 compounds is the density search, up to 43 evaluations, two thirds of them on the liquid side. **The two cheapest improvements:** (1) in each of the 15 functions add only the powers that occur, for the nine bells three instead of seven: **done**, about a tenth faster; (2) not done (ruling 5), gain estimated: leave out the liquid side where the isotherm can have no branches, well above the reducing temperature, once a scan has fixed the margin.

**The window without an outer root.** It lies beside the critical region, T / T_r 0.963 to 0.990 in all 513 states found, and is small, but plants reach it: a natural gas (85 % methane) at 201.2 to 202.1 K and 41.1 to 42.7 bar; methane + nitrogen at 150.9 to 151.6 K and 33.7 to 34.9 bar; a gas condensate at 284.9 to 286.2 K and 35.3 to 37.1 bar; not pure methane.
By the design's first rule a flash failed there. The coordinator found the same with CoolProp for another gas at 205 K (gas branch to 40.9 bar, liquid branch from 41.3). In carbon dioxide + water below 83 K the dense search ends on a false branch at delta 3.2 to 3.3 and the root between is false as well (always delta 0.9999): hence the limit of T / T_r.

**Rulings of the M5 coordinator (2026-12-25):** 1. the root between the branches as above. 2. Measured numbers under CC BY-NC-ND stay out of the public repository and its history; scores and DOIs may be given. 3. The tests may live in `crates/flash/tests`. 4. The failed limits (NIST's u, h, g; two halves; water's vapour pressure; six Cp0) are accepted as recorded; no limit changes. 5. Of the two improvements of speed the first only.

**For D189** (nothing of it done here)
- **Warnings:** "use Peng-Robinson for the phase equilibrium of heavier mixtures"; and every pair whose gamma its authors calculated from Eq. 39, without data (mark a of Table A8; recomputed here, exactly these 35):
  ethane with isopentane, n-nonane; n-butane with isopentane, n-nonane, carbon monoxide; isobutane with n-pentane, isopentane, n-hexane to n-decane, hydrogen, carbon monoxide; n-pentane with isopentane, n-hexane, n-heptane, hydrogen, carbon monoxide; isopentane with n-hexane to n-decane, hydrogen, carbon monoxide;
  n-hexane with n-octane, carbon monoxide; n-heptane with carbon monoxide; n-octane with n-nonane, hydrogen, carbon monoxide; n-nonane with n-decane, hydrogen, carbon monoxide. Another 54 pairs have 1 for all four parameters, so no data either: mostly oxygen, helium, argon and water with hydrocarbons.
- `state_notes` takes the stability test as a function: the package gives it the flash's.
- `critical_temperature_below` (`flash/gas_or_liquid.rs`) finds nothing with this model: it looks within 10 % in volume from 0.1 % below the critical temperature, and the limit of stability is farther away here. **Changed by D231:** the search starts closer and finds 190.564 K (`crates/flash/tests/gerg.rs`). `critical_point_near` itself works: methane 190.5640 K, 4.59920 MPa.
- A feed of 20 compounds at 70 K (extended range): the PT flash did not converge.
- With helium and hydrogen a gas remains down to 90 K, so there is no bubble temperature; the flash says so, but its text gives the cricondenbar as the reason.
- The engine's Cp0 of six compounds is 0.25 to 0.36 % from the model's own ideal gas.

## D185. The data of CPA: the five failed comparisons settled, constants and pairs with sources, and what fails (task D of D181; 2026-12-25; built by [Opus]; rulings by the M5 coordinator)

**Status.** `data/cpa/compounds.csv` (55 of the 58 compounds), 42 pairs in `crates/thermo/src/cpa/pairs.rs`. No package uses them yet (D187): no output changes. Against main 8007ee9 all 6,094 recorded requests answer byte for byte the same, and the hash is main's, d45cbe44055e70f9 (676 cases), on x86_64 and wasm32. The rules and limits were written and frozen before the first score of a mixture.

**In short**
- **Drying gas with triethylene glycol (TEG): no CPA set and no Peng-Robinson (PR) meets the limit.** PR stays the better package, and the message of the pair says so. For final design use neither.
- The five failed comparisons of D182 are faults of the printed papers, not of the kernel. They stay failed, each with its cause.
- Methanol, ethanol, ethylene, diethylene and propylene glycol with water pass. So do hydrogen sulfide, nitrogen and C1 to C4 with water, and benzene, toluene, ethylbenzene and p-xylene.
- Methyl diethanolamine and sulfolane with water fail in every form: CPA refuses them.

### The five failures of D182

| Row | Ours, printed | Cause | Proof |
|---|---|---|---|
| Derawi 2003, Table 5, vapour pressure of propylene glycol | 1.89, 4.78 % | **the print contradicts itself; which entry is wrong is not known** | its constants over its own range give 2.3 % at most within their rounding, while the printed density follows. Over Tr 0.40 to 0.72 instead of 0.44 to 0.77 both would follow (4.75; 1.54), but many ranges were tried |
| Derawi 2003 (glycol + water), TEG at 297.6 K, CR-1, k 0 | 75.51, 70.25 % | **one measured point is missing in the paper's sums**, which are still divided by 24: x_water 0.3269, a_w 0.2210 | with it 70.42 |
| The same, Elliott, k -0.372 and 0 | 14.20, 13.64; 190.01, 170.03 % | the same point | 13.58; 170.30 |
| Kontogeorgis 2006, Table A1, pentanol | Tc 577.49, 577.32 K | **b is printed cut off**, 0.0974 for 0.097455 | with it all three values follow |

- TEG: the paper prints 13 rows at 297.6 K, not four (also CR-2, CR-3, CR-4, the modified Elliott rule and SRK). The one assumption brings all 13 within 0.3 points; they were up to 41 off. The 13 rows at 332.6 K agree within 0.2 with none. The 40 points of Herskowitz 1984 were checked against the page image: no difference.
- Pentanol: Table 4 cuts methanol and pentanol off and rounds ethanol and octanol up.

### TEG and water

Six sources, each left out in turn, equal weight; error on the source left out, %. Last column: 23 measurements of water in methane and ethane over TEG (Trancoso 2024, Table 19) that entered no fit and no choice.

| Model | Numbers fitted | Herskowitz | Parrish | Bestani | Chouireb | Aniya | Dried gas (Qvistgaard) | Pooled rms | **Unseen gas** |
|---|---|---|---|---|---|---|---|---|---|
| **PR as shipped, k0 + k2/T** | 2 | 4.3 | 7.0 | 15.8 | 5.3 | 9.8 | 9.0 | **12.1** | **15.3** |
| PR, constant | 1 | 8.1 | 9.9 | 19.9 | 3.6 | 5.3 | 17.1 | 14.2 | 22.2 |
| CPA 2003 (4 sites), published k -0.211 | 0 | 5.0 | 32.5 | 40.7 | 2.6 | 5.3 | 28.7 | 32.4 | 26.3 |
| CPA Breil 2009, 6 sites, published k | 0 | 13.4 | 15.9 | 29.2 | 7.0 | 8.6 | 13.3 | 20.8 | 15.8 |
| CPA Breil 2009, 4 sites, published k | 0 | 30.9 | 8.8 | 7.8 | 21.1 | 26.4 | 26.9 | 22.3 | 35.6 |
| CPA Qvistgaard 2022, 5 sites, published k | 0 | 7.5 | 41.2 | 48.6 | 4.0 | 5.5 | 39.9 | 42.6 | 37.5 |
| The four published sets, own k | 1 or 2 | | | | | | | 21.2 to 28.3 | 23.3 (2003 set) |
| **CPA 2003, modified Elliott rule, published at 332.6 K: k -0.238, e -0.443 (taken)** | 0 | 4.4 | 2.5 | 14.9 | 6.1 | 11.2 | 12.2 | **13.7** | **15.7** |
| The same, published at 297.6 K: k -0.258, e -0.420 | 0 | 3.8 | 5.5 | 17.2 | 5.5 | 10.8 | 15.3 | 14.8 | 15.8 |
| CPA 2003, CR-1, own k and beta | 2 | 4.8 | 11.7 | 11.9 | 7.0 | 13.4 | 12.5 | 14.0 | 14.5 |
| CPA own 6 sites, constant k | 2 | 3.8 | 18.2 | 4.6 | 5.0 | 10.5 | 15.6 | 13.8 | 12.7 |
| CPA own 6 sites, k0 + k2/T | 3 | 7.1 | 16.1 | 16.7 | 5.1 | 9.7 | 13.3 | 15.6 | 13.3 |
| CPA own 4 sites, constant k | 2 | 11.3 | 30.8 | 9.1 | 8.9 | 14.5 | 21.4 | 18.8 | 11.7 |

(Limit 10 % for the gas and for infinite dilution. PR's six columns: D180. The own sets take their other four constants from pure TEG alone.)

- **"Better than PR" is met by none**: it asked for a lower pooled error, four of six sources and the unseen gas. The own 6-site set has three of six and a higher pooled error.
- **No own set may replace a published one**: all miss the limit of 20 % on the vapour pressure below 1 kPa (38 to 49 %; 30 % at best when those points are weighted up). CPA has one constant in its alpha function; the published sets (25 to 290 %) and PR (78 %) miss it too.
- **Taken: the published pair of Derawi 2003, Table 4, "MER":** the modified Elliott rule, bond strength sqrt(D1 D2) (1 - e), k -0.238, e -0.443, fitted by its authors to Herskowitz at 332.6 K; none of its numbers is ours. Our own fit of k and a beta (14.0) is not 10 % better, so by the frozen rule the published pair stays.
  Against CR-1 with k -0.211, which D181 had taken: pooled 13.7 against 32.4, unseen gas 15.7 against 26.3. **Its price:** boiling points 2.3 K off instead of 1.1 (both miss 1.0), water activity 0.024 instead of 0.020 (limit 0.02, both miss it).
- **Found late, not blind:** this pair stands in a table read in part 1, but the first scoring left it out; it was scored only when the coordinator asked whether the rule was published, after the unseen gas had been opened. The 332.6 K pair is taken over the 297.6 K one for its lower pooled error (13.7 against 14.8); on the unseen gas they are equal.
- **Is the second number identified?** Fitted anew without each source in turn, our beta (CR-1, 2003 constants) is 0.78 to 0.83 of CR-1's and k -0.254 to -0.277; in the form of the modified rule e is -0.30 to -0.39 (published -0.42, -0.44). Yes, by the six together: without it the fit is 18 to 21 % off instead of 10 to 13.
  No single source fixes it: the boiling points alone want 1.1, Bestani and the gas 0.6 or less.
- With the gas constants CPA ships, the taken pair is 11.4 % off on Qvistgaard's gas and **16.9 % on the unseen gas, failed**; bias -54, -30, -12 and +8 % at 0.4, 1, 2 and 5 mass % water.
- **Correction to D181:** "41 and 55 %" for the published set on Qvistgaard's gas is the paper's print. With the paper's own constants the same set gives 35.6 and 24.9 %, 28.5 over all, always too dry; our curves lie on the paper's Figures 5, 6 and 8, its averages do not follow from them. The verdict is unchanged.
- **An unproved observation on the measurements** (open since D180: why every model is driest at 1 mass % water). In the unseen series with methane at 298 K, the water in the gas does not go to zero with the water in the glycol. Straight lines through the states below 2.1 mass % water, mole fraction of water in the glycol against ppm in the gas:
  at 6.0 MPa three states (0.43 to 2.03 mass %), slope 320 ppm, 16.1 ppm left at zero, residual 0.1 at most; at 12.5 MPa four states (0.39 to 2.01), slope 240, 8.0 ppm left, residual 1.4. Both are the same partial pressure, 1.0 mbar, and what 0.6 and 0.4 mass % more water in the glycol than stated would give.
  A model whose water goes to zero cannot follow that. One laboratory, seven states; moisture taken up on the way is one possible cause among others. No point was left out for it and no value was corrected.
- **The 23 rows are not in the repository.** DTU's page of the thesis says the material may not be distributed further; an inner page allows reproduction with the source named. That is no open licence (coordinator's ruling): only scores and the reference are kept.

### Hydrocarbon constants: the engine's stay

Kontogeorgis 2006, Part 1, Table A2, against the engine's Tc, pc and omega:

| | Table A2 | Engine | |
|---|---|---|---|
| Liquid density, 11 compounds | 1.5 % | 13.0 % | A2 (CPA reports COSTALD's) |
| Vapour pressure | 1.27 % | 1.53 % | equal |
| Glycol and heptane, both sides | 1; 5 % | 38; 11 % | A2 |
| Bubble points of hydrocarbon mixtures, k 0 (96 points, both in the table) | 5.5 % | 3.9 % | **engine: A2 is 41 % worse, the rule allows 10** |
| n-Hexane in water with k fitted to the water side | 7 times too high | 52 % | **engine** |

So CPA without an associating compound stays the engine's SRK, bit for bit (test).

### Pairs with water

Scores on data the value had not seen. **Bold: a limit is missed.** PR as shipped, on the same points.

| Pair | Taken | Source | CPA | PR | Limit | |
|---|---|---|---|---|---|---|
| Ethylene glycol | Elliott, k -0.115 | published, Derawi 2003 | T 0.78 to 0.95 K; y 0.0035; a_w 0.0125 | 0.87 K; 0.017; 0.008 | 1.0; 0.02; 0.02 | met |
| Diethylene glycol | CR-1, -0.115 | published, Derawi 2003 | T 0.84 K, one paper | 0.88 K | 1.0 | met |
| Propylene glycol | Elliott, -0.1483 | own | a_w 0.014; freezing 0.004 | 0.010; 0.015 | 0.02 | met |
| Methanol | Elliott, -0.09 | published, Kontogeorgis 2006 | T 0.53 K; y 0.011; gamma_w 0.002 | 0.24; 0.010; **0.032** | 1.0; 0.02; 0.010 | met |
| Ethanol | own constants, Elliott, -0.0983 | own; the published set gives 0.62 K | T 0.28 K; y 0.008 | 0.67; **0.027** | 1.0; 0.02 | met |
| Monoethanolamine | own constants, Elliott, -0.2176 | own; Avlund 2008 gives 3.03 K, y 0.031 | **T 1.41 K**; y 0.008 | **3.14; 0.035** | 1.0; 0.02 | **failed** |
| Carbon dioxide | k -0.22273 + 8.6175e-4 T, beta 0.139 | own; published 21.5; 6.1 % | **water in gas 13.4 %**; dissolved 3.9 % | **12.1; 96.8** | 10; 15 | **failed** (gas side) |
| Hydrogen sulfide | 0.10328, beta 0.2473 | own | 6.5; 11.7 % | 6.0; **68** | 10; 15 | met |
| Nitrogen | -1.4507 + 4.0417e-3 T | own | 2.3; 1.9 % | 1.1; **99.8** | 10; 15 | met, 274 to 373 K |
| Methane | -0.02925 | own; published 6.4 and 7.5 % | 4.2 % | 3.0 | 10 | met, gas side only |
| Ethane | -0.46744 + 1.334e-3 T | own; a constant fails (12.4 %) | 5.5 % | 3.7 | 10 | met, gas side only |
| Propane | 0.1135 | published | 4.7 % | 4.6 | 10 | met, gas side only |
| n-Butane | 0.12805 | own; published 10.6 % | 7.3 % | 9.5 | 10 | met, gas side only |
| Benzene | -0.0227, beta 0.0628 | own | water 11.7; dissolved 11.9 % | 12.6; **98.9** | 20; 40 | met |
| Toluene | -0.06096, beta 0.0501 | own | 15.8; 25.0 | 11.0; **99.6** | 19; 40 | met |
| Ethylbenzene | -0.08493, beta 0.0446 | own | 14.4; 22.5 | 9.2; **99.9** | 20; 40 | met |
| p-Xylene | -0.09169, beta 0.040 | own | 2.6 (one value); 28.6 | 6.5; **99.8** | 16; 40 | met |
| m-Xylene | -0.08961, beta 0.0455 | own | **35.4**; 14.6 | **16.7; 99.9** | 11; 40 | **failed** |
| o-Xylene | -0.07286, beta 0.0481 | own | no data left | | | not tested |
| n-Hexane | -0.0848 | own | 9.8; **52 to 206** | 17.4; **100** | 20; 40 | water met, **oil failed** |
| Isopentane, n-heptane | -0.0641, -0.0884 | own | 18.0, 18.9 (one paper left out); n-heptane **46 to 72** | 18.5, 18.6 | 20; 40 | water met, **oil failed** |
| n-Octane | -0.0867 | own | 12.3; **71** | **33.2; 100** | 20; 40 | water met, **oil failed** |
| n-Decane | -0.0727 | own | **17.3; 98** | **17.3; 100** | 5; 40 | **failed** |
| Cyclohexane | 0.051 | published, Derawi 2003; own 42.7 % | **36.0**; 16 to **77** | 18.0; **100** | 20; 40 | **failed**, PR better for the water |
| C9, C11, C12 | -0.0814, -0.0970, -0.1098 | own | one or two values, follow the trend of C6 and C7 | | | not tested |

- **Refused, no value ships:** methyl diethanolamine (Avlund's published pair: 19 false liquid splits, 2.8 K; own k 4.0 to 6.1 K; PR as shipped 3.3 K, D130), sulfolane (k and beta from one isotherm: 3.1 K; PR 3.6), n-pentane (one value, off the trend), n-tridecane and n-hexadecane (off the trend). Use Peng-Robinson.
- **Diethanolamine, scored only** (Avlund 2008, points read from figures): 2.1 K at 373 K, 8.5 K at 473 K, 7.3 and 11.3 K on two isobaric papers; failed. Not in the database.
- Monoethanolamine with k0 + k1 T came to 0.98 K when only every third point was fitted, and to 1.26 K with all: failed, not taken.
- No false liquid split of any associating pair, 250 to 480 K, 1 to 100 bar (test).
- The measured vapour of methanol, ethanol, monoethanolamine, ethylene glycol and TEG (16 sets) agrees with the pressures or temperatures of the same papers by Gibbs-Duhem within 0.0084 (limit 0.01).

### Glycols with gases and aromatics (gas dissolved in the dry glycol; limit 15 %)

| | Met | Below, shipped with a warning |
|---|---|---|
| Ethylene glycol | C2H6 0.0980 (5.8 %, one paper), CO2 0.0591 (13 %, four papers), H2S -0.0022 (11 %) | CH4 0.124, published, Derawi 2003 (6, 6 and 20 % on three papers, 16 % over all points; our own fit 25 and 32) |
| Diethylene glycol | C2H6 0.0957 (6.2 %, one paper) | |
| TEG | C1 to C3 0.1901 (7.9 % on a second gas), CO2 0.0213 (3.3 %), H2S -0.0734 (5.9 %; one paper each) | |
| Propylene glycol | CH4 0.2227 (12.8 %), H2S -0.0092 (8.8 %; one paper each) | CO2 0.0483 (24; 49 %) |

Peng-Robinson (D180): ethylene glycol CH4 16, CO2 34, C2H6 57 %; propylene glycol CO2 31 %. **Aromatics in TEG: failed** (infinite dilution 27 to 60 % too high, limit 20): no value, refused.

### In the code
- What SRK knows of a compound besides Tc, pc and omega (hydrogen's and helium's constants, the trial phases) comes from `EosConfig::of`, the one place that makes it (D233).
- **Nothing has a default.** A compound without `[cpa]`, a field missing or unknown in it, and a pair of an associating compound without an entry are errors that name it.
- Kernel: one new rule, the published modified Elliott rule (`ElliottModified`). The two additions approved beforehand (unequal site counts, a free solvation energy) were needed by **no set taken** and were not built. The rule passes D182's tests of derivatives, site fractions and roots, and gives the paper's own errors: 4.19, 3.15 % for TEG (printed 4.15, 3.15), 0.22 % for methanol (0.24).
  One state of the difference test, next to a limit of stability, needed shorter steps than h/27; the quotient then meets the analytic value to 1e-9. Steps were added, no limit was changed.
- The kernel repeats the scoring program, which shares no code with it, on all 42 pairs: 1.5e-13 on ln phi.

**Second-hand.** The sets of Breil 2009 (10.1021/ie801412y) and Qvistgaard 2022 (10.1016/j.fluid.2021.113254) were read in Trancoso 2024; none ships. Propane's k is Folas's (2006) as printed by Qvistgaard 2023. The infinite dilutions of Parrish and Bestani were read from a figure (D180).

**Open**
- A natural gas with n-pentane, isobutane or oxygen and water, or with nitrogen or butanes over a glycol, is refused today for want of a pair. **Recorded for D187:** a value with a warning, or the refusal.
- V096 to V098 wait for M6-1B.
- Derawi's thesis (DTU 2002) may settle the propylene glycol row; its public copies refuse automatic download.

**Check.** Tests of `fs-components` and the CPA tests of `fs-thermo`, clippy of both crates, 60 data-tool tests; the hash and the requests as above. The full check (`tools/check-local.sh`) runs once for D231 and D185 together, on the commit that merges them.

## D190. M6-0: design of milestone 6, the unit operations and the flowsheet solver, approved by the owner; hypotheticals completed by estimates (task M6-0; 2026-12-24; designed by [Opus]; plan only; amends D156 Q-G1)

**Status: approved by the owner on 2026-12-24 ("Approve all"), relayed by the M6 coordinator.** The design is `docs/M6-DESIGN.md`; no code, data or validation output changes (hash unchanged). Nothing is built yet.

**The owner's answers**
- O1: the design is approved.
- O2 (a): the object types in no task, as section 5.8 has them: `air_cooler`, `controller`, `energy_stream`, `energy_recycle` are built; solids and relief are refused or left out with their reason.
- O3 (a): a rated exchanger is given by UA, or U and area.
- O4 (a): black oil at constant temperature in pipe, valve and splitter, with a warning; refused in every unit that needs an energy balance.
- O5 (a): recycles by Broyden, then Wegstein.
- O6 (b): `solve` estimates what a hypothetical lacks and names every estimate in a message. **This amends D156 Q-G1**, which refused such a hypothetical. A hypothetical that gives every property is unchanged to the last bit. Work: task **M6-1A**, case **V102** (design, 4.5): the rule belongs to
  reading the request, needs no unit operation, and benchmark 18 tests it with feed streams alone.

Numbers D191 and up are free for the build tasks; D178 to D189 belong to milestone 5's coordinator.

**What it decides**
- **One interface, `Fluid`, in `fs-unitops`**, through which every unit works with the cubic packages, IF97 and black oil. It replaces the `&dyn ThermoModel` of ARCHITECTURE 4.7, which cannot give an energy flash or a transport property. The two
  valves of `fs-api` (D71, D125) become one unit; the gate is that no existing number moves.
- **Specifications:** redundant ones must agree, or the unit is an error; nothing is preferred or dropped. Every field of a request is used or named in a message.
- **Solver:** Tarjan's components; user recycles first, else the smallest tear set in request order; Broyden, then bounded Wegstein; the tear carries component flows, pressure and the enthalpy **without the heats of formation**. The convergence test also
  bounds the correction the method still expects. Adjusts and controllers together, outside the recycles. Backward specifications as the app sends them.
- **A recycle that does not converge** makes the solve `failed`; its loop is `not_solved` with the last pass under a key of its own, `lastPass`. No enum value of the contract is added.
- **Compressors** integrate the definition of polytropic efficiency (4th-order Runge-Kutta) instead of using an averaged exponent. **Orifices** use the NEL equation of 1992, not ISO 5167; **valve coefficients** the Emerson handbook, not IEC 60534; **fittings**
  Hooper's two-K method, not Crane.
- **Order of the tasks:** M6-1 is split into 1A (contract) and 1B (interface); M6-2 follows alone, then the others in parallel; M6-8 last.

**Evidence** (scripts in `D:\flowstead\support\m6\m6-0\`, not in the repository)
- Polytropic efficiency of nine published cases (Taher and Evans 2021, Table A3): seven to all six printed digits, the others within 0.0001 and 0.0009 points.
- Benchmark 08's duty 398742.4949 W, as recorded; benchmark 09's line 156.56 kPa against 156.60 by hand, its orifice 14.69 kPa against 14.87 (limit 3 %).
- Recycle example with a two-phase tear: Wegstein 8 passes with the proposed enthalpy, 17 with the full one. A loop that returns 98 %: direct substitution stops at a residual of 3e-4 with an error of 1.4e-2; Broyden needs 4 passes.

**Found on the way** (design, section 2): a valve given two pressures takes one without a word; specifications on a stream that a unit feeds are ignored without a word; benchmark 18 needs a hypothetical that D156 refuses; nine stream keys of the app are neither
given nor explained; an expander's `pressureRatio` has no stated direction. The open-access witness for Beggs-Brill (Energies 13 (2020) 5677) has three misprints.

**Beggs and Brill 1973**, supplied by the owner and read by the coordinator and this session from page images, confirms the holdup, inclination, uphill and friction equations and gives the downhill constants (Eq. 25). It does **not** have the flow-pattern map the design had taken from a 2025 paper: its own map is Eqs. 9 and 10, without a
transition zone. The two maps differ in 23 % of 4200 states.
**Payne et al. 1979** and **Hooper 1981**, supplied by the owner as well: the first gives measured holdup and pressure drop on a 2 inch steel line, the second fitted constants for fittings. Preliminary score of the coordinator on Payne's 70 pressure drops (text layer; M6-6 repeats it from the images): with the pipe's roughness -5 % on average, 22 %
standard deviation, 18 % mean absolute error (19 % with the later map); with a smooth pipe -26 %, as Payne prints. Downhill holdup is about 60 % too high. The factors 0.924 and 0.685 that are often credited to that paper are not in it, and are not used.

**Source needed:** the later map's constants in a proper second source; sudden contractions, foot and stop-check valves; an enthalpy for black oils. Section 17 of the design lists the papers.

**Review and rulings of the M6 coordinator (2026-12-24).** The coordinator recomputed section 14 independently; since then also 14.16 and the pass counts of 14.13. Not recomputed: 14.15, the pass counts of 14.14, the surface tension of 14.12. Thirteen corrections, all confirmed by recomputation or in the code
and made:
- *Numbers:* 14.9 took T(p, h) from IF97's backward equation alone (0.010 K off); minimum approach 31.836244 K. [WB00]'s printed Rs for Standing is not the inverse of its pb: the exact inverse is used, and 14.12 recomputed.
- *Rules:* a unit may be provisional outside its limits while a loop iterates, never in the final pass; an Adjust's first step is bounded by 5 % of its start; a product stream may give its unit VF, enthalpy, temperature, an efficiency or a split fraction; `efficiencyBasis` for compressors and expanders; the balance check
  allows what a legal PH flash leaves (2e-7); the flowsheet's balance with the kinetic and potential energy of pipes; HL at most 1, and S at and below y = 1; the pump's two volume models as a known limit; rough or smooth friction factor left open.
- *Other:* `elbow_90` is the long-radius elbow; `docs/SESSION_START.md` no longer asks for a CI result (D89).

Rulings: C1 went to the owner (O6); C2 all optional keys; C3 D73 stays in M6; C4 expander ratio inlet over outlet; C5 acceleration inside the friction figure, with its own key; C6 `elbow_90` long radius, a source first, else L/D 30 with a warning, and the smaller bore; C7 radius taps refused; C8 error texts at
level `error`, in M6-1A; C9 dynamic-only controllers `solved`; C10 (ruled again once the paper was in hand) two-phase pipes are in M6-6, level, uphill and downhill, with the pipe's roughness and both flow-pattern maps, the 1973 one as the default unless M6-6 shows a reason. C6 is closed with Hooper's long-radius elbow: no L/D 30 and no warning. A recycle whose only crossing lies inside a jump between flow regimes has no solution on that map: it is reported as not converged, never as solved (coordinator, PR 121). Task order accepted: M6-2 first and alone after M6-1B.

**Consulted for behaviour (D17).** The Flowstead app at 425c183, read only: ports, result keys, validation rules, backward specifications, comments of its solver of several loops. DWSIM itself and its code: not opened. HYSYS V15, run on 2026-12-24 on a copy of
an old case, instance closed afterwards: it assumes 75 % adiabatic efficiency, gives 131.361 C and 77.477 % polytropic for C1/C2/C3 0.90/0.07/0.03 from 30 C and 500 to 1500 kPa, and refuses a typed value for a temperature it has calculated. These are notes, not yet
a stored batch (D25).

## D191. M6-1A: the whole JSON contract of a solve; nothing ignored without a word; estimated hypotheticals; stream keys (2026-12-24; built by [Opus]; rulings by the M6 coordinator; amends D156 Q-G1 as D190 decided, and D26 for five liquids)

**Built** (docs/M6-DESIGN.md 4 and 7.1; ARCHITECTURE 6)
- `crates/api/src/contract/`: every field of the app's contract declared; what no struct knows is kept and named. `keys.rs` is the one table of keys per object type, `packages.rs` the one of package names. The app's contract was read at 425c183.
- Messages: the app's own fields one info, a field of a later milestone an info, an unknown one a warning. `invalid`: `schemaVersion` not 1, a repeated `id`, `blackOils`, two different vapour viscosities.
- Hypotheticals (O6): Twu 1984, Lee-Kesler 1975, a Watson factor of 12, Riazi Eq. 2.49 for the carbon number; SG from `density15c` first when that is given. One info message each, with the numbers used. With `eosSet` nothing is estimated; `viscosityCorrection` needs boiling point and SG.
- Stream keys: `molarEnthalpy`, `stdLiquidVolumeFlow`, `massHeatCapacityCv`, `heatCapacityRatio`, `kinematicViscosity`, and the bubble and dew points by `saturationFor`. Reasons `notSpecified`, `notRequested`; `noFlow`, `notConverged` for later tasks.
- `fs_flash::saturation_points`: the four points with one traced line for two questions of equal options, and without the tracer's three-phase check, which none of them reads. `plus` and `minus` in the case format.

**Rulings of the M6 coordinator (2026-12-24)**
- Q1: absent `saturationFor` means every stream, as the app has it. Gate: the bits, notes and error texts of the four present calls.
- Q2: a wet stream without a stable hydrocarbon dew point gets the water dew point, confirmed by the PT flash and said.
- Rule 3: with vapour and liquid at its own T and P a stream may not report a dew temperature below T, a dew pressure above P or a bubble pressure below P. The bubble temperature was in the rule at first and was taken out (coordinator, same day): methane 0.8, n-decane 0.2 at 27.58 MPa has one, 469.66 K, because heating ends its two-phase region in a liquid; a stream of it at 310.9 K holds vapour and liquid. Confirmed by the coordinator's own flash; tested.
- Q3: a typed enthalpy or entropy without `enthalpyBasis` is warned. The app means another basis by null: 0 J/kg gives 1260 K here. **The final form was with the owner, who left it to the M6 coordinator on 2026-12-25: ruling in D192.**
- Q4: water 999.016 kg/m3 at 60 F, and a published value for every polar liquid COSTALD misses by more than 0.5 % (below).
- Q5: benchmark 17's water density is a failed limit, not blocking. Since 2026-12-25 a task of its own (ruling in D192).
- Q6: `a12`, `a21`, `alpha12` are not used; a warning names the pair and the k_ij used, which is the request's, 0 included. **Provisional:** the approved design says `invalid`, and the final form was ruled on 2026-12-25 (D192). In the app, `kij: 0` beside them is a placeholder.
- Q7: a feed with zero flow keeps its numbers; a negative flow is an error. Q8: top-level `vapourViscosity: "lge"` works. Q9: relief valves are M6-1B's. Q10 to Q13 as proposed.

**Density at 60 F, kg/m3.** Measured: NIST ThermoML archive, interpolated between two temperatures of one paper. Reference equation: CoolProp 8.0.0, saturated liquid.

| Compound | COSTALD | Published | COSTALD off | Used |
|---|---|---|---|---|
| Water | 1014.39 | 999.016, IAPWS-95 | +1.5 % | published |
| Methanol | 814.17 | 795.458, Zarei et al. 2007, 10.1021/je700300y | +2.4 % | published |
| Ethanol | 819.59 | 793.257, the same | +3.3 % | published |
| Ammonia | 611.35 | 616.858, Gao et al. 2020 (equation) | -0.9 % | published |
| Carbonyl sulfide | 988.35 | 1017.065, Lemmon and Span 2006 (equation) | -2.8 % | published |
| Monoethanolamine | 1020.95 | 1019.61, Valtz et al. 2005, 10.1016/j.tca.2004.11.015 | +0.1 % | COSTALD |
| Methyl diethanolamine | 1046.40 | 1044.18, Bernal-Garcia et al. 2003, 10.1021/je030120x | +0.2 % | COSTALD |
| Propylene glycol | 1042.08 | 1039.47, Zivkovic et al., 10.1016/j.fluid.2014.04.002; the median of 12 papers is 1039.48 (M6 coordinator, from D180's design) | +0.25 % | COSTALD |
| Sulfur dioxide | 1389.01 | 1393.17, Gao et al. 2016 (equation) | -0.3 % | COSTALD |
| Nitrous oxide | 815.34 | 816.99, Lemmon and Span 2006 (equation) | -0.2 % | COSTALD |

Carbonyl sulfide is not marked polar in the engine; it was found beside the others and is this session's addition to Q4. Hydrogen sulfide (-1.5 %) and carbon dioxide (+0.7 %) stay with COSTALD: D26 is the owner's. Not checked for want of a verified source: carbon disulfide, sulfolane.

**No existing number moves.** The dump of the 603 cases is unchanged (31,708 numbers); hash 47ad3a6c8d1ba93b to 70a6d29b0a62f61e by the seven new case parts only (610 cases, 32,618 numbers). 1264 requests (the app's benchmarks and fixture with three packages, with and without free water, and 1131 states of the cases and random mixtures through a stream and a valve): 117,867 numbers the same, none changed, none gone; the same bytes on x86_64 and wasm32.
- **The one that moves when asked for:** `vapourViscosity: "lge"` had no effect. Methane 0.7, propane 0.3 at 300 K, 5 MPa: 1.18216e-5 to 1.21287e-5 Pa s.
- Changed without a number: an object's error text from `warning` to `error`; the reason of absent flows from `notImplemented` to `notSpecified`; the new messages; benchmark 18 solves.
- Our cases and slow tests ask for `"saturationFor": []`.

**Checks.** `saturation_points` against the four present calls on 570 states (cases, benchmarks, random mixtures, characterised fluids of 13 to 84 components): 2280 of 2280 points the same in every bit, note and error text, 896 of them errors. V031, V100 to V102; `crates/api/tests/contract.rs`.

| Components | Four points before | Now |
|---|---|---|
| 2, 3 | 50 ms | 22 ms |
| 15 to 25 | 771 ms | 164 ms |
| about 82 | 66 s | 23 s |

**Failed limits:** benchmark 17's water density (+1.04 %, limit 0.5 %); V031's liquid through `solve` (-0.76 %, limit 0.5 %, mostly the flash's liquid fraction, V024 run 2; the coordinator's ruling: not blocking, the stream and the vapour block).

**Open**
- The free-water flash at a vapour fraction gives "bubble points" where no phase appears (methane, n-hexane, water at 2 MPa: 170.47 K); 37 points are given a reason here. The flash itself is not changed. A feed specified by vapour fraction 0 in that mode can still take such a state.
- The text "above the cricondentherm" of `flash_p_vf` and `flash_t_vf` is false for wet gases; it is no longer passed on for a stream with vapour and liquid.
- The app drops `criticalVolume`, `carbonNumber`, `density15c`, `eosSet` and `viscosityCorrection` of an assay's hypotheticals. Such a request was refused and is now solved, with estimates and without the measured viscosity. The message says to send every field back.

## D192. M6-1B: one interface to every fluid; both valves on one unit; a flowsheet solver without loops (2026-12-25; built by [Opus]; rulings by the M6 coordinator)

**Built** (docs/M6-DESIGN.md 3, 5, 11.1 and 11.2, corrected where the build differs)
- `crates/unitops`: the trait `Fluid` with `EosFluid` (Peng-Robinson, PR78, SRK) and `SteamFluid` (IF97); streams, notices, specifications, balances, the trait `UnitOp`, a registry with one entry per unit type, `mixer::mix`, the valve, and a stub for every later module that names its task.
- `crates/solver`: the graph with its checks, the order, the solve of a flowsheet without loops. A loop is never calculated and never reported as solved.
- `crates/api`: `build.rs` reads the request, `results.rs` writes the result, one writer for both packages. `lib.rs` 2,079 to 187 lines. `fs_api::fluid` gives the fluid of a request to the validation.
- Later tasks edit their own files only. The keys a unit uses are in its own module, not in `contract/keys.rs`. One shared edit is left: M6-6B adds its package in `packages.rs` and `build.rs`.

**Rulings of the M6 coordinator (2026-12-25)**
- Q1: a graph that design 11.2 or 5.1 refuses is `invalid`, with the objects and the rule in the message; an unfinished flowsheet is not. Connections of a relief valve are taken out first. Port checks are for the types of 5.1's table only.
- Q2: the dropped notes of a valve's outlet are task M6-1C's (below). Q3: today's order of units stays, found from the graph alone. Q4: rule S3 (two pressures that disagree) is written and tested, and used from M6-2 on. Q5: relief valves as 5.8 now has them.
- Q6: a stream with a state and zero flow keeps its state; `Empty` is for a stream without one. Q7: the refusals of solids, columns and reactors are M6-2's. Q8: `tools/check-local.sh` tests `fs-unitops` and `fs-solver` on wasm32 too.
- **The three open points of D191** (Q3, Q5, Q6): the owner left them to the coordinator on 2026-12-25. Rulings of the M6 coordinator, **none of them built here**; the engine behaves as before on all three:
  - *Enthalpy basis:* the engine will accept `enthalpyBasis: "dwsim"` for typed values and results, converted at the contract's edge only, its entropy only if its definition is identified and confirmed; null stays formation with today's warning; Steam Tables accept a named basis and say that they keep their own (amends D125). Task M6-1C.
  - *Water density:* pure water by IF97 Region 1, a task of its own with its own decision, evidence first; a solution changes only if neither its mean nor its worst error rises. The plain swap is already rejected for the four glycols. Benchmark 17 stays a failed limit until then.
  - *`a12`, `a21`, `alpha12` with a cubic package:* the case solves with a warning, instead of `invalid`; a k_ij other than 0 is used; a k_ij of 0 with both `a12` and `a21` means the database's value; any other 0 is a real 0. Task M6-1C.

**No existing number moves.** Before: an unchanged build of main 283bdee. Compared are whole answers, byte for byte: numbers, texts, levels and the order of the messages.

| Requests | Number | Different, x86_64 | Different, wasm32 |
|---|---|---|---|
| the corpus of D191 | 1,264 | 0 | 0 |
| every request the tests of `crates/api` make | 2,670 | 0 | 0 |
| every request of the validation cases | 1,578 | 0 | 0 |
| new: valve chains in four orders, refusals, unbuilt types, relief valves, wrong graphs | 582 | 142, all intended | the same 142 |

The dump of the 664 cases: every line the same, in the same order (34,752 numbers). Hash eb9bc16abe4202be to d9fbc8b104d26f04 by the seven new case parts only (671 cases, 34,919 numbers).

**Changed on purpose**, none of it in the first three sets:
- **Relief valve** (50 requests): left out with one information instead of failing the solve; 30 of the 50 are now `converged`. Drawn into a flow path it is an error. Nothing else in these answers changes.
- **Wrong graphs** (92): `invalid`. 60 of them were `converged` before: one stream to two consumers gave each the full flow, mass from nothing; two sources, two streams on one inlet port, an unknown id (as a source or as a target), a port the unit does not have. The others, `failed` before: two streams on one outlet port, two units joined directly, an energy stream on a valve's port, and a material stream on an energy recycle.

**Found, not changed here**
- **Fault 1 of the energy flash: the boiling point of two liquids (task M6-1D).** Request: Peng-Robinson, water 0.5, n-decane 0.5, 442.85 K, 11.5 bar, valve to 6.9 bar. The outlet at 432.8202 K has no vapour and an enthalpy 2,572 J/mol below the inlet's, and the solve says `converged`. The mixture boils there at one
  temperature with three phases, so h(T) jumps, and the enthalpy lies inside the jump: by the lever rule the true vapour fraction is about 0.068 (M6 coordinator). `flash_energy` (`crates/flash/src/ph.rs`) compares only the phase labels on both sides, takes the jump for water's alpha switch and returns the closer side.
  Its note gives that wrong reason (the switch is at 550 K), and the valve drops the note. **It is not the valve's fault: a feed given by the same pressure and enthalpy has it too** (reproduced by the coordinator).
- **Fault 2 of the energy flash: no liquid root of the pure water (task M6-1D).** Request: Peng-Robinson, `free_water`, methane 0.8, ethane 0.1, propane 0.07, water 0.03, 18 bar, -5,000,000 J/kg (168.92 K), valve to 6 bar. The outlet at 143.457 K is 160 J/mol short, `converged`. The equation has no liquid root for pure water
  near that temperature, so h(T) jumps, and the flash again reports the alpha switch, here as an information. Also: the result holds liquid water at -130 °C, and no warning says that it would be ice.
- **How often.** The balance of design 5.3 on every recorded answer of 283bdee, equal requests once: 2,442 valves, 145 feeds by P-h, 8 by P-s. Only these two valves fail. No recorded outlet lies at the real alpha switch. Every other valve closes to 7e-12 relative (1e-6 J/mol at most), every feed to 6e-13; the limit is 2e-7.
- **The energy check** (`balance::energy`) needs no flow: with one inlet and one outlet it compares the enthalpies. It tells the model's own jump from a fault by the temperature of the outlet, within 2e-6 K of the switch, not by a note. There D71 returns the closer side, up to 874 J/mol off in the test (water 0.9,
  methane 0.1, 8 MPa). Both faults and the switch are tested. The solver does not assert it yet, because today's answers must stay; `ASSERT_ENERGY` in `crates/solver/src/lib.rs` turns it on, with task M6-1D.
- **Notes of a valve's outlet are lost** in the default water mode: methane 0.3, carbon dioxide 0.7 from 250 K, 6 MPa to 1.2 bar gives 177.4 K, and nothing says that solid carbon dioxide may form. In free-water mode its density and glycol warnings come twice. Task M6-1C.
- A stream joined straight to a stream is named by neither 11.2 nor 5.1 and keeps its answer: the second stream is not solved, with the text of an unbuilt unit, and the solve is `failed`.
- The outlet of a valve that failed still says "that unit is not solved by this build yet". Task M6-1C.
- The aqueous phase of a petroleum fluid with more than 1 mass % of solvents would have neither a viscosity nor a reason. By reading the code; no recorded request has one. Kept in the report; `Fluid::viscosity` gives a unit a refusal.

**Checks.** V103, V104. Design example 14.1 (mixer) and 14.3 (valve) to 1e-8. cp0 of IF97's ideal gas against IAPWS-95's ideal part (IAPWS R6-95): +7e-5 at 300 K, +6e-5 at 500 K, -4e-5 at 1000 K (limit 5e-4). Phases of a state as streams of their own: the parent's bits. Joule-Thomson coefficient over a small drop: 2.8e-5 off (limit 1e-3).

**Speed**, old and new in turns, median of the ratios, two runs (20 rounds; 25 on the final code): benchmark 05 +1.3 and +0.8 %, three valves in a row on Peng-Robinson -19 and -20 %, a stream of 20 components -2 and +2.8 %, three valves on steam **+7.4 and +5.3 %: over the limit of 3 %**, accepted by the coordinator as a recorded failed limit. That is 15 us on 209: the steam states take 36 us and reading and writing the JSON 115. About 11 us are the graph, the unit objects and the solver's
bookkeeping, a fixed cost per flowsheet that no calculation repeats. The computer was shared, so the figures scatter by several per cent.

## D230. Lee-Kesler-Plocker: 16 K_ij fitted to measured data; what cannot be fixed, with its cause (2026-12-25; built by [Opus]; rulings by the M5 coordinator)

Repairs of D183's three failed limits. No limit was loosened, no point or paper dropped to pass. The model still has no user: hash unchanged (that of main, d9fbc8b104d26f04 since M6-1B).

| Failed in D183 | Before | After | Limit | |
|---|---|---|---|---|
| Measured bubble points, 41 binaries, 485 points | 6.52 % | **5.41 %** (Peng-Robinson 5.40) | 5 % | **still failed** |
| Pure hydrogen, 125 K, 150 atm | 1.4 % | 1.4 % | 1 % | **still failed**, cause known, cure rejected |
| Tables of 1975, 12 values at Tr 0.70 and 1.30 | 12 miss | 12 miss | one unit | **still miss**; ours confirmed at 40 digits |
| Found on the way: hydrogen's bubble points | 8 to 79 % | 4 to 10 % for 9 of 13 pairs | - | 4 pairs keep 8 to 22 %, warned above 10 |

**1. Bubble points.** The odd values of Table I are printed so (page image, p. 327), not typed wrong.
- **Rules, fixed before any fit.** The 491 + 138 points of D183 are the score set, never fitted on, run once. Training data: the ThermoML archive, other papers where it has any, else unused points of the same paper. A value is adopted only if cross-validation inside the training data (by paper; with one paper by temperature) lowers the average error by 1 point and a fifth, the folds agree within 0.02, and the density of the gas does not get worse. No pair may gain a false liquid-liquid split (none did).
- Eight values were committed before the single scoring run (a local commit, squashed since with the rest of the branch); **one was withdrawn after it** (methane + n-hexane, worse on data it had not seen: this project adopts no fit that fails its out-of-sample test). The official score stays that of the run, 5.41 %. Average error in P, %:

| Pair | K_ij before | after | Cross-validation | Score set | PR | |
|---|---|---|---|---|---|---|
| benzene + n-nonane | 1.034 | 0.996 | 14.9 to 4.5 | 24.0 to 7.4 | 5.4 | |
| benzene + methane | 1.234 | 1.246 | 16.3 to 2.6 | 19.1 to 4.2 | 34.5 | 5 training points, same paper as the score |
| carbon dioxide + cyclohexane | 1.054 | 1.001 | 23.3 to 11.1 | 22.0 to 8.8 | 6.3 | same papers; gas density not checked, no data |
| carbon dioxide + n-dodecane | 1.243 (Fig. 12) | 1.234 | 10.5 to 8.2 | 17.4 to 14.1 | 4.2 | |
| hydrogen sulfide + n-heptane | 1.058 (CO2's) | 1.042 | 13.2 to 8.0 | 14.0 to 8.3 | 2.7 | same paper |
| benzene + cyclohexane | 0.979 | 0.982 | 1.4 to 0.2 | 1.4 to 0.2 | 4.5 | same papers but one |
| methane + n-hexane | 1.304 | ~~1.302~~ | 2.4 to 0.8 | **8.1 to 9.0, worse** | 2.4 | **withdrawn, 1.304 stays** |
| cyclohexane + n-nonane | 1.021 | 1.009 | 5.0 to 2.1 | not in it | 4.7 | |

- Unsolved points 3 before, 3 after. Pairs within 5 %: 24 of 41 (before 23; Peng-Robinson 26). The 138 points of estimated pairs: 10.5 to 9.7 % (Peng-Robinson 5.2).
- **Rejected on density, though the bubble points gain** (density of the gas, % off, before and after): carbon dioxide with isopentane (0.43, 0.58), with cyclopentane (0.34, 0.56), with methane (measured: 0.36, 0.69; its training points all lie at 293 to 300 K), benzene + n-octane (0.83, 1.01). Remark of the coordinator: the estimated reference (Bell 2016) used for cyclopentane and n-octane hardly resolves 0.2 %.
- **Carbon dioxide + toluene rejected** (1.024 to 1.056 would give 27.9 to 5.8 % in cross-validation and a better gas density, 0.66 to 0.40): the ruling asked for proof that none of the 63 measured densities that get worse is an ordinary gas outside the range the model warns about. That proof failed: 55 lie outside it, and single-phase states the model calls gas get worse, e.g. 4.4 to 7.5 % at 383 K and 16.9 MPa. It keeps the estimate and its warning (14 %). Not scored with 1.056.
- **K_ij by temperature: none.** Nitrogen + n-pentane alone needs it (7.3 to 5.1), and its gas density gets worse (0.09 to 0.15).
- **Why 5 % still fails.** Carbon dioxide with C6 to C10 has 60 of the points and 7 to 27 % error, and the printed K_ij are already the best constants for them. With K_ij free on every isotherm most of the error stays, 4 to 14 %: it is the mixing rule, not K_ij. The limit stays recorded as failed; no further fitting (ruling).

**2. Hydrogen, pure.** The acentric factor 0 of Gunn, Chueh and Prausnitz is the cause. Fitted to the reference equation at 200 to 500 K it is -0.046, and 80 to 150 K is then within 0.71 % (before 1.39). It is **not adopted**, by the rule fixed for option B below. Below 80 K it is the worse value too (40 to 75 K: 0.33 to 0.93 % on average). For pure or nearly pure hydrogen GERG-2008 (D184) is the better model, once that package exists. Helium stays: no K_ij with anything, and above about 42 K outside the range of the model.

**3. Hydrogen, mixtures.** D183 had no measured point; its printed K_ij miss by 8 to 79 %. New data: 538 points of 13 binaries. 131 of them, from the public archive, are in `validation/literature/hydrogen-bubble-points`; the other 407 are not, because their two sources (the IUPAC Solubility Data Series and an authors' version) give no licence to reproduce them (ruling). The README there gives papers and pages. The 407 typed points were typed twice from page images and compared by script: no difference. Two options, both cross-validated as above:
- **A**, acentric factor 0 and K_ij refitted; **B**, -0.046 and K_ij refitted. Rule: B only if no pair is more than 1 point worse than in A. It is worse for methane (4.2, 5.7), ethane (8.5, 10.6), propane (7.0, 8.6), n-butane (9.5, 26.2), n-hexane (13.3, 17.1), benzene (3.9, 8.5) and others. **A.** So the pairs without data needed no shifted K_ij.

| Hydrogen with | K_ij before | after | Error before, % | Cross-validation, % | PR | Gas density against the reference, % |
|---|---|---|---|---|---|---|
| methane | 1.216 | 1.263 | 39.9 | 4.2 | 40.8 | 0.49 to 0.35; 391 measured 0.88 to 0.64 |
| ethane | 1.604 | 1.638 | 22.7 | 8.5 | 47.4 | 0.65 to 0.55 |
| propane | 1.826 | 1.908 | 79.2 | 7.0 | 48.2 | 0.59 to 0.42 |
| n-butane | 2.093 | 2.152 | 32.4 | 9.5 | 38.6 | 0.44 to 0.29 |
| nitrogen | 1.080 | 1.129 | 52.4 | 6.1 | 43.6 | 0.27 to 0.18; 399 measured 0.31 to 0.20 |
| carbon monoxide | 1.085 | 1.159 | 78 (median) | 3.9 | 43.9 | 0.89 to 0.58 |
| carbon dioxide | 1.624 | 1.663 | 18.6 | 8.6 | 32.0 | 0.49 to 0.39; measured gas 0.17 to 0.11 |
| benzene | 2.318 (Fig. 13) | 2.399 | 25.8 | 3.9 | 35.9 | no data |
| toluene | 2.499 (Fig. 13) | 2.584 | 51.8 | 8.0 | 49.8 | no data |
| n-hexane | 2.456 | kept | 22.2 | folds 0.042 apart | 34.4 | |
| n-heptane | 2.634 | kept | 11.2 | folds 0.029 apart | 28.3 | |
| cyclohexane | 2.431 (Fig. 13) | kept | 7.8 | no gain | 50.6 | |
| methylcyclohexane | 2.557 (Fig. 13) | kept | 8.2 | no gain | 51.9 | |

- **On 191 rows of the same papers that no fit used,** with the fitted K_ij, % (Peng-Robinson): methane 1.9 (42), propane 2.5 (58), n-butane 3.5 (33), benzene 1.5 (27), nitrogen 4.9 (39), carbon monoxide 6.5 (39), carbon dioxide 8.2 (29).
- That every gas density with a reference improves, though none was fitted, speaks for the refit. One exception, measured: carbon dioxide's dense fluid at 20 to 49 MPa, 0.76 to 0.83 %.
- Carbon monoxide: with the printed value 5 of 29 points have no bubble point below 1000 MPa, so the median stands for the mean. Its measured densities in the archive (10.1021/je700307r) are about four times those of any model and were not used (README of the data).
- **Warnings:** n-hexane "do not use its bubble points or the hydrogen dissolved in the liquid", as Peng-Robinson is no better; n-heptane with its error; every untested hydrogen pair (ethylene, n-pentane, the rest of Figure 13) says so and what the others were found to be.

**4. The tables of 1975.** A second route (volume by bisection, properties from the Helmholtz energy by numerical derivatives, 40 digits) gives our 12 values to 1e-8. Excluded as cause: an error of one volume or of both, constants rounded in print (even 30 roundings leave 11 misses), the single precision of an IBM 360. The print contradicts itself at Tr 0.70 in two places, now a test: log(f/P)1 leaves the integral of the printed Z1 by 1.5 units between Pr 1.5 and 5, where rounding allows 1.03 (the two misses of Table 8 carry that fault); Table 14 has a break at Pr 1.2. For the other misses of Tables 13 and 14 the cause is unknown.

**Choices of the builder:** at least 5 training points; a pair with fewer from other papers takes its own paper's too; a training point the model cannot solve counts as 20 % (hydrogen 50 %) in the search for K_ij.

## D231. Gas or liquid for every model, also one without a Helmholtz energy, and never silent (2026-12-25; built by [Opus]; rulings by the M5 coordinator; amends D163 and D170, settles the blocking note of D183)

**Fault.** `dense_fluid` tells a dense gas from a liquid by expanding it, with the Hessian of F(T, V, n) (D170). Lee-Kesler-Plocker has no F, so the search failed, and a failed search was named "liquid" without a word.

**Rule for a model without F.** The same question, asked at falling pressure instead of growing volume, with ln phi and its derivatives at T, P only (`dense_fluid_at_pressure`):
1. Where the model has a vapour and a liquid root, the root tells, as before (THERMO-DESIGN 4.5, rule 1).
2. With one root, follow it at constant T to lower pressure, 5 % in volume a step, until delta_ij + sqrt(z_i z_j) d(ln phi_i)/dn_j stops being positive definite. This is the same limit of stability as that of F at T, V. The sign of the cubic form along the eigenvector tells the side of the new phase: looser, a liquid; tighter, a gas.
3. The branch ends and only a looser root is left: a liquid. No pressure left and still dense (Z below 0.001): a liquid. The ideal gas is reached: a gas.
4. D163's guard holds where it condenses below the average critical temperature; there the critical temperature is found by cooling at 10 times the average critical pressure. A fluid whose limit of stability has gone below zero pressure where it starts to boil has none.

`name_phase` takes this way by itself when `helmholtz` refuses the state. The phase identification parameter needs F as well and is not used there. A gap of up to 1 % in pressure in the model's answers is stepped over (Lee-Kesler-Plocker has one of 0.16 %).

**Never silent.** `expansion`, `dense_fluid` and `critical_temperature_below` return errors. The error of a name gives the state and the model's own words, by which a package names itself; the trait has no name to give (step P1). `DenseFluid` has two new answers: `Unstable`, the state is past its limit, no phase; and `CriticalPointUnknown`, the guard's search failed.

A flash or a stream goes on without an answer (ruling of the coordinator, 2026-12-25). `stream.rs` and `saturation.rs` turn an error and both of these answers into a name and one warning in plain words, "gas or liquid could not be decided for the phase at 5.08 K, 3 bar: ..." (`UNDECIDED_WARNING`), of a saturation point only where the point is reported, and once (D234); the model's own error stays in the functions:
- a model with F keeps the name it had, counted as a liquid; no number changes. **Not strictly guaranteed by the code:** in `critical_temperature_below` a failure at one temperature used to count as "does not boil" and the search went on to lower ones; now it ends as `CriticalPointUnknown`. No case is known in the random states, and for hydrogen and helium every lower temperature fails too;
- one without F, where its own way fails too, is named by the mole-fraction average of its critical temperatures. That average is a poor judge (below), so it is only this last resort;
- without such a temperature it is an error that names the state.

**The other way compared:** T against the mole-fraction average of the critical temperatures. Wrong for 4,784 of the 21,610 cubic states below, 2,604 of them more than 1 % from Tc; the pseudo-critical temperature of Lee-Kesler-Plocker is wrong for 1,658 of 6,960. Used only as the last resort above, with the warning.

**Tests** (`crates/flash/tests/gas_or_liquid.rs`; limits fixed by the coordinator before the first run)

| Test | Result | Limit | |
|---|---|---|---|
| Peng-Robinson and SRK, 30 mixtures, against the way by volume: gas or liquid | 0 of 29,355 names differ (21,610 of them reach the search) | 0.1 % | met |
| The same, the reason for "liquid" | 84 differ (0.29 %), at 0.5 and at 0.95 to 0.999 of Tc, see below | none: the limit is about the name (ruling of the coordinator) | recorded |
| 2,000 random mixtures of 12 compounds, hydrogen to n-eicosane, weights over four decades (added after the other results, 2026-12-25) | 0 of 67,998 names differ, 454 of them without a critical point | 0.1 % | met |
| Lee-Kesler-Plocker, 47 pure compounds, 0.5 to 1.5 Tc, to 0.05 % from Tc | 21,150 states, none wrong | to 0.1 % | met |
| Its mixtures on their own bubble and dew curves | 11 mixtures, 6,960 states, none wrong, the closest 0.03 % from Tc | 10; to 1 % | met |
| Natural gas at 300 K and 300 bar; oil at 300 K | gas; liquid | | met |
| Whole range of the model, 12,000 states | 7,017 gas, 3,649 liquid, 1,324 no phase, 10 critical point unknown, no error | none silent | met |
| CPA: water, methanol + water, TEG + water, 77 states | all right, both ways | | met |
| A model that fails: everywhere, on the way, or only beside its composition | an error each time | no name | met |
| Time, 10 compounds, cubic: by pressure against by volume | 0.4 to 1.7 times (0.1 to 1.1 ms) | 5 | met |
| The same without a critical point, against the search of D170 | by volume 2.1 to 4.0 times (8 to 16 ms, was 3.3 to 4.2), by pressure 0.03 to 1.4 | 5 | met |
| Time, Lee-Kesler-Plocker, 9 compounds | 0.01 to 0.75 ms | report | |
| Validation, 664 cases, and 671 with M6-1B | hash eb9bc16abe4202be, then d9fbc8b104d26f04, as main's; 1 failed search in 2 cases, V075 helium | unchanged | met |
| 1,264 requests to `solve` (M6-1A's set) and 4,830 of M6-1B's, main 69595db against this | every answer the same, byte for byte; no failed search | none moves | met |

- **The 84.** The name is the same, liquid. 44 are a sour gas at half its Tc: by volume it drops a heavy liquid at negative pressure (`NoCriticalPoint`); the way by pressure ends at zero, still dense (`Liquid`). 40 are the hydrogen gas of the next paragraph: the old search fails, the new one finds that there is no critical point.
- At 54 of these states the expansion itself ends otherwise: those 44, and 10 dead-oil states 0.2 % above Tc where the 5 % steps of one way or the other pass over a narrow split. Both ends mean a gas there.
- Cold bubble points of the sour gas and of carbon dioxide-rich gas split into two liquids; the stability test shows it, and they are left out as no phase.
- Above omega 0.40, its reference fluid, the liquid volume of Lee-Kesler-Plocker shrinks with falling pressure just before the branch ends. The sign of dv/dP is therefore not taken as a limit.

**Failures of the search in the cubic models**, silent until now. The guard starts from a volume of b / 0.95, b by the classical constants; hydrogen and helium have a larger b when cold, so the model refuses the start:
- Pure helium, both equations, seen at 5.076 and 5.15 K from 2.2 and 3 bar. **It stays a liquid, with the warning, and its numbers stay** (ruling of the coordinator): helium's measured critical temperature is 5.195 K, so the name is right. What is off is the model: with the effective constants its own critical point lies lower, between 5.0 and 5.076 K, and the way by pressure therefore says gas. Of the validation cases only V075 helium (Peng-Robinson and SRK) asks there, at 5.076 K and 50 bar.
- Hydrogen 74, nitrogen 25, methane 1 % at 55 to 58 K, from 453 bar (Peng-Robinson) and 987 bar (SRK): the name is right, as there is no critical point.

**An isotherm flatter than a cubic's** (GERG-2008; found by D184). `critical_temperature_below` started 0.1 % below the critical temperature, where the limit of stability of such a model lies more than 10 % in volume from the critical point, farther than `critical_point_near` looks: it found nothing, and a dense gas between its critical temperature and the average one was a liquid. Now, where that first attempt finds nothing, the start is brought to 1e-7 below and tried once more. What the first attempt finds is unchanged, and no name of the 35,640 cubic states changes.
- A test model whose limit lies at 1 +- (1 - T/Tc)^(1/4) of the critical density (18 % away at the old start) is right on both sides of its critical temperature.
- With GERG-2008 (tried on D184's branch; methane is in `crates/flash/tests/gerg.rs`): the critical temperature of 20 of its 21 compounds is that of `critical_point_near` (methane 190.5640 K), helium's lies below the 10 K at which the search ends. Five mixtures agree with their envelopes to 1e-6 K and are named rightly from 0.8 to 1.3 of the critical temperature, 0.5 % from it included.

**Found by the speed test** on a gas of 90 % methane with a trace of n-eicosane, which none of the 30 mixtures resembles; in the way by pressure only, corrected:
- the path followed the root of lowest Gibbs energy, which changes to the gas while the liquid goes on, and took that for the end of the liquid;
- "no pressure left" was taken for boiling at a critical point: 89 of the random states became gases.
Hence the random mixtures as a test.

**How the warning reaches the user.** `note` in `crates/unitops/src/fluid/eos.rs` gives it the level "warning" (`fs_flash::is_undecided_warning`), code `Flash`, in the order it had. No answer changes by it: none of the 6,094 recorded requests has the text.
- **It shows on feeds only.** A valve's outlet drops its notes on main until M6-1C is merged.
- **`solve` cannot give it for helium or hydrogen today.** It leaves out their effective constants (D75) until D232 (D233, which this finding led to); without them the search does not fail.
- The notes of a search at a vapour fraction (`SaturationResult::notes`) do not pass through `note`. Where a point is found they are dropped, as all of that list always were; where none is found they are part of the reason of the missing value or of the stream's error, without a level. For a model without F that would hide the warning of a point that was kept: to be settled in P1.

**For the next steps.** GERG-2008 (D189) needs nothing more here for its names. P1: `stream.rs` must ask `name_phase` for a single phase and for the loosest of several, not `label`; `labels` and `dense_gas` there are still written for the cubic models.

## D233. One configuration of the equation of state: `solve` had left out three parts of it (2026-12-26; built by [Opus]; rulings by the M5 coordinator; found by D231)

**Fault.** `build_model` (`crates/api/src/build.rs`) made its own `EosConfig` and set only the family and the k_ij. Left out, in every request to `solve` since each was built:
- `multiphase_trial` (THERMO-DESIGN 7.2 item 4): no trial phase of pure water, carbon dioxide, hydrogen sulfide, alcohol or glycol, so **a liquid could be missed**. Water 56, carbon dioxide 38, n-hexadecane 6 % at 341 K and 1.2 bar was 94 % vapour and 6 % oil; 44 % of the stream is liquid water.
- `alpha_k1` (D180): diethylene glycol boiled 3.7 to 5.6 K too low from 10 to 40 kPa;
- `quantum` (D75): the effective constants of hydrogen and helium.

The validation goes through `CubicEos::from_set`, which sets all three, so no case saw it.

**Built.**
- `EosConfig::of(set, family)` makes the complete configuration and is the only place that does. `from_set`, `characterised_package`, `solve`, and the validation (`targets.rs`, `identities.rs`) use it; what a caller wants otherwise it changes afterwards, in sight. `fluids_in_use.rs`, `mixture_density.rs`, `water_dew.rs`, `water_content.rs` and `water_pairs.rs` start from a finished equation and change its k_ij: they were right and stay. `EosConfig::new` is left for constants without a compound.
- **One exception in `solve`:** hydrogen and helium stay without their effective constants (`without_quantum_gases`), because their k_ij were not fitted with them. D232 removes it with new k_ij.
- `crates/api/tests/eos_config.rs` compares a request's configuration with `from_set`'s, field by field, for every compound alone and all together in three packages. It takes `EosConfig` apart without `..`: a new field stops it from compiling until it is handled.

**What moves.** Of 6,094 recorded requests 14, none in its number of phases; of the 671 cases none (hash d9fbc8b104d26f04 without the new ones, d45cbe44055e70f9 with them).

| Requests | What | Cause | Judged by |
|---|---|---|---|
| 10, a natural gas of 21 compounds (V056), 1 to 5 bar | bubble temperature, 78 to 84 K before, 99 to 105 K now | trial phase | the old points were not stable: there G/RT of the stable state is 0.003 to 0.011 lower, with a liquid rich in carbon dioxide. Of the five different new ones three are stable, two (100.3 and 100.5 K) are not, by 0.0003 |
| 1, gas S with a trace of water at a valve's outlet | bubble temperature, 139.67 to 139.70 K | trial phase | three phases beside both |
| 2, gas S, free water | the refused bubble point named in a reason, 139.13 to 139.68 K | trial phase | no value before or after |
| 1, water + 41 % diethylene glycol | enthalpy, heat capacity, dew pressure | `alpha_k1` | D180 |

One test held an old answer: a lumped gas of Pedersen et al. at 110 K and 1 to 2 GPa has a second phase, 0.6 % rich in carbon dioxide, G/RT 0.001 lower (`alpha_limit.rs`).

**Random states** (own check): 6,000 mixtures of water, carbon dioxide, hydrogen sulfide, methanol or a glycol with gases and oils, 48,000 states of 200 to 500 K and 1 to 316 bar. The trial phase changes 499 (1 %); in 497 G/RT falls or stays.

| | Above 273 K, at most one glycol | Below 273 K | Two glycols or more |
|---|---|---|---|
| States | 28,425 | 9,167 | 10,408 |
| Gain a phase; largest fall of G/RT | 306; 0.86 | 119; 1.15 | 55; 0.05 |
| Same number, another state | 14; 0.52 | 0 | 5; 0.17 |
| Three-phase answers that fail a second stability test, off / on | 16 / 15 | 31 / 31 | 66 / 67 |
| Answers of one or two phases that fail it, off / on | 356 / **37** | 140 / 21 | 107 / 50 |

The second test grows a new phase from each compound, from each phase and their means, and from the Wilson values. A negative tangent plane distance is proof, whatever the start. **D233 takes the failures in ordinary states from 372 to 52**: (a) 15 with three phases, limit 1 below; (b) 37 with one or two, limit 2. Lowest with the trial phase on, above 273 K: -4.4 RT with one phase, -0.85 with three.

**Known limits** (rulings of the coordinator; the lead of milestone 6 agrees; nothing of it repaired here)
1. (a) The flash stops at three phases and does not test them again (`multiphase.rs`). So another start can end in a poorer state. Two of the 48,000 are worse than without the trial phase:
   - SRK, 200.580 K, 9,920,454 Pa: ethylene glycol 0.045597, n-hexadecane 0.124115, propane 0.049360, carbon dioxide 0.743621, ethane 0.006065, triethylene glycol 0.031243. G/RT -9.354101 without, -9.213820 with it. Neither answer is stable.
   - Peng-Robinson, 259.670 K, 1,333,207 Pa: triethylene glycol 0.053567, methane 0.081209, ethylene glycol 0.025682, n-decane 0.068306, nitrogen 0.601913, benzene 0.169324. G/RT -3.859595 without, -3.853969 with it. The first is stable, the second not.
2. (b) **A liquid can still be missed** (D234 repairs it): 37 of the 28,425 ordinary states, nearly all an oil in a liquid rich in glycol or methanol (triethylene glycol 97.8 %, n-hexadecane 1.6, methane 0.7 at 292 K and 27 bar). The oil gets no trial phase. With one for every compound 1 of the 37 is left.
3. Of the recorded requests 458 streams have three phases (free-water mode apart, where the water is pure by rule); 55 fail the second test, all of them crude oils from an assay, as before D233. These oils, without water or gas, split at 15 C and 1 atm into three liquids, 0.1 to 1.5 % of them of molar mass 1,250 to 3,400: a fault of its own, not looked into.

The second test takes 2.3 ms for a three-phase stream, the flash itself 1.1 ms (all starts, not tuned).

**Three plain examples**, Peng-Robinson, `solve` before and now:

| Feed, mole % | State | Before | Now | G/RT lower by |
|---|---|---|---|---|
| water 30, carbon dioxide 10, methane 10, n-hexane 20, n-decane 20, n-hexadecane 10 | 90 C, 5 bar | gas 55.8 % with 52 % water in it; no liquid water | gas 26.8 % with 14 % water; liquid water 25.9 % | 0.233 |
| water 55, carbon dioxide 38, n-hexadecane 7 | 70 C, 1.5 bar | gas 92.9 %; no liquid water | gas 48.0 %; liquid water 44.9 % | 0.319 |
| water 10, methane 10, propane 5, n-hexane 74, n-hexadecane 1 | 50 C, 50 bar | one liquid with 10 % water dissolved | oil 90.2 %, liquid water 9.9 % | 0.306 |

**New cases**, through a request, enthalpy basis named, limits fixed before the first run. All pass; all but some of the boiling points with water fail on the code before.
- V220: diethylene glycol's boiling points at 10 to 40 kPa within 1.4 K (limit 2.5), with water at 70 and 100 kPa within 1.5 K (limit 2).
- V221: three streams of gas, oil and liquid water, with hydrogen sulfide or carbon dioxide: three phases, equal fugacities to 6e-13, 0.27 to 0.76 RT per mole below the best two-phase state, no further phase. New target `api.equilibrium`.

**Time.** A PT flash of the random mixtures 12 % more: over the limit of 3 %, accepted by the coordinators of milestones 5 and 6, because the old answers were wrong. First measured with two programs one after the other (224 and 251 us); again in turns, 3,200 states, 41 rounds, twice: +12.7 and +12.0 %. **Corrected 2026-12-26 (D234):** benchmark 05 was given as +23 %, two programs one after the other; it is +1 %. The computer's clock jumps between two speeds, 8.7 and 12.2 ms for the same program.
Measured again with both engines in one program, in turns, ratios within each round, repeatable to 1 %: benchmark 05 +1 % (without bubble and dew points +4), a stream of 20 compounds +3, a rich gas with water +4; single flashes of dry gas 0, with water or acid gas +3 to +23, glycol with crude cuts +60 to +98.

**Open**
- Water + n-decane, half each, Peng-Robinson, 6.9 bar at -3,260,422.5 J/kg: the trial phase changes nothing. The flash still returns -3,292,517 J/kg at 432.82 K (2,572 J/mol short), and says "the enthalpy jumps without a change of phase", which is wrong: below 432.82 K there are two liquids, above it a liquid and 54 % vapour. For the lead of milestone 6; `ph.rs` not touched.
- A bubble point is accepted after a stability test without the trial phases (`saturation.rs`), so the two points above and others like them can be metastable.

## D234. An oil in a liquid of glycol or methanol gets a trial phase of its own; flashes that gave up converge; faster evaluations (parts (b) and (c); 2026-12-26; built by [Opus]; rulings by the M5 coordinator; amends THERMO-DESIGN 7.2 item 4 and 8.2; closes known limit 2 of D233)

**Fault.** With more than one phase to look for, only water, carbon dioxide, hydrogen sulfide, alcohols, glycols, and the heaviest and the lightest compound had a trial phase. An oil between methane and triethylene glycol had none and was missed: 37 of 28,425 ordinary states of D233, 925 of 168,000 in all sets below. All fail already at the two-phase stage.

**Rule.** For each other compound i present: d_i = ln phi_i(pure) - ln x_i - ln phi_i(x), how far the pure compound lies above the tangent plane of the reference phase. **The two with the lowest d below 8 get a pure trial as well** (`multiphase_trials`; also in the envelope's three-phase check).
- `ThermoModel::pure_ln_phi` is new, with a default through `eval`, so no other model changes; the cubic solves the cubic of one compound (against the default to 1e-12, every compound and family). Pure values are computed once per flash.
- 8 comes from set 1 alone: 5,297 of its 50,350 trials found a phase, the farthest at d = 7.55. As a cut it does little; the order by d is what helps.
- The model does not say what is a hydrocarbon, and need not: the rule for every compound did as well as the rule for hydrocarbons, also with hydrogen, helium, oxygen and nitrogen present (set 7).

**Candidates**, states whose G/RT lies above the lowest found by any of them. The limits were written down before the first run. **The thresholds (d below 8, at most four, and two for comparison) came from set 1 alone and were fixed before this rule ran on sets 2, 4, 5 and 6; but set 2 had been seen with the first candidates, and the choice of two instead of four was made after sets 2, 4, 5 and 6. Sets 7 and 8 were run after that choice.**

| Set | before | heaviest oil only | every compound | four spread | four of lowest d | **two of lowest d** | Raoult's liquid |
|---|---|---|---|---|---|---|---|
| 1: 48,000 states, 2 to 6 compounds | 105 | 2 | 0 | 0 | 0 | **0** | 0 |
| 2, 5, 6: 72,000 states, 8 to 14 compounds | 723 | 37 | 4 | 5 | 5 | **6** | 7 |
| 4: 48,000 dry states | 97 | 96 | 0 | 1 | 0 | **0** | 3 |

"Every compound" is itself wrong at four states. Dry gas gets the trials too: 97 of its 48,000 states were wrong, 72 of them without carbon dioxide or hydrogen sulfide (ruling).

**As built**, against the code before, 144,000 states (sets 1, 4, 6 and a fresh set 8): 702 get a lower Gibbs energy, **none a higher one**. Answers of one or two phases that fail the later stability test, above 273 K with at most one glycol: 37 to 1 (set 1), 94 to 4, 65 to 3, 19 to 0 (dry). Set 3, 1,920 process streams of 5, 20 and 40 compounds, against a trial for every compound: same number of phases and same Gibbs energy in 1,912; the other eight failed with every engine until part (c).

**What moves.** 1 of 6,094 recorded requests, no phase count (native and wasm32 give the same 6,094 answers): a dew pressure of a wet condensate at 327.9 K, 65.9 to 57.4 kPa in the feed and 45.7 to 38.8 in the outlet. The old value was the dew point of pure water (gas and pure liquid water are in equilibrium at 65.904 kPa; the M6 lead's own code gives 65.905). The oil, 70 % n-decane, that drops out first, at 57.393 kPa (57.394), was missed (tangent plane distance of the gas -0.13 at 65.8 kPa).
Of the 35,315 numbers of the 676 cases one, a counter: 3 instead of 1 trials without an answer in the envelope check of V072.

**Part (c): flashes that gave up.** In 27 of 121,920 states (sets 1, 3, 8, dry) the flash ended in an error although two or three phases exist.
- "did not converge in 50 iterations" (25): the full Newton step always meets a bound, so every step falls back to one substitution (D109's rule), which gains about 1.5 %; in the seven streams of set 3 the same iteration ends after 57 to 233.
- "invalid K-value: inf" (2): the extrapolation of the substitution, an optional shortcut, overflowed and ended the flash.

**Rule (ruling: P2).** The first 50 iterations stay as they were. A flash without an answer after them gets 50 more, in which 8 substitution steps in a row are followed by one Newton step with a trust region inside the bounds. An extrapolation with a K-value of zero or infinity is dropped. A flash without an answer after 100 is an error, as before.
- All 27 end, the seven slow streams of set 3 after 57 to 64 iterations; **no bit of the other 121,893 changes**. The same step from the start of the iteration was refused: it changes last digits in 59 states, and begun after 20 or 30 substitutions it makes one or two working flashes fail.
- Steps of the second round: each is taken only if the Gibbs energy falls, by the rules of the first; the tolerance at the end (1e-10) and the stability test after it are the same. In the 25 slow flashes the energy falls in all 199 Newton and substitution steps. The other 36 steps, at the very end, are taken because the fugacity residual falls (D109: predicted decrease below 1e-12); the decrease from the gradients is positive in all of them, the difference of the two energies shows at most +1.1e-13, rounding. Accepted by the coordinators of milestones 5 and 6.
- Today's iteration run on to its own end gives the same phases in all 25: for the seven streams the amounts differ by at most 2.7e-12, the mole fractions by 1.2e-12; for the 18 random states by 1.1e-11 and 4.2e-11.
- The stream with three phases (G/RT -4.0374): a trial for every compound finds the same three phases and the same Gibbs energy to the last bit; so in all 27.
- A flash that fails takes about twice as long until it says so, 50 against 100 iterations: 1.4 to 2.8 ms with 11 compounds, 3.3 to 6.5 with 21, 19 to 36 with 41.
- 6,094 requests: none moves, native and wasm32 alike; the cases: none moves. With the cases V223 the hash is 10000b335b58e90d (685 cases).
- Callers that hide a failed flash (enthalpy, entropy, vapour fraction, bubble and dew points): 746 requests within 30 K of 24 of these mixtures. 125 errors became answers (98 at given temperature, 14 at given enthalpy, 13 at given entropy); no answer moved.
- Time: ratio 0.95 to 1.02 on 19 requests and flashes, 1.00 on the random mixtures.
- Test: `crates/flash/tests/second_round.rs`, with a model whose steps are so short that 100 iterations do not suffice.

**Speed.** An evaluation of ln phi computed the first and second temperature derivatives of a, which nobody read; with derivatives of ln phi still the second. Both are left out now, and a_ij is computed once per pair. **Same bits** (a test of 300 random mixtures; no case or request moved by it).

| PT flash, ratio to | D233 | the code before D233 (b8a358c) | limit against D233 | |
|---|---|---|---|---|
| L4: 5 compounds with TEG; with methanol | 1.09; 1.08 | 1.17; 1.21 | 1.10 | met |
| L4: 20: gas, condensate, water; 75 % TEG; TEG + 17 cuts | 0.83; 0.87; 0.83 | 1.00; 1.07; 1.32 | 1.15 | met |
| L4: 40: TEG; water, with 37 cuts | 0.82; 0.84 | 1.62; 0.86 | 1.25 | met |
| L5: dry gas of 18; with acid gases, 20 | 0.90; 0.84 | 0.90; 1.02 | 1.02 | met |
| L5: dry gas of 5 (0.08 ms) | 1.40 | 1.40 | 1.02 | **failed** |
| L5: benchmark 05, the flash of its feed; after the valve (0.05 ms) | 1.19; 1.20 | 1.31; 1.29 | 1.02 | **failed** |

| Whole request, ratio to | D233 | b8a358c |
|---|---|---|
| benchmark 05; without bubble and dew points | 1.03; 1.12 | 1.04; 1.17 |
| stream of 20 compounds; without | 0.80; 0.96 | 0.82; 1.01 |
| rich gas with water; without | 1.00; 1.03 | 1.04; 1.02 |

The random mixtures of 2 to 6 compounds (set 1): 1.10 times D233, 1.23 to 1.27 times b8a358c. **Failed** (over the 3 % D233 was held to), accepted by the coordinators of milestones 5 and 6.

Measured as D233's corrected times: three engines in one program, in turns. Without the faster evaluation L4 failed too (first count, less exact: 75 % TEG 1.21, 40 with water 1.34 to 1.56). The failed limits are accepted by the coordinators of milestones 5 and 6 for correctness; the limits were not changed.

**Cases** V222, through a request: (a) to (c) oil in triethylene glycol, oil in methanol, gas and oil over ethylene glycol; blocking. (d) n-hexane in ethylene glycol against measurement (10.1021/je900295u): 36 % low to 48 % high, report only, its tolerance set after the values were known. V223, five of the streams that ended in an error: glycols with crudes in 10, 20 and 40 cuts, water with methane and crude; blocking. Tests: `crates/flash/tests/second_round.rs`, `crates/flash/tests/oil_trial.rs`.
A measured mixture of two compounds cannot judge the trial phase, for both have one anyway: on 59 tie lines the engine before gave the same phases. **What it does show:** with today's k_ij triethylene glycol with benzene or toluene never splits (0 of 65 feeds inside the measured gap), ethylene glycol with benzene in 4 of 30.

**Open**
- Part (a), the flash that stops at three phases (`multiphase.rs`): waits for the first stage of M6-1D.
- **Separate fault: a crude oil alone splits into three liquids.** ECCC oil 511 in 10 cuts, Peng-Robinson, 288.1 K, 1 atm: 99.2 % oil, 0.7 % of molar mass 1,499 and 0.06 % of 3,392.

