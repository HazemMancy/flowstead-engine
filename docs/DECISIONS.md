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
