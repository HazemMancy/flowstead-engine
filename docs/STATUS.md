# Flowstead Engine: status

Read this file first in every session. It says what is done, what fails and by how much, and what to do next.
Update it at the end of every session.

## Now

- **Phase:** milestone 1. M1-1 to M1-4 done.
- **Last session (2026-11-13, [Opus]):**
  - M1-4 `fs-components`: compound types, `data/SOURCES.toml` and `data/compounds/*.toml`, a build step that refuses
    any value without an allowed source (D34), database lookup by name, alias or CAS, `ComponentSet`. Seed data:
    methane and water.
  - Cloud environment `flowstead-engine` created for this repository (owner approved): allows `webbook.nist.gov`
    (now reachable: task M1-9 unblocked) and `tpcloud.thermophys.com`.
  - The owner's species page at tpcloud.thermophys.com could not be read: the site's Cloudflare protection blocks
    automated access. Waiting for the owner to upload a saved copy or paste the list.
- **Passing:** 12 `fs-components` tests (9 fixtures for the refusal rules), 7 `fs-units`, 23 `fs-numerics`; the
  library tests also as wasm32. A deliberately broken data file failed the build. fmt and clippy clean.
- **Failing:** nothing.
- **Component data table (owner's task, 2026-11-13):** `data/components.csv` for the 18 batch-1 and R6
  components, built by `data/tools/build_components.py` from NASA Glenn, IAPWS-95, CoolProp (Wikidata step written,
  host not reachable here); check report `data/components_check.md`: 491 comparisons, 42 outside tolerance, 6 empty
  cells with reasons (D35). Finding: HYSYS's ideal-gas Cp is up to 3.1 % above NASA's (CO2 at 25 C).
- **CI:** green for M1-3 (run 43499937205) and M1-4 (run 43501628747).
- **Not validated:** no thermodynamics yet.
- **Waiting for the owner:** HYSYS_REQUESTS batch 2 (R7, R8, R9); the thermophys species list; PDFs of the papers
  whose constants were written from memory (Peng-Robinson 1980; Hankinson-Thomson 1979; Thomson-Brobst-Hankinson
  1982; Reid-Prausnitz-Poling 1987 App. A; Passut-Danner 1972), for tasks M2-7 and H-4.

## Next step

**[Opus] M1-5** (data entry for the 62 compounds of DATA_SOURCES section 4, from class A sources; coverage table),
M1-6 (ideal-gas Cp, H, S), M1-9 (NIST cross-check, now reachable). The next [Fable] task is M2-3.

## HYSYS parity tasks

| Task | Tag | What | Done when |
|---|---|---|---|
| H-1 | [Fable] | **Done 2026-11-13 (VALIDATION 8.5, D28 to D30).** Analyse batch 1 of HYSYS_REQUESTS: derive the entropy datum (test hypothesis H1), identify the water alpha function and its switch (data show it between 275 and 280 C, not at 467.5 K), compare HYSYS's Tc, Pc, omega, k_ij, heats of formation and ideal-gas Cp with the planned sources; update THERMO-DESIGN 6.2, DECISIONS D23 / D24, VALIDATION | written analysis; V006 (b) and V024 reference calculation inside tolerance, or the remaining gap explained |
| H-2 | [Opus] | Case files for V006 (b), V024 (run 1 with HYSYS inputs, run 2 with the database), V031 to V037, generated from `points.csv` (needs M1-8's case format in code) | cases load; blocking flags as VALIDATION says |
| H-3 | [Opus] | `reasons` map (D20): `ReasonCode` enum, serde, the "number or reason, never neither" test | test green on all cases |
| H-4 | [Opus] | Obtain Passut and Danner (1972) and Peng and Robinson (1980); compare with the owner's HYSYS readout (R1) | comparison table committed |

## Model tags

- **[Opus]**: default for implementation.
- **[Fable]**: equation-of-state derivatives, stability and flash convergence, three-phase and free water, phase
  envelope, hydrates, the recycle solver, and any bug that survives two attempts on the default model.
  When a [Fable] task comes up during a default-model session: stop and tell the owner to switch with `/model`.

Each task ends with: tests green, `cargo fmt`, `cargo clippy -D warnings`, docs updated (STATUS, and DECISIONS /
VALIDATION when touched), commit, push.

## Milestone 1: workspace, units, components, ideal gas

| Task | Tag | What | Done when |
|---|---|---|---|
| M1-1 | [Opus] | **Done 2026-11-13, CI green.** Workspace skeleton exactly as ARCHITECTURE section 2: crates (empty but compiling), workspace lints, `rust-toolchain.toml`, `clippy.toml` with the disallowed-methods list of section 8, CI workflow (fmt, clippy, test native, build wasm32) | CI green on an empty workspace |
| M1-2 | [Opus] | **Done 2026-11-13.** `fs-numerics`: `consts`, `math` wrappers over `libm`, `cubic_real_roots` (THERMO-DESIGN 1.5), `lu_solve`, `cholesky_solve`, `modified_cholesky_solve`, `brent`, `safeguarded_newton`, `sum` | unit tests incl. cubic roots for 10 000 random coefficient sets against residual `< 1e-13`; liquid-like roots `Z ~ 1e-4` accurate to 1e-14 relative |
| M1-3 | [Opus] | **Done 2026-11-13.** `fs-units` with all quantities and units of Flowstead's test-vector file | VALIDATION V001 passes with the vectors in `reference/flowstead/shared/units/test-vectors.json` |
| M1-4 | [Opus] | **Done 2026-11-13.** `fs-components`: types, `build.rs` reading `data/compounds/*.toml`, `data/SOURCES.toml`, source and licence checks, `Database`, `ComponentSet`, aliases | build fails on a value without a source (test with a bad fixture) |
| M1-5 | [Opus] | Data entry for the 62 compounds of DATA_SOURCES section 4 from class A sources; coverage table printed by the build; list of gaps reported to the owner | every value sourced; coverage table committed in `docs/DATA_COVERAGE.md` |
| M1-6 | [Opus] | `CpIdealGas` forms with analytic integrals (THERMO-DESIGN 6.1); `thermo::ideal` h and s on both bases (6.2) | V002 to V006 (a) pass |
| M1-7 | [Opus] | IAPWS-IF97 Region 4 saturation equations as water's vapour-pressure equation | V007 passes |
| M1-8 | [Opus] | `fs-validation`: case loader, runner for the targets that exist, `REPORT.md` writer, CI step | report generated and committed; CI fails on a blocking failure |
| M1-9 | [Opus] | Re-check 10 reference values of VALIDATION against the NIST WebBook directly (when the host is reachable or from the owner's browser); record the comparison in VALIDATION section 2 | table of 10 values, WebBook against CoolProp, committed |
| M1-10 | [Opus] | Hypotheticals: Riazi-Daubert, Lee-Kesler, Twu, Edmister, with the method recorded per property; `estimateHypotheticals` types | n-decane rebuilt from its NBP, SG and MW: Tc within 1 %, Pc within 3 %, omega within 0.03 (references from the database values) |

## Milestone 2: PR and SRK

| Task | Tag | What | Done when |
|---|---|---|---|
| M2-1 | [Opus] | `CubicEos`: parameters, alpha and its derivatives (incl. `WaterAlpha` of THERMO-DESIGN 1.2, switch on Tr, discontinuity kept), mixing rules with `k_ij(T)` (THERMO-DESIGN 1.1 to 1.4), cubic solution, root selection (1.6) | V008, V010 to V016 `Z` values pass |
| M2-2 | [Opus] | Closed-form `ln phi` (section 2) and closed-form residual H, S, Cv, Cp (3.6); `phase_props` with Cp, Cv, speed of sound, Joule-Thomson (section 4) | V008 to V018 exact and accuracy checks pass |
| M2-3 | [Fable] | Derivatives through the reduced Helmholtz function (THERMO-DESIGN 3.1 to 3.5): `eval_with_derivs`, `pressure`; must reproduce M2-2's closed forms to 1e-12 | V019 and V020 pass |
| M2-4 | [Opus] | Volume translation (4.3) and COSTALD (4.4), Rackett; liquid density method switch and the blend near Tr = 0.95 | V021 liquid-density checks pass; identity 11 of THERMO-DESIGN 12 |
| M2-5 | [Opus] | Phase label (4.5) and the rules of 4.1 for where a property is reported (`Prop`) | unit tests on the label for the states of V008 to V015 and V021 |
| M2-6 | [Opus] | Criterion benchmarks: `eval` and `eval_with_derivs` for 5, 12, 30 components | numbers recorded in STATUS |
| M2-7 | [Opus] | Check every literature constant flagged at the top of THERMO-DESIGN against its paper; record table / equation numbers in `data/` notes | list committed; mismatches reported to the owner before any change |

## Milestone 3: stability, flashes, envelope

| Task | Tag | What | Done when |
|---|---|---|---|
| M3-1 | [Opus] | Rachford-Rice solver (THERMO-DESIGN 8.1) with negative flash and both formulations | property tests: monotonic `f`, root in window, 1e-15 residual, `beta` near 0 and 1 to full precision |
| M3-2 | [Fable] | Stability analysis (section 7): trials, successive substitution, second-order method with trust region, trivial-solution test, verdict | V023 stability values pass; property tests on random mixtures against a brute-force TPD scan for binaries and ternaries |
| M3-3 | [Fable] | PT flash (8.2, 8.3): accelerated successive substitution, Newton with trust region, resolution rules, pure-fluid path (8.6) | V021 to V025 pass; V026 near-critical grid passes |
| M3-4 | [Fable] | Fixed-vapour-fraction flashes (8.4) incl. multiple solutions and the "no solution" reasons | V029 passes; retrograde test fluid returns both dew points |
| M3-5 | [Fable] | Phase envelope (section 10) with critical point, cricondenbar, cricondentherm, quality lines; Heidemann-Khalil check | V026 critical-point agreement; envelopes of the V018, V023, V025 fluids traced end to end |
| M3-6 | [Fable] | PH and PS flashes, Stage A (8.5) incl. the narrow-boiling switch and the water alpha jump at 0.85 Tc (THERMO-DESIGN 1.2 rules) | V027 and V028 pass |
| M3-7 | [Opus] | `flash` results to stream properties: overall and per-phase property sets, notes, `Prop` handling | benchmark 01, 03, 05 run through a minimal `api.solve` (streams and valve only) |
| M3-8 | [Opus] | Determinism test and hash (ARCHITECTURE section 8), native and wasm in CI | same hash on all CI platforms |
| M3-9 | [Opus] | Extend the reference script with an envelope tracer and critical point; fill V026's awaiting value; compare with published methane / n-butane data | values committed in VALIDATION |
| M3-10 | [Fable] | TV and UV flashes, nested version (8.7) | round-trip identities PT -> TV -> PT and PT -> UV -> PT to 1e-8 |
| M3-11 | [Fable] | PH / PS Stage B (direct method) if profiling shows the nested version is the bottleneck | same results as Stage A to tolerance; measured speed-up recorded |

## Milestone 4: three phases, water, hydrates

| Task | Tag | What |
|---|---|---|
| M4-0 | [Fable] | Design session: extend THERMO-DESIGN section 9 to full detail (multiphase Rachford-Rice, phase addition and removal, water k_ij strategy, water dew point, hydrate model with constants and tests); add validation cases V031+ (water content of sweet and sour gas, three-phase flashes, hydrate temperatures) |
| M4-1 | [Fable] | Multiphase stability and three-phase flash; V030 passes |
| M4-2 | [Fable] | Free-water mode; equality with the rigorous result in the zero-solubility limit |
| M4-3 | [Fable] | Water dew point; three-phase envelope checks on two-phase envelope points |
| M4-4 | [Fable] | Hydrate formation (sI, sII), inhibitors |
| M4-5 | [Opus] | Data entry: water-pair k_ij, hydrate parameters, with sources |

## Milestone 5: transport properties

| Task | Tag | What |
|---|---|---|
| M5-0 | [Fable] | Short design note: equations and mixing rules for each method, validity ranges, validation cases |
| M5-1 | [Opus] | Gas viscosity: Chung; Lee-Gonzalez-Eakin |
| M5-2 | [Opus] | Liquid viscosity: Lohrenz-Bray-Clark; Pedersen corresponding states |
| M5-3 | [Opus] | Thermal conductivity: Chung; water by IAPWS |
| M5-4 | [Opus] | Surface tension: Macleod-Sugden / Weinaug-Katz; water by IAPWS |

## Milestone 6: unit operations, solver, contract

| Task | Tag | What |
|---|---|---|
| M6-0 | [Fable] | Design session: solver (tear selection, Wegstein and Broyden details, convergence tests, Adjust and Set, back-solving) and each unit's equations and degrees of freedom |
| M6-1 | [Opus] | `api::contract` serde types from the schema and OpenAPI file; fixtures round-trip |
| M6-2 | [Opus] | Streams, mixer, splitter, component splitter, valve, heater, cooler |
| M6-3 | [Opus] | Separators (2- and 3-phase), tank |
| M6-4 | [Opus] | Pump, compressor, expander (isentropic and polytropic; curves) |
| M6-5 | [Opus] | Heat exchanger (simple, then rated) |
| M6-6 | [Opus] | Pipe segment (Beggs-Brill first), orifice |
| M6-7 | [Fable] | Sequential-modular solver with recycles (Wegstein, Broyden), Adjust, Set |
| M6-8 | [Opus] | Flowstead benchmarks 01 to 10, 16 to 19 through `api.solve`; comparison report |

## Milestone 7: WebAssembly, HTTP service, performance

| Task | Tag | What |
|---|---|---|
| M7-1 | [Opus] | `fs-wasm` build, JS wrapper with instance recovery, size budget |
| M7-2 | [Opus] | `fs-service` with the routes of `shared/openapi.yaml` |
| M7-3 | [Opus] | 50-stream gas plant benchmark; profile; warm starts |
| M7-4 | [Fable] | Performance work that touches flash convergence paths (stability skipping, direct state-function flashes) |

## Milestone 8 and later

Columns (inside-out) [Fable design, Opus implementation], reactors (conversion, equilibrium, Gibbs), safety
(PSV, depressuring; API 520 / 521), activity models (NRTL, UNIQUAC), CPA, GERG-2008, IAPWS-95 and IF-97 packages.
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
