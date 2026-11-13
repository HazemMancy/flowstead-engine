# Flowstead Engine: status

Read this file first in every session. It says what is done, what fails and by how much, and what to do next.
Update it at the end of every session.

## Now

- **Phase:** design complete for milestones 1 to 3; no Rust code yet.
- **Last session (2026-11-13, [Opus]):** HYSYS batch 1 received (R0 to R6, complete, 8 significant figures, with
  5 C sweeps and extra fields). Stored unchanged in `validation/hysys/2026-11-13-batch1/raw/`, normalised to
  `points.csv` (2091 values, each traced to file and row), recorded in VALIDATION 8.4, cases V033 to V037 defined.
  DECISIONS D25 (HYSYS values are test references only). Analysis not started: it is task H-1, [Fable].
- **Data checks on batch 1 (no thermodynamic model): all pass.** Filled sheet and sweeps agree (97 values);
  pressure term of the entropy confirmed; water saturation pressure identical from both sweeps (3.1e-7);
  enthalpy polynomial x MW + Enthalpy Basis Offset = heat of formation for all six compounds (within
  0.004 kJ/kgmole); V024's standard ideal liquid volume flows reproduced from HYSYS's densities (9042.30 / 8415.53
  / 626.91 bbl/d against 9042 / 8415 / 626.9).
- **Leads for H-1, not conclusions:** the water step lies between 275 and 280 C only (both phases' H, S, Cp and
  vapour density; COSTALD liquid density unaffected); Tr = 0.85 with HYSYS's Tc of water is 277.0 C, so the switch
  may be at Tr = 0.85, not at sqrt(Tr) = 0.85 as THERMO-DESIGN 1.2 assumed. Gibbs-energy coefficients are in for the
  entropy datum.
- **Passing / failing:** no engine yet, so no engine result passes or fails.
- **Not validated:** everything in the engine; literature constants at the top of THERMO-DESIGN (task M2-7).
- **Waiting for the owner:** Q7 entropy datum default (after H-1), Q8 heats of formation source (D24), Q9 ideal
  liquid density of the 13 non-condensable compounds (ARCHITECTURE section 12).
- **Environment note:** `webbook.nist.gov` is not reachable from the cloud environment used so far; CoolProp 8.0.0
  is used for reference-equation values.

## Next step

**Task H-1 is next and is tagged [Fable]: switch with `/model` before starting it.** Inputs are ready:
`validation/hysys/2026-11-13-batch1/points.csv`, VALIDATION 8.4, `validation/reference/hysys_basis_analysis.py`.
In parallel, on the default model: M1-1 (workspace skeleton and CI) does not depend on H-1.

## HYSYS parity tasks

| Task | Tag | What | Done when |
|---|---|---|---|
| H-1 | [Fable] | Analyse batch 1 of HYSYS_REQUESTS (received 2026-11-13; data recorded and checked, analysis not started): derive the entropy datum (test hypothesis H1), identify the water alpha function and its switch (data show it between 275 and 280 C, not at 467.5 K), compare HYSYS's Tc, Pc, omega, k_ij, heats of formation and ideal-gas Cp with the planned sources; update THERMO-DESIGN 6.2, DECISIONS D23 / D24, VALIDATION | written analysis; V006 (b) and V024 reference calculation inside tolerance, or the remaining gap explained |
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
| M1-1 | [Opus] | Workspace skeleton exactly as ARCHITECTURE section 2: crates (empty but compiling), workspace lints, `rust-toolchain.toml`, `clippy.toml` with the disallowed-methods list of section 8, CI workflow (fmt, clippy, test native, build wasm32) | CI green on an empty workspace |
| M1-2 | [Opus] | `fs-numerics`: `consts`, `math` wrappers over `libm`, `cubic_real_roots` (THERMO-DESIGN 1.5), `lu_solve`, `cholesky_solve`, `modified_cholesky_solve`, `brent`, `safeguarded_newton`, `sum` | unit tests incl. cubic roots for 10 000 random coefficient sets against residual `< 1e-13`; liquid-like roots `Z ~ 1e-4` accurate to 1e-14 relative |
| M1-3 | [Opus] | `fs-units` with all quantities and units of Flowstead's test-vector file | VALIDATION V001 passes with the vectors in `reference/flowstead/shared/units/test-vectors.json` |
| M1-4 | [Opus] | `fs-components`: types, `build.rs` reading `data/compounds/*.toml`, `data/SOURCES.toml`, source and licence checks, `Database`, `ComponentSet`, aliases | build fails on a value without a source (test with a bad fixture) |
| M1-5 | [Opus] | Data entry for the 62 compounds of DATA_SOURCES section 4 from class A sources; coverage table printed by the build; list of gaps reported to the owner | every value sourced; coverage table committed in `docs/DATA_COVERAGE.md` |
| M1-6 | [Opus] | `CpIdealGas` forms with analytic integrals (THERMO-DESIGN 6.1); `thermo::ideal` h and s on both bases (6.2) | V002 to V006 (a) pass |
| M1-7 | [Opus] | IAPWS-IF97 Region 4 saturation equations as water's vapour-pressure equation | V007 passes |
| M1-8 | [Opus] | `fs-validation`: case loader, runner for the targets that exist, `REPORT.md` writer, CI step | report generated and committed; CI fails on a blocking failure |
| M1-9 | [Opus] | Re-check 10 reference values of VALIDATION against the NIST WebBook directly (when the host is reachable or from the owner's browser); record the comparison in VALIDATION section 2 | table of 10 values, WebBook against CoolProp, committed |
| M1-10 | [Opus] | Hypotheticals: Riazi-Daubert, Lee-Kesler, Twu, Edmister, with the method recorded per property; `estimateHypotheticals` types | n-decane rebuilt from its NBP, SG and MW: Tc within 1 %, Pc within 3 %, omega within 0.03 (references from the database values) |

## Milestone 2: PR and SRK

| Task | Tag | What | Done when |
|---|---|---|---|
| M2-1 | [Opus] | `CubicEos`: parameters, alpha and its derivatives (incl. the water alpha of THERMO-DESIGN 1.2), mixing rules with `k_ij(T)` (THERMO-DESIGN 1.1 to 1.4), cubic solution, root selection (1.6) | V008, V010 to V016 `Z` values pass |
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
| M3-6 | [Fable] | PH and PS flashes, Stage A (8.5) incl. the narrow-boiling switch | V027 and V028 pass |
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
