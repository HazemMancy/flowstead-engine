# Milestone 6: unit operations and the flowsheet solver, design (M6-0, D190)

Status: **approved by the owner on 2026-12-24** ("Approve all"; O1 to O6 in section 16). Designed by [Opus]. This document is the plan: no engine code, no data,
no validation output (hash unchanged). Corrected by D191 and D192 where what was built differs. A change of it needs a new entry in `docs/DECISIONS.md`.
Reviewed by the M6 coordinator: 13 corrections made, questions C1 to C10 ruled, C6 and C10 again when the papers were in hand. Recomputed independently: section 14, except 14.15, the pass counts of 14.14 and the surface tension of 14.12.

How to read it. Sections 2 to 6 hold for every unit; read them once. A unit is then built from its own section (7 to 10) and
its worked example (section 14). The solver is section 11. The four questions of the task are answered in section 12, the
answers to its open questions are in section 16.

Units are SI. `n` is a molar flow, `h` a molar enthalpy, `P` pressure, `T` temperature, `v` molar volume, `x`, `y`, `z`
compositions. "Reported density" and "reported volume" are those of `PhaseProps` (COSTALD for a liquid by default), "EOS
volume" is the volume of the equation of state.

## 1. Sources

Rule: an equation is transcribed from a page image, never from the text layer. The images and scripts are in
`D:\flowstead\support\m6\m6-0\` (not in the repository).

| Tag | Source | Used for | Page seen |
|---|---|---|---|
| [TE21] | Taher, Evans, Int. J. Turbomach. Propuls. Power 6 (2021) 15 (open access), doi 10.3390/ijtpp6020015 | polytropic path (Eq. 2), its slope (A10), end-point cubic (Eqs. 12 to 20), 19 cases (Tables A1, A3) | yes: pp. 24, 26, 27, 31 |
| [LL24] | Lienhard, Lienhard, A Heat Transfer Textbook, version 6.00 (2024), ahtt.mit.edu (free) | exchanger relations (Eqs. 3.14, 3.15, 3.18 to 3.21, Table 3.1), Examples 3.5 and 3.6, roughness (Table 7.3), Haaland (Eq. 7.50) | yes: pp. 116, 117, 122 to 125, 373 |
| [BP19] | Brkic, Praks, Mathematics 7 (2019) 34 (open access) | the Colebrook equation (Eq. 1) and its range. Original Colebrook 1939 not seen | yes: p. 1 |
| [BB73] | Beggs, Brill, A Study of Two-Phase Flow in Inclined Pipes, J. Pet. Technol., May 1973, 607 to 617, doi 10.2118/4007-PA (owner's copy) | Beggs-Brill, the original: map (Eqs. 9, 10), holdup (11, 19 to 25), friction (13 to 16), gradient (1, A-5) | yes: pp. 609, 611 to 616 |
| [PPBB79] | Payne, Palmer, Brill, Beggs, Evaluation of Inclined-Pipe, Two-Phase Liquid Holdup and Pressure-Loss Correlations Using Experimental Data, J. Pet. Technol., Sept. 1979, 1198 to 1208; discussion by Danesh, Jan. 1980, 169, 170 (owner's copy) | measured holdup (Table 2) and pressure drop (Table 3) in a 2 inch steel line over hills; the rough friction factor; limits of the correlation | yes: pp. 1199 to 1203, 1205, 1206, 169, 170 |
| [ZH20] | Zhang et al., Energies 13 (2020) 5677, Appendix (Eqs. A20 to A43) (open access) | a reprint of [BB73], its map included (A21, A22). **Has misprints**, see 10.1 | yes: pp. 15 to 17 |
| [P25] | Processes 13 (2025) 2894, Tables 1 and 2, Eqs. 5 to 17 (open access) | the later flow-pattern map with a transition zone, not in [BB73] | yes: pp. 5, 6 |
| [E26] | Energies 19 (2026) 4184, Eqs. 21 to 29 (open access) | second witness of the inclination form and of S | yes: pp. 10, 11 |
| [RSS92] | Reader-Harris, Sattary, Spearman, North Sea Flow Measurement Workshop 1992 (nfogm.no, free) | orifice discharge coefficient, Eq. 24 | yes: p. 11 |
| [B32] | Buckingham, Bur. Stand. J. Res. 9 (1932) 61, RP459 (US Government) | gas expansion factor, Eq. D | yes: pp. 71, 78 |
| [CVH] | Emerson, Control Valve Handbook, 6th ed., ch. 5 (free from the maker) | valve coefficients, with worked problems | yes: pp. 110 to 115, 117, 119 |
| [H81] | Hooper, The two-K method predicts head losses in pipe fittings, Chem. Eng., Aug. 24, 1981, 96 to 100 (owner's copy) | fittings: constants (table p. 98), worked example (pp. 99, 100) | yes: pp. 96, 98 to 100 |
| [DOE92] | DOE-HDBK-1012/3-92, Table 1 p. 35 (US Government) | L/D of fittings; replaced by [H81], kept for comparison | yes |
| [B65] | Broyden, Math. Comp. 19 (1965) 577 | Broyden's update, Eqs. 4.3 and 4.5 | yes: p. 581 |
| [D2] | DESIGN II General Reference Guide v16, ch. 10, p. 153 | what a bounded Wegstein is; delay of three passes | yes |
| [WB00] | Whitson, Brule, Phase Behavior, SPE Monograph 20 (2000), ch. 3 | black oil (Eqs. 3.42 to 3.145) | yes: pp. 24, 26, 29, 30, 35 to 39 |
| [ANL] | St. Anthony Falls Laboratory, Project Report 461 (2005), ASHRAE 1116-TRP (free) | measured K of 6, 8 and 10 inch elbows, tees, reducers: test data | text only; tables to be read from images in M6-6 |

**Original not seen, named by the sources above:** Colebrook 1939; Bowman, Mueller and Nagle 1940;
Schultz 1962; Wegstein 1958; Tarjan 1972; Standing 1947; Vazquez and Beggs 1980; Beggs and Robinson 1975; Hall and
Yarborough 1973. Wegstein's and Tarjan's methods and the exchanger F factor are mathematics and are derived or defined in
full here.

**Source needed** (nothing was filled in from memory):

| What | Consequence until it is found |
|---|---|
| The constants of the later Beggs-Brill map in a proper second source (10.1) | both maps are built, the original's is the default (ruling C10) |
| The factors 0.924 (uphill) and 0.685 (downhill) that other texts credit to Payne et al. | they are not in [PPBB79]; not adopted (10.1) |
| Sudden contractions, foot valve, stop-check valve | refused; the user may give K (10.2) |
| Lockhart-Martinelli, Petalas-Aziz | refused by name (10.1) |
| The ISO 5167-2 constants of the 1998 discharge equation | not needed: [RSS92] |
| Enthalpy of a black oil | the package has no energy balance (10.4) |

D21 and the paid standards. ISO 5167: not used; C by [RSS92], expansion by [B32], permanent loss derived from momentum
(10.3). IEC 60534: not used; [CVH] publishes the sizing equations with their constants. TEMA: not used; F and effectiveness
by [LL24]. Crane TP-410: not used; [H81] prints it for comparison only.

## 2. What was found in the code and the documents

| # | Finding | Settled |
|---|---|---|
| 1 | ARCHITECTURE 4.7 gives a unit a `&dyn ThermoModel`. The energy flashes and `stream_props` take a `&CubicPackage`; IF97 is not a `ThermoModel` | one interface `Fluid` in `fs-unitops`, section 3 |
| 2 | The valve exists twice in `fs-api` | both become one valve on `Fluid`; no number moves, 3.5 |
| 3 | Fields of the contract are missing or ignored without a word; top-level `vapourViscosity: "lge"` has no effect | section 4 |
| 4 | No status for a recycle that does not converge | 11.8: `failed`, no new enum value |
| 5 | `air_cooler`, `controller`, `energy_stream`, `energy_recycle`, `filter`, `relief_valve` are in no task | 5.8, approved (O2) |
| 6 | Choices not built (`lockhart_martinelli`, `petalas_aziz`, Black Oil) | refused by name, 10.1 |
| 7 | The benchmarks' numbers come from the older engine, on another enthalpy basis | section 13 |
| 8 | `thiserror` and `proptest` are named, no crate uses them | not added: errors written by hand as in `FlashError`; random tests by a seeded generator as V019. ARCHITECTURE sections 2, 7.1 and 10 to be corrected by M6-1A |
| 9 | **New.** A valve given both `outletPressure` and `pressureDrop` takes the first and says nothing. This breaks the product rule | rule S3 in 5.2 |
| 10 | **New.** Specifications on a stream that a unit feeds are ignored without a word. The app sends them (backward specifications, its D151 and D154) | 11.7 |
| 11 | **New.** Every object that is not solved makes the solve `failed`. The app leaves a `relief_valve` out of the solve on purpose | it no longer counts, 5.8 |
| 12 | **New.** Benchmark 18 gives a hypothetical by boiling point, molar mass and SG only. The engine refuses it (D156 Q-G1) | estimated and named: 4.5 (O6) |
| 13 | **New.** Benchmark 17 has blocking checks on `stdLiquidVolumeFlow`, which this engine does not report | added by M6-1A |
| 14 | **New.** The app shows stream keys the engine neither gives nor explains: `bubblePointTemperature`, `dewPointTemperature`, `bubblePointPressure`, `dewPointPressure`, `molarEnthalpy`, `massHeatCapacityCv`, `heatCapacityRatio`, `kinematicViscosity`, `stdLiquidVolumeFlow` | added by M6-1A, each a number or a reason |
| 15 | **New.** Liquid water is `liquid2` here (D108) and `liquid1` in the benchmarks | the comparison maps it, 13.2 |
| 16 | **New.** `Model.cs` has `pipeSections`, `blackOils`, speed lines and `path`; the JSON schema does not | `Model.cs` is the specification |
| 17 | **New.** A stream without a flow has the reason `notImplemented` | `notSpecified`, 4.4 |
| 18 | **New.** The contract names `elbow_90` "Standard elbow 90°", but both the contract's original table and the app carry 14 for it, and the app shows "Elbow 90°, long radius (welded, r/d 1.5)"; 30 belongs to `threaded_elbow_90`, "standard (threaded)" | the user means the long-radius elbow: 10.2, ruling C6. The 14 mirrors DWSIM and is no source (D1) |

## 3. Crate layout, traits and shared types

### 3.1 Where things live

```
crates/unitops/src/
  lib.rs            module list only (M6-1B writes it once with every module below)
  registry.rs       which module calculates which type; Module: ports, keys it takes  M6-1B
  balance.rs        the balances of 5.3, for every unit                              M6-1B
  fluid/mod.rs      trait Fluid, StateSpec, FluidState, FluidError, Capabilities     M6-1B
  fluid/eos.rs      EosFluid: the cubic packages, later CPA, GERG-2008 and LKP       M6-1B
  fluid/eos_transport.rs, fluid/saturation.rs    its transport; bubble and dew points   M6-1B
  fluid/steam.rs    SteamFluid: IF97                                                 M6-1B
  fluid/blackoil/   BlackOilFluid                                                    M6-6B
  stream.rs         StreamState, Flow, PhaseKey, phase_as_stream                     M6-1B
  notice.rs         Notice, NoticeCode, NoticeSet                                    M6-1B
  spec.rs           SpecSet, pick_one, SpecError                                     M6-1B
  unit.rs           ObjectKind, Port, UnitDef, UnitOp, UnitInput, UnitOutput, Report M6-1B
  mixer.rs splitter.rs component_splitter.rs valve.rs valve_cv.rs heater_cooler.rs   M6-2
  separator.rs tank.rs                                                               M6-3
  pump.rs compressor.rs expander.rs polytropic.rs curve.rs                           M6-4
  heat_exchanger.rs effectiveness.rs                                                 M6-5
  pipe/mod.rs friction.rs beggs_brill.rs fittings.rs orifice.rs                      M6-6
crates/solver/src/
  lib.rs            Flowsheet, SolveOptions, Solution, solve()                       M6-1B, then M6-7
  graph.rs          checks, components, order                                        M6-1B
  tear.rs recycle.rs logic.rs backward.rs                                            M6-7
crates/api/src/
  contract.rs contract/*.rs                                                          M6-1A
  build.rs          contract to fs-solver::Flowsheet; results.rs: Solution to contract   M6-1B
crates/validation/src/m6/<task>.rs    one module per task, all created by M6-1B
```

Dependency order unchanged: `transport -> unitops -> solver -> api`. `Fluid` is in `fs-unitops` because it needs both the
flashes and the transport properties, and no crate to its left may need it.

### 3.2 The fluid

**Corrected 2026-12-25 (D192): as built.** The code is the reference: `crates/unitops/src/fluid/mod.rs`.

```rust
/// What one unit of amount is. Equations of state: mole. IF97 and black oil: kilogram.
pub enum AmountBasis { Mole, Mass }
pub enum StateSpec { Pt { p, t }, PVf { p, vf }, TVf { t, vf }, Ph { p, h }, Ps { p, s } }     // h, s per unit of amount
pub struct Hint { pub t: Option<f64>, pub k: Option<Vec<f64>> }                                 // warm start; see 12.3

pub trait Fluid: Send + Sync + Debug {
    fn name, basis, n_components, component(i), molar_mass(i), capabilities
    fn flash(&self, spec: StateSpec, z: &[f64], hint: Option<&Hint>) -> Result<FluidState, FluidError>;
    fn phase_as_state(&self, s: &FluidState, phases: &[usize]) -> Result<FluidState, FluidError>;   // no new flash (5.6)
    fn bubble_pressure(&self, t: f64, z: &[f64]) -> Result<f64, FluidError>;                       // NPSH and valve sizing only
    fn reference_enthalpy(&self, z: &[f64]) -> Result<f64, FluidError>;                            // 11.4; 0 for IF97
    fn critical_pressure(&self, i: usize) -> Option<f64>;
    fn ideal_gas_gamma(&self, t: f64, z: &[f64]) -> Result<f64, FluidError>;                       // cp0/cv0, p to 0
    fn enthalpy_switches(&self, z: &[f64]) -> Vec<f64>;                                          // where the model's own h(T) jumps; for 5.3
    fn viscosity, conductivity, surface_tension (&self, s: &FluidState, phase: usize) -> Needed;
}
pub enum Needed { Value { value, notices }, Refused { reason: Reason, notices } }                  // never a bare number (12.1)
pub struct Reason { code: ReasonCode, text: String }                                             // the contract's codes, one for one

pub struct FluidState { t, p, z, vapour_fraction, h, s, cp: Result<f64, Reason>, v, density, molar_mass,
    compressibility: Prop<f64>, phases: Vec<FluidPhase>, free_water: Option<usize>, notices }
pub struct FluidPhase { key: PhaseKey, fraction, x, data: PhaseData }
pub enum PhaseData { Eos(PhaseProps), Steam(if97::Props) }           // h(), s(), cp(), cv(), v(), density() per unit of amount
pub enum PhaseKey { Vapour, Liquid1, Liquid2, Liquid3 }              // D91, D101, D108
pub struct Flow { molar, amount }                                    // mol/s, and amount/s on the basis
pub enum FlowSpec { Molar, Mass }                                    // as typed; a mass is divided by the state's molar mass
pub enum StreamState { Flowing { flow: Option<Flow>, state }, Empty { t, p } }
pub enum FluidError { Flash { what, error, notices }, If97, Input, NoEnergy(Reason), NotAvailable(Reason) }
```

Notes for the builder:

- The units never see a cubic equation or IF97. They multiply `flow.amount` by a value of the state.
- Two flows are kept because IF97 computes in kilograms and reports `molarFlow` as it was given. Converting back and forth would
  change last bits. A unit with one inlet and one outlet copies `Flow` unchanged.
- The free-water choice, liquid density, volume shift and transport methods are inside `EosFluid`. It is the only place that holds a
  `CubicPackage`.
- Bubble and dew points, the `waterDew` block and all transport values of a stream at once are methods of the concrete fluids, called by
  `api/results.rs`. No unit needs them.
- The enthalpy basis of a request is a matter of `api/build.rs` and `api/results.rs`, not of `Fluid`.

### 3.3 A unit

**Corrected 2026-12-25 (D192): as built, `crates/unitops/src/unit.rs` and `registry.rs`.**

```rust
pub struct Port { index: u8, side: Side, kind: PortKind, required: bool, label, and_more: bool }     // and_more: the mixer's inlets
pub struct UnitDef { id, kind: ObjectKind, specs: SpecSet, refs, curve: Option<CurveDef>, pipe_sections: Vec<PipeSectionDef> }
pub struct UnitInput<'a> { fluid: &'a dyn Fluid, inlets: &'a [Option<StreamState>], energy_in: &'a [Option<f64>],
    hint: &'a mut UnitHint, p_atm: f64, pass: Pass }                 // inlets by position, in the order of the port numbers
pub struct UnitOutput { outlets: Vec<Option<StreamState>>, energy_out: Vec<Option<f64>>,
    energy: EnergyTerms { heat, work, mechanical },                  // Q, W and the pipe's kinetic and potential rise, for 5.3
    notices: Vec<Notice>, provisional: Vec<Provisional> }            // provisional: empty in the final pass, else UnitError
pub struct Report { values, reasons, texts, profiles: BTreeMap<&'static str, ..>, notices }          // every key: a number or a reason (D20)

pub trait UnitOp: Send + Sync + Debug {
    fn keys(&self) -> &'static [&'static str];       // for the test of D20
    fn check(&self, connected: &Connected, fluid: &dyn Fluid) -> Result<Vec<Notice>, SpecError>;     // default: nothing to say
    fn solve(&self, i: &mut UnitInput) -> Result<UnitOutput, UnitError>;      // outlets only; in every pass of a recycle
    fn report(&self, i: &UnitInput, o: &UnitOutput) -> Report;                // once, after convergence (heads, Cv, NPSH, profiles)
    fn specs_mut(&mut self) -> &mut SpecSet;         // what a Set, an Adjust or a backward specification may change
}
pub enum UnitError { Spec, Fluid, Infeasible, PropertyRefused, NotConverged, NotBuilt(&'static str), Balance(String) }

/// One per module of a unit. The registry's table does not change; a task fills its own `Module`.
pub struct Module { task, built: bool, ports: &'static [Port], takes: &'static [&'static str], build: fn(&UnitDef) -> Result<Box<dyn UnitOp>, UnitError> }
```

`takes` lists the keys of `specs` and `refs`, and the fields `curve` and `pipeSections`, that the unit uses. The contract's message "not used by
this build yet" ends for a key as soon as it is in the list, so no task edits `contract/keys.rs`. A module that is not built returns
`NotBuilt` with its task; the user reads today's text until then.

`solve` and `report` are separate so that a loop does not pay for a polytropic efficiency or a zone analysis in each pass.

### 3.4 Messages

```rust
pub enum Severity { Info, Warning, Error }
pub struct Notice { pub severity: Severity, pub code: NoticeCode, pub phase: Option<PhaseKey>,
    pub property: Option<&'static str>, pub text: String, pub at: Option<At> }          // At { increment | zone, from, to }
```

`NoticeCode` is a closed enum with one variant `Unit(&'static str)` for a code of one unit's own; a code that two units need goes into the enum (D192). Section 12.2 says how notices travel, are merged and are ordered.

### 3.5 Moving the two valves without moving a number

**Done (D192).** `Model`, `stream_result`, the phase keys and the transport calls are in `EosFluid` and `api/results.rs`, the IF97 path in
`SteamFluid`; the order of every arithmetic operation stayed. The valve calls `fluid.flash(StateSpec::Ph { p, h }, z, None)`, without a hint.
The gate, every answer byte for byte, held with the exceptions D192 lists: relief valves, and graphs that 11.2 refuses.

## 4. The contract

### 4.1 Rule

Every field of a request is used, or named in a message. Nothing is ignored without a word. Each serde struct of the flowsheet
gets `#[serde(flatten)] other: BTreeMap<String, serde_json::Value>`. What lands there is reported once per flowsheet or object:

- a known app-only field (4.2): one info message for the whole request;
- any other field: a warning, "field 'x' is not known to this engine and was not used".

### 4.2 Fields of the flowsheet

| Field | What happens |
|---|---|
| `schemaVersion` | 1 or absent; any other value: `invalid` |
| `propertyPackage`, `compounds`, `hypotheticals`, `interactionParameters` (`a`, `b`, `kij`) | used |
| `interactionParameters` `a12`, `a21`, `alpha12` | NRTL and UNIQUAC are milestone 8: `invalid` when given, with that reason |
| `hypotheticals` `smiles`, `jobackGroups` | `invalid`, "a compound by its structure is not built" |
| `atmosphericPressurePa` | not used in a solve (gauge units are the app's). Info when it is not 101325 |
| `liquidDensity`, `volumeShift`, `enthalpyBasis`, `waterHandling`, `waterDew`, `waterContentBasis`, `transport` | used, as today |
| `vapourViscosity` (top level) | used: `"lge"` selects Lee-Gonzalez-Eakin. If `transport.vapourViscosity` is given as well and differs: `invalid` |
| `saturationFor` | null: bubble and dew points of every material stream; a list: of those; empty: none, the keys get the reason `notRequested` |
| `reactions` | not used before milestone 8: warning when the list is not empty |
| `blackOils` | used with the Black Oil package (M6-6B); with another package: `invalid` |
| `objects`, `connections` | used |
| `sizingCriteria`, `documentInfo`, `solverActive`, `caseStudies`, `safety`, `tables`, `dynamics`, `spreadsheet`, `watch`, `scenarios`, `subflowsheets` | app-only: the one info message |

### 4.3 Fields of an object

| Field | What happens |
|---|---|
| `id`, `tag`, `type`, `specs`, `composition`, `refs` | used. A key of `specs` or `refs` the type does not take: warning on the object. A repeated `id`: `invalid` |
| `curve` | pump and compressor (8.4); on another type: warning |
| `pipeSections` (with `k`) | pipe segment (10.2); on another type: warning |
| `x`, `y`, `sheet`, `sizing`, `equipmentSizing`, `parent`; `refs` `nps`, `schedule`, `service` | app-only |

### 4.4 The result

| Field | Written |
|---|---|
| `status`, `messages`, `objects`, `engineVersion`, `dwsimVersion` (""), `elapsedMs` (0) | as today |
| `iterations` | passes of the last converged solve, the largest over the loops; null without a recycle |
| `recalculation` | never written; it describes the older engine's cache |
| object `texts`, `profiles` | omitted when empty. Pipe `flowRegime`; profiles of the pipe and the exchanger |
| object `reasons` | as D20 |
| object `lastPass` (**engine addition**) | only for a loop that did not converge (11.8) |

New `ReasonCode` values (engine additions, all optional maps): `noFlow` (the stream or phase has zero flow), `notSpecified` (an
optional input is absent, the text names it), `notRequested`, `notConverged`. The app's copy of the contract has no `reasons`
yet, so nothing breaks. Existing codes keep their meaning.

New request keys (ruling C2). All are optional, and a request without them gives what it gives without this list:

| Object | Key | Used in |
|---|---|---|
| `energy_stream` | `energyFlow` | 5.4 |
| `heat_exchanger` | `overallUA`, `heatTransferCoefficient`, `area`, `shellPasses`; ref `flowArrangement` | 9.2 |
| `pipe_segment` | ref `flowPatternMap`: `original` (default, Beggs and Brill 1973) or `transition` (the later map) | 10.1 |
| `pipe_segment`, `orifice_plate` | `liquidViscosity`, `gasViscosity`, `surfaceTension` (a value the user knows) | 12.1 |
| `recycle` | `maximumIterations`, `tolerance`; ref `method` | 11.5 |
| `compressor`, `expander` | ref `efficiencyBasis`: `adiabatic` (default) or `polytropic`; what the `efficiency` specification means | 8.2, 8.3 |

### 4.5 A hypothetical that does not give everything (O6, amends D156 Q-G1; task M6-1A, case V102)

- **Needed:** the normal boiling point or the molar mass. Neither: `invalid`, naming the hypothetical.
- **Estimated when absent,** by the functions the engine has: `fs_components::characterise` with its defaults (Twu 1984 for Tc, Pc, Vc and M, Lee-Kesler 1975 for the acentric factor, D165; SG by the Watson factor; NBP from M), and `cut_carbon_number` for the
  carbon number, as an assay's cuts have it. A value that is given is always used as given, a given Tc, Pc or acentric factor too.
- **One info message per hypothetical** lists every estimate with its value, unit and method: "C10*: estimated critical temperature <value> K (Twu 1984), critical pressure <value> Pa (Twu 1984), ...". The numbers there are the ones used.
- **Refused as before:** with `eosSet` (constants of a Pedersen characterisation) everything must be given, because those constants belong together; a value that is not positive or finite; an unphysical result (Tc not above the boiling point).
- **No change** for a hypothetical that gives all eight properties: bit for bit, tested.
- **V102:** benchmark 18's four blocking references through `solve`; the same flowsheet with the estimated values given gives the same bits in memory (1e-14 through JSON text, D156); each estimate named; the refusals. If a reference of benchmark 18 fails, it is recorded as failed: no constant is
  tuned to it.

## 5. Rules for every unit

### 5.1 Ports

The port numbers are the app's. An energy port is optional; without an energy stream the duty is still a result.

| Type | Material in | Material out | Energy |
|---|---|---|---|
| valve, pipe_segment, orifice_plate, air_cooler | 0 | 0 | none |
| heater | 0 | 0 | in 1 |
| cooler | 0 | 0 | out 1 |
| pump, compressor | 0 | 0 | in 1 |
| expander | 0 | 0 | out 1 |
| mixer | 0, 1, more optional | 0 | none |
| splitter | 0 | 0, 1, 2 optional | none |
| component_splitter | 0 | 0 overhead, 1 bottoms | none |
| separator | 0, 1 optional | 0 vapour, 1 liquid | none |
| three_phase_separator | 0, 1 optional | 0 vapour, 1 light liquid, 2 heavy liquid | none |
| tank | 0 | 0 vapour, 1 liquid | none |
| heat_exchanger | 0 side A, 1 side B | 0 side A, 1 side B | none |
| recycle | 0 calculated | 0 assumed | none |
| energy_recycle | in 0 | out 0 | as named |

A required inlet without a stream is an error of that unit ("no stream on port 0 (inlet)"). A required outlet without a stream is an error if anything
flows there ("3.2 mol/s of liquid have no stream on port 1"), and an info message if nothing does. A port number the unit does not have, two streams on one
port, or a stream with two sources: `invalid`, before anything is solved.

### 5.2 Specifications

A unit lists its **specification sets**. Exactly one set must be complete.

- **S1. Too few.** The unit is an `error`: "under-specified: give one of outlet pressure or pressure drop". What is
  downstream is `not_solved`.
- **S2. A value that cannot be** (not finite, a negative pressure drop, an efficiency outside 0 to 1): `error`, naming key,
  value and limit.
- **S3. Too many.** Every set given is evaluated. If they agree within 1e-6 relative (temperature 1e-4 K), the first of the
  unit's list is used and an info message says the others agree. If they do not, the unit is an `error`, "over-specified: outlet
  pressure 20 bar and pressure drop 10 bar disagree". Nothing is dropped, and none is preferred. HYSYS
  behaves alike: it refused a typed outlet temperature that a compressor had already calculated (read 2026-12-24).
- **S4. An assumed input** (pump efficiency, roughness, outside diameter, increments, orifice taps) is an info message with
  the value and its origin.
- **S5.** A feed stream keeps D73: its order of precedence, and a warning for what is left over (ruling C3).
- **S6.** A specification on a stream that a unit feeds is a backward specification: 11.7. It is never ignored.

**Degrees of freedom** once the inlets are known (what the user must give; optional values with a stated default are not counted):

| Unit | Count | Given by |
|---|---|---|
| mixer, separators, tank, recycle | 0 | |
| splitter with k outlets | k - 1 | fractions |
| component splitter with C components | C | fractions; an absent one is 0 by the contract |
| valve | 1 | a pressure |
| heater, coolers | 1 (and the pressure drop, 0 when absent) | temperature, duty or energy stream |
| pump, compressor, expander | 1 | a pressure, a curve, or the power |
| ... on a curve with a speed to be found | 1 | a pressure |
| heat exchanger | 1 | duty, one outlet temperature, or UA |
| pipe | 2 (length, bore) | or the sections |
| orifice | 2 (bores) | |
| material stream, feed | 2 states, 1 flow, C - 1 fractions | 7.1 |

### 5.3 Energy, signs and basis

- Enthalpy is on the package's own basis (formation for the cubic packages, IF97's own for steam). Only differences enter a
  unit, so no unit depends on the basis.
- Balance of every unit: `sum H_in + Q + W = sum H_out`, `H = amount flow times h`. `Q` heat added, `W` work done on the
  fluid.
- What is reported is positive for the unit's purpose, as the app has it: heater `duty = Q`; cooler and air cooler
  `duty = -Q`; pump and compressor `power = W`; expander `power = -W`; exchanger `duty` = heat from hot to cold; component
  splitter `duty = Q`; pipe `heatTransferred = Q` (gained by the fluid), `kineticEnergyChange`, `potentialEnergyChange`.
- Kinetic and potential energy count in the pipe only (10.1). In every other unit they are left out, and THERMO-DESIGN says so.
- **Every unit asserts its own balance.** Component flows: 1e-12 relative. Energy: `abs(sum H_in + Q + W - sum H_out) <= 2e-7 sum_out n max(1, abs(h)) + 1e-12 sum abs(terms)`, h in J per mole or kilogram. Failure is an internal error, never a result. **Built so far (D192):** the solver asserts the component flows after every unit. The energy check is built and tested, but not switched on (`ASSERT_ENERGY`) until task M6-1D mends two faults of the energy flash. An outlet at the switch of water's alpha function (`Fluid::enthalpy_switches`) is no fault: there D71 returns the closer side.
  Why 2e-7: a PH flash may legally end with a residual of 1e-7 max(1, |h|) (`crates/flash/src/ph.rs`, `R_TOL`), so the first proposal, 1e-8, could have called a correct flash a fault. At h = -74900 J/mol that is 7.5e-3 J/mol or 2e-4 K; the limit is twice it
  (`flashbal.py`). In practice the flash closes T to 1e-9 K and the residual is far smaller.
- A unit computes Q or W from the enthalpy **of the state it returns**, not from the flash's target, wherever Q or W is a result; then the residual is rounding only. Where Q, W or h is given (valve, mixer, a duty), the flash's residual remains, and the reported
  duty is the given one.
- **The flowsheet's balance.** Streams carry enthalpy only. A pipe also changes the kinetic and potential energy of its fluid, and no other unit knows them, so for any flowsheet

```
sum H(feeds) + sum Q + sum W + sum_pipes heatTransferred = sum H(products) + sum_pipes (kineticEnergyChange + potentialEnergyChange)
kineticEnergyChange = m (v2^2 - v1^2)/2        potentialEnergyChange = m g dz        (W, results of the pipe, engine additions)
```

  The velocity at a pipe's inlet and outlet belongs to the pipe: the next unit takes the stream's enthalpy and drops the kinetic part. On benchmark 09's line it is 1e-3 W of kinetic energy; in a gas line near sonic speed it is not small, and the key shows it. Test V197.

### 5.4 Energy streams

An `energy_stream` carries one number, `energyFlow` in W, positive in the drawn direction.

- Unit to stream: the duty or power is written on it.
- Stream to unit (heater, pump, compressor inlet): if the stream has a source or a `energyFlow` specification, the duty or power
  is a **specification of the unit** and replaces one of its own. A compressor driven by an expander is then solved for its
  outlet pressure.
- An energy stream with neither is a plain result.
- One source, any number of zero or one consumers; two consumers: `invalid`.

### 5.5 Zero flow

- **Corrected 2026-12-25 (D192).** A stream that has a state keeps it at zero flow: the state, a flow of 0, and in a unit the outlet's state with flow 0 and duty and power 0. `Empty` is only for a stream **without** a state: an outlet to which no phase went, or what such an
  inlet gives. **Every unit must take a flow of 0 without dividing by it.**
- An outlet without a state is `StreamState::Empty { t, p }`. Its result is `solved` with `molarFlow` 0, `massFlow` 0,
  `temperature`, `pressure`; every other key has the reason `noFlow`.
- A mixer leaves inlets without flow out, from its pressure rule too (`mixer::mix`): a dead branch does not set the pressure of a header. This is our choice, to be compared with HYSYS in V107 (M6-2). Nothing flows: a lone stream passes with its state; several have no composition together, and the outlet is empty.
- Any other unit with an empty inlet gives empty outlets at the inlet's temperature and the outlet pressure of its
  specification, duty and power 0, and one warning "no flow". No division by a flow takes place.
- A negative flow in a specification is an error. Flow never reverses in milestone 6: a pipe is solved from its inlet.

### 5.6 Products of a split

A phase leaves a separator by `phase_as_state`: same T, P, composition, root and properties as in the parent. It is not
flashed again. A second flash of a saturated phase could find a vapour fraction of 1e-9 or change its name (D163), and the
balance would no longer close to the last digit. Units downstream flash as usual from `P` and `h`.

### 5.7 Phases

- Every flash is the package's full one: up to three phases, or free water when the flowsheet asks for it. No unit assumes
  one phase, or fixes a number of phases from its inlet.
- Phase keys follow D91, D101, D108; names follow D163 and D170.
- `FlashError::NearCritical`, `NoPhysicalSaturation`, `IncompleteCompound` and `Refused` become the unit's error with the
  engine's text. No unit retries with another state.
- A PH flash that has a second solution (`alternative`, D71) takes the primary one and passes the note on.

### 5.8 The object types that are in no task

Approved by the owner (O2).

| Type | What is done |
|---|---|
| `air_cooler` | M6-2: a cooler without an energy port. No fan or bundle rating |
| `controller` | M6-7: an Adjust with the added results `target` and `output` |
| `energy_stream` | M6-1B (type) and M6-2 (use) |
| `energy_recycle` | M6-7: one more number in the tear vector. The app cannot place it yet |
| `filter`, `solids_separator` | refused: "the engine has no solids". Error on the object |
| `relief_valve` | not calculated: `not_solved` with "relief is a separate calculation (milestone 8)", an info message, and it **does not** make the solve `failed`. **Corrected 2026-12-25 (D192):** its connections are taken out before the graph checks, so it never counts as a second consumer. With an outlet stream it stands in a flow path: error on the valve, its outlet `not_solved`, solve `failed` |
| columns, absorbers, reactors | error, "arrives with milestone 8" |

## 6. Numerical rules

| Quantity | Value | Origin |
|---|---|---|
| g | 9.80665 m/s2 | standard gravity |
| Relative tolerance of a one-dimensional solve inside a unit | 1e-10 on x, at most 100 iterations of Brent | choice; ten times tighter than the recycle needs |
| PH and PS flash | as THERMO-DESIGN 8.5 | |
| Pressure below which a pipe or valve outlet is refused | 0 Pa and below | physical |
| Recycle | 11.5 | |

All transcendental functions by `fs_numerics::math`. Root finding by `fs_numerics::brent` and `safeguarded_newton`; no unit has
its own root finder. Every iteration limit is a count. On a limit the unit is an `error` with the count and the last residual;
the best point is never reported as an answer.

## 7. Streams and simple units (M6-2, M6-3)

Each table lists the result keys; "or" gives the reason code when there is no number.

### 7.1 Material stream

- **Specifications.** A feed (nothing feeds it): two state values as D73 (T, P; P, VF; T, VF; P, H; P, S), a composition, and one
  of `molarFlow` (mol/s) or `massFlow` (kg/s). A negative flow is an error; zero is allowed (5.5). A stream without a flow is
  still solved, as today; a unit that needs the flow (all but the valve) then fails with "the inlet has no flow".
- **Keys added by M6-1A** to those of today, each a number or a reason:

| Key | Definition | Reason when absent |
|---|---|---|
| `molarEnthalpy` | J/mol | `missingData` (D81) |
| `stdLiquidVolumeFlow` | `sum n_i M_i / rho_std,i`. **Corrected 2026-12-24 (D191):** rho_std is a hypothetical's SG times 999.016 kg/m3, else the database's convention (D26), else a published density for water, methanol, ethanol, ammonia and carbonyl sulfide, which COSTALD misses by 0.9 to 3.3 %, else COSTALD's saturated liquid at 60 F | `missingData` naming the compound; `notSpecified` without a flow |
| `massHeatCapacityCv`, `heatCapacityRatio` | of a single phase; ratio Cp/Cv | `singlePhaseProperty` |
| `kinematicViscosity` | viscosity over density, per phase | the reason of the viscosity |
| `bubblePointTemperature`, `dewPointTemperature`, `bubblePointPressure`, `dewPointPressure` | `flash_p_vf`, `flash_t_vf` at 0 and 1, D11's primary | `notRequested` (`saturationFor`), `outOfRange` with the flash's text |

- **Worked example** (14.1): state 1 of the mixer.

### 7.2 Energy stream

Key `energyFlow`, W. A stream with no source and no `energyFlow` specification that feeds a unit takes the unit's calculated
duty. Limiting case: 0 W is a valid specification and means adiabatic, not "not given".

### 7.3 Mixer

- **Equations.** `n_i = sum_k n_k,i`; `H = sum_k n_k h_k`; `P = min_k P_k` over the inlets that flow; state by PH flash of `H / n`. That an inlet without flow does not set the pressure is **our choice** (D192), to be compared with HYSYS in V107.
- **Specifications.** None. Degrees of freedom 0. The app documents the lowest pressure as HYSYS's default too; V107 reads it from HYSYS.
- **Method.** One PH flash; start temperature the flow-weighted mean of the inlets.
- **Keys.** None of its own (the app lists none).
- **Phases.** Any number in and out; heat of mixing and phase change come from the flash.
- **Energy.** Adiabatic, no work.
- **Warnings.** Inlet pressures differing by more than 1 % (choice): "the outlet takes the lowest pressure".
- **Refusals.** An inlet without an enthalpy (D81).
- **Limiting cases.** One flowing inlet: the outlet is that stream at the lowest pressure (PH). Two equal streams: the same state.
  All empty: empty. Inlet order changes the result by rounding only (sums in port order).
- **Validation.** V105: balances (identity, 1e-12 and 1e-8, blocking). V106: mixer of 14.1 (exact, 1e-8, blocking). V107: HYSYS, which pressure it takes beside an inlet without flow;
  two-phase result, T within 0.05 K and VF within 0.001 with HYSYS's constants (blocking).

### 7.4 Splitter

- **Equations.** `n_j = f_j n`; same T, P, h, z. The last connected outlet takes `n - sum of the others`, so the balance is exact.
- **Specifications.** `split1` with two outlets; `split1`, `split2` with three. `split2` with two outlets must equal
  `1 - split1` (S3). Fractions 0 to 1, sum at most 1.
- **Keys.** None. **Energy** none: no flash is made.
- **Limiting cases.** 0 and 1 (one outlet empty).
- **Validation.** V108: identity, blocking (part of benchmark 07).

### 7.5 Component splitter

- **Equations.** Overhead `n_i s_i`, bottoms the rest; both at the inlet's T and P, each by a PT flash. `Q = H_o + H_b - H_in`.
- **Specifications.** `split:<compound>`, 0 to 1; a compound without one goes to the bottoms (contract), with an info message that
  names them. At least one is needed. An unknown compound is an error.
- **Keys.** `duty` (Q, positive when heat is added), or `missingData`.
- **Phases.** Each outlet by its own flash; it may differ from the inlet's phase. This is a "black box": no message claims a
  separation is feasible. Info: "the split is specified, not calculated".
- **Limiting cases.** All 0 or all 1: one outlet empty, duty 0 to rounding.
- **Validation.** V109: example 14.2 (exact, 1e-8, blocking); benchmark 10's component balance (blocking).

### 7.6 Valve

- **Equations.** `h_out = h_in`; `P_out` given or `P_in - dP`.
- **Specification sets.** {`outletPressure`}, {`pressureDrop`}. `0 < P_out <= P_in`; a higher outlet pressure is an error ("a
  valve cannot raise the pressure").
- **Method.** One PH flash, no hint (3.5).
- **Keys.**

| Key | Definition | Reason when absent |
|---|---|---|
| `outletPressure`, `pressureDrop`, `temperatureChange` | Pa, Pa, K | |
| `requiredCv`, `requiredKv` | below | `notSpecified` (no flow), `outOfRange` (two-phase inlet, zero drop) |
| `chokedPressureDrop` | Pa | same |
| `inletBubblePressure` | liquid inlet, Pa | `notApplicable` (gas), `outOfRange` |
| `valveOpening` | `requiredCv / ratedCv`, linear trim (the app's definition) | `notSpecified` ("no ratedCv") |

- **Valve coefficient** (report only; it never changes the outlet). [CVH] pp. 111 to 117, valve of line size (Fp = 1):

```
liquid:  FF = 0.96 - 0.28 sqrt(Pv / Pc)      dPchoked = FL^2 (P1 - FF Pv)      dPs = min(dP, dPchoked)
         Cv = q / (0.0865 sqrt(dPs / (rho1/rho0)))        q m3/h, dPs kPa, rho0 = 999.016 kg/m3 (water, 60 F, D164)
gas:     Fg = gamma / 1.4     xchoked = Fg xT     xs = min(dP/P1, xchoked)     Y = 1 - xs / (3 xchoked)
         Cv = w / (2.73 Y sqrt(xs P1 rho1))               w kg/h, P1 kPa, rho1 kg/m3
Kv = Cv / 1.156                                            (0.0865 = 0.1 x 0.865; 1/0.865 = 1.156, same table)
```

  `Pv` is the bubble pressure at T1, `Pc` the mole-fraction mean of the critical pressures (choice for a mixture; [CVH] speaks of
  single components), `gamma` the ideal-gas Cp/Cv at T1. `valveFl` default 0.9 and `valveXt` default 0.72 are the contract's
  globe-valve values, reported as assumed (S4); ranges 0.3 to 1 and 0.05 to 1 are the contract's. [CVH] p. 110: gamma 1.08 to
  1.65, xT up to 0.84; outside: a warning.
- **Phases.** The outlet may flash or condense. A two-phase inlet has no Cv.
- **Warnings.** Choked (`dP >= dPchoked` or `x >= xchoked`); liquid that flashes or cavitates (P_out below, or above, Pv while choked);
  required Cv above the rated one.
- **Limiting cases.** Zero drop: the outlet is the inlet (T to 1e-6 K). Ideal gas: `T_out = T_in`. Two valves in series equal one.
- **Validation.** The present valve cases and benchmark 05 unchanged (blocking). V110: [CVH] 5.8.4 (125.7) and 5.9.5, limit 1 % because
  the book rounds Fp (blocking). V111: HYSYS JT, 0.05 K.

### 7.7 Heater, cooler, air cooler

- **Equations.** `P_out = P_in - dP`. Given `outletTemperature`: PT flash, `Q = n (h_out - h_in)`. Given `duty`: `h_out = h_in + Q/n`, PH flash.
- **Specification sets.** {`outletTemperature`}, {`duty`}, {energy stream (5.4)}, or from the product stream (11.7 B1) {`temperature`}, {`vapourFraction`}, {`massEnthalpy`}. The unit has two degrees of freedom: the thermal condition, and the pressure, which is
  `pressureDrop`, or the product's `pressure`, or 0 drop when neither is given (a definition, no message). VF is found by `flash_p_vf` (D11's primary solution when there are several, the others in an info message), H by a PH flash.
- **A pure fluid at its saturation temperature** has no single state for a T with a P: the flash returns one phase with a note, which
  is passed on as a warning, "the outlet is at its boiling point: give the vapour fraction, the enthalpy or the duty". VF, H and duty are all exact there.
- **Keys.** `duty` (heater Q, coolers -Q), `outletTemperature`, `pressureDrop`, `temperatureChange`.
- **Phases.** Any change of phase; no message.
- **Warnings.** A heater that cools and a cooler that heats keep the sign of the result and are warned. A negative duty typed into
  either is accepted with the same warning.
- **Limiting cases.** Duty 0 and no drop: the inlet. Heater then cooler with the same duty: the start (1e-6 K).
- **Validation.** V112: all sets, those on the product stream included, give the same state (identity, 1e-8); water at 1 atm by VF 0, 0.5 and 1. V113: HYSYS duty through a two-phase range, 0.1 % (blocking).

### 7.8 Two- and three-phase separator, tank

- **Equations.** One feed: `P = P_in`, equilibrium of the inlet's state, **no new flash**. Two feeds: the mixer of 7.3, then the split. Products by 5.6.
- **Specifications.** None in the contract. Tank `volume` optional.
- **Which phase goes where:**

| Phase | separator, tank | three_phase_separator |
|---|---|---|
| vapour | 0 | 0 |
| liquid1 | 1 | 1 |
| liquid2, aqueous (D108) | 1 | 2 |
| liquid2, the denser of two hydrocarbon liquids | 1 | 2 |
| liquid3 | 1 | 1, with a warning "a third liquid leaves with the light liquid" |

  A separator's liquid outlet with two liquids is one stream of two phases: its fractions are those of the parent, renormalised.
  Only one liquid, not aqueous: port 1; port 2 is empty.
- **Keys.** Separators none. Tank: `liquidVolumeFlow` (reported volume, m3/s) and `liquidResidenceTime = volume / liquidVolumeFlow`, or
  `noFlow` (no liquid), `notSpecified` (no volume).
- **Energy.** Adiabatic, no work. No entrainment, no holdup; info only when asked.
- **Warnings.** No vapour, no liquid or no heavy liquid while the outlet is connected: info "outlet 1 is empty". Near-critical states: the
  flash's error.
- **Limiting cases.** Single-phase feed: one product equals the feed. Zero-flow feed: 5.5. Bubble point: the vapour is empty or tiny, both
  close the balance.
- **Validation.** V115: products sum to the feed (1e-12) and each has the parent's phase properties bit for bit (blocking). V116: benchmark
  04 (mass balance, free water above 99.5 %). V117: HYSYS three-phase, phase fractions 0.001. V118: tank time by hand.

## 8. Rotating equipment (M6-4)

### 8.1 Pump

- **Equations.** Liquid inlet:

```
ideal work per mole   w = (P2 - P1)(v1 + v2)/2        v1 reported volume at (P1, T1); v2 at (P2, s1)
h2 = h1 + w / eta      W = n (h2 - h1)      head = w / (M g)      NPSHa = (P1 - Pb(T1)) / (rho1 g)       g = 9.80665 m/s2
```

  The **reported** volume is used because the cubic equation's own liquid volume is several per cent off and `integral v dP` with it is
  just as wrong (17 % for water with plain PR); COSTALD is the better one (D8, D66). The trapezium has an error of 8e-5 on the example. For IF97 the volumes are IF97's.
  When v2 differs from v1 by more than 5 % (choice) the integral is taken with four intervals and a warning says that the liquid is
  compressible.
  **Known limit, accepted because the power matters more:** the work uses the reported volume and the outlet temperature the EOS enthalpy, so the two are not one thermodynamic model. Water with plain PR, 1 to 100 bar from 298.15 K (`water_pump.py`): the temperature
  rises by 0.85 K at 75 % (IAPWS-95: 0.98) and by 0.11 K at efficiency 1 (0.19), where the entropy falls by 0.061 J/(mol K). So **s2 = s1 does not hold at efficiency 1** and is not a test; the outlet temperature of a pump on a cubic package is good to a few tenths of a kelvin
  per 100 bar. IF97 has no such split.
  Inlet with some vapour: `w = h(P2, s1) - h1` by the PS flash, and a warning. Inlet with no liquid: an error, "a pump needs liquid".
- **Specification sets.** {`outletPressure`}, {`pressureRise`}, {`curve`}, {energy stream: power}. `efficiency` optional, 0.75 assumed (S4;
  HYSYS assumes 75 % too, checked 2026-12-24). With a power given: Brent on P2 between P1 and P1 + 2 eta W/(n v1).
- **Keys.** `power`, `pressureRise`, `outletPressure`, `outletTemperature`, `temperatureChange`, `efficiency`, `head`, `inletVolumeFlow`,
  `npshAvailable`, `feedBubblePressure`; with a curve `npshRequired`, `curveHead`, `operatingSpeed`. Reasons: `outOfRange` with the
  flash's text when no bubble point exists (a supercritical feed), `notSpecified` for curve keys.
- **Warnings.** Vapour in the feed; NPSHa below NPSHr, or by less than 1 m (the app's practice, not a standard); outlet pressure below
  the inlet's: error.
- **Limiting cases.** P2 = P1: nothing changes, power 0. Efficiency 1 with an incompressible liquid: `W = n v dP`. Zero flow: head reported as
  `noFlow`.
- **Validation.** V120: example 14.5 (exact). V121: IAPWS-IF97 water, 25 C, 1 to 100 bar: `w` against `h(P2, s1) - h1`, 1e-4 (accuracy,
  blocking). V122: HYSYS, light oil, power 0.5 % (blocking); its rule uses the inlet density, so up to 0.3 % is expected. V122 also reports the outlet temperature against HYSYS and, for water, against IAPWS: not blocking.

### 8.2 Compressor

- **Isentropic** (efficiency `eta_s`): `h2s = h(P2, s1)` by a PS flash; `h2 = h1 + (h2s - h1)/eta_s`; PH flash.
- **Polytropic** (efficiency `eta_p`, when ref `efficiencyBasis` is `polytropic`, or a curve's `path` is; if both are given and differ the unit is over-specified): the definition itself, [TE21] Eq. 2,
  `eta_p = v dP / dh`, integrated:

```
dh / d(ln P) = P v(P, h) / eta_p        v: EOS volume of the equilibrium state at (P, h), one PH flash per value
classical 4th-order Runge-Kutta in ln P, N equal steps;  N = 4, doubled until T2 changes by less than 1e-3 K; at most 64
```

  Two results are kept apart: `w_p = eta_p (h2 - h1)`. No averaged exponent is used. It reproduces the efficiencies [TE21] Table A3
  prints for nine cases (14.6).
- **The other efficiency** (report only). Given `eta_s`: `eta_p` by the secant method on the integration, started from the end-point formula

```
E = (T / cp) (1 + eta_p X)/(1 - eta_p),   X = (T/v)(dv/dT)_P - 1                                [TE21] (A10)
integral T ds = (T1 + T2)(s2 - s1)/2 + (E1 - E2)(s2 - s1)^2/12                                 cubic, [TE21] (12) to (20)
eta_p = 1 - integral T ds / (h2 - h1)                                                          [TE21] (3), iterated on eta_p
```

  until T2 is met within 1e-3 K. The formula alone is up to 0.21 points off beside a critical point, so it is a start, not the
  result. Schultz's method is not used: for the reader who compares, 14.6 gives its value.
- **Heads.** `adiabaticHead = (h2s - h1)/(M g)`, `polytropicHead = w_p/(M g)`, metres.
- **Specification sets.** {`outletPressure`}, {`pressureRise`}, {`pressureRatio`}, {`curve`}, {`curve` with a pressure: the speed is solved}, {energy
  stream: power}. `efficiency` is adiabatic, or polytropic by `efficiencyBasis`; 0.75 adiabatic is assumed when absent (S4; as HYSYS), and a missing
  efficiency with `efficiencyBasis` `polytropic` is under-specified: there is no value to assume. The result keys do not change meaning: `efficiency` is always the adiabatic one, `polytropicEfficiency` the polytropic.
- **Keys.** `power`, `outletPressure`, `outletTemperature`, `temperatureChange`, `pressureRise`, `pressureRatio`, `efficiency`,
  `polytropicEfficiency`, `adiabaticHead`, `polytropicHead`, `inletVolumeFlow`; with a curve `surgeMargin = (Q - Qmin)/Qmin`,
  `operatingSpeed`, `curveHead`.
- **Phases.** The flashes find condensation by themselves. Liquid in the feed: a warning with its mass fraction. No vapour at all: an error.
  Liquid formed at the outlet: a warning. A polytropic efficiency through a phase change is calculated and warned ("defined for one
  phase").
- **Refusals.** P2 below P1: error. A state the flash refuses: its text.
- **Limiting cases.** Ratio 1: nothing. Efficiency 1: s2 = s1, both efficiencies 1. Ideal gas of constant cp: `T2/T1 = r^(R/(cp eta_p))`,
  exact. Two stages in series with the same `eta_p` equal one (not true for `eta_s`).
- **Validation.** V123: the ideal-gas law (exact, 1e-8). V124: [TE21] cases 5 to 11 (pure CO2 and propane) with PR, polytropic
  efficiency within 1 point of the printed value for cases 5, 6, 7, 9 and 10 (accuracy); cases 8 and 11 reported. V125: HYSYS V15, read
  2026-12-24: C1/C2/C3 0.90/0.07/0.03, 30 C, 500 to 1500 kPa, 75 %: T2 131.361 C, polytropic efficiency 77.477 %, heads 17531.0 and
  18110.0 m. Limits fixed now: 0.1 K, 0.05 points, 0.2 % (blocking after the readout is stored under D25).

### 8.3 Expander

As 8.2 with `h2 = h1 - eta_s (h1 - h2s)`, and `dh/d(ln P) = eta_p P v`. `power = n (h1 - h2)`, positive.

- **Specification sets.** {`outletPressure`}, {`pressureDrop`}, {`pressureRatio`}, efficiency as above, `efficiencyBasis` included. `pressureRatio` is inlet over outlet,
  above 1 (ruling C4); a value below 1 is an error that says which way it is defined. What the app sends (read 2026-12-24): a positive number labelled "Pressure ratio", with no direction in the label, the help or the check (only "must be positive"); it hands it
  to its engine unchanged and shows no ratio among an expander's results. So the app must say which way it is.
- **Keys.** `power`, `outletTemperature`, `pressureDrop`, `efficiency`, `outletPressure`, `temperatureChange`, `polytropicEfficiency`.
- **Warnings.** Liquid in the feed; liquid at the outlet with its mass fraction.
- **Limiting cases.** Efficiency 0 is refused (that is a valve). Efficiency 1: s2 = s1. An expander then a compressor, both isentropic, return to the
  start.
- **Validation.** V126: example 14.7 (exact). V127: HYSYS turbo-expander with condensation, 0.1 K, 0.3 % (blocking).

### 8.4 Curves and speed lines

- **Points** at a rated speed: actual inlet volumetric flow Q, head H, efficiency (all points or none), NPSHr (pumps). Flows strictly rising
  after sorting; two points at least.
- **Between points.** `linear` (default) or `polynomial`: least squares of order `min(3, points - 1)` or the given 1 to 5, in the scaled variable
  `(Q - Qmean)/(Qmax - Qmin)`, normal equations by `lu_solve`. An order above points - 1 is an error.
- **Other speeds.** Affinity laws: `Q ~ N`, `H ~ N^2`, efficiency kept, NPSHr `~ N^2`. With several lines: evaluate the two neighbours, each scaled to N, and
  interpolate linearly in N. Outside the lines: the nearest line scaled, with a warning.
- **On the curve.** Q is known from the inlet, so H and efficiency follow directly. `w_s` or `w_p = M g H` by `path`; then P2 by Brent on
  `w(P2) = M g H`, bracket from `ln(P2/P1) = w/(P1 v1)` times 0.5 and 2, widened up to six times. For a pump `P2 = P1 + w / v`.
- **Speed solved.** A pressure is given and no `operatingSpeed`: Brent on N between 0.5 and 1.2 times the lowest and the highest line (choice). Not reachable:
  an error that gives the pressure at both ends.
- **Outside the flows of the curve.** No extrapolation: an error (provisional while a loop iterates, 11.5) naming the flow and the limit ("below the surge limit", "beyond stonewall",
  "below the pump's minimum"). Within 10 % above surge: a warning (the app's practice).
- **Head of a gas curve** without efficiency: `efficiency` of the specs, else 0.75 assumed.
- **Validation.** V128: example 14.8 (exact). V129: a point of a curve given back exactly; affinity identity at N and 2N.

## 9. Heat exchanger (M6-5)

### 9.1 Simple

- **Sides.** Side A is ports 0, side B ports 1. Hot is the side with the higher inlet temperature. Equal inlet temperatures: duty 0 if nothing else is
  asked, else an error.
- **Equations.** `Q = n_h (h_h,in - h_h,out) = n_c (h_c,out - h_c,in)`; outlets at `P - dP`. No loss to the surroundings.
- **Specification sets.** {`duty`}, {`hotOutletTemperature`}, {`coldOutletTemperature`}, {rated, 9.2}, or on one product stream (11.7 B1) {`temperature`}, {`vapourFraction`}, {`massEnthalpy`}: one degree of freedom in all, plus each side's pressure drop, which that side's product `pressure` may give. `hotPressureDrop`, `coldPressureDrop` 0 when absent.
  Two of the first three are over-specified even when the pressures differ (S3 applies: they may agree).
- **Method.** The specified side first (PT, P-VF or PH flash), the other by PH.
- **Zone analysis** (always, in `report`; in `solve` when rated). The duty is cut into N equal parts; both sides are flashed by PH at each cut, with the
  pressure linear in the duty; counter-current (or co-current, 9.2).

```
UA = sum_k (Q/N) / LM(d_k, d_k+1)       LM(a, b) = (a - b)/ln(a/b),  = a when |a - b| < 1e-9 max(a, b)       d_k = T_hot,k - T_cold,k
```

  N = 20, doubled until UA changes by less than 1e-4 relative; at most 160.
- **Keys.** `duty`, `hotOutletTemperature`, `coldOutletTemperature`, `hotPressureDrop`, `coldPressureDrop`, `lmtd` (counter-current, from the four end temperatures),
  `ua` (from the zones, per 9.2's F), `minimumApproach`, `pinchLocation` (fraction of the duty from the hot inlet), `pinchHotTemperature`,
  `pinchColdTemperature`. Profiles `heatFlow`, `hotTemperature`, `coldTemperature`. Reasons: `outOfRange` when a zone's flash fails; the
  ends stay checked.
- **Phases.** Condensing and boiling are in the PH flashes; a temperature that stays level is no special case.
- **Refusals.** `d_k <= 0` anywhere: an error, "the temperatures cross at 35 % of the duty". A specified outlet beyond the other inlet's
  temperature: an error before any flash.
- **Warnings.** Minimum approach below 1 K (choice).
- **Limiting cases.** Duty 0: outlets are inlets at the lower pressure, `lmtd` reported, `ua` 0. One side at constant temperature: LMTD is still right.
  Balanced counter-flow: LM of equal differences.

### 9.2 Rated

"Rated" in milestone 6 means: **the exchanger's UA is known and the outlets are calculated**. It does not mean film coefficients from tube and
baffle geometry (Bell-Delaware); the contract has no geometry, and no free source for it was looked for. Approved as such (O3).

- **Specification** (new keys, 4.4): `overallUA` (W/K), or `heatTransferCoefficient` (W/(m2 K)) and `area` (m2). Ref `flowArrangement`: `counter_current`
  (default), `co_current`, `shell_tube` with `shellPasses` N (default 1; 2N tube passes, any even number per shell pass).
- **One unknown, Q.** `f(Q) = UA_needed(Q) - UA = 0`, `UA_needed` from the zones. For `shell_tube`, `UA_needed` is divided by F:

```
effectiveness, one shell pass:   e1 = 2 / [(1 + R) + sqrt(1 + R^2) coth(G/2)],   G = NTU sqrt(1 + R^2)                       [LL24] Table 3.1
N shell passes:                  a = (1 - e1 R)/(1 - e1);   e = (a^N - 1)/(a^N - R);   R = 1: e = N e1/(1 + (N - 1) e1)
F from the end temperatures:     P = (t2 - t1)/(T1 - t1), R = (T1 - T2)/(t2 - t1), S = sqrt(R^2 + 1)          (1-2 exchanger, derived; checks e1)
     F = S/(R - 1) ln[(1 - P)/(1 - P R)] / ln{[2 - P (R + 1 - S)]/[2 - P (R + 1 + S)]};   R = 1: F = sqrt(2) P/(1 - P) / ln{[2 - P(2 - sqrt 2)]/[2 - P(2 + sqrt 2)]}
N shells: P1 = (1 - b)/(R - b), b = [(1 - P R)/(1 - P)]^(1/N); R = 1: P1 = P/(N - (N - 1) P); then F of one shell with P1
```

  F needs constant heat capacities. With a phase change on a side F is exact only if that side is isothermal (then 1). Otherwise F is still
  used and a warning says so. F below 0.8: a warning (usual practice). A negative logarithm: the duty is not reachable in that arrangement.
- **Bracket.** Q = 0 (`UA_needed` = 0) to Q_max, the largest duty without a cross: bisect 60 times between 0 and
  `min(n_h (h_h,in - h_h(T_c,in)), n_c (h_c(T_h,in) - h_c,in))` on "no `d_k <= 0`". Then Brent on `ln(UA_needed / UA)` from 1e-9 Q_max to the largest Q without a cross, Q to 1e-10 Q_max. `UA_needed` rises
  with Q, so the root is unique.
- **Rated and an outlet temperature** both given: over-specified unless they agree (S3).
- **Limiting cases.** UA = 0: duty 0. UA to infinity: Q to Q_max (the pinch). C_min/C_max to 0: all arrangements equal `1 - exp(-NTU)`.
- **Validation.** V130: [LL24] Examples 3.5 and 3.6 (exact against the equations; the book's rounded values 0.1 %, blocking). V131: Table 3.1's formula against
  the F route, 1e-10 (identity). V132: benchmark 08 with 399.0 kW and 424.98 K (blocking). V133: rated and simple are inverses, 1e-8. V134: HYSYS,
  weighted model with a condensing side, UA 0.5 % (blocking). Measured data: none in hand; said in the report.

## 10. Pipe, orifice, black oil (M6-6, M6-6B)

### 10.1 Pipe segment

- **Ports** 0 and 0. **Specifications.** `length`, `innerDiameter` required. `outerDiameter` (default 1.15 times the inside diameter, the contract's), `elevationChange` (0),
  `roughness` (default 4.6e-5 m, commercial steel, [LL24] Table 7.3), `increments` (10; 1 to 500), `heatTransferCoefficient` with `ambientTemperature` (both or
  neither; neither: adiabatic). All assumed values by S4. `|elevationChange| <= length`. Or `pipeSections` (10.2). Outlet pressure, or flow from two
  pressures, are not specifications in the contract; a backward specification or an Adjust does it (11.7).
- **Energy** over an increment of length L, per kg, with the mixture as one stream:

```
h2 + v2^2/2 + g z2 = h1 + v1^2/2 + g z1 + q/m        q = U pi Do L (Ta - (T1 + T2)/2)        v: velocity m v_spec / A
```

  If `U pi Do L / (m cp)` is above 0.2 in an increment, `(T1 + T2)/2` is replaced by the logarithmic mean difference (exact for constant Ta and cp).
- **Pressure, one phase:** `P1 - P2 = f (L/D) rho v^2/2 + rho g dz + G^2 (1/rho2 - 1/rho1)`, rho the mean of both ends, `G = m/A`.
- **Friction factor** (Darcy). `Re <= 2000`: `64/Re`. `Re >= 4000`: Colebrook, `1/sqrt f = -2 log10(2.51/(Re sqrt f) + (eps/D)/3.71)` [BP19 Eq. 1], Newton on
  `1/sqrt f` from `-2 log10((eps/D)/3.71 + 5.74/Re^0.9)` to 1e-14, at most 30. Between: linear in Re from the two ends, with a warning that the flow is in
  transition (choice: it is continuous; no measurement decides). Range of Colebrook: Re up to 1e8, eps/D up to 0.05 [BP19]; outside: warning.
- **Two phases: Beggs-Brill, from the original [BB73].** Gas and total liquid; `A = pi D^2/4`, `vsg`, `vsl`, `vm = vsg + vsl`, `lam = vsl/vm`, `Fr = vm^2/(g D)`. Level, rising and falling pipes.

| Step | Equation | [BB73] | Also in |
|---|---|---|---|
| Map | X = ln lam; L1 = exp(-4.62 - 3.757 X - 0.481 X^2 - 0.0207 X^3); L2 = exp(1.061 - 4.602 X - 1.609 X^2 - 0.179 X^3 + 0.635e-3 X^5) | 9, 10 | [ZH20] A21, A22 |
| Regime | segregated: Fr < L1. Otherwise intermittent: Fr < L2. Otherwise distributed | p. 612 | [ZH20] |
| Horizontal holdup | H0 = a lam^b / Fr^c, not below lam. (a, b, c): segregated 0.98, 0.4846, 0.0868; intermittent 0.845, 0.5351, 0.0173; distributed 1.065, 0.5824, 0.0609 | 19 to 21, p. 613 | [ZH20], [P25], [E26] |
| Inclination | HL = H0 {1 + C [sin(1.8 th) - sin^3(1.8 th)/3]}, held between 0 and 1; C = (1 - lam) ln(d lam^e NLv^f Fr^g) | 5, 11 | [E26] 26 |
| Uphill (d, e, f, g) | segregated 0.011, -3.768, 3.539, -1.614; intermittent 2.96, 0.305, -0.4473, 0.0978; distributed C = 0 | 22 to 24 | [ZH20] A29 to A31 |
| **Downhill**, every regime | 4.7, -0.3692, 0.1244, -0.5056 | 25 | |
| Velocity number | NLv = vsl (rhoL/(g sigma))^(1/4) | p. 615 | [ZH20] A33 in field units: 1.938 = the same, 14.10 |
| Friction | f_tp = f_n e^S; f_n at Re_n = rho_n vm D / mu_n, rho_n and mu_n weighted by lam | 14 to 16 | [E26] 27, 28 |
| f_n | with the pipe's roughness, by Colebrook. [BB73]: "from a Moody diagram or, for smooth pipe, from" Eq. 13 | p. 613 | [E26]; [PPBB79] p. 1206; ruling |
| S | y = lam/HL^2; S = ln y / D, D = -0.0523 + 3.182 ln y - 0.8725 (ln y)^2 + 0.01853 (ln y)^4; for 1 < y < 1.2: S = ln(2.2 y - 1.2) | 16 | [E26] 29 |
| Gradient | dP/dL = [f_tp rho_n vm^2/(2 D) + rho_s g sin th]/(1 - Ek), rho_s = HL rhoL + (1 - HL) rhoG, Ek = rho_s vm vsg / P | 1, 12, A-5 | [E26] 21, 22 |

  **Choices where the paper is silent**
  - *A negative logarithm.* C is held at 0 or above, uphill and downhill. The paper defines C+ = 1.5 (psi_max - 1) and C- = 1.5 (1 - psi_min) (Eqs. 6, 7), and psi is 1 on the level, so neither can be negative; only the fitted logarithm can. Over 4200 states (lam 3e-4 to 0.9, 0.5 to 20 m/s, 0.2 m pipe) the raw value is negative in
    2.0 % downhill and 15 % uphill (`bb73.py`).
  - *HL = 0 downhill*, reached when C is 1.5 or more near -50 degrees: then y is infinite and S is taken as 0, its limit (S = 0.52 at y = 400, 0.077 at 2e4). At -50 degrees 62 % of those 4200 states have HL = 0. No pipe carries liquid with none in it: the result gets a warning, "the correlation gives no liquid in the pipe".
  - *S at and below y = 1:* the main equation holds; ln y and D are both negative, so S is positive; S(1) = 0 from both sides; at 1.2 the two forms give 0.36464 and 0.36547 (`bbs.py`). D has a second zero at ln y = -8.2437 (y = 2.6e-4): below ln y = -6, S is held at its value there, 0.22608, with a warning.
  - *Very little liquid:* the map's Fig. 6 begins at lam = 1e-4. Below it L1 and L2 are taken at 1e-4, because their polynomials turn back up. The holdup keeps the true lam.

  **Misprints in [ZH20], settled by the original:** A28 lacks the "1 +"; A32 (downhill) repeats A30 (uphill intermittent); A42 lacks the term -0.8725 (ln y)^2 and has a wrong power on 3.182 ln y.

  **The later map.** [P25] prints another map: L1 = 316 lam^0.302, L2 = 0.0009252 lam^-2.4684, L3 = 0.10 lam^-1.4516, L4 = 0.5 lam^-6.738. Below lam 0.4 it is segregated for Fr < L2 (Fr < L1 below lam 0.01), then a transition zone to L3 in which HL = A HL(segregated) + (1 - A) HL(intermittent), A = (L3 - Fr)/(L3 - L2), intermittent to L1,
  distributed above; from lam 0.4 on intermittent goes to L4.
  - It is **not in [BB73]**, whose authors only suggest a transition zone (p. 612). [PPBB79] p. 1199 names one, by Robinson (thesis, Tulsa 1974), and prints no constants. The coordinator found the same eight constants in a software maker's documentation (Oliasoft), which cites the 1973 paper for them and begins the
    transition at lam 0.1 where [P25] has 0.01: a weak witness, and the 0.01 is open. That the map is Robinson's is supported (below), not proved.
  - Over the same 4200 states the two maps differ in 23.0 %; where they do, the gradient changes by a median of 7 % (level), 14 % (2 degrees up), 13 % (2 degrees down) and 30 % (vertical; 112 % at the 90th percentile).

  **Tested on measured data it was not made from** ([PPBB79]: 2.067 inch steel pipe, natural gas of SG 0.64 and water, 284 to 665 psia, slopes of 3.8 to 8.2 degrees up and down; 29 runs with holdup, 70 with pressure drop). *Preliminary:* the coordinator's score with numbers from the text layer; M6-6 transcribes both tables from the page images and
  repeats it. Average error and standard deviation of the total pressure drop, %:

| | here | printed, Table 6 | mean absolute error, here |
|---|---|---|---|
| 1973 map, smooth pipe | -25.6, 13.4 | -24.5, 12.7 | 25.8 |
| later map, smooth pipe ("modified by Robinson") | -26.8, 15.1 | -25.8, 14.5 | 27.0 |
| **1973 map, rough pipe (0.00015 ft)** | **-5.3, 22.4** | -4.4, 21.8 | **17.9** |
| later map, rough pipe | -6.4, 24.2 | | 19.0 |
| 1973 map, rough, with the factors 0.924 and 0.685 | 3.6, 23.7 | | 18.8 |

  Holdup, 1973 map: uphill 9.3, 15.3 (printed 9.2, 15.0); **downhill 61.6, 82.8** (61.0, 80.8).
  - The later map moves the smooth result by the same sign and size as the printed "Robinson" row. That supports the identification.
  - *Rough pipe is ruled the method.* On this steel line it takes the average from -24 to -5 %. Part of that is **two errors that cancel**: the friction becomes too high and the pressure recovered downhill is too high as well (p. 1206).
  - *The factors 0.924 and 0.685* are not in the paper (searched), and make this score slightly worse. Not adopted.
  - Table 1 prints the angle of section 5A as -0.14 degrees beside a rise of 0.24 ft over 100 ft, which is +0.14; the rise is used.

  **Ruling C10:** M6-6 builds **both maps, selectable, each tested on [PPBB79]**. They do not differ enough there to choose. The 1973 map is the default, unless M6-6 shows the coordinator a reason: the regimes HYSYS reports, more data, or trouble from the jump in a recycle.

  **Known limits, said to the user**
  - *Downhill.* The holdup is about 60 % too high on average on [PPBB79], so too much pressure is recovered; on a single falling section the error of the pressure drop has a standard deviation of 120 to 240 % (Table 6). Warning on every falling two-phase section.
  - *Gas-condensate lines at high pressure.* Danesh (p. 169) got unrealistic holdups on a 24.5 inch line at 2500 psi from the inclination factor: in [BB73] rhoL and sigma were never varied, and as sigma falls to 0 at the critical point NLv grows without limit where slip should vanish. He advises the level holdup there, and says that bounds on HL do not
    cure it. M6-6 proposes a limit in rhoG/rhoL or sigma from which the warning is given, and brings it to the coordinator.

  **The jump between regimes.** With the original map the holdup, and so the gradient, jumps at a boundary; its authors say so and that the real change "is not so rapid" (p. 612). At Fr = L1 the gradient jumps by a median of 5 % (level), 32 % (2 degrees up), 44 % (vertical), at L2 by 3 to 5 %; largest 57 % uphill (more in relative terms downhill, where the
  gradient passes through zero).
  - *In the march* the regime is that of the state at the increment's inlet, held while P2 and h2 are iterated. So an increment always converges, and a jump lies between two increments. More increments move it by at most one increment's length.
  - *In a recycle* the outlet pressure is then a function of the flow with steps in it, and a loop can step to and fro across one. From pass 15 of a loop on, each increment keeps the regime it had in the pass before (`UnitHint`), only to help the iteration. The final pass (12.3) finds the regimes freely. If the tears then still meet
    the test of 11.5, the loop is converged. If not, the loop has **no solution on this map: it is not converged** and is reported by 11.8, never as solved: the recycle is an `error`, its loop `not_solved` with `lastPass`, the solve `failed`. The message names the pipe and the increments, gives the pressure drop with either pattern
    ("PIPE-100 lies on the boundary of segregated and intermittent flow: 31.2 or 34.9 kPa"), and says what can be done: change the flow or the diameter, or choose the other flow-pattern map, which has a transition zone. M6-6 and M6-7 report how often this happens; if it is common, it is a reason to reconsider the default map (C10).
  - *In an Adjust* the target may lie inside a step: 11.6.
- **Two liquids.** Combined by volume: rhoL, muL and sigma weighted by volume fraction. A warning: "oil and water are taken as one liquid; an emulsion can be many
  times more viscous". No free measured rule was looked for.
- **Properties needed.** Table 12.1.
- **Method.** March from the inlet. In an increment the unknowns are P2 and h2: start with the inlet's gradient, then successive substitution
  (properties at the mean of both ends: P, T, vsg, vsl) until P2 changes by less than 1e-9 P1; at most 50. The flow regime is found once, at the increment's inlet (above).
- **What stops it.** P2 <= 0: error with the distance, "the pressure falls to zero 740 m from the inlet: the line is too small for this flow". `Ek >= 1`, or gas
  velocity at or above the speed of sound: error, choked. Mach above 0.3 (choice): warning.
- **Keys.** `pressureDrop`, `frictionPressureDrop`, `staticPressureDrop` (their sum), `accelerationPressureDrop` (an engine addition, a part of the friction figure),
  `temperatureChange`, `heatTransferred`, `kineticEnergyChange`, `potentialEnergyChange` (W, 5.3), `pressureGradient`, `frictionPressureGradient` (over the length), `inletVelocity`, `outletVelocity`, `maxVelocity`,
  `gasVelocity`, `liquidVelocity` (superficial, at the maximum), `maxMomentumFlux` (rho_n vm^2), `mixtureDensity` (rho_n there), `maxMachNumber`,
  `liquidHoldup` (mean over the length). Text `flowRegime`: the regimes in order, `single phase gas`, `single phase liquid`, `segregated`, `transition` (the later map only), `intermittent`,
  `distributed`. Profiles `length`, `pressure`, `temperature`, `liquidHoldup`, `velocity`, one more value than increments. Benchmark 16 demands
  `pressureDrop = friction + static` within 1 Pa, and the acceleration part of its two-phase line is about 7 Pa. So `frictionPressureDrop` is defined as the total minus the
  static part, and `accelerationPressureDrop` says how much of it is acceleration (ruling C5).
- **Limiting cases.** Zero length refused (contract). Zero flow: static head only is **not** reported: 5.5. lam to 0 and to 1: the one-phase result (S to 0 as HL to
  lam = 1; at lam = 0 and 1 the one-phase branch is used). Level and vertical. 1 and 500 increments differ less than 0.1 % on a liquid line. Adiabatic, level,
  incompressible: h constant.
- **Validation.** V140: benchmark 09's line, 156.6 kPa by hand, 1.5 % (blocking). V141: Colebrook against its own equation, 1e-12. V142: benchmark 16, gas line 79.06 kPa, 2 %
  (blocking). V143: example 14.10, up, level and down (exact). V144: HYSYS Beggs-Brill, level, uphill and downhill, 18 states in all regimes, its regime text included: 5 % on the gradient where the regimes agree (blocking for level pipes; read first which map HYSYS uses, and whether it applies 0.924 and 0.685). V145: [PPBB79] Tables 2 and 3, out of sample, both maps, rough pipe: average
  and standard deviation of holdup and pressure drop per section and in total. Blocking: that the 1973 map with a smooth pipe gives the printed statistics of the total within 2 points (it proves the equations). The errors themselves are reported, not limited. V146: energy balance with heat transfer against the exponential solution, 1e-6.
- **Said with every two-phase result** (info): "Beggs-Brill was made from 584 tests with air and water in smooth 1 and 1.5 inch pipes at 2.4 to 6.6 bar. On those tests the gradient is 1.1 % high on average with a standard deviation of 9.3 %, the holdup 0.3 % low with 8.0 %. On 70 tests with natural gas and water in a 2 inch steel line over hills, which it was not made from, it was 5 % low on average with a standard deviation of 22 %."
  ([BB73] p. 609, Table 2 p. 615, the data the constants were fitted to; its authors write that larger pipes and different fluids "will have to be tested", p. 614. The second sentence takes M6-6's final figures.)
- **Other correlations.** `lockhart_martinelli` and `petalas_aziz`: the pipe is an `error`: "the correlation petalas_aziz is not built; choose beggs_brill". Never another
  method. It applies even when the flow turns out to be one phase, so the answer does not depend on the state.

### 10.2 Sections and fittings

`pipeSections` replace `length`, `elevationChange`, `increments`. If those are also given: S3 (length and rise must equal the sums, else over-specified). At
least one straight run; at most 2000 increments in all. A run repeated `count` times is that many runs. A section's own diameters and roughness
override the pipe's.

A fitting costs `dP = K rho v^2/2`, for two phases `K rho_n vm^2/2` with Re_n (homogeneous; choice), then a PH flash at the new pressure. K by Hooper's two-K method [H81], fitted to measurements:

```
K = K1/Re + Kinf (1 + 1/ID)      ID in inches            entrances and exits: K = K1/Re + Kinf
```

**K is the excess over a straight pipe of the fitting's own length** (p. 96; "L: length of pipe, including physical length of fittings", p. 99). So the user's pipe length must include the fittings. One info message per pipe with fittings says so.

| Contract id | Hooper's fitting (table p. 98; entrances and exits p. 98, right column) | K1 | Kinf |
|---|---|---|---|
| `elbow_90` | 90, long radius (R/D 1.5), all types | 800 | 0.20 |
| `threaded_elbow_90` | 90, standard (R/D 1), screwed | 800 | 0.40 |
| `mitre_elbow_90` | mitred, 1 weld (90 angle) | 1000 | 1.15 |
| `elbow_45` | 45, standard (R/D 1), all types | 500 | 0.20 |
| `return_bend` | 180, standard (R/D 1), flanged or welded. Not said by the id, so the message names it; screwed has 0.60, long radius 0.30 | 1000 | 0.35 |
| `tee_branch` | used as elbow, standard, flanged or welded | 800 | 0.80 |
| `tee_run` | run-through, flanged or welded. Not said by the id, so the message names it; screwed has 200, 0.10 | 150 | 0.50 |
| `gate_valve`, `ball_valve` | full line size, beta 1.0. The message says that reduced trim has more (beta 0.9: 500, 0.15) | 300 | 0.10 |
| `globe_valve` | globe, standard | 1500 | 4.00 |
| `angle_valve` | globe, angle or Y-type | 1000 | 2.00 |
| `butterfly_valve` | butterfly | 800 | 0.25 |
| `lift_check_valve` | check, lift | 2000 | 10.00 |
| `swing_check_valve` | check, swing | 1500 | 1.50 |
| `entrance_normal` | square-edged; no size term | 160 | 0.50 |
| `entrance_borda` | inward-projecting; no size term | 160 | 1.00 |
| `exit_normal`, `exit_borda` | exit; no size term | 0 | 1.0 |

Why flanged or welded where the id is silent: `elbow_90` is a welded elbow, and the contract has an id of its own for the threaded one.

| Contract id | Taken as | Source |
|---|---|---|
| `expansion_3_4`, `_1_2`, `_1_4` | K = (1 - (d/D)^2)^2 on the small pipe's velocity | momentum balance (Borda-Carnot), exact for a uniform profile |
| `reducer_2_1`, `reducer_4_3` | K = 0.5 (1 - (d/D)^2)^2 on the small pipe's velocity | [CVH] p. 113, short concentric inlet reducer |
| `user_k` | the given K | the user |
| `contraction_3_4`, `_1_2`, `_1_4`, `foot_valve`, `stop_check_valve` | **refused**: "no verified source for this fitting yet; use user_k" | source needed |

For contractions and expansions the section's inside diameter is taken as the smaller bore, and a message says so (ruling C6). Unknown id: error. The pressure change by a changed bore (velocity head) is in the energy equation, not in K. Validation. V147: Hooper's example (pp. 99, 100: six long-radius elbows, two side-outlet tees, two gate valves of
beta 0.9 and an exit, 16 inch Sch 10S, 10 ft/s, Re 1.21e6): K 3.3045 for the fittings and 8.145 ft in all, printed 3.305 and 8.15 (exact to the printed digits, blocking; `hooper.py`). V148: the measured 6, 8, 10 inch elbows, tees and reducers of [ANL] against these: reported, not blocking.

### 10.3 Orifice plate

- **Specifications.** `orificeDiameter` d, `pipeDiameter` D; ref `taps` `flange` (default), `corner`, `radius`. `beta = d/D`.
- **Discharge coefficient**, [RSS92] Eq. 24, `Re = rho v D/mu`, D in mm in the last term:

```
A = (2100 b/Re)^0.9       M = 2 L2/(1 - b)
C = 0.5934 + 0.0232 b^1.3 - 0.2010 b^8 + 0.000515 (1e6 b/Re)^0.7
  + (0.0187 + 0.0400 A) b^3.5 max{(1e6/Re)^0.3, 23.1 - 4800 (Re/1e6)}
  + [0.043 + (0.090 - A) e^(-10 L1) - (0.133 - A) e^(-7 L1)] (1 - A) b^4/(1 - b^4)
  - 0.031 (M - 0.8 M^1.1) {1 + 8 max[log10(3700/Re), 0]} b^1.3 + 0.0015 max(50/(b D) - 1, 0)
taps:  corner L1 = L2 = 0;   flange L1 = L2 = 25.4 mm / D;   radius (D and D/2): refused, "the position of the downstream tap has no verified source yet" (ruling C7)
```

- **Differential.** `m = C/sqrt(1 - b^4) Y (pi/4) d^2 sqrt(2 rho1 dp)`, solved for dp. Gas: `Y = 1 - (0.41 + 0.35 b^4)(dp/P1)/gamma` [B32 Eq. D, m^2 = b^4], so dp is iterated (Brent, 0 to
  0.5 P1). C depends on Re, which is known. Liquid: Y = 1.
- **Permanent loss.** The jet of area ratio `m = C b^2/sqrt(1 - b^4 (1 - C^2))` expands into the pipe; momentum and Bernoulli give

```
loss / dp = (1 - m)/(1 + m)
```

  (derived here: `loss = rho v^2/2 (1/m - 1)^2`, `dp = rho v^2/2 (1/m^2 - 1)`).
- **State.** `P_out = P_in - loss`, `h_out = h_in`, PH flash.
- **Keys.** `pressureDrop` (the loss), `orificePressureDrop` (dp at the taps), `beta`, `temperatureChange`; info keys `dischargeCoefficient`, `expansionFactor`.
- **Phases.** Two-phase inlet: refused ("the coefficients are for one phase"). Flashing downstream: calculated, warned.
- **Ranges.** From the data behind each source: b 0.1 to 0.75, D 50 to 600 mm ([RSS92]); Y: b 0.2 to 0.75, P2/P1 above 0.8 for 0.5 % ([B32]). Outside: warning. `Re < 100`: refused.
  dp above 0.5 P1: error "beyond critical flow".
- **Limiting cases.** Zero flow: 5.5. b to 0 with fixed flow: dp grows without limit and the 0.5 P1 rule stops it. Loss ratio is between 0 and 1.
- **Validation.** V149: 14.11 (exact). V150: benchmark 09, 14.865 kPa, 3 % (blocking). V151: C within 0.3 % of a published table of an independent equation if a free one is found; else
  reported against HYSYS.

### 10.4 Black-oil package (M6-6B) and its interface to the pipe

`BlackOilFluid` implements `Fluid` with `Capabilities { energy: false, entropy: false, composition: false, bubble_point: true }`, basis **mass**. One black oil per flowsheet compound; a stream
holds one of them (a mixture of two is refused). Its state is (P, T) and the flow.

- **Input** `BlackOil`: SG of stock-tank oil 0.6 to 1.07, gas SG 0.55 to 2, GOR 0 to 2000 Sm3/Sm3, water cut 0 to below 1, two dead-oil kinematic viscosities or none (the contract's limits).
- **Flow.** `massFlow` is a specification; `molarFlow` is refused ("a black oil has no molar mass"). One Sm3 of stock-tank oil carries `999.016 SG_o + GOR rho_g,sc + wc/(1 - wc) rho_w,sc` kg.
  Standard: 60 F, 101.325 kPa.
- **Correlations** (field units inside: F, psia, scf/STB, cP; equation numbers of [WB00]). 5.614583 scf/STB per Sm3/Sm3.

| Quantity | Default | Eq. | Options |
|---|---|---|---|
| Bubble point, Rs | Standing | 3.78 for pb; **Rs by the exact inverse of 3.78**, below; Rs capped at the GOR | Vazquez-Beggs 3.84, 3.85; Glaso 3.82; each Rs again by the exact inverse |
| Bo at or below pb | Standing | 3.111 | Vazquez-Beggs 3.113; Glaso 3.112; Al-Marhoun 3.114 |
| Above pb | Vazquez-Beggs | 3.107, 3.108: Bo = Bob (pb/p)^A | |
| Oil density | mass balance | 3.88 | |
| Dead-oil viscosity | Beggs-Robinson | 3.118; below 70 F a warning (p. 36) and 3.119 by name | the two given values: ASTM-type line `ln ln(nu + 0.7)` in ln T |
| Live-oil viscosity | Beggs-Robinson | 3.123, 3.124 | Chew-Connally as 3.126 |
| Above pb | Vazquez-Beggs | 3.131 | |
| Pseudo-critical | Standing | 3.48 below SG 0.75, 3.49 from there | Sutton 3.47 |
| Gas Z | Hall-Yarborough | 3.42 to 3.44; Newton on y from 0.001, 1e-14, at most 50; valid 1 <= Tr <= 3, 0.2 <= pr <= 25 to 30 | |
| Gas viscosity | Lee-Gonzalez-Eakin | the engine's (D143); 3.65 | |
| Gas-oil surface tension | Ramey, parachors 3.139 and 3.144 | 3.145 with r_s = 0 | |
| Molar mass of the oil | Cragoe | 3.59 | only for the surface tension |
| Water | pure water: IF97 and IAPWS, as the engine; its surface tension against the gas by D178's rule for a hydrocarbon gas (`fs_transport::water_interface`) | | salinity is not in the contract: said in an info message |

  **Rs and pb must be one relation.** [WB00] prints Rs as 3.87 with rounded constants (0.055, 1.205). It is not the inverse of 3.78 (18.2, 0.83): at pb = 2140.249 psia it gives 562.685 scf/STB for a GOR of 561.458, so gas would vanish below pb. Used instead:

```
Standing        Rs = gg [ (p/18.2 + 1.4) 10^(0.0125 API - 0.00091 T) ]^(1/0.83)
Vazquez-Beggs   Rs = (gg/c) p^(1/m) 10^(k API/(T + 460))     (c, k, m) = (27.64, 11.172, 0.9143) up to API 30, (56.06, 10.393, 0.8425) above
Glaso           log A = [1.7447 - sqrt(1.7447^2 - 4 (0.30218)(log p - 1.7669))]/(2 (0.30218));   Rs = gg (A API^0.989 / T^0.172)^(1/0.816)
```

  [WB00] prints the last two for pb only, so they had no such fault; their inverses return the GOR to 1e-12 (`pbrs.py`). Glaso's pb has a maximum at log A = 2.887: beyond it there is no inverse and the option is refused. Standing's pb is negative for a very small
  GOR: the oil is then taken as undersaturated at every pressure.

  The options and the misprints: each equation has [WB00] as its only witness here. D47 asks for a second one or the original; M6-6B finds it before the option ships. Standing's two sets of gas constants differ by 2.6 % in Tpc and 0.6 % in ppc at SG 0.75; the step is
  the source's own and is reported.
- **Phases.** vapour (free gas), liquid1 (oil with dissolved gas), liquid2 (water). `phaseMoleFraction`, `molecularWeight`, compositions, enthalpy, entropy, heat capacity: reason `notApplicable`, "a black oil has no
  composition". Phase **mass** and volume flows are numbers.
- **What accepts it.** Stream, splitter, valve, pipe. The valve and the pipe are taken at **constant temperature**, and a warning says so ("no enthalpy: the temperature is not calculated"). `heatTransferCoefficient` with a black
  oil is refused. Every other unit refuses: "needs an energy balance; the Black Oil package has none". Approved by the owner (O4).
- **Interface to the pipe.** The pipe asks a fluid for the state at (P, T) and three properties per phase; it does not know which package it has. When `capabilities().energy` is false the pipe drops the energy equation. That
  is the whole interface: M6-6 and M6-6B need nothing else from each other, and both can start after M6-1B.
- **Warnings.** Outside the range of each correlation's data. [WB00] does not print those ranges on the pages seen: **source needed**; until then the contract's input limits hold.
- **Limiting cases.** GOR 0: no gas at any pressure. P above pb: no free gas. Water cut 0.
- **Validation.** V155: 14.12 (exact). V156: Rs(pb) = GOR to 1e-10, and Bo and viscosity continuous at pb (identity; it holds with the exact inverses only). V157: the oils of [WB00] or of the PVT data in `validation/fluids/`: pb within 15 %, Bo within 3 % (accuracy; reported first,
  the limits stand). V158: HYSYS Black Oil, reported.

## 11. The flowsheet solver (M6-7)

### 11.1 Order of work

1. Read and check the request (section 4). Build the units; `check` each one.
2. Apply the backward rules that need no iteration (11.7, B1 and B2).
3. Apply the Sets (11.6).
4. Check the graph, find the components, choose the tears, fix the order (11.2, 11.3).
5. Solve the feeds, then the components in order. A component with a cycle is converged (11.4, 11.5).
6. If there are Adjusts, controllers or backward targets: iterate over steps 3 to 5 (11.6).
7. One final pass of everything without hints, then `report` of every unit (12.2, 12.3).

A failure stays local: whatever does not depend on the failed object is solved and reported.

### 11.2 Graph checks

Nodes are units (Adjust, Set and controller are not nodes), edges are streams. Checked before anything is solved, `invalid` when it fails: ids that do
not exist, a stream with two sources or two consumers on material ports, a unit connected directly to a unit (a stream must be between), ports the type does not have, an energy stream on a material port and
the reverse, and by 5.1 two streams on one port. The message names the objects and the rule. **Not refused:** a flowsheet that is only unfinished (a unit without an inlet or outlet, a stream joined to nothing), and a stream joined straight to a stream: the second is
not solved. Connections of a relief valve are taken out first, and Set, Adjust and controller are not looked at (D192). A stream connected to nothing is a feed and is solved. Required ports are checked by the unit (5.1).

**Strongly connected components** by Tarjan's algorithm, written iteratively (no recursion limit on wasm). Nodes and edges are visited in the order of the request's `objects` and
`connections`. The order between components is topological. **Corrected 2026-12-25 (D192):** without loops the order is that of repeated passes: the objects are gone through in request order, again and again, and each unit whose inlets are known by then is next. It is
found from the graph alone and is the order the engine had before (it decides only the order of messages). Loops are M6-7's.

### 11.3 Tear streams

Inside each component with a cycle:

1. Every `recycle` object in the component tears its loop: the assumed stream (outlet, port 0) is the tear.
2. If cycles remain, the engine tears more streams itself: the **smallest number** of streams that opens them, found by trying all sets of 1, then 2, then 3 streams and so on; among
   equal sets the first in the order of the request. An info message says which: "this loop has no recycle object; it was opened at stream 12".
3. If more than 20 000 sets would be tried: depth-first search in request order, tearing every back edge. The info message then says that the number may not be the smallest.
4. A recycle that is on no cycle passes its inlet through, with an info message.

Order inside the component: topological after the tears are removed, first object of the request first. All tears of a component are converged together, never nested.

### 11.4 What is iterated

For each tear stream the unknowns are, for C components:

```
u = ( n_1/F, ..., n_C/F,  theta/(R T0),  P/P_ref )                    T0 = 298.15 K;  mass basis: R T0 / M
theta = h - sum_i z_i h_i(ideal gas, 298.15 K)                        Fluid::reference_enthalpy
F = the amount flow of all feeds of the component plus the tears' starting flows (fixed during the iteration)
P_ref = the highest pressure among the component's feeds
```

plus `E / (F R T0)` for a torn energy stream. Why these:

- **Component flows, not flow and composition.** They are the balances. No normalisation, and a component that is absent stays exactly 0.
- **Enthalpy, not temperature.** `h` is continuous and defines the state across a phase change. T and P do not define a pure or an azeotropic stream that is boiling, and VF is undefined outside the two-phase
  region. Every unit downstream then starts from a PH flash that exists for any vapour fraction.
- **Without the heats of formation.** On the formation basis h changes by kJ/mol with composition alone (methane -74.9, butane -126.1 kJ/mol). An extrapolation that moves flows and h
  independently then produces a false temperature. Measured on example 14.13 at 2 bar: Wegstein needs **8 passes with theta, 17 with h**.
- **Pressure** is usually fixed by the loop and converges at once; it is there because a pipe can make it depend on the flow.

**Start.** From the user's specifications on the assumed stream (flow, composition, T, P; they are estimates there, info: "used as the starting estimate"). What is missing: zero flow. A tear at zero flow is
`Empty`, and the first pass gives the first real estimate.

**A loop with no feed** and no estimate converges to zero everywhere. That is an error, not a solution: "this loop has no feed: give its circulating flow on stream X".

### 11.5 Convergence and acceleration

`G(u)` is one pass; `f = G(u) - u`. A pass is every unit of the component once.

**Test**, both parts, for every tear. `N` = the larger total flow of the assumed and the calculated stream, `tol` = 1e-6 (1e-8 while an Adjust runs):

| Quantity | Residual | Predicted correction |
|---|---|---|
| each component flow | `abs(f_i) <= tol N` | `abs(c_i) <= tol N` |
| each component above 1e-10 N (traces) | | `abs(c_i) <= 1e-3 n_i` |
| thermal enthalpy | `<= tol R T0` (about 3e-5 K) | same |
| pressure | `<= tol P` | same |

`c` is what the method itself expects to be still missing: Broyden `c = H f`; Wegstein `c_i = f_i (1 - q_i)` with q_i before it is bounded; direct substitution `c = f/(1 - e)`, `e = |f_k|/|f_k-1|`, held between
0 and 0.999. **Why:** a loop that keeps 98 % of what enters shows small steps far from the answer. On example 14.14 at a split of 0.98 direct substitution has a residual of 3e-4 and an error of 1.4e-2. Components
below 1e-10 N are not tested; if one exists the message says so.

A tear whose flow is below 1e-12 F in two passes running is converged as `Empty`.

**Direct substitution.** `u <- G(u)`. Always used for the first two passes.

**Wegstein** (Wegstein 1958, not seen; derived: the secant method on `G_i(u_i) - u_i`, each variable by itself), from pass 3:

```
s_i = (G_i - G_i,old)/(u_i - u_i,old)     q_i = s_i/(s_i - 1)     bounded to -5 <= q_i <= 0     u_i,new = q_i u_i + (1 - q_i) G_i
```

`u_i` that did not move by more than 1e-13: q_i = 0. A negative flow: that variable takes `G_i`. The bounds are a choice; -5 is what other simulators ship [found in secondary texts only].

**Broyden** ([B65], method 1, Eq. 4.5 with s = 1). `H` is the negative inverse Jacobian of f; `H = I` is direct substitution:

```
step p = H f(u);    u_new = u + t p;     y = f(u_new) - f(u);     p := t p (the step taken)
H <- H - (p + H y) (p^T H) / (p^T H y)                 skipped when abs(p^T H y) < 1e-12 p^T p
t: the largest value up to 1 for which no positive flow falls by more than 90 %;  a flow that would still be negative takes G_i
```

First two passes with H = I, updates from pass 3 on.

**Which one.** Default: Broyden. Counted on the examples (passes to `tol` 1e-6; the true error is in 14.13, 14.14):

| Loop | Direct | Wegstein, q >= -5 | Broyden |
|---|---|---|---|
| liquid recycle, split 0.5 | 20 | 4 | 4 |
| liquid recycle, split 0.9 | 121 | 20 | 4 |
| liquid recycle, split 0.98 | not in 150 | not in 80 | 4 |
| flash gas, 8 bar | 7 | 6 | 6 |
| flash gas, 2 bar, recycle two-phase | 10 | 8 | 9 |

These loops are small and smooth; the liquid recycle is linear for a reason of its own (14.14). The choice is confirmed on V165 to V170 or changed there.

**Fixed sequence** when it does not converge: Broyden up to 40 passes; if the residual has not halved in 10 passes, or a unit fails, go back to the best u, set H = I, once; then Wegstein from the best u, 40 passes; then stop, at most
100 passes in all (`maximumIterations`). A recycle's ref `method` (`direct`, `wegstein`, `broyden`) fixes the method and removes the sequence. Everything is counted, nothing timed.

**A unit outside its limits in a pass.** Too much and too little flow need opposite cures: a loop started at zero flow puts a compressor on a curve below its surge limit in the first passes, and a step halved towards the last good u would make it worse. So:

- `UnitInput` carries `pass: Iterating | Final`. In an **iterating** pass a unit may answer from the nearest point inside a limit of its curve or correlation, and flags it: `UnitOutput.provisional: Vec<Provisional { limit, value, bound }>`. The rules are in the table; nothing else may be provisional.
- In the **final** pass no unit may be provisional. One that would be is an `error` with the limit ("K-100: 0.31 m3/s is below its surge limit of 0.50 m3/s"), its loop is `not_solved` ("in a loop with K-100, which is outside its curve") with `lastPass`, and the solve is `failed`.
- An Adjust may pass through provisional evaluations; its accepted point must have none. The recycle's own notice says in how many passes each unit was provisional.
- A flowsheet without a loop or an Adjust has only final passes.

| Unit | May be provisional | Answer in an iterating pass | Always a hard failure |
|---|---|---|---|
| pump, compressor on a curve | flow below the first or above the last point; speed not reachable | head and efficiency of the nearest end point; the nearest speed bound | |
| pump, compressor, expander | the wrong phase (a pump without liquid, a compressor without gas); an outlet pressure on the wrong side of the inlet's | the enthalpies as calculated; the outlet at the inlet's pressure, no work | flash errors |
| valve | outlet pressure above the inlet's | the inlet's pressure | flash errors |
| heat exchanger, simple | a specified outlet beyond a temperature cross | the largest duty without a cross | |
| heat exchanger, rated | none needed: a solution always exists | | flash errors |
| pipe | none needed: the correlation answers for every flow | | outlet pressure at or below 0, choking (too much flow: halving is right), a refused property (12.1) |
| orifice | Re below 100; a two-phase inlet | C at Re = 100; no-slip density and viscosity | dp above half of P1, a refused property |
| mixer, splitters, separators, tank, heater, coolers | none needed | | flash errors |

**A hard failure inside a pass:** the step is halved from the last u that worked, at most five times. If the unit fails at the first pass it is a plain error of that unit.

### 11.6 Set, Adjust and controllers

**Set.** `target.variable = multiplier x source.variable + offset` (1 and 0 when absent). Copies specifications, not results: the source must have the key specified (contract). Applied before each solve, in the order of
dependence; a chain is allowed, a ring is `invalid`. A target key that is already specified, set twice or varied by an Adjust: error on the Set. Offset is in SI, for a temperature a difference. Key: `targetValue`.

**Adjust.** Unknown x = the manipulated specification, `r(x) = PV - target`. Specs `target` (required), `tolerance` (default `max(1e-9, 1e-6 max(1, abs(target)))`, the app's), `minimum`, `maximum`. The manipulated key must have a
value: it is the start.

- Range: the bounds; without them: temperatures x0 - 200 K (not below 20 K) to x0 + 200 K, everything else x0/100 to 100 x0; x0 = 0 without bounds is an error that asks for them.
- One loop: second point `x0 +- min(0.01 (max - min), 0.05 abs(x0))` (the first term alone when x0 = 0), up when PV is below the target and down when above, then secant, kept inside the bracket once there is one (bisection when the secant leaves it), Brent from the first
  sign change on. At most 40 evaluations.
- **A step in PV** (a pipe's flow regime, 10.1; a phase that appears): the bracket closes to 1e-10 of its width with |r| still above the tolerance on both sides. That is an `error` too: "no value gives 30.0 bar: at 41.20 kg/s it is 30.6 bar, just above it 29.7 bar", and the flowsheet stays at the typed value.
- PV absent (its unit failed at that x): the step is halved towards the last good x.
- **No sign change:** both bounds are evaluated. Then the Adjust is an `error`: "the target 303.15 K cannot be reached: 293.64 K at the minimum, 299.02 K at the maximum". The flowsheet is reported at **the value the user typed**,
  not at a bound, and the overall status is `failed`.
- Keys: `manipulatedValue`, `controlledValue`, `iterations`; a controller also `target` and `output = (x - min)/(max - min)`, reason `notSpecified` without bounds.

**Controller.** The same, drawn as an instrument. `steadyState: "off"`, or a controlled property only dynamics has (`liquidLevel`): not solved, status `solved` with `target` and the reason `notRequested` for the rest, and an info message;
it does not make the solve fail (benchmark 20).

**Several loops** are solved **together**, whether they interact or not: `U_j = (x_j - min_j)/(max_j - min_j)`, `R_j = (PV_j - SP_j)/scale_j`, scale: 100 K for temperatures, `max(abs(SP), 1)` else.

```
J by forward differences, step 1e-3 in U but at most 0.05 abs(x0)/(max - min) (backward above 0.5);  J s = -R by lu_solve;  s shortened so that no U leaves 0 to 1
|R| did not fall: halve s, at most five times, then a new J;  else J <- J + (y - J s) s^T/(s^T s)      [B65] (4.3)
done when every abs(PV_j - SP_j) <= tolerance_j;  at most 80 evaluations
```

A column of J that is zero: that loop is an error, "duty of E-100 does not change the temperature of PRODUCT". A singular J with no zero column: all loops are errors, "these controllers act on the same thing". A loop that stays on a
bound for three iterations with its residual pointing outward: error for that loop, as above. Two loops on one variable, or two targets for one value: `invalid`.

**Nesting.** Adjusts are outside recycles. Each evaluation converges the recycles anew, started from the last converged tears, with `tol` 1e-8, so that the noise in r is far below the Adjust's tolerance. Only the units downstream of a changed
specification are calculated again (the set is found once on the graph). An Adjust that sees only units inside a loop is treated the same way; making it part of the tear vector is faster and is left for milestone 7.

### 11.7 Backward specifications

The engine meets these three kinds. The app sends B2 and B3 today.

- **B1. A product stream gives its unit the missing specification.** No iteration over the flowsheet: the unit's own flash uses the value. It counts as one of the unit's specifications, so S1 and S3 hold (two that agree are fine, two that do not are an error).

  | Unit | Missing | Given by the product stream |
  |---|---|---|
  | heater, cooler, air cooler | thermal condition | `temperature` (P-T), `vapourFraction` (P-VF: "cool to the bubble point"), `massEnthalpy` (P-H) |
  | the same, valve | pressure | `pressure`. If the unit gives `pressureDrop` or `outletPressure` too: S3 |
  | heater, coolers | both | any two of the four that fix a state, D73's pairs. T with VF fixes P too; a P above the inlet's is an error |
  | exchanger, each side | the one thermal specification | `temperature`, `vapourFraction` or `massEnthalpy` on **one** product; `pressure` gives that side's drop |
  | pump, compressor, expander | outlet pressure | `pressure` |
  | the same, with the pressure known | efficiency, if none is given | `temperature`: the efficiency is calculated; outside 0 to 1 it is an error |
  | splitter | a fraction | `molarFlow` or `massFlow` of an outlet, when the feed's flow is known |
  | energy stream | | `energyFlow` (5.4) |

  A valve's pressure from its outlet temperature needs a search and is left to an Adjust. **B1 comes before B3:** the value goes to the unit if the unit lacks a specification, and back to the feed only if the unit has all of its own.
- **B2. Copied.** Flow and composition of a product go to the feed through units that keep them: valve, heater, coolers, pump, compressor, expander, pipe, orifice, each side of an exchanger.
- **B3. Targets.** The product's T, P, VF or `massEnthalpy` is met by varying a state value the feed **lacks**: the same kind first (P by P, T by T, an enthalpy by T), else what is left, T before P. A product flow behind a splitter, separator or component
  splitter is met by the feed's flow. Each is an Adjust in 11.6, with bounds: T 50 to 1500 K, P 100 Pa to 100 MPa, and the start from the product's value.

The line goes back through one inlet at a time. It cannot cross a mixer, a unit with two feeds, a recycle, or another specified stream. Composition cannot go back through a separator or a component splitter.

**Telling it from over-specification.** Count on the line: the feed needs two state values, one flow and one composition. `given on the feed + given on the products = needed`: solve. Fewer: the feed is under-specified, and the message lists what is given
and what is missing. More: compare. A product value that agrees with the calculated one (S3's tolerance) is an info message; otherwise the **product stream** is an `error`: "over-specified: 40 C typed, 52.3 C calculated from FEED and E-100; remove one of
them". Its calculated values are not shown as solved.

Not supported in milestone 6 and refused with that sentence: finding an exchanger's flow from both outlet temperatures, a pipe's flow from both pressures, a unit's specification from streams on both sides beyond B1. An Adjust does each.

### 11.8 What the user sees

**A recycle that does not converge.** It is never reported as solved.

| Object | `status` | Content |
|---|---|---|
| the recycle (or, without one, the stream the engine tore) | `error` | "not converged after 100 passes. Largest difference: ethane flow, 3.1 % of the stream, still falling / growing / going back and forth". `iterations` is given; `properties` hold only that |
| units and streams of the loop | `not_solved` | "in the loop of RCY-1, which did not converge"; no `properties`, no `phases` |
| the same | | `lastPass { properties, phases }` with their numbers of the last pass, under a key of its own, so that no reader takes them for results |
| everything downstream | `not_solved` | "fed by stream 14 of a loop that did not converge" |
| everything upstream or separate | `solved` | normal |
| the solve | `failed` | plus one error message with the recycle's id. `iterations`: the passes used |

No value is added to `SolveStatus` or `ObjectStatus`. When one component's flow rises by nearly the same amount in each pass, the message names it: "nitrogen has no way out of this loop".

**Other cases**

| Case | Object | Downstream | Solve |
|---|---|---|---|
| a unit fails | `error`, its text | `not_solved`, naming it | `failed` |
| a property needed is refused (12.1) | `error` | `not_solved` | `failed` |
| an Adjust fails | `error` on the Adjust, units solved at the typed value | normal | `failed` |
| relief valve, dynamic controller, unconnected note objects | 5.8, 11.6 | | no effect |
| deadline | solved objects stay; the rest `not_solved` "not reached before the deadline"; a loop under way as not converged | | `timeout` |
| request that cannot be modelled | none | | `invalid` |

## 12. The four questions

### 12.1 A property that is refused or warned

A unit gets `Needed` (3.2), never a bare number, so it cannot use a missing value by accident. Rules:

- **Essential** and refused: the unit is an `error` with the property, the phase and the engine's reason. No default, no other method, no neighbour's value.
- **Informative** and refused: the unit is solved; the key that needed it gets the reason.
- Warned: the value is used, the warning goes on the unit as well as on the stream ("the pressure drop uses a viscosity with this warning: ...").
- The user may give the value: `liquidViscosity`, `gasViscosity`, `surfaceTension` on a pipe or an orifice (new keys). It is used for the whole unit, and an info message says so. This is the way out for amine, glycol and heavy-oil lines.

| Unit | Essential | Informative | When refused |
|---|---|---|---|
| material stream | the flash; density | all else | key gets its reason |
| mixer, heater, coolers, valve, component splitter, separator, exchanger | h | valve: density, bubble pressure, ideal Cp/Cv (Cv only) | incomplete compound (D81): error. Cv keys get reasons |
| splitter | none | | |
| tank | none | liquid density | residence time gets the reason |
| pump | h, s, reported density | bubble pressure (NPSH) | NPSH gets the reason |
| compressor, expander | h, s, EOS volume | cp and (dv/dT) for the start of `eta_p`; density for `inletVolumeFlow` | without the start: 0.8 is the start |
| on a curve | also the inlet's reported density | | error |
| pipe, one phase | h, density, **viscosity** | speed of sound (Mach) | viscosity refused: error naming `liquidViscosity` |
| pipe, two phases | the same for each phase; **surface tension only if the pipe is not level** (NLv in C; not for distributed flow uphill) | speed of sound | sigma refused on a slope: error. On a level pipe it is not asked for |
| orifice | density, viscosity (Re), gamma for a gas | | error |
| black oil | its own correlations | | as above |

Conductivity is needed by no unit of milestone 6 (U and UA are given). How much a wrong sigma matters (`sigma.py`): with a value 80 % too low the holdup of example 14.10 rises by 4.4 %, in a vertical pipe with the same flows by about 19 %; 20 % too low or too high moves it by 0.6 % there and 2.6 % in a vertical pipe. So the errors that remain after D178 matter little,
and their warnings are passed on. What D178 gives a pipe:

- **Nitrogen** in a liquid: its parachor now runs from 41 (dissolved in oil) to 60.5 (pure). Pure nitrogen is no longer 79 % low; methane + nitrogen 4.8 %, ethane + nitrogen 22.6 % off on average.
- **Water against the gas or the oil beside it,** no longer pure water's: beside methane 6 %, hydrocarbon liquids 3 %, carbon dioxide 8 % off (its limit failed, warned). The value belongs to the pair of phases, so a pipe asks for it with the state of the whole stream, which `Fluid::surface_tension`
  has. With a vapour present each liquid's value is against the vapour; that is the one Beggs-Brill needs. The oil-water interface is not used in milestone 6.
- **Refused** still: above 0.5 mol % of components without a parachor; solvents in water above 1 mass %: their conductivity and surface tension only (**corrected 2026-12-24:** D179 gave these solutions a viscosity). Alcohols and sulfolane in hydrocarbons have a viscosity with a warning up to 10 mol %.

COSTALD's fallback (D173, "density method failed") counts as a warning of the density and is passed on by every unit that used it.

### 12.2 How warnings travel

1. A property or flash returns `Notice`s with its value. `fs-transport` and `fs-flash` keep their `String` warnings; `EosFluid` gives each one a code by its source and leaves the text as it is.
2. A unit adds the phase, the property and the place (`increment 7`), and its own notices.
3. The unit's `NoticeSet` merges: same `(severity, code, phase, property)` and same text once the numbers are taken out: one notice, first text kept, places joined ("increments 3 to 17"), and the count. Different texts stay apart.
4. The solver keeps, for each object, the notices of the **last** pass only, by replacing the set each time the object is calculated.
5. After convergence the final pass (12.3) calculates every object again; its notices are the ones reported. So nothing that affected a reported number is missing, and nothing from a state that was left behind is shown as if it applied.
6. What the iteration itself did is the solver's own notice, on the recycle or Adjust: method, passes, restarts, a unit that failed on the way ("K-100 failed in pass 2; the step was halved").
7. Order of `messages`: the flowsheet's, then object by object in request order; within one object errors, warnings, infos, each in the order raised. `objectId` is the object that raised it; a stream's own warnings stay on the stream and the
   unit's say which stream they come from.
8. `Error` appears for each object with status `error`. Today's level for those texts is `Warning` ; M6-1A changes it to `Error`, a listed change (ruling C8).

### 12.3 Determinism

- Fixed orders: request order for objects, connections, ports; component order for sums. `Vec` and `BTreeMap` only.
- Counts, never time. The deadline is a function the caller passes in (`SolveOptions.deadline: Option<&dyn Fn() -> bool>`), asked between units. It can end a solve, never change a number of a solve that finished. `fs-service` owns the clock; wasm passes none.
- **Warm starts.** Inside loops the PH flash gets the last pass's temperature and K-values. A hint may shorten the path; it may move the last bits. Therefore:
  - the sequence of passes is the same on every target, so the bits are the same;
  - **the final pass uses no hints**: every reported state is a function of the converged tear values and the request alone;
  - a flowsheet without a loop never uses a hint, so today's numbers do not move.
- A test solves V165 with and without hints: same phases, numbers within 1e-8.
- No threads inside a solve.
- **Hashed** (`fs_validation::determinism`, as today) for each M6 case: every number of every object, of `lastPass` and of the profiles, by `to_bits` in key order; and new: the `status` strings and all iteration counts. Texts are not hashed.
- A case that ends in a failure is hashed too: the pass count and `lastPass` prove that the failing path is the same on both targets.

### 12.4 A recycle that does not converge

11.8.

## 13. Validation

### 13.1 Rules

VALIDATION 1 to 4 hold. Limits above and below are fixed now, before any result. A failed limit is recorded as failed. The case format needs `plus` and `minus` (balances): built by M6-1A, as VALIDATION 3 foresees.

Blocking: identities and balances; examples of section 14 against the scripts; published worked examples; IAPWS; HYSYS values read under D25. Not blocking: the older engine's numbers.

### 13.2 The Flowstead benchmarks (M6-8)

`expected.json` has two lists.

- `reference`, independent: **blocking**, with the tolerances in the file.
- `checks`, recorded from the older engine: compared, printed in the report, never blocking. Before the comparison:
  - **Enthalpy.** The bases differ, so `massEnthalpy` is not compared. Compared are differences: outlet minus inlet of each unit, relative to the largest of them; duties and powers.
  - `liquid1` of the file is matched to the aqueous `liquid2` when the engine has no `liquid1`.
  - Molar masses differ in the sixth figure (D78); fractions and flows are compared with the file's tolerances.
  - Expected and explained beforehand: PR alpha of water, k_ij (D63), viscosity method, friction factor, Beggs-Brill details.
- Each difference outside its tolerance gets one of: explained by a named cause, or open. "Unexplained" is written as such.

| Benchmark | Needs | Blocking checks |
|---|---|---|
| 01, 02, 03, 05 | exist | unchanged |
| 04 | three-phase separator | mass balance, water purity |
| 06 | compressor, cooler | moles, pressure |
| 07 | mixer, cooler, separator, splitter, recycle | plant balance 1e-5 kg/s, split, two GERG densities 1.5 % |
| 08 | exchanger on IF97 | 399.0 kW 0.5 %, 424.98 K |
| 09 | pipe, orifice on IF97 | 156.6 kPa 1.5 %, 14.865 kPa 3 %, velocity, momentum flux, gradient |
| 10 | component splitter, air cooler, tank, Set | component balance, Set, mass, moles |
| 16 | pipes | gas line: 79.06 kPa 2 %, velocity, mass. Two-phase line: friction + static within 1 Pa, mass. Its recorded pressure drop (33.69 kPa) is compared, not blocking: the older engine probably uses the later map or another friction factor, and M6-8 says which part of the difference each explains |
| 17 | streams | densities 0.5 %, `stdLiquidVolumeFlow` 0.5 % |
| 18 | streams; a hypothetical from NBP, MW, SG (4.5) | boiling point 1 K, density at 60 F 1 %, vapour fraction 0.015 and liquid density 10 kg/m3 against database n-decane |
| 19 | valve, heater, two controllers | both setpoints, `output` |
| 20, 21 | separator, valves, mixer; controllers off; the PSV left out | they solve without failure |

### 13.3 Case numbers

| Block | Task |
|---|---|
| V100 to V102 | M6-1A: contract round trip of the fixtures; every field, known and unknown, used or reported; hypotheticals completed by estimates (4.5) |
| V103, V104 | M6-1B: IF97 and cubic through `Fluid` equal to today's bits |
| V105 to V114 | M6-2 |
| V115 to V119 | M6-3 |
| V120 to V129 | M6-4 |
| V130 to V139 | M6-5 |
| V140 to V154 | M6-6 |
| V155 to V164 | M6-6B |
| V165 to V179 | M6-7 |
| V180 to V195 | M6-8: benchmark nn is V180 + its order in 13.2 |
| V196 to V199 | M6-7, more solver cases |

Solver cases: **V165** example 14.13, three methods, same answer to 1e-6 (blocking). **V166** example 14.14 at splits 0.5, 0.9, 0.98. **V167** two loops that share units (tears of 14.15). **V168** a loop whose recycle changes from vapour to two-phase between the passes (example
14.13 at 2 bar). **V169** no solution: a component without a way out; status, texts, counts. **V170** a closed loop without feed. **V171** one Adjust, 14.16; **V172** an unreachable target; **V173** two controllers, 14.16; **V174** an Adjust around a recycle. **V175** backward
specifications B1 to B3 against the forward solve, 1e-6. **V176** over-specification: each message. **V177** HYSYS: 14.13's flowsheet, recycle flow 0.1 %, T 0.05 K, with HYSYS's own recycle tolerances tightened (blocking). **V178** warm against cold start. **V196** a compressor on its curve inside a recycle that starts from zero flow: provisional in the first passes, inside the curve at the end; and the same with a curve too large for the loop: an error that names the surge limit, never `solved` (blocking).
**V198** a recycle through a pipe whose only crossing lies inside a jump between flow regimes: status, texts and pass counts by 11.8, never `solved` (blocking).
**V197** the energy balance of 5.3 over a flowsheet with a rising, heated pipe, a pump and a separator, 1e-6 of the largest term (blocking). **V179** 200 random flowsheets (seeded): balances,
no panic, a typed result.

Tests of the D20 rule walk every unit's `keys()`: a number or a reason, never both, never neither.

## 14. Worked examples

Every number comes from a script in `D:\flowstead\support\m6\m6-0\scripts\` (named at each example); outputs in `out\`. "Own" means that no published example was in hand.

**The example fluid** (`prmini.py`, own): Peng-Robinson 1976 with THERMO-DESIGN 1 to 3, all k_ij = 0, no volume shift, EOS volumes. The ideal gas has a **constant** heat capacity, h = 0 and s = 0 for each component at 298.15 K and 101325 Pa.
The heat capacities are round numbers for the example, not data. R = 8.314462618, Omega_a = 0.45723552892138218, Omega_b = 0.077796073903888455, m = 0.37464 + 1.54226 w - 0.26992 w^2. It returns case V008's Z, ln phi and residual
enthalpy to every printed digit.

| | Tc, K | Pc, Pa | w | M, kg/mol | cp0, J/(mol K) |
|---|---|---|---|---|---|
| C1 | 190.564 | 4599200 | 0.01142 | 0.0160428 | 36 |
| C2 | 305.322 | 4872200 | 0.0995 | 0.030069 | 53 |
| C3 | 369.89 | 4251200 | 0.1521 | 0.0440956 | 74 |
| C4 (n-butane) | 425.125 | 3796000 | 0.201 | 0.0581222 | 99 |

"Gas G" is C1/C2/C3 0.90/0.07/0.03, M = 0.017866218. The engine cannot reproduce these numbers from its database; a test builds the package from the constants above (as the exact cases do) with a polynomial cp of one term.

### 14.1 Mixer (`units1.py`, own)

| | n, mol/s | z (C1, C2, C3, C4) | T, K | P, Pa | VF | h, J/mol |
|---|---|---|---|---|---|---|
| in 1 | 30 | 0.75, 0.12, 0.08, 0.05 | 303.15 | 3.0e6 | 1 | -761.073183 |
| in 2 | 10 | 0.10, 0.20, 0.35, 0.35 | 263.15 | 3.2e6 | 0 | -19704.618211 |
| out | 40 | 0.5875, 0.14, 0.1475, 0.125 | **282.526212** | 3.0e6 | **0.76657498** | -5496.959440 |

### 14.2 Component splitter (`units1.py`, own)

Feed: in 1 of 14.1. Fractions to the overhead: C1 0.98, C2 0.60, C3 0.05, C4 0. Overhead 22.05, 2.16, 0.12, 0 = 24.33 mol/s, h = -437.076508 (vapour). Bottoms 0.45, 1.44, 2.28, 1.50 = 5.67 mol/s, h = -14476.604856 (liquid at 303.15 K, 30 bar).
Duty = 24.33 (-437.076508) + 5.67 (-14476.604856) - 30 (-761.073183) = **-69884.2255 W** (heat removed).

### 14.3 Valve and heater (`units1.py`, own); valve coefficient (`pipe.py`, published)

Gas G, 313.15 K, 70 bar: h = -864.856575. Valve to 30 bar: **293.641157 K**, VF 1. Heater to 303.15 K at 30 bar: h = -461.915231, duty for 100 mol/s = **40294.1344 W**. The other way, 50 kW: h = -364.856575, **305.452795 K**.

[CVH] 5.8.4 (p. 114): propane, 800 gpm, 314.7 to 289.7 psia, SG 0.50, Pv 124.3, Pc 616.3 psia; Cv 121, d 3, D 7.98 inch, FL 0.89. Fp = 0.9036, FLP = 0.8068, FF = 0.8343, dPchoked = 168.19 psi, **Cv = 125.20**. The book, with Fp rounded to 0.90: 0.90, 0.81, 0.83, 171,
125.7. With a valve of line size and SI: q = 0.0504725 m3/s, 172.3689 kPa: Cv = 113.13 (US units: 113.137; the difference is N1's rounding).

### 14.4 Separator and tank (`units1.py`, own)

Mixer outlet of 14.1 after 0.5 bar, adiabatic: P = 2.95e6, **T = 282.163579 K, VF = 0.76786447**. Liquid volume flow 7.527160e-4 m3/s; a 10 m3 tank: residence time **13285.22 s**.
The same feed cooled to 253.15 K at 2.95 MPa: VF 0.60558929; vapour 24.223571 mol/s (0.83064858, 0.11094859, 0.04653845, 0.01186438), liquid 15.776429 mol/s (0.21416285, 0.18460636, 0.30251920, 0.29871160).

### 14.5 Pump (`units1.py`, own)

C3/C4 0.5/0.5, 280 K, 10 to 40 bar, efficiency 0.75, 50 mol/s. h1 = -21275.004534, s1 = -77.98049131, v1 = 8.6032153e-5 (EOS volume here; the engine takes the reported one). At (P2, s1): 281.336530 K, v2 = 8.5260851e-5.
Trapezium: w = 3e6 x 8.5646502e-5 = **256.939506 J/mol**; exact h difference 256.919555; v1 dP alone 258.096460. Power with the trapezium: 50 x 256.939506/0.75 = **17129.30 W**. h2 = -20932.418526. Head = 256.939506/(0.0511089 x 9.80665) = **512.641 m**.

### 14.6 Compressor (`units1.py`, `polypr.py`, own; `poly.py`, `endpoint.py`, published)

Gas G, 303.15 K, 5 to 15 bar, 138.888889 mol/s. h1 = 84.321385, s1 = -9.66835163, v1 = 4.974796633e-3.

*Isentropic, 0.75.* T2s = 386.444165, h2s - h1 = 3086.833256; h2 - h1 = 4115.777674; **T2 = 412.660810 K**, power **571635.79 W**, adiabatic head 17618.132 m.

*Polytropic, 0.80.* RK4 in ln P, N = 4, step 0.274653072. k = P v/0.8:

| Step | P end, Pa | k1 | k2 | k3 | k4 | h end | T end |
|---|---|---|---|---|---|---|---|
| 1 | 658037.0065 | 3109.247896 | 3225.185252 | 3229.568079 | 3350.365035 | 970.952751 | 326.746059 |
| 2 | 866025.4038 | 3350.260516 | 3475.641051 | 3480.387239 | 3611.109635 | 1926.444548 | 352.197479 |
| 3 | 1139753.5285 | 3610.997299 | 3746.778476 | 3751.925456 | 3893.607133 | 2956.485682 | 379.653053 |
| 4 | 1500000 | 3893.486502 | 4040.782693 | 4046.373898 | 4200.224040 | 4067.366894 | **409.273719** |

N = 8: 409.273747; N = 16: 409.273749. dh = 3983.045510, w_p = 3186.436408, polytropic head 18186.62 m, isentropic efficiency 0.774993, power 553200.8 W. Schultz's method on the same two end states gives 0.800061 (f = 0.999566, n = 1.376904, n_s = 1.279223).

*Published, [TE21] Tables A1 and A3* (states in psia and F; efficiency found so that T2 is met; CoolProp 8.0.0 reference equations, the paper used REFPROP 10):

| Case | Fluid | P1, T1 | P2, T2 | Printed, % | RK4, N = 10 | End-point formula |
|---|---|---|---|---|---|---|
| 5 | CO2 | 300.01, 100 | 487.76, 201.59 | 59.4118 | 59.4118 | 59.4118 |
| 6 | CO2 | 400, 100 | 1200, 325 | 65.2211 | 65.2211 | 65.2205 |
| 7 | CO2 | 500, 75 | 3000, 400 | 78.4939 | 78.4939 | 78.4831 |
| 8 | CO2 | 1100.1, 98.3 | 6000.3, 368.3 | 64.3491 | 64.3490 | 64.3924 |
| 9 | propane | 17.99, -31.36 | 60, 60 | 81.0247 | 81.0247 | 81.0252 |
| 10 | propane | 300, 200 | 1000, 330 | 79.4387 | 79.4387 | 79.4284 |
| 11 | propane | 650, 210 | 3500, 300 | 67.8011 | 67.8020 | 67.5949 |
| 2 | ethylene | 360, 50 | 1000, 195 | 81.9200 | 81.9200 | 81.9188 |
| 4 | ethane | 750, 110 | 3500, 285 | 79.9519 | 79.9519 | 79.9938 |

### 14.7 Expander (`units1.py`, own)

Gas G, 300 K, 60 to 20 bar, 0.80. h1 = -1277.060257, s1 = -33.66964509; T2s = 229.413944, h2s = -3338.428419; h2 = -2926.154786, **T2 = 238.879612 K**; 100 mol/s give **164909.45 W**.

### 14.8 Curve and speed lines (`curve.py`, own)

Line 1, 9000 rpm: (0.5 m3/s, 21000 m, 0.70), (0.7, 19000, 0.77), (0.9, 15000, 0.72). Line 2, 10000 rpm: (0.55, 26000, 0.70), (0.78, 23500, 0.77), (1.0, 18500, 0.72). On line 1 at 0.691 m3/s: 19090 m, 0.76685.
At 9500 rpm and 0.72 m3/s: line 1 scaled gives 21369.13580 m, 0.76373684; line 2 scaled 21425.59783 m, 0.76327231; between them **21397.36681 m, 0.76350458**. Speed for 22000 m at that flow: **9611.853916 rpm**.

### 14.9 Heat exchanger (`hx.py`)

*Simple, benchmark 08* (IAPWS-IF97). Water 1 kg/s, 3 bar, 25 to 120 C: 105113.2796 to 503855.7745 J/kg, **duty 398742.4949 W** (the older engine recorded 398742.4949; the hand reference is 399.0 kW). Steam 0.2 kg/s at 5 bar: 2748107.6147 to 754395.1402 J/kg,
VF 0.05418122, 424.986244 K. LMTD 68.726461 K. Zones: UA = 5813.0801 (N = 10), 5813.2265 (20), 5813.2634 (40), 5813.2726 W/K (80); Q/LMTD = 5801.8773. Minimum approach 424.986244 - 393.15 = **31.836244 K**, at the hot inlet end.
(T from (p, h) is refined on IF97's basic equation, as the engine does. The backward equation alone is 0.010 K off at 393.15 K.)

*Rated, the same streams, UA = 6000 W/K, N = 40:* **Q = 404558.73 W**, water out 394.51939 K, steam VF 0.040385. With UA = 15000 W/K: Q = 526556.73 W; the steam condenses fully and leaves subcooled at 300.54831 K, and the **water boils**: it leaves at its
saturation temperature, 406.67536 K at 3 bar, with VF 0.032455. Both sides change phase in one exchanger; the zones need no special case.

*Published, [LL24] Example 3.5:* C_c 20000, C_h 10000 W/K, 40 and 150 C, A 30 m2, U 500 W/(m2 K), co-current. NTU 1.5, e = 0.596401, Q = 656040.57 W, 84.3959 and 72.8020 C (book, with e rounded: 0.596, 655600, 84.44, 72.78). Same UA, own: counter-current e = 0.69078541,
Q = 759863.949 W, 74.013605 and 77.993197 C; one shell, two tube passes e = 0.63854893, Q = 702403.819 W, 79.759618 and 75.120191 C, LMTD 55.479285, **F = 0.84404334** by both routes. *Example 3.6* (hot side out at 90 C): NTU 1.136499, A = 22.7300 m2 by both routes (book, from the chart:
1.15 and 23.00; 22.73 by LMTD).

### 14.10 Pipe (`pipe.py`)

*One phase, benchmark 09.* Water 10 kg/s, 298.15 K, 5 bar, D 0.1 m, 1000 m, eps 4.57e-5 m. rho 997.227459 (IF97), mu 8.89967185e-4; v 1.27677947 m/s, Re 143065.898, Colebrook f = 0.0192605702 (three Newton steps), dP = 156554.355 Pa with the inlet's density. 20 increments, adiabatic, with kinetic
energy: **156561.603 Pa**, outlet 298.207216 K (hand reference 156601.8). Haaland's equation is 1.15 % low here. Fittings in this line (velocity head 812.823057 Pa, ID 3.937008 inch): `elbow_90` K = 0.25639183, 208.401 Pa; `threaded_elbow_90` 0.50719183, 412.257 Pa; `user_k` 0.85: 690.900 Pa.

*Two phases, one Beggs-Brill increment (own; no published example in hand).* D 0.0779272 m, L 25 m, rise 0.5 m (then level, and falls), eps 4.57e-5 m, 0.5430306944 kg/s with 0.0963 liquid by mass, rhoL 483, rhoG 33 kg/m3, muL 1.05e-4, muG 9.4e-6 Pa s, sigma 0.0095 N/m, P 3.0e6 Pa. These phase properties are stated inputs, near benchmark 16's.

| Quantity | Value | Quantity | Value |
|---|---|---|---|
| vsl, vsg, vm | 0.02270050, 3.11793240, 3.14063291 m/s | C, psi | 4.07888337, 1.14675446 |
| lam, Fr | 0.00722800, 12.906979 | HL | 0.08255763 |
| L1, L2 (Eqs. 9, 10) | 109.025714, 69.500568 | rho_n, rho_s | 36.252601, 70.150934 kg/m3 |
| regime | segregated (Fr < L1); the same on the later map | mu_n, Re_n | 1.009100e-5, 879247.908 |
| H0 | 0.07199242 | f_n, y, S | 0.01781544, 1.06048343, 0.12492506 |
| NLv | 0.19262437 | f_tp | 0.02018602 |

Friction 46.313241, static 13.758913 Pa/m, Ek 2.289792e-4: **60.085912 Pa/m, 1502.1478 Pa**. NLv by [ZH20]'s field form (ft/s, lb/ft3, dyn/cm, 1.938): 0.19265265.

*The same flows at other slopes* (`bb73.py`, written from the original; H0, f_n and NLv as above):

| Over 25 m | C | psi | HL | y | S | f_tp | friction, Pa/m | static, Pa/m | total, Pa/m | dP, Pa |
|---|---|---|---|---|---|---|---|---|---|---|
| level | 0 | 1 | 0.07199242 | 1.39458428 | 0.36559813 | 0.02567874 | 58.915309 | 0 | 58.927887 | 1473.1972 |
| **falls 0.5 m** | 1.85603276 | 0.93322165 | 0.06718489 | 1.60130903 | 0.37564896 | 0.02593813 | 59.510443 | -12.402117 | **47.118051** | **1177.9513** |
| falls 2.5 m | 1.85603276 | 0.67073272 | 0.04828767 | 3.09988642 | 0.45966651 | 0.02821156 | 64.726413 | -53.671259 | 11.057129 | 276.4282 |

### 14.11 Orifice (`pipe.py`; the case is benchmark 09's)

d 0.06, D 0.1 m, flange taps, 10 kg/s, 342662 Pa, 298.1848 K: rho 997.14773, mu 8.8928389e-4, Re 143175.824, L1 = L2 = 0.254. **C = 0.60972608**, dp = **14685.038 Pa** (hand reference 14865 with C = 0.606, limit 3 %: 1.2 %). m = 0.22902273, loss ratio 0.62730921, permanent loss 9212.059 Pa.
Gas: b 0.6, gamma 1.3, dp/P1 0.05: Y = 0.98248615.

### 14.12 Black oil (`blackoil.py`, own, equations of [WB00])

API 35 (SG 0.849850), gas SG 0.75, GOR 100 Sm3/Sm3 (561.4583 scf/STB), water cut 0.2; 333.15 K (140 F), 3 MPa (435.1132 psia). pb 2140.2489 psia (14.7565 MPa); Rs **86.962843 scf/STB** = 15.488744 Sm3/Sm3; Bo 1.06932891; oil density 50.421953 lb/ft3 = 807.6822 kg/m3; dead oil 3.716933 cP; A1 0.724500,
A2 0.856953; live oil **2.231823 cP**. Gas (3.49): Tpc 394.2812 R, ppc 660.9813 psia, Tpr 1.520919, ppr 0.658284, y 0.0245667837 (5 Newton steps), **Z 0.937409**, 25.098538 kg/m3 (with M_air 28.9647), Bg 0.036535, viscosity 0.01223822 cP. Surface tension: M_o 209.0722, x_o 0.86141451, P_o 536.7732, P_g 80.5288,
**15.8939 mN/m**. For 0.01 Sm3/s of stock-tank oil: oil 0.01069329, gas 0.03087619, water 0.0025 m3/s (water volume factor 1 here; the engine takes IF97's density). (T in Rankine is F + 459.67 for the gas; [WB00] prints 460 in the oil equations.)

### 14.13 Recycle by direct substitution, Wegstein and Broyden (`rec3.py`, own)

```
FEED 100 mol/s (55, 12, 15, 18), 285 K, 30 bar -> MIX -> HP separator (30 bar, adiabatic) -> gas
HP liquid -> valve 8 bar -> LP separator -> liquid;   LP gas -> compressor (isentropic 0.75, 30 bar) -> cooler 313.15 K -> back to MIX
```

Tear: the stream back. h of formation in the example: -74900, -84700, -103800, -126100 J/mol; theta removes them, so they do not matter with theta. F = 100. Start: zero flow, theta 0. P is constant and left out. Values are u = (n_i/100, theta/(R T0)).

| Pass | u(C1) | u(C2) | u(C3) | u(C4) | u(theta) | residual | predicted |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 0 | 0 | 0 | 0 | 5.519e-1 | |
| 2 | 0.040116225 | 0.014980412 | 0.012113779 | 0.005471393 | -0.25328802 | 1.919e-2 | |
| 3 | 0.039449041 | 0.015890975 | 0.012963488 | 0.005849067 | -0.272481531 | 1.878e-3 | |
| **Wegstein** 3: q | 0 | -0.174901126 | -0.152871264 | -0.127580589 | -0.1084805 | | 2.139e-3 |
| 4 | 0.039458544 | 0.016050234 | 0.013093384 | 0.005897251 | -0.274563653 | 5.984e-5 | 6.851e-5 |
| 5 | 0.039457713 | 0.016045862 | 0.013091000 | 0.005897234 | -0.274632162 | 1.402e-5 | 1.301e-5 |
| 6 | 0.039457916 | 0.016045953 | 0.013091040 | 0.005897172 | -0.274618137 | 3.077e-7 | 2.764e-7 |
| **Broyden** 4 | 0.039459575 | 0.016041239 | 0.013088390 | 0.005896438 | -0.274563775 | 5.482e-5 | 6.149e-5 |
| 5 | 0.039457900 | 0.016045820 | 0.013091084 | 0.005897197 | -0.274618750 | 1.463e-6 | 1.381e-6 |
| 6 | 0.039457897 | 0.016045923 | 0.013091037 | 0.005897171 | -0.274618186 | 2.298e-7 | 2.225e-7 |

Passes 1 to 3 are the same for all methods. G of pass 3: 0.039458544, 0.016026526, 0.013076160, 0.005891799, -0.274359888. Direct substitution: 7 passes, error 5.2e-7. **Solution** (Broyden to 1e-10, 9 passes): 0.039457893, 0.016045942, 0.013091035, 0.005897170, -0.274618227; recycle
**7.449203978 mol/s**; mixer 287.082637 K, HP gas 75.259620, HP liquid 32.189584, LP separator 269.476933 K, LP liquid 24.740380 mol/s, compressor outlet 360.070962 K, 29858.953 W, cooler 20590.457 W. Check: 75.259620 + 24.740380 = 100.000000.

At 2 bar and a cooler outlet of 303.15 K the recycle comes back **two-phase** (VF 0.729246), 14.153630877 mol/s: theta 8, 9 and 10 passes (Wegstein, Broyden, direct); full enthalpy 17, 9, 10; temperature 8, 8, 10. Temperature works here only because the composition fixes the vapour fraction at a given T; it cannot
carry a boiling pure stream.

### 14.14 Liquid recycle (`recycle.py`, `recycle_hard.py`, own; the topology of benchmark 07)

Feed 27.777778 mol/s (0.75, 0.12, 0.08, 0.05), 303.15 K, 30 bar; chiller 253.15 K; part r of the liquid returns. r = 0.5: recycle 0.81116692, 0.68734793, 1.11662764, 1.10504224 = 3.72018473 mol/s, VF after the chiller 0.7637825157, gas 24.05759305, purge 3.72018473.
Passes to 1e-6: direct 20, Wegstein 4 (q = -1 for each flow in pass 3), Broyden 4. This loop is exactly linear: liquid returned to the vessel it came from does not change the equilibrium, only the amount. Hence `u_new = r u + constant`, `q = r/(r - 1)`: -1, -9 and -49 for r = 0.5, 0.9
and 0.98. The bound at -5 is what slows Wegstein there, and Broyden has no such bound.

| r | recycle, mol/s | direct | Wegstein -5 | Wegstein -20 | Broyden |
|---|---|---|---|---|---|
| 0.9 | 33.48166259 | 121 passes, error 9.7e-7 | 20, 1.5e-7 | 4, 2e-13 | 4, below 1e-12 |
| 0.98 | 182.28905187 | 150, **error 1.4e-2** with a residual of 3.1e-4 | 80, 6.6e-5 | 34, 3.0e-6 with a residual of 5.6e-7 | 4, below 1e-11 |

The Wegstein rows used the residual test alone. They show why the predicted correction is part of the test (11.5).

### 14.15 Tear streams (`tear.py`, own)

Loop of 14.13, units in request order MIX, HP, VLV, LP, K, E: one component, one tear by the rule = the stream first in the request (MIX to HP); with a recycle object on E to MIX that stream is torn instead, order MIX, HP, VLV, LP, K, E.
Nested loops 0>1 (s0), 1>2 (s1), 2>0 (s2), 2>1 (s3), 2>3 (s4): components {0, 1, 2}, {3}; **one** tear, s1, opens both loops; order 2, 0, 1, then 3.

### 14.16 One Adjust and two controllers (`loops.py`, own; the topology of benchmark 19)

*Adjust:* heater duty for 303.15 K, 14.3's stream at 30 bar, 100 mol/s, bounds 0 to 2e6 W, start 1e5 W. Duty and T - 303.15: 100000, 14.234221781; 95000 (step 0.05 x0, smaller than 0.01 of the range), 13.036191796; 40593.215671, 0.070890877; 40295.733593, 0.000379035; **40294.134483**, 1.2e-8.

*Two controllers:* PIC on the valve's outlet pressure (1e6 to 6.9e6, start 5e6, target 3e6), TIC on the duty (0 to 2e6, start 1e5, target 303.15 K). Scales 3e6 Pa and 100 K. U0 = (0.677966102, 0.05), R0 = (0.666666667, 0.233577920), PV2 = 326.507792 K.
J = [1.966666667, 0; 0.253202099, 4.560576233]. Iterates: (0.338983051, 0.017603500), T 301.944881; (0.338983051, 0.020244020), 303.195962; (0.338983051, **0.020147020**), 303.149976. Duty 40294.031 W, output of PIC **0.338983051** (benchmark 19 demands 0.33898), 6 evaluations.

## 15. Tasks

### 15.1 Order

Accepted by the coordinator. The order of STATUS holds; M6-1 becomes two tasks. The others need only M6-1B, but wait for M6-2 as the proof of the interface.

```
M6-0 -> M6-1A -> M6-1B -> M6-2 -> { M6-3, M6-4, M6-5, M6-6, M6-6B, M6-7 } in parallel -> M6-8
```

- M6-3, M6-4 and M6-5 need no unit of M6-2: their tests build inlets by a flash. (M6-3's two-feed vessel uses `mixer::mix`, a function that M6-1B writes with the mixer's stub because it is five lines.)
- M6-6 and M6-6B meet only in `Fluid` (10.4).
- M6-7 tests with the units of M6-2.
- Merges one after the other; each rebases, and only one full check runs on the computer at a time.
- **M6-2 runs first and alone** (ruled): it proves the interface. If it has to change `Fluid` or `UnitOp`, that is better known before the others use it. Then the others run in parallel.

### 15.2 Files

Shared files belong to one task. Another task that needs a change there asks the coordinator.

| Task | Owns | Delivers | Done when |
|---|---|---|---|
| M6-1A | `crates/api/src/contract*`, the reading of hypotheticals in `api/lib.rs`; `validation/src/case.rs` (`plus`, `minus`); ARCHITECTURE 2, 6, 7, 10 | the whole flowsheet contract, unknown fields reported, the new stream keys and reason codes, fixtures round trip; hypotheticals completed by estimates (4.5) | V100 to V102; the hash changes only by new keys, listed; benchmark 17's standard volumes; benchmark 18 |
| M6-1B (done, D192) | `unitops/{lib,stream,notice,spec,unit,registry,balance}.rs`, `unitops/fluid/{mod,eos,eos_transport,saturation,steam}.rs`, `mixer::mix`, all stubs; `solver/{lib,graph}.rs`; `api/{build,results}.rs`; `api/lib.rs`, `api/steam.rs`; `validation/src/m6/mod.rs` and stubs; `determinism.rs` | section 3; both valves on one unit; topological solve without loops | gate of 3.5; V103, V104 |
| M6-2 | its files of 3.1 | 7.1 to 7.7, energy streams, air cooler | V105 to V113; benchmarks 01, 02, 03, 05 unchanged |
| M6-3 | `separator.rs`, `tank.rs` | 7.8 | V115 to V118; benchmark 04 |
| M6-4 | `pump.rs`, `compressor.rs`, `expander.rs`, `polytropic.rs`, `curve.rs` | section 8 | V120 to V129; benchmark 06 |
| M6-5 | `heat_exchanger.rs`, `effectiveness.rs` | section 9 | V130 to V134; benchmark 08 |
| M6-6 | `pipe/*`, `orifice.rs`, `data/fittings` | 10.1 to 10.3 | V140 to V151; benchmarks 09 and 16; both flow-pattern maps, selectable; [PPBB79] Tables 2 and 3 transcribed from the images and scored; a proposed limit for high-pressure condensate; anything that speaks against the 1973 map as the default brought to the coordinator |
| M6-6B | `fluid/blackoil/*` | 10.4 | V155 to V158; second witnesses |
| M6-7 | `solver/{tear,recycle,logic,backward}.rs` (and `solver/lib.rs` from here on) | section 11 | V165 to V179; benchmarks 07, 10, 19 |
| M6-8 | `validation/cases/m6/benchmarks`, `crates/api/tests/benchmarks.rs`, the comparison report | 13.2 | every blocking check of 01 to 10, 16 to 19 passes or is ruled; each difference named |

Each task also adds its cases, its `docs/DECISIONS.md` entry and its STATUS lines. No task edits `crates/transport`, `crates/components/src/assay` or `data/transport`.

**Requests to Milestone 5's coordinator** (nothing is needed to start): (1) `fs-transport` warnings as `(code, text)` instead of text, so that merging need not strip numbers; (2) (**done, corrected 2026-12-24:** D179) a viscosity for alcohol, glycol and amine solutions, D178's first follow-up: until then lines with more than 1 mass % of them in water need the user's value. A third request, nitrogen's parachor, is done (D178).

## 16. Questions and their answers

**Answered by the owner (2026-12-24, "Approve all")**

| # | Question | Answer |
|---|---|---|
| O1 | This design | approved |
| O2 | The object types in no task | (a) as 5.8. Benchmarks 10 and 19 need two of them; solids and relief are refused or left out with their reason |
| O3 | What a "rated" exchanger means | (a) UA, or U and area, given; the outlets are calculated. Film coefficients from geometry are a project of their own |
| O4 | The Black Oil package without an enthalpy | (a) pipe, valve and splitter at constant temperature, with a warning; refused elsewhere |
| O5 | The default recycle method | (a) Broyden, then Wegstein |
| O6 | A hypothetical by boiling point, molar mass and SG only | (b) `solve` estimates what is missing and names every estimate in a message. Amends D156 Q-G1; 4.5, task M6-1A |

**Ruled by the M6 coordinator (2026-12-24)**

| # | Question | Ruling |
|---|---|---|
| C1 | Benchmark 18's hypothetical | went to the owner as O6 |
| C2 | New optional request keys of 4.4 | all, `efficiencyBasis` included. A request without them gives what it gives without them |
| C3 | Feed streams with too many specifications | D73 stays in milestone 6 |
| C4 | `pressureRatio` of an expander | inlet over outlet, above 1. What the app sends is recorded in 8.3: it names no direction |
| C5 | Acceleration pressure drop | inside `frictionPressureDrop`, with its own key |
| C6 | `elbow_90`; bore of contractions and expansions | the long-radius welded elbow, r/d 1.5: closed with [H81] (800, 0.20), no warning needed. The smaller bore, with a message |
| C7 | Radius taps | refused until the tap position is seen in a source |
| C8 | Level of an object's error text | `error`, in M6-1A, as a listed change |
| C9 | A controller that acts in dynamics only | `solved`, with reasons |
| C10 | Beggs-Brill (ruled again after the owner supplied [BB73] and [PPBB79]) | two-phase pipes no longer wait: level, uphill and downhill flow are in M6-6, with the pipe's roughness. Both maps are built and tested on [PPBB79]; the 1973 map is the default unless M6-6 shows a reason (10.1). One-phase pipes as before |

Also ruled: the task order of section 15.

## 17. Papers wanted

In the order of what they unlock. Supplied by the owner since the first version: Beggs and Brill 1973, Payne et al. 1979, Hooper 1981. None was bought or taken from behind a login.

| Paper | Unlocks |
|---|---|
| Brill, Mukherjee, Multiphase Flow in Wells, SPE Monograph 17 (1999), ISBN 978-1-55563-080-5; or Robinson's thesis (Tulsa, 1974) | useful, not needed: the later map's constants and where its transition begins |
| Two-Phase Flow in Pipes: Numerical Improvements and Qualitative Analysis for a Refining Process, Oil Gas Sci. Technol. 70 (2015), ogst120305 (free, but the site refuses programs: a person can open it) | a second witness of the later map, and a study of the correlation's jumps |
| Darby, Chem. Eng. 106 (July 1999) 101 | contractions perhaps, foot and stop-check valves perhaps; a second opinion on the rest |
| Schultz, The Polytropic Analysis of Centrifugal Compressors, J. Eng. Power 84 (1962) 69, doi 10.1115/1.3673381 | comparison only |
| Wegstein, Commun. ACM 1(6) (1958) 9, doi 10.1145/368861.368871 | the original of 11.5 |
| Petalas, Aziz, J. Can. Pet. Technol. 39(6) (2000) 43, doi 10.2118/00-06-04; Lockhart, Martinelli, Chem. Eng. Prog. 45 (1949) 39 | the two refused correlations |

DOIs of Schultz and Petalas are from memory: **unverified**.
