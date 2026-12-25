# Flowstead Engine: architecture

Status: design, approved for implementation. Section 12 lists the owner's answers and the two questions still open.
Every type and function signature here is the contract an implementer builds to. Change a signature only with a
new entry in `docs/DECISIONS.md`.

## 1. What the engine is

A process-simulation engine in Rust (edition 2024, stable toolchain), written from published science only
(`docs/DATA_SOURCES.md`, clean-room rules in `docs/DECISIONS.md` D1). One code base, two targets:

- native library behind an HTTP service (server);
- `wasm32-unknown-unknown` for the browser.

Both targets must return bit-identical numbers for the same request (section 8).

## 2. Workspace layout

```
flowstead-engine/
  Cargo.toml                 workspace, shared lints, shared dependency versions
  rust-toolchain.toml        pinned stable toolchain (determinism: one compiler for all builds)
  clippy.toml                disallowed-methods list (section 8)
  crates/
    numerics/     fs-numerics    deterministic maths: libm wrappers, cubic roots, LU, Cholesky, 1-D root finders
    units/        fs-units       quantities and conversions
    components/   fs-components  compound database, pseudo-components, kij tables, data provenance
    thermo/       fs-thermo      EOS models, ideal gas, departures, derivatives, liquid density methods
    flash/        fs-flash       stability, flashes, envelopes, hydrates, water dew point
    transport/    fs-transport   viscosity, thermal conductivity, surface tension
    unitops/      fs-unitops     streams and unit operations
    solver/       fs-solver      flowsheet graph, sequential-modular solver, recycles, Adjust, Set
    api/          fs-api         JSON contract (serde types), request dispatch, error mapping
    service/      fs-service     HTTP service (native only; axum)
    wasm/         fs-wasm        cdylib with the browser entry points (wasm only)
    validation/   fs-validation  runs validation/cases, writes the comparison report
  data/
    compounds/*.toml             one file per compound, every value with source and licence
    kij/*.toml                   binary interaction tables per EOS, with sources
    SOURCES.toml                 registry of sources: id, citation, licence, URL, date accessed
  validation/
    cases/**/*.json              validation cases (format in docs/VALIDATION.md)
    reference/                   scripts that produced reference values (not part of the engine)
    REPORT.md                    generated comparison report
  benches/                       criterion benchmarks
  docs/                          ARCHITECTURE, THERMO-DESIGN, VALIDATION, DATA_SOURCES, DECISIONS, STATUS
  .github/workflows/ci.yml       fmt, clippy -D warnings, tests native, tests wasm, determinism hash, validation
```

Dependency direction (a crate may depend only on crates to its left):

```
numerics -> units -> components -> thermo -> flash -> transport -> unitops -> solver -> api -> {service, wasm, validation}
```

`transport` depends on `thermo` and `flash` results (phase compositions, densities) but `flash` never depends on
`transport`.

External crates allowed (all MIT or Apache-2.0; check licence before adding any other, record in DECISIONS):
`serde`, `serde_json`, `libm`, `toml` (build-time only, in `components/build.rs`),
`criterion` (dev), `axum` + `tokio` (service only), `wasm-bindgen` (wasm only). No linear-algebra crate: systems
are small (number of components + 2) and we need bit-identical results, so `numerics` owns LU and Cholesky.

## 3. Conventions that hold everywhere

- `f64` only. SI inside: K, Pa, mol, mol/s, kg, m, s, J, W; molar quantities per mol (J/mol, m3/mol), molar mass in
  kg/mol internally. The wire contract uses kg/kmol for molecular weight and J/kg for specific quantities; the
  conversion happens in `api` only.
- Gas constant `R = 8.314462618 J/(mol K)` (CODATA 2018, exact). One constant, in `fs-numerics::consts`.
- Compositions are `&[f64]` slices in the order of the `ComponentSet`. No hash-map iteration in numeric code.
- No `unsafe`. No `unwrap`, `expect`, `panic!`, `unreachable!`, or unchecked indexing on external input in library
  crates (workspace lints: `clippy::unwrap_used`, `clippy::expect_used`, `clippy::panic` denied outside tests).
- Every public fallible function returns `Result<T, E>` with a typed error (section 7).
- A value that does not apply is never returned as a number: use `Prop<T>` (section 7.2).
- No global mutable state. A `ThermoModel` is immutable after construction and `Send + Sync`.

## 4. Crate APIs

Signatures are normative; private helpers are the implementer's choice.

### 4.1 `fs-numerics`

```rust
pub mod consts { pub const R: f64 = 8.314462618; }

/// Transcendental functions routed through the `libm` crate so native and wasm agree bit for bit.
pub mod math {
    pub fn exp(x: f64) -> f64;   pub fn ln(x: f64) -> f64;   pub fn log10(x: f64) -> f64;
    pub fn pow(x: f64, y: f64) -> f64;  pub fn cbrt(x: f64) -> f64;
    pub fn sin(x: f64) -> f64;   pub fn cos(x: f64) -> f64;  pub fn acos(x: f64) -> f64;
    pub fn atan(x: f64) -> f64;  pub fn tanh(x: f64) -> f64; pub fn sinh(x: f64) -> f64; pub fn cosh(x: f64) -> f64;
    // sqrt, abs, min, max, floor: IEEE-exact, std versions are allowed.
}

/// Real roots of z^3 + c2 z^2 + c1 z + c0 = 0, ascending, each polished on the original polynomial.
pub fn cubic_real_roots(c2: f64, c1: f64, c0: f64) -> CubicRoots;
pub struct CubicRoots { pub n: u8, pub z: [f64; 3] }

pub struct DenseMatrix { /* row-major n x n */ }
pub fn lu_solve(a: &mut DenseMatrix, b: &mut [f64]) -> Result<(), NumericsError>;        // partial pivoting
pub fn cholesky_solve(a: &mut DenseMatrix, b: &mut [f64]) -> Result<(), NumericsError>;  // fails if not SPD
/// Modified Cholesky (added multiple of the identity, Nocedal-Wright Alg. 3.3; DECISIONS D32): shifts the diagonal
/// until SPD; returns the shift used.
pub fn modified_cholesky_solve(a: &mut DenseMatrix, b: &mut [f64]) -> Result<f64, NumericsError>;
/// Trust-region step (M3-2, D59): (H + lambda I) d = -g, smallest lambda >= 0 with |d| <= radius.
pub fn trust_region_step(h: &DenseMatrix, g: &[f64], radius: f64) -> Result<TrustRegionStep, NumericsError>;

/// Bracketed root finder (Brent). Deterministic iteration count for a given input.
pub fn brent<F: FnMut(f64) -> Result<f64, E>, E>(f: F, a: f64, b: f64, tol: RootTol, max_iter: u32)
    -> Result<Root, RootError<E>>;
/// Newton with a bracket safeguard: takes the Newton step when it stays inside the bracket, else bisects.
pub fn safeguarded_newton<F, E>(f: F, x0: f64, lo: f64, hi: f64, tol: RootTol, max_iter: u32)
    -> Result<Root, RootError<E>> where F: FnMut(f64) -> Result<(f64, f64), E>;

/// Compensated (Neumaier) summation for sums whose order must not matter to the last bits.
pub fn sum(xs: &[f64]) -> f64;
```

### 4.2 `fs-units`

```rust
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Quantity { Temperature, TemperatureDifference, Pressure, PressureDifference, MolarFlow, MassFlow,
    VolumeFlow, Power, MassEnthalpy, MolarEnthalpy, MassEntropy, MolarEntropy, Density, Viscosity, /* ... */ }

pub struct UnitDef { pub id: &'static str, pub symbol: &'static str, pub quantity: Quantity, pub factor: f64,
                     pub offset: f64, pub gauge: bool }   // id: stored and sent on the wire; symbol: displayed

/// value in `unit` -> SI. `p_atm` is used only by gauge pressure units (barg, psig, kPag).
pub fn to_si(quantity: Quantity, unit: &str, value: f64, p_atm: f64) -> Result<f64, UnitError>;
pub fn from_si(quantity: Quantity, unit: &str, si: f64, p_atm: f64) -> Result<f64, UnitError>;
pub fn units_of(quantity: Quantity) -> &'static [UnitDef];
pub fn unit(id: &str) -> Option<&'static UnitDef>;
pub mod conv;       // exact conversion constants (lb, ft, psi, Btu_IT, ...)
pub mod standard;   // standard conditions: 15 C / 101.325 kPa (ISO 13443), 60 F / 14.696 psia; molar volumes
```

Unit symbols and quantities are exactly those of Flowstead's `shared/units/test-vectors.json`; that file is copied
from `reference/flowstead/shared/units/` as the test vector set (D15) and every vector
must pass at relative tolerance 1e-9. Temperature is affine (`si = value * factor + offset`); differences are
linear.

### 4.3 `fs-components`

```rust
pub struct Sourced<T> { pub value: T, pub source: &'static str, pub note: &'static str, pub grade: Grade }  // source: id in data/SOURCES.toml
pub enum Grade { Verified, SingleSource, Estimated }  // D37, D57; evidence in data/components_check.md
pub struct Source { pub id, citation, kind, licence_class: LicenceClass, licence, obtained, accessed, url }  // all &'static str
pub enum LicenceClass { A, B, OwnerException }

pub struct Compound {
    pub id: CompoundId,                  // stable integer, order of the built-in table
    pub name: &'static str,              // canonical display name (matches Flowstead's catalogue names)
    pub aliases: &'static [&'static str],
    pub cas: &'static str,
    pub formula: &'static str,
    pub molar_mass: Sourced<f64>,        // kg/mol
    pub tc: Sourced<f64>,  pub pc: Sourced<f64>,  pub vc: Sourced<f64>,  pub omega: Sourced<f64>,
    pub tb: Option<Sourced<f64>>,        // normal boiling point, K
    pub tm: Option<Sourced<f64>>,        // melting / triple point, K
    pub dipole: Option<Sourced<f64>>,    // C m
    pub hf_ig_298: Option<Sourced<f64>>, // J/mol, ideal gas, 298.15 K
    pub s_ig_298: Option<Sourced<f64>>,  // J/(mol K), ideal gas, 298.15 K, reference pressure in `s_ref_pressure`
    pub gf_ig_298: Option<Sourced<f64>>, // J/mol
    pub cp_ig: Sourced<CpIdealGas>,
    pub vapour_pressure: Option<Sourced<VapourPressure>>,
    pub liquid_density: LiquidDensityData,      // COSTALD V*, omega_SRK; Rackett Z_RA; std density at 15.556 C
    pub volume_shift: VolumeShiftData,          // Peneloux c for SRK and PR, with method recorded
    pub chung_kappa: Option<Sourced<f64>>,      // Chung association factor (D142; flat fields, no TransportData struct)
    pub parachor: Option<Sourced<f64>>,         // Quayle 1953 (D142); Vc and dipole are the existing fields
    pub family: Family,                         // Paraffin, Naphthene, Aromatic, Olefin, Water, AcidGas, Inert, ...
    pub origin: Origin,                         // Database | Hypothetical { method } | Structure { method }
}

pub enum CpIdealGas {   // + Nasa9 { r, ranges } and Sum { r, c0, power, planck, t_min, t_max } (D36, D38)
    /// cp/R = sum a_k T^k, k = 0..4, valid t_min..t_max (Poling, Prausnitz, O'Connell, App. A form).
    Polynomial { a: [f64; 5], t_min: f64, t_max: f64 },
    /// cp/R = c0 + sum v_k (u_k/T)^2 exp(u_k/T) / (exp(u_k/T) - 1)^2 (Planck-Einstein; reference-EOS ideal parts).
    PlanckEinstein { c0: f64, terms: &'static [(f64, f64)], t_min: f64, t_max: f64 },
    /// cp = A + B ((C/T)/sinh(C/T))^2 + D ((E/T)/cosh(E/T))^2 (Aly and Lee 1981).
    AlyLee { a: f64, b: f64, c: f64, d: f64, e: f64, t_min: f64, t_max: f64 },
}
impl CpIdealGas {
    pub fn cp(&self, t: f64) -> f64;                    // J/(mol K)
    pub fn h_integral(&self, t0: f64, t: f64) -> f64;   // integral of cp dT, analytic
    pub fn s_integral(&self, t0: f64, t: f64) -> f64;   // integral of cp/T dT, analytic
}

pub struct ComponentSet { /* ordered list of compounds for one flowsheet */ }
impl ComponentSet {
    pub fn from_names(db: &Database, names: &[&str]) -> Result<Self, ComponentError>;   // hypotheticals: M1-10
    pub fn requested_name(&self, i: usize) -> Option<&str>;   // the spelling the request used, echoed in results
    pub fn len(&self) -> usize;
    pub fn get(&self, i: usize) -> Option<&Compound>;
    pub fn index_of(&self, name: &str) -> Option<usize>;
}

pub struct Database;      // built-in table, generated at build time from data/compounds/*.toml
impl Database {
    pub fn builtin() -> &'static Database;
    pub fn find(&self, name_or_cas: &str) -> Option<&Compound>;   // case-insensitive, aliases included
    pub fn search(&self, query: &str, limit: usize, offset: usize) -> Vec<&Compound>;
}

/// Binary interaction parameters for one EOS family; missing pairs follow `KijDefault`.
pub struct KijTable { /* symmetric, per pair: k0, k1, k2 (kij = k0 + k1 T + k2 / T), source */ }
pub enum KijDefault { Zero, ChuehPrausnitz { exponent: f64 } }
pub fn kij_table(set: &ComponentSet, eos: EosFamily, user: &[UserKij], default: KijDefault) -> KijTable;

pub struct HypotheticalSpec { pub name: String, pub nbp: Option<f64>, pub molar_mass: Option<f64>,
    pub sg: Option<f64>, pub tc: Option<f64>, pub pc: Option<f64>, pub omega: Option<f64> }
pub enum PseudoMethod { RiaziDaubert, LeeKesler, Twu }
/// Builds a compound from NBP / SG / MW; records which properties were estimated and by which correlation.
pub fn characterise(spec: &HypotheticalSpec, method: PseudoMethod) -> Result<(Compound, Vec<Estimated>), ComponentError>;
// As built (M1-10, D43): characterise(spec, Characterisation { critical: PseudoMethod, omega: OmegaMethod }, index)
//   -> Result<Characterised { properties: HypotheticalProperties, compound, estimated }, HypotheticalError>;
// estimate_hypotheticals(specs, how) -> Vec<Result<HypotheticalProperties, _>>; ComponentSet::push_hypothetical.
```

`build.rs` reads `data/compounds/*.toml` and `data/kij/*.toml`, checks that every value names a source present in
`data/SOURCES.toml` with a licence on the allowed list, and generates the static table. A value without a source
fails the build.

### 4.4 `fs-thermo`

```rust
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PhaseKind { Vapour, Liquid }            // which root family / which model branch to evaluate
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum RootChoice { Vapour, Liquid, MinGibbs } // largest root, smallest root, or the lower Gibbs energy

pub struct EosConfig {
    pub family: EosFamily,                 // PengRobinson, PengRobinson78, Srk
    pub volume_shift: VolumeShift,         // None | Peneloux
    pub liquid_density: LiquidDensityMethod, // Eos | Costald | Rackett
    pub enthalpy_basis: EnthalpyBasis,     // Formation (default) | IdealGas298
    pub entropy_datum: EntropyDatum,       // ThirdLaw | HysysCompatible (default open: DECISIONS D23)
    pub water_alpha: WaterAlpha,           // PengRobinson1980 (default for PR, D22) | Soave
    pub kij: KijTable,
}

pub struct CubicEos { /* components, config, per-component critical constants and m(omega) */ }
// As built (M2-1, D44): CubicEos::new(Vec<CubicConstants { tc, pc, omega, water }>, EosConfig { family,
//   water_alpha, kij: KijMatrix }) or CubicEos::from_set(set, family); a_pure(i, T) -> (a, da/dT, d2a/dT2);
//   mixture(T, x) -> Mixture { a, da_dt, d2a_dt2, b, a_i, b_i }; solve(T, P, x, RootChoice) -> CubicState
//   { z, v, A, B, n_roots, root, mixture }. M2-2 (D45): CubicEos::{ln_phi, eval -> PhaseEval, residual_of,
//   residual -> Residual}; derived(T, v, &Residual, cp0, M) -> Derived; CubicPackage { set, eos, basis }
//   ::phase_props(T, P, x, RootChoice) -> PhaseProps (plain f64; Prop and the 4.1 rules are M2-5). The
//   ThermoModel trait is introduced when the flash needs it (M3). M2-3 (D46): CubicEos::{helmholtz(T, V, n)
//   -> Helmholtz { f, f_t, f_v, f_n, f_tt, f_tv, f_vv, f_nt, f_nv, f_nn }, pressure(T, V, n) -> PressureEval
//   { p, dp_dv, dp_dt, dp_dn }, eval_with_derivs -> (PhaseEval, PhaseDerivs), residual_via_helmholtz}.

/// Everything a flash needs from one phase evaluation. Vectors have length = number of components.
pub struct PhaseEval {
    pub z: f64,                    // compressibility factor (untranslated EOS)
    pub v: f64,                    // molar volume from the EOS, m3/mol (untranslated)
    pub ln_phi: Vec<f64>,
    pub n_roots: u8,               // real roots > B found at this T, P, x
    pub root: RootChoice,          // which one was returned
}
pub struct PhaseDerivs {
    pub dlnphi_dt: Vec<f64>,       // at constant P, n
    pub dlnphi_dp: Vec<f64>,       // at constant T, n
    pub dlnphi_dn: DenseMatrix,    // n_total * d ln phi_i / d n_j, symmetric
    pub dv_dt: f64, pub dv_dp: f64,
}
pub struct Residual {              // residual = real minus ideal gas at the same T, P, composition
    pub h: f64, pub s: f64, pub g: f64, pub cp: f64, pub cv: f64,   // J/mol, J/(mol K)
    pub dp_dt_v: f64, pub dp_dv_t: f64,                               // Pa/K, Pa mol/m3
}

pub trait ThermoModel: Send + Sync {
    fn components(&self) -> &ComponentSet;
    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError>;
    fn eval_with_derivs(&self, t: f64, p: f64, x: &[f64], root: RootChoice)
        -> Result<(PhaseEval, PhaseDerivs), ThermoError>;
    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError>;
    /// Pressure and its derivatives from T, molar volume, composition (for TV / UV work and envelopes).
    fn pressure(&self, t: f64, v: f64, x: &[f64]) -> Result<PressureEval, ThermoError>;
    /// Vapour / liquid label for a single-phase state (THERMO-DESIGN section 4.4). Cosmetic: no number depends on it.
    fn label(&self, t: f64, p: f64, x: &[f64], eval: &PhaseEval) -> PhaseKind;
}
impl ThermoModel for CubicEos { /* ... */ }
// As built (M3-2, D59): the trait has n_components() and critical(i) -> Critical { tc, pc, omega } (what the
//   Wilson estimate needs) in place of components() and label(); eval, eval_with_derivs, residual, pressure as
//   above; label(t, p, x, root) -> PhaseLabel was added with M3-3. The flash crate depends on the trait only.

/// Full property set of one phase, on the configured enthalpy basis. Built from eval + residual + ideal gas.
pub struct PhaseProps {
    pub kind: PhaseKind,
    pub molar_mass: f64,          // kg/mol
    pub z: Prop<f64>,             // vapour only
    pub molar_volume: f64,        // m3/mol, after volume shift / liquid density method
    pub density: f64,             // kg/m3
    pub h: f64, pub s: f64, pub g: f64, pub u: f64,   // J/mol, J/(mol K)
    pub cp: f64, pub cv: f64,
    pub speed_of_sound: Prop<f64>,
    pub joule_thomson: Prop<f64>, // K/Pa
    pub ln_phi: Vec<f64>,
}
pub fn phase_props(model: &dyn ThermoModel, t: f64, p: f64, x: &[f64], kind: PhaseKind)
    -> Result<PhaseProps, ThermoError>;

pub mod ideal {
    pub fn cp(set: &ComponentSet, t: f64, x: &[f64]) -> f64;
    /// Ideal-gas enthalpy on the chosen basis (THERMO-DESIGN section 6).
    pub fn h(set: &ComponentSet, t: f64, x: &[f64], basis: EnthalpyBasis) -> Result<f64, ThermoError>;
    /// Ideal-gas entropy at T, P, including the mixing term.
    pub fn s(set: &ComponentSet, t: f64, p: f64, x: &[f64], basis: EnthalpyBasis) -> Result<f64, ThermoError>;
}
```

Later models (`Gerg2008`, `Iapws95`, `Nrtl`, `Uniquac`, `Cpa`) implement `ThermoModel`. Activity models implement it
with `ln_phi_i = ln(gamma_i) + ln(f_i_pure_liquid / P)` for the liquid branch and an EOS for the vapour branch.

### 4.5 `fs-flash`

```rust
pub struct Phase {
    pub kind: PhaseLabel,            // Vapour | Liquid1 | Liquid2 (Liquid2 = aqueous when water-rich, section 9 of THERMO-DESIGN)
    pub fraction: f64,               // mole fraction of the feed in this phase
    pub x: Vec<f64>,
    pub eval: PhaseEval,
}
pub struct FlashResult {
    pub t: f64, pub p: f64,
    pub phases: Vec<Phase>,          // 1 to 3; contract keys vapour, liquid1, liquid2 (aqueous), liquid3 (D91, D101)
    pub h: f64, pub s: f64, pub v: f64,   // overall molar values on the configured basis
    pub diagnostics: FlashDiagnostics,    // iterations per stage, stability tm values, path taken
    pub notes: Vec<Note>,                 // e.g. "input vapour fraction ignored because ..." (never silent)
}
pub struct FlashOptions { pub max_phases: u8, pub water: WaterHandling, pub tolerances: FlashTol }
pub enum WaterHandling { Rigorous, FreeWater }

pub enum StabilityVerdict { Stable, Unstable { trials: Vec<UnstableTrial> }, }
pub struct UnstableTrial { pub w: Vec<f64>, pub tm: f64, pub start: TrialStart }

pub fn stability(model: &dyn ThermoModel, t: f64, p: f64, z: &[f64], opts: &StabilityOptions)
    -> Result<StabilityVerdict, FlashError>;
// As built (M3-2, D59): stability(...) -> Result<StabilityAnalysis { verdict, feed: PhaseEval, trials:
//   Vec<TrialReport> }, FlashError>; UnstableTrial also carries `converged`; TrialStart { VapourLike, LiquidLike,
//   IdealGas, Supplied(k) }; StabilityOptions { tol, max_iterations, ss_steps, tm_unstable, tm_unconverged,
//   extra_trials }; tm(model, T, P, z, W) and wilson_ln_k(model, T, P, i) are public. FlashError { InvalidInput,
//   Thermo, Numerics, NotConverged }. M3-1 (D60): rachford_rice(z, k, &RachfordRiceOptions { f_tol, x_tol,
//   max_iterations, beta_start }) -> RachfordRice { TwoPhase(RachfordRiceSolution { beta, liquid, x, y,
//   residual, iterations, formulation, bracket }), AllAboveOne, AllBelowOne }; rachford_rice_f(z, k, beta).
//   M3-3 (D61): flash_pt(model, t, p, z, &FlashOptions { tol, ss_first, max_ss, dem_every, max_newton, stability,
//   k_start }) -> PtFlash { t, p, beta, phases: Vec<FlashPhase { label, fraction, x, eval }>, diagnostics:
//   FlashDiagnostics { route, ss_iterations, dem_extrapolations, newton_iterations, residual, dg, stability },
//   notes }. Overall h, s, v and Prop handling arrive with M3-7 (they need the package, not the model).
//   pure_saturation(model, t, i) -> Option<PureSaturation { p, liquid, vapour, iterations }>.
//   M3-4 (D68): flash_p_vf / flash_t_vf(model, p or t, vf, z, &SaturationOptions { tol, max_newton, scan_points,
//   range, flash, warm }) -> SaturationResult { primary, others, notes } of SaturationPoint { t, p, vf, x, y,
//   iterations, route, bulk_tm }; FlashError::SpecNotReachable { spec, value, reason }. M3-7 (D64):
//   stream_props(&CubicPackage, &PtFlash) -> StreamProps.

pub fn flash_pt(model: &dyn ThermoModel, t: f64, p: f64, z: &[f64], o: &FlashOptions) -> Result<FlashResult, FlashError>;
pub fn flash_ph(model: &dyn ThermoModel, p: f64, h: f64, z: &[f64], t_guess: Option<f64>, o: &FlashOptions) -> Result<FlashResult, FlashError>;
pub fn flash_ps(model: &dyn ThermoModel, p: f64, s: f64, z: &[f64], t_guess: Option<f64>, o: &FlashOptions) -> Result<FlashResult, FlashError>;
pub fn flash_p_vf(model: &dyn ThermoModel, p: f64, vf: f64, z: &[f64], o: &FlashOptions) -> Result<SaturationResult, FlashError>;
pub fn flash_t_vf(model: &dyn ThermoModel, t: f64, vf: f64, z: &[f64], o: &FlashOptions) -> Result<SaturationResult, FlashError>;
pub fn flash_tv(model: &dyn ThermoModel, t: f64, v: f64, z: &[f64], o: &FlashOptions) -> Result<FlashResult, FlashError>;
pub fn flash_uv(model: &dyn ThermoModel, u: f64, v: f64, z: &[f64], guess: Option<(f64, f64)>, o: &FlashOptions) -> Result<FlashResult, FlashError>;

/// A vapour-fraction specification can have more than one solution (retrograde region). All are returned;
/// `primary` is the one a unit operation uses (rule in THERMO-DESIGN section 8.3).
pub struct SaturationResult { pub primary: FlashResult, pub others: Vec<FlashResult> }

pub struct EnvelopeRequest { pub qualities: Vec<f64>, pub p_min: f64, pub max_points: usize }
pub struct Envelope {
    pub bubble: Vec<(f64, f64)>, pub dew: Vec<(f64, f64)>,           // (T, P), low pressure towards the critical point
    pub critical: Option<(f64, f64)>, pub cricondenbar: Option<(f64, f64)>, pub cricondentherm: Option<(f64, f64)>,
    pub quality_lines: Vec<(f64, Vec<(f64, f64)>)>,
    pub notes: Vec<Note>,                                            // why a branch stopped, if it did
}
pub fn phase_envelope(model: &dyn ThermoModel, z: &[f64], req: &EnvelopeRequest) -> Result<Envelope, FlashError>;

pub fn water_dew_point(model: &dyn ThermoModel, p: f64, z: &[f64]) -> Result<Prop<f64>, FlashError>;
pub fn hydrate_temperature(model: &dyn ThermoModel, p: f64, z: &[f64], inhibitor: Option<Inhibitor>)
    -> Result<Prop<HydratePoint>, FlashError>;
```

### 4.6 `fs-transport`

Design: THERMO-DESIGN section 12A (M5-0 plan, D140; rulings D141). Scaffolding built by M5-0b (D142): the method
enums and `TransportConfig` (defaults Chung, Pedersen CS, Chung, Macleod-Sugden), the dispatch, and the contract keys;
every method returns `NotBuilt` (method and task named) until M5-1 to M5-4 build it. The dispatch signatures below
are the target; the scaffold takes the phase kind only and gains the inputs as each method is built.

```rust
pub struct TransportConfig { pub vapour_viscosity: VapourViscosity, pub liquid_viscosity: LiquidViscosity,
    pub thermal_conductivity: Conductivity, pub surface_tension: SurfaceTension }
pub fn viscosity(set: &ComponentSet, cfg: &TransportConfig, ph: &PhaseProps, t: f64, p: f64, x: &[f64]) -> Prop<f64>;
pub fn thermal_conductivity(set: &ComponentSet, cfg: &TransportConfig, ph: &PhaseProps, t: f64, p: f64, x: &[f64]) -> Prop<f64>;
/// Between two phases of a flash result; NotApplicable for a single phase.
pub fn surface_tension(set: &ComponentSet, liquid: &Phase, other: &Phase, t: f64) -> Prop<f64>;
```

### 4.7 `fs-unitops`

```rust
pub struct StreamState {                 // a solved material stream
    pub molar_flow: f64, pub z: Vec<f64>, pub flash: FlashResult, pub props: StreamProps,
}
pub enum StreamSpec {                    // the two intensive specs of a stream, plus flow and composition
    Pt { t: f64, p: f64 }, Ph { p: f64, h: f64 }, Ps { p: f64, s: f64 }, PVf { p: f64, vf: f64 }, TVf { t: f64, vf: f64 },
}

pub struct UnitContext<'a> { pub model: &'a dyn ThermoModel, pub flash: &'a FlashOptions, pub p_atm: f64 }

pub trait UnitOp: Send + Sync {
    fn kind(&self) -> ObjectKind;
    fn ports(&self) -> PortLayout;                      // number and meaning of inlet / outlet / energy ports
    /// Degrees of freedom check: which specs are missing or conflicting, with a human-readable reason.
    fn check_specs(&self) -> Result<(), SpecError>;
    /// Forward calculation: inlets known, compute outlets and unit results.
    fn solve(&self, ctx: &UnitContext, inlets: &[&StreamState], energy_in: &[f64]) -> Result<UnitResult, UnitError>;
    /// Units that can also calculate backwards (outlet known, inlet or a spec unknown) say so here.
    fn back_solve(&self, _ctx: &UnitContext, _known: &KnownPorts) -> Result<Option<UnitResult>, UnitError> { Ok(None) }
}
pub struct UnitResult {
    pub outlets: Vec<StreamState>, pub energy_out: Vec<f64>,
    pub properties: Vec<(PropertyKey, f64)>,            // SI scalars, only those calculated
    pub texts: Vec<(PropertyKey, String)>, pub profiles: Vec<(PropertyKey, Vec<f64>)>,
    pub notes: Vec<Note>,
}
```

One module per unit: `mixer`, `splitter`, `valve`, `heater_cooler`, `heat_exchanger`, `separator`, `pump`,
`compressor`, `expander`, `pipe`, `orifice`, `component_splitter`, `tank`; later `column`, `reactor`, `relief`,
`depressuring`.

### 4.8 `fs-solver`

```rust
pub struct Flowsheet { /* objects, connections, model config; built from the api types */ }
pub struct SolveOptions { pub max_recycle_iter: u32, pub recycle_tol: RecycleTol, pub accel: RecycleAccel, pub deadline_ms: Option<u64> }
pub enum RecycleAccel { Direct, Wegstein { q_min: f64, q_max: f64 }, Broyden }

pub struct Solution { pub status: SolveStatus, pub objects: Vec<(ObjectId, ObjectOutcome)>, pub messages: Vec<Message>,
                      pub iterations: u32 }
pub fn solve(fs: &Flowsheet, opts: &SolveOptions) -> Solution;   // never fails as a whole: failures are per object
```

Order of work inside `solve`: validate specs (degrees of freedom per object, connection sanity) -> apply Set
operations -> build the directed graph -> strongly connected components (Tarjan) -> choose tear streams inside each
cyclic component (user-placed Recycle objects first; otherwise the minimum-count tear set, ties broken by object
order so the choice is deterministic) -> calculate in topological order, iterating each cyclic component to
convergence -> Adjust loops outermost (secant with bounds, then Brent once bracketed).

### 4.9 `fs-api`

```rust
/// The only entry point both targets use. Never panics; always returns a JSON document.
pub fn handle(method: &str, params_json: &str) -> String;

pub fn solve(flowsheet: &contract::Flowsheet) -> contract::SolveResult;
pub fn phase_envelope(req: &contract::PhaseEnvelopeRequest) -> Result<contract::PhaseEnvelope, contract::EngineError>;
// ... one function per contract method (section 6)
```

As built (M3-7, D64): `handle(method, params_json)` returns `{"result": ...}` or `{"error": {code, message}}`;
`ping` and `solve` are answered, `exportDwsim` / `importDwsim` are `unsupported`, the other contract methods
`not_implemented`. `solve` calculates feed material streams by T and P (`flash_pt` then
`fs_flash::stream_props`) and reports every other object as `not_solved` with its reason until `fs-solver` and
`fs-unitops` exist (milestone 6). `contract` holds the serde types of that subset with ordered maps. M3-6 (D71):
a `valve` whose inlet stream is solved is solved too, isenthalpic, by `flash_ph` at `outletPressure` (or inlet
pressure minus `pressureDrop`), and gives its outlet stream (molar flow conserved); valves in a chain resolve in
sequence. This is a stand-in until `fs-unitops`, not the flowsheet solver. D73: a feed stream may be given by
temperature and pressure, pressure or temperature with `vapourFraction` (`flash_p_vf` / `flash_t_vf`, then
`fs_flash::saturation_state`; at 0 or 1 only the bulk phase), or pressure with `massEnthalpy` or `massEntropy`
(`flash_ph` / `flash_ps`), in that order of precedence; a leftover specification is ignored with a warning.

`fs-wasm` exports `handle` through `wasm-bindgen`. `fs-service` maps the HTTP routes of Flowstead's
`shared/openapi.yaml` onto the same functions.

### 4.10 `fs-validation`

Binary `fs-validate`: loads `validation/cases/**/*.json`, runs each through `fs-api` or the crate named in the
case, writes `validation/REPORT.md`, exits non-zero if a blocking check fails. Format in `docs/VALIDATION.md`.
Built in task M1-8 (D41): it calls the crates directly while `fs-api` has no entry points; library modules
`case` (loader and checks of the file format) and `targets` (one function per runnable target, plus the planned
targets and their tasks).

## 5. Data flow of one solve

```
JSON request
  -> api: parse (serde), reject unknown enum values with a typed error, convert wire units (kg/kmol, J/kg) to internal
  -> components: resolve names and hypotheticals -> ComponentSet; build KijTable (database + user overrides)
  -> thermo: build the ThermoModel named by propertyPackage (immutable, shared by all units)
  -> solver: graph, tear streams, calculation order
       for each object in order:
         unitops: check_specs -> solve (calls flash::flash_* through UnitContext)
         flash: stability -> phase split -> properties (thermo::phase_props) -> transport
  -> api: map Solution to SolveResult: per-object status, properties (only calculated ones), phases, messages
JSON response
```

Feed streams are flashed first according to their `StreamSpec`. A stream with more specs than degrees of freedom is
not silently reduced: `check_specs` reports which spec is ignored and why, as a warning message on that object
(product rule: what the user types is intent).

## 6. The JSON contract

The wire format is the one Flowstead already uses: `engine/src/Flowstead.Engine.Contracts` and `shared/openapi.yaml`
in `HazemMancy/Flowstead`. `fs-api::contract` re-declares those types as serde structs (camelCase properties,
snake_case enum values, nulls omitted on write). A property the types do not declare never refuses a flowsheet: it is kept in `other` and named in a message (below, D191).

Rules for the port:

- The serde types are written from the JSON schema and OpenAPI file (`shared/schema/flowsheet.schema.json`,
  `shared/openapi.yaml`) and from recorded fixtures (`shared/fixtures/*.json`), with the C# contract as the specification. All of these are in
  `reference/flowstead/` (D15).
- Methods implemented in order of the milestones: `ping`, `propertyPackages`, `searchCompounds`,
  `compoundCatalogue`, `compoundBasis`, `solve`, `estimateHypotheticals`, `interactionParameters`, `phaseEnvelope`,
  `criticalPoints`, `propertySweep`, `comparePackages`, `binaryDiagram`, `ternary`, then `pvt`, `relief`,
  `depressuring`, and the rest. A method not yet implemented returns `EngineError { code: "not_implemented" }`,
  never an empty success.
- **Nothing of a flowsheet is ignored without a word** (D191; docs/M6-DESIGN.md 4). What each object type takes is one table, `contract/keys.rs`; `contract/unread.rs` turns the rest into messages: the app's own fields (`x`, `y`, `sizingCriteria`, ...) one info for the
  request; a field of a later milestone an info on its object; an unknown one a warning. A null list, map or text is empty. `invalid`: `schemaVersion` other than 1, two objects with one `id`, `blackOils` without their package, `vapourViscosity` other than `"lge"` or different from
  `transport.vapourViscosity`, a hypothetical by `smiles` or `jobackGroups`. `interactionParameters` with `a12`, `a21`, `alpha12`: not used, a warning with the pair and the k_ij used (provisional, the owner decides).
- `saturationFor` (D191): null or absent, every material stream gets `bubblePointTemperature`, `dewPointTemperature` (at its P), `bubblePointPressure`, `dewPointPressure` (at its T), object level; a list of ids, those; empty, none (reason `notRequested`). The primary
  solution of D11, others as info messages. In rigorous mode a wet stream without a stable hydrocarbon dew point gets its water dew point, confirmed by the PT flash, and an info message. A point the stream's own state speaks against, and a free-water point where the PT flash sees
  no phase come or go, is a reason `outOfRange` that gives the number. They cost much more than the stream itself: about 0.16 s for 20 components, 20 s for 80.
- Other stream keys of D191, in `overall` and each phase: `molarEnthalpy` (J/mol), `stdLiquidVolumeFlow` (m3/s, `n sum x_i M_i / rho_i` with `fs_thermo::density::ideal_liquid_density_60f`), and per phase `massHeatCapacityCv`, `heatCapacityRatio`, `kinematicViscosity` (`overall`: `singlePhaseProperty`).
- Hypotheticals (D191, amends D156 Q-G1): the boiling point or the molecular weight is needed; what else is missing is estimated (`fs-api::hypothetical`) and named with value and method in one info message each.
- Message levels (D191): the text of an object with status `error` is `error`, of one `not_solved` a `warning`. A stream without a flow has the reason `notSpecified`. A negative flow is an object error. A typed `massEnthalpy` or `massEntropy` without `enthalpyBasis` is warned.
- `exportDwsim` and `importDwsim` are DWSIM file formats. The new engine does not read or write them; both return
  `EngineError { code: "unsupported" }` (D19).
- `SolveResult.dwsimVersion` is written as an empty string (the field is non-nullable in the app's model). The
  engine's own version goes in `engineVersion`.
- Compound names: the app sends names such as `"Methane"`, `"Carbon dioxide"`, `"N-hexane"`. `components` accepts
  those spellings as aliases, case-insensitively, and echoes the name the request used in every result map.
- Property package names: accepted through an alias table (`"Peng-Robinson (PR)"` -> `EosFamily::PengRobinson`, and
  so on), one table in `fs-api::packages`. A package this engine does not have returns `Invalid` with the reason.
- Steam Tables (IAPWS-IF97) (D125): `"Steam Tables (IAPWS-IF97)"`, `"IAPWS-IF97"`, `"IF97"`, pure water only, solved by
  `fs-api::steam` on `fs_thermo::if97` (Regions 1, 2 and 4). Region 3 or 5 states are object errors naming the region;
  enthalpy and entropy on IF97's own basis (`enthalpyBasis` must be null); molar mass 18.015268 kg/kmol; the liquid
  is `liquid2`; the water and cubic options are ignored with one warning.
- Pipe fittings: the contract's fitting ids (`elbow_90`, ...) are kept; the loss coefficients come from a
  published free source (DATA_SOURCES section 3) and are recorded in `data/` with it. The numeric table in the C# contract mirrors
  DWSIM's and is not copied (D1).
- Reasons for absent values (D20): `ObjectResult` and `PhaseResult` carry an optional `reasons` map,
  property key -> `{ "code": "zVapourOnly", "text": "Z is reported for a vapour phase only" }`, omitted when
  empty. For every property key defined for that object type or phase, the result has either a number in
  `properties` or an entry in `reasons`, never neither. `Prop::NotApplicable` and `Prop::NotCalculated` map to it
  one to one. Reason codes are a closed enum (`ReasonCode`) in `fs-api`; D191 added `notSpecified`, `notRequested`, and for later tasks `noFlow`, `notConverged`.
- `waterHandling` (D105; this engine's, not in the app's contract copy): null or `"rigorous"`, or `"free_water"`
  for every flash of feed streams (PT, PH, PS, P-VF, T-VF) and valve outlets in free-water mode (THERMO-DESIGN 9,
  D114; vapour fraction of the whole stream). The pure-water phase's `composition`
  gives water alone, and `reasons.composition` is `{ "code": "freeWater", "text": "dissolved gas not calculated:
  free-water mode" }`; its properties stay numbers. The D108 warning for non-PT streams is gone (D114).
- Phase keys (D91, D101, amended by D108): an aqueous phase is always `liquid2`, in both modes. That is the
  free-water phase, or the liquid with the most water when its water mole fraction is above 0.5, with any number
  of liquids. `liquid1` is the hydrocarbon-rich liquid, absent when there is none. With two or three liquids and
  none above 0.5, `liquid2` is the densest. `liquid3` is the third liquid, the denser of the two non-aqueous ones.
- `waterDew` and `waterContentBasis` (D113; this engine's, not in the app's contract copy, whose water dew line is
  in `phaseEnvelope` only). `waterDew`: null or false, off; true, every solved material stream (feeds and valve
  outlets) gets a `waterDew` block (THERMO-DESIGN 9 "Water dew point"), with the flowsheet's `waterHandling`:
  - `dewPoint` (dew T at the stream's P) and `dewPressure` (dew P at its T): `{ basis, temperature, pressure,
    notes }`, K and Pa; `basis` is `"liquid"` (B1) or `"ice"` (B2).
  - `content`: the saturated water content of the stream's dry gas at its T and P, `{ basis, moleFraction,
    contentBasis, mgPerSm3, mgReference, lbPerMmscf, lbReference, mgPerNm3, nmReference, notes }`, in the
    engine's units (mg/Sm3, lb/MMscf, owner's ruling D113; mg/Nm3, D121); each reference is `{ name, temperature,
    pressure }` (ISO 13443 15 C, 101.325 kPa; 60 F, 14.696 psia; normal conditions 0 C, 101.325 kPa, DIN 1343).
  - `frostPoint`, `frostPressure`, `iceContent`: the same against ice, only below 0 C; where the engine found no
    frost point, the liquid member's notes say why.
  - `notes` are the engine's (the B1 / B2 notes, the EOS-basis note, the free-water note, the sour warning, the
    content basis). Free-water mode inherits its refusals and warnings.
  - A liquid member with no number has an entry in the block's `reasons`: `noWater` (the stream has no water, or
    water is not a compound of the flowsheet) or `waterDewFailed` (refused or no root; the engine's text, and a
    warning on the stream).
  - `waterContentBasis`: null or `"wet_gas"` (the default, decided by the HYSYS R15 readout, D119: HYSYS's water
    content is per standard volume of the wet gas); `"dry_gas"`; anything else makes the solve `invalid`.
    There is no "provisional" member (D120). If a default is ever provisional again, say so in the `notes`, as with
    `reasons` (D20).
- `transport` (D141 Q1, D142): optional object on the flowsheet selecting the transport methods; each field null or
  absent means the default, an unknown value makes the solve `invalid`: `vapourViscosity` `"chung"` (default) |
  `"leeGonzalezEakin"`; `liquidViscosity` `"pedersenCs"` (default) | `"lbc"` |
  `"pedersenCsTwu1985"` (petroleum phases cut by cut, D166) | `"pedersenCsPedersen2024"` | `"pedersenCsLindeloff2004"` (Pedersen with that form of the
  heavy-oil correlation, D162); `"pedersenCs"` takes the cut-by-cut method for petroleum phases from API 20 up; `thermalConductivity` `"chung"`;
  `surfaceTension` `"macleodSugden"` (Weinaug-Katz mixing included). Water is by the IAPWS releases always.
- `hypotheticals[].viscosityCorrection` (D176): list of `{ temperature, value }`, K rising; absent or null: none. The `assay` result gives it when the request has
  `kinematicViscosities`; a caller sends it back with the hypothetical, or the measured viscosities are lost. One that makes a viscosity rise with T makes the solve `invalid`.
- Transport keys per phase, SI: `viscosity` (Pa s), `thermalConductivity` (W/(m K)), `surfaceTension` (N/m, a liquid
  phase against the vapour; the vapour has a reason, not a value). `overall` carries all three as reason
  `singlePhaseProperty` (D141 Q13). A method not built yet is a reason `notImplemented` with a text naming the method
  and the task (D142). Two reason codes added by D145 (amending D142 Q-C): `notApplicable` (the property does not
  apply to the phase as it stands, e.g. a liquid's `surfaceTension` when the stream has no vapour phase) and
  `outOfRange` (a method or IAPWS release refuses the state, the text naming the bound, D141 Q10); a compound
  without a datum the method needs is `missingData` (e.g. no parachor).
- Surface tension and water (D145): `surfaceTension` of each non-aqueous phase by Macleod-Sugden with Weinaug-Katz
  mixing against the lighter coexisting non-aqueous phase (the vapour if present), from the reported phase densities.
  With no vapour, the denser of two non-aqueous phases has the value and the lighter a `notApplicable` reason; with
  three or more and no vapour, only the densest against the lightest (the others `notApplicable`, named); phase
  labels unchanged (D133). The aqueous phase (free water, or a liquid above 0.5 water) takes pure water's IAPWS
  R12-08 viscosity with the IF97 liquid density at T and P (dissolved components neglected; with alcohols, glycols or amines the viscosity of the solution, D179). Its surface tension is pure water's R1-76(2014) with
  nothing beside it, and against the vapour, or without one the lightest other phase, by D178; the message names that phase; the Steam Tables phases take R12-08 viscosity with their IF97 density and, for the liquid, R1-76(2014).
- Null options (D16): a null `volumeShift`, `liquidDensity`, `enthalpyBasis` or `waterHandling` means this engine's
  default: no volume shift, COSTALD, formation basis, the rigorous flash. The methods in force are listed in an info message of every solve.
- Other simulators' files (D19): no vendor object model below `api`. Converters (HYSYS, PRO/II, UniSim, DWSIM) will
  live in a separate crate `fs-interop` that depends on `fs-api` only; not started.

## 7. Error model

### 7.1 Typed errors

Each crate has one error enum with a hand-written `Display` (no `thiserror`); higher crates wrap lower ones.

```rust
pub enum ThermoError {
    InvalidInput { what: &'static str, value: f64 },        // T <= 0, P <= 0, x not finite, sum(x) far from 1
    NoRoot { t: f64, p: f64 },                              // no real root with Z > B (cannot happen for valid input; guarded)
    MissingData { compound: String, property: &'static str },
    OutOfRange { model: &'static str, what: &'static str, value: f64, min: f64, max: f64 },
}
pub enum FlashError {
    Thermo(ThermoError),
    NotConverged { stage: &'static str, iterations: u32, residual: f64 },
    SpecNotReachable { spec: &'static str, value: f64, reason: String },   // e.g. H below the lowest attainable
    Unsupported { what: &'static str },
}
pub enum UnitError { Flash(FlashError), Spec(SpecError), Infeasible { reason: String } }
```

At the API boundary every error maps to `(code, message)`: `code` is a stable snake_case string for the app,
`message` is one plain sentence a process engineer can act on, with the numbers that matter (temperature, pressure,
which stream). A failed object gets `status: error` and that message; objects downstream get `not_solved`.

### 7.2 Values that do not apply

```rust
pub enum Prop<T> {
    Value(T),
    NotApplicable { code: ReasonCode },                  // e.g. ZVapourOnly: compressibility factor of a liquid
    NotCalculated { code: ReasonCode, detail: String },  // method out of range, missing data
}
```

`api` writes `Value` into `properties` and the other two into `reasons` (section 6, D20). Nothing is ever
defaulted to zero.

### 7.3 Panics

Library crates are written so they cannot panic on any input: no `unwrap`, slices indexed only by loop bounds the
function itself established, divisions guarded where the denominator can be zero. Property tests feed random and
adversarial inputs (zero and negative values, NaN, empty compositions, one component, 60 components) and assert a
typed result. As a last line of defence `fs-api::handle` wraps the dispatch in `std::panic::catch_unwind` on native
and returns `EngineError { code: "internal" }`. On wasm a panic traps the instance; the JS wrapper catches the
trap, discards the instance, creates a new one and returns the same `internal` error. A panic is always a bug with a
test added.

## 8. Determinism

Same request, same bits, on every supported platform (x86-64 and aarch64 Linux, macOS, Windows; wasm32).

1. Transcendental functions (`exp`, `ln`, `pow`, `cbrt`, trigonometric, hyperbolic) go through
   `fs-numerics::math`, which calls the pure-Rust `libm` crate on every target. The standard-library methods
   (`f64::exp`, `ln`, `powf`, `powi`, `cbrt`, `sin`, ...) call the platform C library on native builds and can
   differ in the last bit between platforms; they are banned by `clippy.toml` `disallowed-methods`.
   `sqrt`, `abs`, `min`, `max`, `floor`, `ceil` and the four arithmetic operations are IEEE-exact and allowed.
2. No `mul_add` (no hardware FMA on wasm; software FMA is slow). Rust never contracts `a * b + c` on its own.
3. No fast-math flags, no `-C target-cpu=native`, no SIMD intrinsics in numeric code.
4. Integer powers are written as explicit multiplications, in one fixed order.
5. No iteration over `HashMap` or `HashSet` in any code that produces numbers or output order. Use `Vec`, arrays
   or `BTreeMap`.
6. No threads inside a thermodynamic calculation. Parallelism is allowed only across independent work items
   (for example independent streams, envelope branches), with results stored by index. No parallel reductions.
7. No time, randomness or address-dependent values in calculations. Iteration limits are counts, not time.
   A request deadline is checked only between unit operations and produces a `Timeout` status, never a
   different number.
8. Sums that appear in convergence tests use a fixed left-to-right order; `fs-numerics::sum` where cancellation
   matters.
9. Toolchain pinned in `rust-toolchain.toml`; `Cargo.lock` committed; `libm` version pinned exactly.

Check: the `determinism` test runs every validation case, takes `f64::to_bits` of every output number, hashes them
(FNV-1a, 64-bit, in case order) and compares against `validation/determinism.hash`. CI runs it on Linux x86-64,
Linux aarch64, macOS, Windows and wasm32 (under `wasmtime` or Node). All five must print the same hash. The same
test runs each case twice and from two threads.

As built (M3-8, D87): `fs_validation::determinism` hashes, in case order, each case's label and target, then each
output's key and `f64::to_bits` in key order (a refused target hashes its message). `cargo run -p fs-validation --
--write-hash` writes `validation/determinism.hash`; `crates/validation/tests/determinism.rs` compares with it, runs
twice and on a second thread (native). CI: the `test` job on the four native platforms, the `wasm-test` job on
wasm32-wasip1 under Node's WASI; each prints its hash. Any change of an output number changes the hash: the commit
that changes it rewrites the file.

## 9. Targets

| | native | wasm32-unknown-unknown |
|---|---|---|
| Crates | all | all except `service` |
| Entry | `fs-service` HTTP (routes of `shared/openapi.yaml`) | `fs-wasm::handle(method, json) -> json` |
| Threads | request-level parallelism in the service | none (single instance per worker) |
| Panic strategy | unwind, caught at the boundary | abort; wrapper recreates the instance |
| Compound data | compiled in | compiled in (no file or network access) |
| Size / speed goal | 50-stream gas plant well under 1 s | same request under about 2 s in a current browser |

The engine reads no files and opens no sockets at run time; everything it needs is compiled in or in the request.

## 10. Testing and CI

- Unit tests beside the code; every equation in THERMO-DESIGN has a test named after its section number.
- Random tests by a seeded generator of our own (no `proptest`; as V019), so failures are reproducible: thermodynamic identities (section 12
  of THERMO-DESIGN), analytical against finite-difference derivatives, mass and energy balances of every unit,
  no-panic on arbitrary input.
- Validation suite (`fs-validate`) in CI; a blocking check that fails breaks the build.
- `cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`.
- `cargo test --workspace` native; `cargo test --target wasm32-unknown-unknown` for `numerics`, `thermo`, `flash`
  (through `wasm-bindgen-test` or `wasmtime`); determinism hash on all platforms.
- Criterion benchmarks tracked, not gating, until milestone 7 sets the limits.

## 11. Performance design (decided now so it is not retrofitted)

- `CubicEos` precomputes per-component `a_c`, `b`, `m` and the `(1 - k_ij)` matrix once per flowsheet.
- Per temperature: `a_i(T)` and `sqrt(a_i)` computed once and reused by every phase evaluation at that T
  (a small `TempCache` owned by the caller, passed by reference; no interior mutability).
- Flash work arrays live in a `FlashWorkspace` allocated once per stream calculation and reused across iterations.
- Derivatives are computed only when a second-order step is taken (`eval` vs `eval_with_derivs`).
- A stream's converged K-values and phase state are kept by the solver and offered as the initial guess the next
  time that stream is flashed (recycle iterations, Adjust loops). The stability test still decides the number of
  phases; a warm start may only shorten the path, never change the answer. A test asserts identical results with
  and without warm start to the convergence tolerance, and the determinism hash is computed with warm starts in
  their production configuration.

## 12. Owner's answers (2026-11-13) and what is still open

| Question | Answer | Recorded |
|---|---|---|
| Q1 contract licence | Owner is sole author; reuse permitted; files copied to `reference/flowstead/` | DECISIONS D15 |
| Q2 null options | Null means this engine's defaults; HYSYS is the benchmark; number changes go in release notes | D16 |
| Q3 entropy reference | Not a 1 bar / 1 atm question: HYSYS's entropy is not third-law. Datum to be derived from data | D23, HYSYS_REQUESTS batch 1 |
| Q4 DWSIM import / export | Dropped; converters later as a separate module outside the core | D19 |
| Q5 reasons for absent values | Approved: optional `reasons` map | D20 |
| Q6 paid data sources | None, ever; free routes; owner-supplied HYSYS reference values | D21 |

Still open, for the owner:

- **Q7. Entropy datum default:** answered 2026-11-13, option (a) (D31). The question as it was asked:
  (D23, D28). HYSYS's datum is now known exactly (VALIDATION 8.5) and is one number
  per compound that only HYSYS's own polynomial defines. Options: (a) default `HysysCompatible`, the numbers
  shipped as a third owner-approved exception ("HYSYS V15 readout"), one low-pressure entropy value per compound
  to be read in batch 2; `ThirdLaw` selectable. (b) default `ThirdLaw`; HYSYS's datum only in tests; absolute
  entropies then differ from HYSYS by a constant per compound (methane -2.6, propane -108 J/(mol K)).
  Recommendation: (a), because the brief says absolute values match HYSYS, and nothing physical depends on it.
- **Q10. Critical constants:** answered 2026-11-13, option (a) (D31). The question as it was asked: HYSYS's Tc, Pc and acentric factors are an older
  set (VALIDATION 8.5 item 8). With current reference-equation constants and the same k_ij, V024 gives a vapour
  fraction of 0.94599 against HYSYS's 0.9458 and liquid compositions up to 0.0005 away: outside the 4-figure
  tolerance, far inside any engineering significance. Options: (a) current literature constants shipped (as
  DATA_SOURCES plans), V024 run 2 with an agreed tolerance (proposed 0.0005 on phase fraction, 0.001 on
  composition, 0.5 % on density), run 1 with HYSYS inputs stays exact; (b) HYSYS's constants as a further
  exception, for 4-figure parity out of the box. Recommendation: (a).
- **Q12. The 18 compounds without open critical constants** (DECISIONS D36; option (a) tried 2026-11-14 and
  does not work: Wikidata has no critical-constant properties, D51): n-C13, n-C14, n-C16, n-C20,
  1,3-butadiene, acetylene, methylcyclopentane, methylcyclohexane, MEG, DEG, TEG, MEA, DEA, MDEA, methyl and ethyl
  mercaptan, CS2, sulfolane. Options: (a) Wikidata (CC0) for molar mass, formula, Tc, Pc, Tb, and the acentric
  factor estimated by the Lee-Kesler vapour-pressure correlation (Lee and Kesler, AIChE J. 21 (1975) 510) from Tb,
  Tc and Pc, marked as estimated; needs `query.wikidata.org` allowed in the environment. (b) Open-access (CC-BY)
  papers per compound, slower. (c) Leave them out until a source is found. Recommendation: (a), with each
  estimated acentric factor checked against the owner's HYSYS value where one exists.
- **Q11. Water above Tr = 0.85:** answered 2026-11-13, general formula (D31). The question as it was asked: HYSYS uses m = 0.87865 where the general formula gives 0.87324 (+0.3 %
  in saturation pressure). Ship the general formula (recommended; no unexplained constant), or 0.87865 as an
  owner-approved exception.
- **Q8. Heats of formation:** answered 2026-11-13: HYSYS V15 readout as an owner-approved exception; the textbook
  is not cited until checked against a copy (D27).
- **Q9. Ideal liquid density of compounds that are not liquid at 15 C:** answered 2026-11-13 (D26): COSTALD for the
  five subcritical ones, HYSYS's values as an owner-approved exception for the eight supercritical ones. The
  question as it was asked: (methane, ethane, ethylene, acetylene,
  nitrogen, oxygen, argon, hydrogen, helium, carbon monoxide, CO2, H2S, nitrous oxide). They are conventions, and
  HYSYS's values are test references only. Options: (a) the engine computes them by a stated rule, e.g. COSTALD or
  Rackett extrapolated to 15.556 C, and the difference from HYSYS is reported; (b) a published table of such
  conventions, if one with an acceptable licence is found; (c) "not calculated" with a reason. Until decided: (c).
