//! Entry points a case can name (`target`). Each runs the engine on the case's input and returns its results by
//! path. Targets whose code does not exist yet are listed with the task that brings them; their checks are
//! reported as "not run", never as passed.

use fs_components::{ComponentSet, CpIdealGas, Database};
use fs_numerics::math;
use fs_thermo::ideal::{self, Basis, EnthalpyBasis, ReferenceSet, T_REF};
use fs_units::{Quantity, from_si, to_si};
use serde::Deserialize;
use serde_json::Value;
use std::collections::BTreeMap;

/// Results of one target run, by check path.
pub type Outputs = BTreeMap<String, f64>;

/// What happened when a case's target was asked to run.
#[derive(Debug, Clone, PartialEq)]
pub enum Run {
    Ran(Outputs),
    /// A target of milestone 6, with the statuses of its objects.
    Answered(crate::m6::Answer),
    /// The target belongs to a later task.
    NotYet {
        task: &'static str,
    },
    /// The target ran and refused the input; every check of the case fails with this message.
    Failed(String),
}

type Runner = fn(&Value) -> Result<Outputs, String>;

const RUNNABLE: &[(&str, Runner)] = &[
    ("api.solve", crate::api_solve::solve),
    ("api.round_trip", crate::api_solve::round_trip),
    ("api.request_fields", crate::api_solve::request_fields),
    ("api.hypothetical_estimates", crate::api_solve::hypothetical_estimates),
    ("api.stream_keys", crate::api_solve::stream_keys),
    ("units.conversions", units_conversions),
    ("characterisation.fluid", crate::characterisation::characterise),
    (
        "characterisation.blend_identities",
        crate::characterisation::blend_identities,
    ),
    ("components.cp_ig", components_cp_ig),
    ("components.cp_integrals", components_cp_integrals),
    ("components.vapour_pressure", components_vapour_pressure),
    ("thermo.if97", thermo_if97),
    ("thermo.ideal_reference_identity", thermo_ideal_reference_identity),
    ("thermo.cubic", thermo_cubic),
    ("thermo.phase_props", thermo_phase_props),
    ("thermo.derivatives", thermo_derivatives),
    ("thermo.limits", thermo_limits),
    ("thermo.liquid_density", thermo_liquid_density),
    ("thermo.hysys_ideal_gas", thermo_hysys_ideal_gas),
    ("thermo.hysys_pure_grid", thermo_hysys_pure_grid),
    ("thermo.compressed_liquid", thermo_compressed_liquid),
    ("flash.stability", flash_stability),
    ("flash.pt", flash_pt),
    ("flash.stream", flash_stream),
    ("flash.p_vf", flash_p_vf),
    ("flash.t_vf", flash_t_vf),
    ("flash.ph", flash_ph),
    ("flash.envelope", flash_envelope),
    ("flash.ps", flash_ps),
    ("flash.pure_saturation", flash_pure_saturation),
    ("flash.water_content", flash_water_content),
    ("flash.water_dew_round_trip", crate::water_dew::round_trip),
    ("flash.water_dew_t", crate::water_dew::dew_t),
    ("flash.water_content_sat", crate::water_dew::content),
    ("flash.water_content_units", crate::water_dew::content_units),
    ("flash.water_content_nm3", crate::water_dew::content_nm3),
    ("flash.hydrate_p", crate::hydrate::formation_p),
    ("flash.hydrate_t", crate::hydrate::formation_t),
    ("flash.hydrate_branch", crate::hydrate::branch),
    ("flash.hydrate_t_data", crate::hydrate::formation_t_data),
    ("flash.hydrate_t_methanol", crate::hydrate::formation_t_methanol),
    ("flash.glycols", crate::glycols::glycols),
    ("transport.dense_fluid", crate::dense_fluid::dense_fluid),
    ("transport.solution_viscosity", crate::solution_viscosity::solution),
    ("transport.liquid_viscosity", crate::transport_liquid::liquid_viscosity),
    ("transport.heavy_oil_viscosity", crate::heavy_oil::viscosity_of_oil),
    ("transport.petroleum_viscosity", crate::heavy_oil::petroleum_viscosity),
    ("transport.heavy_oil_stabilised", crate::heavy_oil::stabilised_oils),
    (
        "assay.measured_viscosity",
        crate::measured_viscosity::measured_viscosity,
    ),
    ("transport.lbc_residual", crate::transport_liquid::lbc_residual),
    (
        "transport.methane_reference",
        crate::transport_liquid::methane_reference,
    ),
    ("transport.water", crate::transport::water),
    (
        "transport.surface_tension_binary",
        crate::transport::surface_tension_binary,
    ),
    ("transport.water_tension", crate::transport::water_tension),
    ("transport.surface_tension_pure", crate::transport::surface_tension_pure),
    ("transport.gas_viscosity_pure", crate::gas_viscosity::pure),
    ("transport.gas_viscosity_data", crate::gas_viscosity::data),
    ("transport.gas_viscosity_identities", crate::gas_viscosity::identities),
    (
        "transport.gas_viscosity_mixture_refusal",
        crate::gas_viscosity::mixture_refusal,
    ),
    ("transport.conductivity_pure", crate::conductivity::pure),
    ("transport.conductivity_identities", crate::conductivity::identities),
    (
        "transport.conductivity_methane_reference",
        crate::conductivity::methane_reference,
    ),
    (
        "transport.conductivity_cs_identities",
        crate::conductivity::cs_identities,
    ),
    ("transport.conductivity_jump", crate::conductivity::jump),
    ("transport.water_conductivity", crate::conductivity::water),
    ("transport.conductivity_mixture", crate::conductivity::mixture),
    (
        "transport.conductivity_mixture_printed",
        crate::conductivity::mixture_printed,
    ),
    ("transport.conductivity_rice_teja", crate::conductivity::rice_teja),
    ("transport.vapour_liquid_jump", crate::gas_viscosity::vapour_liquid_jump),
    (
        "transport.surface_tension_flash",
        crate::transport::surface_tension_flash,
    ),
    ("assay.interconvert", crate::assay::interconvert),
    ("assay.riazi_curve", crate::assay::riazi_curve),
    ("assay.riazi_regression", crate::assay::riazi_regression),
    ("assay.working_curve_identity", crate::assay::working_curve_identity),
    ("assay.end_extrapolation", crate::assay::end_extrapolation),
    ("assay.end_leave_one_out", crate::assay::end_leave_one_out),
    ("assay.d86_method_comparison", crate::assay::d86_method_comparison),
    ("assay.cutting_identity", crate::assay_cut::cutting_identity),
    ("assay.crude_table_4_3", crate::assay_cut::crude_table_4_3),
    ("assay.stream_round_trip", crate::assay_stream::stream_round_trip),
    (
        "assay.stream_inverse_identity",
        crate::assay_stream::stream_inverse_identity,
    ),
    ("assay.stream_published", crate::assay_stream::stream_published),
    ("assay.stream_plateaus", crate::assay_stream::stream_plateaus),
    ("assay.stream_gap", crate::assay_stream::stream_gap),
    ("density.pseudo", crate::pseudo_density::pseudo_density),
    ("fluids.identities", crate::fluids_in_use::identities),
    ("density.mixture", crate::mixture_density::measured),
    ("density.hysys", density_hysys),
    ("fluids.critical_step", crate::fluids_in_use::critical_step),
    ("fluids.lumping", crate::fluids_in_use::lumping),
    ("fluids.transport", crate::fluids_in_use::transport),
    ("fluids.blend", crate::fluids_in_use::blend),
    ("pna.table_iii", crate::pna86::table_iii),
    ("pna.example_3_16", crate::pna86::example_3_16),
    ("pna.rd80", crate::pna86::rd80),
];

/// Targets named in docs/VALIDATION.md that arrive with later tasks (docs/STATUS.md).
/// Targets of later tasks.
const PLANNED: &[(&str, &str)] = &[("solver.recycle", "M6-7")];

pub fn is_known(target: &str) -> bool {
    RUNNABLE.iter().any(|(t, _)| *t == target)
        || crate::m6::find(target).is_some()
        || PLANNED.iter().any(|(t, _)| *t == target)
}

pub fn run(target: &str, input: &Value) -> Run {
    if let Some((_, f)) = RUNNABLE.iter().find(|(t, _)| *t == target) {
        return match f(input) {
            Ok(o) => Run::Ran(o),
            Err(e) => Run::Failed(e),
        };
    }
    if let Some((_, f)) = crate::m6::find(target) {
        return match f(input) {
            Ok(a) => Run::Answered(a),
            Err(e) => Run::Failed(e),
        };
    }
    match PLANNED.iter().find(|(t, _)| *t == target) {
        Some((_, task)) => Run::NotYet { task },
        None => Run::Failed(format!("unknown target '{target}'")),
    }
}

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

fn compound(name: &str) -> Result<&'static fs_components::Compound, String> {
    Database::builtin()
        .find(name)
        .ok_or_else(|| format!("compound '{name}' is not in the database"))
}

/// Path label for a temperature or pressure point: shortest round-trip form of the number.
fn at(prop: &str, x: f64, unit: &str) -> String {
    format!("{prop}({x} {unit})")
}

// ---- units.conversions (V001) ----------------------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Conversion {
    quantity: String,
    unit: String,
    value: f64,
    si: f64,
    patm_pa: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConversionsInput {
    conversions: Vec<Conversion>,
}

/// `si[i]` = to_si(value), `back[i]` = from_si(si) for each conversion.
fn units_conversions(input: &Value) -> Result<Outputs, String> {
    let inp: ConversionsInput = parse(input)?;
    let mut out = Outputs::new();
    for (i, c) in inp.conversions.iter().enumerate() {
        let q = Quantity::from_name(&c.quantity).ok_or_else(|| format!("unknown quantity '{}'", c.quantity))?;
        let p_atm = c.patm_pa.unwrap_or(101_325.0);
        let si = to_si(q, &c.unit, c.value, p_atm).map_err(|e| format!("{} {}: {e}", c.quantity, c.unit))?;
        let back = from_si(q, &c.unit, c.si, p_atm).map_err(|e| format!("{} {}: {e}", c.quantity, c.unit))?;
        out.insert(format!("si[{i}]"), si);
        out.insert(format!("back[{i}]"), back);
    }
    Ok(out)
}

// ---- components.cp_ig (V002 to V004) ---------------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CpInput {
    component: String,
    t: Vec<f64>,
}

/// `cp(<T> K)` in J/(mol K) from the database's correlation.
fn components_cp_ig(input: &Value) -> Result<Outputs, String> {
    let inp: CpInput = parse(input)?;
    let c = compound(&inp.component)?;
    let cp = c.cp_ig.ok_or_else(|| format!("{} has no ideal-gas Cp", c.name))?.value;
    Ok(inp.t.iter().map(|&t| (at("cp", t, "K"), cp.cp(t))).collect())
}

// ---- components.cp_integrals (V005) ----------------------------------------------------------------------------

/// 64-point Gauss-Legendre nodes and weights on [-1, 1] (Newton on the Legendre recurrence).
fn gauss_legendre_64() -> Vec<(f64, f64)> {
    let n = 64u32;
    let mut out = Vec::new();
    for i in 1..=n {
        let mut x = math::cos(core::f64::consts::PI * (f64::from(i) - 0.25) / (f64::from(n) + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let k = f64::from(k);
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = f64::from(n) * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

/// Integral of f from a to b (either order), split at the interior points.
fn quad(f: &dyn Fn(f64) -> f64, a: f64, b: f64, splits: &[f64], gl: &[(f64, f64)]) -> f64 {
    let (lo, hi, sign) = if a <= b { (a, b, 1.0) } else { (b, a, -1.0) };
    let mut pts = vec![lo];
    pts.extend(splits.iter().copied().filter(|&s| s > lo && s < hi));
    pts.push(hi);
    let mut total = 0.0;
    for w in pts.windows(2) {
        let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
        let mut s = 0.0;
        for &(x, wt) in gl {
            s += wt * f(m + h * x);
        }
        total += s * h;
    }
    sign * total
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct IntegralsInput {
    steps: u32,
    from: f64,
}

/// For every database compound with a Cp: the worst |analytic - quadrature| / quadrature of |integrand| of
/// h_integral and s_integral from `from` to T, T over the correlation's range in `steps` steps.
fn components_cp_integrals(input: &Value) -> Result<Outputs, String> {
    let inp: IntegralsInput = parse(input)?;
    if inp.steps == 0 {
        return Err("steps must be positive".into());
    }
    let gl = gauss_legendre_64();
    let (mut wh, mut ws, mut n) = (0.0_f64, 0.0_f64, 0.0);
    for c in Database::builtin().compounds() {
        let Some(cp) = c.cp_ig.map(|s| s.value) else { continue };
        let splits: Vec<f64> = match cp {
            CpIdealGas::Nasa9 { ranges, .. } => ranges.iter().map(|r| r.t_max).collect(),
            _ => Vec::new(),
        };
        let (lo, hi) = cp.range();
        // The point T = from is an empty interval and is skipped.
        for k in 0..=inp.steps {
            let t = lo + (hi - lo) * f64::from(k) / f64::from(inp.steps);
            if (t - inp.from).abs() < 1e-9 {
                continue;
            }
            let qh = quad(&|x| cp.cp(x), inp.from, t, &splits, &gl);
            let qs = quad(&|x| cp.cp(x) / x, inp.from, t, &splits, &gl);
            let sh = quad(&|x| cp.cp(x).abs(), inp.from, t, &splits, &gl).abs();
            let ss = quad(&|x| (cp.cp(x) / x).abs(), inp.from, t, &splits, &gl).abs();
            wh = wh.max((cp.h_integral(inp.from, t) - qh).abs() / sh);
            ws = ws.max((cp.s_integral(inp.from, t) - qs).abs() / ss);
        }
        n += 1.0;
    }
    Ok(Outputs::from([
        ("h_integral worst".to_string(), wh),
        ("s_integral worst".to_string(), ws),
        ("compounds".to_string(), n),
    ]))
}

// ---- components.vapour_pressure (V007) -------------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct VpInput {
    component: String,
    #[serde(default)]
    t: Vec<f64>,
    #[serde(default)]
    p: Vec<f64>,
}

/// `psat(<T> K)` in Pa and `tsat(<p> Pa)` in K from the compound's vapour-pressure equation.
fn components_vapour_pressure(input: &Value) -> Result<Outputs, String> {
    let inp: VpInput = parse(input)?;
    let c = compound(&inp.component)?;
    let vp = c
        .vapour_pressure
        .ok_or_else(|| format!("{} has no vapour-pressure equation", c.name))?
        .value;
    let mut out: Outputs = inp.t.iter().map(|&t| (at("psat", t, "K"), vp.psat(t))).collect();
    out.extend(inp.p.iter().map(|&p| (at("tsat", p, "Pa"), vp.tsat(p))));
    Ok(out)
}

// ---- thermo.if97 (V050) ----------------------------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct If97Input {
    /// (T K, p Pa) for Eq. (7), Eq. (15) and Eq. (18).
    #[serde(default)]
    region1: Vec<[f64; 2]>,
    #[serde(default)]
    region2: Vec<[f64; 2]>,
    #[serde(default)]
    metastable: Vec<[f64; 2]>,
    /// (p Pa, h J/kg) or (p Pa, s J/(kg K)) for the backward equations of Regions 1 and 2.
    #[serde(default)]
    t_ph1: Vec<[f64; 2]>,
    #[serde(default)]
    t_ps1: Vec<[f64; 2]>,
    #[serde(default)]
    t_ph2: Vec<[f64; 2]>,
    #[serde(default)]
    t_ps2: Vec<[f64; 2]>,
    /// The B23 and B2bc lines: T K, p Pa, h J/kg, p Pa.
    #[serde(default)]
    b23_p: Vec<f64>,
    #[serde(default)]
    b23_t: Vec<f64>,
    #[serde(default)]
    b2bc_p: Vec<f64>,
    #[serde(default)]
    b2bc_h: Vec<f64>,
}

type BasicEq = fn(f64, f64) -> fs_thermo::if97::Props;
type Backward<'a> = (&'static str, &'a [[f64; 2]], fn(f64, f64) -> f64);
type Line<'a> = (&'static str, &'a [f64], fn(f64) -> f64);

/// IAPWS-IF97 (D125): `<eq>[i].<v|h|u|s|cp|w>` for the basic equations (SI), `<backward>[i]` in K, and the boundary
/// lines `<line>[i]`.
fn thermo_if97(input: &Value) -> Result<Outputs, String> {
    use fs_thermo::if97;
    let inp: If97Input = parse(input)?;
    let mut out = Outputs::new();
    let basic: [(&str, &[[f64; 2]], BasicEq); 3] = [
        ("region1", &inp.region1, if97::region1),
        ("region2", &inp.region2, if97::region2),
        ("metastable", &inp.metastable, if97::region2_metastable),
    ];
    for (name, points, eq) in basic {
        for (i, &[t, p]) in points.iter().enumerate() {
            let r = eq(t, p);
            for (k, v) in [("v", r.v), ("h", r.h), ("u", r.u), ("s", r.s), ("cp", r.cp), ("w", r.w)] {
                out.insert(format!("{name}[{i}].{k}"), v);
            }
        }
    }
    let backward: [Backward; 4] = [
        ("t_ph1", &inp.t_ph1, if97::region1_t_ph),
        ("t_ps1", &inp.t_ps1, if97::region1_t_ps),
        ("t_ph2", &inp.t_ph2, if97::region2_t_ph),
        ("t_ps2", &inp.t_ps2, if97::region2_t_ps),
    ];
    for (name, points, eq) in backward {
        for (i, &[p, x]) in points.iter().enumerate() {
            out.insert(format!("{name}[{i}]"), eq(p, x));
        }
    }
    let lines: [Line; 4] = [
        ("b23_p", &inp.b23_p, if97::b23_p),
        ("b23_t", &inp.b23_t, if97::b23_t),
        ("b2bc_p", &inp.b2bc_p, if97::b2bc_p),
        ("b2bc_h", &inp.b2bc_h, if97::b2bc_h),
    ];
    for (name, xs, f) in lines {
        for (i, &x) in xs.iter().enumerate() {
            out.insert(format!("{name}[{i}]"), f(x));
        }
    }
    Ok(out)
}

// ---- thermo.ideal_reference_identity (V006 a) ------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct IdentityInput {}

/// For every compound with a Cp, at 298.15 K and each basis's datum pressure: the worst relative deviation of h
/// and s from the database value (formation bases), and the worst absolute value (zero basis).
fn thermo_ideal_reference_identity(input: &Value) -> Result<Outputs, String> {
    let _: IdentityInput = parse(input)?;
    let rel = |a: f64, b: f64| if b == 0.0 { a.abs() } else { ((a - b) / b).abs() };
    let lit = Basis {
        enthalpy: EnthalpyBasis::Formation,
        reference: ReferenceSet::Literature,
    };
    let zero = Basis {
        enthalpy: EnthalpyBasis::IdealGas298,
        reference: ReferenceSet::Literature,
    };
    let hys = Basis::default();
    let mut w = [0.0_f64; 6];
    let mut n = 0.0;
    let e = |r: Result<ideal::Noted, fs_thermo::ThermoError>| r.map(|v| v.value).map_err(|e| e.to_string());
    for c in Database::builtin().compounds() {
        if c.cp_ig.is_none() {
            continue;
        }
        let set = ComponentSet::from_names(Database::builtin(), &[&c.name]).map_err(|e| e.to_string())?;
        if let (Some(hl), Some(sl)) = (c.hf_ig_298, c.s_ig_298) {
            w[0] = w[0].max(rel(e(ideal::h(&set, T_REF, &[1.0], lit))?, hl.value));
            w[1] = w[1].max(rel(e(ideal::s(&set, T_REF, 1.0e5, &[1.0], lit))?, sl.value));
            n += 1.0;
        }
        if let Some(hh) = c.hf_ig_298_hysys {
            w[2] = w[2].max(rel(e(ideal::h(&set, T_REF, &[1.0], hys))?, hh.value));
        }
        if let Some(sh) = c.s_ig_datum_hysys {
            w[3] = w[3].max(rel(e(ideal::s(&set, T_REF, 1.0e3, &[1.0], hys))?, sh.value));
        }
        w[4] = w[4].max(e(ideal::h(&set, T_REF, &[1.0], zero))?.abs());
        w[5] = w[5].max(e(ideal::s(&set, T_REF, 101_325.0, &[1.0], zero))?.abs());
    }
    let names = [
        "h literature worst rel",
        "s literature worst rel",
        "h hysys worst rel",
        "s hysys worst rel",
        "h zero-basis worst abs",
        "s zero-basis worst abs",
    ];
    let mut out: Outputs = names.iter().zip(w).map(|(k, v)| ((*k).to_string(), v)).collect();
    out.insert("compounds with literature values".into(), n);
    Ok(out)
}

// ---- thermo.cubic and thermo.phase_props (V006 b, V008 to V018) ------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CubicModel {
    eos: String,
    /// [i, j, k0] or [i, j, k0, k1, k2].
    #[serde(default)]
    kij: Vec<Vec<f64>>,
    /// "PR1980" (default for PR), "PR1980_HYSYS", "PR1980_PAPER" or "Soave".
    #[serde(default)]
    water_alpha: Option<String>,
    /// Quantum-gas effective critical constants for hydrogen and helium (D75); default true, as in the engine.
    #[serde(default)]
    quantum_gases: Option<bool>,
}

/// A component by database name; tc, pc, omega, molarMass (kg/kmol) and water override the database (exact
/// cases give them all, HYSYS run-1 cases give HYSYS's constants).
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CaseComponent {
    name: String,
    tc: Option<f64>,
    pc: Option<f64>,
    omega: Option<f64>,
    molar_mass: Option<f64>,
    water: Option<bool>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct State {
    t: f64,
    p: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CubicInput {
    model: CubicModel,
    components: Vec<CaseComponent>,
    composition: Vec<f64>,
    state: State,
    #[serde(default)]
    root: Option<String>,
    /// Ideal-gas Cp of the mixture, J/(mol K), when the case fixes it (exact cases).
    #[serde(default)]
    cp0: Option<f64>,
}

struct Built {
    eos: fs_thermo::CubicEos,
    /// The database compounds, when every name is in the database (for the ideal-gas part).
    set: Option<ComponentSet>,
    /// kg/mol per component, when known.
    mw: Option<Vec<f64>>,
    root: fs_thermo::RootChoice,
}

fn build(inp: &CubicInput) -> Result<Built, String> {
    use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, RootChoice, WaterAlpha};
    let family = match inp.model.eos.as_str() {
        "PR" => EosFamily::PengRobinson,
        "PR78" => EosFamily::PengRobinson78,
        "SRK" => EosFamily::Srk,
        e => return Err(format!("unknown eos '{e}'")),
    };
    let n = inp.components.len();
    let mut cfg = EosConfig::new(family, n);
    match inp.model.water_alpha.as_deref() {
        None => {}
        Some("PR1980") => cfg.water_alpha = WaterAlpha::PR1980,
        Some("PR1980_HYSYS") => cfg.water_alpha = WaterAlpha::PR1980_HYSYS,
        Some("PR1980_PAPER") => cfg.water_alpha = WaterAlpha::PR1980_PAPER,
        Some("Soave") => cfg.water_alpha = WaterAlpha::Soave,
        Some("SW92") => cfg.water_alpha = WaterAlpha::SW92,
        Some(w) => return Err(format!("unknown waterAlpha '{w}'")),
    }
    for k in &inp.model.kij {
        if !(k.len() == 3 || k.len() == 5) {
            return Err(format!("kij entry {k:?}: [i, j, k0] or [i, j, k0, k1, k2]"));
        }
        let index = |v: f64| (v >= 0.0 && v.fract() == 0.0 && v < 1e6).then_some(v as usize);
        let (Some(i), Some(j)) = (index(k[0]), index(k[1])) else {
            return Err(format!("kij entry {k:?}: needs integer indices"));
        };
        let c = |m: usize| k.get(m).copied().unwrap_or(0.0);
        cfg.kij.set(i, j, c(2), c(3), c(4)).map_err(|e| e.to_string())?;
    }
    let names: Vec<&str> = inp.components.iter().map(|c| c.name.as_str()).collect();
    let set = ComponentSet::from_names(Database::builtin(), &names).ok();
    if let Some(s) = &set {
        cfg.multiphase_trial = fs_thermo::multiphase_trial_flags(s);
    }
    let mut consts = Vec::with_capacity(n);
    let mut mw = Some(Vec::with_capacity(n));
    for (k, c) in inp.components.iter().enumerate() {
        let db = set.as_ref().and_then(|s| s.get(k));
        let need = |v: Option<f64>, f: fn(&fs_components::Compound) -> f64, what: &str| {
            v.or_else(|| db.map(f))
                .ok_or_else(|| format!("{}: no {what} given and not in the database", c.name))
        };
        consts.push(CubicConstants {
            tc: need(c.tc, |d| d.tc.value, "tc")?,
            pc: need(c.pc, |d| d.pc.value, "pc")?,
            omega: need(c.omega, |d| d.omega.value, "omega")?,
            water: c
                .water
                .unwrap_or_else(|| db.is_some_and(|d| d.family == fs_components::Family::Water)),
        });
        let m = c
            .molar_mass
            .map(|m| m * 1e-3)
            .or_else(|| db.map(|d| d.molar_mass.value));
        mw = match (mw, m) {
            (Some(mut v), Some(m)) => {
                v.push(m);
                Some(v)
            }
            _ => None,
        };
    }
    let root = match inp.root.as_deref() {
        None | Some("minGibbs") => RootChoice::MinGibbs,
        Some("vapour") => RootChoice::Vapour,
        Some("liquid") => RootChoice::Liquid,
        Some(r) => return Err(format!("unknown root '{r}'")),
    };
    if inp.model.quantum_gases.unwrap_or(true) {
        for (k, c) in inp.components.iter().enumerate() {
            let cas = match c.name.as_str() {
                "Hydrogen" => "1333-74-0",
                "Helium" => "7440-59-7",
                _ => continue,
            };
            let m = mw
                .as_ref()
                .and_then(|v| v.get(k).copied())
                .ok_or_else(|| format!("{}: the quantum-gas constants need the molar mass", c.name))?;
            cfg.quantum[k] = fs_thermo::quantum_gas(cas, m * 1e3);
        }
    }
    if let Some(set) = &set {
        // D180: the extra alpha constant belongs to the compound, as in `CubicEos::from_set`.
        cfg.alpha_k1 = set.iter().map(|c| fs_thermo::alpha_k1(c.cas, cfg.family)).collect();
    }
    let eos = CubicEos::new(consts, cfg).map_err(|e| e.to_string())?;
    Ok(Built { eos, set, mw, root })
}

/// `z`, `v` (m3/mol) and `n_roots` from the cubic.
fn thermo_cubic(input: &Value) -> Result<Outputs, String> {
    let inp: CubicInput = parse(input)?;
    let b = build(&inp)?;
    let s = b
        .eos
        .solve(inp.state.t, inp.state.p, &inp.composition, b.root)
        .map_err(|e| e.to_string())?;
    Ok(Outputs::from([
        ("z".to_string(), s.z),
        ("v".to_string(), s.v),
        ("n_roots".to_string(), f64::from(s.n_roots)),
    ]))
}

/// Stability analysis of the feed (THERMO-DESIGN 7, task M3-2): `stable` (1 or 0), `tm_min` (the most negative tm,
/// or the smallest tm of any trial when stable), `feed_z`, `feed_n_roots`, and per trial `<start>.tm`,
/// `<start>.w[i]`, `<start>.converged` (1 converged, 0 trivial, -1 not converged), with `<start>` one of
/// `vapour_like`, `liquid_like`, `ideal_gas`. The input is that of `thermo.cubic`; `root` is not used.
fn flash_stability(input: &Value) -> Result<Outputs, String> {
    use fs_flash::{StabilityOptions, StabilityVerdict, TrialOutcome, TrialStart, stability};
    let inp: CubicInput = parse(input)?;
    if inp.root.is_some() {
        return Err("flash.stability takes no root: the analysis uses the lower-Gibbs root".into());
    }
    let b = build(&inp)?;
    let a = stability(
        &b.eos,
        inp.state.t,
        inp.state.p,
        &inp.composition,
        &StabilityOptions::default(),
    )
    .map_err(|e| e.to_string())?;
    let mut out = Outputs::new();
    let tm_min = match &a.verdict {
        StabilityVerdict::Stable => {
            out.insert("stable".into(), 1.0);
            a.trials.iter().map(|t| t.tm).fold(f64::INFINITY, f64::min)
        }
        StabilityVerdict::Unstable { trials } => {
            out.insert("stable".into(), 0.0);
            trials.first().map_or(f64::NAN, |t| t.tm)
        }
    };
    out.insert("tm_min".into(), tm_min);
    out.insert("feed_z".into(), a.feed.z);
    out.insert("feed_n_roots".into(), f64::from(a.feed.n_roots));
    for t in &a.trials {
        let key = match t.start {
            TrialStart::VapourLike => "vapour_like",
            TrialStart::LiquidLike => "liquid_like",
            TrialStart::IdealGas => "ideal_gas",
            TrialStart::Supplied(_) => continue,
        };
        out.insert(format!("{key}.tm"), t.tm);
        let c = match t.outcome {
            TrialOutcome::Converged => 1.0,
            TrialOutcome::Trivial => 0.0,
            TrialOutcome::NotConverged => -1.0,
        };
        out.insert(format!("{key}.converged"), c);
        for (i, w) in t.w.iter().enumerate() {
            out.insert(format!("{key}.w[{i}]"), *w);
        }
    }
    Ok(out)
}

/// PT flash (THERMO-DESIGN 8.2, task M3-3). Input: that of `thermo.cubic` without `root`, and optionally
/// `hysysIdealGas`, one entry per component (HYSYS's ideal-gas correlation and Enthalpy Basis Offset, as in
/// `thermo.hysys_ideal_gas`). Always: `n_phases`. One phase: `z`, `vapour` (1 or 0). Two phases: `beta`,
/// `liquid_fraction`, `x[i]`, `y[i]`, `z_l`, `z_v`, `ln_phi_l[i]`, `ln_phi_v[i]`, `fugacity_residual`, `dg`.
/// With molar masses, per phase (`_v`, `_l`; for one phase no suffix) `molar_mass` (kg/kmol), `molar_density`
/// (mol/m3) and `density` (kg/m3), both from the equation of state. With `hysysIdealGas`: `h`, `s`, `cp` per
/// phase (J/mol, J/(mol K); HYSYS's basis and datum, VALIDATION 8.5), and for two phases the mole-weighted
/// `molar_mass`, `h`, `s`, `cp` of the stream. With `costald`, one entry per component (`vstar` in m3/kmol and
/// `omegaSrk`, with the case's Tc and Pc; task M3-7): the liquid's `density_costald_l` (kg/m3) and
/// `molar_density_costald_l` (mol/m3) by the engine's default COSTALD rules (THERMO-DESIGN 4.4, D9, D65: the
/// flash's liquid is at its bubble pressure), the saturated COSTALD volume alone as `density_costald_sat_l` and
/// `molar_density_costald_sat_l`, the Thomson 1982 option as `density_thomson_l`, and for two phases
/// the stream's `density` and `molar_density` from the vapour's EOS volume and that liquid volume
/// (THERMO-DESIGN 4.2).
/// Three phases (THERMO-DESIGN 9): phase k (0 the largest v / b) as `beta_k`, `z_k`, `x_k[i]`, `ln_phi_k[i]`; the
/// identities of V030 as `balance` (largest |sum_k beta_k x_ik - z_i|), `fugacity_residual` (largest |ln f_ik -
/// ln f_i0|), and `aqueous_water` (the largest water mole fraction of a phase, when water is a component); `beta`
/// the vapour fraction (phase 0) and `y_water` the water mole fraction of phase 0.
fn three_phase_outputs(r: &fs_flash::PtFlash, comps: &[CaseComponent], z: &[f64], out: &mut Outputs) {
    out.insert("beta".into(), r.beta);
    out.insert("dg".into(), r.diagnostics.dg);
    let n = r.phases[0].x.len();
    let ztot: f64 = z.iter().sum();
    let mut bal = 0.0_f64;
    for (i, zi) in z.iter().enumerate() {
        let s: f64 = r.phases.iter().map(|ph| ph.fraction * ph.x[i]).sum();
        bal = bal.max((s - zi / ztot).abs());
    }
    out.insert("balance".into(), bal);
    let mut res = 0.0_f64;
    for (k, ph) in r.phases.iter().enumerate() {
        out.insert(format!("beta_{k}"), ph.fraction);
        out.insert(format!("z_{k}"), ph.eval.z);
        for i in 0..n {
            out.insert(format!("x_{k}[{i}]"), ph.x[i]);
            out.insert(format!("ln_phi_{k}[{i}]"), ph.eval.ln_phi[i]);
            if k > 0 && ph.x[i] > 0.0 {
                let f = math::ln(ph.x[i]) + ph.eval.ln_phi[i];
                let f0 = math::ln(r.phases[0].x[i]) + r.phases[0].eval.ln_phi[i];
                res = res.max((f - f0).abs());
            }
        }
    }
    out.insert("fugacity_residual".into(), res);
    let water = comps
        .iter()
        .position(|c| c.water.unwrap_or(false) || c.name.eq_ignore_ascii_case("water"));
    if let Some(w) = water {
        let aq = r.phases.iter().map(|ph| ph.x[w]).fold(0.0_f64, f64::max);
        out.insert("aqueous_water".into(), aq);
        out.insert("y_water".into(), r.phases[0].x[w]);
    }
}

fn flash_pt(input: &Value) -> Result<Outputs, String> {
    use fs_flash::{FlashOptions, FlashPhase};
    let mut v = input.clone();
    let ig: Option<Vec<HysysIdealGas>> = match v.as_object_mut().and_then(|o| o.remove("hysysIdealGas")) {
        Some(x) => Some(serde_json::from_value(x).map_err(|e| format!("hysysIdealGas: {e}"))?),
        None => None,
    };
    let costald: Option<Vec<CaseCostald>> = match v.as_object_mut().and_then(|o| o.remove("costald")) {
        Some(x) => Some(serde_json::from_value(x).map_err(|e| format!("costald: {e}"))?),
        None => None,
    };
    let inp: CubicInput = parse(&v)?;
    if inp.root.is_some() {
        return Err("flash.pt takes no root".into());
    }
    let b = build(&inp)?;
    let (t, p) = (inp.state.t, inp.state.p);
    if ig.as_ref().is_some_and(|g| g.len() != inp.components.len()) {
        return Err("hysysIdealGas needs one entry per component".into());
    }
    let r = fs_flash::flash_pt(&b.eos, t, p, &inp.composition, &FlashOptions::default()).map_err(|e| e.to_string())?;
    let mut out = Outputs::new();
    out.insert("n_phases".into(), r.phases.len() as f64);
    // Properties of one phase under a suffix; returns (molar mass kg/mol, h, s, cp) where available.
    let props = |ph: &FlashPhase, sfx: &str, out: &mut Outputs| -> Result<[Option<f64>; 4], String> {
        let x = &ph.x;
        let mw =
            b.mw.as_ref()
                .map(|m| m.iter().zip(x).map(|(m, xi)| m * xi).sum::<f64>());
        if let Some(m) = mw {
            out.insert(format!("molar_mass{sfx}"), m * 1e3);
            out.insert(format!("molar_density{sfx}"), 1.0 / ph.eval.v);
            out.insert(format!("density{sfx}"), m / ph.eval.v);
        }
        let mut hsc = [None; 3];
        if let (Some(ig), Some(mws)) = (&ig, &b.mw) {
            let res = b
                .eos
                .residual(t, p, x, fs_thermo::RootChoice::MinGibbs)
                .map_err(|e| e.to_string())?;
            let (t2, t3) = (t * t, t * t * t);
            let r_gas = fs_numerics::consts::R;
            let (mut h, mut s, mut cp) = (res.h, res.s - r_gas * math::ln(p / 1e3), res.cp);
            for ((g, m), xi) in ig.iter().zip(mws).zip(x) {
                if *xi > 0.0 {
                    let mk = m * 1e3;
                    h += xi * (mk * (g.a + t * (g.b + t * (g.c + t * (g.d + t * (g.e + t * g.f))))) + g.offset);
                    cp += xi * mk * (g.b + t * (2.0 * g.c + t * (3.0 * g.d + t * (4.0 * g.e + t * 5.0 * g.f))));
                    s += xi
                        * (mk
                            * (g.b * math::ln(t)
                                + 2.0 * g.c * t
                                + 1.5 * g.d * t2
                                + 4.0 / 3.0 * g.e * t3
                                + 1.25 * g.f * t3 * t
                                + g.g)
                            - r_gas * math::ln(*xi));
                }
            }
            out.insert(format!("h{sfx}"), h);
            out.insert(format!("s{sfx}"), s);
            out.insert(format!("cp{sfx}"), cp);
            hsc = [Some(h), Some(s), Some(cp)];
        }
        Ok([mw, hsc[0], hsc[1], hsc[2]])
    };
    if let [one] = &r.phases[..] {
        out.insert("z".into(), one.eval.z);
        out.insert(
            "vapour".into(),
            f64::from(u8::from(one.label == fs_thermo::PhaseLabel::Vapour)),
        );
        props(one, "", &mut out)?;
        return Ok(out);
    }
    if r.phases.len() == 3 {
        three_phase_outputs(&r, &inp.components, &inp.composition, &mut out);
        return Ok(out);
    }
    let (vap, liq) = (&r.phases[0], &r.phases[1]);
    out.insert("beta".into(), vap.fraction);
    out.insert("liquid_fraction".into(), liq.fraction);
    out.insert("z_v".into(), vap.eval.z);
    out.insert("z_l".into(), liq.eval.z);
    out.insert("fugacity_residual".into(), r.diagnostics.residual);
    out.insert("dg".into(), r.diagnostics.dg);
    for i in 0..inp.composition.len() {
        out.insert(format!("x[{i}]"), liq.x[i]);
        out.insert(format!("y[{i}]"), vap.x[i]);
        out.insert(format!("ln_phi_l[{i}]"), liq.eval.ln_phi[i]);
        out.insert(format!("ln_phi_v[{i}]"), vap.eval.ln_phi[i]);
    }
    let pv = props(vap, "_v", &mut out)?;
    let pl = props(liq, "_l", &mut out)?;
    if let Some(c) = &costald {
        let consts = case_costald(&inp, c)?;
        // The default method (D167).
        let vl = default_liquid_volume(&b.eos, &consts, t, p, &liq.x, Some(p))?;
        let (vth, _) = fs_thermo::density::liquid_volume(
            &fs_thermo::LiquidDensityMethod::CostaldThomson1982(consts.clone()),
            t,
            p,
            &liq.x,
            liq.eval.v,
        )
        .map_err(|e| e.to_string())?;
        let v_stream = vap.fraction * vap.eval.v + liq.fraction * vl;
        let flat: Vec<fs_thermo::CostaldConstants> = consts.iter().flatten().copied().collect();
        let sat = fs_thermo::density::costald_volume(t, p, &flat, &liq.x).map_err(|e| e.to_string())?;
        out.insert("molar_density_costald_l".into(), 1.0 / vl);
        out.insert("molar_density_costald_sat_l".into(), 1.0 / sat.v_sat);
        if let Some(ml) = pl[0] {
            out.insert("density_costald_sat_l".into(), ml / sat.v_sat);
            out.insert("density_thomson_l".into(), ml / vth);
        }
        out.insert("molar_density".into(), 1.0 / v_stream);
        if let (Some(ml), Some(mv)) = (pl[0], pv[0]) {
            out.insert("density_costald_l".into(), ml / vl);
            out.insert("density".into(), (vap.fraction * mv + liq.fraction * ml) / v_stream);
        }
    }
    for (k, name) in ["molar_mass", "h", "s", "cp"].iter().enumerate() {
        if let (Some(a), Some(c)) = (pv[k], pl[k]) {
            let scale = if k == 0 { 1e3 } else { 1.0 };
            out.insert((*name).to_string(), scale * (vap.fraction * a + liq.fraction * c));
        }
    }
    Ok(out)
}

/// Stream properties of a PT flash through the package (task M3-7; THERMO-DESIGN 4.1, 4.2): database compounds,
/// the package's defaults (COSTALD liquid density, no volume shift, HYSYS-compatible basis, D8, D31). Input: that
/// of `flash.pt` without `hysysIdealGas`; tc, pc, omega overrides apply to the EOS only. Outputs: `n_phases`;
/// per phase (`_v`, `_l` for two phases, no suffix for one) `fraction`, `mass_fraction`, `volume_fraction`,
/// `molar_mass` (kg/kmol), `molar_density` (mol/m3), `density` (kg/m3), `h`, `s`, `cp` (J/mol, J/(mol K)) and
/// the compositions `x[i]` / `y[i]`; for the stream `stream.molar_mass`, `stream.molar_density`,
/// `stream.density`, `stream.h`, `stream.s`, `stream.cp` (mole-weighted), and where reported (one phase)
/// `stream.z`, `stream.speed_of_sound`, `stream.joule_thomson`.
fn flash_stream(input: &Value) -> Result<Outputs, String> {
    use fs_thermo::{CubicPackage, Prop};
    let inp: CubicInput = parse(input)?;
    if inp.root.is_some() || inp.cp0.is_some() {
        return Err("flash.stream takes no root and no cp0".into());
    }
    let b = build(&inp)?;
    let set = b.set.ok_or("flash.stream needs database compounds")?;
    let pkg = CubicPackage::new(set, b.eos, Basis::default());
    let (t, p) = (inp.state.t, inp.state.p);
    let r = fs_flash::flash_pt(&pkg.eos, t, p, &inp.composition, &fs_flash::FlashOptions::default())
        .map_err(|e| e.to_string())?;
    let sp = fs_flash::stream_props(&pkg, &r).map_err(|e| e.to_string())?;
    let mut out = Outputs::new();
    out.insert("n_phases".into(), sp.phases.len() as f64);
    let two = sp.phases.len() == 2;
    for ph in &sp.phases {
        let sfx = match (two, ph.label) {
            (false, _) => "",
            (true, fs_thermo::PhaseLabel::Vapour) => "_v",
            (true, fs_thermo::PhaseLabel::Liquid) => "_l",
        };
        let q = &ph.props;
        for (k, v) in [
            ("fraction", ph.fraction),
            ("mass_fraction", ph.mass_fraction),
            ("volume_fraction", ph.volume_fraction),
            ("molar_mass", q.molar_mass * 1e3),
            ("molar_density", 1.0 / q.molar_volume),
            ("density", q.density),
            ("h", q.h),
            ("s", q.s),
            ("cp", q.cp),
        ] {
            out.insert(format!("{k}{sfx}"), v);
        }
        let comp = if sfx == "_v" { "y" } else { "x" };
        for (i, xi) in ph.x.iter().enumerate() {
            out.insert(format!("{comp}[{i}]"), *xi);
        }
    }
    let o = &sp.overall;
    for (k, v) in [
        ("molar_mass", o.molar_mass * 1e3),
        ("molar_density", 1.0 / o.molar_volume),
        ("density", o.density),
        ("h", o.h),
        ("s", o.s),
        ("cp", o.cp_mole_weighted),
    ] {
        out.insert(format!("stream.{k}"), v);
    }
    for (k, v) in [
        ("z", &o.z),
        ("speed_of_sound", &o.speed_of_sound),
        ("joule_thomson", &o.joule_thomson),
    ] {
        if let Prop::Value(x) = v {
            out.insert(format!("stream.{k}"), *x);
        }
    }
    Ok(out)
}

/// Input of `flash.p_vf` / `flash.t_vf`: that of `flash.pt` with `vf` added; the state's `p` (or `t`) is the
/// fixed variable, the other is ignored.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct VfInput {
    model: CubicModel,
    components: Vec<CaseComponent>,
    composition: Vec<f64>,
    state: State,
    vf: f64,
}

/// THERMO-DESIGN 8.4 (task M3-4): `n_solutions`; of the primary solution (D11) `t` (K), `p` (Pa), `x[i]`, `y[i]`;
/// of the others, in order of temperature then pressure, `others.t[k]`, `others.p[k]`.
fn vf_flash(input: &Value, fixed_p: bool) -> Result<Outputs, String> {
    let inp: VfInput = parse(input)?;
    let b = build(&CubicInput {
        model: inp.model,
        components: inp.components,
        composition: inp.composition.clone(),
        state: State {
            t: inp.state.t,
            p: inp.state.p,
        },
        root: None,
        cp0: None,
    })?;
    let o = fs_flash::SaturationOptions::default();
    let r = if fixed_p {
        fs_flash::flash_p_vf(&b.eos, inp.state.p, inp.vf, &inp.composition, &o)
    } else {
        fs_flash::flash_t_vf(&b.eos, inp.state.t, inp.vf, &inp.composition, &o)
    }
    .map_err(|e| e.to_string())?;
    let mut out = Outputs::new();
    out.insert("n_solutions".into(), (1 + r.others.len()) as f64);
    out.insert("t".into(), r.primary.t);
    out.insert("p".into(), r.primary.p);
    for (i, (x, y)) in r.primary.x.iter().zip(&r.primary.y).enumerate() {
        out.insert(format!("x[{i}]"), *x);
        out.insert(format!("y[{i}]"), *y);
    }
    for (k, s) in r.others.iter().enumerate() {
        out.insert(format!("others.t[{k}]"), s.t);
        out.insert(format!("others.p[{k}]"), s.p);
    }
    Ok(out)
}

fn flash_p_vf(input: &Value) -> Result<Outputs, String> {
    vf_flash(input, true)
}

fn flash_t_vf(input: &Value) -> Result<Outputs, String> {
    vf_flash(input, false)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct EnvelopeInput {
    model: CubicModel,
    components: Vec<CaseComponent>,
    composition: Vec<f64>,
    /// Vapour fraction of the traced line (default 1: dew line from 0.1 MPa, through the critical point, back as
    /// the bubble line).
    #[serde(default)]
    beta: Option<f64>,
}

/// THERMO-DESIGN 10 (task M3-5): `complete` (1 when the line came back to p_min), `n_points`, `n_critical`; the
/// envelope's critical point `critical.t` (K), `critical.p` (Pa); Heidemann-Khalil's `hk.t`, `hk.p` (the first, by
/// temperature) and the differences `d_critical.t`, `d_critical.p`; `cricondenbar.t`, `cricondenbar.p`,
/// `cricondentherm.t`, `cricondentherm.p` when found. A pure component has no envelope here: only `hk.*`.
fn flash_envelope(input: &Value) -> Result<Outputs, String> {
    let inp: EnvelopeInput = parse(input)?;
    let b = build(&CubicInput {
        model: inp.model,
        components: inp.components,
        composition: inp.composition.clone(),
        state: State { t: 300.0, p: 1e5 },
        root: None,
        cp0: None,
    })?;
    let z = &inp.composition;
    let mut out = Outputs::new();
    let hk = fs_flash::critical_points(&b.eos, z).map_err(|e| e.to_string())?;
    if let Some(h) = hk.first() {
        out.insert("hk.t".into(), h.t);
        out.insert("hk.p".into(), h.p);
    }
    out.insert("hk.n".into(), hk.len() as f64);
    if z.iter().filter(|&&v| v > 0.0).count() < 2 {
        return Ok(out);
    }
    let env = fs_flash::phase_envelope(
        &b.eos,
        z,
        inp.beta.unwrap_or(1.0),
        &fs_flash::EnvelopeOptions::default(),
    )
    .map_err(|e| e.to_string())?;
    out.insert("complete".into(), f64::from(u8::from(env.complete)));
    out.insert("n_points".into(), env.points.len() as f64);
    out.insert("n_critical".into(), env.critical.len() as f64);
    if let Some(c) = env.critical.first() {
        out.insert("critical.t".into(), c.t);
        out.insert("critical.p".into(), c.p);
        out.insert(
            "critical.heidemann_khalil".into(),
            f64::from(u8::from(c.origin == fs_flash::CriticalOrigin::HeidemannKhalil)),
        );
        out.insert("d_crossing.t".into(), c.crossing.t - c.t);
        out.insert("d_crossing.p".into(), c.crossing.p - c.p);
        if let Some(h) = hk.first() {
            out.insert("d_critical.t".into(), c.t - h.t);
            out.insert("d_critical.p".into(), c.p - h.p);
        }
    }
    for (name, v) in [
        ("cricondenbar", env.cricondenbar),
        ("cricondentherm", env.cricondentherm),
    ] {
        if let Some(v) = v {
            out.insert(format!("{name}.t"), v.t);
            out.insert(format!("{name}.p"), v.p);
        }
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct EnergyInput {
    model: CubicModel,
    components: Vec<CaseComponent>,
    composition: Vec<f64>,
    /// The state whose enthalpy (or entropy) is the specification.
    from: State,
    /// Pressure of the PH / PS flash, Pa.
    p: f64,
}

/// THERMO-DESIGN 8.5 (task M3-6): the overall molar enthalpy (PH) or entropy (PS) of the PT flash at `from` is
/// the specification of a flash at `p`. Outputs: `t` (K) and `vf` of the result, `spec` and `d_spec` (result
/// minus specification; J/mol or J/(mol K)), `vf_from` (vapour fraction at `from`), `dt` = t - from.t, `dvf` =
/// vf - vf_from, and `route_vf` (1 when the vapour fraction was solved across a jump). Database compounds (the
/// ideal-gas part and the formation basis come from the database).
fn energy_flash(input: &Value, entropy: bool) -> Result<Outputs, String> {
    let inp: EnergyInput = parse(input)?;
    let b = build(&CubicInput {
        model: inp.model,
        components: inp.components,
        composition: inp.composition.clone(),
        state: State {
            t: inp.from.t,
            p: inp.from.p,
        },
        root: None,
        cp0: None,
    })?;
    let set = b.set.ok_or("flash.ph / flash.ps need database compounds")?;
    let pkg = fs_thermo::CubicPackage::new(set, b.eos, Basis::default());
    let z = &inp.composition;
    let r0 = fs_flash::flash_pt(&pkg.eos, inp.from.t, inp.from.p, z, &fs_flash::FlashOptions::default())
        .map_err(|e| e.to_string())?;
    let which = |v| {
        if entropy {
            fs_flash::EnergySpec::Entropy(v)
        } else {
            fs_flash::EnergySpec::Enthalpy(v)
        }
    };
    let (spec, _) = fs_flash::flash_energy_of(&pkg, &r0, which(0.0)).map_err(|e| e.to_string())?;
    let o = fs_flash::EnergyFlashOptions::default();
    let e = if entropy {
        fs_flash::flash_ps(&pkg, inp.p, spec, z, &o)
    } else {
        fs_flash::flash_ph(&pkg, inp.p, spec, z, &o)
    }
    .map_err(|e| e.to_string())?;
    let vf = |r: &fs_flash::PtFlash| -> f64 {
        r.phases
            .iter()
            .filter(|ph| ph.label == fs_thermo::PhaseLabel::Vapour)
            .map(|ph| ph.fraction)
            .fold(0.0, |a, b| a + b)
    };
    let mut out = Outputs::new();
    out.insert("t".into(), e.flash.t);
    out.insert("vf".into(), vf(&e.flash));
    out.insert("spec".into(), spec);
    out.insert("d_spec".into(), e.value - spec);
    out.insert("vf_from".into(), vf(&r0));
    out.insert("dt".into(), e.flash.t - inp.from.t);
    out.insert("dvf".into(), vf(&e.flash) - vf(&r0));
    out.insert(
        "route_vf".into(),
        f64::from(u8::from(e.route == fs_flash::EnergyRoute::VapourFraction)),
    );
    Ok(out)
}

fn flash_ph(input: &Value) -> Result<Outputs, String> {
    energy_flash(input, false)
}

fn flash_ps(input: &Value) -> Result<Outputs, String> {
    energy_flash(input, true)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PureSaturationInput {
    model: CubicModel,
    components: Vec<CaseComponent>,
    t: f64,
}

/// Saturation of a pure component at T (THERMO-DESIGN 8.6): `p_sat`, `z_l`, `z_v`, `h_vap` (J/mol, the difference
/// of the residual enthalpies), `fugacity_residual`, and with a molar mass `density_l`, `density_v` (kg/m3, from
/// the equation of state).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WaterContentInput {
    /// "methane", "ethane", "propane", "n-butane".
    system: String,
    /// [T K, P Pa, measured water mole fraction in the hydrocarbon-rich phase].
    points: Vec<[f64; 3]>,
}

/// Water content of a hydrocarbon in equilibrium with liquid water (VALIDATION V042, D90): the engine's PR with the
/// database k_ij (the shipped value, not a fitted parameter), the default water alpha, the two-phase PT flash.
/// Outputs `k_ij`, `points`, `solved`, `aad` and `bias` (mean absolute and signed deviation of y_water, %), `worst`.
fn flash_water_content(input: &Value) -> Result<Outputs, String> {
    use crate::water_content::{Point, compound, model_y, summary};
    let inp: WaterContentInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let name = compound(&inp.system).ok_or_else(|| format!("unknown system '{}'", inp.system))?;
    let set = ComponentSet::from_names(Database::builtin(), &["Water", name]).map_err(|e| e.to_string())?;
    let table = fs_thermo::database_kij(&set, fs_thermo::HydrocarbonKij::default()).map_err(|e| e.to_string())?;
    let k = table.entries.first().map(|e| e.k).ok_or("no k_ij entry")?;
    let eos = crate::water_content::eos(&inp.system, k)?;
    let dev: Vec<Option<f64>> = inp
        .points
        .iter()
        .map(|&[t, p, y]| {
            let pt = Point {
                system: inp.system.clone(),
                source: String::new(),
                t,
                p,
                y_water: y,
            };
            model_y(&eos, &pt).map(|m| 100.0 * (m / y - 1.0))
        })
        .collect();
    let s = summary(&dev);
    Ok(BTreeMap::from([
        ("k_ij".to_string(), k),
        ("points".to_string(), s.points as f64),
        ("solved".to_string(), s.solved as f64),
        ("aad".to_string(), s.aad),
        ("bias".to_string(), s.bias),
        ("worst".to_string(), s.worst),
    ]))
}

fn flash_pure_saturation(input: &Value) -> Result<Outputs, String> {
    let inp: PureSaturationInput = parse(input)?;
    if inp.components.len() != 1 {
        return Err("flash.pure_saturation is for one compound".into());
    }
    let t = inp.t;
    let b = build(&CubicInput {
        model: inp.model,
        components: inp.components,
        composition: vec![1.0],
        state: State { t, p: 1e5 },
        root: None,
        cp0: None,
    })?;
    let sat = fs_flash::pure_saturation(&b.eos, t, 0)
        .map_err(|e| e.to_string())?
        .ok_or("no saturation state at this temperature (at or above the critical temperature)")?;
    let hl = b
        .eos
        .residual(t, sat.p, &[1.0], fs_thermo::RootChoice::Liquid)
        .map_err(|e| e.to_string())?;
    let hv = b
        .eos
        .residual(t, sat.p, &[1.0], fs_thermo::RootChoice::Vapour)
        .map_err(|e| e.to_string())?;
    let mut out = Outputs::from([
        ("p_sat".to_string(), sat.p),
        ("z_l".to_string(), sat.liquid.z),
        ("z_v".to_string(), sat.vapour.z),
        ("h_vap".to_string(), hv.h - hl.h),
        (
            "fugacity_residual".to_string(),
            (sat.liquid.ln_phi[0] - sat.vapour.ln_phi[0]).abs(),
        ),
    ]);
    if let Some(m) = b.mw.as_ref().and_then(|m| m.first()) {
        out.insert("density_l".into(), m / sat.liquid.v);
        out.insert("density_v".into(), m / sat.vapour.v);
    }
    Ok(out)
}

/// Liquid density of the selected root (default: liquid) by the package's methods (THERMO-DESIGN 4.4, D8):
/// `density_eos` (untranslated EOS) and `density_costald` (COSTALD with the constants of
/// `costald_constants`), kg/m3. Needs database compounds; tc, pc, omega overrides apply to the EOS only.
pub(crate) fn thermo_liquid_density(input: &Value) -> Result<Outputs, String> {
    use fs_thermo::{CubicPackage, LiquidDensityMethod, RootChoice};
    let mut inp: CubicInput = parse(input)?;
    if inp.root.is_none() {
        inp.root = Some("liquid".into());
    }
    let b = build(&inp)?;
    let set = b.set.ok_or("thermo.liquid_density needs database compounds")?;
    let (t, p, x) = (inp.state.t, inp.state.p, &inp.composition);
    let mw =
        b.mw.ok_or("no molar masses")?
            .iter()
            .zip(x)
            .map(|(m, xi)| m * xi)
            .sum::<f64>();
    let mut pkg = CubicPackage::new(set, b.eos, Basis::default());
    let costald = pkg.phase_props(t, p, x, b.root).map_err(|e| e.to_string())?;
    pkg.liquid_density = LiquidDensityMethod::Eos;
    let eos = pkg.phase_props(t, p, x, b.root).map_err(|e| e.to_string())?;
    if matches!(b.root, RootChoice::Vapour) {
        return Err("thermo.liquid_density: root 'vapour' has no liquid density".into());
    }
    Ok(Outputs::from([
        ("density_costald".to_string(), mw / costald.molar_volume),
        ("density_eos".to_string(), mw / eos.molar_volume),
    ]))
}

/// COSTALD constants of one component given by a case: V* (m3/kmol) and the SRK acentric factor.
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CaseCostald {
    vstar: f64,
    omega_srk: f64,
}

/// The case's COSTALD constants with its Tc and Pc (every component must give both).
fn case_costald(inp: &CubicInput, c: &[CaseCostald]) -> Result<Vec<Option<fs_thermo::CostaldConstants>>, String> {
    if c.len() != inp.components.len() {
        return Err("costald needs one entry per component".into());
    }
    inp.components
        .iter()
        .zip(c)
        .map(|(k, c)| {
            let (Some(tc), Some(pc)) = (k.tc, k.pc) else {
                return Err(format!("costald: component {} needs tc and pc", k.name));
            };
            Ok(Some(fs_thermo::CostaldConstants {
                tc,
                pc,
                vstar: c.vstar * 1e-3,
                omega_srk: c.omega_srk,
                omega_ps: c.omega_srk,
                estimated: false,
                polar: false,
                quantum: None,
                in_water: fs_thermo::density::InWater::Other,
            }))
        })
        .collect()
}

/// The liquid volume of the default method (D167), untranslated, for a composition without water.
fn default_liquid_volume(
    eos: &fs_thermo::CubicEos,
    c: &[Option<fs_thermo::CostaldConstants>],
    t: f64,
    p: f64,
    x: &[f64],
    bubble: Option<f64>,
) -> Result<f64, String> {
    dense_liquid_volume(eos, c, t, p, x, bubble, fs_thermo::density::DenseEnd::Stretch)
}

/// As [`default_liquid_volume`], with the choice of the volume above `Tr_m` 0.95.
fn dense_liquid_volume(
    eos: &fs_thermo::CubicEos,
    c: &[Option<fs_thermo::CostaldConstants>],
    t: f64,
    p: f64,
    x: &[f64],
    bubble: Option<f64>,
    end: fs_thermo::density::DenseEnd,
) -> Result<f64, String> {
    let s = eos
        .solve(t, p, x, fs_thermo::RootChoice::Liquid)
        .map_err(|e| e.to_string())?;
    if let Some((v, _)) = fs_thermo::density::dense_volume(eos, c, |_| 0.0, (t, p), x, (s.v, s.mixture.b), end)
        .map_err(|e| e.to_string())?
    {
        return Ok(v);
    }
    let method = fs_thermo::LiquidDensityMethod::Costald(c.to_vec());
    fs_thermo::density::liquid_volume_at(&method, t, p, x, s.v, bubble)
        .map(|v| v.0)
        .map_err(|e| e.to_string())
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CompressedLiquidInput {
    model: CubicModel,
    components: Vec<CaseComponent>,
    composition: Vec<f64>,
    /// One entry per component, V* in m3/kmol and omegaSrk.
    costald: Vec<CaseCostald>,
    /// Critical volume per component, m3/kmol (for the as-published option).
    vc: Vec<f64>,
    t: f64,
    /// Pa.
    pressures: Vec<f64>,
    /// Indices into `pressures` of the ratio `density[hi] / density[lo]`.
    ratio: Option<[usize; 2]>,
}

/// V039 (R11, D65 as ruled): a single-phase liquid at `t` and each pressure `pressures[k]`, with the engine's own
/// bubble pressure (`flash_t_vf`, vapour fraction 0) as Ps. Outputs: `p_bubble` (Pa); `density[k]` (kg/m3) by the
/// default COSTALD (Chueh-Prausnitz 1969 with V*, omega_SRK and the [HT79] mixture values); `density_published[k]`
/// (Chueh-Prausnitz 1969 as published, critical volume and Pitzer omega) and `density_thomson[k]` (Thomson 1982),
/// both options; with `ratio`, `density_ratio` of the default.
fn thermo_compressed_liquid(input: &Value) -> Result<Outputs, String> {
    use fs_thermo::LiquidDensityMethod as L;
    let inp: CompressedLiquidInput = parse(input)?;
    let n = inp.components.len();
    if inp.vc.len() != n {
        return Err("vc needs one entry per component".into());
    }
    let cubic = CubicInput {
        model: inp.model,
        components: inp.components,
        composition: inp.composition.clone(),
        state: State { t: inp.t, p: 1e5 },
        root: Some("liquid".into()),
        cp0: None,
    };
    let consts = case_costald(&cubic, &inp.costald)?;
    let b = build(&cubic)?;
    let mw = b.mw.as_ref().ok_or("every component needs a molar mass")?;
    let x = &inp.composition;
    let m: f64 = mw.iter().zip(x).map(|(m, x)| m * x).sum();
    let critical = cubic
        .components
        .iter()
        .zip(&inp.vc)
        .map(|(c, vc)| Some((c.tc?, vc * 1e-3, c.omega?)))
        .collect();
    let methods = [
        ("density", L::Costald(consts.clone())),
        ("density_published", L::CostaldCp69Published(consts.clone(), critical)),
        ("density_thomson", L::CostaldThomson1982(consts)),
    ];
    let o = fs_flash::SaturationOptions::default();
    let pb = fs_flash::flash_t_vf(&b.eos, inp.t, 0.0, x, &o)
        .map_err(|e| e.to_string())?
        .primary
        .p;
    let mut out = Outputs::new();
    out.insert("p_bubble".into(), pb);
    for (k, p) in inp.pressures.iter().enumerate() {
        let v_eos = b
            .eos
            .solve(inp.t, *p, x, fs_thermo::RootChoice::Liquid)
            .map_err(|e| e.to_string())?
            .v;
        for (name, method) in &methods {
            let v = match method {
                L::Costald(c) => default_liquid_volume(&b.eos, c, inp.t, *p, x, Some(pb))?,
                _ => {
                    fs_thermo::density::liquid_volume_at(method, inp.t, *p, x, v_eos, Some(pb))
                        .map_err(|e| e.to_string())?
                        .0
                }
            };
            out.insert(format!("{name}[{k}]"), m / v);
        }
    }
    if let Some([hi, lo]) = inp.ratio {
        let d = |k: usize| {
            out.get(&format!("density[{k}]"))
                .copied()
                .ok_or("ratio index out of range")
        };
        let r = d(hi)? / d(lo)?;
        out.insert("density_ratio".into(), r);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct HysysDensityInput {
    model: CubicModel,
    components: Vec<CaseComponent>,
    costald: Vec<CaseCostald>,
    /// Mole fractions, K, Pa, HYSYS's kg/m3.
    points: Vec<(Vec<f64>, f64, f64, f64)>,
}

/// V075 (R18, D167): HYSYS's densities of dense phases with its own constants as inputs. Outputs in % of HYSYS's:
/// `max` and `rms` of `costaldHysys` over all points; `default_max_below` of the default up to `Tr_m` 0.95; above it
/// `default_rms_above` and `default_max_above`; `n`, `n_above`.
fn density_hysys(input: &Value) -> Result<Outputs, String> {
    use fs_thermo::density::DenseEnd;
    let inp: HysysDensityInput = parse(input)?;
    let first = inp.points.first().ok_or("no points")?;
    let cubic = CubicInput {
        model: inp.model,
        components: inp.components,
        composition: first.0.clone(),
        state: State { t: first.1, p: 1e5 },
        root: Some("liquid".into()),
        cp0: None,
    };
    let consts = case_costald(&cubic, &inp.costald)?;
    let b = build(&cubic)?;
    let mw = b.mw.as_ref().ok_or("every component needs a molar mass")?;
    let (mut hysys, mut below, mut above) = (Vec::new(), Vec::new(), Vec::new());
    for (x, t, p, rho) in &inp.points {
        let m: f64 = mw.iter().zip(x).map(|(m, x)| m * x).sum();
        let (k, y): (Vec<_>, Vec<_>) = consts
            .iter()
            .zip(x)
            .filter(|(_, x)| **x > 0.0)
            .filter_map(|(k, x)| k.map(|k| (k, *x)))
            .unzip();
        let tcm = fs_thermo::density::costald_mixture(&k, &y).tcm;
        let error = |end| -> Result<f64, String> {
            Ok(100.0 * (m / dense_liquid_volume(&b.eos, &consts, *t, *p, x, None, end)? / rho - 1.0))
        };
        hysys.push(error(DenseEnd::Hysys)?);
        let e = error(DenseEnd::Stretch)?;
        if *t <= 0.95 * tcm { &mut below } else { &mut above }.push(e);
    }
    let max = |v: &[f64]| v.iter().fold(0.0, |m: f64, e| m.max(e.abs()));
    let rms =
        |v: &[f64]| (fs_numerics::sum(&v.iter().map(|e| e * e).collect::<Vec<_>>()) / v.len().max(1) as f64).sqrt();
    let mut out = Outputs::new();
    out.insert("max".into(), max(&hysys));
    out.insert("rms".into(), rms(&hysys));
    out.insert("default_max_below".into(), max(&below));
    out.insert("default_rms_above".into(), rms(&above));
    out.insert("default_max_above".into(), max(&above));
    out.insert("n".into(), hysys.len() as f64);
    out.insert("n_above".into(), above.len() as f64);
    Ok(out)
}

/// HYSYS's ideal-gas correlation of one compound (VALIDATION 8.4, 8.5): mass enthalpy `H = a + bT + cT^2 + dT^3
/// + eT^4 + fT^5` (kJ/kg, T in K), entropy coefficient `g` (kJ/(kg K)), Enthalpy Basis Offset (kJ/kgmole).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct HysysIdealGas {
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    e: f64,
    f: f64,
    g: f64,
    offset: f64,
}

/// V033, V034: one compound, HYSYS's own constants and ideal-gas correlation as inputs, Peng-Robinson departures
/// on the vapour root. Per state `k`: `h[k]` (J/mol = kJ/kgmole), `cp[k]`, `s[k]` (J/(mol K)), with
/// `h = MW H(T) + offset + h_res`, `cp = MW dH/dT + cp_res`, `s = MW (b ln T + 2cT + 3/2 dT^2 + 4/3 eT^3 + 5/4 fT^4
/// + g) - R ln(P / 1 kPa) + s_res` (the datum of VALIDATION 8.5 item 2). The input is that of `thermo.cubic` with
/// `states` in place of `state` and `hysysIdealGas` added; the composition is the pure compound.
fn thermo_hysys_ideal_gas(input: &Value) -> Result<Outputs, String> {
    let mut v = input.clone();
    let obj = v.as_object_mut().ok_or("input must be an object")?;
    let ig: HysysIdealGas = serde_json::from_value(obj.remove("hysysIdealGas").ok_or("no hysysIdealGas")?)
        .map_err(|e| format!("hysysIdealGas: {e}"))?;
    let states: Vec<State> =
        serde_json::from_value(obj.remove("states").ok_or("no states")?).map_err(|e| format!("states: {e}"))?;
    let first = states.first().ok_or("states is empty")?;
    obj.insert("state".into(), serde_json::json!({"t": first.t, "p": first.p}));
    obj.insert("composition".into(), serde_json::json!([1.0]));
    obj.entry("root").or_insert_with(|| serde_json::json!("vapour"));
    let inp: CubicInput = parse(&v)?;
    if inp.components.len() != 1 {
        return Err("thermo.hysys_ideal_gas is for one compound".into());
    }
    let b = build(&inp)?;
    let mw = b.mw.as_ref().and_then(|m| m.first().copied()).ok_or("no molar mass")? * 1e3; // kg/kmol
    let mut out = Outputs::new();
    for (k, st) in states.iter().enumerate() {
        let (t, p) = (st.t, st.p);
        let s = b.eos.solve(t, p, &[1.0], b.root).map_err(|e| e.to_string())?;
        let r = b.eos.residual_of(t, p, &s);
        let (t2, t3) = (t * t, t * t * t);
        let h_mass = ig.a + t * (ig.b + t * (ig.c + t * (ig.d + t * (ig.e + t * ig.f))));
        let cp_mass = ig.b + t * (2.0 * ig.c + t * (3.0 * ig.d + t * (4.0 * ig.e + t * 5.0 * ig.f)));
        let s_mass =
            ig.b * math::ln(t) + 2.0 * ig.c * t + 1.5 * ig.d * t2 + 4.0 / 3.0 * ig.e * t3 + 1.25 * ig.f * t3 * t + ig.g;
        let r_gas = fs_numerics::consts::R;
        out.insert(format!("h[{k}]"), mw * h_mass + ig.offset + r.h);
        out.insert(format!("cp[{k}]"), mw * cp_mass + r.cp);
        out.insert(format!("s[{k}]"), mw * s_mass - r_gas * math::ln(p / 1e3) + r.s);
    }
    Ok(out)
}

/// One state of `thermo.hysys_pure_grid`: T (K), P (Pa) and the phase HYSYS reported.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GridPoint {
    t: f64,
    p: f64,
    phase: String,
}

/// HYSYS batch 2 R8 (VALIDATION 8.9): one compound with HYSYS's own constants (`components`, one entry),
/// `hysysIdealGas`, optional `costald` (one entry, V* in m3/kmol and omegaSrk), `points` (t, p, phase "vapour" or
/// "liquid") and `sDifferences` (pairs of point indices). Per point `k`, on the root of its phase: `h[k]`,
/// `cp[k]`, `s[k]` (J/mol, J/(mol K); the formulas of `thermo.hysys_ideal_gas`), `density_eos[k]` (kg/m3); for a
/// vapour point `density[k]` (EOS); for a liquid point with `costald` `density[k]` is the saturated COSTALD
/// density (no pressure correction: 0.01 to 104 kPa, D65) and `density_costald[k]` the engine's compressed
/// COSTALD (Thomson 1982). Per pair `[k, j]`: `ds[k,j]` = s[k] - s[j]. With `hysysH` (HYSYS's molar enthalpy per
/// point, J/mol): `h_delta_min`, `h_delta_max` and `h_delta_span` of h[k] - hysysH[k] over the points (the shape
/// check of V045, D106).
fn thermo_hysys_pure_grid(input: &Value) -> Result<Outputs, String> {
    let mut v = input.clone();
    let obj = v.as_object_mut().ok_or("input must be an object")?;
    let ig: HysysIdealGas = serde_json::from_value(obj.remove("hysysIdealGas").ok_or("no hysysIdealGas")?)
        .map_err(|e| format!("hysysIdealGas: {e}"))?;
    let points: Vec<GridPoint> =
        serde_json::from_value(obj.remove("points").ok_or("no points")?).map_err(|e| format!("points: {e}"))?;
    let hysys_h: Option<Vec<f64>> = match obj.remove("hysysH") {
        Some(x) => Some(serde_json::from_value(x).map_err(|e| format!("hysysH: {e}"))?),
        None => None,
    };
    let pairs: Vec<[usize; 2]> = match obj.remove("sDifferences") {
        Some(x) => serde_json::from_value(x).map_err(|e| format!("sDifferences: {e}"))?,
        None => Vec::new(),
    };
    let costald: Option<Vec<CaseCostald>> = match obj.remove("costald") {
        Some(x) => Some(serde_json::from_value(x).map_err(|e| format!("costald: {e}"))?),
        None => None,
    };
    let first = points.first().ok_or("points is empty")?;
    obj.insert("state".into(), serde_json::json!({"t": first.t, "p": first.p}));
    obj.insert("composition".into(), serde_json::json!([1.0]));
    let inp: CubicInput = parse(&v)?;
    if inp.components.len() != 1 {
        return Err("thermo.hysys_pure_grid is for one compound".into());
    }
    let b = build(&inp)?;
    let mw = b.mw.as_ref().and_then(|m| m.first().copied()).ok_or("no molar mass")?; // kg/mol
    let consts = match &costald {
        Some(c) => Some(case_costald(&inp, c)?),
        None => None,
    };
    let r_gas = fs_numerics::consts::R;
    let mut out = Outputs::new();
    let mut s_of = Vec::with_capacity(points.len());
    for (k, pt) in points.iter().enumerate() {
        let (t, p) = (pt.t, pt.p);
        let root = match pt.phase.as_str() {
            "vapour" => fs_thermo::RootChoice::Vapour,
            "liquid" => fs_thermo::RootChoice::Liquid,
            o => return Err(format!("point {k}: phase '{o}'")),
        };
        let st = b.eos.solve(t, p, &[1.0], root).map_err(|e| e.to_string())?;
        let r = b.eos.residual_of(t, p, &st);
        let (t2, t3) = (t * t, t * t * t);
        let mk = mw * 1e3;
        let h_mass = ig.a + t * (ig.b + t * (ig.c + t * (ig.d + t * (ig.e + t * ig.f))));
        let cp_mass = ig.b + t * (2.0 * ig.c + t * (3.0 * ig.d + t * (4.0 * ig.e + t * 5.0 * ig.f)));
        let s_mass =
            ig.b * math::ln(t) + 2.0 * ig.c * t + 1.5 * ig.d * t2 + 4.0 / 3.0 * ig.e * t3 + 1.25 * ig.f * t3 * t + ig.g;
        let sv = mk * s_mass - r_gas * math::ln(p / 1e3) + r.s;
        out.insert(format!("h[{k}]"), mk * h_mass + ig.offset + r.h);
        out.insert(format!("cp[{k}]"), mk * cp_mass + r.cp);
        out.insert(format!("s[{k}]"), sv);
        out.insert(format!("density_eos[{k}]"), mw / st.v);
        s_of.push(sv);
        match (root, &consts) {
            (fs_thermo::RootChoice::Liquid, Some(c)) => {
                let flat: Vec<fs_thermo::CostaldConstants> = c.iter().flatten().copied().collect();
                match fs_thermo::density::costald_volume(t, p, &flat, &[1.0]) {
                    Ok(cv) => {
                        out.insert(format!("density[{k}]"), mw / cv.v_sat);
                        out.insert(format!("density_costald[{k}]"), mw / cv.v);
                    }
                    Err(_) => {
                        out.insert(format!("density[{k}]"), mw / st.v);
                    }
                }
            }
            _ => {
                out.insert(format!("density[{k}]"), mw / st.v);
            }
        }
    }
    if let Some(hy) = &hysys_h {
        if hy.len() != points.len() {
            return Err("hysysH needs one value per point".into());
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for (k, h) in hy.iter().enumerate() {
            let d = out[&format!("h[{k}]")] - h;
            lo = lo.min(d);
            hi = hi.max(d);
        }
        out.insert("h_delta_min".into(), lo);
        out.insert("h_delta_max".into(), hi);
        out.insert("h_delta_span".into(), hi - lo);
    }
    for [k, j] in pairs {
        let (a, c) = (
            s_of.get(k).ok_or("sDifferences: index out of range")?,
            s_of.get(j).ok_or("sDifferences: index out of range")?,
        );
        out.insert(format!("ds[{k},{j}]"), a - c);
    }
    Ok(out)
}

/// Everything of one phase. Always: `z`, `v`, `n_roots`, `ln_phi[i]`, `h_res`, `s_res`, `g_res`, `cp_res`,
/// `cv_res` (J/mol, J/(mol K)). With molar masses: `molar_mass` (kg/kmol), `density` (kg/m3). With cp0 (given, or
/// from the database): `cp`, `cv`, `speed_of_sound` (m/s), `joule_thomson` (K/Pa). With database compounds:
/// `h`, `s` on the HYSYS-compatible basis (D31) and `h_mass`, `s_mass` (J/kg, J/(kg K)).
fn thermo_phase_props(input: &Value) -> Result<Outputs, String> {
    let inp: CubicInput = parse(input)?;
    let b = build(&inp)?;
    let (t, p, x) = (inp.state.t, inp.state.p, &inp.composition);
    let s = b.eos.solve(t, p, x, b.root).map_err(|e| e.to_string())?;
    let r = b.eos.residual_of(t, p, &s);
    let mut out = Outputs::from([
        ("z".to_string(), s.z),
        ("v".to_string(), s.v),
        ("n_roots".to_string(), f64::from(s.n_roots)),
        ("h_res".to_string(), r.h),
        ("s_res".to_string(), r.s),
        ("g_res".to_string(), r.g),
        ("cp_res".to_string(), r.cp),
        ("cv_res".to_string(), r.cv),
    ]);
    for (i, l) in b.eos.ln_phi(&s).into_iter().enumerate() {
        out.insert(format!("ln_phi[{i}]"), l);
    }
    let mw =
        b.mw.as_ref()
            .map(|m| m.iter().zip(x).map(|(m, xi)| m * xi).sum::<f64>());
    let cp0 = match (inp.cp0, &b.set) {
        (Some(c), _) => Some(c),
        (None, Some(set)) => ideal::cp(set, t, x).ok().map(|n| n.value),
        (None, None) => None,
    };
    if let Some(m) = mw {
        out.insert("molar_mass".into(), m * 1e3);
        out.insert("density".into(), m / s.v);
    }
    if let (Some(m), Some(c)) = (mw, cp0) {
        let d = fs_thermo::derived(t, s.v, &r, c, m);
        out.insert("cp".into(), d.cp);
        out.insert("cv".into(), d.cv);
        out.insert("speed_of_sound".into(), d.speed_of_sound);
        out.insert("joule_thomson".into(), d.joule_thomson);
    }
    if let Some(set) = &b.set {
        let basis = Basis::default();
        if let (Ok(h0), Ok(s0)) = (ideal::h(set, t, x, basis), ideal::s(set, t, p, x, basis)) {
            let (h, sv) = (h0.value + r.h, s0.value + r.s);
            out.insert("h".into(), h);
            out.insert("s".into(), sv);
            if let Some(m) = mw {
                out.insert("h_mass".into(), h / m);
                out.insert("s_mass".into(), sv / m);
            }
        }
    }
    Ok(out)
}

// ---- thermo.derivatives (V019) ---------------------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DerivativesInput {
    /// Random states per equation of state (PR, PR78, SRK).
    states: u32,
    seed: u64,
}

fn thermo_derivatives(input: &Value) -> Result<Outputs, String> {
    let inp: DerivativesInput = parse(input)?;
    crate::identities::derivatives(inp.states, inp.seed)
}

fn thermo_limits(input: &Value) -> Result<Outputs, String> {
    let inp: DerivativesInput = parse(input)?;
    crate::identities::limits(inp.states, inp.seed)
}
