//! V068 (task M5A-4, D156): characterised fluids in use. A fluid is characterised through the API (`characterizeFluid`
//! or `assay`), carried into a flowsheet as `hypotheticals` (D156 Q-G1) and built into the flowsheet's own package;
//! then flash (PT, PH, PS), the phase envelope, critical points and transport properties are taken on it.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::parallel::map;
use crate::targets::Outputs;
use fs_api::contract::{AssayResult, Flowsheet};
use fs_flash::{
    CriticalOrigin, EnergyFlashOptions, EnergySpec, EnvelopeOptions, FlashOptions, PtFlash, StabilityOptions,
    StabilityVerdict, critical_points, flash_energy_of, flash_ph, flash_ps, flash_pt, phase_envelope, stability, tm,
};
use fs_numerics::math;
use fs_thermo::ideal::{Basis, EnthalpyBasis};
use fs_thermo::{CubicPackage, PhaseLabel, RootChoice};
use serde::Deserialize;
use serde_json::{Value, json};

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

/// The API request a fluid comes from: exactly one of the two.
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
pub(crate) struct Source {
    #[serde(default)]
    characterize_fluid: Option<Value>,
    #[serde(default)]
    assay: Option<Value>,
}

/// A characterised fluid as the API gives it, and the flowsheet that carries it.
pub(crate) struct ApiFluid {
    flowsheet: Value,
    names: Vec<String>,
    pub(crate) z: Vec<f64>,
}

pub(crate) fn api_fluid(src: &Source, package: &str) -> Result<ApiFluid, String> {
    let (method, req) = match (&src.characterize_fluid, &src.assay) {
        (Some(r), None) => ("characterizeFluid", r),
        (None, Some(r)) => ("assay", r),
        _ => return Err("fluid: give one of characterizeFluid, assay".into()),
    };
    let doc: Value = serde_json::from_str(&fs_api::handle(method, &req.to_string())).map_err(|e| e.to_string())?;
    if !doc["error"].is_null() {
        return Err(format!("{method}: {}", doc["error"]));
    }
    let r: AssayResult = serde_json::from_value(doc["result"].clone()).map_err(|e| format!("{method}: {e}"))?;
    let names: Vec<String> = r.composition.keys().cloned().collect();
    let z: Vec<f64> = r.composition.values().copied().collect();
    let flowsheet = json!({
        "propertyPackage": package,
        "compounds": names,
        "hypotheticals": r.hypotheticals,
    });
    Ok(ApiFluid { flowsheet, names, z })
}

impl ApiFluid {
    /// The same fluid with `solute` in its list, at zero where it was not, and the solute's place.
    pub(crate) fn with_solute(mut self, solute: &str) -> (Self, usize) {
        if let Some(k) = self.names.iter().position(|n| n.eq_ignore_ascii_case(solute)) {
            return (self, k);
        }
        self.names.push(solute.into());
        self.z.push(0.0);
        self.flowsheet["compounds"] = json!(self.names);
        let last = self.names.len() - 1;
        (self, last)
    }
}

pub(crate) fn package_of(f: &ApiFluid) -> Result<CubicPackage, String> {
    let fs: Flowsheet = serde_json::from_value(f.flowsheet.clone()).map_err(|e| e.to_string())?;
    fs_api::package(&fs)
}

fn vapour_fraction(r: &PtFlash) -> f64 {
    r.phases
        .iter()
        .filter(|ph| ph.label == PhaseLabel::Vapour)
        .map(|ph| ph.fraction)
        .fold(0.0, |a, b| a + b)
}

/// Largest difference of the phase fractions of two flashes with the same phases (sorted), or infinity when their
/// phase counts differ.
fn fraction_difference(a: &PtFlash, b: &PtFlash) -> f64 {
    if a.phases.len() != b.phases.len() {
        return f64::INFINITY;
    }
    let sorted = |r: &PtFlash| {
        let mut v: Vec<f64> = r.phases.iter().map(|ph| ph.fraction).collect();
        v.sort_by(f64::total_cmp);
        v
    };
    sorted(a)
        .iter()
        .zip(sorted(b))
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct IdentityInput {
    fluid: Source,
    package: String,
    /// (K, Pa) states of the PT -> PH and PT -> PS round trips.
    states: Vec<(f64, f64)>,
    /// Trace the envelope (vapour fraction 1, dew line through the critical point back as the bubble line).
    #[serde(default)]
    envelope: bool,
    /// Every `stride`-th envelope point gets the full stability test (the incipient-phase check is on every point).
    #[serde(default)]
    stability_stride: Option<usize>,
    /// The heater and separator duties on the formation and IdealGas298 bases (D150 Q-A17): (T in, T out) K at P.
    #[serde(default)]
    basis_heater: Option<(f64, f64, f64)>,
    /// Heidemann-Khalil critical points (default true; off on the C80 fluids, 388 s each, D156 Q-H4).
    #[serde(default)]
    critical_points: Option<bool>,
    /// The Q-H1 checks of an open dew line (default true; run once on the C80 fluids and recorded, D156 Q-H4).
    #[serde(default)]
    dew_checks: Option<bool>,
    /// Diagnostic (D156 Q-H2): the envelope traced with hydrocarbon-hydrocarbon k_ij zero (see `hc_kij_zero`).
    #[serde(default)]
    hydrocarbon_kij_zero: bool,
}

/// V068 (a) identities on one characterised fluid, through the API and the flowsheet's own package:
/// - `max_ph_dt`, `max_ps_dt` (K), `max_ph_dbeta`, `max_ps_dbeta`: PT -> PH and PT -> PS round trips over `states`.
/// - `n_states`, `n_two_phase`: states and those with two or more phases.
/// - With `envelope`: `complete`, `n_points`, `n_critical`; `max_incipient_tm` = max |tm(z; incipient phase)| over
///   every point (zero at a saturation point); `min_stability_tm` = the smallest tm the stability test finds at the
///   tested points (>= 0 within the tolerance: the feed is not unstable at its own saturation point); points the
///   tracer flags as inside a three-phase region are skipped and counted (`n_three_phase`, D156);
///   `critical.t`, `critical.p`, `hk.t`, `hk.p`, `d_critical.t`, `d_critical.p` (the envelope's critical point
///   against Heidemann-Khalil's); `cricondenbar.*`, `cricondentherm.*`; `cricondenbar.unstable_above` and
///   `cricondenbar.unstable_below` (1 when the feed is unstable 0.1 % above or below the cricondenbar pressure).
/// - With `basisHeater`: `heater_duty` (J/mol of feed) and `basis_d_duty` = |formation - IdealGas298| duty, and
///   `basis_d_split` (largest phase-fraction difference of the outlet flashes).
pub fn identities(input: &Value) -> Result<Outputs, String> {
    let inp: IdentityInput = parse(input)?;
    let f = api_fluid(&inp.fluid, &inp.package)?;
    let pkg = package_of(&f)?;
    let z = &f.z;
    let mut out = Outputs::new();
    let fo = FlashOptions::default();
    let eo = EnergyFlashOptions::default();
    let (mut ph_dt, mut ps_dt, mut ph_db, mut ps_db) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut two = 0usize;
    for &(t, p) in &inp.states {
        let r0 = flash_pt(&pkg.eos, t, p, z, &fo).map_err(|e| format!("PT {t} K {p} Pa: {e}"))?;
        if r0.phases.len() > 1 {
            two += 1;
        }
        let (h, _) = flash_energy_of(&pkg, &r0, EnergySpec::Enthalpy(0.0)).map_err(|e| e.to_string())?;
        let (s, _) = flash_energy_of(&pkg, &r0, EnergySpec::Entropy(0.0)).map_err(|e| e.to_string())?;
        let a = flash_ph(&pkg, p, h, z, &eo).map_err(|e| format!("PH {t} K {p} Pa: {e}"))?;
        let b = flash_ps(&pkg, p, s, z, &eo).map_err(|e| format!("PS {t} K {p} Pa: {e}"))?;
        ph_dt = ph_dt.max((a.flash.t - t).abs());
        ps_dt = ps_dt.max((b.flash.t - t).abs());
        ph_db = ph_db.max(fraction_difference(&a.flash, &r0));
        ps_db = ps_db.max(fraction_difference(&b.flash, &r0));
    }
    out.insert("n_states".into(), inp.states.len() as f64);
    out.insert("n_two_phase".into(), two as f64);
    out.insert("max_ph_dt".into(), ph_dt);
    out.insert("max_ps_dt".into(), ps_dt);
    out.insert("max_ph_dbeta".into(), ph_db);
    out.insert("max_ps_dbeta".into(), ps_db);

    if inp.envelope {
        if inp.hydrocarbon_kij_zero {
            let eos = hc_kij_zero(&pkg)?;
            let e0 = phase_envelope(&eos, z, 1.0, &EnvelopeOptions::default()).map_err(|e| e.to_string())?;
            out.insert("kij0.complete".into(), f64::from(u8::from(e0.complete)));
            out.insert("kij0.p_max".into(), e0.points.iter().map(|q| q.p).fold(0.0, f64::max));
            if let Some(c) = e0.cricondentherm {
                out.insert("kij0.cricondentherm.t".into(), c.t);
            }
            if let Some(c) = e0.cricondenbar {
                out.insert("kij0.cricondenbar.p".into(), c.p);
            }
        }
        let env = phase_envelope(&pkg.eos, z, 1.0, &EnvelopeOptions::default()).map_err(|e| e.to_string())?;
        out.insert("complete".into(), f64::from(u8::from(env.complete)));
        if inp.dew_checks.unwrap_or(true) {
            dew_line_checks(&pkg, z, &env, &mut out)?;
        }
        out.insert("n_points".into(), env.points.len() as f64);
        out.insert("n_critical".into(), env.critical.len() as f64);
        let stride = inp.stability_stride.unwrap_or(1).max(1);
        let so = StabilityOptions::default();
        let (mut inc, mut min_tm) = (0.0_f64, f64::INFINITY);
        // Points the tracer flags as inside a three-phase region are not saturation points of the two-phase
        // boundary (THERMO-DESIGN 10): counted, not tested (D156).
        // Skipped only where the tracer's stability test of the bulk phase found a negative tangent plane distance (a
        // failed test, NaN, is not skipped).
        let flagged: Vec<usize> = env
            .three_phase
            .iter()
            .filter(|f| f.tm.is_finite() && f.tm < 0.0)
            .map(|f| f.index)
            .collect();
        out.insert("n_three_phase".into(), flagged.len() as f64);
        for (k, pt) in env.points.iter().enumerate() {
            if flagged.contains(&k) {
                continue;
            }
            let v = tm(&pkg.eos, pt.t, pt.p, z, &pt.x).map_err(|e| e.to_string())?;
            inc = inc.max(v.abs());
            if k % stride == 0 {
                let a = stability(&pkg.eos, pt.t, pt.p, z, &so).map_err(|e| e.to_string())?;
                for tr in &a.trials {
                    min_tm = min_tm.min(tr.tm);
                }
            }
        }
        out.insert("max_incipient_tm".into(), inc);
        if min_tm.is_finite() {
            out.insert("min_stability_tm".into(), min_tm);
        }
        let hk = if inp.critical_points.unwrap_or(true) {
            critical_points(&pkg.eos, z).map_err(|e| e.to_string())?
        } else {
            Vec::new()
        };
        if let Some(h) = hk.first() {
            out.insert("hk.t".into(), h.t);
            out.insert("hk.p".into(), h.p);
        }
        if let Some(c) = env.critical.first() {
            out.insert("critical.t".into(), c.t);
            out.insert("critical.p".into(), c.p);
            out.insert(
                "critical.heidemann_khalil".into(),
                f64::from(u8::from(c.origin == CriticalOrigin::HeidemannKhalil)),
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
        // The cricondenbar is the top of the two-phase region at its temperature: the feed is stable 0.1 % above it
        // and unstable 0.1 % below it (D156; the V026 method).
        if let Some(c) = env.cricondenbar {
            let so = StabilityOptions::default();
            let unstable = |p: f64| -> Result<f64, String> {
                let a = stability(&pkg.eos, c.t, p, z, &so).map_err(|e| e.to_string())?;
                Ok(f64::from(u8::from(matches!(
                    a.verdict,
                    StabilityVerdict::Unstable { .. }
                ))))
            };
            out.insert("cricondenbar.unstable_above".into(), unstable(c.p * 1.001)?);
            out.insert("cricondenbar.unstable_below".into(), unstable(c.p * 0.999)?);
        }
    }

    if let Some((t_in, t_out, p)) = inp.basis_heater {
        let duty = |enthalpy| -> Result<(f64, PtFlash), String> {
            let mut q = pkg.clone();
            q.basis = Basis { enthalpy, ..pkg.basis };
            let a = flash_pt(&q.eos, t_in, p, z, &fo).map_err(|e| e.to_string())?;
            let b = flash_pt(&q.eos, t_out, p, z, &fo).map_err(|e| e.to_string())?;
            let (ha, _) = flash_energy_of(&q, &a, EnergySpec::Enthalpy(0.0)).map_err(|e| e.to_string())?;
            let (hb, _) = flash_energy_of(&q, &b, EnergySpec::Enthalpy(0.0)).map_err(|e| e.to_string())?;
            Ok((hb - ha, b))
        };
        let (qf, bf) = duty(EnthalpyBasis::Formation)?;
        let (qi, bi) = duty(EnthalpyBasis::IdealGas298)?;
        out.insert("heater_duty".into(), qf);
        out.insert("basis_d_duty".into(), (qf - qi).abs());
        out.insert("basis_d_split".into(), fraction_difference(&bf, &bi));
        out.insert("heater_out_vf".into(), vapour_fraction(&bf));
    }
    Ok(out)
}

/// V072 input.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CriticalStepInput {
    fluid: Source,
    package: String,
}

/// V072 (D159): an envelope next to and across its critical point.
/// - The line: `complete`, `n_critical`, `n_stops` (notes of a line that stopped), `end.t`, `end.p` and `end.p_before`
///   (its last two points), `end.iterations`; `min_max_ln_k`, over the points, the smallest `max |ln K_i|`.
/// - `max_residual`: over the points, `max |ln(y_i/x_i) + ln phi_i(y) - ln phi_i(x)|`, evaluated here on the roots the
///   points name.
/// - `critical.t`, `.p`, `.heidemann_khalil` (1: its origin), `.metastable`; `crossing.dt`, `crossing.dp`: the traced
///   crossing less the critical point.
/// - `n_metastable`: points with a phase off its best root; `n_metastable_unflagged`: points whose lowest-Gibbs root,
///   evaluated here, is not the one they name and which carry no flag; `n_three_phase`, `n_three_phase_failed` (checks
///   without a verdict), `n_failed_trials`.
/// - `side.n`, `side.n_wrong`: on the two points either side of the crossing, the tangent plane distance of the
///   incipient phase from the feed, both on the line's root, at T -0.1, -0.01, +0.01 and +0.1 K: negative inside
///   (the hot side of these lines) and positive outside.
/// - `half.*`, `double.*`: the same line with `critical_step` halved and doubled: `complete`, `dt` and `dp` of its critical
///   point.
/// - `limit.n_critical`: critical points at positive pressure found on the stability limit, without the envelope; `limit.dt`,
///   `limit.dp`: the nearest one less the line's.
pub fn critical_step(input: &Value) -> Result<Outputs, String> {
    let inp: CriticalStepInput = parse(input)?;
    let f = api_fluid(&inp.fluid, &inp.package)?;
    let eos = package_of(&f)?.eos;
    let z = &f.z;
    let o = EnvelopeOptions::default();
    let env = phase_envelope(&eos, z, 1.0, &o).map_err(|e| e.to_string())?;
    let mut out = Outputs::new();
    let flag = |b: bool| f64::from(u8::from(b));
    out.insert("complete".into(), flag(env.complete));
    out.insert("n_critical".into(), env.critical.len() as f64);
    let stops = env.notes.iter().filter(|n| n.starts_with("stopped")).count();
    out.insert("n_stops".into(), stops as f64);
    let [.., before, last] = env.points.as_slice() else {
        return Err("an envelope of fewer than two points".into());
    };
    out.insert("end.t".into(), last.t);
    out.insert("end.p".into(), last.p);
    out.insert("end.p_before".into(), before.p);
    out.insert("end.iterations".into(), f64::from(last.iterations));
    let on_root = |t: f64, p: f64, c: &[f64], zf: f64| -> Result<fs_thermo::PhaseEval, String> {
        let a = eos.eval(t, p, c, RootChoice::Liquid).map_err(|e| e.to_string())?;
        let b = eos.eval(t, p, c, RootChoice::Vapour).map_err(|e| e.to_string())?;
        Ok(if (a.z - zf).abs() <= (b.z - zf).abs() { a } else { b })
    };
    let (mut res, mut near) = (0.0_f64, f64::INFINITY);
    let mut unflagged = 0usize;
    for (k, q) in env.points.iter().enumerate() {
        let (ex, ey) = (
            on_root(q.t, q.p, &q.x, q.z_factors.0)?,
            on_root(q.t, q.p, &q.y, q.z_factors.1)?,
        );
        for i in (0..z.len()).filter(|&i| z[i] > 0.0) {
            res = res.max((q.ln_k[i] + ey.ln_phi[i] - ex.ln_phi[i]).abs());
        }
        near = near.min(q.ln_k.iter().fold(0.0, |m, l| l.abs().max(m)));
        for (c, own) in [(&q.x, &ex), (&q.y, &ey)] {
            let best = eos.eval(q.t, q.p, c, RootChoice::MinGibbs).map_err(|e| e.to_string())?;
            if (best.z - own.z).abs() > 1e-6 && !env.metastable_roots.iter().any(|m| m.index == k) {
                unflagged += 1;
            }
        }
    }
    out.insert("max_residual".into(), res);
    out.insert("min_max_ln_k".into(), near);
    out.insert("n_metastable".into(), env.metastable_roots.len() as f64);
    out.insert("n_metastable_unflagged".into(), unflagged as f64);
    out.insert("n_three_phase".into(), env.three_phase.len() as f64);
    let failed = env.three_phase.iter().filter(|t| t.tm.is_nan()).count();
    out.insert("n_three_phase_failed".into(), failed as f64);
    out.insert("n_failed_trials".into(), env.failed_trials as f64);
    if let Some(c) = env.critical.first() {
        out.insert("critical.t".into(), c.t);
        out.insert("critical.p".into(), c.p);
        out.insert(
            "critical.heidemann_khalil".into(),
            flag(c.origin == CriticalOrigin::HeidemannKhalil),
        );
        out.insert(
            "critical.metastable".into(),
            flag(c.metastable.ok_or("the critical point's stability test failed")?),
        );
        out.insert("crossing.dt".into(), c.crossing.t - c.t);
        out.insert("crossing.dp".into(), c.crossing.p - c.p);
    }
    if let Some(k) = env.points.iter().position(|q| q.past_critical) {
        let (mut n, mut wrong) = (0usize, 0usize);
        for q in &env.points[k.saturating_sub(2)..(k + 2).min(env.points.len())] {
            for dt in [-0.1, -0.01, 0.01, 0.1] {
                let t = q.t + dt;
                let feed = on_root(t, q.p, z, q.z_factors.1)?;
                let trial = on_root(t, q.p, &q.x, q.z_factors.0)?;
                let d: f64 = (0..z.len())
                    .filter(|&i| z[i] > 0.0)
                    .map(|i| {
                        let (w, ln) = (q.x[i], fs_numerics::math::ln);
                        w * (ln(w) + trial.ln_phi[i] - ln(z[i]) - feed.ln_phi[i])
                    })
                    .sum();
                n += 1;
                if (d < 0.0) != (dt > 0.0) {
                    wrong += 1;
                }
            }
        }
        out.insert("side.n".into(), n as f64);
        out.insert("side.n_wrong".into(), wrong as f64);
    }
    for (name, by) in [("half", 0.5), ("double", 2.0)] {
        let e = phase_envelope(
            &eos,
            z,
            1.0,
            &EnvelopeOptions {
                critical_step: o.critical_step * by,
                max_phases: 2,
                ..o.clone()
            },
        )
        .map_err(|e| e.to_string())?;
        out.insert(format!("{name}.complete"), flag(e.complete));
        out.insert(format!("{name}.n_critical"), e.critical.len() as f64);
        if let (Some(a), Some(b)) = (e.critical.first(), env.critical.first()) {
            out.insert(format!("{name}.dt"), a.t - b.t);
            out.insert(format!("{name}.dp"), a.p - b.p);
        }
    }
    let found = critical_points(&eos, z).map_err(|e| e.to_string())?;
    out.insert("limit.n_critical".into(), found.len() as f64);
    if let Some(c) = env.critical.first()
        && let Some(h) = found
            .iter()
            .min_by(|a, b| (a.t - c.t).abs().total_cmp(&(b.t - c.t).abs()))
    {
        out.insert("limit.dt".into(), h.t - c.t);
        out.insert("limit.dp".into(), h.p - c.p);
    }
    Ok(out)
}

/// D156 Q-H1: whether an envelope that does not close is the EOS or the tracer. On the branch past the
/// cricondentherm, at the traced points nearest 10, 100 and 1000 MPa (`dew[<MPa>].*`): `p` and `t` of the point;
/// `stable_hi`, `stable_lo` (1 when the stability test finds the feed stable 0.05 K above and below it, 0 when
/// unstable: exactly one side must be unstable); `dt_flash` = the nearest temperature of an independent P-VF flash
/// (vapour fraction 1) at that pressure minus the traced one, and `flash_route` the route it took (3: Newton from
/// the traced crossing, the equations re-solved; the stability bracket is the independent check). `low_end.t`, `low_end.p`: the last traced point, where
/// the line stops (`ends_at_p_max` 1 when it stopped above `p_max`).
fn dew_line_checks(pkg: &CubicPackage, z: &[f64], env: &fs_flash::Envelope, out: &mut Outputs) -> Result<(), String> {
    if env.complete {
        return Ok(());
    }
    let Some(k_ct) = env
        .points
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.t.total_cmp(&b.1.t))
        .map(|(k, _)| k)
    else {
        return Ok(());
    };
    let branch = &env.points[k_ct..];
    let so = StabilityOptions::default();
    let sat = fs_flash::SaturationOptions::default();
    for target in [1e7, 1e8, 1e9] {
        // At or below the default p_max (1 GPa), inside the range of the independent flash's own trace.
        let Some(pt) = branch.iter().filter(|q| q.p <= 1e9).min_by(|a, b| {
            (math::ln(a.p / target))
                .abs()
                .total_cmp(&(math::ln(b.p / target)).abs())
        }) else {
            continue;
        };
        let key = format!("dew[{:.0}]", target * 1e-6);
        out.insert(format!("{key}.p"), pt.p);
        out.insert(format!("{key}.t"), pt.t);
        for (side, dt) in [("stable_hi", 0.05), ("stable_lo", -0.05)] {
            let a = stability(&pkg.eos, pt.t + dt, pt.p, z, &so).map_err(|e| e.to_string())?;
            out.insert(format!("{key}.{side}"), f64::from(u8::from(a.is_stable())));
        }
        if let Ok(r) = fs_flash::flash_p_vf(&pkg.eos, pt.p, 1.0, z, &sat) {
            let near = std::iter::once(&r.primary)
                .chain(&r.others)
                .min_by(|a, b| (a.t - pt.t).abs().total_cmp(&(b.t - pt.t).abs()));
            if let Some(q) = near {
                out.insert(format!("{key}.dt_flash"), q.t - pt.t);
                // 0 Newton from Wilson, 1 scan then Newton, 2 scan bisection, 3 Newton from the traced crossing.
                let route = match q.route {
                    fs_flash::SatRoute::Newton => 0.0,
                    fs_flash::SatRoute::ScanNewton => 1.0,
                    fs_flash::SatRoute::ScanBisection => 2.0,
                    fs_flash::SatRoute::Envelope => 3.0,
                };
                out.insert(format!("{key}.flash_route"), route);
            }
        }
    }
    if let Some(last) = env.points.last() {
        out.insert("low_end.t".into(), last.t);
        out.insert("low_end.p".into(), last.p);
    }
    let stopped = env.notes.iter().any(|n| n.contains("above p_max"));
    out.insert("ends_at_p_max".into(), f64::from(u8::from(stopped)));
    Ok(())
}

// ---- Lumped against unlumped (D156 Q-G5 (a)) ---------------------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct LumpInput {
    /// The same fluid unlumped and lumped (the `characterizeFluid` requests differ only in `groups`).
    unlumped: Source,
    lumped: Source,
    package: String,
    /// Diagnostic (D156 Q-H2): hydrocarbon-hydrocarbon k_ij set to zero on both fluids (Pedersen et al. 2024
    /// Fig. 5.7), the pairs with nitrogen, carbon dioxide and hydrogen sulfide kept.
    #[serde(default)]
    hydrocarbon_kij_zero: bool,
}

/// The package's EOS with every k_ij set to zero except pairs with N2, CO2 or H2S.
fn hc_kij_zero(pkg: &CubicPackage) -> Result<fs_thermo::CubicEos, String> {
    let n = pkg.eos.len();
    let names: Vec<String> = (0..n)
        .map(|i| pkg.set.requested_name(i).unwrap_or("").to_lowercase())
        .collect();
    let keep = |s: &str| ["nitrogen", "carbon dioxide", "hydrogen sulfide"].contains(&s);
    let mut cfg = pkg.eos.config().clone();
    let old = cfg.kij.clone();
    let mut k = fs_thermo::KijMatrix::zero(n);
    for i in 0..n {
        for j in (i + 1)..n {
            if keep(&names[i]) || keep(&names[j]) {
                // Temperature-independent pairs only here; (k0, k1, k2) recovered at two temperatures.
                let (k0, d1, d2) = old.at(i, j, 300.0);
                if d1.to_bits() != 0.0_f64.to_bits() || d2.to_bits() != 0.0_f64.to_bits() {
                    return Err("a temperature-dependent k_ij".into());
                }
                k.set(i, j, k0, 0.0, 0.0).map_err(|e| e.to_string())?;
            }
        }
    }
    cfg.kij = k;
    let consts = (0..n).map(|i| pkg.eos.constants(i)).collect();
    fs_thermo::CubicEos::new(consts, cfg).map_err(|e| e.to_string())
}

/// The D156 Q-H2 window: crossings above 1 MPa, at temperatures up to the lumped cricondentherm minus 10 K.
const WINDOW_P_MIN: f64 = 1e6;
const WINDOW_DT: f64 = 10.0;
const WINDOW_N: usize = 10;

/// Saturation temperatures of a traced line at pressure `p`: every crossing, in tracing order, by linear
/// interpolation of T in ln P between neighbouring points.
fn t_crossings(points: &[fs_flash::EnvelopePoint], p: f64) -> Vec<f64> {
    let lp = math::ln(p);
    let mut v = Vec::new();
    for w in points.windows(2) {
        let (a, b) = (&w[0], &w[1]);
        let (la, lb) = (math::ln(a.p), math::ln(b.p));
        if (la - lp) * (lb - lp) <= 0.0 && la.to_bits() != lb.to_bits() {
            v.push(a.t + (lp - la) / (lb - la) * (b.t - a.t));
        }
    }
    v
}

/// The crossings of a traced line at pressure `p`: (T by linear interpolation in (T, ln P), past the critical point,
/// the index of the segment's first point), in tracing order.
fn crossings_at(points: &[fs_flash::EnvelopePoint], p: f64) -> Vec<(f64, bool, usize)> {
    let lp = math::ln(p);
    let mut v = Vec::new();
    for (k, w) in points.windows(2).enumerate() {
        let (a, b) = (&w[0], &w[1]);
        let (la, lb) = (math::ln(a.p), math::ln(b.p));
        if (la - lp) * (lb - lp) <= 0.0 && la.to_bits() != lb.to_bits() {
            v.push((a.t + (lp - la) / (lb - la) * (b.t - a.t), b.past_critical, k));
        }
    }
    v
}

/// Largest distance, K, of a refined cold-branch saturation temperature from the interpolated crossing it refines
/// (the interpolation error measured on the hot branch is at most 4.66 K).
const REFINE_DT: f64 = 6.0;

type Line<'a> = (&'a fs_flash::Envelope, &'a fs_thermo::CubicEos, &'a Vec<f64>);

/// A hot crossing, and the independent flash's dew point nearest it with whether the feed is bracketed there.
type Bracket = (f64, Option<(f64, bool)>);

/// D156 Q-H2 band (the coordinator's ruling, 2026-12-15), on flash-refined saturation temperatures at the window
/// pressures, lumped minus unlumped:
/// - hot dew branch (the hottest crossing): `band.hot.dt[i]`, `band.hot.max_dt`, `band.hot.n` (a regression lock on
///   the measured lumping effect, not an accuracy claim);
/// - cold branch (every other crossing, matched in tracing order): a crossing on a segment with a point flagged
///   three-phase (tm < 0) is excluded (metastable VLE boundary, `band.cold.n_excluded`); the others are refined by a
///   P-VF flash (dew before the critical point, bubble after; the saturation point within `REFINE_DT` of the crossing,
///   else the stability change bisected over the crossing +- `REFINE_DT`, `band.cold.n_bisected`) and bracketed (the feed's stability changes between
///   T - 0.05 K and T + 0.05 K, tm < -1e-7 the unstable side; failures `band.cold.n_fail`); `band.cold.dt[i.k]`,
///   `band.cold.max_dt`, `band.cold.n_included`, `band.cold.n_mismatch` (pressures where the lines have different
///   numbers of cold crossings).
fn band(
    out: &mut Outputs,
    lines: [Line<'_>; 2],
    p_hi: f64,
    hot_t: &[[Option<f64>; WINDOW_N]; 2],
) -> Result<(), String> {
    let (mut max_hot, mut n_hot) = (0.0_f64, 0usize);
    let (mut max_cold, mut n_inc, mut n_exc, mut n_fail, mut n_mis) = (0.0_f64, 0usize, 0usize, 0usize, 0usize);
    let mut n_bisect = 0usize;
    /// The cold crossings at one window pressure: the refined lumped minus unlumped temperatures by crossing, and
    /// the counts.
    #[derive(Default)]
    struct Cold {
        dt: Vec<(usize, f64)>,
        excluded: usize,
        fail: usize,
        mismatch: usize,
        bisected: usize,
    }
    if p_hi <= WINDOW_P_MIN {
        return Ok(());
    }
    let so = StabilityOptions::default();
    let sat = fs_flash::SaturationOptions::default();
    let unstable = |eos: &fs_thermo::CubicEos, z: &[f64], t: f64, p: f64| -> Result<bool, String> {
        let r = stability(eos, t, p, z, &so).map_err(|e| e.to_string())?;
        Ok(r.trials.iter().map(|tr| tr.tm).fold(f64::INFINITY, f64::min) < -1e-7)
    };
    let flagged = |env: &fs_flash::Envelope| -> Vec<usize> {
        env.three_phase
            .iter()
            .filter(|f| f.tm.is_finite() && f.tm < 0.0)
            .map(|f| f.index)
            .collect()
    };
    let flags = [flagged(lines[0].0), flagged(lines[1].0)];
    let rows = map(WINDOW_N, |i| -> Result<Cold, String> {
        let mut row = Cold::default();
        let p = WINDOW_P_MIN + (p_hi - WINDOW_P_MIN) * i as f64 / (WINDOW_N - 1) as f64;
        let cold: Vec<Vec<(f64, bool, usize)>> = lines
            .iter()
            .map(|l| {
                let mut c = crossings_at(&l.0.points, p);
                if let Some(h) = (0..c.len()).max_by(|&x, &y| c[x].0.total_cmp(&c[y].0)) {
                    c.remove(h);
                }
                c
            })
            .collect();
        if cold[0].len() != cold[1].len() {
            row.mismatch += 1;
            return Ok(row);
        }
        for (k, (cu, cl)) in cold[0].iter().zip(&cold[1]).enumerate() {
            let is_flagged =
                |line: usize, c: &(f64, bool, usize)| flags[line].contains(&c.2) || flags[line].contains(&(c.2 + 1));
            if is_flagged(0, cu) || is_flagged(1, cl) {
                row.excluded += 1;
                continue;
            }
            let mut refined = [0.0; 2];
            let mut ok = true;
            for (line, c) in [(0usize, cu), (1, cl)] {
                let (_, eos, z) = lines[line];
                let vf = if c.1 { 0.0 } else { 1.0 };
                let flash = fs_flash::flash_p_vf(eos, p, vf, z, &sat).ok().and_then(|r| {
                    std::iter::once(r.primary)
                        .chain(r.others)
                        .map(|q| q.t)
                        .min_by(|x, y| (x - c.0).abs().total_cmp(&(y - c.0).abs()))
                });
                // The flash's saturation point nearest the crossing, if within REFINE_DT of it; else the stability
                // change bisected over the crossing +- REFINE_DT (counted).
                let t = match flash {
                    Some(t) if (t - c.0).abs() < REFINE_DT => Some(t),
                    _ => {
                        row.bisected += 1;
                        let (mut lo, mut hi) = (c.0 - REFINE_DT, c.0 + REFINE_DT);
                        let u_lo = unstable(eos, z, lo, p)?;
                        if u_lo == unstable(eos, z, hi, p)? {
                            None
                        } else {
                            while hi - lo > 1e-4 {
                                let mid = 0.5 * (lo + hi);
                                if unstable(eos, z, mid, p)? == u_lo {
                                    lo = mid;
                                } else {
                                    hi = mid;
                                }
                            }
                            Some(0.5 * (lo + hi))
                        }
                    }
                };
                match t {
                    Some(t) if unstable(eos, z, t + 0.05, p)? != unstable(eos, z, t - 0.05, p)? => refined[line] = t,
                    _ => ok = false,
                }
            }
            if ok {
                row.dt.push((k, refined[1] - refined[0]));
            } else {
                row.fail += 1;
            }
        }
        Ok(row)
    });
    for (i, row) in rows.into_iter().enumerate() {
        if let (Some(x), Some(y)) = (hot_t[0][i], hot_t[1][i]) {
            out.insert(format!("band.hot.dt[{i}]"), y - x);
            max_hot = max_hot.max((y - x).abs());
            n_hot += 1;
        }
        let row = row?;
        for (k, d) in row.dt {
            out.insert(format!("band.cold.dt[{i}.{k}]"), d);
            max_cold = max_cold.max(d.abs());
            n_inc += 1;
        }
        n_exc += row.excluded;
        n_fail += row.fail;
        n_mis += row.mismatch;
        n_bisect += row.bisected;
    }
    out.insert("band.hot.max_dt".into(), max_hot);
    out.insert("band.hot.n".into(), n_hot as f64);
    out.insert("band.cold.max_dt".into(), max_cold);
    out.insert("band.cold.n_included".into(), n_inc as f64);
    out.insert("band.cold.n_excluded".into(), n_exc as f64);
    out.insert("band.cold.n_fail".into(), n_fail as f64);
    out.insert("band.cold.n_mismatch".into(), n_mis as f64);
    out.insert("band.cold.n_bisected".into(), n_bisect as f64);
    Ok(())
}

/// Saturation pressures of a traced line at temperature `t`: every crossing, in tracing order, by linear
/// interpolation in (T, ln P) between neighbouring points.
fn crossings(points: &[fs_flash::EnvelopePoint], t: f64) -> Vec<f64> {
    let mut v = Vec::new();
    for w in points.windows(2) {
        let (a, b) = (&w[0], &w[1]);
        if (a.t - t) * (b.t - t) <= 0.0 && a.t.to_bits() != b.t.to_bits() {
            let u = (t - a.t) / (b.t - a.t);
            v.push(math::exp(math::ln(a.p) + u * (math::ln(b.p) - math::ln(a.p))));
        }
    }
    v
}

/// V068 lumped against unlumped (D156 Q-H2 (a)): the envelope of the fluid lumped into groups against the same fluid
/// unlumped, in the window fixed before measuring: ten temperatures evenly spaced from the higher of the two lines'
/// lowest traced temperatures to the lumped cricondentherm minus 10 K, crossings above 1 MPa on both lines, matched
/// in tracing order. `max_rel_dp` = the largest |P_lumped / P_unlumped - 1| there (`n_compared`; `n_mismatch`
/// counts temperatures where the lines cross a different number of times above 1 MPa); the critical points'
/// `d_critical.t` (K) and `rel_d_critical.p` where both lines have one. Outside the window, report only:
/// `d_cricondentherm` (K), `rel_d_cricondenbar`.
pub fn lumping(input: &Value) -> Result<Outputs, String> {
    let inp: LumpInput = parse(input)?;
    let trace = |s: &Source| -> Result<(fs_flash::Envelope, fs_thermo::CubicEos, Vec<f64>), String> {
        let f = api_fluid(s, &inp.package)?;
        let pkg = package_of(&f)?;
        let eos = if inp.hydrocarbon_kij_zero {
            hc_kij_zero(&pkg)?
        } else {
            pkg.eos.clone()
        };
        let env = phase_envelope(&eos, &f.z, 1.0, &EnvelopeOptions::default()).map_err(|e| e.to_string())?;
        Ok((env, eos, f.z))
    };
    let sources = [&inp.unlumped, &inp.lumped];
    let mut traced = map(2, |i| trace(sources[i])).into_iter();
    let (Some(first), Some(second)) = (traced.next(), traced.next()) else {
        return Err("two lines".into());
    };
    let (a, eos_a, z_a) = first?;
    let (b, eos_b, z_b) = second?;
    let mut out = Outputs::new();
    let (Some(ta), Some(tb)) = (a.cricondentherm, b.cricondentherm) else {
        return Err("an envelope has no cricondentherm".into());
    };
    let lowest = |e: &fs_flash::Envelope| e.points.iter().map(|p| p.t).fold(f64::INFINITY, f64::min);
    let t_lo = lowest(&a).max(lowest(&b));
    let t_hi = tb.t - WINDOW_DT;
    out.insert("window.t_lo".into(), t_lo);
    out.insert("window.t_hi".into(), t_hi);
    let (mut max_dp, mut mismatch, mut n) = (0.0_f64, 0usize, 0usize);
    let above = |v: Vec<f64>| -> Vec<f64> { v.into_iter().filter(|&p| p > WINDOW_P_MIN).collect() };
    for i in 0..WINDOW_N {
        let t = t_lo + (t_hi - t_lo) * i as f64 / (WINDOW_N - 1) as f64;
        let (pa, pb) = (above(crossings(&a.points, t)), above(crossings(&b.points, t)));
        if pa.len() != pb.len() {
            mismatch += 1;
            continue;
        }
        for (k, (x, y)) in pa.iter().zip(&pb).enumerate() {
            let d = y / x - 1.0;
            out.insert(format!("rel_dp[{i}.{k}]"), d);
            max_dp = max_dp.max(d.abs());
            n += 1;
        }
    }
    out.insert("max_rel_dp".into(), max_dp);
    // D156 Q-H2 (second ruling): crossing temperatures at fixed pressures.
    let p_top = |e: &fs_flash::Envelope| {
        e.points
            .iter()
            .filter(|q| q.t <= t_hi)
            .map(|q| q.p)
            .fold(0.0_f64, f64::max)
    };
    let p_hi = 0.9 * p_top(&a).min(p_top(&b));
    out.insert("t_window.p_hi".into(), p_hi);
    let (mut max_dt, mut t_mismatch, mut n_t) = (0.0_f64, 0usize, 0usize);
    if p_hi > WINDOW_P_MIN {
        for i in 0..WINDOW_N {
            let p = WINDOW_P_MIN + (p_hi - WINDOW_P_MIN) * i as f64 / (WINDOW_N - 1) as f64;
            let (ta_, tb_) = (t_crossings(&a.points, p), t_crossings(&b.points, p));
            if ta_.len() != tb_.len() {
                t_mismatch += 1;
                out.insert(format!("t_mismatch_p[{i}]"), p);
                continue;
            }
            for (k, (x, y)) in ta_.iter().zip(&tb_).enumerate() {
                out.insert(format!("dt[{i}.{k}]"), y - x);
                max_dt = max_dt.max((y - x).abs());
                n_t += 1;
            }
        }
    }
    out.insert("max_dt".into(), max_dt);
    // D156 (the coordinator's): the hot dew branch of both lines is the model's, not the tracer's. At each window
    // pressure the dew point nearest the hot crossing by an independent P-VF flash, and the feed stable 0.05 K above
    // it, unstable (tm < -1e-7) 0.05 K below it.
    let (mut n_br, mut n_fail, mut max_interp) = (0usize, 0usize, 0.0_f64);
    let so = StabilityOptions::default();
    let sat = fs_flash::SaturationOptions::default();
    let min_tm = |eos: &fs_thermo::CubicEos, z: &[f64], t: f64, p: f64| -> Result<f64, String> {
        let r = stability(eos, t, p, z, &so).map_err(|e| e.to_string())?;
        Ok(r.trials.iter().map(|tr| tr.tm).fold(f64::INFINITY, f64::min))
    };
    let mut hot_t = [[None::<f64>; WINDOW_N]; 2];
    if p_hi > WINDOW_P_MIN {
        let lines: [Line<'_>; 2] = [(&a, &eos_a, &z_a), (&b, &eos_b, &z_b)];
        // Per line and pressure: (the hot crossing, the flash's dew point, bracketed), None without a crossing.
        let brackets = map(2 * WINDOW_N, |k| -> Result<Option<Bracket>, String> {
            let ((env, eos, z), i) = (lines[k / WINDOW_N], k % WINDOW_N);
            let p = WINDOW_P_MIN + (p_hi - WINDOW_P_MIN) * i as f64 / (WINDOW_N - 1) as f64;
            let Some(hot) = t_crossings(&env.points, p).into_iter().reduce(f64::max) else {
                return Ok(None);
            };
            let dew = fs_flash::flash_p_vf(eos, p, 1.0, z, &sat).ok().and_then(|r| {
                std::iter::once(r.primary)
                    .chain(r.others)
                    .map(|q| q.t)
                    .min_by(|x, y| (x - hot).abs().total_cmp(&(y - hot).abs()))
            });
            let Some(t) = dew else {
                return Ok(Some((hot, None)));
            };
            let (above, below) = (min_tm(eos, z, t + 0.05, p)?, min_tm(eos, z, t - 0.05, p)?);
            Ok(Some((hot, Some((t, above >= -1e-7 && below < -1e-7)))))
        });
        for (slot, bracket) in hot_t.iter_mut().flatten().zip(brackets) {
            let Some((hot, dew)) = bracket? else {
                continue;
            };
            n_br += 1;
            if let Some((t, bracketed)) = dew {
                max_interp = max_interp.max((t - hot).abs());
                *slot = Some(t);
                n_fail += usize::from(!bracketed);
            } else {
                n_fail += 1;
            }
        }
    }
    out.insert("hot_bracket.n".into(), n_br as f64);
    out.insert("hot_bracket.n_fail".into(), n_fail as f64);
    out.insert("hot_bracket.max_dt_interp".into(), max_interp);
    band(&mut out, [(&a, &eos_a, &z_a), (&b, &eos_b, &z_b)], p_hi, &hot_t)?;
    out.insert("n_compared_t".into(), n_t as f64);
    out.insert("n_mismatch_t".into(), t_mismatch as f64);
    out.insert("n_compared".into(), n as f64);
    out.insert("n_mismatch".into(), mismatch as f64);
    out.insert("d_cricondentherm".into(), tb.t - ta.t);
    if let (Some(x), Some(y)) = (a.cricondenbar, b.cricondenbar) {
        out.insert("rel_d_cricondenbar".into(), y.p / x.p - 1.0);
    }
    if let (Some(x), Some(y)) = (a.critical.first(), b.critical.first()) {
        out.insert("d_critical.t".into(), y.t - x.t);
        out.insert("rel_d_critical.p".into(), y.p / x.p - 1.0);
    }
    out.insert("unlumped.cricondentherm.t".into(), ta.t);
    out.insert("lumped.cricondentherm.t".into(), tb.t);
    Ok(out)
}

// ---- Transport on characterised fluids (D156 Q-G6 (a)) -----------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct TransportInput {
    fluid: Source,
    package: String,
    states: Vec<(f64, f64)>,
}

/// The method selections each state is solved with: every vapour and liquid method once.
const SELECTIONS: [(&str, &str, &str, &str); 3] = [
    // (vapourViscosity, liquidViscosity, thermalConductivity, liquidThermalConductivity)
    ("chung", "pedersenCs", "chung", "riceTeja"),
    ("leeGonzalezEakin", "lbc", "pedersenCs", "chung"),
    ("chung", "pedersenCs", "chung", "pedersenCs"),
];

/// V068 transport: each state solved through `api.solve` with each selection of [`SELECTIONS`]. Per property,
/// phase kind and method, `computed[<property>.<phase>.<method>]` and `refused[...]` counts, and per reason code
/// `reason[<property>.<phase>.<method>.<code>]`; `non_positive` counts computed values that are not finite and
/// positive (must be 0); `lbc_over_pcs[i]` the LBC to Pedersen CS liquid-viscosity ratio at state i (report).
pub fn transport(input: &Value) -> Result<Outputs, String> {
    let inp: TransportInput = parse(input)?;
    let f = api_fluid(&inp.fluid, &inp.package)?;
    let mut out = Outputs::new();
    let bump = |out: &mut Outputs, k: String| *out.entry(k).or_insert(0.0) += 1.0;
    let mut non_positive = 0usize;
    for (i, &(t, p)) in inp.states.iter().enumerate() {
        let mut liquid_mu: [Option<f64>; 2] = [None, None];
        for (sel, &(vv, lv, vk, lk)) in SELECTIONS.iter().enumerate() {
            let mut fs = f.flowsheet.clone();
            fs["transport"] = json!({
                "vapourViscosity": vv, "liquidViscosity": lv,
                "thermalConductivity": vk, "liquidThermalConductivity": lk
            });
            let comp: serde_json::Map<String, Value> =
                f.names.iter().cloned().zip(f.z.iter().map(|v| json!(v))).collect();
            fs["objects"] = json!([{
                "id": "s", "type": "material_stream",
                "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } },
                "composition": comp
            }]);
            fs["saturationFor"] = json!([]);
            let doc: Value =
                serde_json::from_str(&fs_api::handle("solve", &fs.to_string())).map_err(|e| e.to_string())?;
            let s = &doc["result"]["objects"]["s"];
            if s["status"] != "solved" {
                return Err(format!("solve at {t} K {p} Pa: {doc}"));
            }
            let Some(phases) = s["phases"].as_object() else {
                return Err(format!("no phases at {t} K {p} Pa"));
            };
            for (label, ph) in phases {
                let kind = match label.as_str() {
                    "overall" => continue,
                    "vapour" => "vapour",
                    _ => "liquid",
                };
                for (prop, method) in [
                    ("viscosity", if kind == "vapour" { vv } else { lv }),
                    ("thermalConductivity", if kind == "vapour" { vk } else { lk }),
                    ("surfaceTension", "macleodSugden"),
                ] {
                    if kind == "vapour" && prop == "surfaceTension" {
                        continue;
                    }
                    // Count each (property, phase, method) once per state.
                    let first = SELECTIONS[..sel].iter().all(|&(a, b, c, d)| {
                        let m = match (prop, kind) {
                            ("viscosity", "vapour") => a,
                            ("viscosity", _) => b,
                            ("thermalConductivity", "vapour") => c,
                            ("thermalConductivity", _) => d,
                            _ => "macleodSugden",
                        };
                        m != method
                    });
                    if !first {
                        continue;
                    }
                    let key = format!("{prop}.{kind}.{method}");
                    if let Some(v) = ph["properties"][prop].as_f64() {
                        bump(&mut out, format!("computed[{key}]"));
                        let head = format!("{label} {prop}:");
                        let warned = doc["result"]["messages"].as_array().is_some_and(|m| {
                            m.iter().any(|x| {
                                x["level"] == "warning" && x["text"].as_str().is_some_and(|t| t.starts_with(&head))
                            })
                        });
                        if warned {
                            bump(&mut out, format!("warned[{key}]"));
                        }
                        if !(v.is_finite() && v > 0.0) {
                            non_positive += 1;
                        }
                        if prop == "viscosity" && kind == "liquid" && label == "liquid1" {
                            match method {
                                "pedersenCs" => liquid_mu[0] = Some(v),
                                "lbc" => liquid_mu[1] = Some(v),
                                _ => {}
                            }
                        }
                    } else if let Some(code) = ph["reasons"][prop]["code"].as_str() {
                        bump(&mut out, format!("refused[{key}]"));
                        bump(&mut out, format!("reason[{key}.{code}]"));
                    } else {
                        bump(&mut out, format!("absent[{key}]"));
                    }
                }
            }
        }
        if let [Some(a), Some(b)] = liquid_mu {
            out.insert(format!("lbc_over_pcs[{i}]"), b / a);
        }
    }
    out.insert("non_positive".into(), non_positive as f64);
    out.insert("n_states".into(), inp.states.len() as f64);
    Ok(out)
}

// ---- Assay blending (D156 Q-G7, Q-G8; the blend part of V064) ----------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct BlendInput {
    /// Two `assay` request bodies (without `cuts`).
    a: Value,
    b: Value,
    cuts: u32,
    /// The fraction of `a` per blend basis (volume, mass, mole).
    fractions: Vec<(String, f64)>,
}

fn assay_of(req: &Value) -> Result<AssayResult, String> {
    let out: Value = serde_json::from_str(&fs_api::handle("assay", &req.to_string())).map_err(|e| e.to_string())?;
    if let Some(e) = out.get("error") {
        return Err(format!("assay refused: {e}"));
    }
    serde_json::from_value(out["result"].clone()).map_err(|e| e.to_string())
}

/// The largest relative difference of the cuts (Tb, SG, MW, volume and mole fractions) and bulk SG and MW.
fn max_rel_cuts(x: &AssayResult, y: &AssayResult) -> f64 {
    if x.cuts.len() != y.cuts.len() {
        return f64::INFINITY;
    }
    let rel = |u: f64, v: f64| if v == 0.0 { u.abs() } else { (u / v - 1.0).abs() };
    let mut m = rel(y.specific_gravity, x.specific_gravity).max(rel(y.molecular_weight, x.molecular_weight));
    for (c, d) in x.cuts.iter().zip(&y.cuts) {
        for (u, v) in [
            (d.normal_boiling_point, c.normal_boiling_point),
            (d.specific_gravity, c.specific_gravity),
            (d.molecular_weight, c.molecular_weight),
            (d.fraction, c.fraction),
            (d.mole_fraction, c.mole_fraction),
        ] {
            m = m.max(rel(u, v));
        }
    }
    m
}

/// V064, blend part, on two crudes of Riazi (2005) Table 4.3: `one.max_rel` (a blend of `a` alone at fraction 1
/// against `a`), `self.<basis>.max_rel` (`a` blended half and half with a renamed copy of itself), and for `a` with
/// `b` on each basis: `pair.<basis>.vol_sum_dev`, `.mole_sum_dev` (|sum - 1|), `.sg_rel` (bulk SG against the blend
/// of the two assays' SGs, mass over volume), `.mw_self_rel` (bulk MW against its own cuts, mole-additive),
/// `.mw_alone_rel` (against the assays cut alone, report: a cut's MW depends on where it is cut), `.tb_order`
/// (count of cuts not rising or outside their slice).
pub fn blend(input: &Value) -> Result<Outputs, String> {
    let inp: BlendInput = parse(input)?;
    let with_cuts = |v: &Value, n: u32| {
        let mut r = v.clone();
        r["cuts"] = n.into();
        r
    };
    let mix = |parts: Value, basis: &str| json!({"name": "mix", "cuts": inp.cuts, "blend": parts, "blendBasis": basis});
    let a = assay_of(&with_cuts(&inp.a, inp.cuts))?;
    let b = assay_of(&with_cuts(&inp.b, inp.cuts))?;
    let mut out = Outputs::new();
    let one = assay_of(&mix(json!([{"assay": inp.a, "fraction": 1.0}]), "volume"))?;
    out.insert("one.max_rel".into(), max_rel_cuts(&a, &one));
    let mut copy = inp.a.clone();
    copy["name"] = "copy".into();
    for basis in ["volume", "mass", "mole"] {
        let s = assay_of(&mix(
            json!([{"assay": inp.a, "fraction": 0.5}, {"assay": copy, "fraction": 0.5}]),
            basis,
        ))?;
        out.insert(format!("self.{basis}.max_rel"), max_rel_cuts(&a, &s));
    }
    for (basis, fa) in &inp.fractions {
        let r = assay_of(&mix(
            json!([{"assay": inp.a, "fraction": fa}, {"assay": inp.b, "fraction": 1.0 - fa}]),
            basis,
        ))?;
        let k = format!("pair.{basis}");
        let vol: f64 = r.cuts.iter().map(|c| c.fraction).sum();
        let mole: f64 = r.cuts.iter().map(|c| c.mole_fraction).sum();
        out.insert(format!("{k}.vol_sum_dev"), (vol - 1.0).abs());
        out.insert(format!("{k}.mole_sum_dev"), (mole - 1.0).abs());
        let (sa, sb, ma, mb) = (
            a.specific_gravity,
            b.specific_gravity,
            a.molecular_weight,
            b.molecular_weight,
        );
        let (wa, wb) = match basis.as_str() {
            "volume" => (fa * sa, (1.0 - fa) * sb),
            "mass" => (*fa, 1.0 - fa),
            _ => (fa * ma, (1.0 - fa) * mb),
        };
        let sg = (wa + wb) / (wa / sa + wb / sb);
        out.insert(format!("{k}.sg_rel"), r.specific_gravity / sg - 1.0);
        let mw: f64 = r.cuts.iter().map(|c| c.mole_fraction * c.molecular_weight).sum();
        out.insert(format!("{k}.mw_self_rel"), r.molecular_weight / mw - 1.0);
        out.insert(
            format!("{k}.mw_alone_rel"),
            r.molecular_weight / ((wa + wb) / (wa / ma + wb / mb)) - 1.0,
        );
        let mut bad = r
            .cuts
            .windows(2)
            .filter(|w| w[1].normal_boiling_point <= w[0].normal_boiling_point)
            .count();
        bad += r
            .cuts
            .iter()
            .filter(|c| {
                c.start_temperature.is_some_and(|t| c.normal_boiling_point < t)
                    || c.end_temperature.is_some_and(|t| c.normal_boiling_point > t)
            })
            .count();
        out.insert(format!("{k}.tb_order"), bad as f64);
    }
    Ok(out)
}
