//! Free-water mode of the vapour-fraction flashes, and the lever rule at a jump shared with the PH and PS flashes
//! (task M4-10; owner's rulings D108 item 1 and D114).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Every flash here is an outer loop on the free-water PT flash ([`crate::flash_pt_water`] in free-water mode), in
//! T at fixed P or in ln P at fixed T. Where pure liquid water cannot exist at (T, P) the free-water flash gives no
//! aqueous phase instead of refusing (D114 ruling 3); every other refusal, the free-water note and the CO2/H2S
//! warning carry through.
//!
//! - **Vapour fraction (D114 ruling 1):** the vapour's share of the whole stream, the free water included, as the
//!   PT flash's `beta`. Between 0 and 1 it is solved for by Brent's method on `beta - VF`. At 0 the result is the
//!   bubble point: the boundary of the states with no vapour, found by bisection, and the state on the side with
//!   no vapour. At 1 the dew point: the boundary of the states with vapour alone (no free water, no hydrocarbon
//!   liquid), and the state on the vapour side.
//! - **A jump (D114 ruling 2):** where the non-aqueous system is invariant at the fixed P (or T), for instance one
//!   non-water component with its vapour, its liquid and free water, or pure water boiling, h(T) and beta(T) jump.
//!   A value inside the jump is met by the lever rule at the jump: the phases either side together, at the jump
//!   temperature (or pressure), with amounts solved from the component balances and the specified value.
//! - **Which solution (D11):** the search starts at the rigorous flash's primary solution for the same
//!   specification (THERMO-DESIGN 8.4, which follows D11), or 298.15 K / 0.1 MPa when it fails, and takes the first
//!   crossing from there. Other solutions are not searched for.

use crate::free_water::{checked_feed, flash_free_water_any_t};
use crate::ph::{EnergySpec, T_MAX, T_MIN};
use crate::{
    FlashDiagnostics, FlashError, FlashOptions, FlashPhase, NO_WATER_NOTE, PtFlash, Route, SaturationOptions,
    flash_p_vf, flash_t_vf, saturation_state,
};
use fs_numerics::{DenseMatrix, RootError, RootTol, brent, lu_solve, math};
use fs_thermo::{CubicPackage, PhaseLabel, RootChoice, ThermoModel};

/// The note of every free-water vapour-fraction result (D114 ruling 1).
pub const FREE_WATER_VF_NOTE: &str = "vapour fraction of the whole stream, free water included (free-water mode, D114)";
/// The note of every free-water vapour-fraction result: one solution only (owner's ruling, D115).
pub const FREE_WATER_VF_OTHERS_NOTE: &str = "free-water mode: other states with this vapour fraction are not searched";
/// Pressure limits of the search at fixed temperature, Pa.
pub const P_MIN: f64 = 1e3;
pub const P_MAX: f64 = 1e9;
/// Factor of the bracketing steps in T, and in P.
const STEP_T: f64 = 1.15;
const STEP_P: f64 = 1.5;
/// The solve narrows T to this, K, and ln P to this.
const TOL_T: f64 = 1e-9;
const TOL_LN_P: f64 = 1e-12;
/// Half-width of the check either side of a jump: K, and in ln P.
const PROBE_T: f64 = 1e-6;
const PROBE_LN_P: f64 = 1e-9;
/// Accepted error in the vapour fraction.
const VF_TOL: f64 = 1e-9;
/// An amount of the lever rule below this (negative) means the specified value is outside the jump.
const AMOUNT_TOL: f64 = 1e-9;

/// What the lever rule at a jump must meet besides the component balances.
#[derive(Debug, Clone, Copy)]
pub(crate) enum LeverSpec {
    Energy(EnergySpec),
    VapourFraction(f64),
}

impl LeverSpec {
    fn name(self) -> &'static str {
        match self {
            Self::Energy(EnergySpec::Enthalpy(_)) => "enthalpy",
            Self::Energy(EnergySpec::Entropy(_)) => "entropy",
            Self::VapourFraction(_) => "vapour fraction",
        }
    }
}

/// The kind of a phase of a free-water result, to pair the phases either side of a jump.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Vapour,
    /// The n-th non-aqueous liquid (by decreasing v / b, as the free-water flash orders them).
    Liquid(usize),
    Aqueous,
}

fn kinds(r: &PtFlash) -> Vec<Kind> {
    let mut n = 0;
    (0..r.phases.len())
        .map(|k| {
            if r.free_water == Some(k) {
                Kind::Aqueous
            } else if r.phases[k].label == PhaseLabel::Vapour {
                Kind::Vapour
            } else {
                n += 1;
                Kind::Liquid(n - 1)
            }
        })
        .collect()
}

/// Owner's ruling D114 item 2: the state at a jump at (t, p), from the free-water states just below (`below`) and
/// just above (`above`) it. The phases of both sides are taken together (a phase on both sides with the mean of
/// its two compositions); at an invariant point their number is the number of components present plus one, so the
/// amounts follow exactly from the component balances and the specified value. Any other count, or a negative
/// amount, is an error, never a silent answer.
pub(crate) fn lever_state(
    pkg: &CubicPackage,
    below: &PtFlash,
    above: &PtFlash,
    t: f64,
    p: f64,
    z: &[f64],
    spec: LeverSpec,
) -> Result<PtFlash, FlashError> {
    let model: &dyn ThermoModel = &pkg.eos;
    let nc = model.n_components();
    let (zn, _) = checked_feed(pkg, z)?;
    let (kb, ka) = (kinds(below), kinds(above));
    // (kind, composition) of the union of the two sides.
    let mut union: Vec<(Kind, Vec<f64>)> = Vec::new();
    for (k, kind) in kb.iter().enumerate() {
        let mut x = below.phases[k].x.clone();
        if let Some(l) = ka.iter().position(|q| q == kind) {
            let xa = &above.phases[l].x;
            let s: f64 = x.iter().zip(xa).map(|(a, b)| 0.5 * (a + b)).sum();
            x = x.iter().zip(xa).map(|(a, b)| 0.5 * (a + b) / s).collect();
        }
        union.push((*kind, x));
    }
    for (l, kind) in ka.iter().enumerate() {
        if !kb.contains(kind) {
            union.push((*kind, above.phases[l].x.clone()));
        }
    }
    let present: Vec<usize> = (0..nc).filter(|&i| zn[i] > 0.0).collect();
    let n = union.len();
    if n != present.len() + 1 {
        return Err(FlashError::NotConverged {
            what: "free-water flash across a jump: the phases either side are not an invariant set (their number is \
                   not the number of components plus one)",
            iterations: 0,
        });
    }
    let mut phases = Vec::with_capacity(n);
    let mut value = Vec::with_capacity(n);
    for (kind, x) in &union {
        let (label, root) = match kind {
            Kind::Vapour => (PhaseLabel::Vapour, RootChoice::Vapour),
            _ => (PhaseLabel::Liquid, RootChoice::Liquid),
        };
        let eval = model.eval(t, p, x, root)?;
        value.push(match spec {
            LeverSpec::Energy(e) => {
                let pp = pkg.phase_props_as(t, p, x, eval.root, label)?;
                match e {
                    EnergySpec::Enthalpy(_) => pp.h,
                    EnergySpec::Entropy(_) => pp.s,
                }
            }
            LeverSpec::VapourFraction(_) => f64::from(u8::from(*kind == Kind::Vapour)),
        });
        phases.push(FlashPhase {
            label,
            fraction: 0.0,
            x: x.clone(),
            eval,
        });
    }
    let mut a = DenseMatrix::zeros(n);
    let mut b = vec![0.0; n];
    for (r, &i) in present.iter().enumerate() {
        for (k, ph) in phases.iter().enumerate() {
            a[(r, k)] = ph.x[i];
        }
        b[r] = zn[i];
    }
    for (k, v) in value.iter().enumerate() {
        a[(n - 1, k)] = *v;
    }
    b[n - 1] = match spec {
        LeverSpec::Energy(e) => match e {
            EnergySpec::Enthalpy(v) | EnergySpec::Entropy(v) => v,
        },
        LeverSpec::VapourFraction(v) => v,
    };
    lu_solve(&mut a, &mut b).map_err(|_| FlashError::NotConverged {
        what: "free-water flash across a jump: singular lever-rule system",
        iterations: 0,
    })?;
    if b.iter().any(|&v| !(v >= -AMOUNT_TOL)) {
        return Err(FlashError::NotConverged {
            what: "free-water flash across a jump: the specified value is outside the jump (a negative amount)",
            iterations: 0,
        });
    }
    for (ph, v) in phases.iter_mut().zip(&b) {
        ph.fraction = v.max(0.0);
    }
    // EOS phases by decreasing v / b (D163), then the aqueous phase; phases with no amount dropped.
    let mut order: Vec<usize> = (0..n)
        .filter(|&k| union[k].0 != Kind::Aqueous && phases[k].fraction > 0.0)
        .collect();
    let loose = |k: usize| crate::pt::looseness(model, &phases[k].eval, &phases[k].x);
    order.sort_by(|&x, &y| loose(y).total_cmp(&loose(x)));
    let aq = (0..n).find(|&k| union[k].0 == Kind::Aqueous && phases[k].fraction > 0.0);
    let mut out: Vec<FlashPhase> = order.iter().map(|&k| phases[k].clone()).collect();
    let free_water = aq.map(|k| {
        out.push(phases[k].clone());
        out.len() - 1
    });
    let beta = out
        .iter()
        .filter(|ph| ph.label == PhaseLabel::Vapour)
        .map(|ph| ph.fraction)
        .sum();
    let mut notes: Vec<String> = Vec::new();
    for note in below.notes.iter().chain(&above.notes) {
        if !notes.contains(note) {
            notes.push(note.clone());
        }
    }
    notes.push(format!(
        "free-water mode: the {} jumps at {t:.6} K, {p:.6e} Pa, where the phases with free water are invariant; \
         phase amounts by the lever rule at the jump (D114)",
        spec.name()
    ));
    Ok(PtFlash {
        t,
        p,
        beta,
        phases: out,
        diagnostics: FlashDiagnostics {
            route: Route::FreeWater,
            ss_iterations: 0,
            dem_extrapolations: 0,
            newton_iterations: 0,
            residual: 0.0,
            dg: 0.0,
            stability: None,
        },
        free_water,
        notes,
    })
}

/// Which variable is solved for: T at fixed P, or P at fixed T (as `u = -ln P`, so the vapour fraction rises
/// with `u` in both).
#[derive(Debug, Clone, Copy)]
enum Var {
    T { p: f64 },
    P { t: f64 },
}

impl Var {
    fn tp(self, u: f64) -> (f64, f64) {
        match self {
            Self::T { p } => (u, p),
            Self::P { t } => (t, math::exp(-u)),
        }
    }
    fn bounds(self) -> (f64, f64) {
        match self {
            Self::T { .. } => (T_MIN, T_MAX),
            Self::P { .. } => (-math::ln(P_MAX), -math::ln(P_MIN)),
        }
    }
    /// The next point of the bracketing, upward or downward in `u`.
    fn step(self, u: f64, up: bool) -> f64 {
        let (lo, hi) = self.bounds();
        match (self, up) {
            (Self::T { .. }, true) => (u * STEP_T).min(hi),
            (Self::T { .. }, false) => (u / STEP_T).max(lo),
            (Self::P { .. }, true) => (u + math::ln(STEP_P)).min(hi),
            (Self::P { .. }, false) => (u - math::ln(STEP_P)).max(lo),
        }
    }
    fn tol(self) -> f64 {
        match self {
            Self::T { .. } => TOL_T,
            Self::P { .. } => TOL_LN_P,
        }
    }
    fn probe(self) -> f64 {
        match self {
            Self::T { .. } => PROBE_T,
            Self::P { .. } => PROBE_LN_P,
        }
    }
    fn what(self) -> &'static str {
        match self {
            Self::T { .. } => "free-water flash at pressure and vapour fraction",
            Self::P { .. } => "free-water flash at temperature and vapour fraction",
        }
    }
}

/// Free-water flash at pressure `p` (Pa) and vapour fraction `vf` of the whole stream (task M4-10, D114): the
/// temperature and the phases. A feed without water: the rigorous flash ([`flash_p_vf`], its primary solution as
/// a PT-flash result) with the no-water note alone (D105).
pub fn flash_p_vf_free_water(
    pkg: &CubicPackage,
    p: f64,
    vf: f64,
    z: &[f64],
    o: &FlashOptions,
) -> Result<PtFlash, FlashError> {
    if !(p.is_finite() && p > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "pressure",
            value: p,
        });
    }
    vf_flash(pkg, Var::T { p }, vf, z, o)
}

/// Free-water flash at temperature `t` (K) and vapour fraction `vf` of the whole stream: the pressure and the
/// phases (as [`flash_p_vf_free_water`]).
pub fn flash_t_vf_free_water(
    pkg: &CubicPackage,
    t: f64,
    vf: f64,
    z: &[f64],
    o: &FlashOptions,
) -> Result<PtFlash, FlashError> {
    if !(t.is_finite() && t > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    vf_flash(pkg, Var::P { t }, vf, z, o)
}

/// The side of a state relative to the specification: the signed error in the vapour fraction between 0 and 1;
/// at 0, +1 with vapour and -1 without; at 1, +1 with one non-aqueous phase alone (whatever its label: it is the
/// gas, owner's ruling D116) and -1 otherwise.
fn side(r: &PtFlash, vf: f64) -> f64 {
    let vapour = r.phases.iter().any(|ph| ph.label == PhaseLabel::Vapour);
    let vapour_only = r.phases.len() == 1 && r.free_water.is_none();
    if vf <= 0.0 {
        if vapour { 1.0 } else { -1.0 }
    } else if vf >= 1.0 {
        if vapour_only { 1.0 } else { -1.0 }
    } else {
        r.beta - vf
    }
}

fn vf_flash(pkg: &CubicPackage, var: Var, vf: f64, z: &[f64], o: &FlashOptions) -> Result<PtFlash, FlashError> {
    if !(0.0..=1.0).contains(&vf) {
        return Err(FlashError::InvalidInput {
            what: "vapour fraction",
            value: vf,
        });
    }
    let (zn, water) = checked_feed(pkg, z)?;
    let eos = &pkg.eos;
    let so = SaturationOptions::default();
    let rigorous = match var {
        Var::T { p } => flash_p_vf(eos, p, vf, &zn, &so),
        Var::P { t } => flash_t_vf(eos, t, vf, &zn, &so),
    };
    if water.is_none() {
        // Owner's ruling D105: the rigorous result with the no-water note alone.
        let mut r = saturation_state(eos, &rigorous?.primary)?;
        r.notes.insert(0, NO_WATER_NOTE.to_string());
        return Ok(r);
    }
    let (lo_b, hi_b) = var.bounds();
    let u0 = match (&rigorous, var) {
        (Ok(s), Var::T { .. }) => s.primary.t,
        (Ok(s), Var::P { .. }) => -math::ln(s.primary.p),
        (Err(_), Var::T { .. }) => 298.15,
        (Err(_), Var::P { .. }) => -math::ln(1e5),
    };
    let u0 = if u0.is_finite() {
        u0.clamp(lo_b, hi_b)
    } else {
        0.5 * (lo_b + hi_b)
    };
    let state = |u: f64| -> Result<PtFlash, FlashError> {
        let (t, p) = var.tp(u);
        flash_free_water_any_t(pkg, t, p, &zn, o)
    };
    let r0 = state(u0)?;
    let s0 = side(&r0, vf);
    if s0 == 0.0 {
        return Ok(finish(r0));
    }
    // Bracket: geometric steps towards the sign change.
    let up = s0 < 0.0;
    let (mut ua, mut ra) = (u0, r0);
    let (lo, hi, r_lo, r_hi) = loop {
        if (up && ua >= hi_b) || (!up && ua <= lo_b) {
            let (t, p) = var.tp(ua);
            return Err(FlashError::SpecNotReachable {
                spec: "vapour fraction",
                value: vf,
                reason: format!(
                    "{}: no state with vapour fraction {vf} up to the search limit ({t} K, {p} Pa)",
                    var.what()
                ),
            });
        }
        let ub = var.step(ua, up);
        let rb = state(ub)?;
        let sb = side(&rb, vf);
        if sb == 0.0 {
            return Ok(finish(rb));
        }
        if (sb > 0.0) != (side(&ra, vf) > 0.0) {
            break if up { (ua, ub, ra, rb) } else { (ub, ua, rb, ra) };
        }
        (ua, ra) = (ub, rb);
    };
    let tol = var.tol();
    if vf <= 0.0 || vf >= 1.0 {
        // The boundary by bisection; the state on the side of the specification.
        let (mut lo, mut hi, mut r_lo, mut r_hi) = (lo, hi, r_lo, r_hi);
        while hi - lo > tol {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            let rm = state(mid)?;
            if side(&rm, vf) > 0.0 {
                (hi, r_hi) = (mid, rm);
            } else {
                (lo, r_lo) = (mid, rm);
            }
        }
        // D115: a boundary only where the number of phases changes. A single phase whose label alone changes
        // (the phase identification parameter of a dense, supercritical-like phase) is no dew or bubble point.
        if !phase_count_changes(&r_lo, &r_hi) {
            let (t, p) = var.tp(0.5 * (lo + hi));
            return Err(FlashError::SpecNotReachable {
                spec: "vapour fraction",
                value: vf,
                reason: format!(
                    "{}: no {} point; at {t:.6} K, {p:.6e} Pa only the phase label changes, not the number of phases",
                    var.what(),
                    if vf <= 0.0 { "bubble" } else { "dew" }
                ),
            });
        }
        if vf <= 0.0 {
            return Ok(finish(r_lo));
        }
        return Ok(finish(as_gas(pkg, r_hi)?));
    }
    let rt = RootTol {
        x_abs: tol,
        x_rel: 0.0,
        f_abs: 0.0,
    };
    let root = brent(|u| state(u).map(|r| side(&r, vf)), lo, hi, rt, 200);
    let u = match root {
        Ok(r) => r.x,
        Err(RootError::Function { error: Some(e), .. }) => return Err(e),
        Err(_) => {
            return Err(FlashError::NotConverged {
                what: "free-water flash at a vapour fraction: the solve",
                iterations: 200,
            });
        }
    };
    let r = state(u)?;
    if (r.beta - vf).abs() <= VF_TOL {
        return Ok(finish(r));
    }
    // A jump of the vapour fraction: the lever rule at it (D114 ruling 2).
    let below = state(u - var.probe())?;
    let above = state(u + var.probe())?;
    if !phase_count_changes(&below, &above) {
        // D115: a jump of the label alone is no jump of the phases.
        return Err(FlashError::NotConverged {
            what: "free-water flash at a vapour fraction: residual above tolerance, no change in the number of phases",
            iterations: 200,
        });
    }
    let (t, p) = var.tp(u);
    Ok(finish(lever_state(
        pkg,
        &below,
        &above,
        t,
        p,
        &zn,
        LeverSpec::VapourFraction(vf),
    )?))
}

/// Relative change of Z above which two paired phases either side of a boundary are different phases. Either side
/// lies within 2e-6 K (or 2e-9 in ln P) of the other, where a continuous phase changes Z by far less.
const Z_JUMP: f64 = 1e-3;

/// Whether the phases change between two states close on either side of a boundary (D115): another number of
/// phases, free water appearing or going, or an EOS phase replaced by another (its Z jumps, as a hydrocarbon
/// liquid becoming vapour at an invariant point). A phase whose label alone flips (the phase identification
/// parameter of a dense, supercritical-like phase) is no change.
fn phase_count_changes(a: &PtFlash, b: &PtFlash) -> bool {
    if a.phases.len() != b.phases.len() || a.free_water.is_some() != b.free_water.is_some() {
        return true;
    }
    let z_of = |r: &PtFlash| -> Vec<f64> {
        let mut z: Vec<f64> = (0..r.phases.len())
            .filter(|&k| r.free_water != Some(k))
            .map(|k| r.phases[k].eval.z)
            .collect();
        z.sort_by(f64::total_cmp);
        z
    };
    z_of(a)
        .iter()
        .zip(z_of(b))
        .any(|(x, y)| (x - y).abs() > Z_JUMP * x.abs().max(y.abs()))
}

/// The note of a VF 1 state whose single phase the phase identification parameter labels liquid (D116).
pub const DENSE_GAS_NOTE: &str = "vapour fraction 1: the single phase is reported as vapour (the gas at its dew \
                                  point, as the saturation flashes do, D73); its phase-identification label is \
                                  liquid (dense phase, owner's ruling D116)";

/// Owner's ruling D116: at VF 1 the single non-aqueous phase is the gas, whatever its label, and is reported as
/// vapour (as `saturation_state` does, D73): on the vapour root, with vapour fraction 1 and, where the label was
/// liquid, [`DENSE_GAS_NOTE`].
fn as_gas(pkg: &CubicPackage, mut r: PtFlash) -> Result<PtFlash, FlashError> {
    let model: &dyn ThermoModel = &pkg.eos;
    let [ph] = r.phases.as_mut_slice() else {
        return Ok(r);
    };
    if ph.label != PhaseLabel::Vapour {
        ph.eval = model.eval(r.t, r.p, &ph.x, RootChoice::Vapour)?;
        ph.label = PhaseLabel::Vapour;
        r.notes.push(DENSE_GAS_NOTE.to_string());
    }
    r.beta = 1.0;
    Ok(r)
}

fn finish(mut r: PtFlash) -> PtFlash {
    r.notes.push(FREE_WATER_VF_NOTE.to_string());
    r.notes.push(FREE_WATER_VF_OTHERS_NOTE.to_string());
    r
}
