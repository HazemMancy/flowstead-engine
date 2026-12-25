//! Whether a dense fluid is a gas or a liquid: above or below the critical temperature of its own composition (D163,
//! D170).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::FlashError;
use crate::envelope::{cubic_form, eigen_near_zero, hessian};
use fs_numerics::{DenseMatrix, cholesky_solve, consts::R, math};
use fs_thermo::{PhaseDerivs, PhaseEval, PhaseLabel, RootChoice, ThermoError, ThermoModel};

/// Factor of the volume between the points of the expansion.
const EXPANSION_STEP: f64 = 1.05;

/// What a fluid does when it is expanded at constant temperature from its volume to its limit of stability.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Expansion {
    /// It starts to boil: the new phase is the looser one. Below the critical temperature: a liquid.
    Boils,
    /// It starts to condense: the new phase is the tighter one. Above the critical temperature: a gas.
    Condenses,
    /// It stays one phase down to the ideal gas: a gas.
    Stable,
    /// The state itself is past its limit of stability: no phase.
    Unstable,
}

/// Expand the fluid `z` at `t` (K) from the volume `v` (m3/mol, of the equation of state) until the scaled Hessian of the
/// Helmholtz energy stops being positive definite. There the cubic form of Heidemann and Khalil's criticality conditions
/// tells towards which side the new phase lies; it is 0 at a critical point, so the answer changes exactly at the
/// critical temperature, which need not be found, nor exist. An error: the model failed, or has no F(T, V, n); for such a
/// model [`expansion_at_pressure`].
pub fn expansion(model: &dyn ThermoModel, z: &[f64], t: f64, v: f64) -> Result<Expansion, FlashError> {
    Ok(limit_on_expansion(model, z, t, v)?.0)
}

/// [`expansion`], with the volume of the limit of stability (that of the ideal-gas end when there is none).
fn limit_on_expansion(model: &dyn ThermoModel, z: &[f64], t: f64, v: f64) -> Result<(Expansion, f64), FlashError> {
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|x| x / sum).collect();
    let idx: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let stable = |v: f64| -> Result<bool, FlashError> {
        let mut h = hessian(model, t, v, &z, &idx)?;
        Ok(cholesky_solve(&mut h, &mut vec![0.0; idx.len()]).is_ok())
    };
    if !stable(v)? {
        return Ok((Expansion::Unstable, v));
    }
    // Past 100 covolumes the attraction is a few hundredths of what a phase split needs.
    let end = 100.0 * model.covolume(&z);
    let mut inside = v;
    let mut outside = loop {
        let next = inside * EXPANSION_STEP;
        if next > end {
            return Ok((Expansion::Stable, inside));
        }
        if !stable(next)? {
            break next;
        }
        inside = next;
    };
    while outside - inside > 1e-13 * outside {
        let m = 0.5 * (inside + outside);
        if m <= inside || m >= outside {
            break;
        }
        if stable(m)? {
            inside = m;
        } else {
            outside = m;
        }
    }
    let what = if cubic_form(model, t, inside, &z, &idx).ok_or(NO_DIRECTION)? > 0.0 {
        Expansion::Boils
    } else {
        Expansion::Condenses
    };
    Ok((what, inside))
}

/// The nearest critical temperature of `z` below `t`, K: of a fluid that does not boil at `t`. Going down in temperature the
/// first at which it boils lies just below a critical point, which is then solved exactly by Heidemann and Khalil's
/// conditions from there. `None`: it boils at no temperature above 10 K, or the change is a jump of the limit of stability
/// to another branch and not a critical point. An error: the model failed on the way.
pub fn critical_temperature_below(model: &dyn ThermoModel, z: &[f64], t: f64) -> Result<Option<f64>, FlashError> {
    let dense = model.covolume(z) / 0.95;
    let boils = |t: f64| Ok(limit_on_expansion(model, z, t, dense)?.0 == Expansion::Boils);
    let near = |below: f64| -> Result<Option<f64>, FlashError> {
        let (_, v) = limit_on_expansion(model, z, below, dense)?;
        Ok(crate::critical_point_near(model, z, below, v)
            .map(|c| c.t)
            .filter(|tc| (tc / below - 1.0).abs() < 0.01))
    };
    let Some((above, below)) = first_boiling(boils, t, 1.001)? else {
        return Ok(None);
    };
    if let Some(tc) = near(below)? {
        return Ok(Some(tc));
    }
    // An isotherm flatter than a cubic's, as GERG-2008's: 0.1 % below the critical temperature the limit of stability lies
    // farther in volume than `critical_point_near` looks. Closer to it, it does not.
    let (_, below) = close_in(boils, above, below, 1.0 + 1e-7)?;
    near(below)
}

/// Going down from `t`, at which a fluid does not boil, the first temperature at which it does: just (above, below) it,
/// their ratio at most `ratio`. `None`: at none above 10 K.
fn first_boiling(
    boils: impl Fn(f64) -> Result<bool, FlashError>,
    t: f64,
    ratio: f64,
) -> Result<Option<(f64, f64)>, FlashError> {
    let (mut above, mut below) = (t, t / 1.1);
    while !boils(below)? {
        above = below;
        below /= 1.1;
        if below < 10.0 {
            return Ok(None);
        }
    }
    close_in(boils, above, below, ratio).map(Some)
}

/// The bracket (above, below) of [`first_boiling`] bisected to `ratio`.
fn close_in(
    boils: impl Fn(f64) -> Result<bool, FlashError>,
    mut above: f64,
    mut below: f64,
    ratio: f64,
) -> Result<(f64, f64), FlashError> {
    while above / below > ratio {
        let m = 0.5 * (above + below);
        if boils(m)? {
            below = m;
        } else {
            above = m;
        }
    }
    Ok((above, below))
}

/// What a dense fluid is, by its critical temperature (D170).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DenseFluid {
    /// Above its critical temperature.
    Gas,
    /// Below its critical temperature.
    Liquid,
    /// It does not boil on expansion, but it is below the mole-fraction average of its critical temperatures and has no
    /// critical point to tell by. Named a liquid: a cold liquid can drop a heavy second liquid before it boils.
    NoCriticalPoint,
    /// As `NoCriticalPoint`, but whether there is a critical point is not known: the model failed in the search (D231). Of
    /// the cubic models seen with helium and with hydrogen-rich gas near 55 K: the search starts below their covolume.
    CriticalPointUnknown,
    /// Past its limit of stability: no phase. The callers count it as a liquid (D231).
    Unstable,
}

/// Name a dense fluid of composition `x` at `t` (K) and volume `v` (m3/mol, of the equation of state). It is a gas if it does
/// not boil on [`expansion`] and is above the mole-fraction average of its critical temperatures or above an exact critical
/// temperature ([`critical_temperature_below`]), which is computed only where the name depends on it, below the average.
/// An error: the expansion failed, with the state and the model's reason.
pub fn dense_fluid(model: &dyn ThermoModel, x: &[f64], t: f64, v: f64) -> Result<DenseFluid, FlashError> {
    match expansion(model, x, t, v).map_err(|e| undecided(x, t, &format!("{v:e} m3/mol"), &e))? {
        Expansion::Boils => return Ok(DenseFluid::Liquid),
        Expansion::Unstable => return Ok(DenseFluid::Unstable),
        Expansion::Condenses | Expansion::Stable => {}
    }
    if t > average_critical_temperature(model, x) {
        return Ok(DenseFluid::Gas);
    }
    Ok(match critical_temperature_below(model, x, t) {
        Ok(Some(_)) => DenseFluid::Gas,
        Ok(None) => DenseFluid::NoCriticalPoint,
        Err(_) => DenseFluid::CriticalPointUnknown,
    })
}

fn average_critical_temperature(model: &dyn ThermoModel, x: &[f64]) -> f64 {
    let sum: f64 = x.iter().sum();
    (0..x.len()).map(|i| x[i] / sum * model.critical(i).tc).sum()
}

const NO_DIRECTION: FlashError = FlashError::NotConverged {
    what: "eigenvector at the limit of stability",
    iterations: 200,
};

/// No name, and why: the state and the model's own words (those of a package name it).
fn undecided(x: &[f64], t: f64, at: &str, e: &FlashError) -> FlashError {
    FlashError::Refused {
        reason: format!(
            "whether the phase at {t} K, {at} is a gas or a liquid could not be decided; mole fractions {x:?}. The model: {e}"
        ),
    }
}

/// One state on an isotherm: the model at (T, P) on the root followed.
#[derive(Debug, Clone)]
struct PathPoint {
    p: f64,
    v: f64,
    root: RootChoice,
    derivs: PhaseDerivs,
}

/// The fluid `z` (normalised, `idx` the components present) at one temperature, followed at falling pressure by ln phi
/// alone, for a model without F(T, V, n).
struct Isotherm<'a> {
    model: &'a dyn ThermoModel,
    z: &'a [f64],
    idx: &'a [usize],
    t: f64,
}

/// Where a path ends.
struct PathEnd {
    what: Expansion,
    v: f64,
    /// Whether it boils only because no pressure was left before any limit.
    spent: bool,
}

/// Largest ratio of the volumes of two neighbouring points of a path; past it the root is another branch.
const PATH_STEP_MAX: f64 = 1.12;
/// A fluid still this dense, by Z, has no pressure left to lose: it is a liquid that boils below any pressure.
const Z_NO_PRESSURE: f64 = 1e-3;
/// Where no root continues a branch, how far below in pressure the model is asked again, relative.
const PAST_THE_END: [f64; 5] = [1e-9, 1e-6, 1e-4, 1e-3, 1e-2];

impl Isotherm<'_> {
    fn at(&self, p: f64, z: &[f64], root: RootChoice) -> Result<PathPoint, ThermoError> {
        let (e, derivs) = self.model.eval_with_derivs(self.t, p, z, root)?;
        if !(e.v.is_finite() && e.v > 0.0 && derivs.dv_dp.is_finite()) {
            return Err(ThermoError::NoRoot { t: self.t, p });
        }
        Ok(PathPoint {
            p,
            v: e.v,
            root,
            derivs,
        })
    }

    /// The state at the lower pressure `p` on the branch of `from`; `None` when no root continues it.
    fn next(&self, from: &PathPoint, p: f64) -> Option<PathPoint> {
        // Never the root of lowest Gibbs energy: it changes to the gas while the liquid goes on.
        let (first, other) = match from.root {
            RootChoice::Vapour => (RootChoice::Vapour, RootChoice::Liquid),
            _ => (RootChoice::Liquid, RootChoice::Vapour),
        };
        [first, other]
            .into_iter()
            .filter_map(|r| self.at(p, self.z, r).ok())
            .find(|q| q.v * PATH_STEP_MAX > from.v && q.v < from.v * PATH_STEP_MAX)
    }

    /// Whether `B_ij = delta_ij + sqrt(z_i z_j) n d(ln phi_i) / dn_j` at T, P is positive definite. It stops being so
    /// where the Hessian of F at T, V does; along `sqrt(z)` it is 1.
    fn stable(&self, q: &PathPoint) -> bool {
        let m = self.idx.len();
        cholesky_solve(&mut self.matrix(q), &mut vec![0.0; m]).is_ok()
    }

    fn matrix(&self, q: &PathPoint) -> DenseMatrix {
        let mut b = DenseMatrix::identity(self.idx.len());
        for (a, &i) in self.idx.iter().enumerate() {
            for (c, &j) in self.idx.iter().enumerate() {
                b[(a, c)] += (self.z[i] * self.z[j]).sqrt() * q.derivs.dlnphi_dn[(i, j)];
            }
        }
        b
    }

    /// From `q` to the limit of stability, to the ideal gas, or to no pressure at all; and the volume there.
    fn expand(&self, mut q: PathPoint) -> Result<PathEnd, FlashError> {
        if !self.stable(&q) {
            return Ok(PathEnd {
                what: Expansion::Unstable,
                v: q.v,
                spent: false,
            });
        }
        let ends = |what, q: &PathPoint, spent| PathEnd { what, v: q.v, spent };
        let end = 100.0 * self.model.covolume(self.z);
        loop {
            if q.v > end {
                return Ok(ends(Expansion::Stable, &q, false));
            }
            if q.p * q.v < Z_NO_PRESSURE * R * self.t {
                return Ok(ends(Expansion::Boils, &q, true));
            }
            // A step of the volume as in `limit_on_expansion`, by its slope; a stiff liquid halves its pressure.
            let mut p = (q.p - (EXPANSION_STEP - 1.0) * q.v / q.derivs.dv_dp.abs()).max(0.5 * q.p);
            // The pressure that failed last, and whether the branch goes on there (then it is past the limit for good).
            let mut failed: Option<(f64, bool)> = None;
            loop {
                match self.next(&q, p) {
                    Some(n) if self.stable(&n) => {
                        q = n;
                        match failed {
                            None => break,
                            // Too far to follow the branch from the last state; perhaps not from this one.
                            Some((low, false)) if p > low => p = low,
                            Some((_, false)) => break,
                            Some((low, true)) => p = 0.5 * (low + q.p),
                        }
                    }
                    n => {
                        failed = Some((p, n.is_some()));
                        p = 0.5 * (p + q.p);
                    }
                }
                if let Some((low, goes_on)) = failed
                    && q.p - low <= 1e-12 * q.p
                {
                    if goes_on {
                        return Ok(ends(self.side(&q)?, &q, false));
                    }
                    let Some(n) = self.past_a_gap(&q)? else {
                        return Ok(ends(Expansion::Boils, &q, false));
                    };
                    if !self.stable(&n) {
                        return Ok(ends(self.side(&q)?, &q, false));
                    }
                    q = n;
                    break;
                }
            }
        }
    }

    /// No root continues the branch of `q`. `None`: it ends, and only a looser root is left; at falling pressure only a
    /// liquid ends so. A state: the model had no answer in a narrow gap, and the branch goes on below it.
    fn past_a_gap(&self, q: &PathPoint) -> Result<Option<PathPoint>, ThermoError> {
        let mut last = ThermoError::NoRoot { t: self.t, p: q.p };
        for d in PAST_THE_END {
            match self.at(q.p * (1.0 - d), self.z, RootChoice::Vapour) {
                Ok(n) if n.v > q.v * PATH_STEP_MAX => return Ok(None),
                Ok(n) if n.v * PATH_STEP_MAX > q.v => return Ok(Some(n)),
                Ok(_) => {}
                Err(e) => last = e,
            }
        }
        Err(last)
    }

    /// At the limit of stability `q`: towards which side the new phase lies, by the cubic form along the eigenvector.
    fn side(&self, q: &PathPoint) -> Result<Expansion, FlashError> {
        let n = self.z.len();
        let (_, u) = eigen_near_zero(&self.matrix(q)).ok_or(NO_DIRECTION)?;
        let mut dn = vec![0.0; n];
        for (a, &i) in self.idx.iter().enumerate() {
            dn[i] = self.z[i].sqrt() * u[a];
        }
        // Towards the tighter packing: d ln b - d ln v along the eigenvector, with b as Tc / Pc and the partial volumes
        // (R T / P) (1 + P d(ln phi_i) / dP).
        let size = |i: usize| self.model.critical(i).tc / self.model.critical(i).pc;
        let b: f64 = self.idx.iter().map(|&i| self.z[i] * size(i)).sum();
        let tighter: f64 = self
            .idx
            .iter()
            .map(|&i| dn[i] * (size(i) / b - R * self.t / (q.p * q.v) * (1.0 + q.p * q.derivs.dlnphi_dp[i])))
            .sum();
        if tighter < 0.0 {
            dn.iter_mut().for_each(|d| *d = -*d);
        }
        let largest = self.idx.iter().map(|&i| (dn[i] / self.z[i]).abs()).fold(0.0, f64::max);
        // `None`: the branch ends before the composition moved by `s`.
        let quad = |s: f64| -> Result<Option<f64>, ThermoError> {
            let z: Vec<f64> = self.z.iter().zip(&dn).map(|(z, d)| z + s * d).collect();
            let sum: f64 = z.iter().sum();
            let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
            let near = |e: &PathPoint| e.v > q.v / PATH_STEP_MAX && e.v < q.v * PATH_STEP_MAX;
            let mut e = self.at(q.p, &z, RootChoice::Liquid)?;
            if !near(&e) {
                e = self.at(q.p, &z, RootChoice::Vapour)?;
                if !near(&e) {
                    return Ok(None);
                }
            }
            let mut sum = 0.0;
            for &i in self.idx {
                sum += dn[i] * dn[i] / z[i];
                for &j in self.idx {
                    sum += dn[i] * e.derivs.dlnphi_dn[(i, j)] * dn[j];
                }
            }
            Ok(Some(sum))
        };
        // The largest relative change of a mole number: 1e-4, as in `cubic_form`.
        let eps = 1e-4 / largest;
        Ok(match (quad(eps)?, quad(-eps)?) {
            (Some(a), Some(b)) if a <= b => Expansion::Condenses,
            // Also where a branch ends beside this composition: only a liquid's does.
            _ => Expansion::Boils,
        })
    }
}

/// [`expansion`] by ln phi at T and P alone, from pressure `p` on the root `root`, for any model.
pub fn expansion_at_pressure(
    model: &dyn ThermoModel,
    z: &[f64],
    t: f64,
    p: f64,
    root: RootChoice,
) -> Result<Expansion, FlashError> {
    Ok(limit_at_pressure(model, z, t, p, root)?.what)
}

fn limit_at_pressure(
    model: &dyn ThermoModel,
    z: &[f64],
    t: f64,
    p: f64,
    root: RootChoice,
) -> Result<PathEnd, FlashError> {
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|x| x / sum).collect();
    let idx: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let line = Isotherm {
        model,
        z: &z,
        idx: &idx,
        t,
    };
    let q = line.at(p, &z, root)?;
    line.expand(q)
}

/// [`critical_temperature_below`] for a model without F(T, V, n): cooled at a pressure where the fluid is dense, the first
/// temperature at which it boils, if the limit of stability goes over it without a jump.
fn critical_temperature_below_at_pressure(
    model: &dyn ThermoModel,
    z: &[f64],
    t: f64,
    p: f64,
) -> Result<Option<f64>, FlashError> {
    let sum: f64 = z.iter().sum();
    let pc: f64 = (0..z.len()).map(|i| z[i] / sum * model.critical(i).pc).sum();
    let p = p.max(10.0 * pc);
    let limit = |t: f64| limit_at_pressure(model, z, t, p, RootChoice::MinGibbs);
    let boils = |t: f64| Ok(limit(t)?.what == Expansion::Boils);
    let Some((above, below)) = first_boiling(boils, t, 1.001)? else {
        return Ok(None);
    };
    // Below a critical point it boils at some pressure. Here its limit went below no pressure at all, and whatever happens
    // there is no critical point (`critical_point_near` asks for a positive pressure too).
    if limit(below)?.spent {
        return Ok(None);
    }
    let (above, below) = close_in(boils, above, below, 1.0 + 1e-7)?;
    let (over, under) = (limit(above)?, limit(below)?);
    let continuous = over.what == Expansion::Stable || (over.v / under.v - 1.0).abs() < 0.05;
    Ok(continuous.then_some(below))
}

/// [`dense_fluid`] by ln phi at T and P alone, for a model without F(T, V, n) (D231); a gas that stays one phase down to
/// the ideal gas needs no critical temperature.
pub fn dense_fluid_at_pressure(
    model: &dyn ThermoModel,
    x: &[f64],
    t: f64,
    p: f64,
    root: RootChoice,
) -> Result<DenseFluid, FlashError> {
    let failed = |e: FlashError| undecided(x, t, &format!("{p} Pa"), &e);
    Ok(match expansion_at_pressure(model, x, t, p, root).map_err(failed)? {
        Expansion::Boils => DenseFluid::Liquid,
        Expansion::Unstable => DenseFluid::Unstable,
        Expansion::Stable => DenseFluid::Gas,
        Expansion::Condenses if t > average_critical_temperature(model, x) => DenseFluid::Gas,
        Expansion::Condenses => match critical_temperature_below_at_pressure(model, x, t, p) {
            Ok(Some(_)) => DenseFluid::Gas,
            Ok(None) => DenseFluid::NoCriticalPoint,
            Err(_) => DenseFluid::CriticalPointUnknown,
        },
    })
}

/// What a phase of an equilibrium or a single phase is: a gas by its roots or the phase identification parameter
/// (THERMO-DESIGN 4.5, rules 1 and 2; D91), else by [`dense_fluid`] (D163, D170). A model without F(T, V, n) at the state
/// has no phase identification parameter either: where it has one root, [`dense_fluid_at_pressure`] decides alone (D231).
/// Never silent: what cannot be decided is an error or a [`DenseFluid`] that says so.
pub fn name_phase(
    model: &dyn ThermoModel,
    t: f64,
    p: f64,
    x: &[f64],
    eval: &PhaseEval,
) -> Result<DenseFluid, FlashError> {
    let has_f = model.helmholtz(t, eval.v, x).is_ok();
    if !has_f && eval.n_roots == 1 {
        return dense_fluid_at_pressure(model, x, t, p, eval.root);
    }
    let label = model.label(t, p, x, eval.root);
    match label.map_err(|e| undecided(x, t, &format!("{p} Pa"), &FlashError::Thermo(e)))? {
        PhaseLabel::Vapour => Ok(DenseFluid::Gas),
        PhaseLabel::Liquid if has_f => dense_fluid(model, x, t, eval.v),
        PhaseLabel::Liquid => Ok(DenseFluid::Liquid),
    }
}

/// Start of the warning a flash or a stream gives where a name could not be decided (D231); [`is_undecided_warning`] knows
/// it by it.
const UNDECIDED_WARNING: &str = "gas or liquid could not be decided";

/// Whether a note of a flash or a stream is that warning, for the level the caller gives it.
pub fn is_undecided_warning(note: &str) -> bool {
    note.starts_with(UNDECIDED_WARNING)
}

/// What `name` ([`dense_fluid`] or [`name_phase`] of the phase `x` at `t`, `p`, on `eval`) means for a flash or a stream,
/// which must go on without an answer too: the name to use, and a warning where the search failed. A model with
/// F(T, V, n) keeps the name it had before D231, a liquid; one without is named by the mole-fraction average of its
/// critical temperatures. An error only without such a temperature.
pub(crate) fn name_or_warn(
    model: &dyn ThermoModel,
    t: f64,
    p: f64,
    x: &[f64],
    v: f64,
    name: Result<DenseFluid, FlashError>,
) -> Result<(DenseFluid, Option<String>), FlashError> {
    let (before, why) = match &name {
        Ok(DenseFluid::Unstable) => (
            DenseFluid::Liquid,
            "at this state it would split into two phases by itself",
        ),
        Ok(DenseFluid::CriticalPointUnknown) => (
            DenseFluid::NoCriticalPoint,
            "the equation of state gives no answer at a state needed to find its critical temperature",
        ),
        Err(_) => (
            DenseFluid::Liquid,
            "the equation of state gives no answer at a state the test needs",
        ),
        Ok(name) => return Ok((*name, None)),
    };
    let (name, basis) = if model.helmholtz(t, v, x).is_ok() {
        (before, "a liquid".to_string())
    } else {
        let average = average_critical_temperature(model, x);
        if !(average.is_finite() && average > 0.0) {
            let e = name.err().unwrap_or_else(|| FlashError::Refused { reason: why.into() });
            return Err(undecided(x, t, &format!("{p} Pa"), &e));
        }
        let (name, word) = if t > average {
            (DenseFluid::Gas, "a gas, being above")
        } else {
            (DenseFluid::Liquid, "a liquid, being below")
        };
        (
            name,
            format!("{word} the average critical temperature of its compounds, {average:.1} K"),
        )
    };
    Ok((
        name,
        Some(format!(
            "{UNDECIDED_WARNING} for the phase at {t:.2} K, {}: {why}. It is counted as {basis} (D231)",
            bar(p)
        )),
    ))
}

/// A pressure in Pa as bar with three figures: "3 bar", "0.0123 bar", "1234 bar".
fn bar(p: f64) -> String {
    let p = p / 1e5;
    let decimals = if p > 0.0 {
        (2.0 - math::log10(p).floor()).clamp(0.0, 12.0) as usize
    } else {
        0
    };
    let text = format!("{p:.decimals$}");
    let text = if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.')
    } else {
        &text
    };
    format!("{text} bar")
}

#[cfg(test)]
mod tests {
    use super::*;
    use fs_components::{ComponentSet, Database};
    use fs_thermo::lkp::LkpEos;
    use fs_thermo::{Critical, Helmholtz, PressureEval, Residual};

    /// Fails always; with or without critical temperatures.
    struct Broken {
        tc: f64,
    }

    const E: ThermoError = ThermoError::InvalidInput {
        what: "answer: the broken test model",
        value: 0.0,
    };

    impl ThermoModel for Broken {
        fn n_components(&self) -> usize {
            1
        }
        fn critical(&self, _: usize) -> Critical {
            Critical {
                tc: self.tc,
                pc: 1e6,
                omega: 0.0,
            }
        }
        fn eval(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<PhaseEval, ThermoError> {
            Err(E)
        }
        fn eval_with_derivs(
            &self,
            _: f64,
            _: f64,
            _: &[f64],
            _: RootChoice,
        ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
            Err(E)
        }
        fn residual(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<Residual, ThermoError> {
            Err(E)
        }
        fn pressure(&self, _: f64, _: f64, _: &[f64]) -> Result<PressureEval, ThermoError> {
            Err(E)
        }
        fn helmholtz(&self, _: f64, _: f64, _: &[f64]) -> Result<Helmholtz, ThermoError> {
            Err(E)
        }
        fn covolume(&self, _: &[f64]) -> f64 {
            1e-5
        }
        fn label(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<PhaseLabel, ThermoError> {
            Err(E)
        }
    }

    /// Where the search fails too, a model without F(T, V, n) is named by its average critical temperature, with a warning;
    /// without such a temperature the model's error comes through.
    #[test]
    fn without_f_the_average_critical_temperature_is_the_last_resort() {
        let eval = PhaseEval {
            z: 0.5,
            v: 1e-4,
            ln_phi: vec![0.0],
            n_roots: 1,
            root: RootChoice::MinGibbs,
        };
        let named = |m: &Broken, t: f64| {
            let name = name_phase(m, t, 1e6, &[1.0], &eval);
            assert!(name.is_err());
            name_or_warn(m, t, 1e6, &[1.0], eval.v, name)
        };
        let m = Broken { tc: 200.0 };
        for (t, want) in [(150.0, DenseFluid::Liquid), (250.0, DenseFluid::Gas)] {
            let (name, warning) = named(&m, t).unwrap();
            let warning = warning.unwrap();
            assert_eq!(name, want);
            assert!(is_undecided_warning(&warning), "{warning}");
            assert!(
                warning.contains(&format!("{t:.2} K, 10 bar: ")) && warning.contains("200.0 K"),
                "{warning}"
            );
        }
        let e = named(&Broken { tc: f64::NAN }, 250.0).unwrap_err().to_string();
        assert!(e.contains("250 K") && e.contains("the broken test model"), "{e}");
    }

    #[test]
    fn pressures_in_bar() {
        for (p, text) in [
            (3e5, "3 bar"),
            (5e6, "50 bar"),
            (1.2345e3, "0.0123 bar"),
            (1.23456e8, "1235 bar"),
            (0.0, "0 bar"),
        ] {
            assert_eq!(bar(p), text);
        }
    }

    /// Neither of the two answers that are no name passes without a word for Lee-Kesler-Plocker.
    #[test]
    fn lee_kesler_plocker_is_never_silent() {
        let set = ComponentSet::from_names(Database::builtin(), &["Methane", "Propane"]).unwrap();
        let m = LkpEos::from_set(&set).unwrap();
        for answer in [DenseFluid::Unstable, DenseFluid::CriticalPointUnknown] {
            for (t, want) in [(200.0, DenseFluid::Liquid), (400.0, DenseFluid::Gas)] {
                let (name, warning) = name_or_warn(&m, t, 1e7, &[0.5, 0.5], 1e-4, Ok(answer)).unwrap();
                assert!(name == want && warning.is_some(), "{answer:?} {t}");
            }
        }
    }
}
