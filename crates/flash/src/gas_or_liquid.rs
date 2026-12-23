//! Whether a dense fluid is a gas or a liquid: above or below the critical temperature of its own composition (D163,
//! D170).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::FlashError;
use crate::envelope::{cubic_form, hessian};
use fs_numerics::cholesky_solve;
use fs_thermo::{PhaseEval, PhaseLabel, ThermoModel};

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
}

/// Expand the fluid `z` at `t` (K) from the volume `v` (m3/mol, of the equation of state) until the scaled Hessian of the
/// Helmholtz energy stops being positive definite. There the cubic form of Heidemann and Khalil's criticality conditions
/// tells towards which side the new phase lies; it is 0 at a critical point, so the answer changes exactly at the
/// critical temperature, which need not be found, nor exist. `None`: the state itself is unstable, or the model failed.
pub fn expansion(model: &dyn ThermoModel, z: &[f64], t: f64, v: f64) -> Option<Expansion> {
    limit_on_expansion(model, z, t, v).map(|(what, _)| what)
}

/// [`expansion`], with the volume of the limit of stability (that of the ideal-gas end when there is none).
fn limit_on_expansion(model: &dyn ThermoModel, z: &[f64], t: f64, v: f64) -> Option<(Expansion, f64)> {
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|x| x / sum).collect();
    let idx: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let stable = |v: f64| -> Option<bool> {
        let mut h = hessian(model, t, v, &z, &idx).ok()?;
        Some(cholesky_solve(&mut h, &mut vec![0.0; idx.len()]).is_ok())
    };
    if !stable(v)? {
        return None;
    }
    // Past 100 covolumes the attraction is a few hundredths of what a phase split needs.
    let end = 100.0 * model.covolume(&z);
    let mut inside = v;
    let mut outside = loop {
        let next = inside * EXPANSION_STEP;
        if next > end {
            return Some((Expansion::Stable, inside));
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
    let what = if cubic_form(model, t, inside, &z, &idx)? > 0.0 {
        Expansion::Boils
    } else {
        Expansion::Condenses
    };
    Some((what, inside))
}

/// The nearest critical temperature of `z` below `t`, K: of a fluid that does not boil at `t`. Going down in temperature the
/// first at which it boils lies just below a critical point, which is then solved exactly by Heidemann and Khalil's
/// conditions from there. `None`: it boils at no temperature above 10 K, or the change is a jump of the limit of stability
/// to another branch and not a critical point.
pub fn critical_temperature_below(model: &dyn ThermoModel, z: &[f64], t: f64) -> Option<f64> {
    let dense = model.covolume(z) / 0.95;
    let boils = |t: f64| matches!(limit_on_expansion(model, z, t, dense), Some((Expansion::Boils, _)));
    let (mut above, mut below) = (t, t / 1.1);
    while !boils(below) {
        above = below;
        below /= 1.1;
        if below < 10.0 {
            return None;
        }
    }
    // To a tenth of a per cent: a start for the exact solution.
    while above / below > 1.001 {
        let m = 0.5 * (above + below);
        if boils(m) {
            below = m;
        } else {
            above = m;
        }
    }
    let (_, v) = limit_on_expansion(model, z, below, dense)?;
    crate::critical_point_near(model, z, below, v)
        .map(|c| c.t)
        .filter(|tc| (tc / below - 1.0).abs() < 0.01)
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
}

/// Name a dense fluid of composition `x` at `t` (K) and volume `v` (m3/mol, of the equation of state). It is a gas if it does
/// not boil on [`expansion`] and is above the mole-fraction average of its critical temperatures or above an exact critical
/// temperature ([`critical_temperature_below`]), which is computed only where the name depends on it, below the average.
pub fn dense_fluid(model: &dyn ThermoModel, x: &[f64], t: f64, v: f64) -> DenseFluid {
    if !matches!(
        expansion(model, x, t, v),
        Some(Expansion::Condenses | Expansion::Stable)
    ) {
        return DenseFluid::Liquid;
    }
    let sum: f64 = x.iter().sum();
    let average: f64 = (0..x.len()).map(|i| x[i] / sum * model.critical(i).tc).sum();
    if t > average {
        return DenseFluid::Gas;
    }
    if critical_temperature_below(model, x, t).is_some() {
        DenseFluid::Gas
    } else {
        DenseFluid::NoCriticalPoint
    }
}

/// What a phase of an equilibrium or a single phase is: a gas by its roots or the phase identification parameter
/// (THERMO-DESIGN 4.5, rules 1 and 2; D91), else by [`dense_fluid`] (D163, D170).
pub fn name_phase(
    model: &dyn ThermoModel,
    t: f64,
    p: f64,
    x: &[f64],
    eval: &PhaseEval,
) -> Result<DenseFluid, FlashError> {
    if model.label(t, p, x, eval.root)? == PhaseLabel::Vapour {
        return Ok(DenseFluid::Gas);
    }
    Ok(dense_fluid(model, x, t, eval.v))
}
