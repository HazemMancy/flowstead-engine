//! How liquid-like a dense fluid is, for the transport properties (D171).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The mixture is taken as one fluid with its own `a(T)` and `b`. Its critical temperature is where `a / (b R T)` equals
//! `Omega_a / Omega_b`; the saturated liquid at 0.90 of it follows from equal fugacity of that one fluid, a function of
//! the single number `a / (b R T)`. Exact for a pure component, smooth in composition, no flash. These are not the
//! critical point and the bubble point of the mixture, and nothing but the weight uses them (names: D170).

use crate::CubicEos;
use crate::density::critical_volume_ratio;
use fs_numerics::{consts::R, math};

/// Fraction of the one-fluid critical temperature whose saturated liquid is the liquid end of the weight.
pub const LIQUID_END_TR: f64 = 0.90;

/// Critical temperature, K, of the mixture as one fluid. `None` when the attraction is not positive or the search fails.
pub fn one_fluid_critical_temperature(eos: &CubicEos, x: &[f64]) -> Option<f64> {
    let (_, _, omega_a, omega_b) = eos.config().family.constants();
    let target = omega_a / omega_b;
    let mut t: f64 = x.iter().enumerate().map(|(i, x)| x * eos.constants(i).tc).sum();
    for _ in 0..60 {
        let m = eos.mixture(t, x);
        if !(m.a > 0.0 && m.b > 0.0 && t > 0.0) {
            return None;
        }
        // d ln(a / T) / dT, negative: the attraction falls with T.
        let slope = m.da_dt / m.a - 1.0 / t;
        let step = -math::ln(m.a / (m.b * R * t * target)) / slope;
        if !step.is_finite() {
            return None;
        }
        let next = t + step.clamp(-0.5 * t, t);
        if (next - t).abs() <= 1e-12 * t {
            return Some(next);
        }
        t = next;
    }
    None
}

/// `v / b` of the saturated liquid of one fluid with `a / (b R T) = theta`, above the critical value, by equal fugacity.
fn saturated_liquid_ratio((d1, d2): (f64, f64), theta: f64, critical_ratio: f64) -> Option<f64> {
    // In u = b / v: b P / (R T) and its slope. At the critical volume the slope is negative below the critical temperature,
    // so one spinodal lies on each side of it.
    let pi = |u: f64| u / (1.0 - u) - theta * u * u / ((1.0 + d1 * u) * (1.0 + d2 * u));
    let slope = |u: f64| {
        let q = (1.0 + d1 * u) * (1.0 + d2 * u);
        1.0 / ((1.0 - u) * (1.0 - u)) - theta * u * (2.0 + (d1 + d2) * u) / (q * q)
    };
    let uc = 1.0 / critical_ratio;
    if !(slope(uc) < 0.0) {
        return None;
    }
    // The point where `above` changes from false (at `lo`) to true (at `hi`).
    let bisect = |mut lo: f64, mut hi: f64, above: &dyn Fn(f64) -> bool| {
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if above(m) {
                hi = m;
            } else {
                lo = m;
            }
        }
        0.5 * (lo + hi)
    };
    let u_vapour = bisect(0.0, uc, &|u| slope(u) < 0.0);
    let u_liquid = bisect(uc, 1.0, &|u| slope(u) > 0.0);
    let roots = |p: f64| {
        (
            bisect(0.0, u_vapour, &|u| pi(u) > p),
            bisect(u_liquid, 1.0, &|u| pi(u) > p),
        )
    };
    let ln_phi = |u: f64, p: f64| {
        let z = p / u;
        z - 1.0 - math::ln(z - p) - theta / (d1 - d2) * math::ln((1.0 + d1 * u) / (1.0 + d2 * u))
    };
    let p = bisect(pi(u_liquid).max(0.0), pi(u_vapour), &|p| {
        let (v, l) = roots(p);
        ln_phi(l, p) < ln_phi(v, p)
    });
    let r = 1.0 / roots(p).1;
    (r.is_finite() && r < critical_ratio).then_some(r)
}

/// `v / b` of the saturated liquid at [`LIQUID_END_TR`] of the one-fluid critical temperature.
pub fn liquid_end_ratio(eos: &CubicEos, x: &[f64]) -> Option<f64> {
    let t = LIQUID_END_TR * one_fluid_critical_temperature(eos, x)?;
    let m = eos.mixture(t, x);
    let theta = m.a / (m.b * R * t);
    saturated_liquid_ratio(eos.d(), theta, critical_volume_ratio(eos.config().family))
}

/// Weight of the liquid methods in the transport properties of a phase of composition `x` and EOS volume `v`
/// (untranslated): linear in the density, 0 at the EOS critical volume and looser, 1 at [`liquid_end_ratio`] and denser
/// (D171). It does not depend on the name of the phase. `None` when the liquid end is not found.
pub fn liquid_weight(eos: &CubicEos, x: &[f64], v: f64) -> Option<f64> {
    let critical = critical_volume_ratio(eos.config().family);
    let ratio = v / eos.covolume(x);
    if !ratio.is_finite() {
        return None;
    }
    if ratio >= critical {
        return Some(0.0);
    }
    let end = liquid_end_ratio(eos, x)?;
    Some(((1.0 / ratio - 1.0 / critical) / (1.0 / end - 1.0 / critical)).clamp(0.0, 1.0))
}

#[cfg(test)]
mod tests;
