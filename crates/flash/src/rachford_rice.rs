//! The Rachford-Rice equation (docs/THERMO-DESIGN.md section 8.1).
//!
//! Rachford, H.H., Rice, J.D., J. Pet. Technol. 4(10) (1952) 19-3 [RR52]; Whitson, C.H., Michelsen, M.L., "The
//! negative flash", Fluid Phase Equilib. 53 (1989) 51-71 [WM89]; Leibovici, C.F., Neoschil, J., "A new look at
//! the Rachford-Rice equation", Fluid Phase Equilib. 74 (1992) 303-308 [LN92].
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::FlashError;

/// Which unknown the equation was solved for (THERMO-DESIGN 8.1 step 4).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Formulation {
    /// `beta`, with `c_i = K_i - 1`: used when the root is at `beta <= 0.5`.
    VapourFraction,
    /// The liquid fraction `1 - beta`, with `c_i = 1/K_i - 1` (computed as `(1 - K_i)/K_i`): used when the root is above 0.5, so that the
    /// smaller phase amount is the unknown and keeps its digits.
    LiquidFraction,
}

/// Tolerances and limits (THERMO-DESIGN section 11).
#[derive(Debug, Clone, PartialEq)]
pub struct RachfordRiceOptions {
    /// Converged when `|f| <` this.
    pub f_tol: f64,
    /// ... or when the bracket, or the Newton step, is below `this * max(1, |unknown|)`.
    pub x_tol: f64,
    pub max_iterations: u32,
    /// A starting value of `beta` (the previous iteration's, in a flash). Ignored when outside the bracket.
    pub beta_start: Option<f64>,
}

impl Default for RachfordRiceOptions {
    fn default() -> Self {
        Self {
            f_tol: 1e-15,
            x_tol: 1e-15,
            max_iterations: 100,
            beta_start: None,
        }
    }
}

/// A root of the Rachford-Rice equation. `beta` may lie outside `[0, 1]` (negative flash, [WM89]); `x` and `y`
/// are then still positive and sum to one.
#[derive(Debug, Clone, PartialEq)]
pub struct RachfordRiceSolution {
    /// Vapour fraction.
    pub beta: f64,
    /// Liquid fraction `1 - beta`, computed directly when it is the smaller one (not as `1 - beta`).
    pub liquid: f64,
    /// Liquid and vapour compositions, normalised.
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// `f(beta)` at the returned root (vapour-fraction form: `sum z_i (K_i - 1) / (1 + beta (K_i - 1))`).
    pub residual: f64,
    pub iterations: u32,
    pub formulation: Formulation,
    /// The bracket that held the root ([LN92] bounds inside the asymptotes), in `beta`.
    pub bracket: (f64, f64),
}

/// What the equation says for these K-values (THERMO-DESIGN 8.1 step 1).
#[derive(Debug, Clone, PartialEq)]
pub enum RachfordRice {
    TwoPhase(RachfordRiceSolution),
    /// Every K-value of a present component is above one (or equal to it): no two-phase root; `f > 0`
    /// everywhere in `[0, 1]`, so the feed is on the vapour side.
    AllAboveOne,
    /// Every K-value of a present component is below one (or equal): the liquid side.
    AllBelowOne,
}

/// `f(beta) = sum_i z_i (K_i - 1) / (1 + beta (K_i - 1))` and its derivative, for given K-values. Components with
/// `z_i = 0` contribute nothing.
pub fn rachford_rice_f(z: &[f64], k: &[f64], beta: f64) -> (f64, f64) {
    let mut f = 0.0;
    let mut df = 0.0;
    for (zi, ki) in z.iter().zip(k) {
        if *zi > 0.0 {
            let c = ki - 1.0;
            let t = zi * c / (1.0 + beta * c);
            f += t;
            df -= t * c / (1.0 + beta * c);
        }
    }
    (f, df)
}

/// `g(u) = sum z_i c_i / (1 + u c_i)` and `g'(u)`, the common form of both formulations.
fn g(z: &[f64], c: &[f64], u: f64) -> (f64, f64) {
    let mut f = 0.0;
    let mut df = 0.0;
    for (zi, ci) in z.iter().zip(c) {
        let d = 1.0 + u * ci;
        let t = zi * ci / d;
        f += t;
        df -= t * ci / d;
    }
    (f, df)
}

/// Solve the Rachford-Rice equation for feed `z` (need not be normalised) and K-values `k` (THERMO-DESIGN 8.1):
/// window of the asymptotes, [LN92] bounds, Newton kept inside a bracket with bisection, the liquid-fraction
/// form when the root is above 0.5. Every component with `z_i > 0` needs a finite `K_i > 0`.
pub fn rachford_rice(z: &[f64], k: &[f64], o: &RachfordRiceOptions) -> Result<RachfordRice, FlashError> {
    if z.len() != k.len() || z.is_empty() {
        return Err(FlashError::InvalidInput {
            what: "lengths of z and K",
            value: k.len() as f64,
        });
    }
    let mut total = 0.0;
    for (zi, ki) in z.iter().zip(k) {
        if !(zi.is_finite() && *zi >= 0.0) {
            return Err(FlashError::InvalidInput {
                what: "mole fraction",
                value: *zi,
            });
        }
        if *zi > 0.0 && !(ki.is_finite() && *ki > 0.0) {
            return Err(FlashError::InvalidInput {
                what: "K-value",
                value: *ki,
            });
        }
        total += zi;
    }
    if !(total > 0.0 && total.is_finite()) {
        return Err(FlashError::InvalidInput {
            what: "sum of the mole fractions",
            value: total,
        });
    }
    // Present components only, normalised.
    let idx: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let zp: Vec<f64> = idx.iter().map(|&i| z[i] / total).collect();
    let kp: Vec<f64> = idx.iter().map(|&i| k[i]).collect();
    let k_max = kp.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let k_min = kp.iter().copied().fold(f64::INFINITY, f64::min);
    if k_min >= 1.0 {
        return Ok(RachfordRice::AllAboveOne);
    }
    if k_max <= 1.0 {
        return Ok(RachfordRice::AllBelowOne);
    }

    // Which form: f is decreasing, so the root is above 0.5 when f(0.5) > 0.
    let (f_half, _) = rachford_rice_f(&zp, &kp, 0.5);
    let form = if f_half > 0.0 {
        Formulation::LiquidFraction
    } else {
        Formulation::VapourFraction
    };
    // c_i and the start in the unknown u (beta or 1 - beta).
    let c: Vec<f64> = match form {
        Formulation::VapourFraction => kp.iter().map(|k| k - 1.0).collect(),
        // (1 - K) / K, not 1/K - 1: for K near 1 the subtraction 1 - K is exact (Sterbenz) while 1/K - 1 loses
        // the digits of 1/K (K = 0.9895 gave c' 1e-14 off, 50 ulp, and the root 7e-13 off; found by the tests).
        Formulation::LiquidFraction => kp.iter().map(|k| (1.0 - k) / k).collect(),
    };
    let to_u = |beta: f64| match form {
        Formulation::VapourFraction => beta,
        Formulation::LiquidFraction => 1.0 - beta,
    };
    // Window of the asymptotes and the [LN92] bounds, in u. Both forms have g decreasing in u: in the liquid form
    // the roles of the phases are exchanged, and with K' = 1/K the same expressions apply.
    let mut lo = f64::NEG_INFINITY;
    let mut hi = f64::INFINITY;
    for (zi, ci) in zp.iter().zip(&c) {
        if *ci > 0.0 {
            // Asymptote -1/c; [LN92]: the incipient-phase fraction of i reaches one at (K z - 1)/(K - 1).
            lo = lo.max(-1.0 / ci).max(((1.0 + ci) * zi - 1.0) / ci);
        } else if *ci < 0.0 {
            hi = hi.min(-1.0 / ci).min((1.0 - zi) / -ci);
        }
    }
    if !(lo < hi) {
        return Err(FlashError::InvalidInput {
            what: "Rachford-Rice bracket (empty)",
            value: hi - lo,
        });
    }
    let mut u = match o.beta_start.map(to_u) {
        Some(s) if s > lo && s < hi => s,
        _ => 0.5 * (lo + hi),
    };
    // Newton runs on h(u) = (1 + u c_max)(1 + u c_min) g(u). Both factors are positive inside the window (they
    // vanish only at its two asymptotes), so h has the sign and the root of g but not its two bounding poles:
    // near an asymptote Newton on g overshoots and falls back to bisection (up to 56 iterations in 200 000
    // random cases), on h it does not. Derived here (D60), not taken from a paper.
    let c_hi = c.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let c_lo = c.iter().copied().fold(f64::INFINITY, f64::min);
    let (mut a, mut b) = (lo, hi);
    let mut iterations = 0;
    let converged = loop {
        if iterations >= o.max_iterations {
            break false;
        }
        iterations += 1;
        let (fu, dfu) = g(&zp, &c, u);
        let scale = u.abs().max(1.0);
        if fu.abs() < o.f_tol {
            // One last Newton step: |f| below the tolerance can still mean a visible error in u where the slope
            // is small (a root far outside [0, 1]); the step costs nothing and is kept only inside the bracket.
            let next = u - fu / dfu;
            if next.is_finite() && next >= a && next <= b {
                u = next;
            }
            break true;
        }
        // Keep the bracket: g is decreasing, so g > 0 means the root is above u.
        if fu > 0.0 {
            a = u;
        } else {
            b = u;
        }
        if b - a < o.x_tol * scale {
            u = 0.5 * (a + b);
            break true;
        }
        let (p, q) = (1.0 + u * c_hi, 1.0 + u * c_lo);
        let h = p * q * fu;
        let dh = (c_hi * q + c_lo * p) * fu + p * q * dfu;
        let step = -h / dh;
        // A step below the tolerance ends the iteration before the bracket test: near a pole |g| cannot go below
        // f_tol at f64 resolution, and a step under one ulp leaves u where it is, which the strict bracket test
        // below would take for a failed Newton step and answer with bisection from scratch (found by an
        // iteration histogram: 55 iterations where 7 suffice).
        if step.is_finite() && step.abs() < o.x_tol * scale {
            let next = u + step;
            if next >= a && next <= b {
                u = next;
            }
            break true;
        }
        let next = u + step;
        if next > a && next < b && step.is_finite() {
            u = next;
        } else {
            u = 0.5 * (a + b);
        }
    };
    if !converged {
        return Err(FlashError::NotConverged {
            what: "Rachford-Rice",
            iterations,
        });
    }

    // Compositions from the denominators of the form that was solved: 1 + u c_i is, in both forms, the
    // denominator of the phase that is not the unknown's own.
    let n = z.len();
    let mut x = vec![0.0; n];
    let mut y = vec![0.0; n];
    let (mut sx, mut sy) = (0.0, 0.0);
    for (m, &i) in idx.iter().enumerate() {
        let d = 1.0 + u * c[m];
        let (xi, yi) = match form {
            // x_i = z_i / (1 + beta (K_i - 1)), y_i = K_i x_i.
            Formulation::VapourFraction => {
                let xi = zp[m] / d;
                (xi, kp[m] * xi)
            }
            // y_i = z_i / (1 + L (1/K_i - 1)), x_i = y_i / K_i.
            Formulation::LiquidFraction => {
                let yi = zp[m] / d;
                (yi / kp[m], yi)
            }
        };
        x[i] = xi;
        y[i] = yi;
        sx += xi;
        sy += yi;
    }
    for i in 0..n {
        x[i] /= sx;
        y[i] /= sy;
    }
    let (beta, liquid) = match form {
        Formulation::VapourFraction => (u, 1.0 - u),
        Formulation::LiquidFraction => (1.0 - u, u),
    };
    let bracket = match form {
        Formulation::VapourFraction => (lo, hi),
        Formulation::LiquidFraction => (1.0 - hi, 1.0 - lo),
    };
    let (residual, _) = rachford_rice_f(&zp, &kp, beta);
    Ok(RachfordRice::TwoPhase(RachfordRiceSolution {
        beta,
        liquid,
        x,
        y,
        residual,
        iterations,
        formulation: form,
        bracket,
    }))
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare pinned values on purpose")]
mod tests {
    use super::*;

    #[test]
    fn two_component_closed_form() {
        // Binary: beta = (z1 (K1 - 1) + z2 (K2 - 1)) ... closed form: beta = -(z1 c1 + z2 c2) / (c1 c2) with
        // c = K - 1, from f = 0 for two components.
        let (z, k) = ([0.4, 0.6], [2.5, 0.4]);
        let RachfordRice::TwoPhase(s) = rachford_rice(&z, &k, &RachfordRiceOptions::default()).unwrap() else {
            panic!()
        };
        let (c1, c2) = (1.5, -0.6);
        let exact = -(0.4 * c1 + 0.6 * c2) / (c1 * c2);
        assert!((s.beta - exact).abs() < 1e-15, "{} {exact}", s.beta);
        assert!(s.residual.abs() < 1e-15);
    }
}
