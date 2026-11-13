//! Ideal-gas heat capacity and its analytic integrals (THERMO-DESIGN 6.1; task M1-6).
//!
//! Every form returns cp in J/(mol K). `Nasa9` and `Sum` use the gas constant their coefficients were made with
//! (`r`), so they reproduce their source exactly; `Polynomial` and `PlanckEinstein` use the engine's R (CODATA
//! 2018). Outside a form's fitted range the same expression is used (the forms extrapolate smoothly); callers
//! that report results check [`CpIdealGas::range`] and say so. T must be positive and finite.

use crate::{CpIdealGas, Nasa9Range};
use fs_numerics::{consts::R, math};

/// Planck-Einstein term v x^2 e^x / (e^x - 1)^2, x = u/T, written with e^(-x) so it cannot overflow.
#[inline]
fn pe_cp(v: f64, u: f64, t: f64) -> f64 {
    let x = u / t;
    let em1 = math::exp_m1(-x); // e^(-x) - 1, negative
    v * x * x * math::exp(-x) / (em1 * em1)
}

/// Antiderivative of the Planck-Einstein term in T: v u / (e^x - 1).
#[inline]
fn pe_h(v: f64, u: f64, t: f64) -> f64 {
    let x = u / t;
    // 1/(e^x - 1) = e^(-x) / (1 - e^(-x)) = -e^(-x) / expm1(-x)
    v * u * (-math::exp(-x) / math::exp_m1(-x))
}

/// Antiderivative of the Planck-Einstein term over T: v [x / (e^x - 1) - ln(1 - e^(-x))].
#[inline]
fn pe_s(v: f64, u: f64, t: f64) -> f64 {
    let x = u / t;
    let em = math::exp(-x);
    v * (x * (-em / math::exp_m1(-x)) - math::ln_1p(-em))
}

/// cp/R of one NASA range.
#[inline]
fn nasa_cp_r(r: &Nasa9Range, t: f64) -> f64 {
    let a = &r.a;
    let it = 1.0 / t;
    a[0] * it * it + a[1] * it + a[2] + t * (a[3] + t * (a[4] + t * (a[5] + t * a[6])))
}

/// Antiderivatives of one NASA range without the integration constants: (int cp/R dT, int cp/(R T) dT).
#[inline]
fn nasa_antiderivs(r: &Nasa9Range, t: f64) -> (f64, f64) {
    let a = &r.a;
    let it = 1.0 / t;
    let lt = math::ln(t);
    let h =
        -a[0] * it + a[1] * lt + t * (a[2] + t * (a[3] / 2.0 + t * (a[4] / 3.0 + t * (a[5] / 4.0 + t * a[6] / 5.0))));
    let s = -a[0] * it * it / 2.0 - a[1] * it
        + a[2] * lt
        + t * (a[3] + t * (a[4] / 2.0 + t * (a[5] / 3.0 + t * a[6] / 4.0)));
    (h, s)
}

/// The NASA range used at T: the first whose upper bound is at or above T, else the last.
fn nasa_index(ranges: &[Nasa9Range], t: f64) -> usize {
    ranges
        .iter()
        .position(|r| t <= r.t_max)
        .unwrap_or(ranges.len().saturating_sub(1))
}

/// Integral of a NASA fit from t0 to t, range by range: (int cp/R dT, int cp/(R T) dT). The interval is split at
/// every internal range boundary; each piece uses the range containing its midpoint (below the first range the
/// first is used, above the last the last).
fn nasa_integral(ranges: &[Nasa9Range], t0: f64, t: f64) -> (f64, f64) {
    if ranges.is_empty() {
        return (f64::NAN, f64::NAN);
    }
    let (lo, hi, sign) = if t >= t0 { (t0, t, 1.0) } else { (t, t0, -1.0) };
    let mut points = vec![lo];
    points.extend(
        ranges[..ranges.len() - 1]
            .iter()
            .map(|r| r.t_max)
            .filter(|&b| b > lo && b < hi),
    );
    points.push(hi);
    let (mut h, mut s) = (0.0, 0.0);
    for w in points.windows(2) {
        let k = nasa_index(ranges, 0.5 * (w[0] + w[1]));
        let (h1, s1) = nasa_antiderivs(&ranges[k], w[0]);
        let (h2, s2) = nasa_antiderivs(&ranges[k], w[1]);
        h += h2 - h1;
        s += s2 - s1;
    }
    (sign * h, sign * s)
}

/// Antiderivatives of c T^e: (int c T^e dT, int c T^(e-1) dT).
#[inline]
fn power_antiderivs(c: f64, e: f64, t: f64) -> (f64, f64) {
    #[allow(
        clippy::float_cmp,
        reason = "exponents are exact data values; -1 and 0 are the logarithmic cases"
    )]
    let (log_h, log_s) = (e == -1.0, e == 0.0);
    let h = if log_h {
        c * math::ln(t)
    } else {
        c * math::pow(t, e + 1.0) / (e + 1.0)
    };
    let s = if log_s {
        c * math::ln(t)
    } else {
        c * math::pow(t, e) / e
    };
    (h, s)
}

impl CpIdealGas {
    /// Temperature range of the fit, K.
    pub fn range(&self) -> (f64, f64) {
        match *self {
            Self::Polynomial { t_min, t_max, .. }
            | Self::PlanckEinstein { t_min, t_max, .. }
            | Self::AlyLee { t_min, t_max, .. }
            | Self::Sum { t_min, t_max, .. } => (t_min, t_max),
            Self::Nasa9 { ranges, .. } => match (ranges.first(), ranges.last()) {
                (Some(a), Some(b)) => (a.t_min, b.t_max),
                _ => (f64::NAN, f64::NAN),
            },
        }
    }

    /// True when T is inside the fitted range.
    pub fn in_range(&self, t: f64) -> bool {
        let (lo, hi) = self.range();
        t >= lo && t <= hi
    }

    /// Ideal-gas heat capacity at T, J/(mol K).
    pub fn cp(&self, t: f64) -> f64 {
        match *self {
            Self::Polynomial { a, .. } => R * (a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4])))),
            Self::PlanckEinstein { c0, terms, .. } => {
                R * (c0 + terms.iter().map(|&(v, u)| pe_cp(v, u, t)).sum::<f64>())
            }
            Self::AlyLee { a, b, c, d, e, .. } => {
                let x = c / t;
                let y = e / t;
                let sx = x / math::sinh(x);
                let cy = y / math::cosh(y);
                a + b * sx * sx + d * cy * cy
            }
            Self::Nasa9 { r, ranges } => {
                if ranges.is_empty() {
                    return f64::NAN;
                }
                r * nasa_cp_r(&ranges[nasa_index(ranges, t)], t)
            }
            Self::Sum {
                r, c0, power, planck, ..
            } => {
                let p: f64 = power.iter().map(|&(c, e)| c * math::pow(t, e)).sum();
                let q: f64 = planck.iter().map(|&(v, u)| pe_cp(v, u, t)).sum();
                r * (c0 + p + q)
            }
        }
    }

    /// Integral of cp dT from t0 to t, J/mol.
    pub fn h_integral(&self, t0: f64, t: f64) -> f64 {
        match *self {
            Self::Nasa9 { r, ranges } => r * nasa_integral(ranges, t0, t).0,
            _ => self.antiderivs(t).0 - self.antiderivs(t0).0,
        }
    }

    /// Integral of cp/T dT from t0 to t, J/(mol K).
    pub fn s_integral(&self, t0: f64, t: f64) -> f64 {
        match *self {
            Self::Nasa9 { r, ranges } => r * nasa_integral(ranges, t0, t).1,
            _ => self.antiderivs(t).1 - self.antiderivs(t0).1,
        }
    }

    /// (int cp dT, int cp/T dT) as functions of T, for the single-expression forms.
    fn antiderivs(&self, t: f64) -> (f64, f64) {
        let lt = math::ln(t);
        match *self {
            Self::Polynomial { a, .. } => (
                R * t * (a[0] + t * (a[1] / 2.0 + t * (a[2] / 3.0 + t * (a[3] / 4.0 + t * a[4] / 5.0)))),
                R * (a[0] * lt + t * (a[1] + t * (a[2] / 2.0 + t * (a[3] / 3.0 + t * a[4] / 4.0)))),
            ),
            Self::PlanckEinstein { c0, terms, .. } => (
                R * (c0 * t + terms.iter().map(|&(v, u)| pe_h(v, u, t)).sum::<f64>()),
                R * (c0 * lt + terms.iter().map(|&(v, u)| pe_s(v, u, t)).sum::<f64>()),
            ),
            Self::AlyLee { a, b, c, d, e, .. } => {
                let x = c / t;
                let y = e / t;
                let coth = 1.0 / math::tanh(x);
                let th = math::tanh(y);
                (
                    a * t + b * c * coth - d * e * th,
                    a * lt + b * (x * coth - math::ln(math::sinh(x))) - d * (y * th - math::ln(math::cosh(y))),
                )
            }
            Self::Sum {
                r, c0, power, planck, ..
            } => {
                let (mut h, mut s) = (c0 * t, c0 * lt);
                for &(c, e) in power {
                    let (dh, ds) = power_antiderivs(c, e, t);
                    h += dh;
                    s += ds;
                }
                for &(v, u) in planck {
                    h += pe_h(v, u, t);
                    s += pe_s(v, u, t);
                }
                (r * h, r * s)
            }
            Self::Nasa9 { .. } => (f64::NAN, f64::NAN),
        }
    }
}
