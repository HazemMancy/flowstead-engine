//! The two pure fluids of Lee and Kesler (1975): their modified Benedict-Webb-Rubin equation in reduced form, Eq. 3 to
//! 16, its volume roots and the derivatives of ln(f/P) the mixture needs.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Everything is in reduced variables: `t` = Tr, `p` = Pr, `r` = 1 / Vr with Vr = Pc V / (R Tc) (not V / Vc).

use fs_numerics::math;

/// Acentric factor of the reference fluid.
pub(super) const OMEGA_REF: f64 = 0.3978;

/// Constants of Eq. 3 to 6, [LK75] Table 1 (page image, p. 511).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Fluid {
    b: [f64; 4],
    c: [f64; 4],
    d: [f64; 2],
    beta: f64,
    gamma: f64,
    /// Reduced density of the fluid's own critical point, which lies at Tr = Pr = 1 (computed, 4 digits are enough).
    r_crit: f64,
}

/// d1 is 0.155488e-4 as in [LK75]; Table A-I of [PKP78] misprints it as 0.155428e-4 (D181).
pub(super) const SIMPLE: Fluid = Fluid {
    b: [0.1181193, 0.265728, 0.154790, 0.030323],
    c: [0.0236744, 0.0186984, 0.0, 0.042724],
    d: [0.155488e-4, 0.623689e-4],
    beta: 0.65392,
    gamma: 0.060167,
    r_crit: 3.4423,
};

pub(super) const REFERENCE: Fluid = Fluid {
    b: [0.2026579, 0.331511, 0.027655, 0.203488],
    c: [0.0313385, 0.0503618, 0.016901, 0.041577],
    d: [0.48736e-4, 0.0740336e-4],
    beta: 1.226,
    gamma: 0.03754,
    r_crit: 3.9063,
};

/// Below this Tr both equations have a false stable branch between the vapour and the liquid (reduced densities 1.8 to
/// 6.4, gone above Tr 0.5): the limits of the two true branches are then these densities instead of the critical one.
const T_FALSE_BRANCH: f64 = 0.6;
const R_VAPOUR_END: f64 = 1.5;
const R_LIQUID_END: f64 = 7.0;

/// The side of the two-phase region a root lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Vapour,
    Liquid,
}

/// B, C, D and c4 / Tr^3 at one temperature.
#[derive(Debug, Clone, Copy)]
struct Isotherm {
    t: f64,
    b: f64,
    c: f64,
    d: f64,
    q: f64,
}

/// f = ln(f/P) of one fluid (or, by interpolation, of a mixture) and what follows from it, with a = ln Tr, b = ln Pr.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Reduced {
    pub f: f64,
    pub z: f64,
    /// df/da = -(H - H*) / (R T).
    pub f_a: f64,
    /// df/db = Z - 1.
    pub f_b: f64,
    pub f_aa: f64,
    pub f_ab: f64,
    pub f_bb: f64,
}

impl Reduced {
    /// `self + s * o`, entry by entry.
    pub fn plus(self, s: f64, o: Self) -> Self {
        Self {
            f: self.f + s * o.f,
            z: self.z + s * o.z,
            f_a: self.f_a + s * o.f_a,
            f_b: self.f_b + s * o.f_b,
            f_aa: self.f_aa + s * o.f_aa,
            f_ab: self.f_ab + s * o.f_ab,
            f_bb: self.f_bb + s * o.f_bb,
        }
    }
}

impl Fluid {
    fn isotherm(&self, t: f64) -> Isotherm {
        let u = 1.0 / t;
        let u3 = u * u * u;
        Isotherm {
            t,
            b: self.b[0] - u * (self.b[1] + u * (self.b[2] + u * self.b[3])),
            c: self.c[0] - self.c[1] * u + self.c[2] * u3,
            d: self.d[0] + self.d[1] * u,
            q: self.c[3] * u3,
        }
    }

    /// (Pr, dPr/dr) at constant Tr: Eq. 3 and 16 in the density.
    fn pressure(&self, i: &Isotherm, r: f64) -> (f64, f64) {
        let r2 = r * r;
        let r5 = r2 * r2 * r;
        let g = self.gamma * r2;
        let e = i.q * r2 * math::exp(-g);
        let bg = self.beta + g;
        let p = i.t * r * (1.0 + i.b * r + i.c * r2 + i.d * r5 + e * bg);
        let dp = i.t
            * (1.0 + 2.0 * i.b * r + 3.0 * i.c * r2 + 6.0 * i.d * r5 + e * (3.0 * self.beta + (5.0 - 2.0 * bg) * g));
        (p, dp)
    }

    /// The reduced density at (t, p) on `side`; `None` when the fluid has no root there. From Tr = 1 the isotherm rises
    /// throughout: one root, returned for both sides.
    ///
    /// Below Tr = 1 the pressure is concave in the density on the vapour branch and convex on the liquid branch, so
    /// Newton's method from the outer end approaches a root from one side only and never steps over it. A step to a
    /// falling isotherm, or past the inner end of the branch, therefore proves that the branch ends before `p`.
    pub fn density(&self, t: f64, p: f64, side: Side) -> Option<f64> {
        let i = self.isotherm(t);
        if t >= 1.0 {
            return self.single(&i, p);
        }
        let mut r = match side {
            Side::Vapour => p / t,
            // Denser than every root up to Pr = 10.
            Side::Liquid => 1.0 / (0.058 + 0.05 * t),
        };
        let end = if t >= T_FALSE_BRANCH {
            self.r_crit
        } else if side == Side::Vapour {
            R_VAPOUR_END
        } else {
            R_LIQUID_END
        };
        // The gas is always less dense than its branch end; the ideal gas may be denser where Z < 1 cannot hold.
        if side == Side::Vapour && r >= end {
            r = 0.0;
        }
        let mut last = f64::INFINITY;
        for _ in 0..100 {
            let (pr, slope) = self.pressure(&i, r);
            let past = match side {
                Side::Vapour => r >= end,
                Side::Liquid => r <= end,
            };
            if past || !(slope > 0.0) {
                return None;
            }
            let step = (p - pr) / slope;
            let next = r + step;
            // Converged: the step is lost in rounding, or it no longer shrinks at that level.
            if step.abs() <= 1e-16 * r || (step.abs() <= 1e-13 * r && step.abs() >= last) {
                return Some(r);
            }
            last = step.abs();
            r = next;
        }
        None
    }

    /// The root of an isotherm that rises throughout: Newton's method inside a bracket.
    fn single(&self, i: &Isotherm, p: f64) -> Option<f64> {
        let (mut lo, mut hi) = (0.0, 16.0);
        while self.pressure(i, hi).0 < p {
            hi *= 1.5;
            if hi > 1e4 {
                return None;
            }
        }
        let mut r = (p / i.t).min(0.5 * hi);
        let mut last = f64::INFINITY;
        for _ in 0..200 {
            let (pr, slope) = self.pressure(i, r);
            if pr > p {
                hi = r;
            } else {
                lo = r;
            }
            let mut next = r + (p - pr) / slope;
            if !(next >= lo && next <= hi) {
                next = 0.5 * (lo + hi);
            }
            let step = (next - r).abs();
            if step <= 1e-16 * r || (step <= 1e-13 * r && step >= last) {
                return Some(r);
            }
            last = step;
            r = next;
        }
        Some(r)
    }

    /// The properties at (t, p) and its root `r`: Eq. 9 to 16.
    pub fn at(&self, t: f64, p: f64, r: f64) -> Reduced {
        let i = self.isotherm(t);
        let u = 1.0 / t;
        let ([b1, b2, b3, b4], [c1, c2, c3, _], [d1, d2]) = (self.b, self.c, self.d);
        let r2 = r * r;
        let r5 = r2 * r2 * r;
        let g = self.gamma * r2;
        let eg = math::exp(-g);
        let bg = self.beta + g;
        let z = p / (t * r);
        // Eq. 10, written without the difference of nearly equal numbers at low density.
        let e = i.q / (2.0 * self.gamma) * (-(self.beta + 1.0) * math::exp_m1(-g) - g * eg);
        let f = z - 1.0 - math::ln(z) + i.b * r + 0.5 * i.c * r2 + 0.2 * i.d * r5 + e;
        // Eq. 11 over Tr.
        let h = z - 1.0 - (b2 + u * (2.0 * b3 + 3.0 * b4 * u)) * u * r - 0.5 * (c2 - 3.0 * c3 * u * u) * u * r2
            + 0.2 * d2 * u * r5
            + 3.0 * e;
        // Eq. 13 to 16.
        let u3 = u * u * u;
        let cv = 2.0 * (b3 + 3.0 * b4 * u) * u * u * r - 3.0 * c3 * u3 * r2 - 6.0 * e;
        let p_t = r
            * (1.0 + (b1 + u * u * (b3 + 2.0 * b4 * u)) * r + (c1 - 2.0 * c3 * u3) * r2 + d1 * r5
                - 2.0 * i.q * r2 * bg * eg);
        let p_r = self.pressure(&i, r).1;
        let cp = cv - 1.0 + t * p_t * p_t / (r2 * p_r);
        Reduced {
            f,
            z,
            f_a: -h,
            f_b: z - 1.0,
            f_aa: h - cp,
            f_ab: z * (t * p_t / (r * p_r) - 1.0),
            f_bb: z * (1.0 - p / (r * p_r)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every root against a scan of the isotherm from both ends: the first rising crossing from the gas, the first from
    /// the dense end, 40,000 states of each fluid. Also that a missing side is really missing.
    #[test]
    fn roots_are_those_of_a_scan() {
        for k in [SIMPLE, REFERENCE] {
            for it in 0..100 {
                let t = 0.3 + 0.006_991 * f64::from(it);
                let i = k.isotherm(t);
                let grid: Vec<(f64, f64)> = (0..=6000)
                    .map(|j| {
                        let r = 14.0 * f64::from(j) / 6000.0;
                        (r, k.pressure(&i, r).0)
                    })
                    .collect();
                // The end of each branch: the first turning point from its side.
                let v_end = grid.windows(2).position(|w| w[1].1 <= w[0].1).map(|j| grid[j]);
                let l_end = grid.windows(2).rposition(|w| w[1].1 <= w[0].1).map(|j| grid[j + 1]);
                let (v_end, l_end) = (v_end.unwrap(), l_end.unwrap());
                for ip in 0..400 {
                    let p = math::exp(-14.0 + 16.302 * f64::from(ip) / 399.0);
                    for (side, exists, (re, pe)) in
                        [(Side::Vapour, p < v_end.1, v_end), (Side::Liquid, p > l_end.1, l_end)]
                    {
                        // The grid's own error at the turning point.
                        if (p / pe - 1.0).abs() < 1e-4 {
                            continue;
                        }
                        let r = k.density(t, p, side);
                        assert_eq!(r.is_some(), exists, "Tr {t} Pr {p} {side:?}");
                        if let Some(r) = r {
                            let (q, s) = k.pressure(&i, r);
                            assert!(
                                s > 0.0 && (q - p).abs() < 1e-12 * (r * s).max(p),
                                "Tr {t} Pr {p} {side:?}"
                            );
                            assert!(match side {
                                Side::Vapour => r <= re * 1.001,
                                Side::Liquid => r >= re * 0.999,
                            });
                        }
                    }
                }
            }
        }
    }

    /// From Tr = 1 the isotherms rise throughout, so one root serves both sides.
    #[test]
    fn isotherms_rise_from_the_critical_temperature() {
        for k in [SIMPLE, REFERENCE] {
            for it in 0..=300 {
                let i = k.isotherm(1.0 + 1e-6 + 0.01 * f64::from(it));
                assert!(
                    (1..=4000).all(|j| k.pressure(&i, 0.004 * f64::from(j)).1 > 0.0),
                    "{}",
                    i.t
                );
            }
        }
    }
}
