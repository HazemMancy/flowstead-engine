//! Real roots of a monic cubic, as THERMO-DESIGN section 1.5 specifies.

use crate::math;

/// Real roots of `z^3 + c2 z^2 + c1 z + c0 = 0`, ascending. Only `z[..n]` is meaningful; unused slots are 0.
/// A double or triple root is reported once per distinct value found by the closed form (the cubic equation of
/// state never needs multiplicities).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CubicRoots {
    pub n: u8,
    pub z: [f64; 3],
}

impl CubicRoots {
    /// The roots as a slice.
    pub fn as_slice(&self) -> &[f64] {
        &self.z[..usize::from(self.n)]
    }
}

/// Polynomial and derivative, Horner form.
#[inline]
fn eval(c2: f64, c1: f64, c0: f64, z: f64) -> (f64, f64) {
    let f = ((z + c2) * z + c1) * z + c0;
    let d = (3.0 * z + 2.0 * c2) * z + c1;
    (f, d)
}

/// Newton polish on the original polynomial: at most 8 steps, stop when the step is below
/// `1e-15 max(1, |z|)` or the derivative vanishes. A step that makes the residual larger is not taken, so
/// polishing never makes a root worse.
fn polish(c2: f64, c1: f64, c0: f64, mut z: f64) -> f64 {
    let (mut f, mut d) = eval(c2, c1, c0, z);
    for _ in 0..8 {
        if f == 0.0 || d == 0.0 || !d.is_finite() {
            break;
        }
        let dz = f / d;
        let zn = z - dz;
        let (fnew, dnew) = eval(c2, c1, c0, zn);
        if !(fnew.abs() <= f.abs()) {
            break;
        }
        z = zn;
        f = fnew;
        d = dnew;
        if dz.abs() < 1e-15 * z.abs().max(1.0) {
            break;
        }
    }
    z
}

/// Real roots of `z^3 + c2 z^2 + c1 z + c0`, ascending, each polished by Newton on the original polynomial.
///
/// Method (THERMO-DESIGN 1.5): depressed cubic `t^3 + p t + q` with `z = t - c2/3`,
/// `p = c1 - c2^2/3`, `q = 2 c2^3/27 - c2 c1/3 + c0`, discriminant `D = q^2/4 + p^3/27`;
/// one real root (Cardano) when `D > 0`, three (trigonometric form) when `D <= 0`.
///
/// Non-finite coefficients give `n = 0`.
pub fn cubic_real_roots(c2: f64, c1: f64, c0: f64) -> CubicRoots {
    let mut out = CubicRoots { n: 0, z: [0.0; 3] };
    if !(c2.is_finite() && c1.is_finite() && c0.is_finite()) {
        return out;
    }
    let shift = c2 / 3.0;
    let p = c1 - c2 * shift;
    let q = (2.0 * shift * shift - c1) * shift + c0;
    let disc = 0.25 * q * q + p * p * p / 27.0;

    let mut raw = [0.0_f64; 3];
    let count: usize = if p == 0.0 {
        raw[0] = math::cbrt(-q);
        1
    } else if disc > 0.0 {
        let s = disc.sqrt();
        // Add terms of the same sign to avoid cancellation: u = cbrt(-q/2 - sign(q) s), v = -p / (3u).
        let u = math::cbrt(-0.5 * q - s.copysign(q));
        let v = if u == 0.0 { 0.0 } else { -p / (3.0 * u) };
        raw[0] = u + v;
        1
    } else {
        // p < 0 here (disc <= 0 with p != 0 implies p < 0).
        let r = 2.0 * (-p / 3.0).sqrt();
        let arg = (3.0 * q / (p * r)).clamp(-1.0, 1.0);
        let theta = math::acos(arg) / 3.0;
        let two_pi_3 = 2.0 * core::f64::consts::PI / 3.0;
        raw[0] = r * math::cos(theta);
        raw[1] = r * math::cos(theta - two_pi_3);
        raw[2] = r * math::cos(theta - 2.0 * two_pi_3);
        3
    };

    for (k, t) in raw.iter().take(count).enumerate() {
        out.z[k] = polish(c2, c1, c0, t - shift);
    }
    let mut count = count;
    if count == 1 {
        // Deflate: z^3 + c2 z^2 + c1 z + c0 = (z - z1)(z^2 + bq z + cq). If rounding pushed the discriminant of a
        // cubic with a double root just above zero, the quadratic's discriminant is just below zero; within
        // rounding it is taken as the double root (near-spinodal states of an equation of state).
        let z1 = out.z[0];
        let bq = c2 + z1;
        let cq = c1 + z1 * bq;
        let dq = bq * bq - 4.0 * cq;
        let noise = 64.0 * f64::EPSILON * (bq * bq + 4.0 * cq.abs());
        if dq > noise {
            let sq = dq.sqrt();
            let qq = -0.5 * (bq + sq.copysign(bq));
            out.z[1] = polish(c2, c1, c0, qq);
            out.z[2] = polish(c2, c1, c0, if qq == 0.0 { 0.0 } else { cq / qq });
            count = 3;
        } else if dq >= -noise {
            out.z[1] = polish(c2, c1, c0, -0.5 * bq);
            count = 2;
        }
    }
    // Sort ascending (at most three values; insertion sort, deterministic).
    for i in 1..count {
        let mut j = i;
        while j > 0 && out.z[j - 1] > out.z[j] {
            out.z.swap(j - 1, j);
            j -= 1;
        }
    }
    // Merge values that polished onto the same root (double roots).
    let mut n = 0usize;
    for i in 0..count {
        let zi = out.z[i];
        if n > 0 && (zi - out.z[n - 1]).abs() <= 1e-12 * zi.abs().max(1.0) {
            continue;
        }
        out.z[n] = zi;
        n += 1;
    }
    for slot in out.z.iter_mut().skip(n) {
        *slot = 0.0;
    }
    out.n = u8::try_from(n).unwrap_or(3);
    out
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare exact and pinned values on purpose")]
mod tests {
    use super::*;

    /// Coefficients of (z - r0)(z - r1)(z - r2).
    fn from_roots(r: [f64; 3]) -> (f64, f64, f64) {
        (
            -(r[0] + r[1] + r[2]),
            r[0] * r[1] + r[0] * r[2] + r[1] * r[2],
            -(r[0] * r[1] * r[2]),
        )
    }

    /// |f(z)| relative to the sum of the magnitudes of its terms: the backward error of the root.
    fn rel_residual(c2: f64, c1: f64, c0: f64, z: f64) -> f64 {
        let f = ((z + c2) * z + c1) * z + c0;
        let scale = z.abs() * z.abs() * z.abs() + c2.abs() * z * z + c1.abs() * z.abs() + c0.abs();
        if scale == 0.0 { 0.0 } else { f.abs() / scale }
    }

    /// Deterministic generator for tests (xorshift64*), no dependency.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> f64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            let v = self.0.wrapping_mul(0x2545_f491_4f6c_dd1d);
            (v >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn three_known_roots() {
        let (c2, c1, c0) = from_roots([1.0, 2.0, 3.0]);
        let r = cubic_real_roots(c2, c1, c0);
        assert_eq!(r.n, 3);
        for (z, e) in r.as_slice().iter().zip([1.0, 2.0, 3.0]) {
            assert!((z - e).abs() < 1e-14, "{z} vs {e}");
        }
    }

    #[test]
    fn one_real_root() {
        // (z - 2)(z^2 + 1)
        let r = cubic_real_roots(-2.0, 1.0, -2.0);
        assert_eq!(r.n, 1);
        assert!((r.z[0] - 2.0).abs() < 1e-15);
    }

    #[test]
    fn triple_and_double_roots() {
        let (c2, c1, c0) = from_roots([0.5, 0.5, 0.5]);
        let r = cubic_real_roots(c2, c1, c0);
        assert!(r.n >= 1);
        // A triple root is ill-conditioned: error ~ eps^(1/3) ~ 6e-6.
        for z in r.as_slice() {
            assert!((z - 0.5).abs() < 1e-5, "{z}");
        }
        let (c2, c1, c0) = from_roots([0.2, 0.2, 0.9]);
        let r = cubic_real_roots(c2, c1, c0);
        assert!(r.as_slice().iter().any(|z| (z - 0.9).abs() < 1e-14));
        assert!(r.as_slice().iter().any(|z| (z - 0.2).abs() < 1e-7)); // double root: error ~ sqrt(eps)
    }

    /// Liquid-like roots of an equation of state at low pressure: Z ~ 1e-4 next to a vapour root near 1.
    /// The small root must be accurate to 1e-14 relative (STATUS M1-2).
    #[test]
    fn small_liquid_root_accuracy() {
        for &(zl, zm, zv) in &[
            (1e-4, 0.02, 0.99),
            (3.4665e-4, 0.05, 0.998),
            (2.0e-3, 0.1, 0.9),
            (1.2e-5, 0.003, 0.9999),
        ] {
            let (c2, c1, c0) = from_roots([zl, zm, zv]);
            let r = cubic_real_roots(c2, c1, c0);
            assert_eq!(r.n, 3, "{zl} {zm} {zv}");
            let rel = (r.z[0] - zl).abs() / zl;
            assert!(rel < 1e-14, "liquid root {} vs {zl}: rel {rel:e}", r.z[0]);
            assert!((r.z[2] - zv).abs() / zv < 1e-14);
        }
    }

    /// A real Peng-Robinson case: propane at 300 K and its PR saturation pressure (THERMO-DESIGN 8.6 check
    /// values Z_L = 0.0346656705, Z_V = 0.8152489356).
    #[test]
    fn peng_robinson_propane_saturation() {
        let r_gas = crate::consts::R;
        let (tc, pc, w, t, p) = (369.89_f64, 4.2512e6_f64, 0.1521_f64, 300.0_f64, 997_429.798_8_f64);
        let m = 0.37464 + 1.54226 * w - 0.26992 * w * w;
        let s = 1.0 + m * (1.0 - (t / tc).sqrt());
        let a = 0.457_235_528_921_382_2 * r_gas * r_gas * tc * tc / pc * s * s;
        let b = 0.077_796_073_903_888_45 * r_gas * tc / pc;
        let aa = a * p / (r_gas * t * r_gas * t);
        let bb = b * p / (r_gas * t);
        let r = cubic_real_roots(
            bb - 1.0,
            aa - 3.0 * bb * bb - 2.0 * bb,
            -(aa * bb - bb * bb - bb * bb * bb),
        );
        assert_eq!(r.n, 3);
        assert!((r.z[0] - 0.034_665_670_5).abs() < 2e-10, "{}", r.z[0]);
        assert!((r.z[2] - 0.815_248_935_6).abs() < 2e-10, "{}", r.z[2]);
    }

    /// 10 000 random cubics (STATUS M1-2): every returned root has a backward error below 1e-13, roots are
    /// ascending, and a cubic built from three well-separated real roots returns all three.
    #[test]
    fn random_cubics() {
        let mut g = Rng(0x9e37_79b9_7f4a_7c15);
        for case in 0..10_000 {
            // Half from random coefficients, half from random real roots spanning several decades.
            let (c2, c1, c0, expect) = if case % 2 == 0 {
                (4.0 * g.next() - 2.0, 4.0 * g.next() - 2.0, 4.0 * g.next() - 2.0, None)
            } else {
                let mut r = [0.0; 3];
                for v in r.iter_mut() {
                    let mag = math::pow(10.0, -4.0 + 4.0 * g.next());
                    *v = if g.next() < 0.2 { -mag } else { mag };
                }
                r.sort_by(f64::total_cmp);
                let sep = (r[1] - r[0]).min(r[2] - r[1]) / r[2].abs().max(r[0].abs());
                let (a, b, c) = from_roots(r);
                (a, b, c, if sep > 1e-3 { Some(r) } else { None })
            };
            let roots = cubic_real_roots(c2, c1, c0);
            assert!(roots.n >= 1, "case {case}: no root for {c2} {c1} {c0}");
            for w in roots.as_slice().windows(2) {
                assert!(w[0] < w[1], "case {case}: not ascending {:?}", roots);
            }
            for &z in roots.as_slice() {
                let e = rel_residual(c2, c1, c0, z);
                assert!(e < 1e-13, "case {case}: residual {e:e} at z = {z} for {c2} {c1} {c0}");
            }
            if let Some(r) = expect {
                assert_eq!(roots.n, 3, "case {case}: expected three roots {r:?}, got {roots:?}");
                for (z, e) in roots.as_slice().iter().zip(r) {
                    assert!((z - e).abs() <= 1e-9 * e.abs().max(1e-4), "case {case}: {z} vs {e}");
                }
            }
        }
    }

    #[test]
    fn non_finite_input() {
        assert_eq!(cubic_real_roots(f64::NAN, 0.0, 0.0).n, 0);
        assert_eq!(cubic_real_roots(0.0, f64::INFINITY, 0.0).n, 0);
    }
}
