//! Transcendental functions, routed through the pure-Rust `libm` crate on every target.
//!
//! The standard-library float methods call the platform C library on native targets and may differ in the last
//! bit between platforms; they are banned by `clippy.toml`. `sqrt`, `abs`, `min`, `max`, `floor` and `ceil` are
//! IEEE-exact and may be used directly.

/// e^x.
#[inline]
pub fn exp(x: f64) -> f64 {
    libm::exp(x)
}

/// Natural logarithm.
#[inline]
pub fn ln(x: f64) -> f64 {
    libm::log(x)
}

/// Base-10 logarithm.
#[inline]
pub fn log10(x: f64) -> f64 {
    libm::log10(x)
}

/// x^y.
#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    libm::pow(x, y)
}

/// ln(1 + x), accurate for small x.
#[inline]
pub fn ln_1p(x: f64) -> f64 {
    libm::log1p(x)
}

/// e^x - 1, accurate for small x.
#[inline]
pub fn exp_m1(x: f64) -> f64 {
    libm::expm1(x)
}

/// Real cube root (defined for negative x).
#[inline]
pub fn cbrt(x: f64) -> f64 {
    libm::cbrt(x)
}

/// Sine.
#[inline]
pub fn sin(x: f64) -> f64 {
    libm::sin(x)
}

/// Cosine.
#[inline]
pub fn cos(x: f64) -> f64 {
    libm::cos(x)
}

/// Arc cosine.
#[inline]
pub fn acos(x: f64) -> f64 {
    libm::acos(x)
}

/// Arc tangent.
#[inline]
pub fn atan(x: f64) -> f64 {
    libm::atan(x)
}

/// Hyperbolic tangent.
#[inline]
pub fn tanh(x: f64) -> f64 {
    libm::tanh(x)
}

/// Hyperbolic sine.
#[inline]
pub fn sinh(x: f64) -> f64 {
    libm::sinh(x)
}

/// Hyperbolic cosine.
#[inline]
pub fn cosh(x: f64) -> f64 {
    libm::cosh(x)
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare exact and pinned values on purpose")]
mod tests {
    use super::*;

    #[test]
    fn known_values() {
        // Exact or correctly rounded cases.
        assert_eq!(exp(0.0), 1.0);
        assert_eq!(ln(1.0), 0.0);
        assert_eq!(log10(1000.0), 3.0);
        assert_eq!(pow(2.0, 10.0), 1024.0);
        assert_eq!(cbrt(-27.0), -3.0);
        assert_eq!(cos(0.0), 1.0);
        assert_eq!(acos(1.0), 0.0);
        assert!((exp(1.0) - core::f64::consts::E).abs() <= f64::EPSILON * core::f64::consts::E);
        assert!((acos(-1.0) - core::f64::consts::PI).abs() <= f64::EPSILON * core::f64::consts::PI);
        assert!((ln(core::f64::consts::E) - 1.0).abs() <= f64::EPSILON);
        assert!((tanh(0.5) - sinh(0.5) / cosh(0.5)).abs() <= 2.0 * f64::EPSILON);
        assert_eq!(ln_1p(0.0), 0.0);
        assert_eq!(exp_m1(0.0), 0.0);
        // Series: ln(1 + x) = x - x^2/2 + ..., e^x - 1 = x + x^2/2 + ...; at x = 1e-10 the x^2 term is 5e-21.
        assert!((ln_1p(1e-10) - (1e-10 - 5e-21)).abs() < 1e-30);
        assert!((exp_m1(1e-10) - (1e-10 + 5e-21)).abs() < 1e-30);
        assert!((atan(1.0) - core::f64::consts::FRAC_PI_4).abs() <= f64::EPSILON);
        assert!((sin(core::f64::consts::FRAC_PI_6) - 0.5).abs() <= f64::EPSILON);
    }

    /// Bit patterns of a few results, fixed so that a change of `libm` version or features that alters any
    /// last bit is caught here (ARCHITECTURE section 8). Values recorded from libm 0.2.16 without default
    /// features; a failure means the determinism hash of every validation case must be regenerated knowingly.
    #[test]
    fn bit_patterns_pinned() {
        let cases: [(f64, u64); 6] = [
            (exp(-0.3), 0x3fe7_b4c8_69c3_7c05),
            (ln(2.5), 0x3fed_5240_f0e0_e078),
            (pow(1.7, 2.3), 0x400b_1c0c_46dc_b4ea),
            (cbrt(0.0123), 0x3fcd_8c00_875f_6e36),
            (cos(1.234), 0x3fd5_2657_1fe8_c7a5),
            (acos(-0.45), 0x4000_4ced_2173_0106),
        ];
        for (k, (v, bits)) in cases.iter().enumerate() {
            assert_eq!(v.to_bits(), *bits, "case {k}: {v:e} has bits {:#018x}", v.to_bits());
        }
    }
}
