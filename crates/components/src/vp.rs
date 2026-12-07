//! Vapour-pressure equations (task M1-7). Water: IAPWS-IF97 Region 4, the saturation equation (29) and its
//! explicit forms for p_s(T) (30) and T_s(p) (31) of the release IAPWS R7-97(2012), section 8.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! These equations give initial estimates and checks; phase equilibria always come from the equation of state
//! (DATA_SOURCES section 3). Outside the validity range a value is still computed where the formula is defined,
//! and [`VapourPressure::t_range`] / [`VapourPressure::p_range`] let the caller report it.

use crate::VapourPressure;

/// Coefficients n_1 to n_10 of IAPWS-IF97 Region 4 (R7-97(2012), Table 34). Reference values T* = 1 K, p* = 1 MPa.
const N: [f64; 10] = [
    0.116_705_214_527_67e4,
    -0.724_213_167_032_06e6,
    -0.170_738_469_400_92e2,
    0.120_208_247_024_70e5,
    -0.323_255_503_223_33e7,
    0.149_151_086_135_30e2,
    -0.482_326_573_615_91e4,
    0.405_113_405_420_57e6,
    -0.238_555_575_678_49,
    0.650_175_348_447_98e3,
];

/// Validity of Region 4: 273.15 K to the critical temperature 647.096 K.
const T_MIN: f64 = 273.15;
const T_MAX: f64 = 647.096;
/// p_s(273.15 K) as given by equation (30), and the critical pressure 22.064 MPa.
const P_MIN: f64 = 611.213;
const P_MAX: f64 = 22.064e6;

/// Equation (30): saturation pressure in Pa at `t` in K. NaN where the formula is undefined.
fn if97_psat(t: f64) -> f64 {
    let th = t + N[8] / (t - N[9]);
    let a = th * th + N[0] * th + N[1];
    let b = N[2] * th * th + N[3] * th + N[4];
    let c = N[5] * th * th + N[6] * th + N[7];
    let x = 2.0 * c / (-b + (b * b - 4.0 * a * c).sqrt());
    let x2 = x * x;
    x2 * x2 * 1e6
}

/// Equation (31): saturation temperature in K at `p` in Pa. NaN where the formula is undefined.
fn if97_tsat(p: f64) -> f64 {
    let beta = (p * 1e-6).sqrt().sqrt();
    let e = beta * beta + N[2] * beta + N[5];
    let f = N[0] * beta * beta + N[3] * beta + N[6];
    let g = N[1] * beta * beta + N[4] * beta + N[7];
    let d = 2.0 * g / (-f - (f * f - 4.0 * e * g).sqrt());
    let s = N[9] + d;
    (s - (s * s - 4.0 * (N[8] + N[9] * d)).sqrt()) / 2.0
}

impl VapourPressure {
    /// Saturation pressure, Pa, at `t` in K.
    pub fn psat(&self, t: f64) -> f64 {
        match self {
            Self::Iapws97Region4 => if97_psat(t),
        }
    }

    /// Saturation temperature, K, at `p` in Pa.
    pub fn tsat(&self, p: f64) -> f64 {
        match self {
            Self::Iapws97Region4 => if97_tsat(p),
        }
    }

    /// Temperature range in which the equation is valid, K.
    pub fn t_range(&self) -> (f64, f64) {
        match self {
            Self::Iapws97Region4 => (T_MIN, T_MAX),
        }
    }

    /// Pressure range in which the equation is valid, Pa.
    pub fn p_range(&self) -> (f64, f64) {
        match self {
            Self::Iapws97Region4 => (P_MIN, P_MAX),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{if97_psat, if97_tsat};

    /// V007 in the library tests too, so it also runs on wasm32 in CI.
    #[test]
    fn v007_on_every_target() {
        for (t, p) in [
            (300.0, 0.353_658_941e4),
            (500.0, 0.263_889_776e7),
            (600.0, 0.123_443_146e8),
        ] {
            assert!(((if97_psat(t) - p) / p).abs() < 1e-8);
        }
        for (p, t) in [
            (0.1e6, 0.372_755_919e3),
            (1e6, 0.453_035_632e3),
            (10e6, 0.584_149_488e3),
        ] {
            assert!(((if97_tsat(p) - t) / t).abs() < 1e-8);
        }
    }
}
