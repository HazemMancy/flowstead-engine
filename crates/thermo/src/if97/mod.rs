//! IAPWS-IF97 for water and steam (task M4-6, D125): Regions 1 and 2 (basic equations, the metastable-vapour
//! equation of Region 2, the backward equations T(p,h) and T(p,s)), the B23 and B2bc boundaries, and Region 4
//! (the saturation equations of `fs_components`, task M1-7). Regions 3 and 5 are not built: states there are refused.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Source: IAPWS R7-97(2012), Revised Release on the IAPWS Industrial Formulation 1997 for the Thermodynamic
//! Properties of Water and Steam (`validation/literature/iapws-if97/`, with its SHA-256 and terms). Equation and
//! table numbers below are the release's. The coefficients are in [`coeffs`], generated from the release's text.
//! Everything here is per kilogram and in SI units (K, Pa, m3/kg, J/kg, J/(kg K), m/s); the release's kJ and MPa
//! are converted in the reducing constants.

pub mod coeffs;
pub mod state;

use core::fmt;
use fs_components::VapourPressure;
use fs_numerics::math;

/// `x` to the integer power `n` by explicit products (determinism, ARCHITECTURE 8 item 4: no `powi`).
fn ipow(x: f64, n: i32) -> f64 {
    let (mut r, mut b, mut e) = (1.0, x, n.unsigned_abs());
    while e > 0 {
        if e & 1 == 1 {
            r *= b;
        }
        b *= b;
        e >>= 1;
    }
    if n < 0 { 1.0 / r } else { r }
}

/// Specific gas constant of water, J/(kg K), Eq. (1).
pub const R: f64 = 461.526;
/// Critical temperature, K, Eq. (2).
pub const TC: f64 = 647.096;
/// Critical pressure, Pa, Eq. (3).
pub const PC: f64 = 22.064e6;
/// Critical density, kg/m3, Eq. (4).
pub const RHOC: f64 = 322.0;
/// Lowest temperature of IF97, K (section 2).
pub const T_MIN: f64 = 273.15;
/// Upper temperature of Region 1 and lower temperature of the B23 line, K (Fig. 1).
pub const T_13: f64 = 623.15;
/// Upper temperature of the B23 line, K (section 4).
pub const T_B23_MAX: f64 = 863.15;
/// Upper temperature of Region 2, K (Fig. 1); above it is Region 5, not built.
pub const T_MAX: f64 = 1073.15;
/// Upper pressure of Regions 1 and 2, Pa (section 2).
pub const P_MAX: f64 = 100e6;
/// Boundary between subregions 2a and 2b of the backward equations, Pa (section 6.3).
pub const P_2AB: f64 = 4e6;
/// Boundary between subregions 2b and 2c of T(p,s), J/(kg K) (section 6.3).
pub const S_2BC: f64 = 5.85e3;

/// The basic equation a state is evaluated with.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Region {
    /// Region 1, Eq. (7): the liquid.
    One,
    /// Region 2, Eq. (15): the vapour (and the supercritical states below the B23 line or above 863.15 K).
    Two,
    /// The supplementary equation for the metastable vapour, Eq. (18).
    TwoMetastable,
}

/// Properties of one phase at (T, p), per kilogram.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Props {
    pub region: Region,
    /// Temperature, K.
    pub t: f64,
    /// Pressure, Pa.
    pub p: f64,
    /// Specific volume, m3/kg.
    pub v: f64,
    /// Specific enthalpy, J/kg.
    pub h: f64,
    /// Specific internal energy, J/kg.
    pub u: f64,
    /// Specific entropy, J/(kg K).
    pub s: f64,
    /// Specific Gibbs energy, J/kg.
    pub g: f64,
    /// Specific isobaric heat capacity, J/(kg K).
    pub cp: f64,
    /// Specific isochoric heat capacity, J/(kg K).
    pub cv: f64,
    /// Speed of sound, m/s.
    pub w: f64,
}

impl Props {
    /// Density, kg/m3.
    pub fn density(&self) -> f64 {
        1.0 / self.v
    }
}

/// Why IF97 refused a state.
#[derive(Clone, Debug, PartialEq)]
pub enum If97Error {
    /// A temperature, pressure, enthalpy, entropy or vapour fraction that is not a usable number.
    InvalidInput { what: &'static str, value: f64 },
    /// Outside the range of IF97 (273.15 to 1073.15 K, up to 100 MPa).
    OutOfRange { t: f64, p: f64 },
    /// In Region 3 (not built).
    Region3 { t: f64, p: f64 },
    /// Above 1073.15 K: Region 5 (not built).
    Region5 { t: f64, p: f64 },
    /// A pressure or enthalpy / entropy for which no state of Regions 1, 2 or 4 exists.
    NoState { what: String },
}

impl fmt::Display for If97Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput { what, value } => write!(f, "invalid {what}: {value}"),
            Self::OutOfRange { t, p } => write!(
                f,
                "{t} K, {p} Pa is outside IAPWS-IF97 (273.15 to 1073.15 K, up to 100 MPa)"
            ),
            Self::Region3 { t, p } => write!(
                f,
                "{t} K, {p} Pa is in IAPWS-IF97 Region 3 (near the critical point), which this engine does not have"
            ),
            Self::Region5 { t, p } => write!(
                f,
                "{t} K, {p} Pa is in IAPWS-IF97 Region 5 (above 1073.15 K), which this engine does not have"
            ),
            Self::NoState { what } => write!(f, "{what}"),
        }
    }
}

impl std::error::Error for If97Error {}

/// A dimensionless Gibbs energy and its derivatives (the footnote of Tables 3 and 12).
#[derive(Clone, Copy, Default)]
struct Gamma {
    g: f64,
    p: f64,
    pp: f64,
    t: f64,
    tt: f64,
    pt: f64,
}

/// Saturation pressure, Pa, at `t` in K: Region 4, Eq. (30) (`fs_components`, task M1-7).
pub fn psat(t: f64) -> f64 {
    VapourPressure::Iapws97Region4.psat(t)
}

/// Saturation temperature, K, at `p` in Pa: Region 4, Eq. (31).
pub fn tsat(p: f64) -> f64 {
    VapourPressure::Iapws97Region4.tsat(p)
}

/// Lowest pressure of Region 4, Pa: p_s(273.15 K) by Eq. (30).
pub fn psat_min() -> f64 {
    VapourPressure::Iapws97Region4.p_range().0
}

/// Saturation pressure at 623.15 K, Pa: the highest pressure of the Region 1 - Region 2 saturation line.
pub fn p_13() -> f64 {
    psat(T_13)
}

/// The B23 line: pressure, Pa, at `t` in K, Eq. (5).
pub fn b23_p(t: f64) -> f64 {
    let n = &coeffs::B23;
    (n[0] + n[1] * t + n[2] * t * t) * 1e6
}

/// The B23 line: temperature, K, at `p` in Pa, Eq. (6).
pub fn b23_t(p: f64) -> f64 {
    let n = &coeffs::B23;
    n[3] + ((p * 1e-6 - n[4]) / n[2]).sqrt()
}

/// The B2bc line: pressure, Pa, at `h` in J/kg, Eq. (20).
pub fn b2bc_p(h: f64) -> f64 {
    let n = &coeffs::B2BC;
    let eta = h * 1e-3;
    (n[0] + n[1] * eta + n[2] * eta * eta) * 1e6
}

/// The B2bc line: enthalpy, J/kg, at `p` in Pa, Eq. (21).
pub fn b2bc_h(p: f64) -> f64 {
    let n = &coeffs::B2BC;
    (n[3] + ((p * 1e-6 - n[4]) / n[2]).sqrt()) * 1e3
}

/// Region 1, Eq. (7) and Table 4: gamma(pi, tau) with pi = p / 16.53 MPa, tau = 1386 K / T.
fn gamma1(pi: f64, tau: f64) -> Gamma {
    let (a, b) = (7.1 - pi, tau - 1.222);
    let mut r = Gamma::default();
    for &(i, j, n) in &coeffs::R1 {
        let (fi, fj) = (f64::from(i), f64::from(j));
        let ai = ipow(a, i);
        let ai1 = ipow(a, i - 1);
        let bj = ipow(b, j);
        let bj1 = ipow(b, j - 1);
        r.g += n * ai * bj;
        r.p -= n * fi * ai1 * bj;
        r.pp += n * fi * (fi - 1.0) * ipow(a, i - 2) * bj;
        r.t += n * ai * fj * bj1;
        r.tt += n * ai * fj * (fj - 1.0) * ipow(b, j - 2);
        r.pt -= n * fi * ai1 * fj * bj1;
    }
    r
}

/// Region 1 at (T, p): Eq. (7), properties by Table 3. No range check.
pub fn region1(t: f64, p: f64) -> Props {
    let (pi, tau) = (p / 16.53e6, 1386.0 / t);
    let g = gamma1(pi, tau);
    let rt = R * t;
    let d = g.p - tau * g.pt;
    Props {
        region: Region::One,
        t,
        p,
        v: pi * g.p * rt / p,
        h: rt * tau * g.t,
        u: rt * (tau * g.t - pi * g.p),
        s: R * (tau * g.t - g.g),
        g: rt * g.g,
        cp: -R * tau * tau * g.tt,
        cv: R * (-tau * tau * g.tt + d * d / g.pp),
        w: (rt * g.p * g.p / (d * d / (tau * tau * g.tt) - g.pp)).sqrt(),
    }
}

/// Ideal-gas part of Region 2, Eq. (16) and Table 13, with the given coefficients n1 and n2 (Table 10 or its
/// footnote a); pi = p / 1 MPa, tau = 540 K / T.
fn gamma2_ideal(pi: f64, tau: f64, n12: [f64; 2]) -> Gamma {
    let mut r = Gamma {
        g: math::ln(pi),
        p: 1.0 / pi,
        pp: -1.0 / (pi * pi),
        ..Gamma::default()
    };
    for (k, &(j, n)) in coeffs::R2_IDEAL.iter().enumerate() {
        let n = if k < 2 { n12[k] } else { n };
        let fj = f64::from(j);
        r.g += n * ipow(tau, j);
        r.t += n * fj * ipow(tau, j - 1);
        r.tt += n * fj * (fj - 1.0) * ipow(tau, j - 2);
    }
    r
}

/// Residual part of Region 2, Eq. (17) or (19), Tables 14 and 17.
fn gamma2_res(pi: f64, tau: f64, table: &[(i32, i32, f64)]) -> Gamma {
    let b = tau - 0.5;
    let mut r = Gamma::default();
    for &(i, j, n) in table {
        let (fi, fj) = (f64::from(i), f64::from(j));
        let pii = ipow(pi, i);
        let pii1 = ipow(pi, i - 1);
        let bj = ipow(b, j);
        let bj1 = ipow(b, j - 1);
        r.g += n * pii * bj;
        r.p += n * fi * pii1 * bj;
        r.pp += n * fi * (fi - 1.0) * ipow(pi, i - 2) * bj;
        r.t += n * pii * fj * bj1;
        r.tt += n * pii * fj * (fj - 1.0) * ipow(b, j - 2);
        r.pt += n * fi * pii1 * fj * bj1;
    }
    r
}

fn region2_with(t: f64, p: f64, region: Region) -> Props {
    let (pi, tau) = (p / 1e6, 540.0 / t);
    let (o, r) = match region {
        Region::TwoMetastable => {
            let n = coeffs::R2_META_IDEAL_N12;
            (
                gamma2_ideal(pi, tau, [n[0].1, n[1].1]),
                gamma2_res(pi, tau, &coeffs::R2_META_RES),
            )
        }
        _ => (
            gamma2_ideal(pi, tau, [coeffs::R2_IDEAL[0].1, coeffs::R2_IDEAL[1].1]),
            gamma2_res(pi, tau, &coeffs::R2_RES),
        ),
    };
    let rt = R * t;
    let gt = o.t + r.t;
    let gtt = o.tt + r.tt;
    let a = 1.0 + pi * r.p - tau * pi * r.pt;
    let c = 1.0 - pi * pi * r.pp;
    Props {
        region,
        t,
        p,
        v: pi * (o.p + r.p) * rt / p,
        h: rt * tau * gt,
        u: rt * (tau * gt - pi * (o.p + r.p)),
        s: R * (tau * gt - (o.g + r.g)),
        g: rt * (o.g + r.g),
        cp: -R * tau * tau * gtt,
        cv: R * (-tau * tau * gtt - a * a / c),
        w: (rt * (1.0 + 2.0 * pi * r.p + pi * pi * r.p * r.p) / (c + a * a / (tau * tau * gtt))).sqrt(),
    }
}

/// Region 2 at (T, p): Eq. (15), properties by Table 12. No range check.
pub fn region2(t: f64, p: f64) -> Props {
    region2_with(t, p, Region::Two)
}

/// The metastable vapour at (T, p): Eq. (18), properties by Table 12. Valid from the saturated-vapour line to the
/// 5 % equilibrium moisture line, from the triple-point pressure up to 10 MPa (section 6.2). No range check.
pub fn region2_metastable(t: f64, p: f64) -> Props {
    region2_with(t, p, Region::TwoMetastable)
}

/// The region of a stable state (T, p) (Fig. 1). At p = p_s(T) below 623.15 K the state is Region 1 (the
/// release's range of Region 1 includes the saturation line); a saturated vapour is asked for by
/// [`region2`] directly.
pub fn region_of(t: f64, p: f64) -> Result<Region, If97Error> {
    if !(t.is_finite() && t > 0.0) {
        return Err(If97Error::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    if !(p.is_finite() && p > 0.0) {
        return Err(If97Error::InvalidInput {
            what: "pressure",
            value: p,
        });
    }
    if t < T_MIN || p > P_MAX {
        return Err(If97Error::OutOfRange { t, p });
    }
    if t > T_MAX {
        return Err(If97Error::Region5 { t, p });
    }
    if t <= T_13 {
        return Ok(if p >= psat(t) { Region::One } else { Region::Two });
    }
    if t <= T_B23_MAX && p > b23_p(t) {
        return Err(If97Error::Region3 { t, p });
    }
    Ok(Region::Two)
}

/// Properties of the stable state at (T, p), Regions 1 and 2; Regions 3 and 5 and states outside IF97 refused.
pub fn props_pt(t: f64, p: f64) -> Result<Props, If97Error> {
    Ok(match region_of(t, p)? {
        Region::One => region1(t, p),
        _ => region2(t, p),
    })
}

/// Region 1, backward T(p,h), Eq. (11): K at `p` in Pa and `h` in J/kg. No range check.
pub fn region1_t_ph(p: f64, h: f64) -> f64 {
    let (pi, eta) = (p * 1e-6, h / 2500e3);
    coeffs::R1_TPH
        .iter()
        .map(|&(i, j, n)| n * ipow(pi, i) * ipow(eta + 1.0, j))
        .sum()
}

/// Region 1, backward T(p,s), Eq. (13): K at `p` in Pa and `s` in J/(kg K). No range check.
pub fn region1_t_ps(p: f64, s: f64) -> f64 {
    let (pi, sigma) = (p * 1e-6, s * 1e-3);
    coeffs::R1_TPS
        .iter()
        .map(|&(i, j, n)| n * ipow(pi, i) * ipow(sigma + 2.0, j))
        .sum()
}

/// Region 2, backward T(p,h), Eqs. (22) to (24): K at `p` in Pa and `h` in J/kg. The subregion is 2a up to
/// 4 MPa, else 2b at or above the B2bc enthalpy, else 2c. No range check.
pub fn region2_t_ph(p: f64, h: f64) -> f64 {
    let (pi, eta) = (p * 1e-6, h / 2000e3);
    let sum = |table: &[(i32, i32, f64)], a: f64, b: f64| -> f64 {
        table.iter().map(|&(i, j, n)| n * ipow(a, i) * ipow(b, j)).sum()
    };
    if p <= P_2AB {
        sum(&coeffs::R2A_TPH, pi, eta - 2.1)
    } else if h >= b2bc_h(p) {
        sum(&coeffs::R2B_TPH, pi - 2.0, eta - 2.6)
    } else {
        sum(&coeffs::R2C_TPH, pi + 25.0, eta - 1.8)
    }
}

/// Region 2, backward T(p,s), Eqs. (25) to (27): K at `p` in Pa and `s` in J/(kg K). The subregion is 2a up to
/// 4 MPa, else 2b at or above 5.85 kJ/(kg K), else 2c. No range check.
pub fn region2_t_ps(p: f64, s: f64) -> f64 {
    let pi = p * 1e-6;
    if p <= P_2AB {
        let sigma = s / 2e3;
        coeffs::R2A_TPS
            .iter()
            .map(|&(i, j, n)| n * math::pow(pi, i) * ipow(sigma - 2.0, j))
            .sum()
    } else if s >= S_2BC {
        let sigma = s / 0.7853e3;
        coeffs::R2B_TPS
            .iter()
            .map(|&(i, j, n)| n * ipow(pi, i) * ipow(10.0 - sigma, j))
            .sum()
    } else {
        let sigma = s / 2.9251e3;
        coeffs::R2C_TPS
            .iter()
            .map(|&(i, j, n)| n * ipow(pi, i) * ipow(2.0 - sigma, j))
            .sum()
    }
}
