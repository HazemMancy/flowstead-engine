//! Reference-fluid thermal conductivity correlations of the Rice-Teja library (D148 stage 2), each read from its paper's
//! page image and verified against the paper's own check values (tests in `super`).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! In use each reference gives its background only (dilute + residual); n-hexane and n-heptane add their paper's
//! empirical critical enhancement (D148, Q-RT6 revised (a)). Every function takes K and mol/m3 and returns W/(m K).

use super::eos_data as eos;
use super::helmholtz::Helmholtz;
use fs_numerics::math;

/// One library member: database key (CAS), its EOS, its correlation and the range the correlation and EOS hold.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Reference {
    pub name: &'static str,
    pub cas: &'static str,
    pub eos: &'static Helmholtz,
    /// Background (and, for n-hexane and n-heptane, the empirical enhancement), W/(m K) from K and mol/m3.
    pub conductivity: fn(f64, f64) -> f64,
    /// K and Pa: lowest temperature and highest pressure of the correlation and its EOS together.
    pub t_min: f64,
    pub p_max: f64,
}

/// Assael form: dilute `l0` (mW/(m K)) plus `sum (B1_i + B2_i Tr) (rho/rho_c)^i`, i = 1.., in W/(m K).
fn residual(tr: f64, dr: f64, b1: &[f64], b2: &[f64]) -> f64 {
    let mut s = 0.0;
    let mut di = 1.0;
    for (a, b) in b1.iter().zip(b2) {
        di *= dr;
        s += (a + b * tr) * di;
    }
    s
}

fn poly(x: f64, c: &[f64]) -> f64 {
    c.iter().rev().fold(0.0, |acc, a| acc * x + a)
}

/// Empirical critical enhancement, `C1/(C2 + |Tr - 1|) exp(-(C3 (rho/rho_c - 1))^2)`, W/(m K).
fn empirical(tr: f64, dr: f64, c: (f64, f64, f64)) -> f64 {
    let (c1, c2, c3) = c;
    c1 / (c2 + (tr - 1.0).abs()) * math::exp(-(c3 * (dr - 1.0)) * (c3 * (dr - 1.0)))
}

/// n-hexane, Assael et al. 2013: eq 6 (p. 013106-4), Table 2 (p. 013106-5), eq 12 with C1 0.6e-3, C2 7.0e-2, C3 1.8
/// (p. 013106-7); Tc 507.82 K, rho_c 233.18 kg/m3; density from Span-Wagner 2003.
pub(crate) fn hexane(t: f64, rho: f64) -> f64 {
    let tr = t / 507.82;
    let dr = rho * eos::HEXANE.molar_mass / 233.18;
    poly(tr, &[6.6742, -23.7619, 72.0155, -18.3714]) / 1000.0
        + residual(
            tr,
            dr,
            &[-3.01408e-2, 1.67975e-1, -1.29739e-1, 3.82833e-2, -3.70294e-3],
            &[2.18208e-2, -1.00833e-1, 7.74180e-2, -2.15945e-2, 2.12487e-3],
        )
        + empirical(tr, dr, (0.6e-3, 7.0e-2, 1.8))
}

/// n-heptane, Assael et al. 2013: eq 6 (p. 023101-5, rational in Tr), Table 2 (p. 023101-6), eq 13 with C1 0.7e-3,
/// C2 7.0e-2, C3 1.8 (p. 023101-8); Tc 540.13 K, rho_c 232.00 kg/m3; density from Span-Wagner 2003.
pub(crate) fn heptane(t: f64, rho: f64) -> f64 {
    let tr = t / 540.13;
    let dr = rho * eos::HEPTANE.molar_mass / 232.00;
    poly(tr, &[-1.83367, 16.2572, -39.0996, 47.8594, 15.1925, -3.39115])
        / poly(tr, &[0.250611, -0.320871, 1.0])
        / 1000.0
        + residual(
            tr,
            dr,
            &[5.17785e-2, -9.24052e-2, 5.11484e-2, -7.76896e-3, 1.21637e-4],
            &[-7.72433e-3, 2.18899e-2, 1.71725e-3, -7.91642e-3, 1.83379e-3],
        )
        + empirical(tr, dr, (0.7e-3, 7.0e-2, 1.8))
}

/// Benzene, Assael et al. 2012: eq 6 (p. 043102-5, rational), Table 2 (p. 043102-6); Tc 562.02 K, rho_c 304.792 kg/m3
/// (p. 043102-3); density from Thol et al. 2012. Background only: the eq 12 row stays 0.0026 high (D148 Q-RT6).
pub(crate) fn benzene(t: f64, rho: f64) -> f64 {
    let tr = t / 562.02;
    let dr = rho * eos::BENZENE.molar_mass / 304.792;
    poly(tr, &[101.404, -521.440, 868.266]) / poly(tr, &[1.0, 9.714, 1.467]) / 1000.0
        + residual(
            tr,
            dr,
            &[2.82489e-2, -7.73415e-2, 7.14001e-2, -2.36798e-2, 3.00875e-3],
            &[-1.19268e-2, 8.33389e-2, -8.98176e-2, 3.63025e-2, -4.90052e-3],
        )
}

/// Toluene, Assael et al. 2012: eq 6 (p. 023101-6, dilute polynomial in T, mW), Table 3 (p. 023101-7); Tc 591.75 K,
/// rho_c 291.992 kg/m3 (p. 023101-5); density from Lemmon-Span 2006.
pub(crate) fn toluene(t: f64, rho: f64) -> f64 {
    let dr = rho * eos::TOLUENE.molar_mass / 291.992;
    poly(t, &[5.8808, -6.1693e-2, 3.4151e-4, -3.0420e-7, 1.2868e-10, -2.1303e-14]) / 1000.0
        + residual(
            t / 591.75,
            dr,
            &[
                -5.18530e-2,
                1.33846e-1,
                -1.20446e-1,
                5.30211e-2,
                -1.00604e-2,
                6.33457e-4,
            ],
            &[
                5.17449e-2,
                -1.21902e-1,
                1.37748e-1,
                -7.32792e-2,
                1.72914e-2,
                -1.38585e-3,
            ],
        )
}

/// Ethylbenzene, Mylona et al. 2014: eq 18 (p. 043104-16, rational, mW), Table 18 (p. 043104-17, mW); Tc 617.12 K,
/// rho_c 291.00 kg/m3 (p. 043104-15); density from Zhou et al. 2012.
pub(crate) fn ethylbenzene(t: f64, rho: f64) -> f64 {
    let tr = t / 617.12;
    let dr = rho * eos::ETHYLBENZENE.molar_mass / 291.0;
    (poly(tr, &[-1.10708, 10.8026, -28.9015, 41.9227, 20.9133, -4.01492]) / poly(tr, &[0.259475, -0.343879, 1.0])
        + residual(
            tr,
            dr,
            &[-49.7837, 106.739, -68.5137, 22.6133, -2.79455],
            &[66.3073, -146.279, 121.439, -46.2245, 6.58554],
        ))
        / 1000.0
}

/// Mylona et al. 2014 form: dilute `num(Tr)/den(Tr)` and `sum (B1_i + B2_i Tr) (rho/rho_c)^i`, both mW/(m K);
/// Tc in K, rho_c in kg/m3.
struct Mylona {
    tc: f64,
    rhoc: f64,
    num: &'static [f64],
    den: &'static [f64],
    b1: &'static [f64],
    b2: &'static [f64],
}

impl Mylona {
    fn lambda(&self, t: f64, rho: f64, eos: &Helmholtz) -> f64 {
        let tr = t / self.tc;
        (poly(tr, self.num) / poly(tr, self.den) + residual(tr, rho * eos.molar_mass / self.rhoc, self.b1, self.b2))
            / 1000.0
    }
}

/// o-xylene, Mylona et al. 2014: eq 12 (p. 043104-6), Table 3 (p. 043104-7); Tc and rho_c (p. 043104-6); density
/// from Zhou et al. 2012.
const O_XYLENE: Mylona = Mylona {
    tc: 630.259,
    rhoc: 285.00,
    num: &[-0.837488, 12.7856, -37.1925, 63.9548, -4.43443],
    den: &[0.262226, -0.490519, 1.0],
    b1: &[-34.6292, 75.7735, -67.4378, 27.6950, -3.74238],
    b2: &[45.5879, -59.4473, 55.0012, -25.5522, 4.18805],
};

/// m-xylene, Mylona et al. 2014: eq 14 (p. 043104-10), Table 8 (p. 043104-11); Tc and rho_c (p. 043104-9).
const M_XYLENE: Mylona = Mylona {
    tc: 616.89,
    rhoc: 282.9297,
    num: &[0.242107, 13.522, -123.168, 296.882, -107.973, 18.686, -1.29167],
    den: &[-0.850118, 3.11646, 0.0001],
    b1: &[-67.9314, 225.778, -185.693, 61.9006, -7.11664],
    b2: &[59.2537, -162.626, 133.036, -44.9051, 5.61860],
};

/// p-xylene, Mylona et al. 2014: eq 16 (p. 043104-13), Table 13 (p. 043104-14); Tc and rho_c (p. 043104-12).
const P_XYLENE: Mylona = Mylona {
    tc: 616.168,
    rhoc: 286.00,
    num: &[-3.88568, 29.4648, -81.5299, 77.1534, 7.55487, -3.8897, 0.406892],
    den: &[0.00404188, -0.424893, 1.0],
    b1: &[-101.022, 224.828, -159.100, 49.9490, -5.62422],
    b2: &[107.531, -205.499, 150.348, -50.2584, 6.44051],
};

pub(crate) fn o_xylene(t: f64, rho: f64) -> f64 {
    O_XYLENE.lambda(t, rho, &eos::O_XYLENE)
}

pub(crate) fn m_xylene(t: f64, rho: f64) -> f64 {
    M_XYLENE.lambda(t, rho, &eos::M_XYLENE)
}

pub(crate) fn p_xylene(t: f64, rho: f64) -> f64 {
    P_XYLENE.lambda(t, rho, &eos::P_XYLENE)
}

/// Huber and Perkins 2005 form: dilute `sum a_k Tr^k` (Table 2, p. 49) and `sum (B1_i + B2_i Tr) (rho/rho_c)^i`
/// (Table 3, p. 51), both W/(m K).
fn huber_perkins(t: f64, rho_kg: f64, tc: f64, rhoc: f64, a: &[f64], b1: &[f64], b2: &[f64]) -> f64 {
    let tr = t / tc;
    poly(tr, a) + residual(tr, rho_kg / rhoc, b1, b2)
}

/// n-octane, Huber and Perkins 2005; Tc 569.32 K, rho_c 234.9 kg/m3 (p. 50); density from Span-Wagner 2003.
pub(crate) fn octane(t: f64, rho: f64) -> f64 {
    huber_perkins(
        t,
        rho * eos::OCTANE.molar_mass,
        569.32,
        234.9,
        &[7.7293e-3, -3.7114e-2, 9.7758e-2, -2.8871e-2],
        &[0.285553e-1, -0.171398e-1, 0.659971e-2],
        &[-0.926155e-2, 0.0, 0.153496e-2],
    )
}

/// n-nonane, Huber and Perkins 2005; Tc 594.55 K, rho_c 232.14 kg/m3 (p. 51); density from Lemmon-Span 2006.
pub(crate) fn nonane(t: f64, rho: f64) -> f64 {
    huber_perkins(
        t,
        rho * eos::NONANE.molar_mass,
        594.55,
        232.14,
        &[8.7877e-3, -4.1351e-2, 1.0479e-1, -3.2003e-2],
        &[4.90087596e-3, -8.07305471e-3, 5.57430614e-3],
        &[9.96486280e-3, 0.0, 0.0],
    )
}

/// n-decane, Huber and Perkins 2005: Table 2 (p. 49), Table 3 (p. 51); Tc 617.7 K, rho_c 233.34 kg/m3 (p. 53);
/// density from Lemmon-Span 2006.
pub(crate) fn decane(t: f64, rho: f64) -> f64 {
    huber_perkins(
        t,
        rho * eos::DECANE.molar_mass,
        617.7,
        233.34,
        &[1.05542680e-2, -5.14530090e-2, 1.18978971e-1, -3.72442104e-2],
        &[-2.94394112e-2, 4.99245356e-2, -1.42700394e-2, 1.50827597e-3],
        &[1.50509474e-2, 0.0, -1.38857133e-2, 4.33326339e-3],
    )
}

/// n-dodecane, Huber, Laesecke and Perkins 2004 (p. 974): dilute `sum A_k Tr^k`, residual
/// `sum (B_i1 + B_i2 Tr) (rho/rho_c)^i` with rho_c 1.33 mol/L, Tc 658.1 K; density from Lemmon-Huber 2004.
pub(crate) fn dodecane(t: f64, rho: f64) -> f64 {
    let tr = t / 658.1;
    poly(tr, &[0.436343e-2, -0.264054e-1, 0.922394e-1, -0.291756e-1])
        + residual(
            tr,
            rho / 1330.0,
            &[0.693347e-1, -0.331695e-1, 0.676165e-2],
            &[-0.280792e-1, 0.173922e-2, 0.309558e-2],
        )
}

/// Propane, Marsh, Perkins and Ramires 2002: eq 5 with Table 4 and eq 7 with the Table 6 background (p. 937), the
/// simplified-crossover form the paper recommends (p. 939), background only under Q-RT6 (D148 Q-RT15, amending Q-P1);
/// Tc 369.82 K, rho_c 5.000 mol/L (p. 936); density from Lemmon et al. 2009.
pub(crate) fn propane(t: f64, rho: f64) -> f64 {
    propane_at(t, rho, 369.82, 369.82, 5000.0)
}

/// `propane` at given constants (K for the dilute and the residual terms, mol/m3), so the test can meet CoolProp at its
/// own.
pub(crate) fn propane_at(t: f64, rho: f64, tc_dilute: f64, tc: f64, rhoc: f64) -> f64 {
    poly(t / tc_dilute, &[-1.24778e-3, 8.16371e-3, 1.99374e-2])
        + residual(
            t / tc,
            rho / rhoc,
            &[-3.69500e-2, 1.48658e-1, -1.19986e-1, 4.12431e-2, -4.86905e-3],
            &[4.82798e-2, -1.35636e-1, 1.17588e-1, -4.36911e-2, 6.16079e-3],
        )
}

/// n-butane, Perkins et al. 2002: eq 5 with Table 4 (p. 1267) and eq 7 with the Table 6 background (p. 1268), the
/// simplified-crossover form the paper recommends (p. 1270), background only under Q-RT6 (D148 Q-RT14); Tc 425.12 K
/// and rho_c 3.920 mol/L as printed (p. 1267); density from Younglove and Ely 1987, the EOS Perkins used (p. 1265).
pub(crate) fn butane(t: f64, rho: f64) -> f64 {
    butane_at(t, rho, 425.12, 3920.0)
}

/// `butane` at given critical constants (K, mol/m3), so the test can meet CoolProp at its own.
pub(crate) fn butane_at(t: f64, rho: f64, tc: f64, rhoc: f64) -> f64 {
    let tr = t / tc;
    poly(tr, &[1.62676e-3, 9.75703e-4, 2.89887e-2])
        + residual(
            tr,
            rho / rhoc,
            &[-3.04337e-2, 1.65820e-1, -1.48144e-1, 5.25500e-2, -6.29367e-3],
            &[4.18357e-2, -1.47163e-1, 1.33542e-1, -4.85489e-2, 6.44307e-3],
        )
}

/// Friend's Eucken dilute gas (eqs 10a, 12, 13a, 14) for methane (1989) and ethane (1991): `eta0` in uPa s from the
/// 11-6-8 collision integral, then `c0 eta0 (3.75 - f_int (tau^2 phi0_tt + 1.5))` in mW/(m K).
struct FriendDilute {
    tc: f64,
    eps_k: f64,
    eta_c: f64,
    lambda_c: f64,
    f1: f64,
    f2: f64,
    /// Ideal-gas Helmholtz Q2..Q7 (eq 7 of 1989, eq 3 of 1991).
    q: [f64; 6],
}

/// Table 8 of both papers (they are identical): coefficients C1..C9 of eq 12.
const OMEGA22: [f64; 9] = [
    -3.0328138281,
    16.918880086,
    -37.189364917,
    41.288861858,
    -24.615921140,
    8.9488430959,
    -1.8739245042,
    0.20966101390,
    -9.6570437074e-3,
];

impl FriendDilute {
    /// uPa s.
    fn eta0(&self, t: f64) -> f64 {
        let ts = t / self.eps_k;
        let mut s = 0.0;
        for (i, c) in OMEGA22.iter().enumerate() {
            s += c * math::pow(ts, i as f64 / 3.0 - 1.0);
        }
        self.eta_c * math::pow(ts, 0.5) * s
    }
    /// tau^2 d^2 phi0 / d tau^2.
    fn tau2_phi0_tt(&self, tau: f64) -> f64 {
        let [q2, q3, q4, q5, q6, q7] = self.q;
        let e = math::exp(q7 * tau);
        -q2 + 4.0 / 9.0 * q3 * math::pow(tau, -1.0 / 3.0)
            + 10.0 / 9.0 * q4 * math::pow(tau, -2.0 / 3.0)
            + 2.0 * q5 / tau
            - q6 * q7 * q7 * tau * tau * e / ((1.0 - e) * (1.0 - e))
    }
    /// mW/(m K).
    fn lambda0(&self, t: f64) -> f64 {
        let f_int = self.f1 + self.f2 * self.eps_k / t;
        self.lambda_c * self.eta0(t) * (3.75 - f_int * (self.tau2_phi0_tt(self.tc / t) + 1.5))
    }
}

/// Methane, Friend, Ely and Ingham 1989: Table 1 (p. 590), Table 4 (p. 593), Table 8 and eqs 10a, 13a, 14 (p. 596).
const METHANE_DILUTE: FriendDilute = FriendDilute {
    tc: 190.551,
    eps_k: 174.0,
    eta_c: 10.50,
    lambda_c: 0.51826,
    f1: 1.458850,
    f2: -0.4377162,
    q: [2.5998324, -3.3854083, 1.6900979, -0.3911541, 4.7206715, -10.543907],
};

/// Ethane, Friend, Ingham and Ely 1991: Table 1 (p. 281), Table 3 (p. 288), eq 10a (p. 289), eq 13a (p. 290),
/// Table 8 (p. 291).
const ETHANE_DILUTE: FriendDilute = FriendDilute {
    tc: 305.33,
    eps_k: 245.0,
    eta_c: 12.0085,
    lambda_c: 0.276505,
    f1: 1.7104147,
    f2: -0.6936482,
    q: [3.8159476, 8.6021299, -3.3075735, -0.55956678, 5.0722267, -5.5074874],
};

/// Methane's delta_sigma* in eq 16 (p. 597) away from the saturated vapour: the paper prints 11; its own Table A3
/// (pp. 632-637) is reproduced, to half a unit at all 278 single-phase states, only with 1, the limit of
/// rho_sigma,V/rho_c at Tc. A misprint correction, not a fit: D148 Q-RT9 and docs/DATA_SOURCES.md section 3.
pub(crate) const METHANE_DELTA_SIGMA_OTHERWISE: f64 = 1.0;

/// Methane saturated-vapour density, eqs 3 and 5a with Table 3 (p. 592), mol/m3.
fn methane_rho_sigma_v(t: f64) -> f64 {
    let (tc, pc, rhoc, r) = (190.551, 4.5992e6, 10139.0, 8.314510);
    let ts = (tc - t) / tc;
    let p_sigma = math::exp(
        -6.589879 * ts / (1.0 - ts) + 0.6355175 * ts + 11.31028 * math::pow(ts, 1.90) - 10.38720 * ts * ts
            + 3.393075 * ts * ts * ts,
    );
    let zc = pc / (r * tc * rhoc);
    let b = 0.355;
    let frac =
        (-0.7377483 * math::pow(ts, b) - 1.241532 * math::pow(ts, 2.0 * b) - 1.649972 * (ts + math::pow(ts, 4.0))
            + 2.281949 * ts * ts)
            / (1.0 + 1.439570 * ts);
    rhoc * math::pow(1.0 - ts, 7.0)
        / (1.0 - 1.0 / zc * (1.0 - math::pow(1.0 - ts, 8.0) / p_sigma) + (1.0 - 1.0 / zc) * frac)
}

/// Methane background, eqs 9, 13a, 16, 17a and Table 9 (pp. 596-597); density from Friend's SWEOS.
pub(crate) fn methane(t: f64, rho: f64) -> f64 {
    let (tc, rhoc) = (190.551, 10139.0);
    let d = rho / rhoc;
    let tau = tc / t;
    let ds = if t < tc && rho < rhoc {
        methane_rho_sigma_v(t) / rhoc
    } else {
        METHANE_DELTA_SIGMA_OTHERWISE
    };
    let j = [
        (1.0, 0.0, 2.4149207),
        (3.0, 0.0, 0.55166331),
        (4.0, 0.0, -0.52837734),
        (4.0, 1.0, 0.073809553),
        (5.0, 0.0, 0.24465507),
        (5.0, 1.0, -0.047613626),
    ];
    let mut s = 1.5554612 * d * d / ds;
    for (r, e, c) in j {
        s += c * math::pow(d, r) * math::pow(tau, e);
    }
    (METHANE_DILUTE.lambda0(t) + 6.29638 * s) / 1000.0
}

/// Ethane background, eqs 9, 13a, 17 and Table 9 (pp. 290-292); density from Friend's SWEOS.
pub(crate) fn ethane(t: f64, rho: f64) -> f64 {
    let d = rho / 6870.0;
    let tau = 305.33 / t;
    let j = [
        (1.0, 0.0, 0.96084322),
        (2.0, 0.0, 2.7500235),
        (3.0, 0.0, -0.026609289),
        (4.0, 0.0, -0.078146729),
        (5.0, 0.0, 0.21881339),
        (1.0, 1.5, 2.3849563),
        (3.0, 1.0, -0.75113971),
    ];
    let mut s = 0.0;
    for (r, e, c) in j {
        s += c * math::pow(d, r) * math::pow(tau, e);
    }
    (ETHANE_DILUTE.lambda0(t) + 4.41786 * s) / 1000.0
}

const MPA: f64 = 1e6;

/// The library (D148 rule R-L). Ranges: lowest
/// temperature (the triple point the papers give) and the lower of the correlation's and the EOS's pressure limits.
pub(crate) const LIBRARY: &[Reference] = &[
    // Friend 1989: Tt Table 1 (p. 590); conductivity to 100 MPa (abstract, p. 583).
    Reference {
        name: "methane",
        cas: "74-82-8",
        eos: &eos::METHANE,
        conductivity: methane,
        t_min: 90.6854,
        p_max: 100.0 * MPA,
    },
    // Friend 1991: Tt Table 1 (p. 281); conductivity below 70 MPa (abstract, p. 275).
    Reference {
        name: "ethane",
        cas: "74-84-0",
        eos: &eos::ETHANE,
        conductivity: ethane,
        t_min: 90.352,
        p_max: 70.0 * MPA,
    },
    // Lemmon et al. 2009: Ttp 85.525 K (eq 4); Marsh et al. 2002: to 70 MPa (title).
    Reference {
        name: "propane",
        cas: "74-98-6",
        eos: &eos::PROPANE,
        conductivity: propane,
        t_min: 85.525,
        p_max: 70.0 * MPA,
    },
    // Younglove-Ely 1987 App. C (p. 582): Tt 134.86 K, 70 MPa; Perkins et al. 2002: 135 K to 600 K, to 70 MPa (title).
    Reference {
        name: "n-butane",
        cas: "106-97-8",
        eos: &eos::BUTANE,
        conductivity: butane,
        t_min: 135.0,
        p_max: 70.0 * MPA,
    },
    // Assael et al. 2013: Tt 177.83 K (p. 013106-3); Span-Wagner 2003: data to 100 MPa only (Part II p. 47).
    Reference {
        name: "n-hexane",
        cas: "110-54-3",
        eos: &eos::HEXANE,
        conductivity: hexane,
        t_min: 177.83,
        p_max: 100.0 * MPA,
    },
    // Assael et al. 2013: Tt 182.6 K (p. 023101-4); Span-Wagner 2003: 100 MPa.
    Reference {
        name: "n-heptane",
        cas: "142-82-5",
        eos: &eos::HEPTANE,
        conductivity: heptane,
        t_min: 182.6,
        p_max: 100.0 * MPA,
    },
    // Huber-Perkins 2005: the octane EOS to 100 MPa (p. 47), no lower limit stated; the lower limit is D148 Q-RT11's.
    Reference {
        name: "n-octane",
        cas: "111-65-9",
        eos: &eos::OCTANE,
        conductivity: octane,
        t_min: OCTANE_T_MIN,
        p_max: 100.0 * MPA,
    },
    // Lemmon-Span 2006 Table 4 (p. 788): 219.7 K, 800 MPa.
    Reference {
        name: "n-nonane",
        cas: "111-84-2",
        eos: &eos::NONANE,
        conductivity: nonane,
        t_min: 219.7,
        p_max: 800.0 * MPA,
    },
    // Lemmon-Span 2006 Table 4 (p. 788): 243.5 K, 800 MPa.
    Reference {
        name: "n-decane",
        cas: "124-18-5",
        eos: &eos::DECANE,
        conductivity: decane,
        t_min: 243.5,
        p_max: 800.0 * MPA,
    },
    // Huber et al. 2004: triple point 263.59 K to 800 K, 200 MPa (abstract).
    Reference {
        name: "n-dodecane",
        cas: "112-40-3",
        eos: &eos::DODECANE,
        conductivity: dodecane,
        t_min: 263.59,
        p_max: 200.0 * MPA,
    },
    // Thol et al. 2012: 278.674 K to 725 K, 500 MPa (abstract); Assael et al. 2012: to 500 MPa (title).
    Reference {
        name: "benzene",
        cas: "71-43-2",
        eos: &eos::BENZENE,
        conductivity: benzene,
        t_min: 278.674,
        p_max: 500.0 * MPA,
    },
    // Assael et al. 2012: Tt 178 K (p. 023101-5), to 1000 MPa; Lemmon-Span 2006 Table 4 (p. 788): 500 MPa.
    Reference {
        name: "toluene",
        cas: "108-88-3",
        eos: &eos::TOLUENE,
        conductivity: toluene,
        t_min: 178.0,
        p_max: 500.0 * MPA,
    },
    // Mylona et al. 2014: Tt 178.2 K; at 700 K the correlation reaches 60 MPa (abstract, p. 043104-1).
    Reference {
        name: "ethylbenzene",
        cas: "100-41-4",
        eos: &eos::ETHYLBENZENE,
        conductivity: ethylbenzene,
        t_min: 178.2,
        p_max: 60.0 * MPA,
    },
    // Mylona et al. 2014: Tt 247.985 K (p. 043104-6); at 700 K the correlation reaches 70 MPa (abstract, p. 043104-1).
    Reference {
        name: "o-xylene",
        cas: "95-47-6",
        eos: &eos::O_XYLENE,
        conductivity: o_xylene,
        t_min: 247.985,
        p_max: 70.0 * MPA,
    },
    // Mylona et al. 2014: Tt 225.3 K (p. 043104-9); 200 MPa (abstract, p. 043104-1).
    Reference {
        name: "m-xylene",
        cas: "108-38-3",
        eos: &eos::M_XYLENE,
        conductivity: m_xylene,
        t_min: 225.3,
        p_max: 200.0 * MPA,
    },
    // Mylona et al. 2014: Tt 286.40 K (p. 043104-12); 200 MPa (abstract, p. 043104-1).
    Reference {
        name: "p-xylene",
        cas: "106-42-3",
        eos: &eos::P_XYLENE,
        conductivity: p_xylene,
        t_min: 286.40,
        p_max: 200.0 * MPA,
    },
];

/// Library members the rulings name that are not built yet: (name, CAS, why). A pair that needs one is refused rather
/// than skipped, so no fluid silently takes another pair (D148 Q-RT5).
pub(crate) const PENDING: &[(&str, &str, &str)] = &[];

/// n-octane's lowest temperature, K (D148 Q-RT11): a data-range limit, not the triple point, which no paper in hand
/// prints. Span and Wagner 2003 Part II p. 72: the octane EOS rests on saturated-liquid densities from 245 K (its other
/// data start at 258 K); Huber and Perkins 2005 state no lower limit for the conductivity correlation.
pub(crate) const OCTANE_T_MIN: f64 = 245.0;
