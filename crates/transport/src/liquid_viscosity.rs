//! Liquid viscosity (task M5-2, D144): Pedersen corresponding states (default, D141 Q3) and Lohrenz-Bray-Clark
//! (option). THERMO-DESIGN 12A.3.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Every constant is transcribed from the page images of the owner's copies (values only), cited where it is used:
//! - [LBC64] Lohrenz, Bray, Clark, J. Pet. Technol. 16 (1964) 1171-1176.
//! - [JST62] Jossi, Stiel, Thodos, AIChE J. 8 (1962) 59-63.
//! - [ST61] Stiel, Thodos, AIChE J. 7 (1961) 611-615.
//! - [P84] Pedersen, Fredenslund, Christensen, Thomassen, Chem. Eng. Sci. 39 (1984) 1011-1016.
//! - [HMH75] Hanley, McCarty, Haynes, Cryogenics 15 (1975) 413-417.
//! - [PCS24] Pedersen, Christensen, Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed. (2024), sect. 10.1
//!   (book pp. 277-286), which reprints Pedersen and Fredenslund 1987 [PF87] and McCarty's methane BWR.
//! - [PF87] Pedersen, Fredenslund, Chem. Eng. Sci. 42 (1987) 182-186: checked against the reprint (D144); its Eq. 8
//!   k3/T^(2/3) and theta = (rho - rho_c)/rho are misprints, not followed.
//! - [L04] Lindeloff, Pedersen, Ronningsen, Milter, J. Can. Pet. Technol. 43(9) (2004) 47-53: the heavy-oil
//!   correlation, built in its later form, [PCS24] Eqs. 10.33 to 10.37 (D162).
//! - [R93] Ronningsen, Energy Fuels 7 (1993) 565-573: its base equation, Eq. 13 and Table V (p. 570).
//!
//! Inputs are SI: T in K, P in Pa, critical pressure in Pa, molar mass in kg/mol, critical volume in m3/mol,
//! molar density in mol/m3. Results are in Pa s. The sources' own units (K, atm, g/mol, cP, g/cm3, mol/L) are used
//! inside, at the equations that need them.

use crate::cut_viscosity::tuning::Measured;
use fs_numerics::math;

/// 1 atm in Pa.
const ATM: f64 = 101_325.0;

/// One component's data as the liquid viscosity methods need it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LiquidComponent {
    /// Critical temperature, K.
    pub tc: f64,
    /// Critical pressure, Pa.
    pub pc: f64,
    /// Molar mass, kg/mol.
    pub molar_mass: f64,
    /// Critical volume, m3/mol (LBC only).
    pub vc: Option<f64>,
}

/// A viscosity, Pa s, with the warnings of the method (outside its validity range, D141 Q10).
#[derive(Debug, Clone, PartialEq)]
pub struct ViscosityValue {
    pub value: f64,
    pub warnings: Vec<String>,
    /// As [`crate::Transported::info`].
    pub info: Vec<String>,
    /// The measured viscosities of the phase's pseudo-components, if it has any, are in the value (D176).
    pub measured: bool,
}

/// Why a liquid viscosity could not be computed.
#[derive(Debug, Clone, PartialEq)]
pub enum LiquidViscosityError {
    /// The inputs are empty, of different lengths, or not finite and positive.
    BadInput(&'static str),
    /// LBC needs the critical volume of every component (THERMO-DESIGN 12A.1: never a silent zero).
    MissingVc { index: usize },
    /// The methane equation of state has no root at the reference state.
    NoReferenceDensity { t0: f64, p0_atm: f64 },
    /// The methane reference temperature is below [`PEDERSEN_T0_VALIDATED_MIN`] and the phase is not a characterised
    /// petroleum fluid, to which the heavy-oil correlation is limited (D156 Q-H3, D162 Q2).
    ReferenceBelowRange { t0: f64 },
    /// As above, for a characterised petroleum fluid the heavy-oil correlation cannot take either (D162 Q5).
    HeavyOilOutOfRange { t0: f64, why: String },
    /// As above, for the default method on a petroleum part below [`HEAVY_OIL_DEFAULT_API_MIN`] (D162, final ruling).
    TooHeavyForDefault { t0: f64, api: f64 },
    /// The cut-by-cut method cannot take the phase (D166).
    CutsNotPossible { why: String },
    /// Below [`HEAVY_OIL_DEFAULT_API_MIN`] with measured viscosities that do not reach this state (D176).
    MeasuredNotEnough { why: String },
}

impl LiquidViscosityError {
    pub fn text(&self) -> String {
        match self {
            Self::BadInput(s) => format!("liquid viscosity: {s}"),
            Self::MissingVc { index } => {
                format!("liquid viscosity (Lohrenz-Bray-Clark): critical volume missing for component {index}")
            }
            Self::NoReferenceDensity { t0, p0_atm } => format!(
                "liquid viscosity (Pedersen corresponding states): no methane reference density at \
                 T0 = {t0:.3} K, P0 = {p0_atm:.4} atm"
            ),
            Self::ReferenceBelowRange { t0 } => format!(
                "liquid viscosity (Pedersen corresponding states): methane reference temperature {t0:.1} K is below \
                 {PEDERSEN_T0_VALIDATED_MIN} K, the lowest validated (V058); the heavy-oil correlation used there \
                 is for phases with at least {:.0} % by mass of petroleum pseudo-components (D162)",
                HEAVY_OIL_MIN_MASS_FRACTION * 100.0
            ),
            Self::HeavyOilOutOfRange { t0, why } => format!(
                "liquid viscosity (Pedersen corresponding states): methane reference temperature {t0:.1} K is below \
                 {PEDERSEN_T0_VALIDATED_MIN} K, the lowest validated (V058), and the heavy-oil correlation does not \
                 apply: {why} (D162)"
            ),
            Self::TooHeavyForDefault { t0, api } => format!(
                "liquid viscosity (Pedersen): no viscosity method here is reliable for an oil this heavy: its petroleum part has API \
                 {api:.1}, below {HEAVY_OIL_DEFAULT_API_MIN}, and the methane reference temperature is {t0:.1} K, below \
                 {PEDERSEN_T0_VALIDATED_MIN} K. On 16 measured crudes this heavy, the 2004 heavy-oil correlation was typically \
                 off by a factor of 8 and too low, the 2024 one by a factor of 6 and mostly too low, and the cut-by-cut method was within a factor \
                 of 2 on a quarter of them and 4 times too low on average. To get a value anyway, choose one by name: pedersenCsTwu1985, \
                 pedersenCsLindeloff2004 or pedersenCsPedersen2024 (D162, D166)"
            ),
            Self::MeasuredNotEnough { why } => format!(
                "liquid viscosity (petroleum cuts): the petroleum part is below API {HEAVY_OIL_DEFAULT_API_MIN}, where the default needs \
                 measured viscosities, and those given do not reach this state: {why}. pedersenCsTwu1985, by name, gives a value anyway (D176)"
            ),
            Self::CutsNotPossible { why } => {
                format!("liquid viscosity (petroleum cuts): not possible for this phase: {why} (D166)")
            }
        }
    }
}

fn check(x: &[f64], comps: &[LiquidComponent]) -> Result<(), LiquidViscosityError> {
    if x.is_empty() || x.len() != comps.len() {
        return Err(LiquidViscosityError::BadInput("composition and component lists differ"));
    }
    if x.iter().any(|v| !v.is_finite() || *v < 0.0) {
        return Err(LiquidViscosityError::BadInput("mole fraction negative or not finite"));
    }
    let s: f64 = x.iter().sum();
    if (s - 1.0).abs() > 1e-9 {
        return Err(LiquidViscosityError::BadInput("mole fractions do not sum to one"));
    }
    if comps
        .iter()
        .any(|c| !(c.tc > 0.0 && c.pc > 0.0 && c.molar_mass > 0.0 && c.tc.is_finite() && c.pc.is_finite()))
    {
        return Err(LiquidViscosityError::BadInput(
            "critical constant or molar mass not positive",
        ));
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------------------------------
// Dilute gas: Stiel-Thodos, Herning-Zipperer, the viscosity parameter xi.
// ---------------------------------------------------------------------------------------------------------------

/// Viscosity parameter xi = Tc^(1/6) / (M^(1/2) Pc^(2/3)), Tc in K, M in g/mol, Pc in atm ([ST61] p. 612 Eq. 7 and
/// Table 1; [LBC64] Eq. 6; [PCS24] Eq. 10.45). Units 1/cP.
pub fn xi(tc: f64, m_g_mol: f64, pc_atm: f64) -> f64 {
    math::pow(tc, 1.0 / 6.0) / (m_g_mol.sqrt() * math::pow(pc_atm, 2.0 / 3.0))
}

/// Dilute-gas viscosity, cP, of a nonpolar gas ([ST61] p. 613 Eqs. 9 and 10; [LBC64] Eqs. 4A, 4B):
/// mu* xi = 34.0e-5 Tr^0.94 for Tr <= 1.5; 17.78e-5 (4.58 Tr - 1.67)^(5/8) for Tr > 1.5.
pub fn stiel_thodos(t: f64, tc: f64, m_g_mol: f64, pc_atm: f64) -> f64 {
    let tr = t / tc;
    let mu_xi = if tr <= 1.5 {
        34.0e-5 * math::pow(tr, 0.94)
    } else {
        17.78e-5 * math::pow(4.58 * tr - 1.67, 5.0 / 8.0)
    };
    mu_xi / xi(tc, m_g_mol, pc_atm)
}

/// Herning-Zipperer mixture rule ([LBC64] Eq. 7; [PCS24] Eq. 10.42): sum(x mu sqrt M) / sum(x sqrt M).
pub fn herning_zipperer(x: &[f64], mu: &[f64], m_g_mol: &[f64]) -> f64 {
    let mut num = 0.0;
    let mut den = 0.0;
    for ((xi_, mu_), m) in x.iter().zip(mu).zip(m_g_mol) {
        num += xi_ * mu_ * m.sqrt();
        den += xi_ * m.sqrt();
    }
    num / den
}

// ---------------------------------------------------------------------------------------------------------------
// Lohrenz-Bray-Clark.
// ---------------------------------------------------------------------------------------------------------------

/// The reduced-density polynomial of [JST62] p. 61 Eq. 8 (used by [LBC64] Eq. 14; [PCS24] Eq. 10.38, Table 10.3).
/// a4 = -0.040758 as [JST62] Eq. 8 and [PCS24] Table 10.3 print it; [LBC64] Eq. 14 prints -0.40758, which does not
/// reproduce [JST62]'s own table of Eq. 8 (D144).
pub const JST_A: [f64; 5] = [0.10230, 0.023364, 0.058533, -0.040758, 0.0093324];

/// Upper end of the reduced densities [JST62] fitted Eq. 8 to (its table, p. 61, rho_r 0.10 to 3.00).
pub const JST_RHO_R_MAX: f64 = 3.0;

/// (mu - mu*) xi, cP times xi, from [JST62] Eq. 8: [(mu - mu*) xi + 1e-4]^(1/4) = sum a_k rho_r^(k-1).
pub fn jst_residual(rho_r: f64) -> f64 {
    let s = JST_A[0] + rho_r * (JST_A[1] + rho_r * (JST_A[2] + rho_r * (JST_A[3] + rho_r * JST_A[4])));
    let s2 = s * s;
    s2 * s2 - 1e-4
}

/// Range of the 260 oils [LBC64] evaluated the method on (Table 4, p. 1175): 73 to 262 F, pressure to 7015 psia.
pub const LBC_T_MIN: f64 = (73.0 - 32.0) / 1.8 + 273.15;
pub const LBC_T_MAX: f64 = (262.0 - 32.0) / 1.8 + 273.15;
pub const LBC_P_MAX_PA: f64 = 7015.0 * 6894.757293168;

/// Lohrenz-Bray-Clark liquid viscosity, Pa s ([LBC64] Eqs. 4 to 7, 11, 12, 14, 15). `density` is the phase molar
/// density, mol/m3 (the reported phase density, D141 Q4, which applies to LBC only). Critical volumes are the
/// components' own (D141 Q9: no tuning; [LBC64] Eq. 13 for a C7+ fraction is not used). `p` (Pa) is used only for
/// the range warning (D144 Q9).
pub fn lbc(
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[LiquidComponent],
    density: f64,
) -> Result<ViscosityValue, LiquidViscosityError> {
    check(x, comps)?;
    if !(t > 0.0 && density > 0.0 && t.is_finite() && density.is_finite()) {
        return Err(LiquidViscosityError::BadInput("temperature or density not positive"));
    }
    let mut vc_mix = 0.0;
    for (i, (xi_, c)) in x.iter().zip(comps).enumerate() {
        let vc = c.vc.filter(|v| *v > 0.0 && v.is_finite());
        match vc {
            Some(v) => vc_mix += xi_ * v,
            // A compound that is only listed needs none (D169).
            None if *xi_ == 0.0 => {}
            None => return Err(LiquidViscosityError::MissingVc { index: i }),
        }
    }
    let m: Vec<f64> = comps.iter().map(|c| c.molar_mass * 1e3).collect();
    let mu: Vec<f64> = comps
        .iter()
        .zip(&m)
        .map(|(c, m)| stiel_thodos(t, c.tc, *m, c.pc / ATM))
        .collect();
    let mu_star = herning_zipperer(x, &mu, &m);
    // Mixture parameter, [LBC64] Eq. 15.
    let tc_m: f64 = x.iter().zip(comps).map(|(a, c)| a * c.tc).sum();
    let m_m: f64 = x.iter().zip(&m).map(|(a, m)| a * m).sum();
    let pc_m: f64 = x.iter().zip(comps).map(|(a, c)| a * c.pc / ATM).sum();
    let xi_mix = xi(tc_m, m_m, pc_m);
    let rho_r = density * vc_mix;
    let mut warnings = Vec::new();
    if rho_r > JST_RHO_R_MAX {
        warnings.push(format!(
            "liquid viscosity (Lohrenz-Bray-Clark): reduced density {rho_r:.3} above {JST_RHO_R_MAX}, the range \
             of Jossi, Stiel and Thodos 1962"
        ));
    }
    if !(LBC_T_MIN..=LBC_T_MAX).contains(&t) || p > LBC_P_MAX_PA {
        warnings.push(format!(
            "liquid viscosity (Lohrenz-Bray-Clark): {t:.1} K, {:.2} MPa outside the range Lohrenz, Bray and Clark              1964 evaluated (73 to 262 F, to 7015 psia)",
            p * 1e-6
        ));
    }
    let mu_cp = mu_star + jst_residual(rho_r) / xi_mix;
    Ok(ViscosityValue {
        measured: false,
        info: Vec::new(),
        value: mu_cp * 1e-3,
        warnings,
    })
}

// ---------------------------------------------------------------------------------------------------------------
// Methane reference: McCarty's BWR ([PCS24] Eq. 10.11, Table 10.2) and Hanley, McCarty, Haynes 1975.
// ---------------------------------------------------------------------------------------------------------------

/// Methane reference constants, [HMH75] Appendix A (p. 416): Tc K, Pc atm, critical density mol/L, M g/mol.
pub mod methane {
    use super::LiquidViscosityError;
    use fs_numerics::math;

    pub const TC: f64 = 190.55;
    pub const PC_ATM: f64 = 45.387;
    pub const RHO_C_MOL_L: f64 = 10.15;
    pub const M: f64 = 16.043;
    /// Critical density, g/cm3, as [PCS24] p. 282 prints it (for Eq. 10.27 and theta, Eq. 10.10).
    pub const RHO_C_G_CM3: f64 = 0.16284;
    /// Freezing point of methane, K ([PCS24] p. 283, Eq. 10.32).
    pub const T_FREEZE: f64 = 91.0;

    /// [PCS24] Table 10.2: R in L atm/(mol K), N1 to N32, gamma (mol/L)^-2.
    const R: f64 = 0.08205616;
    const GAMMA: f64 = 0.0096;
    const N: [f64; 32] = [
        -1.8439486666e-2,
        1.0510162064,
        -1.6057820303e1,
        8.4844027563e2,
        -4.2738409106e4,
        7.6565285254e-4,
        -4.8360724197e-1,
        8.5195473835e1,
        -1.6607434721e4,
        -3.7521074532e-5,
        2.8616309259e-2,
        -2.8685298973,
        1.1906973942e-4,
        -8.5315715698e-3,
        3.8365063841,
        2.4986828379e-5,
        5.7974531455e-6,
        -7.1648329297e-3,
        1.2577853784e-4,
        2.2240102466e4,
        -1.4800512328e6,
        5.0498054887e1,
        1.6428375992e6,
        2.1325387196e-1,
        3.7791273422e1,
        -1.1857016815e-5,
        -3.1630780767e1,
        -4.1006782941e-6,
        1.4870043284e-3,
        3.1512261532e-9,
        -2.1670774745e-6,
        2.4000551079e-5,
    ];

    fn n(i: usize) -> f64 {
        N[i - 1]
    }

    /// The fifteen temperature functions a1 to a15 of [PCS24] Table 10.2.
    fn coefficients(t: f64) -> [f64; 15] {
        let t2 = t * t;
        let t3 = t2 * t;
        let t4 = t3 * t;
        [
            R * t,
            n(1) * t + n(2) * t.sqrt() + n(3) + n(4) / t + n(5) / t2,
            n(6) * t + n(7) + n(8) / t + n(9) / t2,
            n(10) * t + n(11) + n(12) / t,
            n(13),
            n(14) / t + n(15) / t2,
            n(16) / t,
            n(17) / t + n(18) / t2,
            n(19) / t2,
            n(20) / t2 + n(21) / t3,
            n(22) / t2 + n(23) / t4,
            n(24) / t2 + n(25) / t3,
            n(26) / t2 + n(27) / t4,
            n(28) / t2 + n(29) / t3,
            n(30) / t2 + n(31) / t3 + n(32) / t4,
        ]
    }

    /// Methane pressure, atm, at density `rho` mol/L and `t` K ([PCS24] Eq. 10.11):
    /// P = sum_{n=1..9} a_n rho^n + sum_{n=10..15} a_n rho^(2n-17) exp(-gamma rho^2).
    pub fn pressure(rho: f64, t: f64) -> f64 {
        let a = coefficients(t);
        let mut p = 0.0;
        let mut rn = 1.0;
        for an in a.iter().take(9) {
            rn *= rho;
            p += an * rn;
        }
        let e = math::exp(-GAMMA * rho * rho);
        let r2 = rho * rho;
        let mut rk = rho * r2; // rho^3 for n = 10
        let mut tail = 0.0;
        for an in a.iter().skip(9) {
            tail += an * rk;
            rk *= r2;
        }
        p + tail * e
    }

    /// Upper end of the density scan, mol/L ([PCS24] Fig. 10.3 shows the BWR to 35 mol/L at 20 K).
    const RHO_SCAN_MAX: f64 = 40.0;
    const SCAN_STEPS: usize = 1600;

    /// Which mechanically stable BWR root to take where there are several.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub enum Root {
        /// The lowest-density root: a vapour phase (D146 step 2b, Q3; conductivity only).
        Lightest,
        /// The densest root: a liquid phase (D144 Q5).
        Densest,
    }

    /// Methane density, mol/L, at `t` K and `p_atm`: the densest mechanically stable root of the BWR (D144 Q5: a liquid phase takes the densest root).
    pub fn density(t: f64, p_atm: f64) -> Result<f64, LiquidViscosityError> {
        density_root(t, p_atm, Root::Densest)
    }

    /// Methane density, mol/L, at `t` K and `p_atm` on the chosen mechanically stable root of the BWR.
    pub fn density_root(t: f64, p_atm: f64, root: Root) -> Result<f64, LiquidViscosityError> {
        let err = LiquidViscosityError::NoReferenceDensity { t0: t, p0_atm: p_atm };
        if !(t > 0.0 && p_atm > 0.0 && t.is_finite() && p_atm.is_finite()) {
            return Err(err);
        }
        let f = |r: f64| pressure(r, t) - p_atm;
        let h = RHO_SCAN_MAX / SCAN_STEPS as f64;
        let mut bracket = None;
        let mut lo = 0.0;
        let mut flo = -p_atm;
        for k in 1..=SCAN_STEPS {
            let hi = h * k as f64;
            let fhi = f(hi);
            // A rising crossing: P passes P0 from below (dP/drho > 0, mechanically stable).
            if flo < 0.0 && fhi >= 0.0 {
                bracket = Some((lo, hi));
                if root == Root::Lightest {
                    break;
                }
            }
            lo = hi;
            flo = fhi;
        }
        let (mut a, mut b) = bracket.ok_or(err)?;
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                break;
            }
            if f(m) < 0.0 {
                a = m;
            } else {
                b = m;
            }
        }
        Ok(0.5 * (a + b))
    }

    /// [HMH75] Table 4 (p. 416), dilute-gas coefficients GV(1) to GV(9) ([PCS24] Table 10.1), viscosity in
    /// ug/(cm s) = 1e-7 Pa s.
    const GV: [f64; 9] = [
        -2.090975e5,
        2.647269e5,
        -1.472818e5,
        4.716740e4,
        -9.491872e3,
        1.219979e3,
        -9.627993e1,
        4.274152,
        -8.141531e-2,
    ];
    /// [HMH75] Table 2 (p. 414), Eq. 3: A, B, C, F.
    const A: f64 = 1.696985927;
    const B: f64 = -0.133372346;
    const C: f64 = 1.4;
    const F: f64 = 168.0;
    /// [HMH75] Table 2, Eq. 4: E and j1 to j7.
    const E: f64 = 1.0;
    const J: [f64; 7] = [
        -1.035060586e1,
        1.7571599671e1,
        -3.0193918656e3,
        1.8873011594e2,
        4.2903609488e-2,
        1.4529023444e2,
        6.1276818706e3,
    ];
    /// [PCS24] Table 10.1, Eq. 10.28: k1 to k7 ([PF87] term below the freezing point).
    const K: [f64; 7] = [-9.74602, 18.0834, -4126.66, 44.6055, 0.976544, 81.8134, 15649.9];

    /// Dilute-gas viscosity, ug/(cm s), [HMH75] Eq. 9 ([PCS24] Eq. 10.7).
    pub fn eta0(t: f64) -> f64 {
        let c = math::cbrt(t);
        let mut s = 0.0;
        // Exponents -1, -2/3, ..., 5/3 in steps of 1/3.
        let mut p = 1.0 / t;
        for g in GV {
            s += g * p;
            p *= c;
        }
        s
    }

    /// First density correction eta1(T), [HMH75] Eq. 3 ([PCS24] Eq. 10.8); multiplies rho in g/cm3.
    pub fn eta1(t: f64) -> f64 {
        let d = C - math::ln(t / F);
        A + B * d * d
    }

    pub(crate) fn excess(c: &[f64; 7], scale: f64, rho: f64, t: f64) -> f64 {
        let theta = (rho - RHO_C_G_CM3) / RHO_C_G_CM3;
        let arg = math::pow(rho, 0.1) * (c[1] + c[2] / math::pow(t, 1.5))
            + theta * rho.sqrt() * (c[4] + c[5] / t + c[6] / (t * t));
        scale * math::exp(c[0] + c[3] / t) * (math::exp(arg) - 1.0)
    }

    /// Delta eta'(rho, T), [HMH75] Eq. 4 ([PCS24] Eq. 10.9); rho in g/cm3.
    pub fn delta_eta(rho: f64, t: f64) -> f64 {
        excess(&J, E, rho, t)
    }

    /// Delta eta''(rho, T), [PCS24] Eq. 10.28 ([PF87]); rho in g/cm3.
    pub fn delta_eta2(rho: f64, t: f64) -> f64 {
        excess(&K, 1.0, rho, t)
    }

    /// Methane viscosity, ug/(cm s), of [HMH75] Eq. 1: eta0 + eta1 rho + Delta eta'. rho in g/cm3.
    pub fn viscosity_hmh75(rho: f64, t: f64) -> f64 {
        eta0(t) + eta1(t) * rho + delta_eta(rho, t)
    }

    /// Methane viscosity, ug/(cm s), with the [PF87] term below the freezing point ([PCS24] Eqs. 10.29 to 10.32;
    /// eta1 multiplies rho as in [HMH75] Eq. 1 and [PCS24] Eq. 10.6: Eq. 10.29 omits rho, a misprint, D144 Q11):
    /// eta0 + eta1 rho + F1 Delta eta' + F2 Delta eta'', F1 = (1 + tanh(T - TF)) / 2, F2 = (1 - tanh(T - TF)) / 2.
    pub fn viscosity_pf87(rho: f64, t: f64) -> f64 {
        let h = math::tanh(t - T_FREEZE);
        let f1 = 0.5 * (h + 1.0);
        let f2 = 0.5 * (1.0 - h);
        let low = if f2 > 0.0 { f2 * delta_eta2(rho, t) } else { 0.0 };
        eta0(t) + eta1(t) * rho + f1 * delta_eta(rho, t) + low
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Pedersen corresponding states.
// ---------------------------------------------------------------------------------------------------------------

/// Reference temperature below which [PCS24] sect. 10.1.2 (p. 285, step 6) replaces the corresponding-states model
/// by its heavy-oil correlation ([`pedersen_characterised`], D162). For other phases a warning (D144 Q3).
pub const PEDERSEN_T0_MIN: f64 = 65.0;
/// The lowest reference temperature the engine validates against measured data: V058 (b), n-decane at 280 K and
/// 50 MPa, T0 = 61.3717 K. Below it refused (D156 Q-H3, the coordinator's ruling): an evidence bound, not a source
/// limit. A heavy crude liquid at 300 K (T0 = 23.7 K) gave 8.2e6 Pa s.
pub const PEDERSEN_T0_VALIDATED_MIN: f64 = 61.37;
/// [HMH75] p. 414: the viscosity equation is fitted between 95 and 423 K, for pressures to 54 MPa.
pub const PEDERSEN_T0_MAX: f64 = 423.0;
pub const PEDERSEN_P0_MAX_PA: f64 = 54.0e6;

/// Mixture critical temperature and pressure ([P84] Eqs. 19, 20; [PCS24] Eqs. 10.19, 10.22). `pc` in any unit;
/// the result's pressure has the same unit.
pub fn pedersen_critical(x: &[f64], tc: &[f64], pc: &[f64]) -> (f64, f64) {
    let r: Vec<f64> = tc.iter().zip(pc).map(|(t, p)| math::cbrt(t / p)).collect();
    let mut s = 0.0;
    let mut st = 0.0;
    for i in 0..x.len() {
        for j in 0..x.len() {
            let rr = r[i] + r[j];
            let v = rr * rr * rr * x[i] * x[j];
            s += v;
            st += v * (tc[i] * tc[j]).sqrt();
        }
    }
    (st / s, 8.0 * st / (s * s))
}

/// Mixture molar mass, g/mol ([PCS24] Eqs. 10.23 to 10.25, [PF87]).
pub fn pedersen_molar_mass(x: &[f64], m_g_mol: &[f64]) -> f64 {
    let mn: f64 = x.iter().zip(m_g_mol).map(|(a, m)| a * m).sum();
    let mw: f64 = x.iter().zip(m_g_mol).map(|(a, m)| a * m * m).sum::<f64>() / mn;
    1.304e-4 * (math::pow(mw, 2.303) - math::pow(mn, 2.303)) + mn
}

/// The alpha parameter ([PCS24] Eq. 10.26, [PF87]): 1 + 7.378e-3 rho_r^1.847 M^0.5173.
pub fn pedersen_alpha(rho_r: f64, m_g_mol: f64) -> f64 {
    1.0 + 7.378e-3 * math::pow(rho_r, 1.847) * math::pow(m_g_mol, 0.5173)
}

/// Pedersen corresponding-states viscosity, Pa s, of a phase at `t` K and `p` Pa ([PCS24] sect. 10.1.1, calculation
/// scheme p. 282, with the [PF87] methane viscosity Eq. 10.29). [PF87] as [PCS24] reprints it, checked against
/// [PF87] (D144). No phase density enters: the density is methane's at the corresponding state (D144 Q4).
/// Without the heavy-oil correlation: below T0 = 65 K a warning (D144 Q3), below the lowest validated T0 (61.37 K,
/// V058) refused (D156 Q-H3). A characterised petroleum fluid takes [`pedersen_characterised`].
pub fn pedersen_cs(
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[LiquidComponent],
) -> Result<ViscosityValue, LiquidViscosityError> {
    let r = cs_reference(t, p, x, comps)?;
    if r.t0 < PEDERSEN_T0_VALIDATED_MIN {
        return Err(LiquidViscosityError::ReferenceBelowRange { t0: r.t0 });
    }
    let value = r.viscosity()?;
    let mut warnings = Vec::new();
    if r.t0 < PEDERSEN_T0_MIN {
        warnings.push(format!(
            "liquid viscosity (Pedersen corresponding states): methane reference temperature {:.1} K below {PEDERSEN_T0_MIN} K, where Pedersen et al. 2024 p. 285 switches to its heavy-oil correlation, used here for petroleum pseudo-components only (D162); validated here by V058 (b) only (D156)",
            r.t0
        ));
    }
    warnings.extend(r.range_warning());
    Ok(ViscosityValue {
        value,
        warnings,
        info: Vec::new(),
        measured: false,
    })
}

/// Corresponding states alone with no bound on T0, for comparisons only (V073, D162): never a reported value.
pub fn pedersen_cs_unbounded(
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[LiquidComponent],
) -> Result<f64, LiquidViscosityError> {
    cs_reference(t, p, x, comps)?.viscosity()
}

/// The methane reference state of a phase and the factor of [PCS24] Eq. 10.12 (steps 1 to 5 of its scheme, p. 282).
#[derive(Debug, Clone, Copy)]
pub(crate) struct CsReference {
    pub(crate) t0: f64,
    /// atm.
    p0: f64,
    tc_mix: f64,
    pc_mix: f64,
    m_mix: f64,
    a_mix: f64,
    a_o: f64,
}

impl CsReference {
    /// Step 6: Eq. 10.12, Pa s.
    pub(crate) fn viscosity(&self) -> Result<f64, LiquidViscosityError> {
        let rho0 = methane::density(self.t0, self.p0)?;
        let rho0_g = rho0 * methane::M * 1e-3;
        let eta_o = methane::viscosity_pf87(rho0_g, self.t0);
        let eta = math::pow(self.tc_mix / methane::TC, -1.0 / 6.0)
            * math::pow(self.pc_mix / methane::PC_ATM, 2.0 / 3.0)
            * (self.m_mix / methane::M).sqrt()
            * (self.a_mix / self.a_o)
            * eta_o;
        // ug/(cm s) = 1e-7 Pa s.
        Ok(eta * 1e-7)
    }

    pub(crate) fn range_warning(&self) -> Option<String> {
        (self.t0 > PEDERSEN_T0_MAX || self.p0 * ATM > PEDERSEN_P0_MAX_PA).then(|| {
            format!(
                "liquid viscosity (Pedersen corresponding states): methane reference state {:.1} K, \
                 {:.2} MPa outside the range of Hanley, McCarty and Haynes 1975 (95 to 423 K, to 54 MPa)",
                self.t0,
                self.p0 * ATM * 1e-6
            )
        })
    }
}

pub(crate) fn cs_reference(
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[LiquidComponent],
) -> Result<CsReference, LiquidViscosityError> {
    check(x, comps)?;
    if !(t > 0.0 && p > 0.0 && t.is_finite() && p.is_finite()) {
        return Err(LiquidViscosityError::BadInput("temperature or pressure not positive"));
    }
    let tc: Vec<f64> = comps.iter().map(|c| c.tc).collect();
    let pc: Vec<f64> = comps.iter().map(|c| c.pc / ATM).collect();
    let m: Vec<f64> = comps.iter().map(|c| c.molar_mass * 1e3).collect();
    let p_atm = p / ATM;
    // Step 1: mixture Tc, Pc.
    let (tc_mix, pc_mix) = pedersen_critical(x, &tc, &pc);
    // Step 2: methane density at (T Tco / Tc,mix, P Pco / Pc,mix); reduced density, Eq. 10.27.
    let rho_a = methane::density(t * methane::TC / tc_mix, p_atm * methane::PC_ATM / pc_mix)?;
    let rho_r = rho_a * methane::M * 1e-3 / methane::RHO_C_G_CM3;
    // Steps 3, 4: mixture molar mass and alpha, alpha of methane.
    let m_mix = pedersen_molar_mass(x, &m);
    let a_mix = pedersen_alpha(rho_r, m_mix);
    let a_o = pedersen_alpha(rho_r, methane::M);
    // Step 5: reference state, Eq. 10.13.
    let t0 = t * methane::TC * a_o / (tc_mix * a_mix);
    let p0 = p_atm * methane::PC_ATM * a_o / (pc_mix * a_mix);
    Ok(CsReference {
        t0,
        p0,
        tc_mix,
        pc_mix,
        m_mix,
        a_mix,
        a_o,
    })
}

// ---------------------------------------------------------------------------------------------------------------
// Heavy-oil correlation ([PCS24] sect. 10.1.2, pp. 284-285; [L04]), D162.
// ---------------------------------------------------------------------------------------------------------------

/// Reference temperature above which [PCS24] p. 285 step 6 uses corresponding states alone. Between
/// [`PEDERSEN_T0_MIN`] and it, the average weighted linearly in T0 (the source prints no weight; D162 Q3).
pub const PEDERSEN_T0_BLEND_MAX: f64 = 75.0;
/// Least mass fraction of petroleum pseudo-components for the heavy-oil correlation: the coordinator's scope limit
/// (D162 Q2), not from a source.
pub const HEAVY_OIL_MIN_MASS_FRACTION: f64 = 0.5;
/// [PCS24] p. 284 changes a sign of Eq. 10.33 above this temperature, a jump of 10^(0.022 M): not used above it.
pub const HEAVY_OIL_T_MAX: f64 = 564.49;
/// Largest number-average molar mass, g/mol, of the liquid phases of [L04] Table 2 as the engine characterises them
/// (oil 6, 6.89 bar): an evidence bound (D162 Q5).
pub const HEAVY_OIL_MN_MAX: f64 = 533.3;
/// The base equation's own data: 40 to 80 C, molar mass 117 to 311 ([R93] Tables I and V, pp. 567, 570), the molar mass
/// rounded outwards to 115 and 315 (the coordinator's ruling).
pub const HEAVY_OIL_T_WARN_MIN: f64 = 313.15;
pub const HEAVY_OIL_T_WARN_MAX: f64 = 353.15;
pub const HEAVY_OIL_MN_WARN_MIN: f64 = 115.0;
pub const HEAVY_OIL_MN_WARN_MAX: f64 = 315.0;
/// Highest measured pressure of [L04] Table 2, 345.8 bar.
pub const HEAVY_OIL_P_WARN_MAX: f64 = 34.58e6;
/// About 30 C: wax ([L04] p. 49, [R93] p. 571).
pub const HEAVY_OIL_T_WAX: f64 = 303.15;
/// Highest measured viscosity of [L04] Table 2, Pa s.
pub const HEAVY_OIL_MU_WARN_MAX: f64 = 8.5;

/// Stabilised crude viscosity at 1 atm, cP ([R93] Eq. 13, Table V, p. 570; [L04] Eq. 15; [PCS24] Eq. 10.33, whose
/// 0.1101 is a misprint for 0.01101). `m` g/mol, `t` K.
pub fn heavy_oil_atmospheric(m: f64, t: f64) -> f64 {
    math::pow(10.0, -0.07995 - 0.01101 * m - 371.8 / t + 6.215 * m / t)
}

/// The two published forms of the correlation. Same base equation; they differ in the average molar mass and in the
/// pressure term. Chosen by name, never switched by value (D162 Q1). `#[default]` marks the form that
/// `LiquidViscosity::PedersenCs` uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum HeavyOilForm {
    /// [PCS24] Eqs. 10.34 to 10.37.
    Pedersen2024,
    /// [L04] Eqs. 16 to 18.
    #[default]
    Lindeloff2004,
}

impl HeavyOilForm {
    fn citation(self) -> &'static str {
        match self {
            Self::Pedersen2024 => "Pedersen et al. 2024 (Eqs. 10.33 to 10.37)",
            Self::Lindeloff2004 => "Lindeloff et al. 2004 (Eqs. 15 to 18)",
        }
    }

    /// The average molar mass M of the base equation, g/mol. Continuous at Mw / Mn = 1.5.
    /// [PCS24] Eqs. 10.34 to 10.36, tuning parameters 1; [L04] Eqs. 16, 17.
    pub fn molar_mass(self, mn: f64, mw: f64, t: f64) -> f64 {
        let ratio = (mw / mn).max(1.5);
        match self {
            Self::Pedersen2024 => {
                let visfac3 = 0.2252 * (t / mn) + 0.9738;
                let visfac4 = 0.5354 * visfac3 - 0.1170;
                mn * math::pow(ratio / visfac3, visfac4)
            }
            Self::Lindeloff2004 => mn * (ratio / 1.5).sqrt(),
        }
    }

    /// Pressure factor, 1 at 1 atm: [PCS24] Eq. 10.37; [L04] Eq. 18 as eta0 (1 + 0.008 (P - 1)), the form the paper's own
    /// curves follow (D162), not the exponential.
    pub fn pressure_factor(self, p_atm: f64) -> f64 {
        match self {
            Self::Pedersen2024 => math::exp(0.00384 * (math::pow(p_atm, 0.8226) - 1.0) / 0.8226),
            Self::Lindeloff2004 => 1.0 + 0.008 * (p_atm - 1.0),
        }
    }

    /// The measured accuracy for the fluid's class: the 154 crudes of the ADIOS database scored at 30 C and above (D162).
    fn accuracy(self, class: FluidClass) -> &'static str {
        match (self, class) {
            (Self::Lindeloff2004, FluidClass::Ordinary) => {
                "on 52 measured crudes of its class it was within a factor of 2 for 79 % and of 5 for 90 %, 30 % low on average"
            }
            (Self::Lindeloff2004, FluidClass::Broad) => {
                "on 80 measured crudes of its class it was within a factor of 2 for 88 % and of 5 for all"
            }
            (Self::Lindeloff2004, FluidClass::Extrapolated) => {
                "beyond the data of its base equation; on 6 measured crudes of its class it was within a factor of 2 for 33 % and of 5 for \
                 83 %, 3 times too high on average"
            }
            (Self::Lindeloff2004, FluidClass::Heavy) => {
                "for an oil this heavy (API below 20) it is not reliable: on 16 measured crudes of its class it was within a factor of 2 for \
                 19 % and of 5 for 31 %, 8 times too low on average"
            }
            (Self::Pedersen2024, FluidClass::Ordinary) => {
                "on 52 measured crudes of its class it was within a factor of 2 for 71 % and of 5 for 92 %"
            }
            (Self::Pedersen2024, FluidClass::Broad) => {
                "on 80 measured crudes of its class it was within a factor of 2 for 75 % and of 5 for all, 50 % high on average"
            }
            (Self::Pedersen2024, FluidClass::Extrapolated) => {
                "beyond the data of its base equation; on 6 measured crudes of its class it was within a factor of 2 for none and of 5 for \
                 33 %, 8 times too high on average"
            }
            (Self::Pedersen2024, FluidClass::Heavy) => {
                "for an oil this heavy (API below 20) it is not reliable: on 16 measured crudes of its class it was within a factor of 2 for \
                 31 % and of 5 for 50 %, 3 times too low on average"
            }
        }
    }

    /// The unsafe side: how often the form read low by more than a factor of 2 on the same crudes, by Watson K (D162).
    fn low_side(self, watson_k: Option<f64>) -> String {
        // (low, crudes) below and above the limit.
        let (below, above) = match self {
            Self::Lindeloff2004 => ((19, 30), (9, 124)),
            Self::Pedersen2024 => ((14, 30), (3, 124)),
        };
        let start = "it can also be far too low, the unsafe side for pumps and lines, above all for asphaltic or biodegraded oils";
        let compare = match self {
            Self::Lindeloff2004 => "; compare with pedersenCsTwu1985",
            Self::Pedersen2024 => "",
        };
        match watson_k {
            Some(k) if k < HEAVY_OIL_LOW_WATSON_K => format!(
                "{start}. Take that as likely here: the Watson K of its petroleum part is {k:.2}, and of the measured crudes below \
                 {HEAVY_OIL_LOW_WATSON_K} it was low by more than a factor of 2 on {} of {}, against {} of {} above (a sign found on those same \
                 data){compare}",
                below.0, below.1, above.0, above.1
            ),
            _ => format!(
                "{start}: by more than a factor of 2 on {} of 154 measured crudes{compare}",
                below.0 + above.0
            ),
        }
    }
}

/// Watson K of the petroleum part below which the 2004 form read low by more than a factor of 2 on 19 of 30 measured crudes, against 9 of
/// 124 above. Read off those data, so it only words the warning, never a value, a form or a refusal (D162).
pub const HEAVY_OIL_LOW_WATSON_K: f64 = 11.2;
/// The default method takes the heavy-oil correlation for a petroleum part of this API gravity or lighter; below it, it
/// is corresponding states down to its validated T0 and a refusal, as before (D162, final ruling: a class limit fixed
/// before the crudes were scored, an evidence bound).
pub const HEAVY_OIL_DEFAULT_API_MIN: f64 = 20.0;

/// API gravity of an SG 60 F / 60 F.
fn api_gravity(sg: f64) -> f64 {
    141.5 / sg - 131.5
}

/// The classes of fluid the accuracy was measured on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FluidClass {
    /// Inside the base equation's molar masses, Mw / Mn at most 1.5: a stabilised crude like those it was fitted to.
    Ordinary,
    /// Inside them, Mw / Mn above 1.5: a live oil, or a crude with a heavy residue.
    Broad,
    /// Outside the base equation's molar masses.
    Extrapolated,
    /// Petroleum part below API 20.
    Heavy,
}

impl FluidClass {
    pub(crate) fn of(mn: f64, mw: f64, sg: Option<f64>) -> Self {
        if sg.is_some_and(|sg| api_gravity(sg) < HEAVY_OIL_DEFAULT_API_MIN) {
            Self::Heavy
        } else if !(HEAVY_OIL_MN_WARN_MIN..=HEAVY_OIL_MN_WARN_MAX).contains(&mn) {
            Self::Extrapolated
        } else if mw / mn > 1.5 {
            Self::Broad
        } else {
            Self::Ordinary
        }
    }
}

/// Number and weight average molar masses, g/mol ([PCS24] Eqs. 10.24, 10.25).
pub(crate) fn average_molar_masses(x: &[f64], comps: &[LiquidComponent]) -> (f64, f64) {
    let m = |c: &LiquidComponent| c.molar_mass * 1e3;
    let mn: f64 = x.iter().zip(comps).map(|(a, c)| a * m(c)).sum();
    let mw = x.iter().zip(comps).map(|(a, c)| a * m(c) * m(c)).sum::<f64>() / mn;
    (mn, mw)
}

/// Heavy-oil viscosity, Pa s, by `form`, with no range check.
pub fn heavy_oil(
    form: HeavyOilForm,
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[LiquidComponent],
) -> Result<f64, LiquidViscosityError> {
    check(x, comps)?;
    if !(t > 0.0 && p > 0.0 && t.is_finite() && p.is_finite()) {
        return Err(LiquidViscosityError::BadInput("temperature or pressure not positive"));
    }
    let (mn, mw) = average_molar_masses(x, comps);
    Ok(heavy_oil_atmospheric(form.molar_mass(mn, mw, t), t) * form.pressure_factor(p / ATM) * 1e-3)
}

/// Which part of the scheme gave a value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ViscosityPart {
    CorrespondingStates,
    /// The weight of corresponding states, 0 to 1.
    Blend {
        cs_weight: f64,
    },
    HeavyOil,
}

/// A viscosity of [`pedersen_characterised`], with the part that gave it.
#[derive(Debug, Clone, PartialEq)]
pub struct CharacterisedViscosity {
    /// Pa s.
    pub value: f64,
    pub part: ViscosityPart,
    /// Methane reference temperature, K.
    pub t0: f64,
    pub warnings: Vec<String>,
}

/// The value, the part, and (corresponding states, heavy-oil) where the two are averaged.
type Blended = (f64, ViscosityPart, Option<(f64, f64)>);

/// The published scheme with no range check.
fn blended(
    form: HeavyOilForm,
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[LiquidComponent],
    r: &CsReference,
) -> Result<Blended, LiquidViscosityError> {
    if r.t0 >= PEDERSEN_T0_BLEND_MAX {
        return Ok((r.viscosity()?, ViscosityPart::CorrespondingStates, None));
    }
    let heavy = heavy_oil(form, t, p, x, comps)?;
    if r.t0 <= PEDERSEN_T0_MIN {
        return Ok((heavy, ViscosityPart::HeavyOil, None));
    }
    let cs = r.viscosity()?;
    let w = (r.t0 - PEDERSEN_T0_MIN) / (PEDERSEN_T0_BLEND_MAX - PEDERSEN_T0_MIN);
    Ok((
        w * cs + (1.0 - w) * heavy,
        ViscosityPart::Blend { cs_weight: w },
        Some((cs, heavy)),
    ))
}

/// Pedersen viscosity, Pa s, of a characterised petroleum fluid ([PCS24] p. 285, step 6; D162): corresponding states
/// at T0 >= 75 K, the heavy-oil correlation at T0 <= 65 K, their average weighted linearly in T0 between.
/// Where the correlation is out of its range (T, Mn), corresponding states down to its lowest validated T0, with a
/// warning; below that refused. `gravity`, the SG and
/// Watson K of the phase's petroleum part, only words the warnings.
pub fn pedersen_characterised(
    form: HeavyOilForm,
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[LiquidComponent],
    gravity: Option<(f64, f64)>,
) -> Result<CharacterisedViscosity, LiquidViscosityError> {
    const NAME: &str = "liquid viscosity (Pedersen, heavy-oil part)";
    let r = cs_reference(t, p, x, comps)?;
    let t0 = r.t0;
    if t0 >= PEDERSEN_T0_BLEND_MAX {
        return Ok(CharacterisedViscosity {
            value: r.viscosity()?,
            part: ViscosityPart::CorrespondingStates,
            t0,
            warnings: r.range_warning().into_iter().collect(),
        });
    }
    let (mn, mw) = average_molar_masses(x, comps);
    let out = if t > HEAVY_OIL_T_MAX {
        Some(format!(
            "{t:.1} K is above {HEAVY_OIL_T_MAX} K, the end of its equation"
        ))
    } else if mn > HEAVY_OIL_MN_MAX {
        Some(format!(
            "average molar mass {mn:.0} is above {HEAVY_OIL_MN_MAX}, the largest of the oils it was compared with"
        ))
    } else {
        None
    };
    if let Some(why) = out {
        if t0 < PEDERSEN_T0_VALIDATED_MIN {
            return Err(LiquidViscosityError::HeavyOilOutOfRange { t0, why });
        }
        let mut warnings = vec![format!(
            "liquid viscosity (Pedersen corresponding states): methane reference temperature {t0:.1} K is below \
             {PEDERSEN_T0_BLEND_MAX} K, where the heavy-oil correlation should take part, but it does not apply: \
             {why}; corresponding states alone, of unknown accuracy here (it was off by a factor of about 20 on the \
             three extra-heavy oils of Lindeloff et al. 2004)"
        )];
        if t > HEAVY_OIL_T_MAX && mn <= HEAVY_OIL_MN_MAX {
            let edge = cs_reference(HEAVY_OIL_T_MAX, p, x, comps)?;
            let below = blended(form, HEAVY_OIL_T_MAX, p, x, comps, &edge)?.0;
            warnings.push(format!(
                "liquid viscosity (Pedersen corresponding states): the value steps at {HEAVY_OIL_T_MAX} K, from \
                 {below:.3e} Pa s with the heavy-oil correlation to {:.3e} Pa s without it",
                edge.viscosity()?
            ));
        }
        warnings.extend(r.range_warning());
        return Ok(CharacterisedViscosity {
            value: r.viscosity()?,
            part: ViscosityPart::CorrespondingStates,
            t0,
            warnings,
        });
    }
    let (value, part, both) = blended(form, t, p, x, comps, &r)?;
    let source = match part {
        ViscosityPart::Blend { cs_weight } => format!(
            "average of corresponding states (weight {cs_weight:.2}) and the heavy-oil correlation of {}",
            form.citation()
        ),
        _ => format!("heavy-oil correlation of {}", form.citation()),
    };
    let mut warnings = vec![format!(
        "{NAME}: {source}, methane reference temperature {t0:.1} K; an estimate: {}",
        form.accuracy(FluidClass::of(mn, mw, gravity.map(|g| g.0)))
    )];
    warnings.push(format!("{NAME}: {}", form.low_side(gravity.map(|g| g.1))));
    if let Some((cs, heavy)) = both {
        if cs > 2.0 * heavy || heavy > 2.0 * cs {
            warnings.push(format!(
                "{NAME}: the two averaged values differ by more than a factor of 2 (corresponding states {:.3e} Pa s, \
                 heavy-oil {:.3e} Pa s)",
                cs, heavy
            ));
        }
        // The average can rise with temperature although both parts fall (D162 Q3).
        let dt = 1e-3;
        let at = |tt: f64| -> Result<f64, LiquidViscosityError> {
            Ok(blended(form, tt, p, x, comps, &cs_reference(tt, p, x, comps)?)?.0)
        };
        if at(t + dt)? > at(t - dt)? {
            warnings.push(format!(
                "{NAME}: here the averaged value rises with temperature, which a real oil does not do; seen between about 400 and 512 K (D166)"
            ));
        }
        warnings.extend(r.range_warning());
    }
    if !(HEAVY_OIL_T_WARN_MIN..=HEAVY_OIL_T_WARN_MAX).contains(&t) {
        warnings.push(format!(
            "{NAME}: {t:.1} K is outside {HEAVY_OIL_T_WARN_MIN} to {HEAVY_OIL_T_WARN_MAX} K, the data of its base \
             equation (Ronningsen 1993); below about 303 K wax can make it fail"
        ));
    }
    if !(HEAVY_OIL_MN_WARN_MIN..=HEAVY_OIL_MN_WARN_MAX).contains(&mn) {
        warnings.push(format!(
            "{NAME}: average molar mass {mn:.0} is outside {HEAVY_OIL_MN_WARN_MIN} to {HEAVY_OIL_MN_WARN_MAX}, the \
             data of its base equation (Ronningsen 1993): an extrapolation"
        ));
    }
    if p > HEAVY_OIL_P_WARN_MAX {
        warnings.push(format!(
            "{NAME}: {:.2} MPa is above {:.2} MPa, the highest measured pressure",
            p * 1e-6,
            HEAVY_OIL_P_WARN_MAX * 1e-6
        ));
    }
    if value > HEAVY_OIL_MU_WARN_MAX {
        warnings.push(format!(
            "{NAME}: {value:.3e} Pa s is above {HEAVY_OIL_MU_WARN_MAX} Pa s, the highest measured value of Lindeloff \
             et al. 2004"
        ));
    }
    Ok(CharacterisedViscosity {
        value,
        part,
        t0,
        warnings,
    })
}

/// Mass fraction of petroleum pseudo-components in a phase.
pub(crate) fn pseudo_mass_fraction(state: &crate::PhaseState) -> f64 {
    let (mut pseudo, mut all) = (0.0, 0.0);
    for (x, c) in state.x.iter().zip(state.components) {
        let m = x * c.molar_mass;
        all += m;
        if c.hypothetical {
            pseudo += m;
        }
    }
    pseudo / all
}

// ---------------------------------------------------------------------------------------------------------------
// Dispatch from `crate::viscosity` (the liquid arms).
// ---------------------------------------------------------------------------------------------------------------

/// The liquid viscosity of `state` by `method`.
pub(crate) fn dispatch(
    method: crate::LiquidViscosity,
    state: &crate::PhaseState,
) -> Result<crate::Transported, crate::TransportError> {
    use crate::{LiquidViscosity, TransportError};
    if let Some(r) = crate::solution_viscosity::viscosity(state, false) {
        return r;
    }
    // A petroleum phase leaves water and solvents out at any content, and says so (D166).
    let polar = if pseudo_mass_fraction(state) < crate::cut_viscosity::PSEUDO_MASS_MIN {
        crate::solvents::hydrocarbon_liquid(state)?
    } else {
        Vec::new()
    };
    // The petroleum methods; other phases take corresponding states alone.
    #[derive(Clone, Copy, PartialEq)]
    enum Petroleum {
        /// Cut by cut from API 20 up, the 2004 form where that is not possible, corresponding states or a refusal below.
        Default,
        Cuts,
        Form(HeavyOilForm),
    }
    let pedersen = |choice: Petroleum, comps: &[LiquidComponent]| {
        let (t, p, x) = (state.t, state.p, state.x);
        let least = match choice {
            Petroleum::Form(_) => HEAVY_OIL_MIN_MASS_FRACTION,
            Petroleum::Default | Petroleum::Cuts => crate::cut_viscosity::PSEUDO_MASS_MIN,
        };
        if pseudo_mass_fraction(state) < least {
            return pedersen_cs(t, p, x, comps);
        }
        let gravity = state.pseudo_gravity_and_watson_k();
        let api = gravity.map(|g| api_gravity(g.0));
        let below = choice == Petroleum::Default && api.is_none_or(|a| a < HEAVY_OIL_DEFAULT_API_MIN);
        // Measured viscosities make an answer possible below it (D176).
        let measured = if below { Measured::of(state) } else { None };
        let answer = measured.map_or(Ok(false), |m| m.answers_heavy_oil(state.t));
        if below && !answer.map_err(|why| LiquidViscosityError::MeasuredNotEnough { why })? {
            return pedersen_cs(t, p, x, comps).map_err(|e| match (e, api) {
                (LiquidViscosityError::ReferenceBelowRange { t0 }, Some(api)) => {
                    LiquidViscosityError::TooHeavyForDefault { t0, api }
                }
                (e, _) => e,
            });
        }
        let form = match choice {
            Petroleum::Form(f) => f,
            Petroleum::Default | Petroleum::Cuts => {
                match crate::cut_viscosity::petroleum(state, comps) {
                    Ok(v) => {
                        return Ok(ViscosityValue {
                            value: v.value,
                            warnings: v.warnings,
                            info: v.info,
                            measured: v.cs_weight < 1.0,
                        });
                    }
                    // A component without boiling point or specific gravity: the 2004 form needs neither.
                    Err(LiquidViscosityError::CutsNotPossible { .. }) if choice == Petroleum::Default => {
                        HeavyOilForm::default()
                    }
                    Err(e) => return Err(e),
                }
            }
        };
        pedersen_characterised(form, t, p, x, comps, gravity).map(|v| ViscosityValue {
            value: v.value,
            warnings: v.warnings,
            info: Vec::new(),
            measured: false,
        })
    };
    const PEDERSEN: &str = "liquid viscosity (Pedersen corresponding states)";
    let comps: Vec<LiquidComponent> = state
        .components
        .iter()
        .map(|c| LiquidComponent {
            tc: c.tc,
            pc: c.pc,
            molar_mass: c.molar_mass,
            vc: c.vc,
        })
        .collect();
    let (name, r) = match method {
        LiquidViscosity::PedersenCs => (PEDERSEN, pedersen(Petroleum::Default, &comps)),
        LiquidViscosity::PedersenCsTwu1985 => (PEDERSEN, pedersen(Petroleum::Cuts, &comps)),
        LiquidViscosity::PedersenCsPedersen2024 => {
            (PEDERSEN, pedersen(Petroleum::Form(HeavyOilForm::Pedersen2024), &comps))
        }
        LiquidViscosity::PedersenCsLindeloff2004 => {
            (PEDERSEN, pedersen(Petroleum::Form(HeavyOilForm::Lindeloff2004), &comps))
        }
        LiquidViscosity::Lbc => (
            "liquid viscosity (Lohrenz-Bray-Clark)",
            lbc(state.t, state.p, state.x, &comps, state.molar_density()),
        ),
    };
    match r {
        Ok(v) => {
            let mut warnings = v.warnings;
            warnings.extend(polar);
            if !v.measured && Measured::of(state).is_some() {
                warnings.push(format!(
                    "{name}: the measured viscosities given for the petroleum are not used by this method here (D176)"
                ));
            }
            Ok(crate::Transported {
                value: v.value,
                warnings,
                info: v.info,
            })
        }
        Err(LiquidViscosityError::MissingVc { index }) => Err(TransportError::MissingData {
            method: name,
            compound: state.components[index].name.clone(),
            item: "critical volume",
        }),
        Err(e) => Err(TransportError::Refused(e.text())),
    }
}
