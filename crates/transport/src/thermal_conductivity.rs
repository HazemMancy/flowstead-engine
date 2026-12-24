//! Thermal conductivity of vapour and hydrocarbon liquid by Chung et al. 1988 (task M5-3, D146).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Sources (values transcribed from the page images; THERMO-DESIGN 12A.4):
//! - [C88] Chung, T.H., Ajlan, M., Lee, L.L., Starling, K.E. Ind. Eng. Chem. Res. 27 (1988) 671-679.
//!   p. 672 Eq. 9 (dilute gas, with alpha, beta, Z, Psi); p. 673 Eqs. 12, 13; p. 674 Table IV; p. 676 Table V (ranges);
//!   p. 675 Eqs. 14 to 27 (the mixing rules of M5-1, shared).
//! - [C84] Chung, T.H., Lee, L.L., Starling, K.E. Ind. Eng. Chem. Fundam. 23 (1984) 8-13, p. 12 Eq. 20 (the same Psi,
//!   checked; its Eqs. 25, 26 are not used, D146 Q1).
//!
//! The dilute-gas viscosity, the mixing rules and G1 are M5-1's ([`crate::gas_viscosity`]). Units inside the
//! correlation are the paper's (g/mol, K, cm3/mol, poise, cal/(cm s K)); the functions take and return SI.

use crate::gas_viscosity::{ChungParams, chung_dilute_poise, chung_inputs, chung_mix, coefficients, dense_ratio};
use crate::{PhaseState, TransportError, Transported};
use fs_numerics::math::pow;

/// Gas constant, J/(mol K), for alpha = Cv/R - 3/2 (D146 Q3; [C88]'s 1.987 cal/(mol K) is the same constant).
const R: f64 = 8.314_462_618;
/// cal/(cm s K) to W/(m K): the thermochemical calorie, 4.184 J (D146 Q4).
const CAL_CM_S_K: f64 = 418.4;

/// [C88] p. 674 Table IV: b0(i), b1(i), b2(i), b3(i) for i = 1 to 7.
const TABLE_IV: [[f64; 4]; 7] = [
    [2.41657, 0.74824, -0.91858, 121.72100],
    [-0.50924, -1.50936, -49.99120, 69.98340],
    [6.61069, 5.62073, 64.75990, 27.03890],
    [14.54250, -8.91387, -5.63794, 74.34350],
    [0.79274, 0.82019, -0.69369, 6.31734],
    [-5.86340, 12.80050, 9.58926, -65.52920],
    [81.17100, 114.15800, -60.84100, 466.77500],
];

/// Dilute-gas thermal conductivity, cal/(cm s K), [C88] Eq. 9; `cv_r` is the ideal-gas Cv/R of the fluid.
// 0.6366 is [C88] Eq. 9's printed coefficient, kept as printed (not 2/pi).
#[allow(clippy::approx_constant)]
pub fn chung_dilute_cal(p: &ChungParams, t: f64, cv_r: f64) -> f64 {
    let tr = t / p.tc;
    let alpha = cv_r - 1.5;
    let beta = 0.7862 - 0.7109 * p.omega + 1.3168 * p.omega * p.omega;
    let z = 2.0 + 10.5 * tr * tr;
    let psi = 1.0
        + alpha * ((0.215 + 0.28288 * alpha - 1.061 * beta + 0.26665 * z) / (0.6366 + beta * z + 1.061 * alpha * beta));
    7.452 * (chung_dilute_poise(p, t) / p.m) * psi
}

/// Dense-fluid thermal conductivity, cal/(cm s K), [C88] Eqs. 12 and 13, at molar density `rho` in mol/cm3.
pub fn chung_cal(p: &ChungParams, t: f64, rho: f64, cv_r: f64) -> f64 {
    chung_cal_h2(p, t, rho, cv_r).0
}

/// [`chung_cal`] and its H2 (M5-1's G2 form with the B of Eq. 13).
fn chung_cal_h2(p: &ChungParams, t: f64, rho: f64, cv_r: f64) -> (f64, f64) {
    let tr = t / p.tc;
    let b = coefficients(&TABLE_IV, p); // Eq. 13
    let y = rho * p.vc / 6.0;
    let h2 = dense_ratio(&b, y);
    let lambda0 = chung_dilute_cal(p, t, cv_r);
    let lambda_k = lambda0 * (1.0 / h2 + b[5] * y);
    let lambda_p = 3.039e-4 * (p.tc / p.m).sqrt() / pow(p.vc, 2.0 / 3.0) * b[6] * y * y * h2 * tr.sqrt();
    (lambda_k + lambda_p, h2)
}

/// Chung thermal conductivity, W/(m K), of a mixture at T (K), molar density (mol/m3) and ideal-gas Cv/R.
pub fn chung(x: &[f64], comps: &[crate::gas_viscosity::ChungComponent], t: f64, molar_density: f64, cv_r: f64) -> f64 {
    let p = chung_mix(x, comps);
    CAL_CM_S_K * chung_cal(&p, t, molar_density * 1e-6, cv_r)
}

const CHUNG: &str = "thermal conductivity (Chung)";

/// The mixture's ideal-gas heat capacity, J/(mol K): the mole-fraction average of the database cp_ig (D146 Q3: missing
/// refused; outside its range warned with `tag`, or refused for a strict compound, D86). `idx` maps `x` to components.
fn ideal_gas_cp(
    st: &PhaseState,
    x: &[f64],
    idx: &[usize],
    method: &'static str,
    tag: &str,
    warnings: &mut Vec<String>,
) -> Result<f64, TransportError> {
    let mut cp = 0.0;
    for (&xi, &i) in x.iter().zip(idx) {
        let c = &st.components[i];
        let f = c.cp_ig.ok_or_else(|| TransportError::MissingData {
            method,
            compound: c.name.clone(),
            item: "ideal-gas heat capacity",
        })?;
        if !f.in_range(st.t) {
            let (lo, hi) = f.range();
            let text = format!(
                "{} ideal-gas heat capacity: T = {:.2} K is outside its range {lo:.2} to {hi:.2} K",
                c.name, st.t
            );
            if c.cp_ig_strict {
                return Err(TransportError::Refused(format!("{method}: {text}")));
            }
            warnings.push(format!("{tag}: {text}; extrapolated"));
        }
        cp += xi * f.cp(st.t);
    }
    Ok(cp)
}

/// Chung 1988 conductivity of one phase (D146): the M5-1 inputs and refusals (Q6); the mixture's ideal-gas Cv as the
/// mole-fraction average of the database cp_ig minus R (Q3: missing cp_ig refused; outside its range warned, or refused
/// for a strict compound, D86); range warnings Q5.
///
/// D153 Q-D12 as amended by D177: a phase with more than 5 mol % of polar components is refused. Chung's dilute conductivity takes beta from
/// omega, the non-polar form; [C88] p. 672 gives polar beta in Chung et al. 1984 (Q-D7, open). Measured with the
/// NSRDS-NBS 10 dipoles against CoolProp 8.0.0 at 1 bar: water +31 to +36 %, ethanol -17 %, ammonia +14 %.
pub fn chung_phase(st: &PhaseState) -> Result<Transported, TransportError> {
    let polar: Vec<(&str, f64)> = (st.components.iter().zip(st.x))
        .filter(|(c, x)| **x > 0.0 && crate::gas_viscosity::polar(c) && c.vc.is_some())
        .map(|(c, x)| (c.name.as_str(), *x))
        .collect();
    let share = polar.iter().fold(0.0, |s, p| s + p.1);
    if share > crate::solvents::POLAR_GAS_TRACE_MAX {
        return Err(TransportError::Refused(format!(
            "{CHUNG}: {} is polar: Chung's polar beta not in the engine (D153 Q-D7); taken without it up to {:.0} mol % (D177)",
            polar[0].0,
            crate::solvents::POLAR_GAS_TRACE_MAX * 100.0
        )));
    }
    let (x, comps, idx, mut warnings) = chung_inputs(st, CHUNG)?;
    if !polar.is_empty() {
        warnings.push(format!(
            "Chung: {:.2} mol % of polar components ({}) taken with the non-polar form of the correlation; estimated effect up to \
             {:.1} % (at 5 mol %: water 3.1 %, hydrogen sulfide at most 3.9 %) (D177, D178)",
            share * 100.0,
            polar.iter().map(|p| p.0).collect::<Vec<_>>().join(", "),
            80.0 * share
        ));
    }
    let cp = ideal_gas_cp(st, &x, &idx, CHUNG, "Chung", &mut warnings)?;
    let cv_r = cp / R - 1.0;
    let p = chung_mix(&x, &comps);
    let rho = st.molar_density();
    let tr = st.t / p.tc;
    let rho_r = rho * p.vc * 1e-6;
    if tr < 0.4 {
        warnings.push(format!(
            "Chung: T/Tc of the mixture {tr:.3} is below 0.4 (Chung et al. 1988, p. 673)"
        ));
    }
    if rho_r > 2.5 {
        warnings.push(format!(
            "Chung: reduced density {rho_r:.3} is above 2.5 (Chung et al. 1988, p. 673)"
        ));
    }
    if !(80.0..=973.0).contains(&st.t) {
        warnings.push(format!(
            "Chung: T = {:.2} K is outside the tested 80 to 973 K (Chung et al. 1988, Table V)",
            st.t
        ));
    }
    if st.p > 124.7e6 {
        warnings.push(format!(
            "Chung: P = {:.4} MPa is above the tested 124.7 MPa (Chung et al. 1988, Table V)",
            st.p * 1e-6
        ));
    }
    // D153 Q-D6 (iii): the point-level check. The viscosity's fluid-level rules are not applied here: for H2 the pole
    // proximity is not a usable criterion (pure water 0.225, ammonia 0.177, with H2 >= 1), and no root or pole of H2
    // was found inside Y <= 5/12 for the database's polar fluids or their methane mixtures (D153).
    let (cal, h2) = chung_cal_h2(&p, st.t, rho * 1e-6, cv_r);
    if !(h2.is_finite() && h2 > 0.0 && cal.is_finite() && cal > 0.0) {
        return Err(TransportError::Refused(format!(
            "{CHUNG}: Chung dense-fluid term not positive at this state (H2 = {h2:.4e})"
        )));
    }
    Ok(Transported {
        info: Vec::new(),
        value: CAL_CM_S_K * cal,
        warnings,
    })
}

// ---------------------------------------------------------------------------------------------------------------
// Pedersen corresponding states (D146 Q10 step 2, rulings C1 to C15).
// ---------------------------------------------------------------------------------------------------------------
//
// Sources (values transcribed from the page images):
// - [PCS24] Pedersen, Christensen, Shaikh, Phase Behavior of Petroleum Reservoir Fluids, 3rd ed. (2024),
//   pp. 299-302, Eqs. 10.63 to 10.74, Table 10.16.
// - [PF87] Pedersen, K.S., Fredenslund, Aa. Chem. Eng. Sci. 42 (1987) 182-186, pp. 183-185, Eqs. 10 to 18.
// - [HMH75] Hanley, H.J.M., McCarty, R.D., Haynes, W.M. Cryogenics 15 (1975) 413-417: Eqs. 2, 3, 5, 6 (p. 413),
//   Table 2 (p. 414), Table 3 (p. 415), Table 4 (p. 416).
// Misprints resolved by D146 C1 to C4: GT(9) = 5.311764e-2 ([HMH75] Table 4; [PCS24] Table 10.16 prints 1e2); k7/T^2
// ([HMH75] Eq. 5, [PF87] Eq. 18; [PCS24] Eq. 10.72 prints T_2); F1 Delta-lambda' ([PF87] Eq. 17; [PCS24] Eq. 10.73
// prints F1'' lambda'); f(rho_r) = 1 + 0.053432 rho_r - ... ([PCS24] Eq. 10.66; [PF87] Eq. 12 prints 1.0053432 rho_r).
// The critical enhancement Delta-lambda_c is not built (C11). The methane BWR, eta0 and the mixing rules for Tc, Pc and
// the viscosity molar mass are M5-2's ([`crate::liquid_viscosity`]).

/// Methane thermal conductivity reference ([HMH75] Eqs. 2, 3, 5, 9; [PF87] Eqs. 17, 18), mW/(m K), density g/cm3.
pub mod methane_conductivity {
    use crate::liquid_viscosity::methane::{T_FREEZE, excess};
    use fs_numerics::math;

    /// [HMH75] Table 4 (p. 416): GT(1) to GT(9) of the dilute-gas conductivity, mW/(m K) (D146 C1).
    const GT: [f64; 9] = [
        -2.147621e5,
        2.190461e5,
        -8.618097e4,
        1.496099e4,
        -4.730660e2,
        -2.331178e2,
        3.778439e1,
        -2.320481,
        5.311764e-2,
    ];
    /// [HMH75] Table 2 (p. 414), thermal conductivity, Eq. 3: A, B, C, F.
    const A: f64 = -0.25276292;
    const B: f64 = 0.33432859;
    const C: f64 = 1.12;
    const F: f64 = 168.0;
    /// [HMH75] Table 2, Eq. 5: D = 1 and k1 to k7 ([PCS24] Table 10.16 l1 to l7).
    const K: [f64; 7] = [
        -7.0403639907,
        12.319512908,
        -8.8525979933e2,
        72.835897919,
        0.74421462902,
        -2.9706914540,
        2.2209758501e3,
    ];
    /// [PF87] Eq. 18 (p. 185) l1 to l7 ([PCS24] Table 10.16 m1 to m7): the term below the freezing point.
    const L: [f64; 7] = [-8.55109, 12.5539, -1020.85, 238.394, 1.31563, -72.5759, 1411.60];

    /// Dilute-gas conductivity, mW/(m K): sum GT(n) T^((n-4)/3) ([HMH75] Eq. 9, [PCS24] Eq. 10.70).
    pub fn lambda0(t: f64) -> f64 {
        let c = math::cbrt(t);
        let mut s = 0.0;
        let mut p = 1.0 / t;
        for g in GT {
            s += g * p;
            p *= c;
        }
        s
    }

    /// First density correction, mW/(m K) per g/cm3 ([HMH75] Eq. 3, [PCS24] Eq. 10.71).
    pub fn lambda1(t: f64) -> f64 {
        let d = C - math::ln(t / F);
        A + B * d * d
    }

    /// Delta-lambda' ([HMH75] Eq. 5, [PCS24] Eq. 10.72 with k7/T^2, D146 C2); rho g/cm3.
    pub fn delta_lambda(rho: f64, t: f64) -> f64 {
        excess(&K, 1.0, rho, t)
    }

    /// Delta-lambda'' ([PF87] Eq. 18, [PCS24] Eq. 10.74); rho g/cm3.
    pub fn delta_lambda2(rho: f64, t: f64) -> f64 {
        excess(&L, 1.0, rho, t)
    }

    /// Methane conductivity, mW/(m K), without the critical term ([PF87] Eq. 17, [PCS24] Eq. 10.73 with F1
    /// Delta-lambda', D146 C3; C11): lambda0 + lambda1 rho + F1 Delta-lambda' + F2 Delta-lambda''.
    pub fn lambda(rho: f64, t: f64) -> f64 {
        let h = math::tanh(t - T_FREEZE);
        let f1 = 0.5 * (h + 1.0);
        let f2 = 0.5 * (1.0 - h);
        let low = if f2 > 0.0 { f2 * delta_lambda2(rho, t) } else { 0.0 };
        lambda0(t) + lambda1(t) * rho + f1 * delta_lambda(rho, t) + low
    }
}

/// Methane's ideal-gas isobaric heat capacity of [SW91] (Setzmann and Wagner 1991, J. Phys. Chem. Ref. Data 20, 1061),
/// J/(mol K): the ideal-gas part of the Helmholtz equation, Eq. 5.2 with Table 33 (p. 1091),
/// cp/R = 1 + a3 + sum a_i (Theta_i tau)^2 e^(-Theta_i tau) / (1 - e^(-Theta_i tau))^2, tau = Tc/T, Tc = 190.564 K;
/// R_m = 8.31451 J/(mol K) (p. 1064). Valid 60 to 3000 K (p. 1086: Eq. 3.8, the same equation with Table 27). Used
/// for the reference below the database cp_ig range (D146 step 2b, Q4).
pub mod methane_cp0 {
    use fs_numerics::math;

    /// [SW91] Table 33: a3.
    const A3: f64 = 3.0016;
    /// [SW91] Table 33: a4 to a8 and Theta4 to Theta8 (reduced by Tc).
    const A: [f64; 5] = [0.008449, 4.6942, 3.4865, 1.6572, 1.4115];
    const THETA: [f64; 5] = [3.40043240, 10.26951575, 20.43932747, 29.93744884, 79.13351945];
    const TC: f64 = 190.564;
    const R_M: f64 = 8.31451;
    /// [SW91] p. 1086: the range of Eq. 3.8.
    pub const T_MIN: f64 = 60.0;
    pub const T_MAX: f64 = 3000.0;

    /// Ideal-gas Cp, J/(mol K).
    pub fn cp(t: f64) -> f64 {
        let tau = TC / t;
        let mut s = 1.0 + A3;
        for (a, th) in A.iter().zip(THETA) {
            let x = th * tau;
            let e = math::exp(-x);
            let d = 1.0 - e;
            s += a * x * x * e / (d * d);
        }
        s * R_M
    }
}

/// Methane's triple-point temperature, K: Setzmann and Wagner (1991), J. Phys. Chem. Ref. Data 20, 1061, p. 1064
/// ("Physical constants for methane"). Below it Pedersen CS conductivity warns: the reference fluid is not a fluid
/// there (D156 Q-H3).
pub const METHANE_T_TRIPLE: f64 = 90.6941;
/// The lowest reference temperature the engine validates against measured data: V059, n-decane liquid at 280 K and
/// 50 MPa, T0 = 42.5869 K. Below it refused (D156 Q-H3, the coordinator's ruling): an evidence bound, not a source
/// limit.
pub const PEDERSEN_T0_VALIDATED_MIN: f64 = 42.58;

const PEDERSEN: &str = "thermal conductivity (Pedersen corresponding states)";
const ATM: f64 = 101_325.0;
/// [HMH75] p. 414: the conductivity equation is fitted from 99 to 725 K, to 100 MPa, densities to about 2.7 rho_c.
pub const HMH75_T_MAX: f64 = 725.0;
pub const HMH75_P_MAX_PA: f64 = 100.0e6;
pub const HMH75_RHO_R_MAX: f64 = 2.7;

/// f(rho_r), [PCS24] Eq. 10.66 (D146 C4).
pub fn internal_density_factor(rho_r: f64) -> f64 {
    1.0 + rho_r * (0.053432 + rho_r * (-0.030182 - 0.029725 * rho_r))
}

/// Internal-energy conductivity, W/(m K), [PCS24] Eq. 10.65 in coherent SI (D146 C9): eta Pa s, cp J/(mol K),
/// m kg/mol.
pub fn internal_part(eta: f64, cp: f64, rho_r: f64, m: f64) -> f64 {
    1.18653 * eta * (cp - 2.5 * R) * internal_density_factor(rho_r) / m
}

/// The conductivity alpha of a component, [PCS24] Eq. 10.67 ([PF87] Eq. 16), at the reduced density of Eq. 10.27.
pub fn conductivity_alpha(rho_r: f64, m_g_mol: f64) -> f64 {
    1.0 + 0.0006004 * pow(rho_r, 2.043) * pow(m_g_mol, 1.086)
}

/// Mixture molar mass of the translational part, [PCS24] Eq. 10.64 (Murad and Gubbins), g/mol in, g/mol out; `pc`
/// in any unit. For a pure fluid it is M/2 (D146 C14).
pub fn murad_gubbins(x: &[f64], tc: &[f64], pc: &[f64], m_g_mol: &[f64]) -> f64 {
    let (tc_mix, pc_mix) = crate::liquid_viscosity::pedersen_critical(x, tc, pc);
    let r: Vec<f64> = tc.iter().zip(pc).map(|(t, p)| fs_numerics::math::cbrt(t / p)).collect();
    let mut s = 0.0;
    for i in 0..x.len() {
        for j in 0..x.len() {
            let d = r[i] + r[j];
            s += x[i] * x[j] * (1.0 / m_g_mol[i] + 1.0 / m_g_mol[j]).sqrt() * pow(tc[i] * tc[j], 0.25) / (d * d);
        }
    }
    pow(s, -2.0) * pow(tc_mix, -1.0 / 3.0) * pow(pc_mix, 4.0 / 3.0) / 16.0
}

/// One component of a Pedersen conductivity: Tc K, Pc Pa, M kg/mol.
#[derive(Debug, Clone, Copy)]
pub struct CsComponent {
    pub tc: f64,
    pub pc: f64,
    pub molar_mass: f64,
}

/// The parts of a Pedersen corresponding-states conductivity, for the tests and the report.
#[derive(Debug, Clone, Copy)]
pub struct CsParts {
    /// W/(m K).
    pub value: f64,
    /// Reference state: K, atm, methane density g/cm3.
    pub t0: f64,
    pub p0_atm: f64,
    pub rho0: f64,
}

/// Pedersen corresponding-states thermal conductivity ([PCS24] Eq. 10.63, [PF87] Eq. 11) of a mixture at `t` K and `p`
/// Pa. `cp_mix` is the mixture's ideal-gas Cp at T and `cp_ch4` methane's ideal-gas Cp as a function of T, J/(mol K).
/// No phase density enters (as M5-2's viscosity).
pub fn pedersen_cs_parts(
    t: f64,
    p: f64,
    x: &[f64],
    comps: &[CsComponent],
    cp_mix: f64,
    cp_ch4: &dyn Fn(f64) -> f64,
    root: crate::liquid_viscosity::methane::Root,
) -> Result<CsParts, crate::liquid_viscosity::LiquidViscosityError> {
    use crate::liquid_viscosity::{methane, pedersen_critical, pedersen_molar_mass};
    let tc: Vec<f64> = comps.iter().map(|c| c.tc).collect();
    let pc: Vec<f64> = comps.iter().map(|c| c.pc / ATM).collect();
    let m: Vec<f64> = comps.iter().map(|c| c.molar_mass * 1e3).collect();
    let p_atm = p / ATM;
    // Mixture Tc, Pc ([PCS24] Eqs. 10.19, 10.22); reduced density, Eq. 10.27 (D146 C7).
    let (tc_mix, pc_mix) = pedersen_critical(x, &tc, &pc);
    let rho_a = methane::density_root(t * methane::TC / tc_mix, p_atm * methane::PC_ATM / pc_mix, root)?;
    let rho_r = rho_a * methane::M * 1e-3 / methane::RHO_C_G_CM3;
    // alpha, Eqs. 10.67, 10.68 (D146 C5): alpha_mix = sum sum z_i z_j sqrt(alpha_i alpha_j) = (sum z_i sqrt(alpha_i))^2.
    let s: f64 = x
        .iter()
        .zip(&m)
        .map(|(z, mi)| z * conductivity_alpha(rho_r, *mi).sqrt())
        .sum();
    let a_mix = s * s;
    let a_o = conductivity_alpha(rho_r, methane::M);
    // Reference state with alpha ([PF87] p. 185, D146 C6).
    let t0 = t * methane::TC * a_o / (tc_mix * a_mix);
    let p0 = p_atm * methane::PC_ATM * a_o / (pc_mix * a_mix);
    let rho0 = methane::density_root(t0, p0, root)? * methane::M * 1e-3;
    let lambda_o = methane_conductivity::lambda(rho0, t0) * 1e-3;
    // Internal parts (D146 C8, C9): eta* the zero-density limit of the corresponding-states viscosity.
    let m0 = methane::M * 1e-3;
    let lambda_int_o = internal_part(methane::eta0(t0) * 1e-7, cp_ch4(t0), rho0 / methane::RHO_C_G_CM3, m0);
    let m_visc = pedersen_molar_mass(x, &m);
    let eta_mix = pow(tc_mix / methane::TC, -1.0 / 6.0)
        * pow(pc_mix / methane::PC_ATM, 2.0 / 3.0)
        * (m_visc / methane::M).sqrt()
        * methane::eta0(t * methane::TC / tc_mix)
        * 1e-7;
    // The molar mass of the internal part: the number average (D146 C15).
    let m_n: f64 = x.iter().zip(&m).map(|(z, mi)| z * mi).sum::<f64>() * 1e-3;
    let lambda_int_mix = internal_part(eta_mix, cp_mix, rho_r, m_n);
    // Translational molar-mass ratio, Eq. 10.64 for both (D146 C14).
    let m_ratio =
        murad_gubbins(x, &tc, &pc, &m) / murad_gubbins(&[1.0], &[methane::TC], &[methane::PC_ATM], &[methane::M]);
    let value = pow(pc_mix / methane::PC_ATM, 2.0 / 3.0) / (pow(tc_mix / methane::TC, 1.0 / 6.0) * m_ratio.sqrt())
        * (a_mix / a_o)
        * (lambda_o - lambda_int_o)
        + lambda_int_mix;
    Ok(CsParts {
        value,
        t0,
        p0_atm: p0,
        rho0,
    })
}

/// Pedersen corresponding-states conductivity of one phase (D146 step 2): the mixture's ideal-gas Cp and methane's
/// from the database with the Q3 rules ([SW91] below the database range); warnings where methane's reference state
/// leaves [HMH75]'s fitted range. `root`: methane's BWR root, the densest for a liquid, the lightest for a vapour
/// (D146 step 2b, Q3).
pub fn pedersen_phase(
    st: &PhaseState,
    root: crate::liquid_viscosity::methane::Root,
) -> Result<Transported, TransportError> {
    use crate::liquid_viscosity::LiquidViscosityError;
    let mut warnings = Vec::new();
    let idx: Vec<usize> = (0..st.x.len()).filter(|&i| st.x[i] > 0.0).collect();
    let x: Vec<f64> = idx.iter().map(|&i| st.x[i]).collect();
    let comps: Vec<CsComponent> = idx
        .iter()
        .map(|&i| {
            let c = &st.components[i];
            CsComponent {
                tc: c.tc,
                pc: c.pc,
                molar_mass: c.molar_mass,
            }
        })
        .collect();
    let cp_mix = ideal_gas_cp(st, &x, &idx, PEDERSEN, "Pedersen", &mut warnings)?;
    let ch4 = fs_components::Database::builtin()
        .find("methane")
        .and_then(|c| c.cp_ig.map(|v| v.value))
        .ok_or_else(|| TransportError::MissingData {
            method: PEDERSEN,
            compound: "methane (reference)".to_string(),
            item: "ideal-gas heat capacity",
        })?;
    // Below the database range the reference takes [SW91]'s ideal-gas Cp (D146 step 2b, Q4).
    let (ch4_lo, ch4_hi) = ch4.range();
    let cp_ch4 = |t: f64| if t < ch4_lo { methane_cp0::cp(t) } else { ch4.cp(t) };
    let parts = match pedersen_cs_parts(st.t, st.p, &x, &comps, cp_mix, &cp_ch4, root) {
        Ok(v) => v,
        Err(LiquidViscosityError::NoReferenceDensity { t0, p0_atm }) => {
            return Err(TransportError::Refused(format!(
                "{PEDERSEN}: methane has no density at the reference state {t0:.2} K, {:.4} MPa",
                p0_atm * ATM * 1e-6
            )));
        }
        Err(e) => return Err(TransportError::Refused(format!("{PEDERSEN}: {}", e.text()))),
    };
    // D156 Q-H3 (the coordinator's ruling): refused below the lowest validated reference temperature (an evidence
    // bound); warned below methane's triple point (`pedersen_phase` below). A heavy crude liquid at 300 K maps to
    // T0 = 10.8 K, where the reference equation gave -327 W/(m K).
    if parts.t0 < PEDERSEN_T0_VALIDATED_MIN {
        return Err(TransportError::Refused(format!(
            "{PEDERSEN}: methane reference temperature {:.2} K is below {PEDERSEN_T0_VALIDATED_MIN} K, the lowest              validated (V059), and below methane's triple point; the heavy-oil extension that would apply is not              built (D156)",
            parts.t0
        )));
    }
    if parts.t0 < methane_cp0::T_MIN || parts.t0 > ch4_hi {
        let (lo, hi) = if parts.t0 < methane_cp0::T_MIN {
            (methane_cp0::T_MIN, methane_cp0::T_MAX)
        } else {
            (methane_cp0::T_MIN, ch4_hi)
        };
        warnings.push(format!(
            "Pedersen: methane ideal-gas heat capacity: reference T0 = {:.2} K is outside its range {lo:.2} to \
             {hi:.2} K; extrapolated",
            parts.t0
        ));
    }
    if parts.t0 > HMH75_T_MAX || parts.p0_atm * ATM > HMH75_P_MAX_PA {
        warnings.push(format!(
            "Pedersen: methane reference state {:.2} K, {:.2} MPa is outside the fitted 99 to 725 K, to 100 MPa \
             (Hanley, McCarty and Haynes 1975, p. 414)",
            parts.t0,
            parts.p0_atm * ATM * 1e-6
        ));
    }
    let rho_r0 = parts.rho0 / crate::liquid_viscosity::methane::RHO_C_G_CM3;
    if parts.t0 < METHANE_T_TRIPLE {
        warnings.push(format!(
            "Pedersen: methane reference temperature {:.2} K is below methane's triple point, {METHANE_T_TRIPLE} K              (Setzmann and Wagner 1991, p. 1064); validated here by V059 only (D156)",
            parts.t0
        ));
    }
    if rho_r0 > HMH75_RHO_R_MAX {
        warnings.push(format!(
            "Pedersen: methane reference density {rho_r0:.3} rho_c is above about 2.7 rho_c (Hanley, McCarty and              Haynes 1975, p. 414)"
        ));
    }
    Ok(Transported {
        info: Vec::new(),
        value: parts.value,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::TransportComponent;
    use crate::gas_viscosity::{ChungComponent, DEBYE};
    use fs_components::{CpIdealGas, Family};

    fn c1() -> ChungComponent {
        ChungComponent {
            tc: 190.564,
            vc: 98.6e-6,
            omega: 0.0114,
            molar_mass: 0.016_043,
            dipole: 0.0,
            kappa: 0.0,
        }
    }
    fn nc4() -> ChungComponent {
        ChungComponent {
            tc: 425.12,
            vc: 255.0e-6,
            omega: 0.200,
            molar_mass: 0.058_123,
            dipole: 0.0,
            kappa: 0.0,
        }
    }
    fn water() -> ChungComponent {
        ChungComponent {
            tc: 647.096,
            vc: 55.9e-6,
            omega: 0.3443,
            molar_mass: 0.018_015,
            dipole: 1.8 * DEBYE,
            kappa: 0.075908,
        }
    }

    /// D146 C14: the Pedersen model on a component with the reference's own Tc, Pc and M gives the methane reference
    /// to 1e-12 (Eq. 10.64 applied to both, so Mx/Mo = 1 exactly), liquid and gas states.
    #[test]
    fn setzmann_wagner_cp0_matches_coolprop() {
        // CoolProp 8.0.0 methane cp0molar (test reference only; D146 step 2b, Q4), J/(mol K).
        for (t, want) in [
            (60.0, 33.271510),
            (100.0, 33.275929),
            (200.0, 33.513042),
            (300.0, 35.777516),
            (500.0, 46.506840),
        ] {
            let got = methane_cp0::cp(t);
            assert!(((got - want) / want).abs() < 1e-7, "{t} K: {got} vs {want}");
        }
    }

    #[test]
    fn pedersen_on_methane_is_the_reference() {
        use crate::liquid_viscosity::methane;
        let ch4 = CsComponent {
            tc: methane::TC,
            pc: methane::PC_ATM * ATM,
            molar_mass: methane::M * 1e-3,
        };
        let cp = |t: f64| 4.0 * R + 1e-3 * t;
        for (t, p) in [(120.0, 2e6), (150.0, 10e6), (250.0, 1e5), (300.0, 20e6), (400.0, 50e6)] {
            let v = pedersen_cs_parts(t, p, &[1.0], &[ch4], cp(t), &cp, methane::Root::Densest)
                .unwrap()
                .value;
            let rho = methane::density(t, p / ATM).unwrap() * methane::M * 1e-3;
            let r = methane_conductivity::lambda(rho, t) * 1e-3;
            assert!((v / r - 1.0).abs() < 1e-12, "{t} {p}: {v} {r}");
        }
        let m = murad_gubbins(&[1.0], &[methane::TC], &[methane::PC_ATM], &[methane::M]);
        assert!((m / (0.5 * methane::M) - 1.0).abs() < 1e-14);
    }

    /// At zero density H2 = 1 and Eq. 12 reduces to Eq. 9 exactly; at 1 Pa to 1e-6.
    #[test]
    fn dense_tends_to_dilute() {
        let comps = [c1(), nc4(), water()];
        let p = chung_mix(&[0.8, 0.15, 0.05], &comps);
        let d = chung_dilute_cal(&p, 350.0, 4.2);
        assert!((chung_cal(&p, 350.0, 0.0, 4.2) / d - 1.0).abs() < 1e-15);
        let rho = 1.0 / (8.314_462_618 * 350.0) * 1e-6;
        assert!((chung_cal(&p, 350.0, rho, 4.2) / d - 1.0).abs() < 1e-6);
    }

    /// A monatomic fluid (Cv/R = 3/2, alpha = 0): Psi = 1 and Eq. 9 is the Eucken limit 7.452 eta0 / M.
    #[test]
    fn monatomic_is_eucken() {
        let p = chung_mix(&[1.0], &[c1()]);
        let l = chung_dilute_cal(&p, 300.0, 1.5);
        let e = 7.452 * chung_dilute_poise(&p, 300.0) / p.m;
        assert!((l / e - 1.0).abs() < 1e-15);
    }

    #[test]
    fn pure_limit_and_order() {
        let a = chung(&[1.0], &[nc4()], 400.0, 2000.0, 12.0);
        let b = chung(&[0.0, 1.0, 0.0], &[c1(), nc4(), water()], 400.0, 2000.0, 12.0);
        assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
        let u = chung(&[0.7, 0.2, 0.1], &[c1(), nc4(), water()], 320.0, 5000.0, 5.0);
        let v = chung(&[0.1, 0.7, 0.2], &[water(), c1(), nc4()], 320.0, 5000.0, 5.0);
        assert!((u / v - 1.0).abs() < 1e-12);
        assert!(u.is_finite() && u > 0.0);
    }

    const CP: CpIdealGas = CpIdealGas::Polynomial {
        a: [4.0, 0.0, 0.0, 0.0, 0.0],
        t_min: 200.0,
        t_max: 1000.0,
    };

    fn tc(name: &str, cp_ig: Option<CpIdealGas>, strict: bool) -> TransportComponent {
        TransportComponent {
            name: name.into(),
            cas: "1".into(),
            family: Family::Paraffin,
            hypothetical: false,
            molar_mass: 0.03,
            tc: 300.0,
            pc: 5e6,
            omega: 0.1,
            vc: Some(1.5e-4),
            dipole: None,
            chung_kappa: None,
            parachor: None,
            cp_ig,
            cp_ig_strict: strict,
            viscosity_correction: Vec::new(),
            tb: None,
            sg: None,
        }
    }

    fn state<'a>(t: f64, x: &'a [f64], c: &'a [TransportComponent]) -> PhaseState<'a> {
        PhaseState {
            t,
            p: 1e6,
            x,
            components: c,
            density: 10.0,
            molar_mass: 0.03,
        }
    }

    /// D146 Q3: Cv/R = cp/R - 1 (here 3.0); a missing cp_ig refused, named; outside its range warned, or refused when
    /// strict; an absent component (x = 0) needs none.
    #[test]
    fn heat_capacity_rules() {
        let a = tc("A", Some(CP), false);
        let r = chung_phase(&state(350.0, &[1.0], std::slice::from_ref(&a))).unwrap();
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        let comps = [ChungComponent {
            tc: 300.0,
            vc: 1.5e-4,
            omega: 0.1,
            molar_mass: 0.03,
            dipole: 0.0,
            kappa: 0.0,
        }];
        let hand = chung(&[1.0], &comps, 350.0, 10.0 / 0.03, 3.0);
        assert!((r.value / hand - 1.0).abs() < 1e-14, "{} {hand}", r.value);
        let none = tc("B", None, false);
        let e = chung_phase(&state(350.0, &[0.5, 0.5], &[a.clone(), none.clone()])).unwrap_err();
        assert_eq!(
            e.text(),
            "thermal conductivity (Chung): B has no ideal-gas heat capacity"
        );
        assert!(chung_phase(&state(350.0, &[1.0, 0.0], &[a.clone(), none])).is_ok());
        let w = chung_phase(&state(150.0, &[1.0], std::slice::from_ref(&a))).unwrap();
        assert_eq!(w.warnings.len(), 1, "{:?}", w.warnings);
        assert!(w.warnings[0].contains("A ideal-gas heat capacity: T = 150.00 K is outside"));
        let s = tc("S", Some(CP), true);
        assert!(matches!(
            chung_phase(&state(150.0, &[1.0], &[s])),
            Err(TransportError::Refused(_))
        ));
    }

    /// D146 Q5 warnings: T/Tc < 0.4, rho_r > 2.5, T outside 80 to 973 K, P above 124.7 MPa.
    #[test]
    fn range_warnings() {
        let a = tc("A", Some(CP), false);
        let mut st = state(100.0, &[1.0], std::slice::from_ref(&a));
        st.density = 0.03 / 1.5e-4 * 3.0; // rho_r 3
        st.p = 200e6;
        let w = chung_phase(&st).unwrap().warnings;
        // cp range (100 K < 200 K), T/Tc 0.333, rho_r 3, P; 100 K is inside 80 to 973 K.
        assert_eq!(w.len(), 4, "{w:?}");
        st.t = 1000.0;
        st.p = 1e6;
        st.density = 10.0;
        let w = chung_phase(&st).unwrap().warnings;
        assert_eq!(w.len(), 1, "{w:?}"); // 1000 K: inside the cp range, outside 80 to 973 K
        assert!(w[0].contains("outside the tested 80 to 973 K"));
    }

    /// D153 Q-D12 as amended by D177: polar components are refused above 5 mol %, and below it taken with a warning, the value going
    /// to the one without them; absent (x = 0) they are ignored.
    #[test]
    fn polar_refused() {
        let mut w = tc("Water", Some(CP), false);
        w.family = Family::Water;
        let e = chung_phase(&state(350.0, &[1.0], std::slice::from_ref(&w))).unwrap_err();
        assert!(matches!(e, TransportError::Refused(_)), "{e:?}");
        assert_eq!(
            e.text(),
            "thermal conductivity (Chung): Water is polar: Chung's polar beta not in the engine (D153 Q-D7); taken without it up \
             to 5 mol % (D177)"
        );
        w.dipole = Some(1.85 * DEBYE);
        let a = tc("A", Some(CP), false);
        let at = |x: f64| chung_phase(&state(350.0, &[1.0 - x, x], &[a.clone(), w.clone()]));
        assert!(at(0.0501).is_err());
        let none = at(0.0).unwrap();
        assert!(none.warnings.is_empty());
        for (x, most) in [(1e-9, 1e-8), (1e-4, 1e-3), (0.05, 0.1)] {
            let v = at(x).unwrap();
            assert!(
                (v.value / none.value - 1.0).abs() < most,
                "{x}: {} {}",
                v.value,
                none.value
            );
            assert!(v.warnings.iter().any(|w| w.contains("polar components (Water)")));
        }
    }

    /// D153 Q-D12 (replacing Q-D11 (a)): H2S, polar by CAS, is refused for conductivity at every density, as for
    /// viscosity, though Table IV's H2 has no pole or root for it on y <= 0.5.
    #[test]
    fn h2s_conductivity_refused() {
        let mut h2s = tc("Hydrogen sulfide", Some(CP), false);
        (h2s.cas, h2s.family) = ("7783-06-4".into(), Family::AcidGas);
        (h2s.tc, h2s.pc, h2s.omega, h2s.molar_mass) = (373.1009, 9.0e6, 0.1005, 0.034_076);
        (h2s.vc, h2s.dipole) = (Some(98.154e-6), Some(0.97 * DEBYE));
        assert!(matches!(
            crate::gas_viscosity::chung_phase(&state(350.0, &[1.0], std::slice::from_ref(&h2s))),
            Err(TransportError::Refused(_))
        ));
        for y in [1e-4, 0.05, 0.1, 0.244, 0.3, 5.0 / 12.0, 0.5] {
            let mut st = state(350.0, &[1.0], std::slice::from_ref(&h2s));
            st.molar_mass = h2s.molar_mass;
            st.density = y * 6.0 / 98.154e-6 * h2s.molar_mass;
            let comp = ChungComponent {
                tc: h2s.tc,
                vc: 98.154e-6,
                omega: h2s.omega,
                molar_mass: h2s.molar_mass,
                dipole: 0.97 * DEBYE,
                kappa: 0.0,
            };
            let (_, h2) = chung_cal_h2(&chung_mix(&[1.0], &[comp]), 350.0, st.molar_density() * 1e-6, 3.0);
            assert!(h2.is_finite() && h2 > 0.0, "y = {y}: H2 = {h2}");
            let e = chung_phase(&st).unwrap_err();
            assert!(
                e.text()
                    .contains("Hydrogen sulfide is polar: Chung's polar beta not in the engine (D153 Q-D7)")
            );
        }
    }
}
