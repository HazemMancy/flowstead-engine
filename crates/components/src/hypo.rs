//! Hypothetical (pseudo-) components from normal boiling point, specific gravity and molar mass (task M1-10).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Correlations (DATA_SOURCES section 3, class A: published equations; written from the journal forms, never from
//! a data book that reprints them, DATA_SOURCES 5.4):
//!
//! - Riazi and Daubert (1987), Ind. Eng. Chem. Res. 26, 755: Tc, Pc, MW, exponential form, Tb in K.
//! - Riazi and Daubert (1980), Hydrocarbon Process. 59(3), 115: Vc, power-law form, Tb in degR.
//! - Lee and Kesler (1975), AIChE J. 21, 510: omega from the vapour-pressure equation, the default at every Tbr,
//!   held above Tb 1150 K (D165).
//! - Kesler and Lee (1976), Hydrocarbon Process. 55(3), 153: Tc, Pc, MW, and the Watson-K omega above Tbr = 0.8,
//!   since D165 for the density method only.
//! - Twu (1984), Fluid Phase Equilib. 16, 137: n-alkane reference and SG perturbation for Tc, Pc, Vc, MW.
//! - Edmister (1958), Petroleum Refiner 37(4), 173: omega from Tb, Tc, Pc.
//!
//! Sources of the constants as checked (D47, D48, 2026-11-14; details in DATA_SOURCES section 3):
//!
//! - Kesler and Lee (1976) MW, Tc, Pc, omega (Tbr > 0.8): original not seen. Whitson and Brule, Phase Behavior,
//!   SPE Monograph 20 (2000), Eqs. 5.46, 5.52, 5.56, 5.61 (degR, psia), and Riazi, Characterization and Properties
//!   of Petroleum Fractions, ASTM MNL50 (2005), Eqs. 2.54, 2.69, 2.70, 2.107 (K, bar; the same coefficients
//!   converted). Both agree with every coefficient here.
//! - Lee-Kesler omega (Tbr <= 0.8): Whitson and Brule Eq. 5.60 and Riazi Eq. 2.105 agree; the reference pressure is
//!   1 atm (owner, D48; Whitson and Brule print 14.7 psia), to be confirmed against Lee and Kesler (1975) in M2-7.
//! - Edmister (1958): original not seen. omega = (3/7) [Tb / (Tc - Tb)] log10(Pc / 1 atm) - 1: Whitson and Brule
//!   Eq. 5.62 (with 14.7 psia) and the DESIGN II General Reference Guide (WinSim; ChemTran, Edmister option; Pc
//!   in atm). The copy of the guide that was read prints the equation without the "- 1" (a misprint: it would give
//!   1.48 for n-decane); the owner's v16 copy has it.
//! - Riazi and Daubert (1980) Vc: original not seen. Whitson and Brule Eq. 5.64 (ft3/lb-mol, degR) and Riazi
//!   Eq. 2.98 (cm3/mol, K) agree after conversion.
//! - Riazi and Daubert (1987) Tc, Pc: Riazi Eqs. 2.65, 2.66 and Jamialahmadi et al., Pet. Sci. 9 (2012) 370,
//!   Table 1, agree. MW: Riazi Eq. 2.51, the constants as modified for the API Technical Data Book to reach MW 700
//!   (one witness). The original paper is in the owner's folder: M2-7.
//! - Twu (1984): every constant checked against the original paper, Eqs. 1 to 4, 8 and 11 to 23.
//!
//! Accuracy of the MW correlations (test `mw_correlations_by_family`, D48): Kesler-Lee is 5 to 8 % high for pure
//! paraffins and aromatics (its own accuracy, not a typing error: Riazi Table 2.14 gives 8.2 % average); Twu is
//! best for pure compounds and 4 to 8 % low for C13 to C20 petroleum fractions; Riazi-Daubert is best for those.
//!
//! Inputs and outputs are SI (K, Pa, kg/kmol, m3/kmol); the correlations' own units are converted at the edges.
//! When SG is not given it is set from a Watson characterisation factor of 12 (a choice to confirm, D43); when
//! Tb is not given it is solved from MW with the chosen method's MW correlation.

use crate::{Compound, CompoundId, CpIdealGas, CpaConstants, CpaScheme, Family, Grade, Origin, Sourced};
use fs_numerics::{RootTol, brent, consts::R, math};
use std::borrow::Cow;

/// K to degrees Rankine.
const RANKINE: f64 = 1.8;
/// Pa per psi (lbf/in2, standard gravity).
const PSI: f64 = 6_894.757_293_168_361;
/// m3/kg per ft3/lb.
const FT3_PER_LB: f64 = 0.028_316_846_592 / 0.453_592_37;
/// m3/kmol per ft3/lbmol (same ratio).
const FT3_PER_LBMOL: f64 = FT3_PER_LB;
pub(crate) const ATM: f64 = 101_325.0;
/// The `what` of [`HypotheticalError::Unphysical`] for a critical temperature not above the boiling point.
pub(crate) const TC_NOT_ABOVE_TB: &str = "critical temperature (not above Tb)";
/// Watson K assumed when SG is not given.
const WATSON_K_DEFAULT: f64 = 12.0;
/// Upper end of the boiling-point search from MW, K.
const TB_MAX: f64 = 1500.0;

/// What the user gives for one hypothetical (Flowstead's `Hypothetical`, flowsheet.schema.json). SI: K, Pa,
/// kg/kmol; SG at 60 F / 60 F. Tc, Pc and omega override the estimates.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct HypotheticalSpec {
    pub name: String,
    pub nbp: Option<f64>,
    pub molar_mass: Option<f64>,
    pub sg: Option<f64>,
    pub tc: Option<f64>,
    pub pc: Option<f64>,
    pub omega: Option<f64>,
}

/// Correlation for Tc, Pc, MW and Vc.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PseudoMethod {
    /// Riazi-Daubert 1987 for Tc, Pc, MW; Riazi-Daubert 1980 for Vc.
    RiaziDaubert,
    /// Kesler-Lee 1976 for Tc, Pc, MW; Riazi-Daubert 1980 for Vc.
    LeeKesler,
    /// Twu 1984 for Tc, Pc, MW and Vc, the default (D165); above Tb [`TWU_TB_MAX`] Tc and Pc continued by the
    /// shape of Kesler-Lee.
    #[default]
    Twu,
}

/// Correlation for the acentric factor.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OmegaMethod {
    /// Lee-Kesler 1975 vapour pressure at every Tb/Tc; above Tb [`OMEGA_TB_MAX`] the value of that Tb on the same
    /// Watson K line (D165).
    #[default]
    LeeKesler,
    /// Lee-Kesler 1975 for Tbr <= 0.8, the Kesler-Lee 1976 Watson-K form above: the engine's omega before D165, kept
    /// for the density method, which was tested with it (D164).
    LeeKeslerWatson,
    Edmister,
}

/// The methods of one characterisation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Characterisation {
    pub critical: PseudoMethod,
    pub omega: OmegaMethod,
}

/// A property that was estimated rather than given, and by which correlation (a method id, also used as the
/// `source` of the value in the compound).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Estimated {
    pub property: &'static str,
    pub method: &'static str,
}

/// The `estimateHypotheticals` result for one hypothetical (Flowstead's `HypotheticalProperties`): SI, K, Pa,
/// m3/kmol, kg/kmol; SG at 60 F / 60 F.
#[derive(Debug, Clone, PartialEq)]
pub struct HypotheticalProperties {
    pub name: String,
    pub normal_boiling_point: f64,
    pub molecular_weight: f64,
    pub specific_gravity: f64,
    pub critical_temperature: f64,
    pub critical_pressure: f64,
    pub acentric_factor: f64,
    pub critical_volume: f64,
    pub watson_k: f64,
    /// Fields estimated by the correlations, as `<field> (<method>)`.
    pub estimated: Vec<String>,
}

/// Why a hypothetical could not be characterised.
#[derive(Debug, Clone, PartialEq)]
pub enum HypotheticalError {
    /// Neither the normal boiling point nor the molar mass is given.
    NeedNbpOrMolarMass { name: String },
    /// A value is not finite or not positive, or the name is empty.
    Invalid {
        name: String,
        what: &'static str,
        value: f64,
    },
    /// No boiling point reproduces the molar mass within 200 K to 1500 K.
    NoBoilingPoint { name: String, molar_mass: f64 },
    /// The correlations gave a non-physical result (e.g. Tc not above Tb).
    Unphysical {
        name: String,
        what: &'static str,
        value: f64,
    },
}

impl core::fmt::Display for HypotheticalError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NeedNbpOrMolarMass { name } => {
                write!(
                    f,
                    "hypothetical '{name}': give the normal boiling point or the molar mass"
                )
            }
            Self::Invalid { name, what, value } => write!(f, "hypothetical '{name}': invalid {what}: {value}"),
            Self::NoBoilingPoint { name, molar_mass } => write!(
                f,
                "hypothetical '{name}': no boiling point between 200 and 1500 K gives molar mass {molar_mass}"
            ),
            Self::Unphysical { name, what, value } => {
                write!(
                    f,
                    "hypothetical '{name}': the correlations give an unphysical {what}: {value}"
                )
            }
        }
    }
}

impl std::error::Error for HypotheticalError {}

// ---- Method ids (the `source` of an estimated value) ------------------------------------------------------------

const RD87: &str = "riazi-daubert-1987";
/// Molar mass (and a boiling point found from it) with the Riazi-Daubert method: the API form of the correlation,
/// as reprinted in Riazi (2005), Eq. 2.51, p. 55; not the constants of the 1987 paper (D53, D54).
pub const RD_MW_API: &str = "riazi-daubert-api-form-riazi-2005-eq-2.51";
const RD80: &str = "riazi-daubert-1980";
const KL76: &str = "kesler-lee-1976";
const LK75: &str = "lee-kesler-1975";
/// The Lee-Kesler omega above [`OMEGA_TB_MAX`] (D165).
pub const LK75_HELD: &str = "lee-kesler-1975-held-above-tb-1150-k";
/// Twu's Tc and Pc above [`TWU_TB_MAX`] (D165).
pub const TWU84_CONTINUED: &str = "twu-1984-continued-by-kesler-lee-1976";
const TWU84: &str = "twu-1984";
const ED58: &str = "edmister-1958";
const WATSON: &str = "watson-k-12";
const USER: &str = "user";

// ---- Riazi-Daubert ---------------------------------------------------------------------------------------------

/// theta = a exp(b Tb + c SG + d Tb SG) Tb^e SG^f, Tb in K (Riazi and Daubert 1987).
fn rd87(k: [f64; 6], tb: f64, sg: f64) -> f64 {
    k[0] * math::exp(k[1] * tb + k[2] * sg + k[3] * tb * sg) * math::pow(tb, k[4]) * math::pow(sg, k[5])
}

const RD87_MW: [f64; 6] = [42.965, 2.097e-4, -7.78712, 2.08476e-3, 1.26007, 4.98308];
const RD87_TC: [f64; 6] = [9.5233, -9.314e-4, -0.544442, 6.4791e-4, 0.81067, 0.53691];
/// Pc in bar.
const RD87_PC: [f64; 6] = [3.1958e5, -8.505e-3, -4.8014, 5.749e-3, -0.4844, 4.0846];

fn rd87_tc(tb: f64, sg: f64) -> f64 {
    rd87(RD87_TC, tb, sg)
}
fn rd87_pc(tb: f64, sg: f64) -> f64 {
    rd87(RD87_PC, tb, sg) * 1e5
}
fn rd87_mw(tb: f64, sg: f64) -> f64 {
    rd87(RD87_MW, tb, sg)
}

/// Molar mass, kg/kmol, from Tb (K) and SG by the Riazi-Daubert API form ([R05] Eq. 2.51, p. 55; stated for M 70 to
/// 700, Tb 300 to 850 K): the assay-cut MW of D150 Q-A10. Method id [`RD_MW_API`].
pub fn riazi_daubert_api_mw(tb: f64, sg: f64) -> f64 {
    rd87_mw(tb, sg)
}

/// Vc in m3/kmol: vc [ft3/lb-mol] = 7.0434e-7 Tb^2.3829 SG^-1.683 (Tb in degR) (Riazi and Daubert 1980; Whitson
/// and Brule 2000, Eq. 5.64). A molar volume: M1-10 first read it as ft3/lb and multiplied by MW (150 times too
/// large) and replaced it with constants that neither book has; corrected in D47.
fn rd80_vc(tb: f64, sg: f64) -> f64 {
    7.0434e-7 * math::pow(tb * RANKINE, 2.3829) * math::pow(sg, -1.683) * FT3_PER_LBMOL
}

// ---- Kesler-Lee ------------------------------------------------------------------------------------------------

fn kl76_tc(tb: f64, sg: f64) -> f64 {
    let t = tb * RANKINE;
    (341.7 + 811.0 * sg + (0.4244 + 0.1174 * sg) * t + (0.4669 - 3.2623 * sg) * 1e5 / t) / RANKINE
}

fn kl76_pc(tb: f64, sg: f64) -> f64 {
    let t = tb * RANKINE;
    let ln_p = 8.3634 - 0.0566 / sg - (0.24244 + 2.2898 / sg + 0.11857 / (sg * sg)) * 1e-3 * t
        + (1.4685 + 3.648 / sg + 0.47227 / (sg * sg)) * 1e-7 * t * t
        - (0.42019 + 1.6977 / (sg * sg)) * 1e-10 * t * t * t;
    math::exp(ln_p) * PSI
}

fn kl76_mw(tb: f64, sg: f64) -> f64 {
    let t = tb * RANKINE;
    -12_272.6
        + 9_486.4 * sg
        + (4.6523 - 3.3287 * sg) * t
        + (1.0 - 0.77084 * sg - 0.02058 * sg * sg) * (1.3437 - 720.79 / t) * 1e7 / t
        + (1.0 - 0.80882 * sg + 0.02226 * sg * sg) * (1.8828 - 181.98 / t) * 1e12 / (t * t * t)
}

/// Watson characterisation factor Kw = Tb[degR]^(1/3) / SG.
fn watson_k(tb: f64, sg: f64) -> f64 {
    math::cbrt(tb * RANKINE) / sg
}

/// Normal boiling point, K, above which the default omega ([`OmegaMethod::LeeKesler`]) is held (D165). Below it
/// omega rises with Tb at every constant Watson K from 9.5 to 13; above it the form turns down (first at 1160 K, for
/// Kw 13), because its denominator goes to zero as Tb/Tc goes to 1. Nothing is measured there.
pub const OMEGA_TB_MAX: f64 = 1150.0;

/// Normal boiling point, K, above which Twu's Tc and Pc are continued (D165). His n-alkane reference ends at 1112.2 K,
/// where its Tc meets Tb, and bends towards that end from about 1063 K.
pub const TWU_TB_MAX: f64 = 1060.0;

/// Lee and Kesler 1975 omega from the vapour-pressure equation at Tb ([R05] Eq. 2.105).
fn lk75_omega(tb: f64, tc: f64, pc: f64) -> f64 {
    let tbr = tb / tc;
    let t6 = {
        let t2 = tbr * tbr;
        t2 * t2 * t2
    };
    let num = -math::ln(pc / ATM) - 5.927_14 + 6.096_48 / tbr + 1.288_62 * math::ln(tbr) - 0.169_347 * t6;
    let den = 15.2518 - 15.6875 / tbr - 13.4721 * math::ln(tbr) + 0.435_77 * t6;
    num / den
}

/// The Lee-Kesler omega held above [`OMEGA_TB_MAX`]: the value at that Tb and the same Watson K, with Tc and Pc of
/// `method` there. `None` if the method has no Tc above that Tb.
fn held_omega(method: PseudoMethod, kw: f64) -> Option<f64> {
    let tb = OMEGA_TB_MAX;
    let (tc, pc, _, _) = critical(method, tb, math::cbrt(tb * RANKINE) / kw)?;
    (tc > tb).then(|| lk75_omega(tb, tc, pc))
}

/// Lee-Kesler omega: vapour-pressure form for Tbr <= 0.8 (Lee and Kesler 1975), Watson-K form above (Kesler and
/// Lee 1976). Returns the value and the method id.
fn lk_omega(tb: f64, tc: f64, pc: f64, kw: f64) -> (f64, &'static str) {
    let tbr = tb / tc;
    if tbr <= 0.8 {
        (lk75_omega(tb, tc, pc), LK75)
    } else {
        let w = -7.904 + 0.1352 * kw - 0.007_465 * kw * kw + 8.359 * tbr + (1.408 - 0.010_63 * kw) / tbr;
        (w, KL76)
    }
}

/// Edmister: omega = (3/7) log10(Pc / 1 atm) / (Tc / Tb - 1) - 1.
fn edmister_omega(tb: f64, tc: f64, pc: f64) -> f64 {
    3.0 / 7.0 * math::log10(pc / ATM) / (tc / tb - 1.0) - 1.0
}

// ---- Kesler-Lee ideal-gas heat capacity -------------------------------------------------------------------

/// Ideal-gas Cp of a petroleum fraction (Kesler and Lee 1976; original not seen; taken from Chang, Pashikanti and
/// Liu, Refinery Engineering, Wiley-VCH, 2012, section 1.8.5, p. 39, Eqs. 1.27 to 1.34, and Riazi, ASTM MNL50,
/// 2005, p. 243, Eq. 6.72, coefficient for coefficient the same; owner's reading, D56):
/// `Cp = M [A0 + A1 T + A2 T^2 - C (B0 + B1 T + B2 T^2)]`, Cp in J/(mol K), M in g/mol, T in K,
/// `A0 = -1.41779 + 0.11828 Kw`, `A1 = -(6.99724 - 8.69326 Kw + 0.27715 Kw^2) 1e-4`, `A2 = -2.2582e-6`,
/// `B0 = 1.09223 - 2.48245 w`, `B1 = -(3.434 - 7.14 w) 1e-3`, `B2 = -(7.2661 - 9.2561 w) 1e-7`,
/// `C = [(12.8 - Kw)(10 - Kw) / (10 w)]^2`. The C term is kept for every Kw: the Tsonopoulos et al. rule C = 0
/// for Kw < 10 or Kw > 12.8 is not applied (Riazi found the original form closer to DIPPR there; D56). Valid
/// 255 to 922 K (0 to 1200 F): the range of the returned form, so the ideal-gas code notes any use outside it.
/// Returned as `cp / R`, a quadratic in T. `None` for w = 0 (C undefined).
pub fn kesler_lee_cp(mw: f64, kw: f64, omega: f64) -> Option<CpIdealGas> {
    if omega == 0.0 || !(mw.is_finite() && kw.is_finite() && omega.is_finite()) {
        return None;
    }
    let a0 = -1.41779 + 0.11828 * kw;
    let a1 = -(6.99724 - 8.69326 * kw + 0.27715 * kw * kw) * 1e-4;
    let a2 = -2.2582e-6;
    let b0 = 1.09223 - 2.48245 * omega;
    let b1 = -(3.434 - 7.14 * omega) * 1e-3;
    let b2 = -(7.2661 - 9.2561 * omega) * 1e-7;
    let r = (12.8 - kw) * (10.0 - kw) / (10.0 * omega);
    let c = r * r;
    let k = mw / R;
    Some(CpIdealGas::Polynomial {
        a: [k * (a0 - c * b0), k * (a1 - c * b1), k * (a2 - c * b2), 0.0, 0.0],
        t_min: KL_CP_T_MIN,
        t_max: KL_CP_T_MAX,
    })
}

/// 0 F and 1200 F in K: the range of the Kesler-Lee Cp.
pub const KL_CP_T_MIN: f64 = 255.372_222_222_222_2;
pub const KL_CP_T_MAX: f64 = 922.038_888_888_888_9;
const KL76_CP: &str = "kesler-lee-1976-cp";
/// Parachor of a pseudo-component, Pedersen et al. (2024) Eq. 10.85 (p. 305): [P] = 59.3 + 2.34 M, M in g/mol,
/// (mN/m)^(1/4) cm3/mol (D145 Q2d).
const PCS24_PARACHOR: &str = "pedersen-2024";
const PCS24_PARACHOR_A: f64 = 59.3;
const PCS24_PARACHOR_B: f64 = 2.34;

// ---- Twu -------------------------------------------------------------------------------------------------------

/// The n-alkane reference of Twu (1984) at the same boiling point: Tc0 [K], Pc0 [Pa], Vc0 [m3/kmol], SG0, MW0.
struct TwuRef {
    tc: f64,
    pc: f64,
    vc: f64,
    sg: f64,
    mw: f64,
}

fn twu_reference(tb: f64) -> Option<TwuRef> {
    let t = tb * RANKINE;
    let t2 = t * t;
    let t13 = {
        let t4 = t2 * t2;
        let t8 = t4 * t4;
        t8 * t4 * t
    };
    let tc0 = t / (0.533_272 + 0.191_017e-3 * t + 0.779_681e-7 * t2 - 0.284_376e-10 * t2 * t + 0.959_468e28 / t13);
    let a = 1.0 - t / tc0;
    let a2 = a * a;
    let a3 = a2 * a;
    let a4 = a2 * a2;
    let a12 = a4 * a4 * a4;
    let a14 = a12 * a2;
    let sqrt_pc = 3.833_54 + 1.196_29 * a.sqrt() + 34.8888 * a + 36.1952 * a2 + 104.193 * a4;
    let pc0 = sqrt_pc * sqrt_pc;
    let sg0 = 0.843_593 - 0.128_624 * a - 3.361_59 * a3 - 13_749.5 * a12;
    let base = 1.0 - (0.419_869 - 0.505_839 * a - 1.564_36 * a3 - 9_481.70 * a14);
    let vc0 = {
        let b2 = base * base;
        let b4 = b2 * b2;
        1.0 / (b4 * b4)
    };
    // Tb[degR] = exp(5.71419 + 2.71579 th - 0.286590 th^2 - 39.8544/th - 0.122488/th^2) - 24.7522 th + 35.3155 th^2,
    // th = ln MW0: solved for th.
    let tb_of = |th: f64| {
        math::exp(5.714_19 + 2.715_79 * th - 0.286_590 * th * th - 39.8544 / th - 0.122_488 / (th * th)) - 24.7522 * th
            + 35.3155 * th * th
            - t
    };
    // M0 to 3000 (Tb 1182 K); a second bracket above it, so that a root in the first keeps its bits.
    let solve = |m: (f64, f64)| {
        brent(
            |x| Ok::<_, ()>(tb_of(x)),
            math::ln(m.0),
            math::ln(m.1),
            RootTol::x(1e-14, 0.0),
            200,
        )
        .ok()
    };
    let th = solve((16.0, 3000.0)).or_else(|| solve((3000.0, 100_000.0)))?.x;
    Some(TwuRef {
        tc: tc0 / RANKINE,
        pc: pc0 * PSI,
        vc: vc0 * FT3_PER_LBMOL,
        sg: sg0,
        mw: math::exp(th),
    })
}

fn ratio(f: f64) -> f64 {
    let r = (1.0 + 2.0 * f) / (1.0 - 2.0 * f);
    r * r
}

/// Twu (1984): (Tc [K], Pc [Pa], Vc [m3/kmol], MW).
fn twu(tb: f64, sg: f64) -> Option<(f64, f64, f64, f64)> {
    let r = twu_reference(tb)?;
    let t = tb * RANKINE;
    let st = t.sqrt();
    let d_t = math::exp(5.0 * (r.sg - sg)) - 1.0;
    let f_t = d_t * (-0.362_456 / st + (0.039_828_5 - 0.948_125 / st) * d_t);
    let tc = r.tc * ratio(f_t);
    let d_v = math::exp(4.0 * (r.sg * r.sg - sg * sg)) - 1.0;
    let f_v = d_v * (0.466_590 / st + (-0.182_421 + 3.017_21 / st) * d_v);
    let vc = r.vc * ratio(f_v);
    let d_p = math::exp(0.5 * (r.sg - sg)) - 1.0;
    let f_p = d_p * ((2.532_62 - 46.1955 / st - 0.001_278_85 * t) + (-11.4277 + 252.140 / st + 0.002_305_35 * t) * d_p);
    let pc = r.pc * (tc / r.tc) * (r.vc / vc) * ratio(f_p);
    let d_m = math::exp(5.0 * (r.sg - sg)) - 1.0;
    let x = (0.012_342_0 - 0.328_086 / st).abs();
    let f_m = d_m * (x + (-0.017_569_1 + 0.193_168 / st) * d_m);
    let mw = math::exp(math::ln(r.mw) * ratio(f_m));
    Some((tc, pc, vc, mw))
}

// ---- Characterisation ------------------------------------------------------------------------------------------

/// Tc (K), Pc (Pa), Vc (m3/kmol, where the method has one) and M (kg/kmol) of `method` at Tb and SG. `None` outside
/// Twu's n-alkane reference.
fn critical(method: PseudoMethod, tb: f64, sg: f64) -> Option<(f64, f64, Option<f64>, f64)> {
    Some(match method {
        PseudoMethod::RiaziDaubert => (rd87_tc(tb, sg), rd87_pc(tb, sg), None, rd87_mw(tb, sg)),
        PseudoMethod::LeeKesler => (kl76_tc(tb, sg), kl76_pc(tb, sg), None, kl76_mw(tb, sg)),
        PseudoMethod::Twu if tb > TWU_TB_MAX => {
            // Tc and Pc follow Kesler-Lee in Tb and SG, times the ratio of the two methods at the join on the cut's own
            // Watson K line: continuous, and no new constant. Vc and M stay Twu's, which run on smoothly.
            let (t0, s0) = (TWU_TB_MAX, math::cbrt(TWU_TB_MAX * RANKINE) / watson_k(tb, sg));
            let (tc, pc, _, _) = twu(t0, s0)?;
            let (_, _, vc, mw) = twu(tb, sg)?;
            (
                tc * (kl76_tc(tb, sg) / kl76_tc(t0, s0)),
                pc * (kl76_pc(tb, sg) / kl76_pc(t0, s0)),
                Some(vc),
                mw,
            )
        }
        PseudoMethod::Twu => {
            let (tc, pc, vc, mw) = twu(tb, sg)?;
            (tc, pc, Some(vc), mw)
        }
    })
}

fn mw_of(method: PseudoMethod, tb: f64, sg: f64) -> Option<f64> {
    match method {
        PseudoMethod::RiaziDaubert => Some(rd87_mw(tb, sg)),
        PseudoMethod::LeeKesler => Some(kl76_mw(tb, sg)),
        PseudoMethod::Twu => critical(method, tb, sg).map(|v| v.3),
    }
}

fn sg_from_watson(tb: f64) -> f64 {
    math::cbrt(tb * RANKINE) / WATSON_K_DEFAULT
}

/// The characterised hypothetical: its properties and the compound built from them.
#[derive(Debug, Clone, PartialEq)]
pub struct Characterised {
    pub properties: HypotheticalProperties,
    pub compound: Compound,
    pub estimated: Vec<Estimated>,
}

/// Build a hypothetical compound from NBP / SG / MW. Every estimated value carries its method id as `source`
/// and is listed in `estimated`; given values carry source `user`. `index` sets the compound id (hypotheticals
/// are numbered from `u32::MAX` downwards, so they never collide with the database).
pub fn characterise(
    spec: &HypotheticalSpec,
    how: Characterisation,
    index: u32,
) -> Result<Characterised, HypotheticalError> {
    let name = spec.name.trim().to_owned();
    let bad = |what: &'static str, value: f64| HypotheticalError::Invalid {
        name: name.clone(),
        what,
        value,
    };
    if name.is_empty() {
        return Err(bad("name (empty)", 0.0));
    }
    let checks: [(&'static str, Option<f64>); 6] = [
        ("normal boiling point, K", spec.nbp),
        ("molar mass, kg/kmol", spec.molar_mass),
        ("specific gravity", spec.sg),
        ("critical temperature, K", spec.tc),
        ("critical pressure, Pa", spec.pc),
        ("acentric factor", spec.omega),
    ];
    for (what, v) in checks {
        if let Some(x) = v
            && !(x.is_finite() && (x > 0.0 || what == "acentric factor"))
        {
            return Err(bad(what, x));
        }
    }
    let mut est: Vec<Estimated> = Vec::new();
    let crit_id = match how.critical {
        PseudoMethod::RiaziDaubert => RD87,
        PseudoMethod::LeeKesler => KL76,
        PseudoMethod::Twu => TWU84,
    };
    let mw_id = match how.critical {
        PseudoMethod::RiaziDaubert => RD_MW_API,
        _ => crit_id,
    };

    // Tb and SG.
    let (tb, sg) = match (spec.nbp, spec.sg, spec.molar_mass) {
        (Some(tb), Some(sg), _) => (tb, sg),
        (Some(tb), None, _) => {
            est.push(Estimated {
                property: "specific gravity",
                method: WATSON,
            });
            (tb, sg_from_watson(tb))
        }
        (None, sg, Some(mw)) => {
            let sg_of = |tb: f64| sg.unwrap_or_else(|| sg_from_watson(tb));
            let f = |tb: f64| mw_of(how.critical, tb, sg_of(tb)).map(|m| m - mw).ok_or(());
            let none = || HypotheticalError::NoBoilingPoint {
                name: name.clone(),
                molar_mass: mw,
            };
            // The MW correlations are fits, not monotonic outside their range (Kesler-Lee's 1e12/Tb^3 term grows
            // at low Tb): take the first rise through MW on a 10 K grid from 200 K, then refine.
            let mut lo = 200.0;
            let mut bracket = None;
            while lo < TB_MAX {
                let hi = lo + 10.0;
                if let (Ok(a), Ok(b)) = (f(lo), f(hi))
                    && a < 0.0
                    && b >= 0.0
                {
                    bracket = Some((lo, hi));
                    break;
                }
                lo = hi;
            }
            let (a, b) = bracket.ok_or_else(none)?;
            let tb = brent(f, a, b, RootTol::x(1e-13, 0.0), 200).map_err(|_| none())?.x;
            est.push(Estimated {
                property: "normal boiling point",
                method: mw_id,
            });
            if sg.is_none() {
                est.push(Estimated {
                    property: "specific gravity",
                    method: WATSON,
                });
            }
            (tb, sg_of(tb))
        }
        (None, _, None) => return Err(HypotheticalError::NeedNbpOrMolarMass { name }),
    };

    let (tc_e, pc_e, vc_e, mw_e) = critical(how.critical, tb, sg).ok_or_else(|| HypotheticalError::Unphysical {
        name: name.clone(),
        what: "Twu 1984 critical constants at the boiling point",
        value: tb,
    })?;
    let pick =
        |given: Option<f64>, value: f64, property: &'static str, method: &'static str, est: &mut Vec<Estimated>| {
            given.unwrap_or_else(|| {
                est.push(Estimated { property, method });
                value
            })
        };
    // Twu's values above the join carry their own source id.
    let named = |id: &'static str| {
        if id == TWU84 && tb > TWU_TB_MAX {
            TWU84_CONTINUED
        } else {
            id
        }
    };
    let crit_id = named(crit_id);
    let mw = pick(spec.molar_mass, mw_e, "molar mass", mw_id, &mut est);
    let tc = pick(spec.tc, tc_e, "critical temperature", crit_id, &mut est);
    let pc = pick(spec.pc, pc_e, "critical pressure", crit_id, &mut est);
    let (vc, vc_id) = match vc_e {
        Some(v) => (v, TWU84),
        None => (rd80_vc(tb, sg), RD80),
    };
    est.push(Estimated {
        property: "critical volume",
        method: vc_id,
    });
    let kw = watson_k(tb, sg);
    let omega = match spec.omega {
        Some(w) => w,
        None => {
            let (w, id) = match how.omega {
                OmegaMethod::LeeKesler if tb > OMEGA_TB_MAX => {
                    (held_omega(how.critical, kw).unwrap_or(f64::NAN), LK75_HELD)
                }
                OmegaMethod::LeeKesler => (lk75_omega(tb, tc, pc), LK75),
                OmegaMethod::LeeKeslerWatson => lk_omega(tb, tc, pc, kw),
                OmegaMethod::Edmister => (edmister_omega(tb, tc, pc), ED58),
            };
            est.push(Estimated {
                property: "acentric factor",
                method: id,
            });
            w
        }
    };
    for (what, v) in [
        ("critical temperature", tc),
        ("critical pressure", pc),
        ("molar mass", mw),
        ("critical volume", vc),
    ] {
        if !(v.is_finite() && v > 0.0) {
            return Err(HypotheticalError::Unphysical { name, what, value: v });
        }
    }
    if !(tc > tb) {
        return Err(HypotheticalError::Unphysical {
            name,
            what: TC_NOT_ABOVE_TB,
            value: tc,
        });
    }
    if !omega.is_finite() {
        return Err(HypotheticalError::Unphysical {
            name,
            what: "acentric factor",
            value: omega,
        });
    }

    let src = |property: &str, given: bool| -> &'static str {
        if given {
            USER
        } else {
            est.iter().find(|e| e.property == property).map_or(USER, |e| e.method)
        }
    };
    // A value the user gave is one source; a value from a correlation is estimated (DECISIONS D37).
    let s = |value: f64, source: &'static str| Sourced {
        value,
        source,
        note: "",
        grade: if source == USER {
            Grade::SingleSource
        } else {
            Grade::Estimated
        },
    };
    let compound = Compound {
        id: CompoundId(u32::MAX - index),
        name: Cow::Owned(name.clone()),
        aliases: &[],
        cas: "",
        formula: "",
        family: Family::Other,
        origin: Origin::Hypothetical,
        molar_mass: s(mw * 1e-3, src("molar mass", spec.molar_mass.is_some())),
        tc: s(tc, src("critical temperature", spec.tc.is_some())),
        pc: s(pc, src("critical pressure", spec.pc.is_some())),
        omega: s(omega, src("acentric factor", spec.omega.is_some())),
        vc: Some(s(vc * 1e-3, vc_id)),
        tb: Some(s(tb, src("normal boiling point", spec.nbp.is_some()))),
        tm: None,
        dipole: None,
        hf_ig_298: None,
        hf_ig_298_hysys: None,
        gf_ig_298: None,
        s_ig_298: None,
        s_ig_datum_hysys: None,
        // SG 60 F / 60 F times SG_DIVISOR (D152 Q-B12); read back as SG for the Watson K of a phase (D162).
        std_liquid_density: Some(Sourced {
            value: sg * crate::fluid::SG_DIVISOR,
            source: if spec.sg.is_some() { USER } else { "watson-k-default" },
            note: "specific gravity 60 F / 60 F times 1000",
            grade: if spec.sg.is_some() {
                Grade::SingleSource
            } else {
                Grade::Estimated
            },
        }),
        costald_vstar: None,
        costald_omega: None,
        z_ra: None,
        chung_kappa: None,
        // Pedersen et al. (2024) Eq. 10.85 (p. 305), the parachor of a C7+ component, M in g/mol (D145 Q2d). Not
        // added to `estimated`, which lists the `estimateHypotheticals` properties only.
        parachor: Some(Sourced {
            value: PCS24_PARACHOR_A + PCS24_PARACHOR_B * mw,
            source: PCS24_PARACHOR,
            note: "Pedersen et al. (2024) Eq. 10.85: 59.3 + 2.34 M (M in g/mol)",
            grade: Grade::Estimated,
        }),
        cp_ig: kesler_lee_cp(mw, kw, omega).map(|cp| Sourced {
            value: cp,
            source: KL76_CP,
            note: "Kesler and Lee (1976), via Chang et al. (2012) Eqs. 1.27-1.34 and Riazi (2005) Eq. 6.72; 255 to 922 K",
            grade: Grade::Estimated,
        }),
        cp_ig_strict: false,
        vapour_pressure: None,
        carbon_number: None,
        cpa: Some(Sourced {
            value: CpaConstants {
                scheme: CpaScheme::Inert,
                fitted: None,
            },
            source: "d185-cpa",
            note: "a pseudo-component has no bonding site: SRK with its Tc, Pc and omega (D181)",
            grade: Grade::Estimated,
        }),
    };
    if compound.cp_ig.is_some() {
        est.push(Estimated {
            property: "ideal-gas heat capacity",
            method: KL76_CP,
        });
    }
    let properties = HypotheticalProperties {
        name,
        normal_boiling_point: tb,
        molecular_weight: mw,
        specific_gravity: sg,
        critical_temperature: tc,
        critical_pressure: pc,
        acentric_factor: omega,
        critical_volume: vc,
        watson_k: kw,
        estimated: est.iter().map(|e| format!("{} ({})", e.property, e.method)).collect(),
    };
    Ok(Characterised {
        properties,
        compound,
        estimated: est,
    })
}

/// `estimateHypotheticals`: one result per spec, in order.
pub fn estimate_hypotheticals(
    specs: &[HypotheticalSpec],
    how: Characterisation,
) -> Vec<Result<HypotheticalProperties, HypotheticalError>> {
    specs
        .iter()
        .zip(0u32..)
        .map(|(s, i)| characterise(s, how, i).map(|c| c.properties))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The engine's repeat of the owner's check (D56): n-heptane, Tb 371.6 K, SG 0.6882 (Kw 12.71), w 0.35,
    /// M 100.2: Cp at 298 K is 1.636 J/(g K) by the equation; the printed reference is 1.658 J/(g K) (Riazi 2005,
    /// p. 319, from Reid et al.), -1.3 %, inside the 1 to 2 % Kesler and Lee give.
    #[test]
    fn kesler_lee_cp_of_n_heptane() {
        let kw = watson_k(371.6, 0.6882);
        assert!((kw - 12.71).abs() < 0.01, "{kw}");
        let cp = kesler_lee_cp(100.2, kw, 0.35).unwrap().cp(298.0) / 100.2;
        assert!((cp - 1.636).abs() < 0.001, "{cp}");
        assert!((cp / 1.658 - 1.0).abs() < 0.02, "{cp}");
        assert!(kesler_lee_cp(100.2, kw, 0.0).is_none());
    }

    /// Riazi and Daubert (1987) Tables IV and V print Tc1 and Pc1 for Tb and Tc in degR and Pc in psia:
    /// Tc = 10.6443 exp(-5.1747e-4 Tb - 0.54444 S + 3.5995e-4 Tb S) Tb^0.81067 S^0.53691,
    /// Pc = 6.162e6 exp(-4.725e-3 Tb - 4.8014 S + 3.1939e-3 Tb S) Tb^-0.4844 S^4.0846.
    /// The code's constants (K, bar; Riazi 2005 Eqs. 2.65, 2.66) are these converted (task M2-7, D53).
    #[test]
    fn rd87_constants_are_the_papers_converted() {
        for (tb, sg) in [(341.87, 0.664), (447.27, 0.734_586), (560.0, 0.7772), (353.22, 0.8829)] {
            let t = tb * RANKINE;
            let tc = 10.6443
                * math::exp(-5.1747e-4 * t - 0.54444 * sg + 3.5995e-4 * t * sg)
                * math::pow(t, 0.81067)
                * math::pow(sg, 0.53691)
                / RANKINE;
            let pc = 6.162e6
                * math::exp(-4.725e-3 * t - 4.8014 * sg + 3.1939e-3 * t * sg)
                * math::pow(t, -0.4844)
                * math::pow(sg, 4.0846)
                * PSI;
            assert!((rd87_tc(tb, sg) / tc - 1.0).abs() < 1e-4, "Tc at {tb} K");
            assert!((rd87_pc(tb, sg) / pc - 1.0).abs() < 2e-4, "Pc at {tb} K");
        }
    }

    /// The MW constants in the code are the API form as reprinted in Riazi (2005), Eq. 2.51, p. 55, not those of
    /// Table VII, row M1, of the 1987 paper: M = 581.96 exp(5.43076e-4 Tb - 9.53384 S + 1.11056e-3 Tb S)
    /// Tb^0.97476 S^6.51274, Tb in degR. Recorded difference (D53): n-decane 144.35 against the paper's 144.06;
    /// n-hexane 85.29 against 82.87. Pinned so a change of either set is noticed; the owner decides which stays.
    #[test]
    fn rd87_mw_is_the_api_form_not_the_1987_paper() {
        let paper = |tb: f64, sg: f64| {
            let t = tb * RANKINE;
            581.96
                * math::exp(5.43076e-4 * t - 9.53384 * sg + 1.11056e-3 * t * sg)
                * math::pow(t, 0.97476)
                * math::pow(sg, 6.51274)
        };
        let (c10, c6) = ((447.27, 0.734_586), (341.87, 0.664));
        assert!((rd87_mw(c10.0, c10.1) - 144.35).abs() < 0.01 && (paper(c10.0, c10.1) - 144.06).abs() < 0.01);
        assert!((rd87_mw(c6.0, c6.1) - 85.29).abs() < 0.01 && (paper(c6.0, c6.1) - 82.87).abs() < 0.01);
    }
}
