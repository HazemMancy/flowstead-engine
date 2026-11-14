//! Liquid density methods and volume translation (task M2-4).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! THERMO-DESIGN 4.3 (volume translation) and 4.4 (liquid density method). Every constant below was checked
//! against the paper in the owner's folder on 2026-11-14 (DECISIONS D49), with the table or equation number:
//!
//! - [HT79] Hankinson, R.W., Thomson, G.H., AIChE J. 25 (1979) 653-663: saturated volume Eqs. 16 to 18, Table 2
//!   (a to h); mixing rules "Aa", Eqs. 19 to 21 and 24; water V* and omega_SRK (text, p. 658); generalized
//!   characteristic volume Eq. 26 with Table 8 (rows "All hydrocarbons" and "Condensable gases"); SDR Rackett
//!   Eq. 5, exponent 2/7 confirmed by Table 1.
//! - [T82] Thomson, G.H., Brobst, K.R., Hankinson, R.W., AIChE J. 28 (1982) 671-676: Tait form Eq. 5, B Eq. 6, e
//!   Eq. 7, C Eq. 8, Table 1; mixture Pc Eqs. 17, 18; generalized Riedel vapour pressure Eqs. 19 to 23. The text
//!   layer of the copy read lists Table 1's values in an order that does not show which of a, b, d, f each is;
//!   the assignment used is the only one of the 24 that reproduces reference compressed-liquid data (D49).
//! - [P82] Peneloux, A., Rauzy, E., Freze, R., Fluid Phase Equilib. 8 (1982) 7-23: translation v = v_EOS - sum
//!   x_i c_i (Eq. 3 and p. 9); SRK c, Eq. 8; Yamada-Gunn Z_RA = 0.29056 - 0.08775 w, from the RKSc3 form (p. 11).
//!   [YG73] Yamada, T., Gunn, R.D., J. Chem. Eng. Data 18 (1973) 234-236: original not seen; taken from [P82].

use crate::ThermoError;
use fs_components::{Compound, Family};
use fs_numerics::{consts::R, math};

/// [HT79] Table 2.
const HT_A: f64 = -1.528_16;
const HT_B: f64 = 1.439_07;
const HT_C: f64 = -0.814_46;
const HT_D: f64 = 0.190_454;
const HT_E: f64 = -0.296_123;
const HT_F: f64 = 0.386_914;
const HT_G: f64 = -0.042_725_8;
const HT_H: f64 = -0.048_064_5;

/// [T82] Table 1.
const T_A: f64 = -9.070_217;
const T_B: f64 = 62.453_26;
const T_D: f64 = -135.110_2;
const T_F: f64 = 4.795_94;
const T_G: f64 = 0.250_047;
const T_H: f64 = 1.141_88;
const T_J: f64 = 0.086_148_8;
const T_K: f64 = 0.034_448_3;

/// Reduced temperature of the mixture below which COSTALD is used alone, and at and above which the EOS is
/// used alone (D9). In between the two volumes are blended linearly in `Tr_m`.
pub const COSTALD_BLEND_START: f64 = 0.90;
pub const COSTALD_TR_MAX: f64 = 0.95;
/// Lower end of the range of [HT79] Eq. 17.
pub const COSTALD_TR_MIN: f64 = 0.25;

/// The constants one component brings to COSTALD.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CostaldConstants {
    /// K, Pa.
    pub tc: f64,
    pub pc: f64,
    /// Characteristic volume V*, m3/mol.
    pub vstar: f64,
    /// SRK acentric factor.
    pub omega_srk: f64,
    /// True when V* or omega_SRK is an estimate (see [`costald_estimate`]).
    pub estimated: bool,
}

/// [HT79] Eq. 26 rows of Table 8: V* = (R Tc / Pc) (a + b w + c w^2).
const HT_GEN_HYDROCARBON: [f64; 3] = [0.285_168_6, -0.063_791_10, 0.013_791_73];
const HT_GEN_CONDENSABLE: [f64; 3] = [0.282_844_7, -0.118_398_7, 0.105_057_0];
/// [HT79] p. 658: water's V* (43.5669 cm3/mol) and omega_SRK, fitted by the authors.
const HT_WATER_VSTAR: f64 = 43.5669e-6;
const HT_WATER_OMEGA_SRK: f64 = -0.654_45;

/// COSTALD constants of a database compound. The database has no V* or omega_SRK yet (Table 6 of [HT79] is to
/// be entered with its source, D49), so V* comes from [HT79] Eq. 26 and omega_SRK is the database omega; both are
/// marked estimated. Water uses [HT79]'s own values. `None` for families [HT79] gives no generalization for.
pub fn costald_estimate(c: &Compound) -> Option<CostaldConstants> {
    let (tc, pc, w) = (c.tc.value, c.pc.value, c.omega.value);
    if c.family == Family::Water {
        return Some(CostaldConstants {
            tc,
            pc,
            vstar: HT_WATER_VSTAR,
            omega_srk: HT_WATER_OMEGA_SRK,
            estimated: false,
        });
    }
    let k = match c.family {
        Family::Paraffin | Family::Naphthene | Family::Aromatic | Family::Olefin => HT_GEN_HYDROCARBON,
        Family::AcidGas | Family::Inert => HT_GEN_CONDENSABLE,
        _ => return None,
    };
    Some(CostaldConstants {
        tc,
        pc,
        vstar: R * tc / pc * (k[0] + k[1] * w + k[2] * w * w),
        omega_srk: w,
        estimated: true,
    })
}

/// Mixture parameters of COSTALD ([HT79] rules Aa; [T82] Eqs. 17, 18).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CostaldMixture {
    pub tcm: f64,
    pub vstar_m: f64,
    pub omega_m: f64,
    pub pcm: f64,
}

/// [HT79] Eqs. 19 to 21, 24 and [T82] Eqs. 17, 18.
pub fn costald_mixture(c: &[CostaldConstants], x: &[f64]) -> CostaldMixture {
    let (mut s1, mut s23, mut s13, mut w) = (0.0, 0.0, 0.0, 0.0);
    for (ci, xi) in c.iter().zip(x) {
        s1 += xi * ci.vstar;
        s23 += xi * math::cbrt(ci.vstar * ci.vstar);
        s13 += xi * math::cbrt(ci.vstar);
        w += xi * ci.omega_srk;
    }
    let vstar_m = 0.25 * (s1 + 3.0 * s23 * s13);
    let mut tv = 0.0;
    for (ci, xi) in c.iter().zip(x) {
        for (cj, xj) in c.iter().zip(x) {
            tv += xi * xj * (ci.vstar * ci.tc * cj.vstar * cj.tc).sqrt();
        }
    }
    let tcm = tv / vstar_m;
    let zcm = 0.291 - 0.080 * w;
    CostaldMixture {
        tcm,
        vstar_m,
        omega_m: w,
        pcm: zcm * R * tcm / vstar_m,
    }
}

/// Saturated liquid volume of [HT79] Eqs. 16 to 18 at reduced temperature `tr`, m3/mol.
pub fn costald_saturated(tr: f64, vstar: f64, omega_srk: f64) -> f64 {
    let t = 1.0 - tr;
    let t13 = math::cbrt(t);
    let v0 = 1.0 + HT_A * t13 + HT_B * t13 * t13 + HT_C * t + HT_D * t * t13;
    let vd = (HT_E + tr * (HT_F + tr * (HT_G + tr * HT_H))) / (tr - 1.00001);
    vstar * v0 * (1.0 - omega_srk * vd)
}

/// Generalized Riedel reduced vapour pressure of [T82] Eqs. 19 to 23 (log base 10 in the paper).
pub fn riedel_reduced_vp(tr: f64, omega_srk: f64) -> f64 {
    let lt = math::log10(tr);
    let tr3 = tr * tr * tr;
    let alpha = 35.0 - 36.0 / tr - 96.736 * lt + tr3 * tr3;
    let beta = lt + 0.037_217_54 * alpha;
    let p0 = 5.803_181_7 * lt + 0.076_081_41 * alpha;
    let p1 = 4.866_01 * beta;
    math::pow(10.0, p0 + omega_srk * p1)
}

/// A COSTALD liquid volume and the quantities it came from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CostaldVolume {
    /// m3/mol.
    pub v: f64,
    /// Saturated volume, m3/mol, and the generalized saturation pressure, Pa, of the mixture.
    pub v_sat: f64,
    pub p_sat: f64,
    pub tr_m: f64,
}

/// Compressed-liquid volume of [T82] Eq. 5 with B, C of Eqs. 6 to 8, from the saturated volume of [HT79] and
/// the generalized saturation pressure of the mixture. Defined for `Tr_m` below 1; the caller applies the range
/// rules of D9.
pub fn costald_volume(t: f64, p: f64, c: &[CostaldConstants], x: &[f64]) -> Result<CostaldVolume, ThermoError> {
    let m = costald_mixture(c, x);
    let tr = t / m.tcm;
    if !(tr > 0.0 && tr < 1.0) {
        return Err(ThermoError::InvalidInput {
            what: "COSTALD reduced temperature of the mixture",
            value: tr,
        });
    }
    let v_sat = costald_saturated(tr, m.vstar_m, m.omega_m);
    let p_sat = m.pcm * riedel_reduced_vp(tr, m.omega_m);
    let tau = 1.0 - tr;
    let t13 = math::cbrt(tau);
    let e = math::exp(T_F + T_G * m.omega_m + T_H * m.omega_m * m.omega_m);
    let b = m.pcm * (-1.0 + T_A * t13 + T_B * t13 * t13 + T_D * tau + e * tau * t13);
    let cc = T_J + T_K * m.omega_m;
    if !(b + p > 0.0 && b + p_sat > 0.0) {
        return Err(ThermoError::InvalidInput {
            what: "COSTALD Tait B + P",
            value: b + p.min(p_sat),
        });
    }
    Ok(CostaldVolume {
        v: v_sat * (1.0 - cc * math::ln((b + p) / (b + p_sat))),
        v_sat,
        p_sat,
        tr_m: tr,
    })
}

/// Saturated liquid volume of a pure component by the Rackett equation as modified by Spencer and Danner
/// ([HT79] Eq. 5), m3/mol. No mixing rules are implemented: [HT79] reports that those of Spencer and Danner
/// (1973) lose the accuracy of Z_RA, and that paper is not in the owner's folder.
pub fn rackett_pure(t: f64, tc: f64, pc: f64, z_ra: f64) -> f64 {
    let tr = (t / tc).min(1.0);
    R * tc / pc * math::pow(z_ra, 1.0 + math::pow(1.0 - tr, 2.0 / 7.0))
}

/// Yamada-Gunn estimate of the Rackett compressibility, Z_RA = 0.29056 - 0.08775 w ([P82] p. 11, citing [YG73]).
pub fn z_ra_yamada_gunn(omega: f64) -> f64 {
    0.290_56 - 0.087_75 * omega
}

/// Peneloux volume shift for SRK, m3/mol ([P82] Eq. 8).
pub fn peneloux_c_srk(tc: f64, pc: f64, z_ra: f64) -> f64 {
    0.407_68 * R * tc / pc * (0.294_41 - z_ra)
}

/// How the liquid volume is computed (THERMO-DESIGN 4.4).
#[derive(Debug, Clone, PartialEq)]
pub enum LiquidDensityMethod {
    /// The EOS volume (translated when a shift is on).
    Eos,
    /// COSTALD (default, D8), one entry per component; a component without constants makes the EOS volume be
    /// used, with a note.
    Costald(Vec<Option<CostaldConstants>>),
    /// Rackett for one component (no mixing rules, see [`rackett_pure`]): Tc (K), Pc (Pa), Z_RA.
    Rackett { tc: f64, pc: f64, z_ra: f64 },
}

/// Volume translation (THERMO-DESIGN 4.3). Off by default (D8).
#[derive(Debug, Clone, PartialEq)]
pub enum VolumeShift {
    None,
    /// `c_i` per component, m3/mol; v = v_EOS - sum x_i c_i.
    Peneloux(Vec<f64>),
}

impl VolumeShift {
    /// The SRK shift of [P82] Eq. 8 for each component, with Z_RA from Yamada-Gunn (the database has no Z_RA).
    /// For Peng-Robinson the constants of THERMO-DESIGN 4.3 (Pedersen et al.) are not yet checked against the
    /// book (D49), so no estimate is offered: give `c_i` explicitly.
    pub fn peneloux_srk_estimated(consts: &[(f64, f64, f64)]) -> Self {
        Self::Peneloux(
            consts
                .iter()
                .map(|&(tc, pc, w)| peneloux_c_srk(tc, pc, z_ra_yamada_gunn(w)))
                .collect(),
        )
    }

    /// `sum x_i c_i`, m3/mol.
    pub fn c(&self, x: &[f64]) -> f64 {
        match self {
            Self::None => 0.0,
            Self::Peneloux(c) => c.iter().zip(x).map(|(c, x)| c * x).sum(),
        }
    }

    /// `c_i` of component `i`, m3/mol.
    pub fn c_i(&self, i: usize) -> f64 {
        match self {
            Self::None => 0.0,
            Self::Peneloux(c) => c.get(i).copied().unwrap_or(0.0),
        }
    }
}

/// The liquid molar volume reported, from the (translated) EOS volume `v_eos`, with notes (D9).
pub fn liquid_volume(
    method: &LiquidDensityMethod,
    t: f64,
    p: f64,
    x: &[f64],
    v_eos: f64,
) -> Result<(f64, Vec<String>), ThermoError> {
    match method {
        LiquidDensityMethod::Eos => Ok((v_eos, Vec::new())),
        LiquidDensityMethod::Rackett { tc, pc, z_ra } => {
            if x.len() != 1 {
                return Err(ThermoError::InvalidInput {
                    what: "Rackett liquid density: number of components (one only, no mixing rules)",
                    value: x.len() as f64,
                });
            }
            Ok((rackett_pure(t, *tc, *pc, *z_ra), Vec::new()))
        }
        LiquidDensityMethod::Costald(c) => {
            let mut consts = Vec::with_capacity(c.len());
            for ci in c {
                match ci {
                    Some(k) => consts.push(*k),
                    None => {
                        return Ok((
                            v_eos,
                            vec![
                                "COSTALD: a component has no characteristic volume; liquid volume from the EOS".into(),
                            ],
                        ));
                    }
                }
            }
            let mut notes = Vec::new();
            if consts.iter().zip(x).any(|(k, &xi)| k.estimated && xi > 0.0) {
                notes.push("COSTALD: characteristic volume estimated (Hankinson-Thomson Eq. 26)".into());
            }
            let m = costald_mixture(&consts, x);
            let tr = t / m.tcm;
            if tr >= COSTALD_TR_MAX {
                notes.push(format!(
                    "COSTALD not used above Tr_m {COSTALD_TR_MAX}; liquid volume from the EOS"
                ));
                return Ok((v_eos, notes));
            }
            if tr < COSTALD_TR_MIN {
                notes.push(format!("COSTALD extrapolated below Tr_m {COSTALD_TR_MIN}"));
            }
            let cv = costald_volume(t, p, &consts, x)?;
            if tr > COSTALD_BLEND_START {
                let w = (tr - COSTALD_BLEND_START) / (COSTALD_TR_MAX - COSTALD_BLEND_START);
                notes.push("COSTALD blended with the EOS volume (0.90 < Tr_m < 0.95)".into());
                return Ok(((1.0 - w) * cv.v + w * v_eos, notes));
            }
            Ok((cv.v, notes))
        }
    }
}
