//! Liquid density methods and volume translation (task M2-4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! THERMO-DESIGN 4.3 (volume translation) and 4.4 (liquid density method). Every constant below was checked
//! against the paper in the owner's folder on 2026-11-14 (DECISIONS D49), with the table or equation number:
//!
//! - [HT79] Hankinson, R.W., Thomson, G.H., AIChE J. 25 (1979) 653-663: saturated volume Eqs. 16 to 18, Table 2
//!   (a to h); mixing rules "Aa", Eqs. 19 to 21 and 24; water V* and omega_SRK (text, p. 658); generalized
//!   characteristic volume Eq. 26 with Table 8 (rows "All hydrocarbons" and "Condensable gases"); SDR Rackett
//!   Eq. 5, exponent 2/7 confirmed by Table 1.
//! - [T82] Thomson, G.H., Brobst, K.R., Hankinson, R.W., AIChE J. 28 (1982) 671-676: Tait form Eq. 5, B Eq. 6, e
//!   Eq. 7, C Eq. 8, Table 1; mixture Pc Eqs. 17, 18; generalized Riedel vapour pressure Eqs. 19 to 23. Table 1's
//!   letters (a, b, d; f, g, h; j, k; no "c") and Eq. 5 are confirmed by the owner's transcription from the
//!   printed page (D51); the same assignment had been singled out numerically in D49.
//! - [P82] Peneloux, A., Rauzy, E., Freze, R., Fluid Phase Equilib. 8 (1982) 7-23: translation v = v_EOS - sum
//!   x_i c_i (Eq. 3 and p. 9); SRK c, Eq. 8; Yamada-Gunn Z_RA = 0.29056 - 0.08775 w, from the RKSc3 form (p. 11).
//!   [YG73] Yamada, T., Gunn, R.D., J. Chem. Eng. Data 18 (1973) 234-236: original not seen; taken from [P82]
//!   and from [PCS24] Eq. 4.47.
//! - [PCS24] Pedersen, K.S., Christensen, P.L., Shaikh, J.A., Phase Behavior of Petroleum Reservoir Fluids, 3rd
//!   ed., CRC Press, 2024, section 4.5 (p. 108 to 111): SRK shift Eq. 4.46 (= [P82] Eq. 8), Z_RA Eq. 4.47,
//!   Peng-Robinson shift Eq. 4.49. Owner's transcription of 2026-11-14 (D51); for nonhydrocarbons and
//!   hydrocarbons lighter than C7. Section 5.1.2 (p. 129 to 130; owner's screenshots, 2026-11-15, D69): C7+
//!   shift Eq. 5.6 (c = V_EOS - M / rho at 15 C, atmospheric pressure: Pedersen et al., Eq. 5.6, sign as required by Eq. 4.44 and the text on p. 130; the printed sign is inconsistent; owner's ruling, D69), the temperature-dependent form Eq. 5.9
//!   (Pedersen et al. 2004) with c1 from the density change of Eq. 5.7 and A of Eq. 5.8 (the book attributes Eq.
//!   5.7 to ASTM 1250-80; cited here only as the book's equation, D21).
//! - [JY88] Jhaveri, B.S., Youngren, G.K., SPE Reservoir Engineering 3 (1988) 1033-1040: Peng-Robinson shift
//!   s = c / b, Table 1 (methane to n-hexane), Eq. 18 with Table 2 (heavier than hexane). Owner's transcription.
//! - [SD73] Spencer, C.F., Danner, R.P., J. Chem. Eng. Data 18 (1973) 230-234: Rackett for mixtures, Eqs. 10,
//!   11 with the Chueh-Prausnitz critical temperature, Eqs. 13 to 16. Owner's transcription.
//! - V*, the COSTALD acentric factor and Z_RA of a compound: [HT79] Table 6, in `data/compounds` (D51).

use crate::ThermoError;
use crate::cubic::{CubicEos, EosFamily, QuantumGas, RootChoice, quantum_gas};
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
    /// SRK acentric factor (for water the value [HT79] fitted with V*).
    pub omega_srk: f64,
    /// Acentric factor for the vapour pressure in the pressure correction (D167): omega_SRK, but for water the database's,
    /// because its omega_SRK (-0.654) is a parameter fitted to volumes and gives about 2000 times its vapour pressure at 300 K.
    pub omega_ps: f64,
    /// True when V* or omega_SRK is an estimate ([HT79] Eq. 26), not a Table 6 value.
    pub estimated: bool,
    /// True for a polar compound: COSTALD was developed for nonpolar and slightly polar liquids ([T82]).
    pub polar: bool,
    /// Hydrogen and helium: the temperature-dependent critical constants [HT79] correlated them with (p. 658).
    pub quantum: Option<QuantumGas>,
    /// What the compound is to [`WaterAdded`] (D180).
    pub in_water: InWater,
}

/// Part of a compound in the volume of an aqueous glycol (D180).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InWater {
    Water,
    /// Ethylene, diethylene, triethylene and propylene glycol.
    Glycol,
    #[default]
    Other,
}

impl InWater {
    fn of(c: &Compound) -> Self {
        if c.family == Family::Water {
            Self::Water
        } else if WATER_ADDED.contains(&c.cas) {
            Self::Glycol
        } else {
            Self::Other
        }
    }
}

impl CostaldConstants {
    /// The constants at `t`: the critical temperature of hydrogen and helium is the effective one.
    pub fn at(mut self, t: f64) -> Self {
        if let Some(q) = self.quantum {
            self.tc = q.effective(t).0;
        }
        self
    }
}

/// [HT79] Table 6 (p. 660, page image): CAS, omega_SRK, V* (m3/mol) of the compounds the database has no COSTALD
/// constants for (D164, D169): hydrogen, helium (with [`QuantumGas`]), methanol, ethanol.
const TABLE_6_MORE: [(&str, f64, f64); 4] = [
    ("1333-74-0", -0.2324, 0.064_23e-3),
    ("7440-59-7", -0.4766, 0.054_57e-3),
    ("67-56-1", 0.5536, 0.1198e-3),
    ("64-17-5", 0.6378, 0.1752e-3),
];
/// Compounds [HT79] has nothing for: CAS and one density of the pure liquid at 298.15 K, kg/m3, from which V* is solved with
/// the compound's acentric factor (D169). At 1 atm: monoethanolamine, Han et al. 2012 (doi 10.1021/je2010038); methyl
/// diethanolamine, Muhammad et al. 2008 (10.1021/je800416y); propylene glycol, Li et al. 2007 (10.1021/je060496l); all three from NIST's
/// ThermoML archive. R134a: saturated liquid, reference equation of Tillner-Roth and Baehr 1994 by CoolProp 8.0.0. The glycols (D180): ethylene
/// glycol, Zorebski et al. 2009, doi 10.1016/j.jct.2008.09.018; diethylene glycol, Cwilinska et al. 2008, 10.1016/j.jct.2007.09.004; triethylene glycol, the same paper; within 0.03 % of the median of 48, 17 and 16
/// papers of the archive. [HT79]'s own constants for them are 8 to 19 % off.
const ONE_DENSITY: [(&str, f64); 7] = [
    ("141-43-5", 1011.9),
    ("105-59-9", 1038.224),
    ("57-55-6", 1032.5),
    ("811-97-2", 1206.71),
    ("107-21-1", 1109.88),
    ("111-46-6", 1113.03),
    ("112-27-6", 1119.66),
];

/// The glycols whose solutions in water take water's volume added to that of the rest (D180, [`WaterAdded`]).
const WATER_ADDED: [&str; 4] = ["107-21-1", "111-46-6", "112-27-6", "57-55-6"];

/// [HT79] Eq. 26 rows of Table 8: V* = (R Tc / Pc) (a + b w + c w^2).
const HT_GEN_HYDROCARBON: [f64; 3] = [0.285_168_6, -0.063_791_10, 0.013_791_73];
const HT_GEN_CONDENSABLE: [f64; 3] = [0.282_844_7, -0.118_398_7, 0.105_057_0];

/// Polar compounds for the COSTALD warning: water, alcohols, glycols, amines, and the polar liquids [T82] tested
/// (ammonia, nitrous oxide, sulfur dioxide), or a dipole moment of 1 debye (3.33564e-30 C m) or more.
fn is_polar(c: &Compound) -> bool {
    matches!(
        c.family,
        Family::Water | Family::Alcohol | Family::Glycol | Family::Amine
    ) || ["7664-41-7", "10024-97-2", "7446-09-5"].contains(&c.cas)
        || c.dipole.is_some_and(|d| d.value >= 3.335_64e-30)
}

/// COSTALD constants of a compound: V* and the acentric factor of [HT79] Table 6 from the database; without
/// them, V* from [HT79] Eq. 26 with the database acentric factor, marked estimated (hydrocarbon families: "All
/// hydrocarbons"; acid gases and inerts: "Condensable gases"); hydrogen, helium, methanol and ethanol from [HT79]
/// Table 6 ([`TABLE_6_MORE`]); four compounds from one measured density ([`ONE_DENSITY`]). `None` for the rest.
pub fn costald_constants(c: &Compound) -> Option<CostaldConstants> {
    let (tc, pc, w) = (c.tc.value, c.pc.value, c.omega.value);
    let own = |vstar, omega_srk| CostaldConstants {
        tc,
        pc,
        vstar,
        omega_srk,
        omega_ps: omega_srk,
        estimated: false,
        polar: is_polar(c),
        in_water: InWater::of(c),
        quantum: quantum_gas(c.cas, c.molar_mass.value * 1e3),
    };
    if let Some((_, omega, vstar)) = TABLE_6_MORE.into_iter().find(|r| r.0 == c.cas) {
        return Some(own(vstar, omega));
    }
    // The volume is proportional to V*; the effect of 1 atm against the vapour pressure, below 0.01 %, is left out.
    if let Some((_, rho)) = ONE_DENSITY.into_iter().find(|r| r.0 == c.cas) {
        return Some(own(
            c.molar_mass.value / rho / costald_saturated(298.15 / tc, 1.0, w),
            w,
        ));
    }
    if let (Some(v), Some(wc)) = (c.costald_vstar, c.costald_omega) {
        return Some(CostaldConstants {
            tc,
            pc,
            vstar: v.value,
            omega_srk: wc.value,
            omega_ps: if c.family == Family::Water { w } else { wc.value },
            estimated: false,
            polar: is_polar(c),
            in_water: InWater::of(c),
            quantum: None,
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
        omega_ps: w,
        estimated: true,
        polar: is_polar(c),
        in_water: InWater::of(c),
        quantum: None,
    })
}

/// 60 F, K.
pub const T_60F: f64 = (60.0 - 32.0) / 1.8 + 273.15;
/// Density of water at 60 F and 1 atm, kg/m3 (IAPWS-95): SG 60 F / 60 F times it is a density.
pub const RHO_WATER_60F: f64 = 999.016;

/// Liquids whose density at 60 F [`costald_constants`] misses by more than 0.5 %: CAS, kg/m3, source (D191; ruling of the M6
/// coordinator on Q4). No fit: water from its reference equation; methanol and ethanol measured at 288.15 and 293.15 K at 1 atm,
/// interpolated in T; the others the saturated liquid of their published reference equation, by CoolProp 8.0.0.
const DENSITY_60F: [(&str, f64, &str); 5] = [
    ("7732-18-5", RHO_WATER_60F, "IAPWS-95"),
    ("67-56-1", 795.458, "measured, doi 10.1021/je700300y"),
    ("64-17-5", 793.257, "measured, doi 10.1021/je700300y"),
    ("7664-41-7", 616.858, "Gao, Wu, Bell and Lemmon 2020"),
    ("463-58-1", 1017.065, "Lemmon and Span 2006"),
];

/// Density of a compound as an ideal liquid at 60 F, kg/m3, and where it comes from: what a standard liquid volume is made of (D26,
/// D191). In this order: a hypothetical's own SG; the conventions of the database (D26, gases that are no liquid at 60 F);
/// [`DENSITY_60F`]; the saturated liquid of COSTALD. `None` when there is none of them.
pub fn ideal_liquid_density_60f(c: &Compound) -> Option<(f64, &'static str)> {
    if c.origin == fs_components::Origin::Hypothetical {
        // The database field holds SG x 1000, the Watson factor's convention (D152 Q-B12), not a density.
        let sg = c.std_liquid_density.as_ref()?.value / fs_components::fluid::SG_DIVISOR;
        return Some((sg * RHO_WATER_60F, "its specific gravity"));
    }
    if let Some(r) = &c.std_liquid_density {
        return Some((r.value, "convention (D26)"));
    }
    if let Some((_, rho, source)) = DENSITY_60F.into_iter().find(|r| r.0 == c.cas) {
        return Some((rho, source));
    }
    let k = costald_constants(c)?;
    let tr = T_60F / k.tc;
    (tr < 1.0).then(|| {
        (
            c.molar_mass.value / costald_saturated(tr, k.vstar, k.omega_srk),
            "COSTALD",
        )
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

/// [CP69] Chueh, P.L., Prausnitz, J.M., "A Generalized Correlation for the Compressibilities of Normal Liquids",
/// AIChE J. 15(3) (1969) 471-472 (checked by the owner against the paper, D65; the PDF is cited, never stored).
/// Exponent of Eq. 5: the paper's n = 9 ("somewhat better results are obtained with n = 9"; Wada's 7 not used).
pub const CP69_N: f64 = 9.0;
/// Range of Eq. 6 stated under it: 0.4 <= Tr <= 0.98.
pub const CP69_TR_MIN: f64 = 0.4;
pub const CP69_TR_MAX: f64 = 0.98;
const CP69_E: [f64; 5] = [6.9547, -76.2853, 191.3060, -203.5472, 82.7631];

/// [CP69] Eq. 6, the reduced compressibility of the saturated liquid `R beta_s Tc / vc`, from Tr and the Pitzer
/// acentric factor. `None` outside the stated range 0.4 <= Tr <= 0.98 or for a negative acentric factor (the
/// square root is not defined): the caller then reports the saturated value with a note (D65); nothing is
/// extrapolated.
pub fn cp69_reduced_compressibility(tr: f64, omega: f64) -> Option<f64> {
    if !(CP69_TR_MIN..=CP69_TR_MAX).contains(&tr) || !(omega >= 0.0) {
        return None;
    }
    Some(cp69_eq6(tr, omega))
}

/// Eq. 6 without its range.
fn cp69_eq6(tr: f64, omega: f64) -> f64 {
    let [a, b, c, d, e] = CP69_E;
    (1.0 - 0.89 * omega.sqrt()) * math::exp(a + tr * (b + tr * (c + tr * (d + tr * e))))
}

/// [CP69] Eq. 6 solved for the compressibility of the saturated liquid, 1/Pa (T, Tc in K; vc in m3/mol).
pub fn cp69_beta_s(t: f64, tc: f64, vc: f64, omega: f64) -> Option<f64> {
    cp69_reduced_compressibility(t / tc, omega).map(|g| g * vc / (R * tc))
}

/// [CP69] Eq. 5: `rho = rho_s [1 + n beta_s (P - Ps)]^(1/n)` with n = 9. For `P <= Ps` no correction is applied
/// (`rho = rho_s`, D65). `rho_s` in any unit; pressures in Pa; `beta_s` in 1/Pa.
pub fn cp69_density(rho_s: f64, beta_s: f64, p: f64, ps: f64) -> f64 {
    if p <= ps {
        return rho_s;
    }
    rho_s * math::pow(1.0 + CP69_N * beta_s * (p - ps), 1.0 / CP69_N)
}

/// Saturated liquid volume of a pure component by the Rackett equation as modified by Spencer and Danner
/// ([HT79] Eq. 5; [SD73] Eq. 9), m3/mol.
pub fn rackett_pure(t: f64, tc: f64, pc: f64, z_ra: f64) -> f64 {
    let tr = (t / tc).min(1.0);
    R * tc / pc * math::pow(z_ra, 1.0 + math::pow(1.0 - tr, 2.0 / 7.0))
}

/// Yamada-Gunn estimate of the Rackett compressibility, Z_RA = 0.29056 - 0.08775 w ([P82] p. 11; [PCS24]
/// Eq. 4.47).
pub fn z_ra_yamada_gunn(omega: f64) -> f64 {
    0.290_56 - 0.087_75 * omega
}

/// The constants one component brings to the Rackett equation for mixtures.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RackettConstants {
    /// K, Pa, m3/mol.
    pub tc: f64,
    pub pc: f64,
    pub vc: f64,
    pub z_ra: f64,
    /// True when Z_RA is the Yamada-Gunn estimate, not a [HT79] Table 6 value.
    pub estimated: bool,
    /// Mole fraction above which [SD73] found the mixture rule unreliable (carbon dioxide 0.5, hydrogen 0.45).
    pub max_fraction: Option<f64>,
}

/// Rackett constants of a compound; `None` without a critical volume (needed by the mixing rule).
pub fn rackett_constants(c: &Compound) -> Option<RackettConstants> {
    let vc = c.vc?.value;
    let (z_ra, estimated) = match c.z_ra {
        Some(z) => (z.value, false),
        None => (z_ra_yamada_gunn(c.omega.value), true),
    };
    Some(RackettConstants {
        tc: c.tc.value,
        pc: c.pc.value,
        vc,
        z_ra,
        estimated,
        max_fraction: match c.cas {
            "124-38-9" => Some(0.5),
            "1333-74-0" => Some(0.45),
            _ => None,
        },
    })
}

/// Critical temperature of a mixture by the Chueh-Prausnitz rule ([SD73] Eqs. 13 to 16), K.
pub fn chueh_prausnitz_tcm(c: &[RackettConstants], x: &[f64]) -> f64 {
    let sum: f64 = c.iter().zip(x).map(|(ci, xi)| xi * ci.vc).sum();
    let mut tcm = 0.0;
    for (ci, xi) in c.iter().zip(x) {
        for (cj, xj) in c.iter().zip(x) {
            let (a, b) = (math::cbrt(ci.vc), math::cbrt(cj.vc));
            let r = (a * b).sqrt() / (0.5 * (a + b));
            // 1 - k_ij = r^3 (Eq. 16).
            tcm += (xi * ci.vc / sum) * (xj * cj.vc / sum) * (ci.tc * cj.tc).sqrt() * r * r * r;
        }
    }
    tcm
}

/// Bubble-point liquid volume of a mixture by the Rackett equation ([SD73] Eqs. 10, 11), m3/mol, with the
/// reduced temperature of the mixture. One component gives [`rackett_pure`].
pub fn rackett_volume(t: f64, c: &[RackettConstants], x: &[f64]) -> (f64, f64) {
    let tcm = chueh_prausnitz_tcm(c, x);
    let (mut tp, mut z) = (0.0, 0.0);
    for (ci, xi) in c.iter().zip(x) {
        tp += xi * ci.tc / ci.pc;
        z += xi * ci.z_ra;
    }
    let tr = t / tcm;
    (
        R * tp * math::pow(z, 1.0 + math::pow((1.0 - tr).max(0.0), 2.0 / 7.0)),
        tr,
    )
}

/// Peneloux volume shift for SRK, m3/mol ([P82] Eq. 8; [PCS24] Eq. 4.46).
pub fn peneloux_c_srk(tc: f64, pc: f64, z_ra: f64) -> f64 {
    0.407_68 * R * tc / pc * (0.294_41 - z_ra)
}

/// Peneloux-type volume shift for Peng-Robinson, m3/mol ([PCS24] Eq. 4.49).
pub fn peneloux_c_pr(tc: f64, pc: f64, z_ra: f64) -> f64 {
    0.500_33 * R * tc / pc * (0.259_69 - z_ra)
}

/// [JY88] Table 1: s = c / b for Peng-Robinson, by CAS number (methane, ethane, propane, isobutane, n-butane,
/// isopentane, n-pentane, n-hexane).
const JY_TABLE_1: [(&str, f64); 8] = [
    ("74-82-8", -0.1540),
    ("74-84-0", -0.1002),
    ("74-98-6", -0.085_01),
    ("75-28-5", -0.079_35),
    ("106-97-8", -0.064_13),
    ("78-78-4", -0.043_50),
    ("109-66-0", -0.041_83),
    ("110-54-3", -0.014_78),
];
/// Molar mass of n-hexane, kg/mol: [JY88] Eq. 18 is for hydrocarbons heavier than hexane.
const JY_M_HEXANE: f64 = 0.086_18;

/// [JY88] shift parameter s = c / b of a compound for Peng-Robinson: Table 1, or Eq. 18 `s = 1 - d / M^e` (M in
/// g/mol) with Table 2 by family for hydrocarbons heavier than hexane (paraffins: n-alkanes; naphthenes:
/// n-alkylcyclohexanes; aromatics: n-alkylbenzenes; olefins: the paper's a priori average). `None` for anything
/// else: [JY88] has no value for nonhydrocarbons or for other light hydrocarbons.
pub fn jhaveri_youngren_s(c: &Compound) -> Option<f64> {
    if let Some((_, s)) = JY_TABLE_1.iter().find(|(cas, _)| *cas == c.cas) {
        return Some(*s);
    }
    let (d, e) = match c.family {
        Family::Paraffin => (2.258, 0.1823),
        Family::Naphthene => (3.004, 0.2324),
        Family::Aromatic => (2.516, 0.2008),
        Family::Olefin => (2.5927, 0.2051),
        _ => return None,
    };
    (c.molar_mass.value > JY_M_HEXANE).then(|| 1.0 - d / math::pow(c.molar_mass.value * 1e3, e))
}

/// How the liquid volume is computed (THERMO-DESIGN 4.4).
#[derive(Debug, Clone, PartialEq)]
pub enum LiquidDensityMethod {
    /// The EOS volume (translated when a shift is on).
    Eos,
    /// COSTALD (default, D8), one entry per component; a component without constants makes the EOS volume be
    /// used, with a note. Every dense phase takes [`dense_volume`] (D167): HYSYS's rule up to `Tr_m` 0.95, above it the
    /// EOS volume stretched to meet it.
    ///
    /// Phases of more than half water do not: [`liquid_volume_at`], Chueh-Prausnitz 1969 Eqs. 5, 6 (n = 9) with COSTALD's
    /// V* and omega_SRK from the liquid's bubble pressure (D65, D70). A liquid of a two-phase flash is at its bubble
    /// pressure, so it gets the saturated volume; a single-phase liquid needs its bubble pressure from the caller, else
    /// it gets the saturated volume with a note.
    Costald(Vec<Option<CostaldConstants>>),
    /// HYSYS parity at every temperature (D25, D167): as the default up to `Tr_m` 0.95, then a linear blend to the plain EOS
    /// volume at `Tr_m` 1.0. Known to be unphysical there: the density rises with T, with Peng-Robinson by up to 14 %.
    CostaldHysys(Vec<Option<CostaldConstants>>),
    /// COSTALD saturated volume with Chueh-Prausnitz 1969 as published: the critical volume and the Pitzer acentric
    /// factor (an option, D65 ruling of R11). The second vector is (Tc K, Vc m3/mol, omega) per component; for a
    /// mixture the paper gives no rule, and the engine uses mole-fraction averages of the three (Kay), its own
    /// choice, stated in the note.
    CostaldCp69Published(Vec<Option<CostaldConstants>>, Vec<Option<(f64, f64, f64)>>),
    /// COSTALD with the compressed-liquid correction of Thomson, Brobst and Hankinson (1982) as published, with
    /// its own generalized saturation pressure (D49; an option since D65).
    CostaldThomson1982(Vec<Option<CostaldConstants>>),
    /// Rackett ([SD73] for mixtures), one entry per component; a component without constants makes the EOS
    /// volume be used, with a note. A saturated (bubble-point) volume: the pressure has no effect.
    Rackett(Vec<Option<RackettConstants>>),
}

/// Where the `c_i` of a volume shift come from; named in the notes of every result that uses the shift.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShiftMethod {
    /// [PCS24] Eq. 4.46 (SRK) or 4.49 (Peng-Robinson) with Z_RA of Eq. 4.47. The default when a shift is on
    /// (D51).
    Peneloux,
    /// [JY88] Table 1 and Eq. 18; Peng-Robinson, hydrocarbons only.
    JhaveriYoungren,
    /// Given by the caller.
    Given,
    /// [PCS24] Eq. 5.6 for the components given a density at 15 C (C7+ pseudo-components), Eq. 4.46 or 4.49
    /// for the others (D69).
    PedersenC7Plus,
    /// As `PedersenC7Plus` with Eq. 5.9 for the C7+ components: c = c0 + c1 (T - 288.15 K), c1 from Eq. 5.7 at
    /// 353.15 K; the other components keep the constant Eq. 4.46 or 4.49 shift (the ruling gives no c1 for them).
    PedersenC7PlusT,
}

impl ShiftMethod {
    pub fn label(self) -> &'static str {
        match self {
            Self::Peneloux => {
                "Peneloux (Pedersen et al. 2024, Eq. 4.46 for SRK, 4.49 for Peng-Robinson; Z_RA by Eq. 4.47)"
            }
            Self::JhaveriYoungren => "Jhaveri-Youngren (1988), Table 1 and Eq. 18",
            Self::Given => "given c_i",
            Self::PedersenC7Plus => {
                "Pedersen et al. 2024: Eq. 5.6 for C7+ (density at 15 C; sign as required by Eq. 4.44 and the text \
                 on p. 130, the printed sign is inconsistent), Eq. 4.46 (SRK) or 4.49 (PR) for the others"
            }
            Self::PedersenC7PlusT => {
                "Pedersen et al. 2024: Eq. 5.9 for C7+ (c0 by Eq. 5.6 at 288.15 K, c1 by Eq. 5.7 at 353.15 K), Eq. \
                 4.46 (SRK) or 4.49 (PR), constant, for the others"
            }
        }
    }
}

/// Volume translation (THERMO-DESIGN 4.3). Off by default (D8).
#[derive(Debug, Clone, PartialEq)]
pub enum VolumeShift {
    None,
    /// `c_i` per component, m3/mol; v = v_EOS - sum x_i c_i.
    Constant {
        c: Vec<f64>,
        method: ShiftMethod,
    },
    /// `c_i(T) = c0_i + c1_i (T - PEDERSEN_T0)`, m3/mol and m3/(mol K) ([PCS24] Eq. 5.9). With dc/dT nonzero,
    /// `S` changes by `P dc/dT` and `H` by `-P (c - T dc/dT)`; `Cp` is unchanged (c is linear in T); `Cv`, the
    /// speed of sound and the Joule-Thomson coefficient follow from `(dP/dT)_v` of the translated volume.
    Linear {
        c0: Vec<f64>,
        c1: Vec<f64>,
        method: ShiftMethod,
    },
}

/// Reference state of [PCS24] Eqs. 5.6 to 5.9: 15 C, atmospheric pressure.
pub const PEDERSEN_T0: f64 = 288.15;
/// Upper temperature of [PCS24] Eq. 5.7 used to fix c1 (80 C).
pub const PEDERSEN_T1: f64 = 353.15;
/// Atmospheric pressure, Pa.
pub const PEDERSEN_P: f64 = 101_325.0;

/// [PCS24] Eqs. 5.7 and 5.8: density at `t1` from the density at `t0`, kg/m3, K.
/// `rho1 = rho0 exp[-A (t1 - t0) (1 + 0.8 A (t1 - t0))]`, `A = 613.9723 / rho0^2`.
pub fn pedersen_eq_5_7(rho0: f64, t0: f64, t1: f64) -> f64 {
    let a = 613.9723 / (rho0 * rho0);
    let dt = t1 - t0;
    rho0 * math::exp(-a * dt * (1.0 + 0.8 * a * dt))
}

/// Molar volume of pure component `i` from the unshifted EOS at `t` and atmospheric pressure, on its liquid root;
/// refused when the state is not a liquid there (the shift of Eq. 5.6 is defined from a liquid density).
fn pure_liquid_volume(eos: &CubicEos, i: usize, t: f64) -> Result<f64, ThermoError> {
    let mut x = vec![0.0; eos.len()];
    *x.get_mut(i).ok_or(ThermoError::InvalidInput {
        what: "component index",
        value: i as f64,
    })? = 1.0;
    let st = eos.solve(t, PEDERSEN_P, &x, RootChoice::Liquid)?;
    if st.n_roots == 1 && eos.phase_identification(t, &st) <= 1.0 {
        return Err(ThermoError::InvalidInput {
            what: "C7+ volume shift: no liquid root at atmospheric pressure, temperature (K)",
            value: t,
        });
    }
    Ok(st.v)
}

/// [PCS24] Eq. 5.6 at 15 C and atmospheric pressure, m3/mol, from the molar mass (kg/mol) and the density at 15 C
/// (kg/m3) of component `i`; `V_EOS` from the same EOS, unshifted. Written in the engine's convention
/// `v = v_EOS - c` (that of Eqs. 4.46 and 4.49), `c_i = V_i^EOS - M_i / rho_i`, so that the shifted EOS reproduces
/// `rho_i` at 15 C exactly, as the book states. Cited as "Pedersen et al., Eq. 5.6, sign as required by Eq. 4.44 and the text on p. 130; the printed sign is inconsistent" (owner's ruling, D69): the book
/// prints `c_i = M_i / rho_i - V_i^EOS`, which contradicts its Eq. 4.44 (`V_Pen = V_SRK - c`) and fails the identity
/// (C7 of Table 5.4: 670.4 kg/m3, not 726). Do not "correct" the sign back: test `printed_sign_fails_identity`.
pub fn pedersen_c0(eos: &CubicEos, i: usize, molar_mass: f64, rho15: f64) -> Result<f64, ThermoError> {
    positive("density at 15 C", rho15)?;
    positive("molar mass", molar_mass)?;
    Ok(pure_liquid_volume(eos, i, PEDERSEN_T0)? - molar_mass / rho15)
}

/// [PCS24] Eq. 5.9: `c1_i` such that the shifted EOS gives at 353.15 K the density of Eq. 5.7 (from the density at
/// 288.15 K), m3/(mol K).
pub fn pedersen_c1(eos: &CubicEos, i: usize, molar_mass: f64, rho15: f64) -> Result<f64, ThermoError> {
    let c0 = pedersen_c0(eos, i, molar_mass, rho15)?;
    let rho1 = pedersen_eq_5_7(rho15, PEDERSEN_T0, PEDERSEN_T1);
    let c_t1 = pure_liquid_volume(eos, i, PEDERSEN_T1)? - molar_mass / rho1;
    Ok((c_t1 - c0) / (PEDERSEN_T1 - PEDERSEN_T0))
}

fn positive(what: &'static str, value: f64) -> Result<(), ThermoError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(ThermoError::InvalidInput { what, value })
    }
}

impl VolumeShift {
    /// The default shift when one is asked for (D51): [PCS24] Eq. 4.46 for SRK, Eq. 4.49 for Peng-Robinson
    /// (both variants), Z_RA by Eq. 4.47, from (Tc, Pc, omega) per component. The book fits these to
    /// nonhydrocarbons and hydrocarbons lighter than C7.
    pub fn peneloux(peng_robinson: bool, consts: &[(f64, f64, f64)]) -> Self {
        let f = if peng_robinson { peneloux_c_pr } else { peneloux_c_srk };
        Self::Constant {
            c: consts
                .iter()
                .map(|&(tc, pc, w)| f(tc, pc, z_ra_yamada_gunn(w)))
                .collect(),
            method: ShiftMethod::Peneloux,
        }
    }

    /// The [JY88] shift for Peng-Robinson: `c_i = s_i b_i`, `b_i = 0.07780 R Tc / Pc`. Refused when a compound
    /// has no [JY88] value (nonhydrocarbons; light hydrocarbons outside Table 1).
    pub fn jhaveri_youngren<'a>(set: impl IntoIterator<Item = &'a Compound>) -> Result<Self, ThermoError> {
        let mut c = Vec::new();
        for k in set {
            let s = jhaveri_youngren_s(k).ok_or_else(|| ThermoError::MissingData {
                compound: k.name.to_string(),
                property: "Jhaveri-Youngren volume shift (hydrocarbons of its Table 1 or heavier than hexane only)",
            })?;
            c.push(s * 0.077_80 * R * k.tc.value / k.pc.value);
        }
        Ok(Self::Constant {
            c,
            method: ShiftMethod::JhaveriYoungren,
        })
    }

    /// `c_i` given by the caller, m3/mol.
    pub fn given(c: Vec<f64>) -> Self {
        Self::Constant {
            c,
            method: ShiftMethod::Given,
        }
    }

    /// [PCS24] section 5.1.2 (D69): Eq. 5.6 (or Eq. 5.9 when `temperature_dependent`) for every component with a
    /// density at 15 C in `rho15` (kg/m3; the C7+ pseudo-components), Eq. 4.46 (SRK) or 4.49 (PR) with Eq. 4.47
    /// for the others. `consts` is (Tc, Pc, omega) and `molar_mass` kg/mol per component, in the order of `eos`.
    pub fn pedersen_c7plus(
        eos: &CubicEos,
        peng_robinson: bool,
        consts: &[(f64, f64, f64)],
        molar_mass: &[f64],
        rho15: &[Option<f64>],
        temperature_dependent: bool,
    ) -> Result<Self, ThermoError> {
        let n = eos.len();
        if consts.len() != n || molar_mass.len() != n || rho15.len() != n {
            return Err(ThermoError::InvalidInput {
                what: "C7+ volume shift: one entry per component",
                value: n as f64,
            });
        }
        let defined = if peng_robinson { peneloux_c_pr } else { peneloux_c_srk };
        let (mut c0, mut c1) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for (i, ((&(tc, pc, w), &mw), rho)) in consts.iter().zip(molar_mass).zip(rho15).enumerate() {
            match rho {
                Some(rho) => {
                    c0.push(pedersen_c0(eos, i, mw, *rho)?);
                    c1.push(if temperature_dependent {
                        pedersen_c1(eos, i, mw, *rho)?
                    } else {
                        0.0
                    });
                }
                None => {
                    c0.push(defined(tc, pc, z_ra_yamada_gunn(w)));
                    c1.push(0.0);
                }
            }
        }
        Ok(if temperature_dependent {
            Self::Linear {
                c0,
                c1,
                method: ShiftMethod::PedersenC7PlusT,
            }
        } else {
            Self::Constant {
                c: c0,
                method: ShiftMethod::PedersenC7Plus,
            }
        })
    }

    /// `sum x_i c_i(T)`, m3/mol.
    pub fn c(&self, t: f64, x: &[f64]) -> f64 {
        x.iter().enumerate().map(|(i, x)| x * self.c_i(t, i)).sum()
    }

    /// `c_i(T)` of component `i`, m3/mol.
    pub fn c_i(&self, t: f64, i: usize) -> f64 {
        match self {
            Self::None => 0.0,
            Self::Constant { c, .. } => c.get(i).copied().unwrap_or(0.0),
            Self::Linear { c0, c1, .. } => {
                c0.get(i).copied().unwrap_or(0.0) + c1.get(i).copied().unwrap_or(0.0) * (t - PEDERSEN_T0)
            }
        }
    }

    /// `sum x_i dc_i/dT`, m3/(mol K); zero for a constant shift.
    pub fn dc_dt(&self, x: &[f64]) -> f64 {
        match self {
            Self::Linear { c1, .. } => c1.iter().zip(x).map(|(c, x)| c * x).sum(),
            _ => 0.0,
        }
    }

    /// The note that states the method in a result; `None` when no shift is on.
    pub fn note(&self) -> Option<String> {
        match self {
            Self::None => None,
            Self::Constant { method, .. } | Self::Linear { method, .. } => {
                Some(format!("volume shift: {}", method.label()))
            }
        }
    }
}

/// Blend of a correlation volume with the EOS volume between `Tr_m` 0.90 and 0.95, the EOS alone above (D9;
/// applied to COSTALD and to Rackett so the reported density is continuous).
fn blend(name: &str, tr: f64, v_corr: f64, v_eos: f64, notes: &mut Vec<String>) -> f64 {
    if tr > COSTALD_BLEND_START {
        let w = (tr - COSTALD_BLEND_START) / (COSTALD_TR_MAX - COSTALD_BLEND_START);
        notes.push(format!("{name} blended with the EOS volume (0.90 < Tr_m < 0.95)"));
        (1.0 - w) * v_corr + w * v_eos
    } else {
        v_corr
    }
}

/// (Tc, vc, omega) of Eq. 6 and the note: the COSTALD mixture values for the default; the Kay averages of the
/// critical constants for the as-published option (`None` when a present component has none).
fn cp69_constants(
    method: &LiquidDensityMethod,
    m: &CostaldMixture,
    x: &[f64],
) -> Option<(f64, f64, f64, &'static str)> {
    match method {
        LiquidDensityMethod::CostaldCp69Published(_, k) => {
            let (mut tc, mut vc, mut w) = (0.0, 0.0, 0.0);
            for (ki, xi) in k.iter().zip(x) {
                if *xi > 0.0 {
                    let (t, v, o) = (*ki)?;
                    tc += xi * t;
                    vc += xi * v;
                    w += xi * o;
                }
            }
            Some((tc, vc, w, NOTE_CP69_PUBLISHED))
        }
        _ => Some((m.tcm, m.vstar_m, m.omega_m, NOTE_CP69_BUBBLE)),
    }
}

/// Note of the pressure correction from the bubble pressure (D65, D70; phases of more than half water since D167).
pub const NOTE_CP69_BUBBLE: &str = "COSTALD pressure correction: Chueh-Prausnitz 1969 with COSTALD's V* and \
     omega_SRK, Ps the bubble pressure (D70)";
/// Note of the as-published option.
pub const NOTE_CP69_PUBLISHED: &str = "COSTALD pressure correction: Chueh-Prausnitz 1969 as published (critical \
     volume and Pitzer acentric factor; for a mixture, mole-fraction averages of Tc, Vc, omega: the engine's \
     choice), Ps the bubble pressure";
/// Note when a single-phase liquid's bubble pressure is not known (D65 item 3).
pub const NOTE_CP69_NO_BUBBLE: &str = "compressed liquid: saturated COSTALD density reported; the Chueh-Prausnitz \
     1969 pressure correction needs the liquid's bubble pressure, not supplied for this phase (D65)";

/// Note of a phase whose density came from [`dense_volume`].
pub const NOTE_DENSE: &str = "phase density: COSTALD, pressure effect Chueh-Prausnitz 1969 with V* and omega_SRK from the \
     mole-fraction sum of the components' vapour pressures (HYSYS's rule, D167)";
/// Note of [`dense_volume`] above `Tr_m` 0.95.
pub const NOTE_DENSE_STRETCH: &str = "phase density: above Tr_m 0.95 the EOS volume, stretched to meet COSTALD at Tr_m 0.95 and \
     unchanged at the EOS critical volume (D167)";
/// The same of the HYSYS option.
pub const NOTE_DENSE_HYSYS: &str = "phase density: HYSYS's rule above Tr_m 0.95, a blend to the plain EOS volume at Tr_m 1.0; \
     the density can rise with temperature there (D167)";
/// Mole fraction of carbon dioxide from which COSTALD's mixing rule is known to be off beside other components: on
/// measured CO2 + n-decane and n-dodecane the error is 3.6 % at 0.20 to 0.24 and 6.3 to 6.7 % at 0.40 to 0.45 (D167).
pub const CO2_NOTICE: f64 = 0.30;
/// Note of such a phase.
pub const NOTE_DENSE_CO2: &str = "phase density: more than 30 % carbon dioxide by mole beside other components. On measured mixtures \
     of that kind the calculated density is mostly 3 to 9 % too high, at most 12 % (CO2 with n-decane to n-hexadecane); near the \
     critical point of CO2 + n-pentane or methane it is up to 13 % too low (D167)";
/// Start of every note that says the density method failed and what stands in its place (D173). The validation harness and
/// any sweep count these as failures.
pub const FALLBACK: &str = "density method failed: ";

/// The note of a failure: `who` the component or the phase, `cause` what failed, `instead` what is used.
pub(crate) fn fallback_note(who: &str, cause: &str, instead: &str) -> String {
    format!(
        "{FALLBACK}{who}: {cause}. {instead}. The density, the volume flow and every property calculated from the density \
         (viscosity, thermal conductivity and surface tension of some methods) are affected; the phase equilibrium is \
         not (D173)"
    )
}

thread_local! {
    static FALLBACKS: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

/// Number of phase densities on this thread that carry a [`FALLBACK`] note, for the validation harness: a failure must be
/// counted, not only replaced (D173). No result depends on it.
pub fn fallbacks() -> usize {
    FALLBACKS.get()
}

/// Adds `n` to [`fallbacks`] of this thread.
pub fn add_fallbacks(n: usize) {
    FALLBACKS.set(FALLBACKS.get().wrapping_add(n));
}

/// Whether a note of a phase density is a warning to the user, not information.
pub fn is_warning(note: &str) -> bool {
    note == NOTE_DENSE_CO2 || note.starts_with(FALLBACK)
}

/// EOS critical volume over `b` of a van der Waals one-fluid cubic, Zc / Omega_b.
pub(crate) fn critical_volume_ratio(family: EosFamily) -> f64 {
    match family {
        // 1 / (2^(1/3) - 1).
        EosFamily::Srk => 1.0 / (math::cbrt(2.0) - 1.0),
        // 1 + (4 + 2 sqrt 2)^(1/3) + (4 - 2 sqrt 2)^(1/3).
        EosFamily::PengRobinson | EosFamily::PengRobinson78 => {
            let s = 2.0 * core::f64::consts::SQRT_2;
            1.0 + math::cbrt(4.0 + s) + math::cbrt(4.0 - s)
        }
    }
}

/// The volume above `Tr_m` 0.95 of [`dense_volume`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DenseEnd {
    /// The default: the EOS volume stretched linearly along the isobar, its value at `Tr_m` 0.95 mapped to COSTALD's
    /// there, the EOS critical volume to itself.
    Stretch,
    /// HYSYS: a blend of the two volumes, linear in `Tr_m`, to the EOS volume at `Tr_m` 1.0 and above.
    Hysys,
}

/// Cap of a component's vapour pressure in the pressure correction, in units of its Pc (D167, identified from HYSYS).
const PS_CAP: f64 = 5.0;
/// `Tr_m` below which Eq. 6 is held. HYSYS has no limit at the paper's 0.40; its rule is confirmed down to 0.346, and
/// further down the polynomial turns away from measured compressibilities (propane at 0.25: 5 % against 1.7 % when held).
const DENSE_CP69_TR_MIN: f64 = 0.34;

/// Fixed-point passes for a temperature that sets hydrogen's or helium's effective critical temperature.
const QUANTUM_PASSES: usize = 60;

/// The pressure the correction starts from: `sum x_i min(Psat_i(T), 5 Pc_i)`, each Psat_i by the generalized vapour
/// pressure of [T82] (Eqs. 19 to 23) with the component's own Tc, Pc, used above its Tc as well (D167).
fn sum_of_vapour_pressures(k: &[CostaldConstants], x: &[f64], t: f64) -> f64 {
    let p: Vec<f64> = k
        .iter()
        .zip(x)
        .map(|(k, x)| x * k.pc * riedel_reduced_vp(t / k.tc, k.omega_ps).min(PS_CAP))
        .collect();
    fs_numerics::sum(&p)
}

/// Note where [`water_added`] applies.
pub const NOTE_WATER_ADDED: &str = "density of water with a glycol: the volume of the water added to that of the rest (D180); 0.6 to 1.2 % off on \
     average, 3.7 % at worst";

/// Reduced temperatures of water or of the rest between which [`water_added`] fades out: from the second on COSTALD alone.
const WATER_ADDED_FADE: (f64, f64) = (0.90, COSTALD_TR_MAX);

/// The volume of a liquid with water and one of the four glycols (D180, coordinator's ruling Q7). COSTALD's mixing rule is up to 5.8 % (ethylene
/// glycol) and 7.6 % (propylene glycol) low there; adding the volume of the water to that of everything else, each by the same method on its own,
/// is 0.6 to 1.2 % off on average and 3.7 % at worst on 2271 points at 1 atm.
///
/// `volume(k, x)` is the method for a phase of the given components and composition. The result is `(1 - w) v + w v_added`, w the share of the glycols in
/// everything but water, so that a trace of a glycol beside another solvent changes nothing; and w fades to 0 from a reduced temperature of 0.90 of
/// either part to 0.95. It joins the plain rule without a step where the water, the glycol or the rest goes to nothing.
fn water_added(
    k: &[CostaldConstants],
    x: &[f64],
    t: f64,
    v: f64,
    notes: &mut Vec<String>,
    volume: impl Fn(&[CostaldConstants], &[f64]) -> Result<f64, ThermoError>,
) -> Result<f64, ThermoError> {
    let part = |keep: &dyn Fn(InWater) -> bool| -> (Vec<CostaldConstants>, Vec<f64>, f64) {
        let (k, mut x): (Vec<_>, Vec<_>) = k
            .iter()
            .zip(x)
            .filter(|(k, _)| keep(k.in_water))
            .map(|(k, x)| (*k, *x))
            .unzip();
        let share = fs_numerics::sum(&x);
        x.iter_mut().for_each(|x| *x /= share);
        (k, x, share)
    };
    let (kw, xw, water) = part(&|i| i == InWater::Water);
    let (_, _, glycol) = part(&|i| i == InWater::Glycol);
    if !(water > 0.0 && glycol > 0.0) {
        return Ok(v);
    }
    let (kr, xr, rest) = part(&|i| i != InWater::Water);
    let tr = (t / costald_mixture(&kw, &xw).tcm).max(t / costald_mixture(&kr, &xr).tcm);
    let fade = ((WATER_ADDED_FADE.1 - tr) / (WATER_ADDED_FADE.1 - WATER_ADDED_FADE.0)).clamp(0.0, 1.0);
    let w = glycol / rest * fade;
    if w == 0.0 {
        return Ok(v);
    }
    notes.push(NOTE_WATER_ADDED.into());
    Ok((1.0 - w) * v + w * (water * volume(&kw, &xw)? + rest * volume(&kr, &xr)?))
}

/// The molar volume of a dense phase (D167), by its state and not its label: `v` the EOS volume (untranslated), `b` the
/// co-volume of the phase, `shift(t)` its volume translation. `None` when the phase is not denser than the EOS critical
/// volume of its composition, or a component present has no COSTALD constants: the caller's other rules then apply.
///
/// - Up to `Tr_m` 0.95 ([HT79] Eq. 17's upper limit) HYSYS's rule, identified from its results to 0.04 %: COSTALD's
///   saturated volume, corrected by Chueh-Prausnitz 1969 (Eqs. 5, 6 with V* and omega_SRK, D70) from
///   [`sum_of_vapour_pressures`]; none at a pressure below that. A negative acentric factor (argon, -0.002) counts as 0.
/// - Above, `end`.
///
/// With [`DenseEnd::Stretch`] the result has no jump, never rises with T nor falls with P where the EOS volume does not.
/// Both are functions of the state, so that a liquid and a vapour that become equal at a critical point have the same
/// volume there.
pub fn dense_volume(
    eos: &CubicEos,
    c: &[Option<CostaldConstants>],
    shift: impl Fn(f64) -> f64,
    (t, p): (f64, f64),
    x: &[f64],
    (v, b): (f64, f64),
    end: DenseEnd,
) -> Result<Option<(f64, Vec<String>)>, ThermoError> {
    let v_crit = b * critical_volume_ratio(eos.config().family);
    if !(v < v_crit) {
        return Ok(None);
    }
    let (k, y) = present(c, x);
    let Some(k) = k.into_iter().collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    let mixture = |t: f64| {
        let k: Vec<_> = k.iter().map(|k| k.at(t)).collect();
        (costald_mixture(&k, &y), k)
    };
    let tcm = mixture(t).0.tcm;
    // The temperature of `Tr_m` 0.95: Tcm depends on T through hydrogen and helium only.
    let mut t95 = COSTALD_TR_MAX * tcm;
    if k.iter().any(|k| k.quantum.is_some()) {
        for _ in 0..QUANTUM_PASSES {
            let next = COSTALD_TR_MAX * mixture(t95).0.tcm;
            let done = (next - t95).abs() <= 1e-14 * t95;
            t95 = next;
            if done {
                break;
            }
        }
    }
    let v_t = v - shift(t);
    if end == DenseEnd::Hysys && t >= tcm {
        return Ok(Some((v_t, vec![NOTE_DENSE_HYSYS.into()])));
    }
    let corrected = |m: &CostaldMixture, k: &[CostaldConstants], y: &[f64], t: f64| {
        let tr = t / m.tcm;
        let sat = costald_saturated(tr, m.vstar_m, m.omega_m);
        let beta = cp69_eq6(tr.max(DENSE_CP69_TR_MIN), m.omega_m.max(0.0)) * m.vstar_m / (R * m.tcm);
        sat / cp69_density(1.0, beta, p, sum_of_vapour_pressures(k, y, t))
    };
    let costald = |t: f64| {
        let (m, k) = mixture(t);
        corrected(&m, &k, &y, t)
    };
    let mut notes = vec![NOTE_DENSE.to_string()];
    if k.iter().any(|k| k.estimated) {
        notes.push("COSTALD: characteristic volume estimated (Hankinson-Thomson Eq. 26)".into());
    }
    if k.iter().any(|k| k.polar) {
        notes.push(NOTE_POLAR.into());
    }
    if t <= t95 {
        if t < COSTALD_TR_MIN * tcm {
            notes.push(format!("COSTALD extrapolated below Tr_m {COSTALD_TR_MIN}"));
        }
        let v = if end == DenseEnd::Stretch {
            let k: Vec<_> = k.iter().map(|k| k.at(t)).collect();
            water_added(&k, &y, t, costald(t), &mut notes, |k, x| {
                Ok(corrected(&costald_mixture(k, x), k, x, t))
            })?
        } else {
            costald(t)
        };
        return Ok(Some((v, notes)));
    }
    if end == DenseEnd::Hysys {
        let f = (t / tcm - COSTALD_TR_MAX) / (1.0 - COSTALD_TR_MAX);
        notes.push(NOTE_DENSE_HYSYS.into());
        return Ok(Some(((1.0 - f) * costald(t) + f * v_t, notes)));
    }
    let e0 = eos.solve(t95, p, x, RootChoice::Liquid)?.v;
    let end = v_crit - shift(t);
    let v0 = costald(t95);
    // Not reached on any fluid scanned (D167): the two volumes could then not be joined.
    if !(e0 < v_crit && v0 < end) {
        return Ok(None);
    }
    notes.push(NOTE_DENSE_STRETCH.into());
    Ok(Some((
        end - (end - v_t) * (end - v0) / (end - (e0 - shift(t95))),
        notes,
    )))
}

/// Note of a polar component.
const NOTE_POLAR: &str = "COSTALD: polar component present; the correlation is for nonpolar and slightly polar liquids \
     (Thomson et al. 1982: 2.6 % average error for polar liquids)";

/// The components present (mole fraction above 0) with their fractions: a compound that is only listed has no part in
/// the density, nor its missing constants (D169).
fn present<T: Copy>(c: &[T], x: &[f64]) -> (Vec<T>, Vec<f64>) {
    c.iter()
        .zip(x)
        .filter(|(_, x)| **x > 0.0)
        .map(|(c, x)| (*c, *x))
        .unzip()
}

/// The liquid molar volume reported, from the (translated) EOS volume `v_eos`, with notes (D9). The bubble
/// pressure of the liquid is not known: see [`liquid_volume_at`].
pub fn liquid_volume(
    method: &LiquidDensityMethod,
    t: f64,
    p: f64,
    x: &[f64],
    v_eos: f64,
) -> Result<(f64, Vec<String>), ThermoError> {
    liquid_volume_at(method, t, p, x, v_eos, None)
}

/// As [`liquid_volume`] with the liquid's bubble pressure `bubble` (Pa) when known: for a liquid of a two-phase
/// flash it is the system pressure. Used by the default COSTALD pressure correction (D65).
pub fn liquid_volume_at(
    method: &LiquidDensityMethod,
    t: f64,
    p: f64,
    x: &[f64],
    v_eos: f64,
    bubble: Option<f64>,
) -> Result<(f64, Vec<String>), ThermoError> {
    match method {
        LiquidDensityMethod::Eos => Ok((v_eos, Vec::new())),
        LiquidDensityMethod::Rackett(c) => {
            let (c, x) = present(c, x);
            let Some(consts) = c.into_iter().collect::<Option<Vec<_>>>() else {
                return Ok((
                    v_eos,
                    vec!["Rackett: a component has no critical volume; liquid volume from the EOS".into()],
                ));
            };
            let mut notes = Vec::new();
            if consts.iter().any(|k| k.estimated) {
                notes.push("Rackett: Z_RA estimated (Yamada-Gunn)".into());
            }
            if x.len() > 1
                && consts
                    .iter()
                    .zip(&x)
                    .any(|(k, xi)| k.max_fraction.is_some_and(|m| *xi > m))
            {
                notes.push(
                    "Rackett: outside the tested range of the mixing rule (Spencer and Danner 1973: carbon dioxide                      above 0.5 or hydrogen above 0.45 mole fraction; errors can exceed 30 %)"
                        .into(),
                );
            }
            let (v, tr) = rackett_volume(t, &consts, &x);
            if tr >= COSTALD_TR_MAX {
                notes.push(format!(
                    "Rackett not used above Tr_m {COSTALD_TR_MAX}; liquid volume from the EOS"
                ));
                return Ok((v_eos, notes));
            }
            let v = blend("Rackett", tr, v, v_eos, &mut notes);
            Ok((v, notes))
        }
        LiquidDensityMethod::Costald(c)
        | LiquidDensityMethod::CostaldHysys(c)
        | LiquidDensityMethod::CostaldThomson1982(c)
        | LiquidDensityMethod::CostaldCp69Published(c, _) => {
            let thomson = matches!(method, LiquidDensityMethod::CostaldThomson1982(_));
            let full = x;
            let (c, x) = present(c, x);
            let Some(consts) = c.into_iter().collect::<Option<Vec<_>>>() else {
                return Ok((
                    v_eos,
                    vec!["COSTALD: a component has no characteristic volume; liquid volume from the EOS".into()],
                ));
            };
            let consts: Vec<_> = consts.iter().map(|k| k.at(t)).collect();
            let mut notes = Vec::new();
            if consts.iter().any(|k| k.estimated) {
                notes.push("COSTALD: characteristic volume estimated (Hankinson-Thomson Eq. 26)".into());
            }
            if consts.iter().any(|k| k.polar) {
                notes.push(NOTE_POLAR.into());
            }
            let m = costald_mixture(&consts, &x);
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
            let cv = costald_volume(t, p, &consts, &x)?;
            let v_corr = if thomson {
                cv.v
            } else {
                match bubble {
                    Some(ps) if p <= ps => cv.v_sat,
                    Some(ps) => match cp69_constants(method, &m, full)
                        .and_then(|(tc, vc, w, note)| cp69_beta_s(t, tc, vc, w).map(|b| (b, note)))
                    {
                        Some((beta, note)) => {
                            notes.push(note.into());
                            cv.v_sat * cp69_density(1.0, beta, ps, ps) / cp69_density(1.0, beta, p, ps)
                        }
                        None => {
                            notes.push(
                                "Chueh-Prausnitz 1969: outside 0.4 <= Tr <= 0.98 (or negative acentric factor, or no \
                                 critical volume); saturated COSTALD density reported"
                                    .into(),
                            );
                            cv.v_sat
                        }
                    },
                    None => {
                        notes.push(NOTE_CP69_NO_BUBBLE.into());
                        cv.v_sat
                    }
                }
            };
            let v_corr = if matches!(method, LiquidDensityMethod::Costald(_)) {
                // Each part by the same rule, from the bubble pressure of the whole liquid (D180). A cold glycol is below the range of Chueh and
                // Prausnitz: it takes their equation as a dense phase of less than half water does; water keeps the rule it has alone.
                water_added(&consts, &x, t, v_corr, &mut notes, |k, x| {
                    let (v, m) = (costald_volume(t, p, k, x)?.v_sat, costald_mixture(k, x));
                    let beta = if k.iter().all(|k| k.in_water == InWater::Water) {
                        cp69_beta_s(t, m.tcm, m.vstar_m, m.omega_m)
                    } else {
                        let g = cp69_eq6((t / m.tcm).max(DENSE_CP69_TR_MIN), m.omega_m.max(0.0));
                        Some(g * m.vstar_m / (R * m.tcm))
                    };
                    Ok(match (bubble.filter(|ps| p > *ps), beta) {
                        (Some(ps), Some(b)) => v / cp69_density(1.0, b, p, ps),
                        _ => v,
                    })
                })?
            } else {
                v_corr
            };
            let v = blend("COSTALD", tr, v_corr, v_eos, &mut notes);
            Ok((v, notes))
        }
    }
}

#[cfg(test)]
mod density_60f_tests {
    use super::*;
    use fs_components::Database;

    /// Measured densities near 60 F at 1 atm (NIST ThermoML archive), interpolated in T, kg/m3, for the polar liquids that keep COSTALD
    /// or have a measured value: within 0.5 % (D191).
    #[test]
    fn polar_liquids_against_measured_densities() {
        let at = |(t0, r0): (f64, f64), (t1, r1): (f64, f64)| r0 + (T_60F - t0) / (t1 - t0) * (r1 - r0);
        for (name, a, b, own) in [
            // 10.1021/je700300y; checked against 10.1016/j.tca.2004.11.015.
            ("Methanol", (288.15, 795.98), (293.15, 791.28), false),
            ("Ethanol", (288.15, 793.73), (293.15, 789.47), false),
            // 10.1016/j.tca.2004.11.015
            ("Monoethanolamine", (287.15, 1020.84), (289.15, 1019.26), true),
            // 10.1021/je030120x
            ("Methyl diethanolamine", (288.148, 1044.5), (293.147, 1041.604), true),
            // 10.1016/j.fluid.2014.04.002
            ("Propylene glycol", (288.15, 1039.871), (293.15, 1036.247), true),
            // D180: 10.1016/j.jct.2008.09.018
            ("Ethylene glycol", (288.14, 1116.86), (290.64, 1115.12), true),
            // 10.1021/je700672f
            ("Diethylene glycol", (288.15, 1120.65), (293.15, 1117.05), true),
            // 10.1016/j.jct.2015.05.024
            ("Triethylene glycol", (288.15, 1127.43), (293.15, 1123.56), true),
        ] {
            let c = Database::builtin().find(name).unwrap();
            let (rho, source) = ideal_liquid_density_60f(c).unwrap();
            let e = rho / at(a, b) - 1.0;
            assert_eq!(source == "COSTALD", own, "{name}: {source}");
            assert!(e.abs() < if own { 5e-3 } else { 1e-6 }, "{name}: {rho} {e:+.2e}");
        }
    }

    #[test]
    fn every_compound_of_the_database_has_one() {
        for c in Database::builtin().compounds() {
            let (rho, source) = ideal_liquid_density_60f(c).unwrap();
            assert!((60.0..1600.0).contains(&rho), "{}: {rho} ({source})", c.name);
        }
    }
}
