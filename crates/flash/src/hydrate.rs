//! Hydrate formation, structures I and II (THERMO-DESIGN 9 "Hydrate design", owner's rulings D97, D98, D99; task
//! M4-4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Model H1: van der Waals and Platteeuw [VP59] with the parameter set of Munck, Skjold-Jorgensen and Rasmussen,
//! Chem. Eng. Sci. 43 (1988) 2661 [MSR88], as one set (transcription: `validation/literature/hydrate/HYDRATE-NOTES.md`).
//! [MSR88] Eq. 9, with `T0 = 273.15 K` and `Tbar = (T + T0) / 2` (its Eq. 8):
//!
//! ```text
//! dmu0/(R T0) - int_T0^T (dH0 + dCp (T - T0)) / (R T^2) dT + dV P / (R Tbar) = ln a_w - sum_m nu_m ln(1 - sum_j Y_mj)
//! Y_mj = C_mj f_j / (1 + sum_k C_mk f_k),   C_mj = (A_mj / T) exp(B_mj / T),   A in K/atm, f in atm (Eq. 4)
//! ```
//!
//! The residual is `r = left - right`: negative where the hydrate is stable (its water chemical potential below the
//! water reference's), zero on the formation line; `r` rises with T and falls with P.
//!
//! - **The water side (D97):** the gas is the feed's dry gas saturated with water at (T, P) (free water present, an
//!   incipient amount, as [`crate::water_content`]). Above 0 C against liquid water: `ln a_w = ln(f_w / f_w^pure
//!   liquid)` of that state (rigorous: the EOS aqueous phase, dissolved gas counted, W1); `a_w = 1` in free-water mode.
//!   Below 0 C, [MSR88]'s ice reference, with the gas saturated against ice (`ln a_w = 0`, ice is pure).
//! - **The [MSR88] misprint (D98):** dmu0(ice) = dmu0(liquid); only dCp(ice) = 0.
//! - **Gas fugacities** from the saturated gas by the EOS (PR with the database k_ij); [MSR88] fitted with SRK.
//! - **Structures:** sI and sII; the one with the higher formation T at given P (lower P at given T) is reported. sH
//!   is not modelled: a proposed sH former in the feed is a non-former, with the D99 warning.
//! - **Methanol (task M4-13, D132):** given as the methanol mass fraction of the free-water phase (methanol + water
//!   basis, dissolved gas excluded; [`HydrateOptions::methanol_mass_fraction`]). The gas is the dry gas in equilibrium
//!   with an incipient aqueous solution of that methanol / water ratio (with its water and methanol vapour, so
//!   methanol's loss to the gas is computed by the EOS); `ln a_w` is the solution's; rigorous mode only. The
//!   reference is the liquid solution at every T ([MSR88]'s liquid-water branch below 0 C too); where [MSR88]'s ice
//!   is more stable the result carries [`METHANOL_ICE_NOTE`]. **Refused** in [`hydrate_t`] and [`hydrate_p`]
//!   ([`METHANOL_REFUSAL`], owner's ruling D132 R2-Q1 (a)): against Ng and Robinson 1985 (V051) the D130 methanol /
//!   water k_ij gives too high a water activity. The solve runs only in the report-only entry points (V051, tests).
//! - **Other inhibitors** (the rest of the hydrophilic set of D93) are refused, each with what is missing
//!   ([`inhibitor_refusal`]). Salts are not modelled.
//! - **The branch change at 0 C:** the liquid and ice references differ there by `(dV_liq - dV_ice) P / (R T0) -
//!   ln a_w` (small, positive). Where the hydrate is stable against ice at 0 C but not against liquid water, the
//!   formation temperature is 0 C itself (the quadruple point), reported with [`QUADRUPLE_NOTE`].

use crate::FlashError;
use crate::free_water::{HYDROPHILIC, WaterHandling, flash_pt_water};
use crate::water_dew::{DewBasis, WaterDewOptions, saturated_feed};
use fs_numerics::{RootTol, brent, math};
use fs_thermo::{CubicPackage, RootChoice, ThermoModel};

/// The note of every hydrate result (D97).
pub const FREE_WATER_PRESENT_NOTE: &str = "assumes free water present";
/// The warning with a proposed sH former in the feed (wording ruled, D99).
pub const SH_WARNING: &str = "sH formers may be present; hydrate temperature may be underpredicted";
/// The note of a formation temperature at the quadruple point (provisional wording, D122: final when hydrates enter
/// the contract; so are the refusal texts).
pub const QUADRUPLE_NOTE: &str = "formation temperature at 0 C: the hydrate is stable against ice below 0 C but not \
                                  against liquid water above it (the ice / liquid water branch change of [MSR88])";

/// The note of a methanol result where [MSR88]'s ice is more stable than the solution (owner's ruling D132 Q2;
/// provisional wording until hydrates enter the contract).
pub const METHANOL_ICE_NOTE: &str =
    "the aqueous solution is below its freezing point ([MSR88]); ice may form and concentrate the methanol";
/// Methanol stays refused (owner's ruling D132 R2-Q1 (a); wording as proposed, provisional until hydrates enter the
/// contract): V051 against Ng and Robinson 1985 failed, the cause being the water activity of the D130 k_ij.
pub const METHANOL_REFUSAL: &str = "hydrate formation refused: methanol's water activity is not validated: the \
                                    methanol / water k_ij (D130, fitted to bubble P) gives a water activity \
                                    coefficient 3 to 5 % high, and against Ng and Robinson 1985 the hydrate T is up \
                                    to 3.2 K warm at 20 wt % (D132)";
/// The warning of every methanol result (owner's ruling D132 R2-Q2; provisional wording as the rest).
pub const METHANOL_HC_KIJ_WARNING: &str = "methanol / hydrocarbon k_ij are 0 (no source): methanol's loss to the gas \
                                           and its solubility in a hydrocarbon or acid-gas liquid are not validated \
                                           (D132)";

/// [MSR88]'s reference temperature, K.
pub const T0: f64 = 273.15;
/// Pa per atm: [MSR88]'s Langmuir constants are per atm (Eq. 4).
const ATM: f64 = 101_325.0;
const R_GAS: f64 = fs_numerics::consts::R;
/// Scan steps of the solvers: K, and ln P.
const SCAN_DT: f64 = 2.0;
const SCAN_DLN: f64 = 0.2;
/// The methanol solution's saturation solve: tolerance in ln f, and steps (outer and inner).
const SOLUTION_TOL: f64 = 1e-12;
const SOLUTION_ITER: usize = 200;
const CAS_METHANOL: &str = "67-56-1";

/// sH formers, by name (D128): every large guest of Sloan and Koh, Clathrate Hydrates of Natural Gases, 3rd ed. (2008),
/// Table 2.7, p. 83 ("Structure H size ratios ... in both the small cavities"; sH with a help gas such as methane).
/// Database synonyms beside the table's names (isopentane, neohexane). Neopentane (2,2-dimethylpropane) is not in
/// Table 2.7 but forms sH with methane: Sloan and Koh p. 423, methane + neopentane, LW-H(sH)-V-LHC, 276.6-292.8 K
/// (Tohidi et al. 1997a); added by the owner's ruling (D130). In the database now: isopentane, neopentane,
/// methylcyclopentane, methylcyclohexane; the rest are listed for when they enter it.
const SH_FORMERS: &[&str] = &[
    "2-Methylbutane",
    "Isopentane",
    "2,2-Dimethylpropane",
    "Neopentane",
    "2,2-Dimethylbutane",
    "Neohexane",
    "2,3-Dimethylbutane",
    "2,2,3-Trimethylbutane",
    "2,2-Dimethylpentane",
    "3,3-Dimethylpentane",
    "Methylcyclopentane",
    "Ethylcyclopentane",
    "Methylcyclohexane",
    "cis-1,2-Dimethylcyclohexane",
    "1,1-Dimethylcyclohexane",
    "Ethylcyclohexane",
    "Cycloheptane",
    "Cyclooctane",
    "Adamantane",
    "Hexamethylethane",
    "Cycloheptene",
    "cis-Cyclooctene",
    "Bicyclo[2,2,2]oct-2-ene",
    "2,3-Dimethyl-2-butene",
    "2,3-Dimethyl-1-butene",
    "3,3-Dimethyl-1-butene",
    "3,3-Dimethyl-1-butyne",
    "2-Adamantanone",
    "Hexachloroethane",
    "Tetramethylsilane",
    "tert-Butylmethylether",
    "Isoamyl alcohol",
];

/// [MSR88]'s fitted data range (p. 2665-2666: "between 0 and 500 atm (even higher for N2)", "between 250 and 305 K").
pub const MSR88_T_MIN: f64 = 250.0;
pub const MSR88_T_MAX: f64 = 305.0;
pub const MSR88_P_MAX: f64 = 500.0 * ATM;
/// The note of a result outside [MSR88]'s fitted data range (owner's ruling D122; provisional wording, D128).
pub const MSR88_RANGE_NOTE: &str = "outside the [MSR88] fitted data range (250 to 305 K, 0 to 500 atm; Munck et al. 1988 \
                                    p. 2665-2666): extrapolated";

/// Hydrate structure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Structure {
    SI,
    SII,
}

impl Structure {
    pub const ALL: [Structure; 2] = [Structure::SI, Structure::SII];

    pub fn label(self) -> &'static str {
        match self {
            Self::SI => "sI",
            Self::SII => "sII",
        }
    }

    /// [MSR88]'s Table 1 and Table 3 for this structure (with the D98 correction).
    pub fn props(self) -> &'static StructureProps {
        match self {
            Self::SI => &MSR88_SI,
            Self::SII => &MSR88_SII,
        }
    }
}

/// The water phase the hydrate is in equilibrium with.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WaterReference {
    /// Liquid water (T at or above 0 C).
    Liquid,
    /// Ice (T below 0 C).
    Ice,
}

impl WaterReference {
    pub fn at(t: f64) -> Self {
        if t < T0 { Self::Ice } else { Self::Liquid }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Liquid => "liquid water",
            Self::Ice => "ice",
        }
    }
}

/// The reference properties of one structure: [MSR88] Table 1 (cavities per water molecule) and Table 3 (J/mol,
/// m3/mol, J/(mol K)), against liquid water and against ice.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StructureProps {
    /// Small and large cavities per water molecule.
    pub nu: [f64; 2],
    pub dmu0_liq: f64,
    pub dh0_liq: f64,
    pub dv_liq: f64,
    pub dcp_liq: f64,
    /// D98: dmu0(ice) = dmu0(liquid), not the footnote's zero.
    pub dmu0_ice: f64,
    pub dh0_ice: f64,
    pub dv_ice: f64,
}

/// [MSR88] structure I.
pub const MSR88_SI: StructureProps = StructureProps {
    nu: [2.0 / 46.0, 6.0 / 46.0],
    dmu0_liq: 1264.0,
    dh0_liq: -4858.0,
    dv_liq: 4.6e-6,
    dcp_liq: 39.16,
    dmu0_ice: 1264.0,
    dh0_ice: 1151.0,
    dv_ice: 3.0e-6,
};

/// [MSR88] structure II.
pub const MSR88_SII: StructureProps = StructureProps {
    nu: [16.0 / 136.0, 8.0 / 136.0],
    dmu0_liq: 883.0,
    dh0_liq: -5201.0,
    dv_liq: 5.0e-6,
    dcp_liq: 39.16,
    dmu0_ice: 883.0,
    dh0_ice: 808.0,
    dv_ice: 3.4e-6,
};

impl StructureProps {
    /// `(mu_w^beta - mu_w^ref) / RT` of pure water (the left side of [MSR88] Eq. 9 without `ln a_w`), `t` K, `p` Pa.
    pub fn delta_mu_rt(&self, reference: WaterReference, t: f64, p: f64) -> f64 {
        let (dmu, dh, dcp, dv) = match reference {
            WaterReference::Liquid => (self.dmu0_liq, self.dh0_liq, self.dcp_liq, self.dv_liq),
            WaterReference::Ice => (self.dmu0_ice, self.dh0_ice, 0.0, self.dv_ice),
        };
        let integral = dh / R_GAS * (1.0 / T0 - 1.0 / t) + dcp / R_GAS * (math::ln(t / T0) + T0 / t - 1.0);
        let t_bar = 0.5 * (t + T0);
        dmu / (R_GAS * T0) - integral + dv * p / (R_GAS * t_bar)
    }
}

/// [MSR88] Table 6: Langmuir constants by CAS number and structure: `[A_small, B_small, A_large, B_large]`, A in
/// K/atm (the table's A x 1e3 divided by 1e3), B in K. A zero A: the former does not enter that cavity.
const LANGMUIR: &[(&str, &str, Structure, [f64; 4])] = &[
    (
        "Methane",
        "74-82-8",
        Structure::SI,
        [0.7228e-3, 3187.0, 23.35e-3, 2653.0],
    ),
    (
        "Methane",
        "74-82-8",
        Structure::SII,
        [0.2207e-3, 3453.0, 100.0e-3, 1916.0],
    ),
    ("Ethane", "74-84-0", Structure::SI, [0.0, 0.0, 3.039e-3, 3861.0]),
    ("Ethane", "74-84-0", Structure::SII, [0.0, 0.0, 240.0e-3, 2967.0]),
    ("Propane", "74-98-6", Structure::SII, [0.0, 0.0, 5.455e-3, 4638.0]),
    ("Isobutane", "75-28-5", Structure::SII, [0.0, 0.0, 189.3e-3, 3800.0]),
    ("N-butane", "106-97-8", Structure::SII, [0.0, 0.0, 30.51e-3, 3699.0]),
    (
        "Nitrogen",
        "7727-37-9",
        Structure::SI,
        [1.617e-3, 2905.0, 6.078e-3, 2431.0],
    ),
    (
        "Nitrogen",
        "7727-37-9",
        Structure::SII,
        [0.1742e-3, 3082.0, 18.00e-3, 1728.0],
    ),
    (
        "Carbon dioxide",
        "124-38-9",
        Structure::SI,
        [0.2474e-3, 3410.0, 42.46e-3, 2813.0],
    ),
    (
        "Carbon dioxide",
        "124-38-9",
        Structure::SII,
        [0.0845e-3, 3615.0, 851.0e-3, 2025.0],
    ),
    (
        "Hydrogen sulfide",
        "7783-06-4",
        Structure::SI,
        [0.0250e-3, 4568.0, 16.34e-3, 3737.0],
    ),
    (
        "Hydrogen sulfide",
        "7783-06-4",
        Structure::SII,
        [0.0298e-3, 4878.0, 87.2e-3, 2633.0],
    ),
];

/// Limits and tolerances of the hydrate solvers.
#[derive(Debug, Clone, PartialEq)]
pub struct HydrateOptions {
    /// Temperature range searched, K (owner's ruling, D122: 200 to 320 K).
    pub t_min: f64,
    pub t_max: f64,
    /// Pressure range searched, Pa (owner's ruling, D122: 1 kPa to 100 MPa).
    pub p_min: f64,
    pub p_max: f64,
    /// Tolerances: K for T, absolute in ln P.
    pub t_tol: f64,
    pub ln_tol: f64,
    /// The water-saturation solve (and its flash options).
    pub water: WaterDewOptions,
    /// Methanol's mass fraction in the free-water phase, methanol + water basis (dissolved gas excluded), in (0, 1);
    /// rigorous mode only (D132). `None`: methanol in the feed is refused.
    pub methanol_mass_fraction: Option<f64>,
}

impl Default for HydrateOptions {
    fn default() -> Self {
        Self {
            t_min: 200.0,
            t_max: 320.0,
            p_min: 1e3,
            p_max: 1e8,
            t_tol: 1e-10,
            ln_tol: 1e-12,
            water: WaterDewOptions::default(),
            methanol_mass_fraction: None,
        }
    }
}

/// Cage occupancy of one former.
#[derive(Debug, Clone, PartialEq)]
pub struct Occupancy {
    /// Component index and database name.
    pub component: usize,
    pub name: String,
    /// Fraction of the small and of the large cavities it fills.
    pub small: f64,
    pub large: f64,
}

/// A hydrate formation point.
#[derive(Debug, Clone, PartialEq)]
pub struct HydrateResult {
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    /// The stable structure: the higher formation T at P (lower P at T).
    pub structure: Structure,
    /// What the hydrate is in equilibrium with: liquid water (T at or above 0 C) or ice.
    pub water_reference: WaterReference,
    /// `ln a_w` of the water side (0 against ice and in free-water mode).
    pub ln_a_w: f64,
    /// Every former in the feed, with its occupancies in `structure`.
    pub occupancies: Vec<Occupancy>,
    /// The other structure's formation T (at P) or P (at T), where one exists in range.
    pub other: Option<(Structure, f64)>,
    /// `r` of the reported structure at the result (`(mu_w^beta - mu_w^H) / RT` minus `(mu_w^beta - mu_w^ref) /
    /// RT`; 0 on the line, except at the quadruple point).
    pub residual: f64,
    /// The engine's notes: [`FREE_WATER_PRESENT_NOTE`] first, then the water side's (free-water note, sour
    /// warning, hydrocarbon liquid), [`SH_WARNING`], [`MSR88_RANGE_NOTE`], [`QUADRUPLE_NOTE`],
    /// [`METHANOL_ICE_NOTE`].
    pub notes: Vec<String>,
    /// With methanol: its split between the aqueous solution and the gas at the result.
    pub methanol: Option<MethanolSplit>,
}

/// Methanol at a hydrate result (D132): mole fractions in the aqueous solution and in the gas (the first, largest-Z
/// phase; every non-aqueous phase has the same fugacities), their ratio `K = y / x`, and the gas's water fraction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MethanolSplit {
    pub x_aqueous: f64,
    pub y_gas: f64,
    pub k: f64,
    pub y_water: f64,
}

/// Methanol in the feed: component indices and the aqueous solution's methanol / water mole ratio.
#[derive(Debug, Clone, Copy)]
struct Methanol {
    m: usize,
    w: usize,
    ratio: f64,
}

/// The refusal of a hydrophilic compound other than methanol (owner's ruling D132 Q4; provisional wording until
/// hydrates enter the contract).
pub fn inhibitor_refusal(name: &str) -> String {
    let why = match name.to_ascii_lowercase().as_str() {
        "ethylene glycol" | "diethylene glycol" | "triethylene glycol" | "diethanolamine" => {
            "it is not modelled: no critical constants (Tc, Pc, omega) in the database and no water-pair data \
             (Chouireb 2018 SI)"
        }
        "ethanol" | "monoethanolamine" | "methyl diethanolamine" => {
            "its water k_ij is below the D130 standard (D131), so its effect on the water activity is not validated"
        }
        "sulfolane" => "its water k_ij failed the out-of-sample test (D130); k = 0",
        "propylene glycol" => "no water-pair data (D130)",
        "ammonia" => "no water-pair k_ij",
        _ => "its effect on the water activity is not validated",
    };
    format!("hydrate formation refused: {name} is a hydrate inhibitor; {why}")
}

/// One former of the feed: component index, name, Langmuir constants per structure.
#[derive(Debug, Clone)]
struct Former {
    i: usize,
    name: String,
    c: [Option<[f64; 4]>; 2],
}

struct Ctx<'a> {
    pkg: &'a CubicPackage,
    dry: Vec<f64>,
    handling: WaterHandling,
    opts: &'a HydrateOptions,
    formers: Vec<Former>,
    notes: Vec<String>,
    methanol: Option<Methanol>,
}

/// The state at (T, P): the saturated gas's fugacities (atm) and `ln a_w`, with the water side's notes.
struct State {
    f_atm: Vec<f64>,
    ln_a_w: f64,
    notes: Vec<String>,
    methanol: Option<MethanolSplit>,
}

fn s_index(s: Structure) -> usize {
    match s {
        Structure::SI => 0,
        Structure::SII => 1,
    }
}

fn context<'a>(
    pkg: &'a CubicPackage,
    z: &[f64],
    handling: WaterHandling,
    opts: &'a HydrateOptions,
    report_only: bool,
) -> Result<Ctx<'a>, FlashError> {
    let n = pkg.eos.n_components();
    if z.len() != n || pkg.set.len() != n {
        return Err(FlashError::InvalidInput {
            what: "composition length",
            value: z.len() as f64,
        });
    }
    if !z.iter().all(|v| v.is_finite() && *v >= 0.0) {
        return Err(FlashError::InvalidInput {
            what: "mole fraction",
            value: z
                .iter()
                .copied()
                .find(|v| !(v.is_finite() && *v >= 0.0))
                .unwrap_or(f64::NAN),
        });
    }
    if !(0..n).any(|i| pkg.eos.constants(i).water) {
        return Err(FlashError::Refused {
            reason: "hydrate formation: water is not in the component set".into(),
        });
    }
    let w = (0..n).find(|&i| pkg.eos.constants(i).water).unwrap_or(0);
    let m_idx = pkg.set.iter().position(|c| c.cas == CAS_METHANOL);
    let methanol = match opts.methanol_mass_fraction {
        None => None,
        Some(wf) => {
            if !(wf.is_finite() && wf > 0.0 && wf < 1.0) {
                return Err(FlashError::InvalidInput {
                    what: "methanol mass fraction",
                    value: wf,
                });
            }
            let Some(m) = m_idx else {
                return Err(FlashError::Refused {
                    reason: "hydrate formation: methanol_mass_fraction is set but methanol is not in the component set"
                        .into(),
                });
            };
            let (mw_m, mw_w) = (
                pkg.set.get(m).map_or(f64::NAN, |c| c.molar_mass.value),
                pkg.set.get(w).map_or(f64::NAN, |c| c.molar_mass.value),
            );
            Some(Methanol {
                m,
                w,
                ratio: (wf / mw_m) / ((1.0 - wf) / mw_w),
            })
        }
    };
    if (methanol.is_some() || m_idx.is_some_and(|m| z[m] > 0.0)) && handling == WaterHandling::FreeWater {
        return Err(FlashError::Refused {
            reason: "hydrate formation refused in free-water mode: methanol makes the aqueous phase a solution \
                     (a_w < 1); use the rigorous flash"
                .into(),
        });
    }
    if (methanol.is_some() || m_idx.is_some_and(|m| z[m] > 0.0)) && !report_only {
        return Err(FlashError::Refused {
            reason: METHANOL_REFUSAL.into(),
        });
    }
    let mut formers = Vec::new();
    let mut sh = false;
    for (i, c) in pkg.set.iter().enumerate() {
        if z[i] <= 0.0 || pkg.eos.constants(i).water {
            continue;
        }
        if Some(i) == m_idx {
            if methanol.is_none() {
                return Err(FlashError::Refused {
                    reason: "hydrate formation refused: methanol is in the feed but its concentration is not given; \
                             set HydrateOptions::methanol_mass_fraction (the methanol mass fraction of the free-water \
                             phase, methanol + water basis)"
                        .into(),
                });
            }
            continue;
        }
        if HYDROPHILIC.iter().any(|h| h.eq_ignore_ascii_case(&c.name)) {
            return Err(FlashError::Refused {
                reason: inhibitor_refusal(&c.name),
            });
        }
        sh |= SH_FORMERS.iter().any(|h| h.eq_ignore_ascii_case(&c.name));
        let mut k = [None, None];
        for (_, cas, s, abc) in LANGMUIR {
            if *cas == c.cas {
                k[s_index(*s)] = Some(*abc);
            }
        }
        if k.iter().any(Option::is_some) {
            formers.push(Former {
                i,
                name: c.name.to_string(),
                c: k,
            });
        }
    }
    if formers.is_empty() {
        return Err(FlashError::Refused {
            reason: "hydrate formation: no hydrate former of [MSR88] in the feed (methane, ethane, propane, \
                     isobutane, n-butane, nitrogen, carbon dioxide, hydrogen sulfide)"
                .into(),
        });
    }
    let mut notes = vec![FREE_WATER_PRESENT_NOTE.to_string()];
    if sh {
        notes.push(SH_WARNING.to_string());
    }
    Ok(Ctx {
        pkg,
        dry: z.to_vec(),
        handling,
        opts,
        formers,
        notes,
        methanol,
    })
}

impl Ctx<'_> {
    /// The water reference at `t`: with methanol the liquid solution at every T (D132), else [`WaterReference::at`].
    fn reference(&self, t: f64) -> WaterReference {
        if self.methanol.is_some() {
            WaterReference::Liquid
        } else {
            WaterReference::at(t)
        }
    }

    /// The saturated gas at (T, P) against the reference of `t`.
    fn state(&self, t: f64, p: f64) -> Result<State, FlashError> {
        if let Some(m) = self.methanol {
            return self.solution_state(m, t, p);
        }
        let reference = WaterReference::at(t);
        let basis = match reference {
            WaterReference::Liquid => DewBasis::Liquid,
            WaterReference::Ice => DewBasis::Ice,
        };
        let (z, w, solve_notes) = saturated_feed(self.pkg, t, p, &self.dry, self.handling, basis, &self.opts.water)?;
        let fl = flash_pt_water(self.pkg, t, p, &z, &self.opts.water.flash, self.handling)?;
        // The gas: the first (largest-Z) phase; every non-aqueous phase has the same fugacities.
        let Some(gas) = fl.phases.first() else {
            return Err(FlashError::Refused {
                reason: "hydrate formation: the flash of the saturated gas returned no phase".into(),
            });
        };
        let ln_p = math::ln(p);
        let f_atm: Vec<f64> = (0..z.len())
            .map(|j| {
                if gas.x[j] > 0.0 {
                    math::exp(math::ln(gas.x[j]) + gas.eval.ln_phi[j] + ln_p) / ATM
                } else {
                    0.0
                }
            })
            .collect();
        let ln_a_w = match (reference, self.handling) {
            (WaterReference::Ice, _) | (WaterReference::Liquid, WaterHandling::FreeWater) => 0.0,
            (WaterReference::Liquid, WaterHandling::Rigorous) => {
                let model: &dyn ThermoModel = &self.pkg.eos;
                let mut xw = vec![0.0; z.len()];
                xw[w] = 1.0;
                let ln_phi_pure = model.eval(t, p, &xw, RootChoice::Liquid)?.ln_phi[w];
                math::ln(gas.x[w]) + gas.eval.ln_phi[w] - ln_phi_pure
            }
        };
        // The water side's notes, without the dew / frost-point notes of the saturation solve.
        let notes = solve_notes
            .into_iter()
            .filter(|n| {
                n != crate::water_dew::FROST_NOTE
                    && n != crate::water_dew::SUBCOOLED_NOTE
                    && !n.starts_with(crate::water_dew::EOS_BASIS_NOTE)
            })
            .collect();
        Ok(State {
            f_atm,
            ln_a_w,
            notes,
            methanol: None,
        })
    }

    /// With methanol (D132): the dry gas in equilibrium with an incipient aqueous solution of the given methanol /
    /// water ratio. Successive substitution on the gas's water and methanol fractions: the gas (water and methanol
    /// added to the dry gas) is flashed; the solution's dissolved gas follows from the gas's fugacities (`x_i = f_i /
    /// (P phi_i^aq)`), and its water and methanol share the rest at the ratio; the gas's water and methanol fractions
    /// are scaled by the solution's fugacity over the gas's until both agree to [`SOLUTION_TOL`] in ln f.
    fn solution_state(&self, mt: Methanol, t: f64, p: f64) -> Result<State, FlashError> {
        let model: &dyn ThermoModel = &self.pkg.eos;
        let n = self.dry.len();
        let (w, m) = (mt.w, mt.m);
        let mut d = self.dry.clone();
        d[w] = 0.0;
        d[m] = 0.0;
        let s: f64 = d.iter().sum();
        if !(s > 0.0) {
            return Err(FlashError::InvalidInput {
                what: "dry gas: sum of the non-water, non-methanol mole fractions",
                value: s,
            });
        }
        let wet = |yw: f64, ym: f64| -> Vec<f64> {
            let mut z: Vec<f64> = d.iter().map(|v| v / s * (1.0 - yw - ym)).collect();
            z[w] = yw;
            z[m] = ym;
            z
        };
        let mut x = vec![0.0; n];
        x[w] = 1.0 / (1.0 + mt.ratio);
        x[m] = mt.ratio / (1.0 + mt.ratio);
        let aq0 = model.eval(t, p, &x, RootChoice::Liquid)?;
        // Start: the ideal gas over the solution.
        let mut yw = (x[w] * math::exp(aq0.ln_phi[w])).min(0.3);
        let mut ym = (x[m] * math::exp(aq0.ln_phi[m])).min(0.3);
        let ln_p = math::ln(p);
        for _ in 0..SOLUTION_ITER {
            let z = wet(yw, ym);
            let fl = flash_pt_water(self.pkg, t, p, &z, &self.opts.water.flash, WaterHandling::Rigorous)?;
            let Some(gas) = fl.phases.first() else {
                return Err(FlashError::Refused {
                    reason: "hydrate formation: the flash of the saturated gas returned no phase".into(),
                });
            };
            // ln (f_i / P) of the gas.
            let lf: Vec<f64> = (0..n)
                .map(|j| {
                    if gas.x[j] > 0.0 {
                        math::ln(gas.x[j]) + gas.eval.ln_phi[j]
                    } else {
                        f64::NEG_INFINITY
                    }
                })
                .collect();
            let mut aq = model.eval(t, p, &x, RootChoice::Liquid)?;
            for _ in 0..SOLUTION_ITER {
                let mut nx = vec![0.0; n];
                for j in 0..n {
                    if j != w && j != m && d[j] > 0.0 {
                        nx[j] = math::exp(lf[j] - aq.ln_phi[j]);
                    }
                }
                let rest = 1.0 - nx.iter().sum::<f64>();
                if !(rest > 0.5) {
                    return Err(FlashError::Refused {
                        reason: format!(
                            "hydrate formation: the methanol solution at {t} K, {p} Pa would hold more dissolved gas \
                             than water and methanol"
                        ),
                    });
                }
                nx[w] = rest / (1.0 + mt.ratio);
                nx[m] = rest * mt.ratio / (1.0 + mt.ratio);
                let dx = nx.iter().zip(&x).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
                x = nx;
                aq = model.eval(t, p, &x, RootChoice::Liquid)?;
                if dx < 1e-15 {
                    break;
                }
            }
            let dw = math::ln(x[w]) + aq.ln_phi[w] - lf[w];
            let dm = math::ln(x[m]) + aq.ln_phi[m] - lf[m];
            if dw.abs() < SOLUTION_TOL && dm.abs() < SOLUTION_TOL {
                let mut xw = vec![0.0; n];
                xw[w] = 1.0;
                let ln_phi_pure = model.eval(t, p, &xw, RootChoice::Liquid)?.ln_phi[w];
                let f_atm = (0..n)
                    .map(|j| {
                        if gas.x[j] > 0.0 {
                            math::exp(lf[j] + ln_p) / ATM
                        } else {
                            0.0
                        }
                    })
                    .collect();
                let mut notes = vec![METHANOL_HC_KIJ_WARNING.to_string()];
                if fl.phases.iter().filter(|ph| ph.x[w] < 0.5).count() > 1 {
                    notes.push(crate::water_dew::HC_LIQUID_NOTE.to_string());
                }
                for nt in &fl.notes {
                    if !notes.contains(nt) {
                        notes.push(nt.clone());
                    }
                }
                return Ok(State {
                    f_atm,
                    ln_a_w: math::ln(x[w]) + aq.ln_phi[w] - ln_phi_pure,
                    notes,
                    methanol: Some(MethanolSplit {
                        x_aqueous: x[m],
                        y_gas: gas.x[m],
                        k: gas.x[m] / x[m],
                        y_water: gas.x[w],
                    }),
                });
            }
            yw *= math::exp(dw);
            ym *= math::exp(dm);
            if !(yw + ym < 0.9) {
                return Err(FlashError::Refused {
                    reason: format!(
                        "hydrate formation: no gas in equilibrium with the methanol solution at {t} K, {p} Pa (water \
                         and methanol above 90 % of the gas)"
                    ),
                });
            }
        }
        Err(FlashError::NotConverged {
            what: "gas saturated with the methanol solution",
            iterations: SOLUTION_ITER as u32,
        })
    }

    /// Occupancies `Y_mj` of each former in structure `s` (small, large) at `t` and the fugacities, and `sum_k C_mk
    /// f_k` of each cavity.
    fn occupancies(&self, s: Structure, t: f64, f_atm: &[f64]) -> (Vec<[f64; 2]>, [f64; 2]) {
        let cf: Vec<[f64; 2]> = self
            .formers
            .iter()
            .map(|fm| match fm.c[s_index(s)] {
                Some([a1, b1, a2, b2]) => [
                    a1 / t * math::exp(b1 / t) * f_atm[fm.i],
                    a2 / t * math::exp(b2 / t) * f_atm[fm.i],
                ],
                None => [0.0, 0.0],
            })
            .collect();
        let sum = [
            cf.iter().map(|c| c[0]).sum::<f64>(),
            cf.iter().map(|c| c[1]).sum::<f64>(),
        ];
        (
            cf.iter()
                .map(|c| [c[0] / (1.0 + sum[0]), c[1] / (1.0 + sum[1])])
                .collect(),
            sum,
        )
    }

    /// `r` of structure `s` at (T, P) from the state.
    fn residual(&self, s: Structure, t: f64, p: f64, st: &State) -> f64 {
        let props = s.props();
        let (_, sum) = self.occupancies(s, t, &st.f_atm);
        // -ln(1 - sum_j Y_mj) = ln(1 + sum_k C_mk f_k), free of cancellation at high occupancy.
        let stab = props.nu[0] * math::ln(1.0 + sum[0]) + props.nu[1] * math::ln(1.0 + sum[1]);
        props.delta_mu_rt(self.reference(t), t, p) - (st.ln_a_w + stab)
    }

    fn result(
        &self,
        s: Structure,
        t: f64,
        p: f64,
        other: Option<(Structure, f64)>,
    ) -> Result<HydrateResult, FlashError> {
        let st = self.state(t, p)?;
        let (y, _) = self.occupancies(s, t, &st.f_atm);
        let occupancies = self
            .formers
            .iter()
            .zip(y)
            .map(|(fm, v)| Occupancy {
                component: fm.i,
                name: fm.name.clone(),
                small: v[0],
                large: v[1],
            })
            .collect();
        let mut notes = self.notes.clone();
        if !(MSR88_T_MIN..=MSR88_T_MAX).contains(&t) || p > MSR88_P_MAX {
            notes.push(MSR88_RANGE_NOTE.to_string());
        }
        for n in &st.notes {
            if !notes.contains(n) {
                notes.push(n.clone());
            }
        }
        if self.methanol.is_some() && t < T0 {
            let props = s.props();
            if props.delta_mu_rt(WaterReference::Ice, t, p)
                > props.delta_mu_rt(WaterReference::Liquid, t, p) - st.ln_a_w
            {
                notes.push(METHANOL_ICE_NOTE.to_string());
            }
        }
        Ok(HydrateResult {
            t,
            p,
            structure: s,
            water_reference: self.reference(t),
            ln_a_w: st.ln_a_w,
            occupancies,
            other,
            residual: self.residual(s, t, p, &st),
            notes,
            methanol: st.methanol,
        })
    }

    /// The formation temperature of structure `s` at `p`, with `true` at the quadruple point; `Ok(None)` where none
    /// lies in range. Scanned up from `t_min` in steps of [`SCAN_DT`] (grid points at 0 C on both sides): the first
    /// change from stable (`r <= 0`) to not, then Brent inside it. A state that fails breaks the bracket.
    fn t_of(&self, s: Structure, p: f64) -> Result<Option<(f64, bool)>, FlashError> {
        let o = self.opts;
        let r = |t: f64| -> Result<f64, FlashError> { Ok(self.residual(s, t, p, &self.state(t, p)?)) };
        let mut grid = Vec::new();
        let mut t = o.t_min;
        while t < o.t_max {
            if t < T0 && t + SCAN_DT >= T0 && T0 < o.t_max {
                grid.extend([t, T0.next_down()]);
                t = T0;
                continue;
            }
            grid.push(t);
            t += SCAN_DT;
        }
        grid.push(o.t_max);
        let Some((a, b)) = scan(r, &grid, |ra, rb| ra <= 0.0 && rb > 0.0)? else {
            return Ok(None);
        };
        #[allow(clippy::float_cmp, reason = "the grid holds these two values exactly")]
        if self.methanol.is_none() && a == T0.next_down() && b == T0 {
            return Ok(Some((T0, true)));
        }
        root(r, a, b, o.t_tol, "hydrate formation temperature").map(|t| Some((t, false)))
    }

    /// The formation pressure of structure `s` at `t`; `Ok(None)` where none lies in range. Scanned up from `p_min`
    /// in steps of [`SCAN_DLN`] in ln P: the first change from not stable (`r > 0`) to stable (the lowest formation
    /// pressure; at high pressure the volume term can make the hydrate unstable again), then Brent.
    fn p_of(&self, s: Structure, t: f64) -> Result<Option<f64>, FlashError> {
        let o = self.opts;
        let r = |lp: f64| -> Result<f64, FlashError> {
            let p = math::exp(lp);
            Ok(self.residual(s, t, p, &self.state(t, p)?))
        };
        let (lo, hi) = (math::ln(o.p_min), math::ln(o.p_max));
        let n = ((hi - lo) / SCAN_DLN).ceil().max(1.0) as usize;
        let grid: Vec<f64> = (0..=n).map(|k| (lo + SCAN_DLN * k as f64).min(hi)).collect();
        let Some((a, b)) = scan(r, &grid, |ra, rb| ra > 0.0 && rb <= 0.0)? else {
            return Ok(None);
        };
        root(r, a, b, o.ln_tol, "hydrate formation pressure").map(|lp| Some(math::exp(lp)))
    }

    fn has_former(&self, s: Structure) -> bool {
        self.formers.iter().any(|f| f.c[s_index(s)].is_some())
    }
}

/// The first neighbours `(a, b)` of `grid` (walked in order) where `crossing(f(a), f(b))`. A point where `f` fails
/// is skipped and breaks the pair; if every point fails, the last error.
fn scan<F>(f: F, grid: &[f64], crossing: impl Fn(f64, f64) -> bool) -> Result<Option<(f64, f64)>, FlashError>
where
    F: Fn(f64) -> Result<f64, FlashError>,
{
    let mut prev: Option<(f64, f64)> = None;
    let mut any = false;
    let mut last_err = None;
    for &x in grid {
        match f(x) {
            Ok(fx) => {
                any = true;
                if let Some((a, fa)) = prev
                    && crossing(fa, fx)
                {
                    return Ok(Some((a, x)));
                }
                prev = Some((x, fx));
            }
            Err(e) => {
                prev = None;
                last_err = Some(e);
            }
        }
    }
    match (any, last_err) {
        (false, Some(e)) => Err(e),
        _ => Ok(None),
    }
}

/// Brent on `[a, b]`.
fn root<F>(f: F, a: f64, b: f64, tol: f64, what: &'static str) -> Result<f64, FlashError>
where
    F: Fn(f64) -> Result<f64, FlashError>,
{
    brent(f, a, b, RootTol::x(0.0, tol), 200)
        .map(|x| x.x)
        .map_err(|e| match e {
            fs_numerics::RootError::Function { error: Some(e), .. } => e,
            _ => FlashError::NotConverged { what, iterations: 200 },
        })
}

/// Hydrate formation temperature at `p` (Pa) of the feed `z` (water entry ignored: the gas is taken saturated with
/// water, free water present). sI and sII are solved; the higher temperature is reported, the other in `other`.
/// Methanol is refused ([`METHANOL_REFUSAL`], D132).
pub fn hydrate_t(
    pkg: &CubicPackage,
    p: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
) -> Result<HydrateResult, FlashError> {
    formation_t(pkg, p, z, handling, opts, false)
}

/// Hydrate formation pressure at `t` (K) of the feed `z` (as [`hydrate_t`]); the lower pressure of sI and sII is
/// reported, the other in `other`. Methanol is refused ([`METHANOL_REFUSAL`], D132).
pub fn hydrate_p(
    pkg: &CubicPackage,
    t: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
) -> Result<HydrateResult, FlashError> {
    formation_p(pkg, t, z, handling, opts, false)
}

/// [`hydrate_t`] with methanol's refusal lifted: for the report-only validation case V051 and the tests only (owner's
/// ruling D132 R2-Q1 (a)), never for results shown to a user. Every methanol result carries
/// [`METHANOL_HC_KIJ_WARNING`].
#[doc(hidden)]
pub fn hydrate_t_report_only(
    pkg: &CubicPackage,
    p: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
) -> Result<HydrateResult, FlashError> {
    formation_t(pkg, p, z, handling, opts, true)
}

/// [`hydrate_p`] with methanol's refusal lifted, as [`hydrate_t_report_only`].
#[doc(hidden)]
pub fn hydrate_p_report_only(
    pkg: &CubicPackage,
    t: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
) -> Result<HydrateResult, FlashError> {
    formation_p(pkg, t, z, handling, opts, true)
}

fn formation_t(
    pkg: &CubicPackage,
    p: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
    report_only: bool,
) -> Result<HydrateResult, FlashError> {
    if !(p.is_finite() && p > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "pressure",
            value: p,
        });
    }
    let c = context(pkg, z, handling, opts, report_only)?;
    let mut found: Vec<(Structure, f64, bool)> = Vec::new();
    for s in Structure::ALL {
        if c.has_former(s)
            && let Some((t, q)) = c.t_of(s, p)?
        {
            found.push((s, t, q));
        }
    }
    found.sort_by(|a, b| b.1.total_cmp(&a.1));
    let Some(&(s, t, quadruple)) = found.first() else {
        return Err(FlashError::SpecNotReachable {
            spec: "hydrate formation temperature",
            value: p,
            reason: format!(
                "no sI or sII hydrate forms between {} and {} K at this pressure",
                opts.t_min, opts.t_max
            ),
        });
    };
    let other = found.get(1).map(|o| (o.0, o.1));
    let mut r = c.result(s, t, p, other)?;
    if quadruple {
        r.notes.push(QUADRUPLE_NOTE.to_string());
    }
    Ok(r)
}

fn formation_p(
    pkg: &CubicPackage,
    t: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
    report_only: bool,
) -> Result<HydrateResult, FlashError> {
    if !(t.is_finite() && t > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    let c = context(pkg, z, handling, opts, report_only)?;
    let mut found: Vec<(Structure, f64)> = Vec::new();
    for s in Structure::ALL {
        if c.has_former(s)
            && let Some(p) = c.p_of(s, t)?
        {
            found.push((s, p));
        }
    }
    found.sort_by(|a, b| a.1.total_cmp(&b.1));
    let Some(&(s, p)) = found.first() else {
        return Err(FlashError::SpecNotReachable {
            spec: "hydrate formation pressure",
            value: t,
            reason: format!(
                "no sI or sII hydrate forms between {:e} and {:e} Pa at this temperature",
                opts.p_min, opts.p_max
            ),
        });
    };
    let other = found.get(1).copied();
    c.result(s, t, p, other)
}
