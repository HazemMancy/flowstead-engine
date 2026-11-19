//! Hydrate formation, structures I and II (THERMO-DESIGN 9 "Hydrate design", owner's rulings D97, D98, D99; task
//! M4-4).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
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
//! - **Inhibitors** (the hydrophilic set of D93) are refused until M4-7 (I1).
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

/// [MSR88]'s reference temperature, K.
pub const T0: f64 = 273.15;
/// Pa per atm: [MSR88]'s Langmuir constants are per atm (Eq. 4).
const ATM: f64 = 101_325.0;
const R_GAS: f64 = fs_numerics::consts::R;
/// Scan steps of the solvers: K, and ln P.
const SCAN_DT: f64 = 2.0;
const SCAN_DLN: f64 = 0.2;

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
    /// warning, hydrocarbon liquid), [`SH_WARNING`], [`MSR88_RANGE_NOTE`], [`QUADRUPLE_NOTE`].
    pub notes: Vec<String>,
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
}

/// The state at (T, P): the saturated gas's fugacities (atm) and `ln a_w`, with the water side's notes.
struct State {
    f_atm: Vec<f64>,
    ln_a_w: f64,
    notes: Vec<String>,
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
    let mut formers = Vec::new();
    let mut sh = false;
    for (i, c) in pkg.set.iter().enumerate() {
        if z[i] <= 0.0 || pkg.eos.constants(i).water {
            continue;
        }
        if HYDROPHILIC.iter().any(|h| h.eq_ignore_ascii_case(&c.name)) {
            return Err(FlashError::Refused {
                reason: format!(
                    "hydrate formation refused: {} is a hydrate inhibitor; its effect needs the water-inhibitor k_ij \
                     (task M4-7), and no correlation is used in its place",
                    c.name
                ),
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
    })
}

impl Ctx<'_> {
    /// The saturated gas at (T, P) against the reference of `t`.
    fn state(&self, t: f64, p: f64) -> Result<State, FlashError> {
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
        Ok(State { f_atm, ln_a_w, notes })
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
        props.delta_mu_rt(WaterReference::at(t), t, p) - (st.ln_a_w + stab)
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
        Ok(HydrateResult {
            t,
            p,
            structure: s,
            water_reference: WaterReference::at(t),
            ln_a_w: st.ln_a_w,
            occupancies,
            other,
            residual: self.residual(s, t, p, &st),
            notes,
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
        if a == T0.next_down() && b == T0 {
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
pub fn hydrate_t(
    pkg: &CubicPackage,
    p: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
) -> Result<HydrateResult, FlashError> {
    if !(p.is_finite() && p > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "pressure",
            value: p,
        });
    }
    let c = context(pkg, z, handling, opts)?;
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

/// Hydrate formation pressure at `t` (K) of the feed `z` (as [`hydrate_t`]); the lower pressure of sI and sII is
/// reported, the other in `other`.
pub fn hydrate_p(
    pkg: &CubicPackage,
    t: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &HydrateOptions,
) -> Result<HydrateResult, FlashError> {
    if !(t.is_finite() && t > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    let c = context(pkg, z, handling, opts)?;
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
