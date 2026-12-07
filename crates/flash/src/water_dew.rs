//! Water dew point, frost point and saturated water content (THERMO-DESIGN 9 "Water dew point", D95; task M4-3,
//! D111).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! One residual `f(T, P, z)` per basis, against the vapour of the current state: positive where no aqueous phase
//! (or ice) can form, zero at the dew (frost) point, negative past it.
//! - **Liquid water, rigorous (W1):** `f = tm` of the aqueous trial *minimised* from (nearly) pure water against the
//!   vapour's tangent plane (every phase of the state shares it), so dissolved CO2 and H2S count.
//! - **Liquid water, free water (D93):** `f = 1 - y_w phi_w^V P / f_w`, `f_w` of pure liquid water from the same EOS.
//!   The free-water flash's refusals and its sour warning carry over.
//! - **Ice Ih (B2):** `f = 1 - y_w phi_w^V P / f_ice`, `f_ice = A p_subl(T) phi_sat(T) exp(int_{p_subl}^{P} v_ice dp /
//!   RT)` with p_subl from IAPWS R14-08(2011) Eq. 6, v_ice from IAPWS R10-06(2009) Eq. 1 and Table 2, phi_sat of
//!   pure water vapour at (T, p_subl) from the engine's EOS. Owner's ruling (D112): ice is on the EOS liquid's basis,
//!   so the constant `A` makes `f_ice` equal the EOS liquid water's fugacity at the triple point (273.16 K,
//!   611.657 Pa); below it the IAPWS shape is kept. The EOS's own water P_sat error near 0 C is stated in a note.
//!
//! The current state, in order: the feed as one phase (a gas); the EOS's non-aqueous two-phase split (a hydrocarbon
//! liquid present); the full flash with the water handling, where `f = -(aqueous amount)` below the dew point. The
//! first two continue smoothly (metastably) through the dew point; each root is confirmed by a flash on its stable
//! side before it is accepted (D111).
//!
//! Roots by Brent in T, ln P or ln y_w, bracketed outward from the Raoult estimate `y_w P = P_sat,w(T)` (IAPWS-IF97
//! Region 4, the database's water vapour pressure).

use crate::FlashError;
use crate::free_water::{WaterHandling, flash_pt_water};
use crate::pt::{FlashOptions, PtFlash, flash_pt, pure_saturation};
use crate::stability::{StabilityOptions, TrialOutcome, TrialStart, stability};
use fs_numerics::{RootError, RootTol, brent, math};
use fs_thermo::{CubicPackage, RootChoice, ThermoModel};

/// B1 note, a dew point below 0 C (D95).
pub const SUBCOOLED_NOTE: &str =
    "below 0 C: dew point against metastable subcooled liquid water; ice or hydrate forms first";
/// B2 note (D95).
pub const FROST_NOTE: &str = "frost point against ice Ih; hydrates may form first (step 5)";
/// Start of the note on the EOS basis near 0 C (D112); the note goes on to give the EOS's water P_sat error.
pub const EOS_BASIS_NOTE: &str = "ice anchored to the EOS liquid water at 273.16 K (owner's ruling D112); near 0 C both dew points carry the EOS's \
     water vapour pressure error";

/// Note of a dew point with a hydrocarbon liquid present.
pub const HC_LIQUID_NOTE: &str = "water dew point from vapour plus hydrocarbon liquid";

/// Triple point of water (IAPWS R14-08 and R10-06), K and Pa.
const T_TRIPLE: f64 = 273.16;
const P_TRIPLE: f64 = 611.657;
/// 0 C, K.
const T_ZERO_C: f64 = 273.15;
/// Lowest temperature of R14-08 Eq. 6, K.
const T_SUBL_MIN: f64 = 50.0;
/// Molar gas constant, J/(mol K): the engine's.
const R_GAS: f64 = fs_numerics::consts::R;
/// Trial phases are aqueous when their water mole fraction is above this (THERMO-DESIGN 9 labelling, D91).
const AQUEOUS: f64 = 0.5;
/// Distance of the stable-side check flash from a solution: K, and in ln P or ln y.
const STABLE_DT: f64 = 1e-3;
const STABLE_DLN: f64 = 1e-4;
/// Grid step in ln P of the scan for every water dew pressure (owner's ruling D115).
const SCAN_DLN: f64 = 0.2;
/// Intervals of Simpson's rule for the Poynting integral of v_ice (v_ice changes by 0.2 % up to 20 MPa).
const SIMPSON: usize = 40;

/// What a dew point is against.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DewBasis {
    /// Liquid water (B1: metastable subcooled liquid below 0 C).
    Liquid,
    /// Ice Ih (B2).
    Ice,
}

/// Limits and tolerances of the water dew-point solvers.
#[derive(Debug, Clone, PartialEq)]
pub struct WaterDewOptions {
    /// Temperature range searched, K.
    pub t_min: f64,
    pub t_max: f64,
    /// Pressure range searched, Pa.
    pub p_min: f64,
    pub p_max: f64,
    /// Smallest water mole fraction searched.
    pub y_min: f64,
    /// Tolerances: K for T; absolute in ln P and ln y.
    pub t_tol: f64,
    pub ln_tol: f64,
    pub flash: FlashOptions,
    /// The gas the water content's standard volume is of.
    pub content_basis: ContentBasis,
}

impl Default for WaterDewOptions {
    fn default() -> Self {
        Self {
            t_min: 150.0,
            t_max: 640.0,
            p_min: 1e3,
            p_max: 1e8,
            y_min: 1e-12,
            t_tol: 1e-9,
            ln_tol: 1e-12,
            flash: FlashOptions::default(),
            content_basis: ContentBasis::WetGas,
        }
    }
}

/// One dew or frost point.
#[derive(Debug, Clone, PartialEq)]
pub struct WaterDew {
    pub basis: DewBasis,
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    /// The notes of the result (B1 / B2 notes, the flash's notes such as the free-water note and sour warning).
    pub notes: Vec<String>,
}

/// The dew point against liquid water, and beside it below 0 C the frost point against ice Ih (D95 B1 + B2).
#[derive(Debug, Clone, PartialEq)]
pub struct WaterDewResult {
    pub dew: WaterDew,
    pub frost: Option<WaterDew>,
    /// Other water dew points at the same specification (water dew pressure only: the saturated content can pass
    /// through a minimum with pressure, so free water exists only between two dew pressures). `dew` is the lowest
    /// pressure (owner's ruling, D115); these follow by increasing pressure.
    pub others: Vec<WaterDew>,
}

/// A named standard reference condition for a gas volume (D95: every output names its reference).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StandardReference {
    pub name: &'static str,
    /// K, Pa.
    pub t: f64,
    pub p: f64,
}

/// ISO 13443: 15 C, 101.325 kPa.
pub const ISO_13443: StandardReference = StandardReference {
    name: "15 C, 101.325 kPa (ISO 13443)",
    t: 288.15,
    p: 101_325.0,
};
/// Normal conditions, 0 C and 101.325 kPa (DIN 1343): the reference of mg/Nm3. The molar volume is the ideal gas's,
/// `R T / P` with the engine's R, exactly (no HYSYS constants, D119, D121).
pub const NORMAL_DIN_1343: StandardReference = StandardReference {
    name: "normal conditions, 0 C and 101.325 kPa (DIN 1343)",
    t: 273.15,
    p: 101_325.0,
};
/// 60 F, 14.696 psia (1 psi = 6894.757293168361 Pa exactly).
pub const STD_60F: StandardReference = StandardReference {
    name: "60 F, 14.696 psia",
    t: 273.15 + (60.0 - 32.0) * 5.0 / 9.0,
    p: 14.696 * 6_894.757_293_168_361,
};

/// Which gas the standard volume of a water content is of (owner's ruling D112: labelled; the default, the wet gas,
/// is the one that reproduces HYSYS's water content, decided by the R15 readout, D119).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ContentBasis {
    /// Per standard volume of the saturated (wet) gas: `y` mol water per mol gas.
    #[default]
    WetGas,
    /// Per standard volume of the dry gas: `y / (1 - y)` mol water per mol dry gas.
    DryGas,
}

impl ContentBasis {
    pub fn label(self) -> &'static str {
        match self {
            Self::WetGas => "per standard volume of the wet (saturated) gas",
            Self::DryGas => "per standard volume of the dry gas",
        }
    }
}

/// A saturated water content.
#[derive(Debug, Clone, PartialEq)]
pub struct WaterContent {
    pub basis: DewBasis,
    /// Water mole fraction of the saturated gas.
    pub y: f64,
    /// Which gas `mg_per_sm3` and `lb_per_mmscf` are per standard volume of.
    pub content_basis: ContentBasis,
    /// mg of water per standard m3 at `mg_reference`, on `content_basis`.
    pub mg_per_sm3: f64,
    pub mg_reference: StandardReference,
    /// lb of water per million standard cubic feet at `lb_reference`, on `content_basis`.
    pub lb_per_mmscf: f64,
    pub lb_reference: StandardReference,
    /// mg of water per normal m3 at `nm_reference`, on `content_basis` (D121).
    pub mg_per_nm3: f64,
    pub nm_reference: StandardReference,
    pub notes: Vec<String>,
}

/// The saturated water content against liquid water, and beside it below 0 C against ice Ih.
#[derive(Debug, Clone, PartialEq)]
pub struct WaterContentResult {
    pub liquid: WaterContent,
    pub ice: Option<WaterContent>,
}

/// IAPWS R14-08(2011) Eq. 6: the sublimation pressure of ice Ih, Pa, valid 50 to 273.16 K.
pub fn sublimation_pressure(t: f64) -> f64 {
    const A: [f64; 3] = [-0.212_144_006e2, 0.273_203_819e2, -0.610_598_130e1];
    const B: [f64; 3] = [0.333_333_333e-2, 0.120_666_667e1, 0.170_333_333e1];
    let th = t / T_TRIPLE;
    let s: f64 = A.iter().zip(&B).map(|(a, b)| a * math::pow(th, *b)).sum();
    P_TRIPLE * math::exp(s / th)
}

/// R10-06(2009) Table 2: g0k, J/kg.
const G0K: [f64; 5] = [
    -0.632_020_233_335_886e6,
    0.655_022_213_658_955,
    -0.189_369_929_326_131e-7,
    0.339_746_123_271_053e-14,
    -0.556_464_869_058_991e-21,
];
/// R10-06(2009) Table 2: t2 and r2k (J/kg), complex.
const T2: (f64, f64) = (0.337_315_741_065_416, 0.335_449_415_919_309);
const R2K: [(f64, f64); 3] = [
    (-0.725_974_574_329_220e2, -0.781_008_427_112_870e2),
    (-0.557_107_698_030_123e-4, 0.464_578_634_580_806e-4),
    (0.234_801_409_215_913e-10, -0.285_651_142_904_972e-10),
];
/// R10-06 p0, Pa.
const P0_ICE: f64 = 101_325.0;

fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// Principal complex logarithm.
fn cln(z: (f64, f64)) -> (f64, f64) {
    let (re, im) = z;
    let pi = core::f64::consts::PI;
    let arg = if re > 0.0 {
        math::atan(im / re)
    } else if re < 0.0 {
        math::atan(im / re) + if im >= 0.0 { pi } else { -pi }
    } else if im >= 0.0 {
        0.5 * pi
    } else {
        -0.5 * pi
    };
    (0.5 * math::ln(re * re + im * im), arg)
}

/// IAPWS R10-06(2009) Eq. 1 with Table 2: the specific volume of ice Ih, `v = (dg/dp)_T`, m3/kg.
pub fn ice_specific_volume(t: f64, p: f64) -> f64 {
    let tau = t / T_TRIPLE;
    let dp = (p - P0_ICE) / P_TRIPLE;
    let mut g0p = 0.0;
    let mut pw = 1.0;
    for (k, g) in G0K.iter().enumerate().skip(1) {
        g0p += k as f64 * g * pw;
        pw *= dp;
    }
    let r2p = cmul(R2K[1], (1.0, 0.0));
    let r2p = (r2p.0 + 2.0 * R2K[2].0 * dp, r2p.1 + 2.0 * R2K[2].1 * dp);
    // (t - tau) ln(t - tau) + (t + tau) ln(t + tau) - 2 t ln t - tau^2 / t
    let (tr, ti) = T2;
    let a = cmul((tr - tau, ti), cln((tr - tau, ti)));
    let b = cmul((tr + tau, ti), cln((tr + tau, ti)));
    let c = cmul((2.0 * tr, 2.0 * ti), cln((tr, ti)));
    let n2 = tr * tr + ti * ti;
    let d = (tau * tau * tr / n2, -tau * tau * ti / n2);
    let br = (a.0 + b.0 - c.0 - d.0, a.1 + b.1 - c.1 - d.1);
    (g0p + T_TRIPLE * cmul(r2p, br).0) / P_TRIPLE
}

/// `ln f_ice(T, P)` of IAPWS, Pa: the Poynting integral by Simpson's rule; `mw` in g/mol. On the EOS basis add
/// [`Ctx::ln_ice_anchor`].
fn ln_f_ice(model: &dyn ThermoModel, w: usize, t: f64, p: f64, mw: f64) -> Result<f64, FlashError> {
    if !(T_SUBL_MIN..=T_TRIPLE).contains(&t) {
        return Err(FlashError::InvalidInput {
            what: "temperature of the ice fugacity, K (IAPWS R14-08 Eq. 6: 50 to 273.16 K)",
            value: t,
        });
    }
    let ps = sublimation_pressure(t);
    let mut xw = vec![0.0; model.n_components()];
    xw[w] = 1.0;
    let ln_phi_sat = model.eval(t, ps, &xw, RootChoice::Vapour)?.ln_phi[w];
    let h = (p - ps) / SIMPSON as f64;
    let mut s = 0.0;
    for k in 0..=SIMPSON {
        let wt = if k == 0 || k == SIMPSON {
            1.0
        } else if k % 2 == 1 {
            4.0
        } else {
            2.0
        };
        s += wt * ice_specific_volume(t, ps + h * k as f64);
    }
    // m3/kg * Pa * kg/mol = J/mol.
    let int_v = s * h / 3.0 * mw * 1e-3;
    Ok(math::ln(ps) + ln_phi_sat + int_v / (R_GAS * t))
}

/// The current state the residual is taken against.
#[derive(Debug, Clone, PartialEq)]
enum Reference {
    /// The feed as one phase (a gas).
    Feed,
    /// The non-aqueous two-phase split (vapour and hydrocarbon liquid) of the EOS, from these K-values.
    Split(Vec<f64>),
    /// The flash of the feed with the water handling, aqueous phase included.
    Flash,
}

struct Ctx<'a> {
    pkg: &'a CubicPackage,
    handling: WaterHandling,
    opts: &'a WaterDewOptions,
    w: usize,
    /// g/mol.
    mw: f64,
    /// `ln A` of the ice fugacity (D112): `ln f_L,EOS(Tt, pt) - ln f_ice,IAPWS(Tt, pt)`.
    ln_ice_anchor: f64,
    /// The note on the EOS basis near 0 C, with the EOS's water P_sat error at 273.16 K.
    eos_note: String,
}

impl Ctx<'_> {
    fn model(&self) -> &dyn ThermoModel {
        &self.pkg.eos
    }

    fn flash(&self, t: f64, p: f64, z: &[f64]) -> Result<PtFlash, FlashError> {
        flash_pt_water(self.pkg, t, p, z, &self.opts.flash, self.handling)
    }

    /// Amount of aqueous phase in the flash: the free-water phase, or a liquid-like EOS phase (any but the first,
    /// largest-Z one, D91) with x_w above 0.5. A water-rich vapour is not aqueous.
    fn aqueous(&self, fl: &PtFlash) -> f64 {
        fl.phases
            .iter()
            .enumerate()
            .filter(|(k, ph)| fl.free_water == Some(*k) || (*k > 0 && ph.x[self.w] > AQUEOUS))
            .map(|(_, ph)| ph.fraction)
            .sum()
    }

    /// The non-aqueous phases of a flash (every phase but the aqueous ones), as K-values of the first two: the
    /// warm start of [`Reference::Split`]. `None` with fewer than two.
    fn split_k(&self, fl: &PtFlash) -> Option<Vec<f64>> {
        let non: Vec<&[f64]> = fl
            .phases
            .iter()
            .enumerate()
            .filter(|(k, ph)| fl.free_water != Some(*k) && !(*k > 0 && ph.x[self.w] > AQUEOUS))
            .map(|(_, ph)| ph.x.as_slice())
            .collect();
        let [v, l, ..] = non.as_slice() else {
            return None;
        };
        Some(
            v.iter()
                .zip(l.iter())
                .map(|(a, b)| if *a > 0.0 && *b > 0.0 { a / b } else { 1.0 })
                .collect(),
        )
    }

    /// The residual of `basis` at `(t, p, z)` against the current state of `mode`:
    /// - [`Reference::Feed`]: the feed itself, one phase on its minimum-Gibbs root (a gas: smooth through the dew
    ///   point, continued as a metastable vapour past it);
    /// - [`Reference::Split`]: the vapour of the EOS's two-phase non-aqueous split (warm-started from the given
    ///   K-values; the same continuation with a hydrocarbon liquid present); refused if that flash gives an aqueous
    ///   phase;
    /// - [`Reference::Flash`]: the flashed state: `-(aqueous amount)` with an aqueous phase, otherwise its first
    ///   (largest-Z, vapour) phase.
    fn residual(&self, basis: DewBasis, mode: &Reference, t: f64, p: f64, z: &[f64]) -> Result<f64, FlashError> {
        let model = self.model();
        match mode {
            Reference::Feed => {
                let s: f64 = z.iter().sum();
                let x: Vec<f64> = z.iter().map(|v| v / s).collect();
                let ev = model.eval(t, p, &x, RootChoice::MinGibbs)?;
                self.phase_residual(basis, t, p, &x, &ev.ln_phi)
            }
            Reference::Split(k) => {
                let o = FlashOptions {
                    max_phases: 2,
                    k_start: Some(k.clone()),
                    ..self.opts.flash.clone()
                };
                let fl = flash_pt(model, t, p, z, &o)?;
                if self.aqueous(&fl) > 0.0 {
                    return Err(FlashError::Refused {
                        reason: format!(
                            "water dew point: the non-aqueous split gave an aqueous phase at {t} K, {p} Pa"
                        ),
                    });
                }
                let v = &fl.phases[0];
                self.phase_residual(basis, t, p, &v.x, &v.eval.ln_phi)
            }
            Reference::Flash => {
                let fl = self.flash(t, p, z)?;
                let aq = self.aqueous(&fl);
                if aq > 0.0 {
                    return match basis {
                        DewBasis::Liquid => Ok(-aq),
                        // Past the liquid dew point, so past the frost point too (ice is the more stable).
                        DewBasis::Ice => Ok(-aq - 1.0),
                    };
                }
                let Some(v) = fl.phases.first() else {
                    return Err(FlashError::Refused {
                        reason: "water dew point: the flash returned no phase".into(),
                    });
                };
                self.phase_residual(basis, t, p, &v.x, &v.eval.ln_phi)
            }
        }
    }

    /// The residual against the tangent plane of the phase `x` (with `ln phi`) of the current state.
    fn phase_residual(&self, basis: DewBasis, t: f64, p: f64, x: &[f64], ln_phi: &[f64]) -> Result<f64, FlashError> {
        let model = self.model();
        let w = self.w;
        match (basis, self.handling) {
            (DewBasis::Liquid, WaterHandling::FreeWater) => {
                let mut xw = vec![0.0; model.n_components()];
                xw[w] = 1.0;
                let ln_phi_pure = model.eval(t, p, &xw, RootChoice::Liquid)?.ln_phi[w];
                Ok(1.0 - math::exp(math::ln(x[w]) + ln_phi[w] - ln_phi_pure))
            }
            (DewBasis::Liquid, WaterHandling::Rigorous) => {
                // The aqueous trial, minimised from nearly pure water (the multiphase trials' 0.999 / 0.001 form).
                let rest = 1.0 - x[w];
                let start: Vec<f64> = (0..model.n_components())
                    .map(|j| {
                        if j == w {
                            0.999
                        } else if rest > 0.0 {
                            0.001 * x[j] / rest
                        } else {
                            0.0
                        }
                    })
                    .collect();
                let o = StabilityOptions {
                    extra_trials: vec![start],
                    standard_trials: false,
                    ..self.opts.flash.stability.clone()
                };
                let a = stability(model, t, p, x, &o)?;
                let Some(tr) = a.trials.iter().find(|tr| tr.start == TrialStart::Supplied(0)) else {
                    return Err(FlashError::NotConverged {
                        what: "water dew point: aqueous trial not run",
                        iterations: 0,
                    });
                };
                let s: f64 = tr.w.iter().sum();
                match tr.outcome {
                    TrialOutcome::Converged if s > 0.0 && tr.w[w] / s > AQUEOUS => Ok(tr.tm),
                    TrialOutcome::Converged => Err(FlashError::Refused {
                        reason: format!(
                            "water dew point: the water trial converged to a non-aqueous phase (x_w {:.4}) at {t} \
                             K, {p} Pa",
                            tr.w[w] / s
                        ),
                    }),
                    // No aqueous stationary point: never read as a dew point (it would be a false root).
                    TrialOutcome::Trivial => Err(FlashError::Refused {
                        reason: format!(
                            "water dew point: the water trial reached the trivial solution at {t} K, {p} Pa (no \
                             aqueous stationary point)"
                        ),
                    }),
                    TrialOutcome::NotConverged => Err(FlashError::NotConverged {
                        what: "water dew point: aqueous trial",
                        iterations: (tr.ss_iterations + tr.newton_iterations) as u32,
                    }),
                }
            }
            (DewBasis::Ice, _) => {
                let ln_fv = math::ln(x[w]) + ln_phi[w] + math::ln(p);
                Ok(1.0 - math::exp(ln_fv - ln_f_ice(model, w, t, p, self.mw)? - self.ln_ice_anchor))
            }
        }
    }

    /// Solves `basis` in the variable `x` (`state(x)` gives T, P, z) against the current state: the feed first,
    /// then the non-aqueous split, then the full flash. Each root is checked by a flash on its stable side,
    /// `stable_dx` from it: one non-aqueous phase confirms the feed; no aqueous phase confirms the split; otherwise
    /// the next reference is tried, and with the full flash an aqueous phase on the stable side is an error.
    /// Returns the root and the notes: the basis note, then the stable-side flash's notes.
    #[allow(clippy::too_many_arguments, reason = "one private solver for three specifications")]
    fn solve<S>(
        &self,
        basis: DewBasis,
        state: S,
        x0: f64,
        step: f64,
        (lo, hi): (f64, f64),
        rising: bool,
        tol: f64,
        stable_dx: f64,
        what: &'static str,
    ) -> Result<(f64, Vec<String>), FlashError>
    where
        S: Fn(f64) -> (f64, f64, Vec<f64>),
    {
        let mut last = None;
        // The warm start of the split: from the first flash that shows one, else from the flash at the estimate.
        let mut k_split = {
            let (t, p, z) = state(x0.clamp(lo, hi));
            self.flash(t, p, &z).ok().and_then(|fl| self.split_k(&fl))
        };
        let mut modes = vec![Reference::Feed];
        while let Some(mode) = modes.pop() {
            let next = match &mode {
                Reference::Feed => k_split.clone().map_or(Reference::Flash, Reference::Split),
                _ => Reference::Flash,
            };
            if mode != Reference::Flash {
                modes.push(next);
            }
            let root = bracket_root(
                |x| {
                    let (t, p, z) = state(x);
                    self.residual(basis, &mode, t, p, &z)
                },
                x0,
                step,
                lo,
                hi,
                rising,
                tol,
                what,
            );
            let x = match root {
                Ok(x) => x,
                Err(e) => {
                    last = Some(e);
                    continue;
                }
            };
            let xs = if rising { x + stable_dx } else { x - stable_dx };
            let (t, p, z) = state(xs);
            let fl = self.flash(t, p, &z)?;
            let aqueous = self.aqueous(&fl) > 0.0;
            // The feed is not the current state there (a hydrocarbon liquid forms), or the split's root is not
            // confirmed: re-solve with the next reference.
            let confirmed = match mode {
                Reference::Feed => !aqueous && fl.phases.len() == 1,
                Reference::Split(_) => !aqueous,
                Reference::Flash => true,
            };
            if !confirmed {
                if k_split.is_none() {
                    k_split = self.split_k(&fl);
                    if let (Some(k), Some(m)) = (&k_split, modes.last_mut()) {
                        *m = Reference::Split(k.clone());
                    }
                }
                continue;
            }
            if aqueous {
                return Err(FlashError::Refused {
                    reason: format!(
                        "{what}: the flash on the stable side of the solution ({t} K, {p} Pa) holds an aqueous phase"
                    ),
                });
            }
            let mut notes = Vec::new();
            match basis {
                DewBasis::Liquid if state(x).0 < T_ZERO_C => {
                    notes.push(SUBCOOLED_NOTE.to_string());
                    notes.push(self.eos_note.clone());
                }
                DewBasis::Ice => {
                    notes.push(FROST_NOTE.to_string());
                    notes.push(self.eos_note.clone());
                }
                DewBasis::Liquid => {}
            }
            if fl.phases.len() > 1 {
                notes.push(HC_LIQUID_NOTE.to_string());
            }
            for n in fl.notes {
                if !notes.contains(&n) {
                    notes.push(n);
                }
            }
            return Ok((x, notes));
        }
        Err(last.unwrap_or(FlashError::NotConverged { what, iterations: 0 }))
    }

    /// Raoult estimate of P_sat,w(T), Pa (IF97 Region 4, extrapolated outside its range: an estimate only).
    fn psat(&self, t: f64) -> Option<f64> {
        let vp = self.pkg.set.get(self.w)?.vapour_pressure.as_ref()?;
        let p = vp.value.psat(t);
        p.is_finite().then_some(p)
    }

    /// Owner's ruling D115: the intervals of ln P (within `range`) at temperature `t` where the flash changes
    /// between dry (no aqueous phase) and wet, on a grid of [`SCAN_DLN`] in ln P: `(lo, hi, rising)`, `rising` when
    /// the state is wet below and dry above (the residual rises with ln P). A flash that fails is left out; a free-
    /// water refusal where pure liquid water cannot exist counts as dry. Pairs closer than one grid step can be
    /// missed (the solve from the Raoult estimate still runs).
    fn wet_intervals(&self, t: f64, z: &[f64], (lo, hi): (f64, f64)) -> Vec<(f64, f64, bool)> {
        let n = ((hi - lo) / SCAN_DLN).ceil().max(1.0) as usize;
        let mut prev: Option<(f64, bool)> = None;
        let mut out = Vec::new();
        for k in 0..=n {
            let lp = (lo + (hi - lo) * k as f64 / n as f64).min(hi);
            let wet = match self.flash(t, math::exp(lp), z) {
                Ok(fl) => self.aqueous(&fl) > 0.0,
                Err(FlashError::Refused { .. }) if self.handling == WaterHandling::FreeWater => false,
                Err(_) => continue,
            };
            if let Some((lq, was_wet)) = prev
                && was_wet != wet
            {
                out.push((lq, lp, was_wet));
            }
            prev = Some((lp, wet));
        }
        out
    }

    /// The reason when no water dew pressure exists at `t`: the smallest saturated water content of the dry gas on
    /// the scan grid, against the feed's water mole fraction `y`.
    fn no_dew_pressure_reason(&self, t: f64, z: &[f64], y: f64) -> String {
        let (lo, hi) = (math::ln(self.opts.p_min), math::ln(self.opts.p_max));
        let n = ((hi - lo) / SCAN_DLN).ceil().max(1.0) as usize;
        let mut min: Option<(f64, f64)> = None;
        for k in 0..=n {
            let p = math::exp((lo + (hi - lo) * k as f64 / n as f64).min(hi));
            if let Ok(c) = water_content(self.pkg, t, p, z, self.handling, self.opts)
                && min.is_none_or(|(m, _)| c.liquid.y < m)
            {
                min = Some((c.liquid.y, p));
            }
        }
        match min {
            Some((m, p)) => format!(
                "no water dew pressure at {t} K between {:e} and {:e} Pa: the saturated water content of the dry gas \
                 is at least {m:.6e} (smallest near {p:.3e} Pa), above the feed's water mole fraction {y:.6e}",
                self.opts.p_min, self.opts.p_max
            ),
            None => format!(
                "no water dew pressure at {t} K between {:e} and {:e} Pa: no aqueous phase forms at any pressure \
                 scanned",
                self.opts.p_min, self.opts.p_max
            ),
        }
    }

    fn tsat(&self, p: f64) -> Option<f64> {
        let vp = self.pkg.set.get(self.w)?.vapour_pressure.as_ref()?;
        let t = vp.value.tsat(p);
        t.is_finite().then_some(t)
    }
}

/// The root of `f` in `[lo, hi]`, bracketed outward from `x0` with steps `step`, `2 step`, `4 step`, ... `rising`:
/// `f` increases with `x` (negative below the root).
#[allow(clippy::too_many_arguments, reason = "one private helper for three specifications")]
fn bracket_root<F>(
    mut f: F,
    x0: f64,
    step: f64,
    lo: f64,
    hi: f64,
    rising: bool,
    tol: f64,
    what: &'static str,
) -> Result<f64, FlashError>
where
    F: FnMut(f64) -> Result<f64, FlashError>,
{
    let x0 = x0.clamp(lo, hi);
    let f0 = f(x0)?;
    if f0 == 0.0 {
        return Ok(x0);
    }
    // Walk toward the root: up when f is on the "below the root" side.
    let up = (f0 < 0.0) == rising;
    let (mut a, mut fa) = (x0, f0);
    let mut d = step;
    loop {
        let b = if up { (a + d).min(hi) } else { (a - d).max(lo) };
        #[allow(clippy::float_cmp, reason = "the walk stops exactly at a bound")]
        let stuck = b == a;
        if stuck {
            return Err(FlashError::SpecNotReachable {
                spec: what,
                value: a,
                reason: format!("no sign change of the residual up to the end of the search range ({a})"),
            });
        }
        let fb = f(b)?;
        if fb == 0.0 {
            return Ok(b);
        }
        if (fb < 0.0) != (fa < 0.0) {
            let (l, h) = if a < b { (a, b) } else { (b, a) };
            return brent(&mut f, l, h, RootTol::x(0.0, tol), 200)
                .map(|r| r.x)
                .map_err(|e| match e {
                    RootError::Function { error: Some(e), .. } => e,
                    _ => FlashError::NotConverged { what, iterations: 200 },
                });
        }
        a = b;
        fa = fb;
        d *= 2.0;
    }
}

fn context<'a>(
    pkg: &'a CubicPackage,
    z: &[f64],
    handling: WaterHandling,
    opts: &'a WaterDewOptions,
) -> Result<Ctx<'a>, FlashError> {
    let n = pkg.eos.n_components();
    if z.len() != n || pkg.set.len() != n {
        return Err(FlashError::InvalidInput {
            what: "composition length",
            value: z.len() as f64,
        });
    }
    let w = (0..n)
        .find(|&i| pkg.eos.constants(i).water)
        .ok_or_else(|| FlashError::Refused {
            reason: "water dew point: water is not in the component set".into(),
        })?;
    let mw = pkg.set.get(w).map(|c| c.molar_mass.value).unwrap_or(f64::NAN);
    // D112: ice anchored to the EOS liquid at the triple point.
    let model: &dyn ThermoModel = &pkg.eos;
    let mut xw = vec![0.0; n];
    xw[w] = 1.0;
    let ln_f_liq = math::ln(P_TRIPLE) + model.eval(T_TRIPLE, P_TRIPLE, &xw, RootChoice::Liquid)?.ln_phi[w];
    let ln_ice_anchor = ln_f_liq - ln_f_ice(model, w, T_TRIPLE, P_TRIPLE, mw)?;
    let eos_note = match pure_saturation(model, T_TRIPLE, w)? {
        Some(sat) => format!(
            "{EOS_BASIS_NOTE} (EOS P_sat at 273.16 K: {:.2} Pa, {:+.2} % from IAPWS 611.657 Pa)",
            sat.p,
            100.0 * (sat.p / P_TRIPLE - 1.0)
        ),
        None => EOS_BASIS_NOTE.to_string(),
    };
    Ok(Ctx {
        pkg,
        handling,
        opts,
        w,
        mw,
        ln_ice_anchor,
        eos_note,
    })
}

fn water_fraction(c: &Ctx<'_>, z: &[f64]) -> Result<f64, FlashError> {
    let s: f64 = z.iter().sum();
    let y = z[c.w] / s;
    if !(y > 0.0 && y < 1.0) {
        return Err(FlashError::Refused {
            reason: format!("water dew point: the feed's water mole fraction is {y}; it must be between 0 and 1"),
        });
    }
    Ok(y)
}

/// Water dew temperature at `p` (D95, the primary specification), and beside it the frost point when the dew point
/// is below 0 C. `z` is the wet feed (water included). Free-water mode inherits the free-water flash's refusals and
/// warnings.
pub fn water_dew_t(
    pkg: &CubicPackage,
    p: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &WaterDewOptions,
) -> Result<WaterDewResult, FlashError> {
    let c = context(pkg, z, handling, opts)?;
    let y = water_fraction(&c, z)?;
    let t0 = c.tsat(y * p).unwrap_or(300.0);
    let state = |t: f64| (t, p, z.to_vec());
    let (t, notes) = c.solve(
        DewBasis::Liquid,
        state,
        t0,
        2.0,
        (opts.t_min, opts.t_max),
        true,
        opts.t_tol,
        STABLE_DT,
        "water dew temperature",
    )?;
    let mut dew = WaterDew {
        basis: DewBasis::Liquid,
        t,
        p,
        notes,
    };
    let frost = if t < T_ZERO_C {
        // Ice is less volatile than subcooled liquid: the frost point lies above the dew point.
        let f = c.solve(
            DewBasis::Ice,
            state,
            t,
            1.0,
            (t, T_TRIPLE),
            true,
            opts.t_tol,
            STABLE_DT,
            "water frost temperature",
        );
        let f = f.map_err(|e| FlashError::SpecNotReachable {
            spec: "water frost temperature",
            value: T_TRIPLE,
            reason: format!("none between the dew point and 273.16 K (the end of IAPWS R14-08 Eq. 6): {e}"),
        });
        frost_or_note(f.map(|(tf, n)| (tf, p, n)), &mut dew)
    } else {
        None
    };
    Ok(WaterDewResult {
        dew,
        frost,
        others: Vec::new(),
    })
}

/// The frost point if found and below 0 C; otherwise a note on the dew point saying why there is none.
fn frost_or_note(f: Result<(f64, f64, Vec<String>), FlashError>, dew: &mut WaterDew) -> Option<WaterDew> {
    match f {
        Ok((t, p, notes)) if t < T_ZERO_C => Some(WaterDew {
            basis: DewBasis::Ice,
            t,
            p,
            notes,
        }),
        Ok((t, _, _)) => {
            dew.notes
                .push(format!("frost point {t:.4} K is not below 0 C: not reported"));
            None
        }
        Err(e) => {
            dew.notes.push(format!("frost point not found: {e}"));
            None
        }
    }
}

/// Water dew pressure at `t` (D95), and beside it the frost pressure when `t` is below 0 C.
pub fn water_dew_p(
    pkg: &CubicPackage,
    t: f64,
    z: &[f64],
    handling: WaterHandling,
    opts: &WaterDewOptions,
) -> Result<WaterDewResult, FlashError> {
    let c = context(pkg, z, handling, opts)?;
    let y = water_fraction(&c, z)?;
    let p0 = c.psat(t).map_or(1e6, |ps| ps / y);
    let range = (math::ln(opts.p_min), math::ln(opts.p_max));
    let state = |lp: f64| (t, math::exp(lp), z.to_vec());
    let solve = |basis, what| {
        c.solve(
            basis,
            state,
            math::ln(p0),
            0.1,
            range,
            false,
            opts.ln_tol,
            STABLE_DLN,
            what,
        )
        .map(|(lp, n)| (math::exp(lp), n))
    };
    // D115: the solve from the Raoult estimate, then a scan of ln P for every dew pressure; the lowest is primary.
    let first = solve(DewBasis::Liquid, "water dew pressure");
    let mut roots: Vec<(f64, Vec<String>)> = Vec::new();
    for (lo, hi, rising) in c.wet_intervals(t, z, range) {
        let x0 = if rising { hi } else { lo };
        let r = c.solve(
            DewBasis::Liquid,
            state,
            x0,
            0.25 * (hi - lo),
            (lo, hi),
            rising,
            opts.ln_tol,
            STABLE_DLN,
            "water dew pressure",
        );
        if let Ok((lp, n)) = r {
            roots.push((math::exp(lp), n));
        }
    }
    let first_err = match first {
        Ok((p, n)) => {
            if !roots.iter().any(|(q, _)| (math::ln(*q) - math::ln(p)).abs() < 1e-6) {
                roots.push((p, n));
            }
            None
        }
        Err(e) => Some(e),
    };
    roots.sort_by(|a, b| a.0.total_cmp(&b.0));
    if roots.is_empty() {
        return Err(match first_err {
            Some(FlashError::SpecNotReachable { spec, value, .. }) => FlashError::SpecNotReachable {
                spec,
                value,
                reason: c.no_dew_pressure_reason(t, z, y),
            },
            Some(e) => e,
            None => FlashError::NotConverged {
                what: "water dew pressure",
                iterations: 0,
            },
        });
    }
    let mut roots = roots.into_iter();
    let Some((p, mut notes)) = roots.next() else {
        return Err(FlashError::NotConverged {
            what: "water dew pressure",
            iterations: 0,
        });
    };
    let others: Vec<WaterDew> = roots
        .map(|(q, n)| WaterDew {
            basis: DewBasis::Liquid,
            t,
            p: q,
            notes: n,
        })
        .collect();
    for o in &others {
        notes.push(format!(
            "another water dew pressure at {t} K: {:.6e} Pa; free water exists only between consecutive dew \
             pressures; the lowest is primary (owner's ruling D115)",
            o.p
        ));
    }
    let mut dew = WaterDew {
        basis: DewBasis::Liquid,
        t,
        p,
        notes,
    };
    let frost = if t < T_ZERO_C {
        let f = solve(DewBasis::Ice, "water frost pressure");
        frost_or_note(f.map(|(pf, n)| (t, pf, n)), &mut dew)
    } else {
        None
    };
    Ok(WaterDewResult { dew, frost, others })
}

/// The saturated water content at `(t, p)` of a gas of dry composition `dry` (its water entry is ignored), D95:
/// against liquid water, and beside it below 0 C against ice Ih. As a mole fraction, in mg/Sm3 (ISO 13443) and in
/// lb/MMscf (60 F, 14.696 psia), per standard volume of the gas `WaterDewOptions::content_basis` names (labelled in
/// the result and its notes), `V_std = R T_ref / P_ref`.
pub fn water_content(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    dry: &[f64],
    handling: WaterHandling,
    opts: &WaterDewOptions,
) -> Result<WaterContentResult, FlashError> {
    let c = context(pkg, dry, handling, opts)?;
    let mut d = dry.to_vec();
    d[c.w] = 0.0;
    let s: f64 = d.iter().sum();
    if !(s > 0.0 && d.iter().all(|v| v.is_finite() && *v >= 0.0)) {
        return Err(FlashError::InvalidInput {
            what: "dry gas: sum of the non-water mole fractions",
            value: s,
        });
    }
    let wet = |y: f64| -> Vec<f64> {
        let mut z: Vec<f64> = d.iter().map(|v| v / s * (1.0 - y)).collect();
        z[c.w] = y;
        z
    };
    let y0 = c.psat(t).map_or(1e-3, |ps| (ps / p).min(0.4));
    let range = (math::ln(opts.y_min), math::ln(AQUEOUS));
    let state = |ly: f64| (t, p, wet(math::exp(ly)));
    let solve = |basis, what| {
        c.solve(
            basis,
            state,
            math::ln(y0),
            0.1,
            range,
            false,
            opts.ln_tol,
            STABLE_DLN,
            what,
        )
        .map(|(ly, n)| (math::exp(ly), n))
    };
    let cb = opts.content_basis;
    let content = |basis, y: f64, mut notes: Vec<String>| {
        // Moles of water per mole of the gas the standard volume is of.
        let n = match cb {
            ContentBasis::WetGas => y,
            ContentBasis::DryGas => y / (1.0 - y),
        };
        notes.push(format!("water content {}", cb.label()));
        WaterContent {
            basis,
            y,
            content_basis: cb,
            mg_per_sm3: mg_per_sm3(n, c.mw, ISO_13443),
            mg_reference: ISO_13443,
            lb_per_mmscf: lb_per_mmscf(n, c.mw, STD_60F),
            lb_reference: STD_60F,
            mg_per_nm3: mg_per_nm3(n, c.mw),
            nm_reference: NORMAL_DIN_1343,
            notes,
        }
    };
    let (y, notes) = solve(DewBasis::Liquid, "saturated water content")?;
    let mut liquid = content(DewBasis::Liquid, y, notes);
    let ice = if t < T_ZERO_C {
        match solve(DewBasis::Ice, "saturated water content against ice") {
            Ok((yi, n)) => Some(content(DewBasis::Ice, yi, n)),
            Err(e) => {
                liquid.notes.push(format!("water content against ice not found: {e}"));
                None
            }
        }
    } else {
        None
    };
    Ok(WaterContentResult { liquid, ice })
}

/// The gas of dry composition `dry` saturated with water at `(t, p)` against `basis` (liquid water or ice), for the
/// hydrate model (task M4-4): its wet composition, the water component's index, and the notes of the solve (the
/// stable-side flash's notes among them). The same solve as [`water_content`].
pub(crate) fn saturated_feed(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    dry: &[f64],
    handling: WaterHandling,
    basis: DewBasis,
    opts: &WaterDewOptions,
) -> Result<(Vec<f64>, usize, Vec<String>), FlashError> {
    let c = context(pkg, dry, handling, opts)?;
    let mut d = dry.to_vec();
    d[c.w] = 0.0;
    let s: f64 = d.iter().sum();
    if !(s > 0.0 && d.iter().all(|v| v.is_finite() && *v >= 0.0)) {
        return Err(FlashError::InvalidInput {
            what: "dry gas: sum of the non-water mole fractions",
            value: s,
        });
    }
    let wet = |y: f64| -> Vec<f64> {
        let mut z: Vec<f64> = d.iter().map(|v| v / s * (1.0 - y)).collect();
        z[c.w] = y;
        z
    };
    let y0 = c.psat(t).map_or(1e-3, |ps| (ps / p).min(0.4));
    let range = (math::ln(opts.y_min), math::ln(AQUEOUS));
    let what = match basis {
        DewBasis::Liquid => "saturated water content",
        DewBasis::Ice => "saturated water content against ice",
    };
    let (ly, notes) = c.solve(
        basis,
        |ly: f64| (t, p, wet(math::exp(ly))),
        math::ln(y0),
        0.1,
        range,
        false,
        opts.ln_tol,
        STABLE_DLN,
        what,
    )?;
    Ok((wet(math::exp(ly)), c.w, notes))
}

/// mg of water per standard m3 of gas for `y` mol water per mol gas, `mw` in g/mol, `V_std = R T_ref / P_ref`.
pub fn mg_per_sm3(y: f64, mw: f64, r: StandardReference) -> f64 {
    y * mw * 1e3 / (R_GAS * r.t / r.p)
}

/// mg of water per normal m3 (`NORMAL_DIN_1343`, 0 C and 101.325 kPa) of gas for `y` mol water per mol gas, `mw` in
/// g/mol: the same ideal-gas conversion as `mg_per_sm3` at the DIN 1343 reference.
pub fn mg_per_nm3(y: f64, mw: f64) -> f64 {
    mg_per_sm3(y, mw, NORMAL_DIN_1343)
}

/// lb of water per million standard cubic feet of gas (1 ft = 0.3048 m, 1 lb = 0.45359237 kg, both exact).
pub fn lb_per_mmscf(y: f64, mw: f64, r: StandardReference) -> f64 {
    let ft3 = 0.3048 * 0.3048 * 0.3048;
    let mol = 1e6 * ft3 / (R_GAS * r.t / r.p);
    y * mol * mw / 453.592_37
}
