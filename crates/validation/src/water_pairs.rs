//! Water-pair phase equilibrium from the engine's own Peng-Robinson (database constants, the default PR1980 water
//! alpha, one k_ij(T) = k0 + k1 T + k2 / T in every phase), for the M4-7 fits (D130). The engine only evaluates;
//! the fitting (least squares, out-of-sample statistics) is `validation/literature/water-pairs/fit_water_pairs.py`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Data: `validation/literature/water-pairs/fit_points.csv`, built by `make_fit_points.py` from the M4-5 files (D129).
//! Point kinds (water is component 0 of every binary):
//! - `w_in_org`: water mole fraction in the water-poor phase at T, P (two-phase PT flash);
//! - `lle_w_in_org`, `lle_solute_in_aq`: as `w_in_org` and `solute_in_aq` for two liquids, at the larger of the
//!   printed P and [`lle_pressure`];
//! - `ratio_w`: that water fraction divided by the water fraction of the aqueous phase;
//! - `solute_in_aq`: the other compound's mole fraction in the water-rich phase at T, P;
//! - `bubble_p`: bubble pressure (Pa) of the liquid with water fraction `x_w` at T;
//! - `bubble_t`: bubble temperature (K) of that liquid at P;
//! - `y_w_t`, `y_w_p`: the water fraction of the incipient vapour at T (bubble P) or at P (bubble T);
//! - `a_w`: water activity x_w phi_w(x) / phi_w(pure water), both liquid roots at T and P.

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, flash_pt, pure_saturation};
use fs_numerics::math;
use fs_thermo::{CubicEos, EosFamily, RootChoice};

/// One measured point.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    /// Database name of the non-water compound.
    pub pair: String,
    pub kind: String,
    pub t: f64,
    /// Pa; 0 where the data give none.
    pub p: f64,
    pub x_w: f64,
}

/// PR for water and `pair` with the database constants, the default water alpha and k_ij(T) = k0 + k1 T + k2 / T.
pub fn eos(pair: &str, k: [f64; 3]) -> Result<CubicEos, String> {
    let set = ComponentSet::from_names(Database::builtin(), &["Water", pair]).map_err(|e| e.to_string())?;
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let mut config = eos.config().clone();
    config.kij.set(0, 1, k[0], k[1], k[2]).map_err(|e| e.to_string())?;
    CubicEos::new((0..2).map(|i| eos.constants(i)).collect(), config).map_err(|e| e.to_string())
}

/// A pressure for a liquid-liquid point given without one: 1.5 times the sum of the two pure saturation pressures
/// (above the three-phase pressure, which is at most that sum), and at least 101.325 kPa. Liquid-liquid compositions
/// barely depend on P there.
pub fn lle_pressure(eos: &CubicEos, t: f64) -> f64 {
    let mut s = 0.0;
    for i in 0..2 {
        if let Ok(Some(sat)) = pure_saturation(eos, t, i) {
            s += sat.p;
        }
    }
    (1.5 * s).max(101_325.0)
}

/// The two-phase PT flash at T, P: (water fraction of the water-poor phase, water fraction of the water-rich
/// phase, the other compound's fraction of the water-rich phase), or `None` if no feed gives two phases.
fn two_phase(eos: &CubicEos, t: f64, p: f64) -> Option<(f64, f64, f64)> {
    for zw in [0.5, 0.9, 0.1, 0.99, 0.01, 0.999] {
        let Ok(r) = flash_pt(eos, t, p, &[zw, 1.0 - zw], &FlashOptions::default()) else {
            continue;
        };
        if r.phases.len() >= 2 {
            let lo = r.phases.iter().map(|ph| ph.x[0]).fold(f64::INFINITY, f64::min);
            let hi = r.phases.iter().map(|ph| ph.x[0]).fold(f64::NEG_INFINITY, f64::max);
            let solute = r.phases.iter().map(|ph| ph.x[1]).fold(f64::INFINITY, f64::min);
            if hi - lo > 1e-9 {
                return Some((lo, hi, solute));
            }
        }
    }
    None
}

/// Bubble point at T: (P, water fraction of the vapour). Phi-phi successive substitution from Raoult.
fn bubble_at_t(eos: &CubicEos, t: f64, x_w: f64) -> Option<(f64, f64)> {
    let x = [x_w, 1.0 - x_w];
    let mut psat = [0.0; 2];
    for (i, ps) in psat.iter_mut().enumerate() {
        *ps = pure_saturation(eos, t, i).ok().flatten().map(|s| s.p)?;
    }
    let mut p = x[0] * psat[0] + x[1] * psat[1];
    let mut y = [x[0] * psat[0] / p, x[1] * psat[1] / p];
    for _ in 0..500 {
        let l = eos.eval(t, p, &x, RootChoice::Liquid).ok()?;
        let v = eos.eval(t, p, &y, RootChoice::Vapour).ok()?;
        let k = [
            math::exp(l.ln_phi[0] - v.ln_phi[0]),
            math::exp(l.ln_phi[1] - v.ln_phi[1]),
        ];
        let s = k[0] * x[0] + k[1] * x[1];
        let y_new = [k[0] * x[0] / s, k[1] * x[1] / s];
        let p_new = p * s;
        let done = (s - 1.0).abs() < 1e-11 && (y_new[0] - y[0]).abs() < 1e-12;
        y = y_new;
        p = p_new;
        if !(p.is_finite() && p > 0.0) {
            return None;
        }
        if done {
            return Some((p, y[0]));
        }
    }
    None
}

/// Bubble point at P: (T, water fraction of the vapour). Secant in 1/T on ln P_bubble(T).
fn bubble_at_p(eos: &CubicEos, p: f64, x_w: f64, t_guess: f64) -> Option<(f64, f64)> {
    let f = |t: f64| bubble_at_t(eos, t, x_w).map(|(pb, y)| (math::ln(pb / p), y));
    let (mut t0, mut t1) = (t_guess, t_guess + 2.0);
    let (mut f0, _) = f(t0)?;
    let (mut f1, mut y1) = f(t1)?;
    for _ in 0..60 {
        if f1.abs() < 1e-11 {
            return Some((t1, y1));
        }
        let (u0, u1) = (1.0 / t0, 1.0 / t1);
        let u2 = u1 - f1 * (u1 - u0) / (f1 - f0);
        let t2 = (1.0 / u2).clamp(t1 - 40.0, t1 + 40.0);
        (t0, f0) = (t1, f1);
        t1 = t2;
        (f1, y1) = f(t1)?;
    }
    None
}

/// The engine's value for one point, `None` where it has no answer (no two phases, no convergence).
pub fn model(eos: &CubicEos, pt: &Point) -> Option<f64> {
    // Liquid-liquid kinds: a printed pressure is often the three-phase pressure itself, where the two-phase flash
    // rightly finds vapour and liquid; the liquid-liquid compositions are taken above it.
    let lle = pt.kind.starts_with("lle_");
    let p = if lle {
        pt.p.max(lle_pressure(eos, pt.t))
    } else if pt.p > 0.0 {
        pt.p
    } else {
        101_325.0
    };
    match pt.kind.trim_start_matches("lle_") {
        "w_in_org" => two_phase(eos, pt.t, p).map(|(lo, _, _)| lo),
        "ratio_w" => two_phase(eos, pt.t, p).map(|(lo, hi, _)| lo / hi),
        "solute_in_aq" => two_phase(eos, pt.t, p).map(|(_, _, s)| s),
        "bubble_p" => bubble_at_t(eos, pt.t, pt.x_w).map(|r| r.0),
        "y_w_t" => bubble_at_t(eos, pt.t, pt.x_w).map(|r| r.1),
        // pt.t is the measured T; it seeds the search only.
        "bubble_t" => bubble_at_p(eos, pt.p, pt.x_w, pt.t).map(|r| r.0),
        "y_w_p" => bubble_at_p(eos, pt.p, pt.x_w, pt.t).map(|r| r.1),
        "a_w" => {
            let mix = eos.eval(pt.t, p, &[pt.x_w, 1.0 - pt.x_w], RootChoice::Liquid).ok()?;
            let pure = eos.eval(pt.t, p, &[1.0, 0.0], RootChoice::Liquid).ok()?;
            Some(pt.x_w * math::exp(mix.ln_phi[0] - pure.ln_phi[0]))
        }
        _ => None,
    }
}
