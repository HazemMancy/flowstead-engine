//! Free-water mode of the PT flash (docs/THERMO-DESIGN.md section 9, "Free-water mode"; owner's rulings F2, D93,
//! and D99 ruling 1; task M4-2).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! The aqueous phase is pure water, and its fugacity is that of pure liquid water from the same EOS at T, P (the
//! liquid root of pure water, `x_w = 1`). Water distributes between the vapour and the hydrocarbon liquid by the
//! EOS; the aqueous amount closes the water balance. Built on Michelsen's multiphase Rachford-Rice [M94] (the
//! function Q of [`crate::multiphase`]): the aqueous phase enters it as a phase with fixed fugacity coefficients,
//! `ln phi_w = ln f_w* - ln P` for water and `phi_i = infinity` (no amount) for every other component. The active
//! set on its amount decides whether free water is present (water saturated) or not (water undersaturated, the
//! ordinary flash of the non-aqueous phases). Successive substitution on the EOS phases' fugacity coefficients;
//! started from the rigorous flash's non-aqueous phases, then tested for a missing non-aqueous phase.
//!
//! Every result with water in the feed carries [`FREE_WATER_NOTE`]; a feed without water gets the rigorous flash's
//! result with [`NO_WATER_NOTE`] alone (D105). Refused with a hydrophilic compound, with sulfur dioxide, and where
//! pure liquid water does not exist at (T, P); never a silent fallback.

use crate::FlashError;
use crate::multiphase::q_rachford_rice;
use crate::pt::{FlashDiagnostics, FlashOptions, FlashPhase, PtFlash, Route, flash_pt, pure_saturation};
use crate::stability::{StabilityVerdict, stability};
use fs_numerics::math;
use fs_thermo::{CubicPackage, PhaseEval, PhaseLabel, RootChoice, ThermoModel};

/// How the aqueous phase is treated (docs/ARCHITECTURE.md 4.5; THERMO-DESIGN 9). Rigorous is the default (F2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum WaterHandling {
    /// The three-phase flash of THERMO-DESIGN 9: the aqueous phase from the EOS with everything dissolved in it.
    #[default]
    Rigorous,
    /// The aqueous phase taken as pure water (D93).
    FreeWater,
}

/// The note of every free-water result (D93).
pub const FREE_WATER_NOTE: &str = "free-water mode: aqueous phase taken as pure water; dissolved gas not computed";
/// The warning with CO2 or H2S in the feed (D93).
pub const SOUR_WARNING: &str =
    "CO2/H2S dissolve in water; free-water mode ignores it; use the rigorous flash for sour systems";
/// The note of a free-water flash of a feed without water (owner's ruling, D105).
pub const NO_WATER_NOTE: &str = "free-water mode: no water in the feed, so no aqueous phase";
/// The reason SO2 is refused (owner's ruling, D99).
const SO2_REASON: &str = "SO2 dissolves in and reacts with water; free-water mode ignores it, and the EOS has no \
                          reaction either, so the rigorous flash is also approximate";
/// Where a refusal points.
const USE_RIGOROUS: &str = "use the rigorous flash (WaterHandling::Rigorous)";

/// The hydrophilic set of D93, by database name: the aqueous phase is not pure with any of them. Ethylene, diethylene
/// and triethylene glycol and diethanolamine are listed now so that they are refused when they enter the database.
const HYDROPHILIC: &[&str] = &[
    "Methanol",
    "Ethanol",
    "Propylene glycol",
    "Monoethanolamine",
    "Methyl diethanolamine",
    "Sulfolane",
    "Ammonia",
    "Ethylene glycol",
    "Diethylene glycol",
    "Triethylene glycol",
    "Diethanolamine",
];
const CAS_CO2: &str = "124-38-9";
const CAS_H2S: &str = "7783-06-4";
const CAS_SO2: &str = "7446-09-5";

/// Components with a feed fraction below this are absent (as the PT flash).
const ABSENT: f64 = 1e-100;
/// Successive-substitution steps of one solve.
const MAX_SS: usize = 2000;
/// Passes of phase addition by the stability test.
const MAX_PASSES: usize = 3;
/// Two EOS phases have merged when `sum (ln x_ik / x_il)^2` is below this (as 8.2 step 6).
const TRIVIAL: f64 = 1e-8;

/// PT flash with the given water handling: [`flash_pt`] for [`WaterHandling::Rigorous`], the free-water flash of
/// D93 for [`WaterHandling::FreeWater`] (it needs the package: the refusals go by component identity).
pub fn flash_pt_water(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    z: &[f64],
    o: &FlashOptions,
    water: WaterHandling,
) -> Result<PtFlash, FlashError> {
    match water {
        WaterHandling::Rigorous => flash_pt(&pkg.eos, t, p, z, o),
        WaterHandling::FreeWater => free_water(pkg, t, p, z, o, false),
    }
}

fn refused(reason: String) -> FlashError {
    FlashError::Refused { reason }
}

/// The checks of `flash_pt` on the feed, then the normalised feed (absent components 0).
fn normalised(z: &[f64], nc: usize) -> Result<Vec<f64>, FlashError> {
    if z.len() != nc || z.is_empty() {
        return Err(FlashError::InvalidInput {
            what: "composition length",
            value: z.len() as f64,
        });
    }
    let mut total = 0.0;
    for &v in z {
        if !(v.is_finite() && v >= 0.0) {
            return Err(FlashError::InvalidInput {
                what: "mole fraction",
                value: v,
            });
        }
        total += v;
    }
    if !((total - 1.0).abs() < 1e-6) {
        return Err(FlashError::InvalidInput {
            what: "sum of the mole fractions",
            value: total,
        });
    }
    Ok(z.iter()
        .map(|v| if v / total >= ABSENT { v / total } else { 0.0 })
        .collect())
}

/// A converged free-water state: the EOS phases and the aqueous amount.
struct Sol {
    x: Vec<Vec<f64>>,
    ev: Vec<PhaseEval>,
    beta: Vec<f64>,
    beta_aq: f64,
    iterations: usize,
}

struct Ctx<'a> {
    model: &'a dyn ThermoModel,
    t: f64,
    p: f64,
    nc: usize,
    /// Normalised feed, full length.
    z: Vec<f64>,
    present: Vec<usize>,
    /// The water component.
    w: usize,
    /// `ln f_w* - ln P` of pure liquid water: the aqueous phase's `ln phi_w` (with `x_w = 1`).
    ln_phi_aq: f64,
    /// Whether the aqueous phase takes part: false where pure liquid water cannot exist (D114 ruling 3), so the
    /// EOS phases alone hold the water.
    aqueous: bool,
    tol: f64,
}

impl Ctx<'_> {
    fn eval_all(&self, x: &[Vec<f64>]) -> Result<Vec<PhaseEval>, FlashError> {
        x.iter()
            .map(|xk| Ok(self.model.eval(self.t, self.p, xk, RootChoice::MinGibbs)?))
            .collect()
    }

    /// Successive substitution from the EOS-phase compositions `x0` and amounts `beta0` (EOS phases, then the
    /// aqueous phase). Phases that merge are dropped; phases left with no amount are dropped at the end.
    fn solve(&self, x0: Vec<Vec<f64>>, beta0: Vec<f64>) -> Result<Sol, FlashError> {
        let zp: Vec<f64> = self.present.iter().map(|&i| self.z[i]).collect();
        let iw = self.present.iter().position(|&i| i == self.w);
        let mut x = x0;
        let mut beta = beta0;
        let mut ev = self.eval_all(&x)?;
        let mut done = false;
        let mut iterations = 0;
        for it in 0..MAX_SS {
            iterations = it + 1;
            let ne = x.len();
            let mut ln_phi: Vec<Vec<f64>> = ev
                .iter()
                .map(|e| self.present.iter().map(|&i| e.ln_phi[i]).collect())
                .collect();
            if self.aqueous {
                ln_phi.push(
                    (0..self.present.len())
                        .map(|m| if Some(m) == iw { self.ln_phi_aq } else { f64::INFINITY })
                        .collect(),
                );
            }
            let (b, xr) = q_rachford_rice(&zp, &ln_phi, &beta)?;
            let mut change = 0.0_f64;
            let mut xn = Vec::with_capacity(ne);
            for k in 0..ne {
                let mut v = vec![0.0; self.nc];
                for (m, &i) in self.present.iter().enumerate() {
                    v[i] = xr[k][m];
                    if v[i] > 0.0 && x[k][i] > 0.0 {
                        change = change.max((math::ln(v[i]) - math::ln(x[k][i])).abs());
                    } else if (v[i] > 0.0) != (x[k][i] > 0.0) {
                        change = f64::INFINITY;
                    }
                }
                xn.push(v);
            }
            x = xn;
            beta = b;
            // Merged EOS phases: keep the one with the larger amount, give it both amounts.
            let mut k = 0;
            while k < x.len() {
                let mut merged = None;
                for l in 0..x.len() {
                    if l == k {
                        continue;
                    }
                    let d: f64 = self
                        .present
                        .iter()
                        .map(|&i| {
                            let r = math::ln(x[k][i]) - math::ln(x[l][i]);
                            r * r
                        })
                        .sum();
                    if d < TRIVIAL {
                        merged = Some(l);
                        break;
                    }
                }
                match merged {
                    Some(l) => {
                        let (keep, drop) = if beta[k] >= beta[l] { (k, l) } else { (l, k) };
                        beta[keep] += beta[drop];
                        x.remove(drop);
                        beta.remove(drop);
                        change = f64::INFINITY;
                        k = 0;
                    }
                    None => k += 1,
                }
            }
            ev = self.eval_all(&x)?;
            if change < self.tol {
                done = true;
                break;
            }
        }
        if !done {
            return Err(FlashError::NotConverged {
                what: "free-water flash (successive substitution)",
                iterations: MAX_SS as u32,
            });
        }
        let ne = x.len();
        let beta_aq = if self.aqueous { beta[ne] } else { 0.0 };
        let keep: Vec<usize> = (0..ne).filter(|&k| beta[k] > 0.0).collect();
        Ok(Sol {
            x: keep.iter().map(|&k| x[k].clone()).collect(),
            ev: keep.iter().map(|&k| ev[k].clone()).collect(),
            beta: keep.iter().map(|&k| beta[k]).collect(),
            beta_aq,
            iterations,
        })
    }

    /// An unstable non-aqueous trial of the EOS phase `x` (water mole fraction at most 0.5, distinct from `x`):
    /// the missing phase. Aqueous trials are the free-water phase itself and are ignored.
    fn missing_phase(&self, x: &[f64], o: &FlashOptions) -> Result<Option<Vec<f64>>, FlashError> {
        let a = stability(self.model, self.t, self.p, x, &o.stability)?;
        let StabilityVerdict::Unstable { trials } = a.verdict else {
            return Ok(None);
        };
        for tr in trials {
            let s: f64 = tr.w.iter().sum();
            if !(s > 0.0) {
                continue;
            }
            let wn: Vec<f64> = tr.w.iter().map(|v| v / s).collect();
            if wn[self.w] > 0.5 {
                continue;
            }
            let d: f64 = self.present.iter().map(|&i| (wn[i] - x[i]) * (wn[i] - x[i])).sum();
            if d > 1e-10 {
                return Ok(Some(wn));
            }
        }
        Ok(None)
    }

    /// Largest `|ln x_ik + ln phi_ik - ref_i|` over the EOS phases; `ref` is the aqueous phase's for water when
    /// free water is present, else the first phase's.
    fn residual(&self, s: &Sol) -> f64 {
        let mut r = 0.0_f64;
        for &i in &self.present {
            let f = |k: usize| math::ln(s.x[k][i]) + s.ev[k].ln_phi[i];
            let reference = if i == self.w && s.beta_aq > 0.0 {
                self.ln_phi_aq
            } else {
                f(0)
            };
            for k in 0..s.x.len() {
                r = r.max((f(k) - reference).abs());
            }
        }
        r
    }
}

/// The free-water refusals by component identity (the hydrophilic set, SO2), on the normalised feed `zn`; then
/// the water component present (`None`: no water in the feed) and whether CO2 or H2S is present (the sour warning).
pub(crate) fn feed_checks(pkg: &CubicPackage, zn: &[f64]) -> Result<(Option<usize>, bool), FlashError> {
    let mut sour = false;
    for (i, c) in pkg.set.iter().enumerate() {
        if zn[i] <= 0.0 {
            continue;
        }
        if HYDROPHILIC.iter().any(|h| h.eq_ignore_ascii_case(&c.name)) {
            return Err(refused(format!(
                "free-water mode refused: {} is hydrophilic, so the aqueous phase is not pure water; {USE_RIGOROUS}",
                c.name
            )));
        }
        if c.cas == CAS_SO2 {
            return Err(refused(format!("free-water mode refused: {SO2_REASON}")));
        }
        sour |= c.cas == CAS_CO2 || c.cas == CAS_H2S;
    }
    let water = (0..zn.len()).find(|&i| pkg.eos.constants(i).water && zn[i] > 0.0);
    Ok((water, sour))
}

/// The feed normalised as the PT flash does, after the free-water refusals (for the flashes built on
/// [`flash_pt_water`]); with the water component present, if any.
pub(crate) fn checked_feed(pkg: &CubicPackage, z: &[f64]) -> Result<(Vec<f64>, Option<usize>), FlashError> {
    let zn = normalised(z, pkg.eos.n_components())?;
    let (water, _) = feed_checks(pkg, &zn)?;
    Ok((zn, water))
}

/// The free-water flash of the PH, PS and vapour-fraction flashes (task M4-10, owner's ruling D114 item 3): as
/// [`flash_pt_water`] in free-water mode, except where pure liquid water cannot exist at (T, P) (at or above water's
/// critical temperature, no liquid root, or P below its EOS saturation pressure). There the PT flash refuses; this
/// gives the free-water flash's undersaturated branch instead (the EOS phases alone, water dissolved in them, no
/// aqueous phase), with a note naming the reason. Every other refusal stands.
pub(crate) fn flash_free_water_any_t(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    z: &[f64],
    o: &FlashOptions,
) -> Result<PtFlash, FlashError> {
    free_water(pkg, t, p, z, o, true)
}

/// The note where pure liquid water cannot exist, so the free-water result has no aqueous phase (D114 ruling 3).
fn no_liquid_water_note(t: f64, p: f64, why: &str) -> String {
    format!(
        "free-water mode: pure liquid water cannot exist at {t:.6} K, {p:.6e} Pa ({why}), so there is no aqueous \
         phase; the water is in the EOS phases (D114)"
    )
}

fn free_water(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    z: &[f64],
    o: &FlashOptions,
    beyond: bool,
) -> Result<PtFlash, FlashError> {
    let model: &dyn ThermoModel = &pkg.eos;
    let nc = model.n_components();
    if pkg.set.len() != nc {
        return Err(FlashError::InvalidInput {
            what: "package (component set and EOS of different lengths)",
            value: pkg.set.len() as f64,
        });
    }
    let zn = normalised(z, nc)?;
    let (water, sour) = feed_checks(pkg, &zn)?;
    let Some(w) = water else {
        // Owner's ruling (D105): not refused (a stream may carry water only sometimes); the rigorous result with
        // the no-water note alone, since the pure-water note and the sour warning do not apply.
        let mut r = flash_pt(model, t, p, &zn, o)?;
        r.notes.insert(0, NO_WATER_NOTE.to_string());
        return Ok(r);
    };
    let mut notes = vec![FREE_WATER_NOTE.to_string()];
    if sour {
        notes.push(SOUR_WARNING.to_string());
    }

    // Pure liquid water at (T, P), or a refusal (in the PT flash) or no aqueous phase (in the others, D114).
    let tc = model.critical(w).tc;
    let cannot = if t >= tc {
        Some((
            "at or above water's critical temperature".to_string(),
            format!(
                "free-water mode refused: {t} K is at or above water's critical temperature ({tc} K in the EOS), so \
                 pure liquid water does not exist; {USE_RIGOROUS}"
            ),
        ))
    } else {
        match pure_saturation(model, t, w)? {
            None => Some((
                "pure water has no liquid root".to_string(),
                format!(
                    "free-water mode refused: pure water has no liquid root at {t} K (too close to its critical \
                     temperature, {tc} K in the EOS); {USE_RIGOROUS}"
                ),
            )),
            Some(sat) if p < sat.p => Some((
                format!("below its EOS saturation pressure, {:.6e} Pa", sat.p),
                format!(
                    "free-water mode refused: pure water is vapour at {t} K, {p} Pa (below its EOS saturation \
                     pressure, {:.6e} Pa), so liquid water does not exist; {USE_RIGOROUS}",
                    sat.p
                ),
            )),
            Some(_) => None,
        }
    };
    let mut xw = vec![0.0; nc];
    xw[w] = 1.0;
    let aq_eval = match cannot {
        Some((why, refusal)) => {
            if !beyond {
                return Err(refused(refusal));
            }
            notes.push(no_liquid_water_note(t, p, &why));
            None
        }
        None => Some(model.eval(t, p, &xw, RootChoice::Liquid)?),
    };
    let present: Vec<usize> = (0..nc).filter(|&i| zn[i] > 0.0).collect();
    let diag = |route, iterations, residual, dg| FlashDiagnostics {
        route,
        ss_iterations: iterations,
        dem_extrapolations: 0,
        newton_iterations: 0,
        residual,
        dg,
        stability: None,
    };
    if let (1, Some(aq_eval)) = (present.len(), &aq_eval) {
        return Ok(PtFlash {
            t,
            p,
            beta: 0.0,
            phases: vec![FlashPhase {
                label: PhaseLabel::Liquid,
                fraction: 1.0,
                x: xw,
                eval: aq_eval.clone(),
            }],
            diagnostics: diag(Route::FreeWater, 0, 0.0, 0.0),
            notes,
            free_water: Some(0),
        });
    }
    let cx = Ctx {
        model,
        t,
        p,
        nc,
        z: zn.clone(),
        present: present.clone(),
        w,
        ln_phi_aq: aq_eval.as_ref().map_or(0.0, |e| e.ln_phi[w]),
        aqueous: aq_eval.is_some(),
        tol: 0.1 * o.tol,
    };

    // Start from the rigorous flash's non-aqueous phases; without one, from the feed's water-free part.
    let mut x0 = Vec::new();
    let mut beta0 = Vec::new();
    let mut aq0 = 0.0;
    if let Ok(r) = flash_pt(model, t, p, &zn, o) {
        for ph in &r.phases {
            if ph.x[w] > 0.5 && !cx.aqueous {
                // No aqueous phase can exist: a water-rich liquid is not a start for the EOS phases.
                if ph.label == PhaseLabel::Liquid {
                    continue;
                }
                x0.push(ph.x.clone());
                beta0.push(ph.fraction);
            } else if ph.x[w] > 0.5 {
                aq0 += ph.fraction;
            } else {
                x0.push(ph.x.clone());
                beta0.push(ph.fraction);
            }
        }
    }
    if x0.is_empty() && !cx.aqueous {
        x0.push(zn.clone());
        beta0.push(1.0);
    } else if x0.is_empty() {
        let s: f64 = (0..nc).filter(|&i| i != w).map(|i| zn[i]).sum();
        x0.push((0..nc).map(|i| if i == w { 0.0 } else { zn[i] / s }).collect());
        beta0.push(s);
        aq0 = zn[w];
    }
    if cx.aqueous {
        beta0.push(aq0);
    }
    let mut sol = cx.solve(x0, beta0)?;
    let mut iterations = sol.iterations;
    for _ in 0..MAX_PASSES {
        if sol.x.len() != 1 {
            break;
        }
        let Some(trial) = cx.missing_phase(&sol.x[0], o)? else {
            break;
        };
        let mut x0 = sol.x.clone();
        x0.push(trial);
        let mut beta0 = sol.beta.clone();
        beta0.push(1e-3);
        if cx.aqueous {
            beta0.push(sol.beta_aq);
        }
        let next = cx.solve(x0, beta0)?;
        iterations += next.iterations;
        let added = next.x.len() > sol.x.len();
        sol = next;
        if !added {
            break;
        }
    }
    let residual = cx.residual(&sol);

    // Gibbs energy against the feed as one phase, over RT per mole of feed.
    let feed = model.eval(t, p, &zn, RootChoice::MinGibbs)?;
    let mut dg = sol.beta_aq * cx.ln_phi_aq;
    for k in 0..sol.x.len() {
        for &i in &present {
            dg += sol.beta[k] * sol.x[k][i] * (math::ln(sol.x[k][i]) + sol.ev[k].ln_phi[i]);
        }
    }
    for &i in &present {
        dg -= zn[i] * (math::ln(zn[i]) + feed.ln_phi[i]);
    }

    // EOS phases by decreasing Z, then the aqueous phase.
    let mut order: Vec<usize> = (0..sol.x.len()).collect();
    order.sort_by(|&a, &b| sol.ev[b].z.total_cmp(&sol.ev[a].z));
    let mut phases = Vec::with_capacity(order.len() + 1);
    for &k in &order {
        phases.push(FlashPhase {
            label: model.label(t, p, &sol.x[k], sol.ev[k].root)?,
            fraction: sol.beta[k],
            x: sol.x[k].clone(),
            eval: sol.ev[k].clone(),
        });
    }
    let free = match aq_eval {
        Some(aq_eval) if sol.beta_aq > 0.0 => {
            phases.push(FlashPhase {
                label: PhaseLabel::Liquid,
                fraction: sol.beta_aq,
                x: xw,
                eval: aq_eval,
            });
            Some(phases.len() - 1)
        }
        _ => None,
    };
    let beta = phases
        .iter()
        .find(|ph| ph.label == PhaseLabel::Vapour)
        .map_or(0.0, |ph| ph.fraction);
    Ok(PtFlash {
        t,
        p,
        beta,
        phases,
        diagnostics: diag(Route::FreeWater, iterations, residual, dg),
        notes,
        free_water: free,
    })
}
