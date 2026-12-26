//! The PT flash (docs/THERMO-DESIGN.md sections 8.2, 8.3, 8.6).
//!
//! Michelsen, M.L., "The isothermal flash problem. Part II. Phase-split calculation", Fluid Phase Equilib. 9
//! (1982) 21-40; Michelsen and Mollerup, Thermodynamic Models: Fundamentals and Computational Aspects, 2nd ed.
//! (2007), chapter 10; Crowe, C.M., Nishio, M., AIChE J. 21 (1975) 528-533 (dominant eigenvalue method).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::FlashError;
use crate::rachford_rice::{RachfordRice, RachfordRiceOptions, rachford_rice};
use crate::stability::{StabilityAnalysis, StabilityOptions, StabilityVerdict, stability, wilson_ln_k};
use fs_numerics::{DenseMatrix, math, trust_region_step};
use fs_thermo::{PhaseEval, PhaseLabel, RootChoice, ThermoModel};

/// Components with a feed fraction below this are treated as absent (as in the stability analysis).
const ABSENT: f64 = 1e-100;
/// A feed with one component above `1 - PURE` is a pure fluid (THERMO-DESIGN 8.6).
const PURE: f64 = 1e-12;
/// The split must lower the Gibbs energy by more than this (in units of RT) to count as proof of instability
/// (THERMO-DESIGN 8.2 step 2).
const DG_PROOF: f64 = -1e-12;
/// The two phases have merged when `sum (ln K_i)^2` is below this (8.2 step 6).
const TRIVIAL: f64 = 1e-8;

/// The Newton step of 8.2 step 5 cut below this fraction by the bounds is replaced by a successive-substitution
/// step when that lowers G (D109, approved).
const SS_CUT: f64 = 0.1;
/// A Newton step of 8.2 step 5 whose predicted decrease of G is below this times max(1, |dG|) is accepted when it
/// lowers the fugacity residual, not G, which it changes by less than rounding (D109; as THERMO-DESIGN 7.6 item 3).
const TINY_PREDICTED: f64 = 1e-12;

/// After this many successive-substitution steps in a row the second round of Newton's iteration takes a Newton step
/// inside the bounds instead (D234, P2).
const SS_RUN: usize = 8;

/// Mole numbers of phase I and phase II (present components) of a split.
fn moles_of(present: &[usize], s: &Split) -> Moles {
    (
        present.iter().map(|&i| s.lfrac * s.x[i]).collect(),
        present.iter().map(|&i| s.beta * s.y[i]).collect(),
    )
}

/// Tolerances and limits of the PT flash (THERMO-DESIGN 8.2 and section 11).
#[derive(Debug, Clone, PartialEq)]
pub struct FlashOptions {
    /// Converged when `max |ln f_i^V - ln f_i^L|` is below this.
    pub tol: f64,
    /// Successive-substitution steps before the Gibbs-energy test of step 2.
    pub ss_first: usize,
    /// Successive-substitution steps of step 4 before Newton takes over.
    pub max_ss: usize,
    /// Plain steps between dominant-eigenvalue extrapolations.
    pub dem_every: usize,
    /// Newton iterations (accepted and rejected) of the first round. A flash without an answer after them gets as many
    /// again in a second round (D234); reaching the end of that is `FlashError::NotConverged`.
    pub max_newton: usize,
    pub stability: StabilityOptions,
    /// K-values to start from in place of Wilson's (a warm start), one per component.
    pub k_start: Option<Vec<f64>>,
    /// Most fluid phases of the result (THERMO-DESIGN 9): 3 by default; 2 is the two-phase flash of 8.2 alone.
    pub max_phases: usize,
}

impl Default for FlashOptions {
    fn default() -> Self {
        Self {
            tol: 1e-10,
            ss_first: 3,
            max_ss: 15,
            dem_every: 5,
            max_newton: 50,
            stability: StabilityOptions::default(),
            k_start: None,
            max_phases: 3,
        }
    }
}

/// How the result was reached.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Route {
    /// One component: the saturation pressure decides (8.6).
    Pure,
    /// The stability analysis found the feed stable.
    SinglePhase,
    /// Two phases, converged by successive substitution.
    SuccessiveSubstitution,
    /// Two phases, finished by the Newton method.
    Newton,
    /// Two phases, by the Newton method started from the unstable trial phase of the stability analysis (the
    /// route of last resort: near-critical states and narrow two-phase regions).
    NewtonFromTrial,
    /// The multiphase stability test added a phase to the two-phase result (THERMO-DESIGN 9): three phases, or
    /// two phases other than the two-phase flash's.
    Multiphase,
    /// Free-water mode (THERMO-DESIGN 9, D93): the aqueous phase is pure water at the fugacity of pure liquid water.
    FreeWater,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FlashDiagnostics {
    pub route: Route,
    pub ss_iterations: usize,
    pub dem_extrapolations: usize,
    pub newton_iterations: usize,
    /// `max |ln f_i^V - ln f_i^L|` of a two-phase result; 0 for one phase.
    pub residual: f64,
    /// Gibbs energy of the result minus that of the feed as one phase, over RT, per mole of feed; 0 for one phase.
    pub dg: f64,
    /// The stability analysis, when it was run.
    pub stability: Option<StabilityAnalysis>,
}

/// One phase of the result.
#[derive(Debug, Clone, PartialEq)]
pub struct FlashPhase {
    pub label: PhaseLabel,
    /// Moles of this phase per mole of feed.
    pub fraction: f64,
    pub x: Vec<f64>,
    pub eval: PhaseEval,
}

/// Result of a PT flash: one, two or three phases, the loosest packed first ([`looseness`]; labelled vapour by the
/// flash's split).
#[derive(Debug, Clone, PartialEq)]
pub struct PtFlash {
    pub t: f64,
    pub p: f64,
    /// Vapour fraction: the fraction of the phase labelled vapour (0 or 1 for one phase).
    pub beta: f64,
    pub phases: Vec<FlashPhase>,
    pub diagnostics: FlashDiagnostics,
    pub notes: Vec<String>,
    /// Free-water mode only (THERMO-DESIGN 9, D93): the index in `phases` of the aqueous phase taken as pure water.
    /// Its non-water mole fractions are not calculated (they hold 0 as a placeholder and must be reported as not
    /// calculated, never as 0). `None` for every other flash.
    pub free_water: Option<usize>,
}

/// Saturation state of a pure component (THERMO-DESIGN 8.6).
#[derive(Debug, Clone, PartialEq)]
pub struct PureSaturation {
    /// Saturation pressure, Pa.
    pub p: f64,
    pub liquid: PhaseEval,
    pub vapour: PhaseEval,
    pub iterations: u32,
}

/// Saturation pressure of component `i` alone at `T`: `ln phi^L = ln phi^V` to 1e-12, by Newton in `ln P`
/// (`d(ln phi^L - ln phi^V)/d ln P = Z^L - Z^V`) from the Wilson estimate, kept inside a bracket. `None` at or
/// above the critical temperature, or so close below it that no pressure with two distinct roots is found.
///
/// Where the cubic has one root at the current pressure, the root's side decides the move: a volume below the
/// model's critical volume is liquid-like (pressure too high), above it vapour-like (too low). That replaces the
/// spinodal bisection of the design, which needs the covolume and is not part of the model interface.
pub fn pure_saturation(model: &dyn ThermoModel, t: f64, i: usize) -> Result<Option<PureSaturation>, FlashError> {
    let n = model.n_components();
    if i >= n {
        return Err(FlashError::InvalidInput {
            what: "component index",
            value: i as f64,
        });
    }
    let c = model.critical(i);
    if !(t.is_finite() && t > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "temperature, K",
            value: t,
        });
    }
    if t >= c.tc {
        return Ok(None);
    }
    let mut x = vec![0.0; n];
    x[i] = 1.0;
    let vc = model.eval(c.tc, c.pc, &x, RootChoice::MinGibbs)?.v;
    let mut p = math::exp(wilson_ln_k(model, t, c.pc, i).max(-690.0)) * c.pc;
    // Bracket: lo is below the saturation pressure (0 = not known yet), hi above it.
    let (mut lo, mut hi) = (0.0_f64, c.pc);
    if !(p > 0.0 && p < hi) {
        p = 0.5 * hi;
    }
    for it in 1..=300_u32 {
        let liquid = model.eval(t, p, &x, RootChoice::Liquid)?;
        let vapour = model.eval(t, p, &x, RootChoice::Vapour)?;
        let mut next = None;
        if liquid.n_roots < 2 {
            if liquid.v < vc {
                hi = p;
            } else {
                lo = p;
            }
        } else {
            let f = liquid.ln_phi[i] - vapour.ln_phi[i];
            if f.abs() < 1e-12 {
                return Ok(Some(PureSaturation {
                    p,
                    liquid,
                    vapour,
                    iterations: it,
                }));
            }
            // f > 0: the liquid has the higher fugacity, the vapour is stable, P is below saturation.
            if f > 0.0 {
                lo = p;
            } else {
                hi = p;
            }
            let pn = p * math::exp(-f / (liquid.z - vapour.z));
            if pn > lo && pn < hi {
                next = Some(pn);
            }
            if hi - lo <= 4.0 * f64::EPSILON * hi {
                // The bracket has closed on the root: f is at its rounding floor.
                return Ok(Some(PureSaturation {
                    p,
                    liquid,
                    vapour,
                    iterations: it,
                }));
            }
        }
        if hi - lo <= 4.0 * f64::EPSILON * hi {
            // Closed without ever seeing two roots: too near the critical point to resolve.
            return Ok(None);
        }
        p = next.unwrap_or(if lo > 0.0 { (lo * hi).sqrt() } else { 0.1 * p });
        if !(p > 0.0) {
            return Ok(None);
        }
    }
    Err(FlashError::NotConverged {
        what: "pure-component saturation pressure",
        iterations: 300,
    })
}

/// A two-phase state: phase I (`x`, the liquid in the usual case) and phase II (`y`), both at their lower-Gibbs
/// root.
#[derive(Debug, Clone)]
struct Split {
    /// Fraction of phase II, and of phase I (each computed directly, not as one minus the other).
    beta: f64,
    lfrac: f64,
    x: Vec<f64>,
    y: Vec<f64>,
    l: PhaseEval,
    v: PhaseEval,
    /// `ln(y_i phi_i^II) - ln(x_i phi_i^I)` per present component.
    g: Vec<f64>,
    gmax: f64,
    /// Gibbs energy minus that of the feed as one phase, over RT.
    dg: f64,
    /// `n_total d ln phi_i / d n_j` of the two phases (present components), when asked for.
    derivs: Option<(DenseMatrix, DenseMatrix)>,
}

struct Ctx<'a> {
    model: &'a dyn ThermoModel,
    t: f64,
    p: f64,
    nc: usize,
    present: &'a [usize],
    /// Normalised feed, full length.
    z: &'a [f64],
    /// `d_i = ln z_i + ln phi_i(z)`, full length (0 for absent components).
    d: Vec<f64>,
}

/// Mole numbers of phase I and phase II (present components).
type Moles = (Vec<f64>, Vec<f64>);

enum SsEnd {
    Converged(Box<Split>),
    ToNewton(Box<Split>),
    /// Step 2: after the first steps the split does not prove instability.
    NoProof,
    Vanished,
    Trivial,
}

enum NewtonEnd {
    Converged(Box<Split>),
    Vanished,
    Trivial,
}

impl Ctx<'_> {
    /// The two-phase state with phase compositions `x`, `y` (full length, normalised) and fraction `beta`.
    fn split(&self, (beta, lfrac): (f64, f64), x: Vec<f64>, y: Vec<f64>, derivs: bool) -> Result<Split, FlashError> {
        let (l, v, dn) = if derivs {
            let (l, dl) = self.model.eval_with_derivs(self.t, self.p, &x, RootChoice::MinGibbs)?;
            let (v, dv) = self.model.eval_with_derivs(self.t, self.p, &y, RootChoice::MinGibbs)?;
            let m = self.present.len();
            let (mut a, mut b) = (DenseMatrix::zeros(m), DenseMatrix::zeros(m));
            for (r, &i) in self.present.iter().enumerate() {
                for (c, &j) in self.present.iter().enumerate() {
                    a[(r, c)] = dl.dlnphi_dn[(i, j)];
                    b[(r, c)] = dv.dlnphi_dn[(i, j)];
                }
            }
            (l, v, Some((a, b)))
        } else {
            (
                self.model.eval(self.t, self.p, &x, RootChoice::MinGibbs)?,
                self.model.eval(self.t, self.p, &y, RootChoice::MinGibbs)?,
                None,
            )
        };
        let mut g = Vec::with_capacity(self.present.len());
        let mut gmax = 0.0_f64;
        let (mut gl, mut gv) = (0.0, 0.0);
        for &i in self.present {
            let fl = math::ln(x[i]) + l.ln_phi[i];
            let fv = math::ln(y[i]) + v.ln_phi[i];
            g.push(fv - fl);
            gmax = gmax.max((fv - fl).abs());
            gl += x[i] * (fl - self.d[i]);
            gv += y[i] * (fv - self.d[i]);
        }
        let dg = lfrac * gl + beta * gv;
        if !(gmax.is_finite() && dg.is_finite()) {
            return Err(FlashError::InvalidInput {
                what: "two-phase state (not finite)",
                value: gmax,
            });
        }
        Ok(Split {
            beta,
            lfrac,
            x,
            y,
            l,
            v,
            g,
            gmax,
            dg,
            derivs: dn,
        })
    }

    /// Rachford-Rice and the phase evaluations for `ln K`; `None` when the K-values are all on one side of 1.
    fn at_k(&self, ln_k: &[f64], beta_start: Option<f64>) -> Result<Option<Split>, FlashError> {
        let mut k = vec![1.0; self.nc];
        for (m, &i) in self.present.iter().enumerate() {
            k[i] = math::exp(ln_k[m]);
        }
        let o = RachfordRiceOptions {
            beta_start,
            ..Default::default()
        };
        match rachford_rice(self.z, &k, &o)? {
            RachfordRice::TwoPhase(s) => Ok(Some(self.split((s.beta, s.liquid), s.x, s.y, false)?)),
            RachfordRice::AllAboveOne | RachfordRice::AllBelowOne => Ok(None),
        }
    }

    /// Successive substitution with dominant-eigenvalue extrapolation (8.2 steps 2, 4, 5).
    fn successive(
        &self,
        mut ln_k: Vec<f64>,
        need_proof: bool,
        o: &FlashOptions,
        diag: &mut FlashDiagnostics,
    ) -> Result<SsEnd, FlashError> {
        let m = self.present.len();
        let mut history: Vec<Vec<f64>> = vec![ln_k.clone()];
        let mut proof_pending = need_proof;
        let limit = o.max_ss + if need_proof { o.ss_first } else { 0 };
        let (mut outside, mut plain) = (0_usize, 0_usize);
        let mut prev_lambda: Option<f64> = None;
        let mut beta_prev = None;
        let mut last: Option<Split> = None;
        for step in 1..=limit {
            let Some(s) = self.at_k(&ln_k, beta_prev)? else {
                return Ok(if proof_pending { SsEnd::NoProof } else { SsEnd::Vanished });
            };
            diag.ss_iterations += 1;
            beta_prev = Some(s.beta);
            let inside = s.beta > 0.0 && s.beta < 1.0;
            outside = if inside { 0 } else { outside + 1 };
            if inside && s.gmax < o.tol {
                return Ok(SsEnd::Converged(Box::new(s)));
            }
            // ln K <- ln phi^I(x) - ln phi^II(y), which is the old ln K minus g.
            let new: Vec<f64> = self.present.iter().map(|&i| s.l.ln_phi[i] - s.v.ln_phi[i]).collect();
            let norm2: f64 = new.iter().map(|v| v * v).sum();
            if proof_pending && step >= o.ss_first {
                if !(inside && s.dg < DG_PROOF) {
                    return Ok(SsEnd::NoProof);
                }
                proof_pending = false;
            }
            if norm2 < TRIVIAL {
                return Ok(if proof_pending { SsEnd::NoProof } else { SsEnd::Trivial });
            }
            if outside >= 3 {
                return Ok(if proof_pending { SsEnd::NoProof } else { SsEnd::Vanished });
            }
            let dmax = (0..m).map(|k| (new[k] - ln_k[k]).abs()).fold(0.0_f64, f64::max);
            if !proof_pending && inside && dmax < 1e-3 {
                return Ok(SsEnd::ToNewton(Box::new(s)));
            }
            ln_k = new;
            history.push(ln_k.clone());
            plain += 1;
            let dg_here = if inside { Some(s.dg) } else { None };
            last = inside.then_some(s);
            // Dominant-eigenvalue extrapolation after every `dem_every` plain steps.
            if plain >= o.dem_every && history.len() >= 3 {
                plain = 0;
                let h = &history[history.len() - 3..];
                let (mut dd, mut dd1) = (0.0, 0.0);
                for ((h0, h1), h2) in h[0].iter().zip(&h[1]).zip(&h[2]) {
                    let dk = h2 - h1;
                    let dk1 = h1 - h0;
                    dd += dk * dk;
                    dd1 += dk * dk1;
                }
                if dd1 != 0.0 {
                    let lambda = dd / dd1;
                    if lambda > 0.95
                        && !proof_pending
                        && let Some(s) = last
                    {
                        return Ok(SsEnd::ToNewton(Box::new(s)));
                    }
                    let steady = prev_lambda.is_none_or(|p| (lambda - p).abs() < 0.05);
                    if lambda > 0.0 && lambda < 1.0 && steady {
                        let f = lambda / (1.0 - lambda);
                        let cand: Vec<f64> = (0..m).map(|k| h[2][k] + (h[2][k] - h[1][k]) * f).collect();
                        // Dropped where a K-value overflows: an optional shortcut must not end the flash (D234).
                        let usable = cand.iter().all(|c| {
                            let k = math::exp(*c);
                            k.is_finite() && k > 0.0
                        });
                        // Accepted only if the Gibbs energy of the two-phase system did not increase.
                        if usable
                            && let (Some(c), Some(g0)) = (self.at_k(&cand, beta_prev)?, dg_here)
                            && c.beta > 0.0
                            && c.beta < 1.0
                            && c.dg <= g0
                        {
                            ln_k = cand;
                            history.clear();
                            history.push(ln_k.clone());
                            diag.dem_extrapolations += 1;
                        }
                    }
                    prev_lambda = Some(lambda);
                }
            }
        }
        Ok(match last {
            Some(s) if !proof_pending => SsEnd::ToNewton(Box::new(s)),
            _ if proof_pending => SsEnd::NoProof,
            _ => SsEnd::Vanished,
        })
    }

    /// The two-phase state for the mole numbers `l` (phase I) and `v` (phase II) of the present components,
    /// `l_i + v_i = z_i`. Both are carried, never one as `z - ` the other: a component almost entirely in one
    /// phase would lose the digits of its small amount in the other (a heavy component at 1e-8 in the light phase
    /// left the fugacity residual at 1e-9; found by the random-mixture test).
    fn at_lv(&self, l: &[f64], v: &[f64]) -> Result<Split, FlashError> {
        let (mut beta, mut lsum) = (0.0, 0.0);
        for (li, vi) in l.iter().zip(v) {
            beta += vi;
            lsum += li;
        }
        let (mut x, mut y) = (vec![0.0; self.nc], vec![0.0; self.nc]);
        for (m, &i) in self.present.iter().enumerate() {
            y[i] = v[m] / beta;
            x[i] = l[m] / lsum;
        }
        // The fraction of phase II from both sums, so that neither phase amount comes from a subtraction.
        let n = beta + lsum;
        self.split((beta / n, lsum / n), x, y, true)
    }

    /// Gibbs-energy minimisation by Newton's method in the phase II mole numbers, inside a trust region
    /// (8.2 step 5). Every accepted iterate has a lower Gibbs energy than the one before.
    fn newton(
        &self,
        (l0, v0): Moles,
        trivial_exit: bool,
        o: &FlashOptions,
        diag: &mut FlashDiagnostics,
    ) -> Result<NewtonEnd, FlashError> {
        let m = v0.len();
        let (mut l, mut v) = (l0, v0);
        let mut pt = self.at_lv(&l, &v)?;
        let mut radius = 1.0_f64;
        let mut pinned = 0_usize;
        let mut ss_run = 0_usize;
        for it in 0..2 * o.max_newton {
            if pt.gmax < o.tol {
                return Ok(NewtonEnd::Converged(Box::new(pt)));
            }
            if trivial_exit {
                let norm2: f64 = self
                    .present
                    .iter()
                    .map(|&i| {
                        let k = math::ln(pt.y[i] / pt.x[i]);
                        k * k
                    })
                    .sum();
                if norm2 < TRIVIAL {
                    return Ok(NewtonEnd::Trivial);
                }
            }
            diag.newton_iterations += 1;
            let Some((pl, pv)) = pt.derivs.as_ref() else {
                break;
            };
            let (mut b, mut lb) = (0.0, 0.0);
            for (li, vi) in l.iter().zip(&v) {
                b += vi;
                lb += li;
            }
            // Scaled variables theta_i = v_i / s_i, s_i = sqrt(l_i v_i / z_i): the ideal part of the scaled
            // Hessian has a unit diagonal [MM07 ch. 10].
            let s: Vec<f64> = self
                .present
                .iter()
                .enumerate()
                .map(|(k, &i)| (l[k] * v[k] / self.z[i]).sqrt())
                .collect();
            let g: Vec<f64> = (0..m).map(|k| s[k] * pt.g[k]).collect();
            let mut h = DenseMatrix::zeros(m);
            for (r, &i) in self.present.iter().enumerate() {
                for c in 0..m {
                    let mut e = -1.0 / b - 1.0 / lb + pv[(r, c)] / b + pl[(r, c)] / lb;
                    if r == c {
                        e += 1.0 / (b * pt.y[i]) + 1.0 / (lb * pt.x[i]);
                    }
                    h[(r, c)] = s[r] * e * s[c];
                }
            }
            let step = trust_region_step(&h, &g, radius)?;
            // No v_i may move more than 90 % of the way to a bound (0 or z_i).
            let mut cut = 1.0_f64;
            for k in 0..m {
                let dv = s[k] * step.d[k];
                let room = if dv < 0.0 { v[k] } else { l[k] };
                if dv.abs() > 0.9 * room {
                    cut = cut.min(0.9 * room / dv.abs());
                }
            }
            // A trace component whose Newton step would take it most of the way to zero (a heavy component at
            // 1e-50 in an aqueous phase whose equilibrium amount is 1e-90) cuts the whole step to a few per cent
            // and shrinks only tenfold per iteration. A successive-substitution step from the current phases moves
            // every ln K by its full residual and is taken when it lowers G (D109).
            // Where the bound that cuts the step is not that of a trace, those steps crawl (glycol with crude: 1.5 % of
            // the way each, 57 to 233 of them). The second round breaks each run of them with a Newton step whose
            // trust region ends inside the bounds. The first round is left as it was, so no flash that ends there
            // changes (D234).
            if cut < SS_CUT && it >= o.max_newton && ss_run >= SS_RUN {
                ss_run = 0;
                radius = 0.5 * cut * step.norm;
                continue;
            }
            if cut < SS_CUT
                && let Some(ss) = self.ss_step(&pt)?
                && ss.dg < pt.dg
            {
                diag.ss_iterations += 1;
                ss_run += 1;
                (l, v) = moles_of(self.present, &ss);
                pt = self.at_lv(&l, &v)?;
                continue;
            }
            ss_run = 0;
            let mut gd = 0.0;
            for (gk, dk) in g.iter().zip(&step.d) {
                gd += gk * dk;
            }
            let dhd = -2.0 * (step.predicted + gd);
            let predicted = -(cut * gd + 0.5 * cut * cut * dhd);
            let vn: Vec<f64> = (0..m).map(|k| v[k] + cut * s[k] * step.d[k]).collect();
            let ln: Vec<f64> = (0..m).map(|k| l[k] - cut * s[k] * step.d[k]).collect();
            let cand = self.at_lv(&ln, &vn)?;
            // The decrease of G. For a small step the difference of the two values is below their rounding (a
            // split of 1e-7 of the feed changes G by 1e-15), so the decrease is then taken from the gradients at
            // both ends, -(g_old + g_new) . dv / 2: the trapezoidal rule, exact to third order in the step and
            // resolved to the rounding of the gradient, not of G.
            let actual = if predicted > 1e-9 {
                pt.dg - cand.dg
            } else {
                let mut a = 0.0;
                for k in 0..m {
                    a -= 0.5 * (pt.g[k] + cand.g[k]) * (vn[k] - v[k]);
                }
                a
            };
            // At the end of the iteration a step may move only a trace (n-eicosane at 1e-103 in an aqueous phase):
            // its predicted decrease (1e-39) is below the rounding of even the trapezoidal rule, which then shows a
            // decrease or an increase at random. An unshifted, uncut Newton step whose predicted decrease is that small
            // is accepted on the residual instead, as in the stability test (THERMO-DESIGN 7.6 item 3; D109).
            let tiny = step.lambda == 0.0 && cut >= 1.0 && predicted <= TINY_PREDICTED * pt.dg.abs().max(1.0);
            let accept = if tiny { cand.gmax < pt.gmax } else { actual > 0.0 };
            if accept {
                if cut >= 1.0 && actual > 0.75 * predicted {
                    radius *= 2.0;
                }
                v = vn;
                l = ln;
                pt = cand;
                pinned = if pt.beta < 1e-13 || pt.lfrac < 1e-13 {
                    pinned + 1
                } else {
                    0
                };
                if pinned >= 3 {
                    return Ok(NewtonEnd::Vanished);
                }
            } else {
                radius = 0.25 * radius.min(cut * step.norm);
                if radius < 1e-14 {
                    break;
                }
            }
        }
        if pt.gmax < o.tol {
            return Ok(NewtonEnd::Converged(Box::new(pt)));
        }
        Err(FlashError::NotConverged {
            what: "PT flash (Newton)",
            iterations: diag.newton_iterations as u32,
        })
    }

    /// One successive-substitution step from the split `pt`: `ln K_i = ln phi_i^I(x) - ln phi_i^II(y)`, then
    /// Rachford-Rice; `None` when it leaves the two-phase region.
    fn ss_step(&self, pt: &Split) -> Result<Option<Split>, FlashError> {
        let ln_k: Vec<f64> = self.present.iter().map(|&i| pt.l.ln_phi[i] - pt.v.ln_phi[i]).collect();
        Ok(self
            .at_k(&ln_k, Some(pt.beta))?
            .filter(|s| s.beta > 0.0 && s.beta < 1.0))
    }

    /// A two-phase start from an unstable trial phase `w` (amounts, full length): a small amount of the trial
    /// composition split off the feed, halved until the Gibbs energy is below the feed's. Such an amount exists
    /// because the slope of the Gibbs energy at zero amount is the tangent plane distance, which is negative.
    fn start_from_trial(&self, w: &[f64]) -> Result<Option<Moles>, FlashError> {
        let mut total = 0.0;
        for &i in self.present {
            total += w[i];
        }
        let comp: Vec<f64> = self.present.iter().map(|&i| w[i] / total).collect();
        let mut eps = 1.0_f64;
        for (k, &i) in self.present.iter().enumerate() {
            eps = eps.min(self.z[i] / comp[k]);
        }
        eps *= 0.5;
        for _ in 0..200 {
            let v: Vec<f64> = comp.iter().map(|c| eps * c).collect();
            let l: Vec<f64> = self.present.iter().zip(&v).map(|(&i, vi)| self.z[i] - vi).collect();
            if self.at_lv(&l, &v)?.dg < 0.0 {
                return Ok(Some((l, v)));
            }
            eps *= 0.5;
        }
        Ok(None)
    }
}

/// How loosely a phase is packed: its EOS molar volume over its covolume, v / b (D163). Of phases in equilibrium the
/// largest is the vapour candidate. Not the largest Z: at one T and P that is the largest molar volume, which a heavy
/// oil has beside a gas. Not the lowest mass density: dense carbon dioxide is heavier than the water beside it.
pub(crate) fn looseness(model: &dyn ThermoModel, ev: &PhaseEval, x: &[f64]) -> f64 {
    ev.v / model.covolume(x)
}

fn single_phase(
    model: &dyn ThermoModel,
    (t, p): (f64, f64),
    z: &[f64],
    eval: PhaseEval,
    root: RootChoice,
    diag: FlashDiagnostics,
    notes: Vec<String>,
) -> Result<PtFlash, FlashError> {
    let label = model.label(t, p, z, root)?;
    Ok(PtFlash {
        t,
        p,
        beta: if label == PhaseLabel::Vapour { 1.0 } else { 0.0 },
        phases: vec![FlashPhase {
            label,
            fraction: 1.0,
            x: z.to_vec(),
            eval,
        }],
        diagnostics: diag,
        free_water: None,
        notes,
    })
}

/// PT flash of the feed `z` (THERMO-DESIGN 8.2 and 9): one phase, or up to `o.max_phases` (three by default)
/// phases in equilibrium. `z` must sum to one within 1e-6 (it is then normalised). A result is never a state that
/// did not converge.
pub fn flash_pt(model: &dyn ThermoModel, t: f64, p: f64, z: &[f64], o: &FlashOptions) -> Result<PtFlash, FlashError> {
    let base = flash_two(model, t, p, z, o)?;
    if o.max_phases <= 2 {
        return Ok(base);
    }
    let total: f64 = z.iter().sum();
    let zn: Vec<f64> = z
        .iter()
        .map(|v| if v / total >= ABSENT { v / total } else { 0.0 })
        .collect();
    crate::multiphase::add_phases(model, &zn, base, o)
}

/// The two-phase flash of THERMO-DESIGN 8.2.
fn flash_two(model: &dyn ThermoModel, t: f64, p: f64, z: &[f64], o: &FlashOptions) -> Result<PtFlash, FlashError> {
    let nc = model.n_components();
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
    if let Some(k) = &o.k_start
        && (k.len() != nc || k.iter().any(|v| !(v.is_finite() && *v > 0.0)))
    {
        return Err(FlashError::InvalidInput {
            what: "warm-start K-values",
            value: k.len() as f64,
        });
    }
    let zn: Vec<f64> = z
        .iter()
        .map(|v| if v / total >= ABSENT { v / total } else { 0.0 })
        .collect();
    let present: Vec<usize> = (0..nc).filter(|&i| zn[i] > 0.0).collect();
    let mut diag = FlashDiagnostics {
        route: Route::SinglePhase,
        ss_iterations: 0,
        dem_extrapolations: 0,
        newton_iterations: 0,
        residual: 0.0,
        dg: 0.0,
        stability: None,
    };

    // 8.6: one component.
    if let Some(&i) = present.iter().find(|&&i| zn[i] > 1.0 - PURE) {
        diag.route = Route::Pure;
        let mut x = vec![0.0; nc];
        x[i] = 1.0;
        let mut notes = Vec::new();
        let root = match pure_saturation(model, t, i)? {
            Some(sat) if p > sat.p * (1.0 + 1e-12) => RootChoice::Liquid,
            Some(sat) if p < sat.p * (1.0 - 1e-12) => RootChoice::Vapour,
            Some(_) => {
                notes.push(
                    "pure component at its saturation pressure: the vapour fraction is not determined by T and P; \
                     the phase of lower Gibbs energy is returned"
                        .to_owned(),
                );
                RootChoice::MinGibbs
            }
            None => RootChoice::MinGibbs,
        };
        let eval = model.eval(t, p, &x, root)?;
        return single_phase(model, (t, p), &x, eval, root, diag, notes);
    }

    let feed = model.eval(t, p, &zn, RootChoice::MinGibbs)?;
    let mut d = vec![0.0; nc];
    for &i in &present {
        d[i] = math::ln(zn[i]) + feed.ln_phi[i];
    }
    let ctx = Ctx {
        model,
        t,
        p,
        nc,
        present: &present,
        z: &zn,
        d,
    };
    // Mole numbers of both phases from a Rachford-Rice state.
    let v_of = |s: &Split| -> Moles {
        (
            present.iter().map(|&i| s.lfrac * s.x[i]).collect(),
            present.iter().map(|&i| s.beta * s.y[i]).collect(),
        )
    };

    // Steps 1, 2, 4, 5: from Wilson (or warm-start) K-values.
    let ln_k0: Vec<f64> = present
        .iter()
        .map(|&i| match &o.k_start {
            Some(k) => math::ln(k[i]),
            None => wilson_ln_k(model, t, p, i),
        })
        .collect();
    let mut found: Option<(Split, Route)> = None;
    match ctx.successive(ln_k0, true, o, &mut diag)? {
        SsEnd::Converged(s) => found = Some((*s, Route::SuccessiveSubstitution)),
        SsEnd::ToNewton(s) => {
            if let NewtonEnd::Converged(s) = ctx.newton(v_of(&s), true, o, &mut diag)? {
                found = Some((*s, Route::Newton));
            }
        }
        SsEnd::NoProof | SsEnd::Vanished | SsEnd::Trivial => {}
    }
    // A converged split above the feed's Gibbs energy is a local solution, not the answer.
    if found.as_ref().is_some_and(|(s, _)| !(s.dg < 0.0)) {
        found = None;
    }

    let mut notes = Vec::new();
    if found.is_none() {
        // Step 3: the stability analysis decides.
        let analysis = stability(model, t, p, &zn, &o.stability)?;
        let trial = match &analysis.verdict {
            StabilityVerdict::Stable => None,
            StabilityVerdict::Unstable { trials } => trials.first().cloned(),
        };
        diag.stability = Some(analysis);
        let Some(trial) = trial else {
            diag.route = Route::SinglePhase;
            return single_phase(model, (t, p), &zn, feed, RootChoice::MinGibbs, diag, notes);
        };
        // K-values from the trial: the less dense of trial and feed is phase II.
        let mut wsum = 0.0;
        for &i in &present {
            wsum += trial.w[i];
        }
        let wx: Vec<f64> = (0..nc).map(|i| trial.w[i] / wsum).collect();
        let trial_eval = model.eval(t, p, &wx, RootChoice::MinGibbs)?;
        let lighter = trial_eval.v > feed.v;
        let ln_k: Vec<f64> = present
            .iter()
            .map(|&i| {
                let r = math::ln(trial.w[i] / zn[i]);
                if lighter { r } else { -r }
            })
            .collect();
        match ctx.successive(ln_k, false, o, &mut diag)? {
            SsEnd::Converged(s) => found = Some((*s, Route::SuccessiveSubstitution)),
            SsEnd::ToNewton(s) => {
                if let NewtonEnd::Converged(s) = ctx.newton(v_of(&s), true, o, &mut diag)? {
                    found = Some((*s, Route::Newton));
                }
            }
            SsEnd::NoProof | SsEnd::Vanished | SsEnd::Trivial => {}
        }
        if found.as_ref().is_some_and(|(s, _)| !(s.dg < 0.0)) {
            found = None;
        }
        if found.is_none() {
            // Last resort (8.2 step 6, 8.3): Newton from the trial phase itself, which starts below the feed's
            // Gibbs energy and can only go down, so it cannot return to the single phase.
            if let Some(v0) = ctx.start_from_trial(&trial.w)?
                && let NewtonEnd::Converged(s) = ctx.newton(v0, false, o, &mut diag)?
            {
                found = Some((*s, Route::NewtonFromTrial));
            }
        }
        if found.is_none() {
            // Unstable by a margin too small to resolve a second phase from: the feed is within rounding of a
            // phase boundary or of the critical point.
            notes.push(format!(
                "the stability analysis finds tm = {:e}, but no two-phase state of lower Gibbs energy could be \
                 resolved: reported as one phase (at a phase boundary or critical point to within rounding)",
                trial.tm
            ));
            diag.route = Route::SinglePhase;
            return single_phase(model, (t, p), &zn, feed, RootChoice::MinGibbs, diag, notes);
        }
    }

    let Some((s, route)) = found else {
        return Err(FlashError::NotConverged {
            what: "PT flash",
            iterations: diag.newton_iterations as u32,
        });
    };
    diag.route = route;
    diag.residual = s.gmax;
    diag.dg = s.dg;
    // Step 6: the more loosely packed phase is the vapour (D163).
    let (vap, liq) = if looseness(model, &s.v, &s.y) >= looseness(model, &s.l, &s.x) {
        ((s.beta, s.y, s.v), (s.lfrac, s.x, s.l))
    } else {
        ((s.lfrac, s.x, s.l), (s.beta, s.y, s.v))
    };
    Ok(PtFlash {
        t,
        p,
        beta: vap.0,
        phases: vec![
            FlashPhase {
                label: PhaseLabel::Vapour,
                fraction: vap.0,
                x: vap.1,
                eval: vap.2,
            },
            FlashPhase {
                label: PhaseLabel::Liquid,
                fraction: liq.0,
                x: liq.1,
                eval: liq.2,
            },
        ],
        diagnostics: diag,
        free_water: None,
        notes,
    })
}
