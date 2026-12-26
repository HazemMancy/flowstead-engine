//! The three-phase PT flash (docs/THERMO-DESIGN.md section 9; task M4-1).
//!
//! Michelsen, M.L., "The isothermal flash problem. Part I. Stability" and "Part II. Phase-split calculation",
//! Fluid Phase Equilib. 9 (1982) 1-19, 21-40; Michelsen, M.L., "Calculation of multiphase equilibrium", Comput.
//! Chem. Eng. 18 (1994) 545-550 (the function Q); Michelsen and Mollerup, Thermodynamic Models: Fundamentals and
//! Computational Aspects, 2nd ed. (2007), chapter 11.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Stability-driven phase addition. The two-phase result of [`crate::pt`] (or its single phase) is tested for an
//! additional phase with the tangent plane of one of its phases, using the full trial list of THERMO-DESIGN 7.2
//! (items 4 and 5: pure-component trials, the existing phases, `z K^(1/3)` and `z / K^(1/3)`). An unstable trial
//! becomes a new phase; the split is solved by successive substitution with the multiphase Rachford-Rice of
//! Michelsen (minimisation of Q, active set on `beta_k = 0`), then by second-order minimisation of G in the mole
//! numbers of all phases but one, inside a trust region. A phase whose amount goes to zero, or that merges with
//! another, is removed and the reduced state solved and tested again. At most three fluid phases.

use crate::FlashError;
use crate::pt::{FlashDiagnostics, FlashOptions, FlashPhase, PtFlash, Route};
use crate::stability::{StabilityOptions, StabilityVerdict, stability};
use fs_numerics::{DenseMatrix, lu_solve, math, trust_region_step};
use fs_thermo::{PhaseEval, PhaseLabel, RootChoice, ThermoModel};
use std::cell::RefCell;

/// Two phases have merged when `sum (ln x_ik / x_il)^2` is below this (as 8.2 step 6).
const TRIVIAL: f64 = 1e-8;
/// A stationary point of the stability test whose composition is this close to an existing phase
/// (`sum (w_i - x_i)^2`) is that phase, not a new one (THERMO-DESIGN 9 step 2).
const SAME_PHASE: f64 = 1e-10;
/// The new state must lower the Gibbs energy by more than this (in RT per mole of feed) to replace the old one.
const DG_GAIN: f64 = 1e-12;
/// Successive-substitution steps of the multiphase split before Newton takes over.
const MAX_SS: usize = 30;
/// Passes of phase addition and removal.
const MAX_PASSES: usize = 4;
/// Newton iterations of Q's minimisation.
const Q_MAX_ITER: usize = 200;
/// Q's minimum: the largest free gradient component below this.
const Q_GRAD_TOL: f64 = 1e-14;
/// A stop short of `Q_GRAD_TOL` is accepted only where the decrease of Q the Newton step predicts is at most this
/// times `max(|Q|, 1)`: 8 ulp, below which no step can change the rounded Q (D118).
const Q_ROUNDING: f64 = 8.0 * f64::EPSILON;
/// The error where Q's minimisation stops with a decrease left above rounding (D118).
const Q_WHAT: &str = "multiphase Rachford-Rice (minimisation of Q)";

/// An N-phase state: mole numbers of the present components in every phase, carried for every phase (none as the
/// feed minus the others, see `pt.rs`, `at_lv`).
#[derive(Debug, Clone)]
struct State {
    beta: Vec<f64>,
    /// Mole fractions, full length.
    x: Vec<Vec<f64>>,
    ev: Vec<PhaseEval>,
    /// `ln x_i + ln phi_i` per phase, present components.
    lnf: Vec<Vec<f64>>,
    /// `max |ln f_ik - ln f_i0|` over the phases k >= 1.
    gmax: f64,
    /// Gibbs energy minus that of the feed as one phase, over RT, per mole of feed.
    dg: f64,
    /// `n_total d ln phi_i / d n_j` of every phase (present components), when asked for.
    derivs: Option<Vec<DenseMatrix>>,
}

enum End {
    Converged(Box<State>),
    /// Phase k left the solution (amount to zero, or merged with another phase).
    Lost(usize),
    Failed,
}

/// What the screen of the pure trials needs (D234): the state, and ln phi of the pure compounds, each computed once per flash.
pub(crate) struct Screen {
    t: f64,
    p: f64,
    pure: RefCell<Vec<Option<f64>>>,
}

impl Screen {
    pub(crate) fn new(t: f64, p: f64, n: usize) -> Self {
        Self {
            t,
            p,
            pure: RefCell::new(vec![None; n]),
        }
    }

    /// NaN where the model has no answer for the pure compound.
    fn pure(&self, model: &dyn ThermoModel, i: usize) -> f64 {
        let mut pure = self.pure.borrow_mut();
        *pure[i].get_or_insert_with(|| model.pure_ln_phi(self.t, self.p, i).unwrap_or(f64::NAN))
    }
}

/// Largest distance d of a pure compound above the tangent plane of a phase at which its trial is worth running, and how many
/// such trials at most (D234). In 48,000 random states no trial with d above 7.55 found a phase.
const PURE_D_MAX: f64 = 8.0;
const PURE_MOST: usize = 2;

struct Ctx<'a> {
    screen: Screen,
    model: &'a dyn ThermoModel,
    t: f64,
    p: f64,
    nc: usize,
    present: Vec<usize>,
    /// Normalised feed, full length.
    z: &'a [f64],
    /// `ln z_i + ln phi_i(z)`, full length.
    d: Vec<f64>,
}

impl Ctx<'_> {
    fn at_moles(&self, n: Vec<Vec<f64>>, derivs: bool) -> Result<State, FlashError> {
        let np = n.len();
        let sums: Vec<f64> = n.iter().map(|nk| nk.iter().sum::<f64>()).collect();
        let total: f64 = sums.iter().sum();
        let mut x = vec![vec![0.0; self.nc]; np];
        for k in 0..np {
            for (m, &i) in self.present.iter().enumerate() {
                x[k][i] = n[k][m] / sums[k];
            }
        }
        let mut ev = Vec::with_capacity(np);
        let mut dn = Vec::with_capacity(np);
        for xk in &x {
            if derivs {
                let (e, de) = self.model.eval_with_derivs(self.t, self.p, xk, RootChoice::MinGibbs)?;
                let mm = self.present.len();
                let mut a = DenseMatrix::zeros(mm);
                for (r, &i) in self.present.iter().enumerate() {
                    for (c, &j) in self.present.iter().enumerate() {
                        a[(r, c)] = de.dlnphi_dn[(i, j)];
                    }
                }
                ev.push(e);
                dn.push(a);
            } else {
                ev.push(self.model.eval(self.t, self.p, xk, RootChoice::MinGibbs)?);
            }
        }
        let lnf: Vec<Vec<f64>> = (0..np)
            .map(|k| {
                self.present
                    .iter()
                    .map(|&i| math::ln(x[k][i]) + ev[k].ln_phi[i])
                    .collect()
            })
            .collect();
        let mut gmax = 0.0_f64;
        let mut dg = 0.0;
        for k in 0..np {
            for (m, &i) in self.present.iter().enumerate() {
                if k > 0 {
                    gmax = gmax.max((lnf[k][m] - lnf[0][m]).abs());
                }
                dg += n[k][m] * (lnf[k][m] - self.d[i]);
            }
        }
        dg /= total;
        if !(gmax.is_finite() && dg.is_finite()) {
            return Err(FlashError::InvalidInput {
                what: "multiphase state (not finite)",
                value: gmax,
            });
        }
        Ok(State {
            beta: sums.iter().map(|s| s / total).collect(),
            x,
            ev,
            lnf,
            gmax,
            dg,
            derivs: derivs.then_some(dn),
        })
    }

    /// Successive substitution with the multiphase Rachford-Rice, from the compositions `x` (full length) and the
    /// phase fractions `beta` (a start for Q's minimisation), then Newton.
    fn solve(
        &self,
        x: Vec<Vec<f64>>,
        beta: Vec<f64>,
        o: &FlashOptions,
        diag: &mut FlashDiagnostics,
    ) -> Result<End, FlashError> {
        let np = x.len();
        let zp: Vec<f64> = self.present.iter().map(|&i| self.z[i]).collect();
        let mut x = x;
        let mut beta = beta;
        let mut ev: Vec<PhaseEval> = x
            .iter()
            .map(|xk| self.model.eval(self.t, self.p, xk, RootChoice::MinGibbs))
            .collect::<Result<_, _>>()?;
        let mut zero_streak = vec![0_usize; np];
        for step in 1..=MAX_SS {
            let ln_phi: Vec<Vec<f64>> = ev
                .iter()
                .map(|e| self.present.iter().map(|&i| e.ln_phi[i]).collect())
                .collect();
            let (b, xn) = q_rachford_rice(&zp, &ln_phi, &beta)?;
            diag.ss_iterations += 1;
            let mut dmax = 0.0_f64;
            for k in 0..np {
                for (m, &i) in self.present.iter().enumerate() {
                    dmax = dmax.max((math::ln(xn[k][m]) - math::ln(x[k][i])).abs());
                    x[k][i] = xn[k][m];
                }
            }
            beta = b;
            ev = x
                .iter()
                .map(|xk| self.model.eval(self.t, self.p, xk, RootChoice::MinGibbs))
                .collect::<Result<_, _>>()?;
            for k in 0..np {
                zero_streak[k] = if beta[k] > 0.0 { 0 } else { zero_streak[k] + 1 };
                if zero_streak[k] >= 3 {
                    return Ok(End::Lost(k));
                }
            }
            if let Some(k) = self.merged(&x) {
                return Ok(End::Lost(k));
            }
            if beta.iter().all(|&b| b > 0.0) {
                let n = self.balanced(&beta, &x);
                let s = self.at_moles(n.clone(), false)?;
                if s.gmax < o.tol {
                    return Ok(End::Converged(Box::new(s)));
                }
                if dmax < 1e-3 || step == MAX_SS {
                    return self.newton(n, o, diag);
                }
            }
        }
        // Still a phase at zero amount after every step: it is not part of the solution.
        Ok(match beta.iter().position(|&b| !(b > 0.0)) {
            Some(k) => End::Lost(k),
            None => End::Failed,
        })
    }

    /// Mole numbers `beta_k x_ik`, with each component's balance error (Q's minimum is resolved only to about
    /// 1e-14 in `sum_i x_ik`) put on the phase that holds most of it, where it is relatively smallest.
    fn balanced(&self, beta: &[f64], x: &[Vec<f64>]) -> Vec<Vec<f64>> {
        let np = beta.len();
        let mut n: Vec<Vec<f64>> = (0..np)
            .map(|k| self.present.iter().map(|&i| beta[k] * x[k][i]).collect())
            .collect();
        for (c, &i) in self.present.iter().enumerate() {
            let r = (0..np).max_by(|&a, &b| n[a][c].total_cmp(&n[b][c])).unwrap_or(0);
            let others: f64 = (0..np).filter(|&k| k != r).map(|k| n[k][c]).sum();
            n[r][c] = self.z[i] - others;
        }
        n
    }

    /// The first phase (of a pair) whose composition has merged with another's.
    fn merged(&self, x: &[Vec<f64>]) -> Option<usize> {
        for k in 1..x.len() {
            for l in 0..k {
                let d: f64 = self
                    .present
                    .iter()
                    .map(|&i| {
                        let r = math::ln(x[k][i] / x[l][i]);
                        r * r
                    })
                    .sum();
                if d < TRIVIAL {
                    return Some(k);
                }
            }
        }
        None
    }

    /// Gibbs-energy minimisation by Newton's method in the mole numbers, inside a trust region (generalisation of
    /// 8.2 step 5). Every accepted iterate lowers G. For each component the phase that holds most of it is the
    /// dependent one (its amount is the feed minus the others'): a component at 1e-24 in one phase must never be
    /// the remainder of amounts of order 1e-5 in the others, whose rounding alone would swamp it.
    fn newton(&self, n0: Vec<Vec<f64>>, o: &FlashOptions, diag: &mut FlashDiagnostics) -> Result<End, FlashError> {
        let np = n0.len();
        let m = self.present.len();
        let mut n = n0;
        let reference: Vec<usize> = (0..m)
            .map(|c| (0..np).max_by(|&a, &b| n[a][c].total_cmp(&n[b][c])).unwrap_or(0))
            .collect();
        // The variables: (component, phase) for every phase but the component's reference.
        let mut vars: Vec<(usize, usize)> = Vec::with_capacity(m * (np - 1));
        for (c, &r) in reference.iter().enumerate() {
            vars.extend((0..np).filter(|&k| k != r).map(|k| (c, k)));
        }
        let nv = vars.len();
        let mut st = self.at_moles(n.clone(), true)?;
        let mut radius = 1.0_f64;
        let mut pinned = vec![0_usize; np];
        for _ in 0..o.max_newton {
            if st.gmax < o.tol {
                return Ok(End::Converged(Box::new(st)));
            }
            if let Some(k) = self.merged(&st.x) {
                return Ok(End::Lost(k));
            }
            diag.newton_iterations += 1;
            let Some(dn) = st.derivs.as_ref() else {
                break;
            };
            let tot: Vec<f64> = n.iter().map(|nk| nk.iter().sum::<f64>()).collect();
            // d mu_a^k / d n_b^k = (delta_ab / x_a - 1 + n d ln phi_a / d n_b) / N_k.
            let mu = |k: usize, a: usize, b: usize| -> f64 {
                let mut e = (dn[k][(a, b)] - 1.0) / tot[k];
                if a == b {
                    e += 1.0 / n[k][a];
                }
                e
            };
            // Scaled variables: the ideal part of the scaled Hessian has a unit diagonal.
            let mut s = vec![0.0; nv];
            let mut g = vec![0.0; nv];
            for (v, &(c, k)) in vars.iter().enumerate() {
                let r = reference[c];
                s[v] = (n[k][c] * n[r][c] / (n[k][c] + n[r][c])).sqrt();
                g[v] = s[v] * (st.lnf[k][c] - st.lnf[r][c]);
            }
            // d^2 G / d n_ak d n_bl = (delta_kl - delta_k,rb) M^k_ab - (delta_ra,l - delta_ra,rb) M^ra_ab, with
            // the reference amounts dependent.
            let mut h = DenseMatrix::zeros(nv);
            for (va, &(a, k)) in vars.iter().enumerate() {
                let ra = reference[a];
                for (vb, &(b, l)) in vars.iter().enumerate() {
                    let rb = reference[b];
                    let mut e = 0.0;
                    let w1 = f64::from(u8::from(k == l)) - f64::from(u8::from(k == rb));
                    if w1 != 0.0 {
                        e += w1 * mu(k, a, b);
                    }
                    let w2 = f64::from(u8::from(ra == l)) - f64::from(u8::from(ra == rb));
                    if w2 != 0.0 {
                        e -= w2 * mu(ra, a, b);
                    }
                    h[(va, vb)] = s[va] * e * s[vb];
                }
            }
            let step = trust_region_step(&h, &g, radius)?;
            // No amount may fall more than 90 % of the way to zero, in any phase.
            let mut cut = 1.0_f64;
            let mut dref = vec![0.0; m];
            for (v, &(c, k)) in vars.iter().enumerate() {
                let dv = s[v] * step.d[v];
                dref[c] -= dv;
                if dv < 0.0 && -dv > 0.9 * n[k][c] {
                    cut = cut.min(0.9 * n[k][c] / -dv);
                }
            }
            for c in 0..m {
                let r = reference[c];
                if dref[c] < 0.0 && -dref[c] > 0.9 * n[r][c] {
                    cut = cut.min(0.9 * n[r][c] / -dref[c]);
                }
            }
            let mut gd = 0.0;
            for (gk, dk) in g.iter().zip(&step.d) {
                gd += gk * dk;
            }
            let dhd = -2.0 * (step.predicted + gd);
            let predicted = -(cut * gd + 0.5 * cut * cut * dhd);
            let mut cand_n = n.clone();
            for (v, &(c, k)) in vars.iter().enumerate() {
                let dv = cut * s[v] * step.d[v];
                cand_n[k][c] += dv;
                cand_n[reference[c]][c] -= dv;
            }
            let cand = self.at_moles(cand_n.clone(), true)?;
            // As in the two-phase Newton: below 1e-9 the decrease is taken from the gradients at both ends.
            let actual = if predicted > 1e-9 {
                st.dg - cand.dg
            } else {
                let mut a = 0.0;
                for &(c, k) in &vars {
                    let r = reference[c];
                    let g0 = st.lnf[k][c] - st.lnf[r][c];
                    let g1 = cand.lnf[k][c] - cand.lnf[r][c];
                    a -= 0.5 * (g0 + g1) * (cand_n[k][c] - n[k][c]);
                }
                a
            };
            if actual > 0.0 {
                if cut >= 1.0 && actual > 0.75 * predicted {
                    radius *= 2.0;
                }
                n = cand_n;
                st = cand;
                for (k, (pk, b)) in pinned.iter_mut().zip(&st.beta).enumerate() {
                    *pk = if *b < 1e-13 { *pk + 1 } else { 0 };
                    if *pk >= 3 {
                        return Ok(End::Lost(k));
                    }
                }
            } else {
                radius = 0.25 * radius.min(cut * step.norm);
                if radius < 1e-14 {
                    break;
                }
            }
        }
        if st.gmax < o.tol {
            return Ok(End::Converged(Box::new(st)));
        }
        Ok(End::Failed)
    }

    /// Trial phases for the multiphase stability test of a state with phases `x` (THERMO-DESIGN 7.2 items 4 and 5):
    /// those of [`multiphase_trials`].
    fn extra_trials(&self, x: &[Vec<f64>]) -> Vec<Vec<f64>> {
        multiphase_trials(self.model, self.z, &self.present, x, &self.screen)
    }

    /// An unstable trial of the state's reference phase that is not one of its phases, as mole fractions.
    fn new_phase(&self, x: &[Vec<f64>], o: &FlashOptions, standard: bool) -> Result<Option<Vec<f64>>, FlashError> {
        let opts = StabilityOptions {
            extra_trials: self.extra_trials(x),
            standard_trials: standard,
            ..o.stability.clone()
        };
        let a = stability(self.model, self.t, self.p, &x[0], &opts)?;
        let StabilityVerdict::Unstable { trials } = a.verdict else {
            return Ok(None);
        };
        for tr in trials {
            let sum: f64 = self.present.iter().map(|&i| tr.w[i]).sum();
            let w: Vec<f64> = (0..self.nc)
                .map(|i| if self.z[i] > 0.0 { tr.w[i] / sum } else { 0.0 })
                .collect();
            let same = x.iter().any(|xk| {
                let d: f64 = self.present.iter().map(|&i| (w[i] - xk[i]) * (w[i] - xk[i])).sum();
                d < SAME_PHASE
            });
            if !same {
                return Ok(Some(w));
            }
        }
        Ok(None)
    }
}

/// Trial phases for the multiphase stability test of a state with phases `x` (THERMO-DESIGN 7.2 items 4 and 5;
/// M4-1): one pure-component trial for every flagged component, the heaviest and the lightest (by Tc) present
/// with `z_i > 1e-12`; of the other components the two whose pure phase lies lowest above the tangent plane of the reference `x[0]`,
/// d_i = ln phi_i(pure) - ln x_i - ln phi_i(x) below [`PURE_D_MAX`] (D234); the phases other than the reference; and for two
/// phases `z K^(1/3)`, `z / K^(1/3)`. Also used by the envelope's three-phase check (M4-3).
pub(crate) fn multiphase_trials(
    model: &dyn ThermoModel,
    z: &[f64],
    present: &[usize],
    x: &[Vec<f64>],
    screen: &Screen,
) -> Vec<Vec<f64>> {
    let nc = z.len();
    let reference = &x[0];
    let mut pure: Vec<usize> = Vec::new();
    let candidates: Vec<usize> = present.iter().copied().filter(|&i| z[i] > 1e-12).collect();
    let tc = |i: usize| model.critical(i).tc;
    let heaviest = candidates.iter().copied().max_by(|&a, &b| tc(a).total_cmp(&tc(b)));
    let lightest = candidates.iter().copied().min_by(|&a, &b| tc(a).total_cmp(&tc(b)));
    for &i in &candidates {
        if model.multiphase_trial(i) || Some(i) == heaviest || Some(i) == lightest {
            pure.push(i);
        }
    }
    let others: Vec<usize> = candidates.iter().copied().filter(|i| !pure.contains(i)).collect();
    // A reference phase the model cannot evaluate is reported by the stability test itself.
    if !others.is_empty()
        && let Ok(e) = model.eval(screen.t, screen.p, reference, RootChoice::MinGibbs)
    {
        let mut d: Vec<(f64, usize)> = others
            .iter()
            .map(|&i| (screen.pure(model, i) - math::ln(reference[i]) - e.ln_phi[i], i))
            .filter(|(d, _)| *d < PURE_D_MAX)
            .collect();
        d.sort_by(|a, b| a.0.total_cmp(&b.0));
        pure.extend(d.iter().take(PURE_MOST).map(|&(_, i)| i));
    }
    let mut out = Vec::new();
    for &c in &pure {
        let rest = 1.0 - reference[c];
        let w: Vec<f64> = (0..nc)
            .map(|j| {
                if j == c {
                    0.999
                } else if rest > 0.0 {
                    0.001 * reference[j] / rest
                } else {
                    0.0
                }
            })
            .collect();
        out.push(w);
    }
    out.extend(x.iter().skip(1).cloned());
    if let [a, b] = x {
        for sign in [1.0, -1.0] {
            out.push(
                (0..nc)
                    .map(|i| {
                        if z[i] > 0.0 {
                            z[i] * math::exp(sign * math::ln(a[i] / b[i]) / 3.0)
                        } else {
                            0.0
                        }
                    })
                    .collect(),
            );
        }
    }
    out
}

/// Michelsen's multiphase Rachford-Rice [M94]: with the fugacity coefficients `ln_phi[k][m]` of the phases fixed,
/// minimise the convex `Q(beta) = sum_k beta_k - sum_i z_i ln E_i`, `E_i = sum_k beta_k / phi_ik`, over
/// `beta_k >= 0` by Newton's method with an active set. Returns the phase fractions and the compositions
/// `x_ik = z_i / (E_i phi_ik)`, normalised. `phi_ik` are scaled per component by `min_k phi_ik`, which changes
/// Q by a constant only. Converged when the free gradient is below 1e-14, or, where no step changes Q, when the
/// predicted decrease is below Q's rounding (`Q_ROUNDING`); otherwise `FlashError::NotConverged` (D118).
pub(crate) fn q_rachford_rice(
    z: &[f64],
    ln_phi: &[Vec<f64>],
    beta0: &[f64],
) -> Result<(Vec<f64>, Vec<Vec<f64>>), FlashError> {
    let np = ln_phi.len();
    let m = z.len();
    let a: Vec<Vec<f64>> = (0..np)
        .map(|k| {
            (0..m)
                .map(|i| {
                    let lo = (0..np).map(|l| ln_phi[l][i]).fold(f64::INFINITY, f64::min);
                    math::exp(lo - ln_phi[k][i])
                })
                .collect()
        })
        .collect();
    let q_of = |b: &[f64]| -> (f64, Vec<f64>) {
        let e: Vec<f64> = (0..m).map(|i| (0..np).map(|k| b[k] * a[k][i]).sum::<f64>()).collect();
        let mut q: f64 = b.iter().sum();
        for i in 0..m {
            q -= z[i] * math::ln(e[i]);
        }
        (if q.is_nan() { f64::INFINITY } else { q }, e)
    };
    let s0: f64 = beta0.iter().map(|b| b.max(0.0)).sum();
    let mut beta: Vec<f64> = beta0
        .iter()
        .map(|&b| {
            if s0 > 0.0 {
                (b.max(0.0) / s0).max(1e-6)
            } else {
                1.0 / np as f64
            }
        })
        .collect();
    let (mut q, mut e) = q_of(&beta);
    let mut converged = false;
    let mut last_pred = f64::INFINITY;
    for _ in 0..Q_MAX_ITER {
        let mut g = vec![1.0; np];
        let mut h = DenseMatrix::zeros(np);
        for i in 0..m {
            let w = z[i] / e[i];
            for k in 0..np {
                g[k] -= w * a[k][i];
                for l in 0..np {
                    h[(k, l)] += w * a[k][i] * a[l][i] / e[i];
                }
            }
        }
        let mut free: Vec<usize> = (0..np).filter(|&k| beta[k] > 0.0 || g[k] < 0.0).collect();
        let gfree = free.iter().map(|&k| g[k].abs()).fold(0.0_f64, f64::max);
        if gfree < Q_GRAD_TOL {
            converged = true;
            break;
        }
        // The Newton direction on the free set. A phase at zero whose direction points below zero stays at zero and
        // leaves the free set, and the direction is solved again (active set; D118). Without this the step length
        // to the bound was zero and the minimisation stopped where it started.
        let d = loop {
            let nf = free.len();
            let mut hf = DenseMatrix::zeros(nf);
            let mut d: Vec<f64> = free.iter().map(|&k| -g[k]).collect();
            let mut trace = 0.0;
            for (r, &k) in free.iter().enumerate() {
                trace += h[(k, k)];
                for (c, &l) in free.iter().enumerate() {
                    hf[(r, c)] = h[(k, l)];
                }
            }
            for r in 0..nf {
                hf[(r, r)] += 1e-14 * trace;
            }
            lu_solve(&mut hf, &mut d)?;
            let before = free.len();
            let kept: Vec<(usize, f64)> = free
                .iter()
                .zip(&d)
                .filter(|&(&k, &dk)| !(beta[k] <= 0.0 && dk < 0.0))
                .map(|(&k, &dk)| (k, dk))
                .collect();
            if kept.len() == before {
                break d;
            }
            free = kept.iter().map(|&(k, _)| k).collect();
            if free.is_empty() {
                return Err(FlashError::NotConverged {
                    what: Q_WHAT,
                    iterations: Q_MAX_ITER as u32,
                });
            }
        };
        // Decrease of Q the full Newton step predicts (H d = -g on the free set).
        let pred = -0.5 * free.iter().zip(&d).map(|(&k, dk)| g[k] * dk).sum::<f64>();
        last_pred = pred;
        // Longest step that keeps every beta >= 0; the phase that reaches 0 first is set to 0 exactly.
        let mut amax = 1.0_f64;
        let mut hit = None;
        for (r, &k) in free.iter().enumerate() {
            if d[r] < 0.0 && beta[k] + d[r] < 0.0 {
                let s = beta[k] / -d[r];
                if s < amax {
                    amax = s;
                    hit = Some(k);
                }
            }
        }
        let mut alpha = amax;
        let mut stalled = false;
        for halving in 0..60 {
            let mut bn = beta.clone();
            for (r, &k) in free.iter().enumerate() {
                bn[k] = (beta[k] + alpha * d[r]).max(0.0);
            }
            // The full step to the bound: the phase that reaches it is set to zero exactly.
            if halving == 0
                && let Some(k) = hit
            {
                bn[k] = 0.0;
            }
            let (qn, en) = q_of(&bn);
            if qn <= q {
                let moved = bn.iter().zip(&beta).any(|(x, y)| x.to_bits() != y.to_bits());
                beta = bn;
                q = qn;
                e = en;
                stalled = !moved;
                break;
            }
            alpha *= 0.5;
            if alpha < 1e-16 {
                stalled = true;
                break;
            }
        }
        if stalled {
            // No step changes Q (or beta): a stop only where the predicted decrease is below Q's rounding (D118).
            if pred <= Q_ROUNDING * q.abs().max(1.0) {
                converged = true;
                break;
            }
            return Err(FlashError::NotConverged {
                what: Q_WHAT,
                iterations: Q_MAX_ITER as u32,
            });
        }
    }
    if !converged && !(last_pred <= Q_ROUNDING * q.abs().max(1.0)) {
        return Err(FlashError::NotConverged {
            what: Q_WHAT,
            iterations: Q_MAX_ITER as u32,
        });
    }
    let x: Vec<Vec<f64>> = (0..np)
        .map(|k| {
            let mut v: Vec<f64> = (0..m).map(|i| z[i] * a[k][i] / e[i]).collect();
            let s: f64 = v.iter().sum();
            v.iter_mut().for_each(|x| *x /= s);
            v
        })
        .collect();
    Ok((beta, x))
}

/// Phase addition and removal on the result `base` of the two-phase flash (THERMO-DESIGN 9 steps 2 to 5). `base`
/// is returned unchanged when it is stable for an additional phase.
pub(crate) fn add_phases(
    model: &dyn ThermoModel,
    z: &[f64],
    base: PtFlash,
    o: &FlashOptions,
) -> Result<PtFlash, FlashError> {
    let (t, p) = (base.t, base.p);
    let nc = model.n_components();
    let present: Vec<usize> = (0..nc).filter(|&i| z[i] > 0.0).collect();
    if present.len() < 2 || base.diagnostics.route == Route::Pure || o.max_phases <= base.phases.len() {
        return Ok(base);
    }
    let feed = model.eval(t, p, z, RootChoice::MinGibbs)?;
    let d: Vec<f64> = (0..nc)
        .map(|i| {
            if z[i] > 0.0 {
                math::ln(z[i]) + feed.ln_phi[i]
            } else {
                0.0
            }
        })
        .collect();
    let ctx = Ctx {
        screen: Screen::new(t, p, nc),
        model,
        t,
        p,
        nc,
        present,
        z,
        d,
    };
    let mut diag = base.diagnostics.clone();
    let mut x: Vec<Vec<f64>> = base.phases.iter().map(|ph| ph.x.clone()).collect();
    let mut beta: Vec<f64> = base.phases.iter().map(|ph| ph.fraction).collect();
    let mut dg = base.diagnostics.dg;
    let mut found: Option<State> = None;
    for pass in 0..MAX_PASSES {
        if x.len() >= o.max_phases.min(3) {
            break;
        }
        // A single phase was already tested with the standard trials by the two-phase flash.
        let standard = !(x.len() == 1 && pass == 0);
        let Some(w) = ctx.new_phase(&x, o, standard)? else {
            break;
        };
        let mut xs = x.clone();
        xs.push(w);
        let mut bs: Vec<f64> = beta.iter().map(|b| b * 0.99).collect();
        bs.push(0.01);
        let mut better = None;
        for _ in 0..3 {
            match ctx.solve(xs.clone(), bs.clone(), o, &mut diag)? {
                End::Converged(s) => {
                    if s.dg < dg - DG_GAIN {
                        better = Some(*s);
                    }
                    break;
                }
                End::Lost(k) if xs.len() > 2 => {
                    xs.remove(k);
                    bs.remove(k);
                }
                End::Lost(_) | End::Failed => break,
            }
        }
        let Some(s) = better else {
            break;
        };
        x = s.x.clone();
        beta = s.beta.clone();
        dg = s.dg;
        found = Some(s);
    }
    let Some(s) = found else {
        return Ok(base);
    };
    // The same phases as the two-phase flash's, re-converged: the two-phase result stands.
    let same = s.x.len() == base.phases.len()
        && s.x.iter().all(|xk| {
            base.phases.iter().any(|ph| {
                let d: f64 = ctx.present.iter().map(|&i| (xk[i] - ph.x[i]) * (xk[i] - ph.x[i])).sum();
                d < SAME_PHASE
            })
        });
    if same {
        return Ok(base);
    }
    diag.route = Route::Multiphase;
    diag.residual = s.gmax;
    diag.dg = s.dg;
    // The loosest packed first (D163); the first is labelled vapour by the flash's own split (8.2 step 6), the others liquid.
    let mut idx: Vec<usize> = (0..s.x.len()).collect();
    let loose = |k: usize| crate::pt::looseness(model, &s.ev[k], &s.x[k]);
    idx.sort_by(|&a, &b| loose(b).total_cmp(&loose(a)));
    let phases: Vec<FlashPhase> = idx
        .iter()
        .enumerate()
        .map(|(r, &k)| FlashPhase {
            label: if r == 0 { PhaseLabel::Vapour } else { PhaseLabel::Liquid },
            fraction: s.beta[k],
            x: s.x[k].clone(),
            eval: s.ev[k].clone(),
        })
        .collect();
    Ok(PtFlash {
        t,
        p,
        beta: phases[0].fraction,
        phases,
        diagnostics: diag,
        free_water: None,
        notes: base.notes,
    })
}
