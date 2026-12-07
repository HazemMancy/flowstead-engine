//! Phase stability analysis by the tangent plane distance (docs/THERMO-DESIGN.md section 7).
//!
//! Michelsen, M.L., "The isothermal flash problem. Part I. Stability", Fluid Phase Equilib. 9 (1982) 1-19;
//! Michelsen and Mollerup, Thermodynamic Models: Fundamentals and Computational Aspects, 2nd ed. (2007),
//! chapters 9 and 10. Initial estimates: Wilson, G.M., "A modified Redlich-Kwong equation of state, application
//! to general physical data calculations", AIChE 65th National Meeting, Cleveland, 1969.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::FlashError;
use fs_numerics::{DenseMatrix, math, trust_region_step};
use fs_thermo::{PhaseEval, RootChoice, ThermoModel};

/// Components with a feed fraction below this are treated as absent (THERMO-DESIGN 7.1).
const ABSENT: f64 = 1e-100;
/// Wilson ln K is kept inside +-this, so that no trial amount overflows or underflows (exp(100) is about 2.7e43).
const LN_K_LIMIT: f64 = 100.0;
/// Michelsen's early trivial test is skipped while the trial's Z is more than this factor from the feed's (either
/// way): the trial is then on the other root of the cubic and cannot reach the trivial solution (D109, approved).
const TRIVIAL_Z_FACTOR: f64 = 2.0;

/// Tolerances and limits of the stability analysis (defaults: THERMO-DESIGN 7.3 to 7.5 and section 11).
#[derive(Debug, Clone, PartialEq)]
pub struct StabilityOptions {
    /// A trial has converged when `max |ln W_i + ln phi_i(W) - d_i|` is below this.
    pub tol: f64,
    /// Iteration limit of one trial: successive substitution plus second-order steps, rejected steps included.
    pub max_iterations: usize,
    /// Successive-substitution steps before the second-order method takes over.
    pub ss_steps: usize,
    /// A converged stationary point proves instability when its `tm` is below this (negative).
    pub tm_unstable: f64,
    /// A trial that did not converge proves instability when its `tm` is below this (negative).
    pub tm_unconverged: f64,
    /// Further starting compositions (mole fractions or amounts, one entry per component), tried after the
    /// standard ones: the phases of a previous equilibrium, for example (THERMO-DESIGN 7.2 item 5).
    pub extra_trials: Vec<Vec<f64>>,
    /// Run the three standard trials (7.2 items 1 to 3) before the supplied ones. False when they have already
    /// been run on the same feed (the multiphase test of a single-phase result, THERMO-DESIGN 9).
    pub standard_trials: bool,
}

impl Default for StabilityOptions {
    fn default() -> Self {
        Self {
            tol: 1e-10,
            max_iterations: 100,
            ss_steps: 4,
            tm_unstable: -1e-9,
            tm_unconverged: -1e-6,
            extra_trials: Vec::new(),
            standard_trials: true,
        }
    }
}

/// Where a trial started (THERMO-DESIGN 7.2). The order of the variants is the order of the trials.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrialStart {
    /// `W_i = z_i K_i` with Wilson K-values.
    VapourLike,
    /// `W_i = z_i / K_i`.
    LiquidLike,
    /// `ln W_i = d_i`: the trial phase as an ideal gas.
    IdealGas,
    /// `StabilityOptions::extra_trials[k]`.
    Supplied(usize),
}

/// How a trial ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrialOutcome {
    /// A stationary point of `tm` other than the feed.
    Converged,
    /// The feed itself (`W = z`, `tm = 0`): either reached, or recognised on the way by Michelsen's test.
    Trivial,
    /// The iteration limit was reached.
    NotConverged,
}

/// One trial, as it ended. `w` has one entry per component of the feed (zero for absent components).
#[derive(Debug, Clone, PartialEq)]
pub struct TrialReport {
    pub start: TrialStart,
    pub outcome: TrialOutcome,
    /// Trial amounts `W` at the end.
    pub w: Vec<f64>,
    /// `tm(W)` at the end; `1 - sum W` at a stationary point.
    pub tm: f64,
    /// `max |ln W_i + ln phi_i(W) - d_i|` at the end.
    pub residual: f64,
    pub ss_iterations: usize,
    /// Second-order steps tried (accepted and rejected).
    pub newton_iterations: usize,
}

/// A trial that proves the feed unstable.
#[derive(Debug, Clone, PartialEq)]
pub struct UnstableTrial {
    /// Trial amounts; `w / sum(w)` is the composition of the incipient phase, the starting point of a flash.
    pub w: Vec<f64>,
    pub tm: f64,
    pub start: TrialStart,
    /// False when the iteration limit was reached: `tm < 0` still proves instability, but `w` is not a
    /// stationary point.
    pub converged: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub enum StabilityVerdict {
    /// No trial found a negative tangent plane distance.
    Stable,
    /// The distinct trials with negative `tm`, most negative first.
    Unstable { trials: Vec<UnstableTrial> },
}

/// Verdict and what led to it.
#[derive(Debug, Clone, PartialEq)]
pub struct StabilityAnalysis {
    pub verdict: StabilityVerdict,
    /// The feed as one phase (`RootChoice::MinGibbs`); `ln_phi` has one entry per component.
    pub feed: PhaseEval,
    /// Every trial, in the order tried.
    pub trials: Vec<TrialReport>,
}

impl StabilityAnalysis {
    pub fn is_stable(&self) -> bool {
        self.verdict == StabilityVerdict::Stable
    }
}

/// Wilson's estimate of `ln K_i` (THERMO-DESIGN 7.2): `K_i = (Pc_i / P) exp[5.373 (1 + w_i)(1 - Tc_i / T)]`,
/// limited to +-100.
pub fn wilson_ln_k(model: &dyn ThermoModel, t: f64, p: f64, i: usize) -> f64 {
    let c = model.critical(i);
    let v = math::ln(c.pc / p) + 5.373 * (1.0 + c.omega) * (1.0 - c.tc / t);
    v.clamp(-LN_K_LIMIT, LN_K_LIMIT)
}

/// The modified tangent plane distance `tm(W) = 1 + sum_i W_i [ln W_i + ln phi_i(W) - d_i - 1]` with
/// `d_i = ln z_i + ln phi_i(z)`, both phases at their lower-Gibbs root (THERMO-DESIGN 7.1). Components absent
/// from the feed or from the trial contribute nothing. For any `W`, `tm < 0` proves that `z` is unstable.
pub fn tm(model: &dyn ThermoModel, t: f64, p: f64, z: &[f64], w: &[f64]) -> Result<f64, FlashError> {
    let (zn, present) = feed_fractions(model, z)?;
    if w.len() != z.len() {
        return Err(FlashError::InvalidInput {
            what: "trial composition length",
            value: w.len() as f64,
        });
    }
    let feed = model.eval(t, p, &zn, RootChoice::MinGibbs)?;
    let mut total = 0.0;
    for &i in &present {
        if !(w[i].is_finite() && w[i] >= 0.0) {
            return Err(FlashError::InvalidInput {
                what: "trial amount",
                value: w[i],
            });
        }
        total += w[i];
    }
    if !(total > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "sum of the trial amounts",
            value: total,
        });
    }
    let mut x = vec![0.0; z.len()];
    for &i in &present {
        x[i] = w[i] / total;
    }
    let ev = model.eval(t, p, &x, RootChoice::MinGibbs)?;
    let mut v = 1.0;
    for &i in &present {
        if w[i] > 0.0 {
            let d = math::ln(zn[i]) + feed.ln_phi[i];
            v += w[i] * (math::ln(w[i]) + ev.ln_phi[i] - d - 1.0);
        }
    }
    Ok(v)
}

/// Normalised feed and the indices of the components present in it.
fn feed_fractions(model: &dyn ThermoModel, z: &[f64]) -> Result<(Vec<f64>, Vec<usize>), FlashError> {
    if z.len() != model.n_components() || z.is_empty() {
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
    if !(total > 0.0 && total.is_finite()) {
        return Err(FlashError::InvalidInput {
            what: "sum of the mole fractions",
            value: total,
        });
    }
    let zn: Vec<f64> = z.iter().map(|v| v / total).collect();
    let present: Vec<usize> = (0..z.len()).filter(|&i| zn[i] >= ABSENT).collect();
    let zn = zn.iter().map(|&v| if v >= ABSENT { v } else { 0.0 }).collect();
    Ok((zn, present))
}

/// The trial phase at amounts `w` (present components only).
struct Point {
    /// Present-component amounts.
    w: Vec<f64>,
    total: f64,
    /// `s_i = ln W_i + ln phi_i(W) - d_i`: zero at a stationary point.
    s: Vec<f64>,
    tm: f64,
    /// `max |s_i|`.
    residual: f64,
    /// `n_total d ln phi_i / d n_j` of the trial phase, present components; empty when not asked for.
    dlnphi: Option<DenseMatrix>,
    /// Compressibility factor of the trial phase (its lower-Gibbs root).
    zc: f64,
}

struct Problem<'a> {
    model: &'a dyn ThermoModel,
    t: f64,
    p: f64,
    /// Number of components of the model.
    nc: usize,
    /// Indices of the present components.
    present: &'a [usize],
    /// Feed fractions and `d_i` of the present components.
    z: Vec<f64>,
    d: Vec<f64>,
    /// Compressibility factor of the feed (its lower-Gibbs root).
    z_feed: f64,
}

impl Problem<'_> {
    fn point(&self, w: Vec<f64>, derivs: bool) -> Result<Point, FlashError> {
        let mut total = 0.0;
        for v in &w {
            total += v;
        }
        let mut x = vec![0.0; self.nc];
        for (k, &i) in self.present.iter().enumerate() {
            x[i] = w[k] / total;
        }
        let (ev, dn) = if derivs {
            let (ev, de) = self.model.eval_with_derivs(self.t, self.p, &x, RootChoice::MinGibbs)?;
            let m = self.present.len();
            let mut dn = DenseMatrix::zeros(m);
            for (a, &i) in self.present.iter().enumerate() {
                for (b, &j) in self.present.iter().enumerate() {
                    dn[(a, b)] = de.dlnphi_dn[(i, j)];
                }
            }
            (ev, Some(dn))
        } else {
            (self.model.eval(self.t, self.p, &x, RootChoice::MinGibbs)?, None)
        };
        let mut s = Vec::with_capacity(w.len());
        let mut tm = 1.0;
        let mut residual = 0.0_f64;
        for (k, &i) in self.present.iter().enumerate() {
            let si = math::ln(w[k]) + ev.ln_phi[i] - self.d[k];
            tm += w[k] * (si - 1.0);
            residual = residual.max(si.abs());
            s.push(si);
        }
        if !(tm.is_finite() && residual.is_finite()) {
            return Err(FlashError::InvalidInput {
                what: "tangent plane distance (not finite)",
                value: tm,
            });
        }
        Ok(Point {
            w,
            total,
            s,
            tm,
            residual,
            dlnphi: dn,
            zc: ev.z,
        })
    }

    /// Michelsen's test for a trial on its way to the feed composition (THERMO-DESIGN 7.4). Applied only while
    /// `tm >= 0`: near the feed with `tm < 0` the trial is leaving along a direction of negative curvature,
    /// which is a proof of instability in the making, not the trivial solution.
    ///
    /// The test also assumes the trial is on the feed's root of the equation of state. A trial on the other root
    /// (its Z more than `TRIVIAL_Z_FACTOR` from the feed's) cannot reach the trivial solution: near the bubble
    /// point of a narrow-boiling, near-azeotropic feed the vapour stationary point lies within 0.01 in mole
    /// fraction of the feed with tm near 0, and on its way there the trial passes the ratio test (D109). A trial
    /// that does converge to the feed is still caught by `is_trivial` at convergence.
    fn heading_to_trivial(&self, pt: &Point) -> bool {
        if !(pt.tm >= 0.0 && pt.tm < 1e-3) {
            return false;
        }
        let ratio = pt.zc / self.z_feed;
        if !(1.0 / TRIVIAL_Z_FACTOR..=TRIVIAL_Z_FACTOR).contains(&ratio) {
            return false;
        }
        let mut beta = 0.0;
        for k in 0..pt.w.len() {
            beta += (pt.w[k] - self.z[k]) * pt.s[k];
        }
        if beta == 0.0 {
            return pt.tm == 0.0;
        }
        let r = 2.0 * pt.tm / beta;
        (r - 1.0).abs() < 0.2
    }

    /// The converged point is the feed (THERMO-DESIGN 7.4).
    fn is_trivial(&self, pt: &Point) -> bool {
        let mut dist = 0.0;
        for k in 0..pt.w.len() {
            let dx = pt.w[k] / pt.total - self.z[k];
            dist += dx * dx;
        }
        dist < 1e-10
    }

    fn report(&self, start: TrialStart, outcome: TrialOutcome, pt: &Point, ss: usize, newton: usize) -> TrialReport {
        let mut w = vec![0.0; self.nc];
        for (k, &i) in self.present.iter().enumerate() {
            w[i] = pt.w[k];
        }
        TrialReport {
            start,
            outcome,
            w,
            tm: pt.tm,
            residual: pt.residual,
            ss_iterations: ss,
            newton_iterations: newton,
        }
    }

    /// One trial from the amounts `w0` (THERMO-DESIGN 7.3).
    fn trial(&self, start: TrialStart, w0: Vec<f64>, o: &StabilityOptions) -> Result<TrialReport, FlashError> {
        let m = w0.len();
        let done = |pt: &Point, ss: usize, nw: usize| -> Option<TrialReport> {
            if pt.residual < o.tol {
                let outcome = if self.is_trivial(pt) {
                    TrialOutcome::Trivial
                } else {
                    TrialOutcome::Converged
                };
                return Some(self.report(start, outcome, pt, ss, nw));
            }
            if self.heading_to_trivial(pt) {
                return Some(self.report(start, TrialOutcome::Trivial, pt, ss, nw));
            }
            None
        };

        // Successive substitution: ln W_i <- d_i - ln phi_i(W / sum W), that is W_i <- W_i exp(-s_i).
        let mut ss = 0;
        let mut pt = self.point(w0, false)?;
        while ss < o.ss_steps.min(o.max_iterations) {
            if let Some(r) = done(&pt, ss, 0) {
                return Ok(r);
            }
            let w: Vec<f64> = (0..m).map(|k| pt.w[k] * math::exp(-pt.s[k])).collect();
            pt = self.point(w, false)?;
            ss += 1;
        }
        if let Some(r) = done(&pt, ss, 0) {
            return Ok(r);
        }

        // Second-order method in alpha_i = 2 sqrt(W_i), inside a trust region.
        pt = self.point(pt.w, true)?;
        let mut radius = 1.0_f64;
        let mut newton = 0;
        while ss + newton < o.max_iterations {
            newton += 1;
            let Some(dn) = pt.dlnphi.as_ref() else {
                break;
            };
            let root: Vec<f64> = pt.w.iter().map(|v| v.sqrt()).collect();
            let g: Vec<f64> = (0..m).map(|k| root[k] * pt.s[k]).collect();
            let mut h = DenseMatrix::zeros(m);
            for a in 0..m {
                for b in 0..m {
                    h[(a, b)] = root[a] * root[b] * dn[(a, b)] / pt.total;
                }
                h[(a, a)] += 1.0 + 0.5 * pt.s[a];
            }
            let step = trust_region_step(&h, &g, radius)?;
            // No alpha_i may fall below 10 % of its value: cut the whole step.
            let mut cut = 1.0_f64;
            for (r, &dk) in root.iter().zip(&step.d) {
                let alpha = 2.0 * r;
                if dk < 0.0 && alpha + dk < 0.1 * alpha {
                    cut = cut.min(-0.9 * alpha / dk);
                }
            }
            // Predicted reduction of the cut step: -(cut g.d + cut^2 d.H.d / 2), with d.H.d from the full step.
            let mut gd = 0.0;
            for (gk, dk) in g.iter().zip(&step.d) {
                gd += gk * dk;
            }
            let dhd = -2.0 * (step.predicted + gd);
            let predicted = -(cut * gd + 0.5 * cut * cut * dhd);
            let w: Vec<f64> = (0..m)
                .map(|k| {
                    let alpha = 2.0 * root[k] + cut * step.d[k];
                    0.25 * alpha * alpha
                })
                .collect();
            let cand = self.point(w, true)?;
            let actual = pt.tm - cand.tm;
            // Accepted when tm decreased. At the end of the iteration the decrease is below the rounding of tm
            // (it is quadratic in a step of 1e-8 or less), so an unshifted, uncut Newton step whose predicted
            // reduction is that small is accepted on the residual instead.
            let tiny = step.lambda == 0.0 && cut >= 1.0 && predicted <= 1e-12 * pt.tm.abs().max(1.0);
            let accept = if tiny {
                cand.residual < pt.residual
            } else {
                actual > 0.0
            };
            if accept {
                if !tiny && cut >= 1.0 && actual > 0.75 * predicted {
                    radius *= 2.0;
                }
                pt = cand;
                if let Some(r) = done(&pt, ss, newton) {
                    return Ok(r);
                }
            } else {
                radius = 0.25 * radius.min(cut * step.norm);
                if radius < 1e-14 {
                    // No step of any useful length lowers tm: the point is a minimum to rounding.
                    break;
                }
            }
        }
        Ok(self.report(start, TrialOutcome::NotConverged, &pt, ss, newton))
    }
}

/// Phase stability of the feed `z` at `(T, P)` (THERMO-DESIGN section 7). `z` need not be normalised; components
/// with a zero fraction are left out of the analysis and come back with zero trial amounts.
pub fn stability(
    model: &dyn ThermoModel,
    t: f64,
    p: f64,
    z: &[f64],
    opts: &StabilityOptions,
) -> Result<StabilityAnalysis, FlashError> {
    let (zn, present) = feed_fractions(model, z)?;
    let nc = z.len();
    let feed = model.eval(t, p, &zn, RootChoice::MinGibbs)?;
    let prob = Problem {
        model,
        t,
        p,
        nc,
        present: &present,
        z: present.iter().map(|&i| zn[i]).collect(),
        d: present.iter().map(|&i| math::ln(zn[i]) + feed.ln_phi[i]).collect(),
        z_feed: feed.z,
    };
    let ln_k: Vec<f64> = present.iter().map(|&i| wilson_ln_k(model, t, p, i)).collect();
    let m = present.len();

    let mut starts: Vec<(TrialStart, Vec<f64>)> = vec![
        (
            TrialStart::VapourLike,
            (0..m).map(|k| prob.z[k] * math::exp(ln_k[k])).collect(),
        ),
        (
            TrialStart::LiquidLike,
            (0..m).map(|k| prob.z[k] * math::exp(-ln_k[k])).collect(),
        ),
        (TrialStart::IdealGas, prob.d.iter().map(|&d| math::exp(d)).collect()),
    ];
    if !opts.standard_trials {
        starts.clear();
    }
    for (n, extra) in opts.extra_trials.iter().enumerate() {
        if extra.len() != nc {
            return Err(FlashError::InvalidInput {
                what: "extra trial length",
                value: extra.len() as f64,
            });
        }
        let mut w = Vec::with_capacity(m);
        for &i in &present {
            let v = extra[i];
            if !(v.is_finite() && v >= 0.0) {
                return Err(FlashError::InvalidInput {
                    what: "extra trial amount",
                    value: v,
                });
            }
            // A component of the feed missing from the supplied phase starts as a trace.
            w.push(v.max(1e-30));
        }
        starts.push((TrialStart::Supplied(n), w));
    }

    let mut trials = Vec::with_capacity(starts.len());
    for (start, mut w0) in starts {
        // Amounts must be positive and finite for ln W and alpha = 2 sqrt(W).
        for v in &mut w0 {
            *v = v.clamp(1e-300, 1e300);
        }
        trials.push(prob.trial(start, w0, opts)?);
    }

    // The verdict (THERMO-DESIGN 7.5): distinct negative trials, most negative first.
    let mut negative: Vec<UnstableTrial> = Vec::new();
    for r in &trials {
        let proves = match r.outcome {
            TrialOutcome::Converged => r.tm < opts.tm_unstable,
            TrialOutcome::NotConverged => r.tm < opts.tm_unconverged,
            TrialOutcome::Trivial => false,
        };
        if !proves {
            continue;
        }
        let same = |u: &UnstableTrial| {
            u.w.iter()
                .zip(&r.w)
                .all(|(a, b)| (a - b).abs() <= 1e-6 * a.abs().max(b.abs()).max(1e-12))
        };
        if !negative.iter().any(same) {
            negative.push(UnstableTrial {
                w: r.w.clone(),
                tm: r.tm,
                start: r.start,
                converged: r.outcome == TrialOutcome::Converged,
            });
        }
    }
    negative.sort_by(|a, b| a.tm.total_cmp(&b.tm));
    let verdict = if negative.is_empty() {
        StabilityVerdict::Stable
    } else {
        StabilityVerdict::Unstable { trials: negative }
    };
    Ok(StabilityAnalysis { verdict, feed, trials })
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare pinned values on purpose")]
mod tests {
    use super::*;
    use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily};

    /// The C1 / C2 / C3 feed of VALIDATION V023, constants as in the case file.
    fn c1c2c3() -> CubicEos {
        let k = |tc, pc, omega| CubicConstants {
            tc,
            pc,
            omega,
            water: false,
        };
        CubicEos::new(
            vec![
                k(190.564, 4_599_200.0, 0.011_42),
                k(305.322, 4_872_200.0, 0.0995),
                k(369.89, 4_251_200.0, 0.1521),
            ],
            EosConfig::new(EosFamily::PengRobinson, 3),
        )
        .unwrap()
    }

    #[test]
    fn check_value_of_the_design() {
        let eos = c1c2c3();
        let z = [0.80, 0.15, 0.05];
        let a = stability(&eos, 233.15, 3.0e6, &z, &StabilityOptions::default()).unwrap();
        let StabilityVerdict::Unstable { trials } = &a.verdict else {
            panic!("must be unstable: {a:?}");
        };
        let liquid = trials.iter().find(|t| t.start == TrialStart::LiquidLike).unwrap();
        for (w, e) in liquid.w.iter().zip([0.266_343_593_0, 0.380_883_056_5, 0.557_605_116_6]) {
            assert!((w - e).abs() < 1e-8, "{w} {e}");
        }
        assert!((liquid.tm + 0.204_831_766_2).abs() < 1e-8, "{}", liquid.tm);
        // At a stationary point tm = 1 - sum W.
        let sum: f64 = liquid.w.iter().sum();
        assert!((liquid.tm - (1.0 - sum)).abs() < 1e-9);
        let stable = stability(&eos, 300.0, 3.0e6, &z, &StabilityOptions::default()).unwrap();
        assert!(stable.is_stable(), "{stable:?}");
        assert_eq!(stable.feed.n_roots, 1);
        assert!((stable.feed.z - 0.902_907_752_1).abs() < 1e-9);
    }
}
