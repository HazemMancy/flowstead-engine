//! Phase envelope tracing and critical points (THERMO-DESIGN 10, task M3-5).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Michelsen (1980): unknowns `X = (ln K_1 .. ln K_C, ln T, ln P)`, equations `F_i = ln K_i + ln phi_i(y) -
//! ln phi_i(x)`, `F_(C+1) = sum (y_i - x_i)` with `x_i = z_i / (1 - beta + beta K_i)`, `y_i = K_i x_i`, and the
//! specification `F_(C+2) = X_s - S`. Each converged point gives the sensitivities `J dX/dS = e_(C+2)`. The next
//! specified variable is the one that changes fastest. A cubic (Hermite) predictor in it from the last two points
//! is followed by a Newton corrector, with step control by the number of Newton iterations and step halving on
//! failure. The line crosses the critical point with an `ln K` specified: the critical point is the Hermite
//! interpolant at `ln K_ref = 0`, and the line continues as the other branch (a dew line as the bubble line).
//!
//! Roots: the phase `x` (fraction `1 - beta`) takes the liquid root and `y` the vapour root while
//! `ln K_ref >= 0`, where `ref` is the lightest component present (lowest Tc); past the critical point the roles
//! change. Points are never converged within `|ln K_s| < 0.01` of the critical point (step 7).
//!
//! A line that stalls next to a critical point with ln T or ln P specified is stepped across it with an ln K specified
//! (D159, [`EnvelopeOptions::critical_step`]).
//!
//! The independent check of the critical point is [`critical_points`] (Heidemann and Khalil 1980, in the form of
//! Michelsen and Heidemann 1981): the smallest eigenvalue of the scaled Hessian of the Helmholtz energy at
//! constant T and V vanishes (solved for T at each volume), and so does the cubic form along its eigenvector
//! (solved for the volume).

use crate::multiphase::{Screen, multiphase_trials};
use crate::saturation::wilson_start;
use crate::stability::{StabilityOptions, StabilityVerdict, stability};
use crate::{Fixed, FlashError};
use fs_numerics::{DenseMatrix, RootTol, brent, cholesky_solve, lu_solve, math};
use fs_thermo::{CubicEos, RootChoice, ThermoModel};

/// Options of the tracer (THERMO-DESIGN 10 and 11).
#[derive(Debug, Clone, PartialEq)]
pub struct EnvelopeOptions {
    /// Start and end pressure of the line, Pa (step 1, step 9).
    pub p_min: f64,
    /// Stop below this temperature, K.
    pub t_min: f64,
    /// Stop above this pressure, Pa (a line that does not close, e.g. a quality line running to high pressure).
    pub p_max: f64,
    pub max_points: usize,
    /// Corrector: converged when `max |F| < tol`; at most `max_newton` iterations.
    pub tol: f64,
    pub max_newton: u32,
    /// First step, in ln P.
    pub first_step: f64,
    /// Most fluid phases (THERMO-DESIGN 9): with 3 or more every converged point gets the three-phase check of
    /// THERMO-DESIGN 10 (M4-3, D111).
    pub max_phases: usize,
    /// Options of that check's stability test.
    pub stability: StabilityOptions,
    /// Step across a critical point after a stall (D159): `|ln K_h|` of the inner pair of points, the outer pair being
    /// at twice this; half of it is tried when it fails. The corrector's error grows as the critical point is
    /// approached (at `ln K = 0` the T and P columns of the Jacobian vanish) and the interpolation's error grows with
    /// the distance. The critical point does not depend on it: V072 halves and doubles it.
    pub critical_step: f64,
}

impl Default for EnvelopeOptions {
    fn default() -> Self {
        Self {
            p_min: 1e5,
            t_min: 50.0,
            p_max: 1e9,
            max_points: 2000,
            tol: 1e-10,
            max_newton: 10,
            first_step: 0.05,
            max_phases: 3,
            stability: StabilityOptions::default(),
            critical_step: 0.2,
        }
    }
}

/// One converged point of a line of constant vapour fraction.
#[derive(Debug, Clone, PartialEq)]
pub struct EnvelopePoint {
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    /// ln K (vapour-like `y` over `x`); 0 for an absent component.
    pub ln_k: Vec<f64>,
    /// Compositions of the phase of fraction `1 - beta` and of the phase of fraction `beta`, normalised.
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Index of the specified variable (`i < C`: ln K_i; `C`: ln T; `C + 1`: ln P).
    pub spec: usize,
    pub iterations: u32,
    /// Compressibility factors of `x` and `y` on the roots the point was converged with.
    pub z_factors: (f64, f64),
    /// False before the critical point, true after it (a dew line traced from low pressure continues as the
    /// bubble line).
    pub past_critical: bool,
}

/// A point of an envelope found by interpolation or refinement, K and Pa.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TpPoint {
    pub t: f64,
    pub p: f64,
}

/// How a critical point was located.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CriticalOrigin {
    /// Interpolated at ln K = 0 on the line, because Heidemann-Khalil's conditions gave no solution within 0.05 K and
    /// 0.5 kPa of the crossing; the envelope's notes carry a warning.
    Interpolated,
    /// Heidemann-Khalil's, solved from the crossing of the line and confirmed by it (D161).
    HeidemannKhalil,
}

/// A critical point of the mixture on a traced line.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CriticalPoint {
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    pub origin: CriticalOrigin,
    /// Where the traced line crosses, by interpolation (`t`, `p` themselves when interpolated).
    pub crossing: TpPoint,
    /// Whether another phase, or another root of the same phase, is more stable there: the critical point is then
    /// not on the true phase boundary. `None`: not tested (`max_phases < 3`) or the test failed.
    pub metastable: Option<bool>,
}

/// A point at which a phase lies on a root of the equation of state that is not its root of lowest Gibbs energy: the
/// line is metastable there and the point is not a stable saturation point (D159).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MetastableRoot {
    /// Index in `Envelope::points`.
    pub index: usize,
    /// G/RT of the phase on its root less that on its best root, the larger of the two phases'.
    pub dg: f64,
}

/// A traced line of constant vapour fraction.
#[derive(Debug, Clone, PartialEq)]
pub struct Envelope {
    pub beta: f64,
    /// In tracing order, from `p_min`.
    pub points: Vec<EnvelopePoint>,
    /// The critical points of the mixture the line passes, whatever their `origin`.
    pub critical: Vec<CriticalPoint>,
    pub cricondenbar: Option<TpPoint>,
    pub cricondentherm: Option<TpPoint>,
    /// True when the line came back to `p_min` (or `t_min`) on its far side.
    pub complete: bool,
    /// Every stop reason and every event (step 9).
    pub notes: Vec<String>,
    /// Points where a third phase is more stable (THERMO-DESIGN 10; empty when `max_phases < 3`).
    pub three_phase: Vec<ThreePhaseFlag>,
    /// Points on a root that is not the phase's most stable one.
    pub metastable_roots: Vec<MetastableRoot>,
    /// Supplied trials of the three-phase checks that failed (their amounts overflow) and are not in the verdicts.
    pub failed_trials: usize,
}

const LN_K_CRIT: f64 = 0.01;

/// The interpolated `|ln K_i|` of every component at `ln K_h = 0` must be below this: only a critical point makes all
/// of them vanish together.
const CROSS_TRIVIAL: f64 = 1e-3;
/// Largest distance between the traced crossing and Heidemann-Khalil's critical point, K and Pa: V026's and THERMO-DESIGN
/// 10's limits for the same comparison. Beyond it the crossing is refused.
const CROSS_DT: f64 = 0.05;
const CROSS_DP: f64 = 500.0;

struct Line<'a> {
    model: &'a dyn ThermoModel,
    z: &'a [f64],
    beta: f64,
    /// Lightest component present.
    r: usize,
    /// Z of the `x` and `y` phases at the last converged point, and at the last evaluation (D156 Q-H2): where a
    /// phase has three roots the one nearer the reference is taken, so the line keeps to its branch. Labels
    /// alone jump to the other root at the edge of a three-phase region (a dense incipient phase labelled vapour
    /// past the critical point) and the corrector fails there.
    /// The reference holds only on its own side of the critical point (`swap`): across it the roles change and
    /// each phase's Z passes through the other's, so the labels decide there.
    z_ref: std::cell::Cell<Option<(f64, f64, bool)>>,
    z_last: std::cell::Cell<(f64, f64, bool)>,
}

/// Residuals, Jacobian, normalised compositions.
type System = (Vec<f64>, DenseMatrix, Vec<f64>, Vec<f64>);
/// A corrected point: unknowns, sensitivities, compositions, Newton iterations.
type Corrected = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, u32);

impl Line<'_> {
    fn n(&self) -> usize {
        self.z.len()
    }

    fn system(&self, xv: &[f64], spec: usize, s: f64) -> Result<System, FlashError> {
        let n = self.n();
        let (t, p) = (math::exp(xv[n]), math::exp(xv[n + 1]));
        let b = self.beta;
        let k: Vec<f64> = xv[..n].iter().map(|&l| math::exp(l)).collect();
        let x: Vec<f64> = self.z.iter().zip(&k).map(|(z, k)| z / (1.0 - b + b * k)).collect();
        let y: Vec<f64> = x.iter().zip(&k).map(|(x, k)| k * x).collect();
        let (sx, sy): (f64, f64) = (x.iter().sum(), y.iter().sum());
        let xn: Vec<f64> = x.iter().map(|v| v / sx).collect();
        let yn: Vec<f64> = y.iter().map(|v| v / sy).collect();
        let swap = xv[self.r] < 0.0;
        let (rx, ry) = if swap {
            (RootChoice::Vapour, RootChoice::Liquid)
        } else {
            (RootChoice::Liquid, RootChoice::Vapour)
        };
        let other = |c: RootChoice| match c {
            RootChoice::Vapour => RootChoice::Liquid,
            _ => RootChoice::Vapour,
        };
        let pick = |comp: &[f64], c: RootChoice, z_ref: Option<f64>| -> Result<_, FlashError> {
            let (e, d) = self.model.eval_with_derivs(t, p, comp, c)?;
            if let Some(zr) = z_ref
                && e.n_roots == 3
            {
                let (e2, d2) = self.model.eval_with_derivs(t, p, comp, other(c))?;
                if (e2.z - zr).abs() < (e.z - zr).abs() {
                    return Ok((e2, d2));
                }
            }
            Ok((e, d))
        };
        let zr = self.z_ref.get().filter(|v| v.2 == swap);
        let (el, dl) = pick(&xn, rx, zr.map(|v| v.0))?;
        let (ev, dv) = pick(&yn, ry, zr.map(|v| v.1))?;
        self.z_last.set((el.z, ev.z, swap));
        let mut f = vec![0.0; n + 2];
        let mut jac = DenseMatrix::zeros(n + 2);
        for i in 0..n {
            // An absent component is no unknown: its row is the identity, so that it changes neither the number of
            // iterations nor a pivot (D169).
            if !(self.z[i] > 0.0) {
                jac[(i, i)] = 1.0;
                continue;
            }
            f[i] = xv[i] + ev.ln_phi[i] - el.ln_phi[i];
            for kk in 0..n {
                let (dx, dy) = if self.z[kk] > 0.0 {
                    (-b * x[kk] * y[kk] / self.z[kk], (1.0 - b) * x[kk] * y[kk] / self.z[kk])
                } else {
                    (0.0, 0.0)
                };
                let mut v = dv.dlnphi_dn[(i, kk)] / sy * dy - dl.dlnphi_dn[(i, kk)] / sx * dx;
                if i == kk {
                    v += 1.0;
                }
                jac[(i, kk)] = v;
            }
            jac[(i, n)] = t * (dv.dlnphi_dt[i] - dl.dlnphi_dt[i]);
            jac[(i, n + 1)] = p * (dv.dlnphi_dp[i] - dl.dlnphi_dp[i]);
        }
        f[n] = sy - sx;
        for kk in 0..n {
            jac[(n, kk)] = if self.z[kk] > 0.0 {
                x[kk] * y[kk] / self.z[kk]
            } else {
                0.0
            };
        }
        f[n + 1] = xv[spec] - s;
        jac[(n + 1, spec)] = 1.0;
        Ok((f, jac, xn, yn))
    }

    /// Newton corrector with the specification `X_spec = s`; returns the point and its sensitivities dX/dS.
    fn correct(&self, mut xv: Vec<f64>, spec: usize, s: f64, o: &EnvelopeOptions) -> Option<Corrected> {
        let n = self.n();
        // Not an unknown (D169): left to the predictor it would be extrapolated from point to point without bound.
        for (v, z) in xv.iter_mut().zip(self.z) {
            if !(*z > 0.0) {
                *v = 0.0;
            }
        }
        xv[spec] = s;
        for it in 0..=o.max_newton {
            let (f, jac, xn, yn) = self.system(&xv, spec, s).ok()?;
            let fmax = f.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            if !fmax.is_finite() {
                return None;
            }
            if fmax < o.tol {
                let trivial: f64 = xv[..n]
                    .iter()
                    .zip(self.z)
                    .filter(|(_, z)| **z > 0.0)
                    .map(|(l, _)| l * l)
                    .sum();
                if trivial < 1e-8 {
                    return None;
                }
                let mut ds = vec![0.0; n + 2];
                ds[n + 1] = 1.0;
                let mut j = jac;
                lu_solve(&mut j, &mut ds).ok()?;
                return Some((xv, ds, xn, yn, it));
            }
            if it == o.max_newton {
                return None;
            }
            let mut d: Vec<f64> = f.iter().map(|v| -v).collect();
            let mut j = jac;
            lu_solve(&mut j, &mut d).ok()?;
            let mut scale: f64 = 1.0;
            for (i, di) in d.iter().enumerate() {
                let lim = if i < n {
                    1.0
                } else if i == n {
                    0.1
                } else {
                    0.5
                };
                if di.abs() > lim {
                    scale = scale.min(lim / di.abs());
                }
            }
            for (v, di) in xv.iter_mut().zip(&d) {
                *v += scale * di;
            }
        }
        None
    }
}

impl Line<'_> {
    /// [`Line::correct`], as a point of the line.
    fn converged(&self, xv: Vec<f64>, spec: usize, s: f64, o: &EnvelopeOptions) -> Option<Converged> {
        let (xv, ds, x, y, iterations) = self.correct(xv, spec, s, o)?;
        Some(Converged {
            xv,
            ds,
            spec,
            x,
            y,
            iterations,
            zs: self.z_last.get(),
        })
    }
}

/// Hermite cubic through (s0, v0, d0) and (s1, v1, d1), evaluated at s.
fn hermite(s0: f64, v0: f64, d0: f64, s1: f64, v1: f64, d1: f64, s: f64) -> f64 {
    let h = s1 - s0;
    let u = (s - s0) / h;
    let (u2, u3) = (u * u, u * u * u);
    (2.0 * u3 - 3.0 * u2 + 1.0) * v0 + (u3 - 2.0 * u2 + u) * h * d0 + (-2.0 * u3 + 3.0 * u2) * v1 + (u3 - u2) * h * d1
}

struct Converged {
    xv: Vec<f64>,
    /// dX/dS for the spec it was converged with.
    ds: Vec<f64>,
    spec: usize,
    x: Vec<f64>,
    y: Vec<f64>,
    iterations: u32,
    /// Z of the two phases and the side of the critical point (`Line::z_ref`).
    zs: (f64, f64, bool),
}

impl Converged {
    /// Sensitivities with respect to variable `s` as the specification.
    fn sens(&self, s: usize) -> Vec<f64> {
        let d = self.ds[s];
        self.ds.iter().map(|v| v / d).collect()
    }
}

/// Trace the line of vapour fraction `beta` (THERMO-DESIGN 10) of feed `z` from `o.p_min` upwards, through the
/// critical point and back down. `beta` in [0, 1]; at least two components present.
pub fn phase_envelope(
    model: &dyn ThermoModel,
    z: &[f64],
    beta: f64,
    o: &EnvelopeOptions,
) -> Result<Envelope, FlashError> {
    let n = model.n_components();
    if z.len() != n || !(0.0..=1.0).contains(&beta) {
        return Err(FlashError::InvalidInput {
            what: "envelope: composition length or vapour fraction",
            value: z.len() as f64,
        });
    }
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
    let present: Vec<usize> = (0..n).filter(|&i| z[i] > 0.0).collect();
    if present.len() < 2 {
        return Err(FlashError::InvalidInput {
            what: "envelope: components present (a pure fluid's envelope is its saturation curve, pure_saturation)",
            value: present.len() as f64,
        });
    }
    let r = present
        .iter()
        .copied()
        .min_by(|&a, &b| model.critical(a).tc.total_cmp(&model.critical(b).tc))
        .unwrap_or(0);
    let line = Line {
        model,
        z: &z,
        beta,
        r,
        z_ref: std::cell::Cell::new(None),
        z_last: std::cell::Cell::new((0.0, 0.0, false)),
    };
    let mut notes = Vec::new();

    // Step 1: the first point at p_min, from the Wilson estimate, ln P specified.
    let (lnk0, lnt0) = wilson_start(model, &z, beta, Fixed::Pressure(o.p_min));
    let mut x0 = lnk0;
    x0.push(lnt0);
    x0.push(math::ln(o.p_min));
    let start = |o: &EnvelopeOptions| line.correct(x0.clone(), n + 1, math::ln(o.p_min), o);
    let wide = EnvelopeOptions {
        max_newton: 50,
        ..o.clone()
    };
    let Some((xv, ds, xs, ys, it)) = start(&wide) else {
        return Err(FlashError::NotConverged {
            what: "envelope: first point at p_min from the Wilson estimate",
            iterations: wide.max_newton,
        });
    };
    line.z_ref.set(Some(line.z_last.get()));
    let mut pts: Vec<Converged> = vec![Converged {
        xv,
        ds,
        spec: n + 1,
        x: xs,
        y: ys,
        iterations: it,
        zs: line.z_last.get(),
    }];
    // Index in `pts` of the first point after the last step across a critical point (D159).
    let mut side = 0usize;
    let mut crit = Vec::new();
    // Step in the current specification's units, signed.
    let mut h = o.first_step;
    let mut spec = n + 1;
    let mut complete = false;
    let mut past = false;
    let mut out_pts = vec![point(&pts[0], past)];
    // Why the line stalled, when it did.
    let mut stall: Option<String> = None;
    'trace: while out_pts.len() < o.max_points {
        if let Some(why) = stall.take() {
            // A stall next to a critical point is stepped across (D159); any other ends the line.
            // The half distance serves a line that reaches P = 0 within the full one.
            let Some(c) = [o.critical_step, 0.5 * o.critical_step]
                .iter()
                .find_map(|&u| cross_critical(&line, &pts[side..], u, &wide))
            else {
                notes.push(why);
                break;
            };
            pts.truncate(side + c.keep);
            out_pts.truncate(side + c.keep);
            for (k, q) in c.points.into_iter().enumerate() {
                if k == 2 {
                    past = !past;
                    side = pts.len();
                }
                out_pts.push(point(&q, past));
                pts.push(q);
            }
            notes.push(c.note);
            crit.push((c.critical, c.z_c));
            spec = c.h;
            h = c.step;
            if let Some(q) = pts.last() {
                line.z_ref.set(Some(q.zs));
            }
        }
        let Some(cur) = pts.last() else { break };
        // Step 3: the variable that changes fastest becomes the specification.
        let dcur = cur.sens(spec);
        let new_spec = (0..n + 2)
            .filter(|&i| i >= n || z[i] > 0.0)
            .max_by(|&a, &b| dcur[a].abs().total_cmp(&dcur[b].abs()))
            .unwrap_or(spec);
        if new_spec != spec {
            h *= dcur[new_spec];
            spec = new_spec;
        }
        let d = cur.sens(spec);
        // Step 6: step limits.
        let t = math::exp(cur.xv[n]);
        for (i, di) in d.iter().enumerate() {
            let lim = if i < n {
                0.5
            } else if i == n {
                20.0 / t
            } else {
                0.5
            };
            if (di * h).abs() > lim {
                h = h.signum() * lim / di.abs();
            }
        }
        if h.abs() < 1e-10 {
            stall = Some(format!(
                "stopped at {:.4} K, {:.1} Pa: the step fell below 1e-10 (the line makes no progress)",
                t,
                math::exp(cur.xv[n + 1])
            ));
            continue 'trace;
        }
        let mut tries = 0;
        let next = loop {
            let s0 = cur.xv[spec];
            let mut s1 = s0 + h;
            // Step 7: never converge within |ln K_s| < 0.01 of the critical point; step across it.
            if spec < n && (s1.abs() < LN_K_CRIT || s1.signum() != s0.signum()) {
                s1 = -s0.signum() * s1.abs().max(LN_K_CRIT);
            }
            // Step 4: Hermite predictor from the last two points (linear for the first step).
            let pred: Vec<f64> = match pts.len() {
                1 => cur.xv.iter().zip(&d).map(|(v, dv)| v + dv * (s1 - s0)).collect(),
                _ => {
                    let prev = &pts[pts.len() - 2];
                    let dp = prev.sens(spec);
                    let sp = prev.xv[spec];
                    if (s0 - sp).abs() > 1e-12 && dp.iter().all(|v| v.is_finite()) {
                        (0..n + 2)
                            .map(|i| hermite(sp, prev.xv[i], dp[i], s0, cur.xv[i], d[i], s1))
                            .collect()
                    } else {
                        cur.xv.iter().zip(&d).map(|(v, dv)| v + dv * (s1 - s0)).collect()
                    }
                }
            };
            match line.correct(pred, spec, s1, o) {
                Some((xv, ds, x, y, it)) => {
                    line.z_ref.set(Some(line.z_last.get()));
                    break Converged {
                        xv,
                        ds,
                        spec,
                        x,
                        y,
                        iterations: it,
                        zs: line.z_last.get(),
                    };
                }
                None => {
                    tries += 1;
                    h *= 0.5;
                    if tries > 8 {
                        stall = Some(format!(
                            "stopped at {:.4} K, {:.1} Pa: the corrector failed after 8 step halvings",
                            t,
                            math::exp(cur.xv[n + 1])
                        ));
                        continue 'trace;
                    }
                }
            }
        };
        // Step 7: the critical point, when ln K_ref changes sign.
        if (next.xv[r] < 0.0) != (cur.xv[r] < 0.0) {
            let (c, z_c, warning) = critical_between(&line, cur, &next, r, &wide);
            notes.extend(warning);
            crit.push((c, z_c));
            past = !past;
        }
        // Step 6: step control by the Newton iterations.
        if next.iterations <= 2 {
            h *= 2.0;
        } else if next.iterations >= 5 {
            h *= 0.5;
        }
        let (tn, pn) = (math::exp(next.xv[n]), math::exp(next.xv[n + 1]));
        out_pts.push(point(&next, past));
        pts.push(next);
        // Step 9: stops.
        if pn < o.p_min && pts.len() > 2 {
            complete = true;
            notes.push(format!("reached p_min again at {tn:.4} K"));
            break;
        }
        if pn > o.p_max {
            notes.push(format!("stopped above p_max ({:.3e} Pa) at {tn:.4} K", o.p_max));
            break;
        }
        if tn < o.t_min {
            complete = true;
            notes.push(format!("reached t_min at {pn:.1} Pa"));
            break;
        }
    }
    if out_pts.len() >= o.max_points {
        notes.push(format!("stopped at the point limit ({})", o.max_points));
    }
    let mut env = Envelope {
        beta,
        points: out_pts,
        critical: Vec::new(),
        cricondenbar: None,
        cricondentherm: None,
        complete,
        notes,
        three_phase: Vec::new(),
        metastable_roots: Vec::new(),
        failed_trials: 0,
    };
    // The refined extrema are inserted into the points, so that T and P are monotonic between neighbours (a
    // crossing of a given T or P is then never hidden inside one segment).
    for bar in [true, false] {
        let what = if bar { "cricondenbar" } else { "cricondentherm" };
        match extremum(&line, &env, bar, &wide) {
            Some((tp, pt, k)) => {
                if bar {
                    env.cricondenbar = Some(tp);
                } else {
                    env.cricondentherm = Some(tp);
                }
                // Along the line the other variable is monotonic here: place the point by it.
                let along = |p: &EnvelopePoint| if bar { p.t } else { p.p };
                let (a, b) = (along(&env.points[k]), along(&env.points[k + 1]));
                let at = if (along(&pt) - a) * (along(&pt) - b) <= 0.0 {
                    k + 1
                } else {
                    k
                };
                env.points.insert(at, pt);
            }
            None => env.notes.push(format!(
                "{what}: no interior maximum along the traced line, or its refinement failed"
            )),
        }
    }
    env.metastable_roots = metastable_roots(model, &env.points);
    if !env.metastable_roots.is_empty() {
        env.notes.push(format!(
            "{} of {} points are metastable: a phase there has a root of lower Gibbs energy",
            env.metastable_roots.len(),
            env.points.len()
        ));
    }
    if o.max_phases >= 3 {
        (env.three_phase, env.failed_trials) = three_phase_check(model, &z, &env, &o.stability);
        if let Some(n) = three_phase_note(&env) {
            env.notes.push(n);
        }
    }
    for (mut c, z_c) in crit {
        if o.max_phases >= 3 {
            let (m, failed) = critical_metastable(model, &z, &c, z_c, &o.stability);
            c.metastable = m;
            env.failed_trials += failed;
            if m == Some(true) {
                env.notes.push(format!(
                    "the critical point at {:.4} K, {:.1} Pa is metastable: another phase is more stable there",
                    c.t, c.p
                ));
            }
        }
        env.critical.push(c);
    }
    if env.failed_trials > 0 {
        env.notes.push(format!(
            "{} supplied trials of the three-phase checks failed and are not in the verdicts",
            env.failed_trials
        ));
    }
    Ok(env)
}

/// Step 7: the critical point between two converged points on either side of `ln K_r = 0`, with Z there, and a warning
/// when Heidemann-Khalil's could not be had (D161).
/// - The crossing: four points at `ln K_h = +-critical_step` and twice that, else at half or a quarter of it (`h`: the
///   component whose ln K changes most from `a` to `b`), predicted by the Hermite cubic through `a` and `b`, interpolated at 0 as after a step across. If
///   they do not converge, the interpolant of the closest pair ([`closest_pair`]).
/// - The critical point: Heidemann-Khalil's, solved from the crossing ([`confirmed`]); otherwise the crossing itself,
///   labelled interpolated.
fn critical_between(
    line: &Line<'_>,
    a: &Converged,
    b: &Converged,
    r: usize,
    o: &EnvelopeOptions,
) -> (CriticalPoint, f64, Option<String>) {
    let n = line.n();
    let held = line.z_ref.get();
    let h = (0..n)
        .filter(|&i| line.z[i] > 0.0)
        .max_by(|&i, &j| (b.xv[i] - a.xv[i]).abs().total_cmp(&(b.xv[j] - a.xv[j]).abs()))
        .unwrap_or(r);
    let (da, db) = (a.sens(h), b.sens(h));
    let sg = a.xv[h].signum();
    let four = |u: f64| -> Option<(TpPoint, f64)> {
        let mut got = Vec::new();
        for s in [2.0 * u, u, -u, -2.0 * u].map(|u| sg * u) {
            let pred: Vec<f64> = (0..n + 2)
                .map(|i| hermite(a.xv[h], a.xv[i], da[i], b.xv[h], b.xv[i], db[i], s))
                .collect();
            line.z_ref.set(Some(if s * sg > 0.0 { a.zs } else { b.zs }));
            got.push(line.converged(pred, h, s, o)?);
        }
        crossing_of(line, &got, h).map(|(c, z_c, _)| (c, z_c))
    };
    // The first distance whose crossing Heidemann-Khalil's point confirms: closer pairs are for a line that bends
    // sharply at its critical point (few components), wider ones for the noise near it (many).
    let u = o.critical_step;
    let mut crossing = None;
    let mut hk = None;
    for u in [u, 0.5 * u, 0.25 * u] {
        if let Some((c, z_c)) = four(u) {
            hk = confirmed(line, c, z_c);
            crossing = Some((c, z_c));
            if hk.is_some() {
                break;
            }
        }
    }
    line.z_ref.set(held);
    let (crossing, z_c) = crossing.unwrap_or_else(|| {
        let c = closest_pair(line, a, b, r, o);
        let z_c = 0.25 * (a.zs.0 + a.zs.1 + b.zs.0 + b.zs.1);
        hk = confirmed(line, c, z_c);
        (c, z_c)
    });
    let (at, origin, warning) = match hk {
        Some(hk) => (hk, CriticalOrigin::HeidemannKhalil, None),
        None => (
            crossing,
            CriticalOrigin::Interpolated,
            Some(format!(
                "warning: the critical point at {:.4} K, {:.1} Pa is interpolated on the line; Heidemann-Khalil's \
                 conditions have no solution within {CROSS_DT} K and {CROSS_DP} Pa of it",
                crossing.t, crossing.p
            )),
        ),
    };
    let c = CriticalPoint {
        t: at.t,
        p: at.p,
        origin,
        crossing,
        metastable: None,
    };
    (c, z_c, warning)
}

/// The crossing between two converged points from the closest pair: a pair is converged at `ln K_r = +-du` (each from the
/// point on its side, with ln K_r specified), du = 0.01, else 0.02, else 0.04, and the Hermite cubic through it is
/// evaluated at 0. Falls back to the cubic through the two given points if no pair converges.
fn closest_pair(line: &Line<'_>, a: &Converged, b: &Converged, r: usize, o: &EnvelopeOptions) -> TpPoint {
    let n = line.n();
    let near = |c: &Converged, du: f64| -> Option<Converged> {
        let u = du * c.xv[r].signum();
        let d = c.sens(r);
        let pred: Vec<f64> = c.xv.iter().zip(&d).map(|(v, dv)| v + dv * (u - c.xv[r])).collect();
        let (xv, ds, x, y, iterations) = line.correct(pred, r, u, o)?;
        Some(Converged {
            xv,
            ds,
            spec: r,
            x,
            y,
            iterations,
            zs: line.z_last.get(),
        })
    };
    // The closest pair that converges, not inside the 0.01 of step 7.
    let refined = [0.01, 0.02, 0.04]
        .iter()
        .find_map(|&du| Some((near(a, du)?, near(b, du)?)));
    let (p, q) = match &refined {
        Some((p, q)) => (p, q),
        None => (a, b),
    };
    let (da, db) = (p.sens(r), q.sens(r));
    let (u0, u1) = (p.xv[r], q.xv[r]);
    let lt = hermite(u0, p.xv[n], da[n], u1, q.xv[n], db[n], 0.0);
    let lp = hermite(u0, p.xv[n + 1], da[n + 1], u1, q.xv[n + 1], db[n + 1], 0.0);
    TpPoint {
        t: math::exp(lt),
        p: math::exp(lp),
    }
}

/// Hermite interpolant (value and slope at every node, Newton's divided differences) of the nodes `(s, v, dv/ds)`
/// at `s`.
fn hermite_nodes(nodes: &[(f64, f64, f64)], s: f64) -> f64 {
    let m = 2 * nodes.len();
    let at: Vec<f64> = (0..m).map(|i| nodes[i / 2].0).collect();
    let mut c: Vec<f64> = (0..m).map(|i| nodes[i / 2].1).collect();
    for k in 1..m {
        for i in (k..m).rev() {
            c[i] = if k == 1 && i % 2 == 1 {
                nodes[i / 2].2
            } else {
                (c[i] - c[i - 1]) / (at[i] - at[i - k])
            };
        }
    }
    (0..m - 1).rev().fold(c[m - 1], |acc, i| acc * (s - at[i]) + c[i])
}

/// The crossing of the line through the four points `got` (two on each side, `ln K_h` the abscissa): (T, P), Z, and the
/// largest `|ln K_i|` there. `None` where the ln K do not all vanish: not a critical point.
fn crossing_of(line: &Line<'_>, got: &[Converged], h: usize) -> Option<(TpPoint, f64, f64)> {
    let n = line.n();
    let sens: Vec<Vec<f64>> = got.iter().map(|c| c.sens(h)).collect();
    // P itself, not ln P: on a line heading for low pressure ln P bends sharply and P does not.
    let at0 = |i: usize| {
        let nodes: Vec<(f64, f64, f64)> = got
            .iter()
            .zip(&sens)
            .map(|(c, d)| {
                if i == n + 1 {
                    let p = math::exp(c.xv[i]);
                    (c.xv[h], p, p * d[i])
                } else {
                    (c.xv[h], c.xv[i], d[i])
                }
            })
            .collect();
        hermite_nodes(&nodes, 0.0)
    };
    let ln_k0 = (0..n)
        .filter(|&i| line.z[i] > 0.0)
        .fold(0.0_f64, |m, i| m.max(at0(i).abs()));
    if ln_k0 > CROSS_TRIVIAL {
        return None;
    }
    let c = TpPoint {
        t: math::exp(at0(n)),
        p: at0(n + 1),
    };
    let z_c = 0.25 * (got[1].zs.0 + got[1].zs.1 + got[2].zs.0 + got[2].zs.1);
    Some((c, z_c, ln_k0))
}

/// Heidemann-Khalil's critical point solved from the crossing `c` of the line (feed on the root nearest `z_c`), when it
/// exists within [`CROSS_DT`] and [`CROSS_DP`] of it.
fn confirmed(line: &Line<'_>, c: TpPoint, z_c: f64) -> Option<TpPoint> {
    let feed = [RootChoice::Liquid, RootChoice::Vapour]
        .iter()
        .filter_map(|&r| line.model.eval(c.t, c.p, line.z, r).ok())
        .map(|e| e.z)
        .min_by(|a, b| (a - z_c).abs().total_cmp(&(b - z_c).abs()))?;
    let hk = critical_point_near(line.model, line.z, c.t, feed * fs_numerics::consts::R * c.t / c.p)?;
    ((hk.t - c.t).abs() <= CROSS_DT && (hk.p - c.p).abs() <= CROSS_DP).then_some(hk)
}

/// A step across a critical point: the points kept, the four new ones, and where to go on.
struct Crossing {
    keep: usize,
    points: Vec<Converged>,
    critical: CriticalPoint,
    /// Z at the critical point.
    z_c: f64,
    h: usize,
    step: f64,
    note: String,
}

/// The step across a critical point when the line stalls next to one (D159; this project's derivation from
/// THERMO-DESIGN 10, step 7). With ln T or ln P specified, every (T, P) with all K = 1 also solves the equations, so
/// near the critical point the corrector is ill-conditioned, takes poor points and stops short. Here the points of
/// `pts` (those since the last crossing) too close to the critical point are dropped, `ln K_h` of the component that
/// is farthest from 0 is specified, and four points are converged at `ln K_h = +-2 inner, +-inner` with the line's
/// equations and tolerance, each predicted by the Hermite interpolant of the points before it. Across the critical
/// point both phases keep the root nearest their Z: they come through it on one root branch, which the labels may
/// leave where a third root exists. The critical point must make every ln K vanish and agree with Heidemann and
/// Khalil's, which is the one reported. `None`: no critical point here.
fn cross_critical(line: &Line<'_>, pts: &[Converged], inner: f64, o: &EnvelopeOptions) -> Option<Crossing> {
    let n = line.n();
    let last = pts.last()?;
    let h = (0..n)
        .filter(|&i| line.z[i] > 0.0)
        .max_by(|&a, &b| last.xv[a].abs().total_cmp(&last.xv[b].abs()))?;
    let outer = 2.0 * inner;
    if last.xv[h].abs() >= outer {
        return None;
    }
    let keep = pts.iter().rposition(|c| c.xv[h].abs() > outer)? + 1;
    if keep < 2 {
        return None;
    }
    let sg = pts[keep - 1].xv[h].signum();
    let mut got: Vec<Converged> = Vec::new();
    for s in [outer, inner, -inner, -outer].map(|u| sg * u) {
        let all: Vec<&Converged> = pts[keep - 2..keep].iter().chain(&got).collect();
        let two = &all[all.len() - 2..];
        let d: Vec<Vec<f64>> = two.iter().map(|c| c.sens(h)).collect();
        let pred: Vec<f64> = (0..n + 2)
            .map(|i| {
                hermite(
                    two[0].xv[h],
                    two[0].xv[i],
                    d[0][i],
                    two[1].xv[h],
                    two[1].xv[i],
                    d[1][i],
                    s,
                )
            })
            .collect();
        // The dense branch is held across the sign change: the reference is given the side of the new point.
        let (zx, zy, _) = two[1].zs;
        line.z_ref.set(Some((zx, zy, pred[line.r] < 0.0)));
        got.push(line.converged(pred, h, s, o)?);
    }
    let (c, z_c, ln_k0) = crossing_of(line, &got, h)?;
    let hk = confirmed(line, c, z_c)?;
    let step = got[3].xv[h] - got[2].xv[h];
    Some(Crossing {
        keep,
        points: got,
        critical: CriticalPoint {
            t: hk.t,
            p: hk.p,
            origin: CriticalOrigin::HeidemannKhalil,
            crossing: c,
            metastable: None,
        },
        z_c,
        h,
        step,
        note: format!(
            "critical point at {:.4} K, {:.1} Pa (Heidemann-Khalil) stepped across with ln K specified; the traced \
             line crosses at {:.4} K, {:.1} Pa, where the largest |ln K| is {ln_k0:.1e}",
            hk.t, hk.p, c.t, c.p
        ),
    })
}

fn point(c: &Converged, past: bool) -> EnvelopePoint {
    let n = c.x.len();
    EnvelopePoint {
        t: math::exp(c.xv[n]),
        p: math::exp(c.xv[n + 1]),
        ln_k: c.xv[..n].to_vec(),
        x: c.x.clone(),
        y: c.y.clone(),
        spec: c.spec,
        iterations: c.iterations,
        z_factors: (c.zs.0, c.zs.1),
        past_critical: past,
    }
}

/// Step 8: the cricondenbar (`bar`) or the cricondentherm, refined by converging points at the parabola's vertex
/// (P(T) for the cricondenbar with ln T specified; T(P) for the cricondentherm with ln P specified) until it moves
/// by less than 1e-4 K (1e-4 relative in P).
fn extremum(
    line: &Line<'_>,
    env: &Envelope,
    bar: bool,
    o: &EnvelopeOptions,
) -> Option<(TpPoint, EnvelopePoint, usize)> {
    let n = line.n();
    let key = |p: &EnvelopePoint| if bar { p.p } else { p.t };
    let k = (1..env.points.len().checked_sub(1)?)
        .filter(|&k| key(&env.points[k]) >= key(&env.points[k - 1]) && key(&env.points[k]) >= key(&env.points[k + 1]))
        .max_by(|&a, &b| key(&env.points[a]).total_cmp(&key(&env.points[b])))?;
    // (abscissa, ordinate): (T, P) for the cricondenbar, (P, T) for the cricondentherm.
    let ab = |p: &EnvelopePoint| if bar { (p.t, p.p) } else { (p.p, p.t) };
    let mut three: Vec<(f64, f64, Vec<f64>)> = (k - 1..=k + 1)
        .map(|j| {
            let p = &env.points[j];
            let mut xv = p.ln_k.clone();
            xv.push(math::ln(p.t));
            xv.push(math::ln(p.p));
            let (a, b) = ab(p);
            (a, b, xv)
        })
        .collect();
    let spec = if bar { n } else { n + 1 };
    let mut last = f64::NAN;
    for _ in 0..30 {
        let [(a0, b0, _), (a1, b1, _), (a2, b2, _)] = [&three[0], &three[1], &three[2]].map(|v| (v.0, v.1, ()));
        // Vertex of the parabola through the three points.
        let num = (a1 - a0) * (a1 - a0) * (b1 - b2) - (a1 - a2) * (a1 - a2) * (b1 - b0);
        let den = (a1 - a0) * (b1 - b2) - (a1 - a2) * (b1 - b0);
        if den == 0.0 || !num.is_finite() {
            break;
        }
        let a = a1 - 0.5 * num / den;
        let tol = if bar { 1e-4 } else { 1e-4 * a.abs() };
        if (a - last).abs() < tol {
            let best = three.iter().max_by(|x, y| x.1.total_cmp(&y.1))?;
            let tp = if bar {
                TpPoint { t: best.0, p: best.1 }
            } else {
                TpPoint { t: best.1, p: best.0 }
            };
            // The converged state at the extremum, as a point of the line.
            let (xv, ds, x, y, iterations) = line.correct(best.2.clone(), spec, best.2[spec], o)?;
            let c = Converged {
                xv,
                ds,
                spec,
                x,
                y,
                iterations,
                zs: line.z_last.get(),
            };
            return Some((tp, point(&c, env.points[k].past_critical), k));
        }
        last = a;
        // Start: every unknown interpolated quadratically (Lagrange) in the abscissa through the three points.
        let w: Vec<f64> = (0..3)
            .map(|i| {
                (0..3)
                    .filter(|&j| j != i)
                    .map(|j| (a - three[j].0) / (three[i].0 - three[j].0))
                    .product()
            })
            .collect();
        let start: Vec<f64> = (0..n + 2).map(|m| (0..3).map(|i| w[i] * three[i].2[m]).sum()).collect();
        if !start.iter().all(|v| v.is_finite()) {
            return None;
        }
        let (xv, _, _, _, _) = line.correct(start, spec, math::ln(a), o)?;
        let (t, p) = (math::exp(xv[n]), math::exp(xv[n + 1]));
        let (na, nb) = if bar { (t, p) } else { (p, t) };
        // Replace the lowest of the three.
        let worst = (0..3).min_by(|&x, &y| three[x].1.total_cmp(&three[y].1))?;
        three[worst] = (na, nb, xv);
    }
    None
}

// ------------------------------------------------------------------------------------------- Critical points

/// Smallest eigenvalue and its eigenvector of a symmetric matrix (cyclic Jacobi; deterministic).
fn min_eigen(a: &DenseMatrix) -> (f64, Vec<f64>) {
    let n = a.n();
    let mut m = a.clone();
    let mut v = DenseMatrix::identity(n);
    for _sweep in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in i + 1..n {
                off += m[(i, j)] * m[(i, j)];
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if m[(p, q)].abs() < 1e-300 {
                    continue;
                }
                let theta = (m[(q, q)] - m[(p, p)]) / (2.0 * m[(p, q)]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (mkp, mkq) = (m[(k, p)], m[(k, q)]);
                    m[(k, p)] = c * mkp - s * mkq;
                    m[(k, q)] = s * mkp + c * mkq;
                }
                for k in 0..n {
                    let (mpk, mqk) = (m[(p, k)], m[(q, k)]);
                    m[(p, k)] = c * mpk - s * mqk;
                    m[(q, k)] = s * mpk + c * mqk;
                }
                for k in 0..n {
                    let (vkp, vkq) = (v[(k, p)], v[(k, q)]);
                    v[(k, p)] = c * vkp - s * vkq;
                    v[(k, q)] = s * vkp + c * vkq;
                }
            }
        }
    }
    let i = (0..n).min_by(|&a, &b| m[(a, a)].total_cmp(&m[(b, b)])).unwrap_or(0);
    (m[(i, i)], (0..n).map(|k| v[(k, i)]).collect())
}

/// The scaled Hessian `B_ij = sqrt(n_i n_j) d2(A/RT)/dn_i dn_j` at T, V (for the present components only).
pub(crate) fn hessian(
    eos: &dyn ThermoModel,
    t: f64,
    v: f64,
    z: &[f64],
    idx: &[usize],
) -> Result<DenseMatrix, FlashError> {
    let h = eos.helmholtz(t, v, z)?;
    let m = idx.len();
    let mut b = DenseMatrix::zeros(m);
    for (a, &i) in idx.iter().enumerate() {
        for (c, &j) in idx.iter().enumerate() {
            let mut q = h.f_nn[(i, j)];
            if i == j {
                q += 1.0 / z[i];
            }
            b[(a, c)] = (z[i] * z[j]).sqrt() * q;
        }
    }
    Ok(b)
}

/// The quadratic form `dn^T Q(n) dn` with `Q = d2(A/RT)/dn dn`.
fn quad(eos: &dyn ThermoModel, t: f64, v: f64, n: &[f64], dn: &[f64]) -> Result<f64, FlashError> {
    let h = eos.helmholtz(t, v, n)?;
    let mut s = 0.0;
    for i in 0..n.len() {
        for j in 0..n.len() {
            let mut q = h.f_nn[(i, j)];
            if i == j && n[i] > 0.0 {
                q += 1.0 / n[i];
            }
            s += dn[i] * q * dn[j];
        }
    }
    Ok(s)
}

/// Volumes of the stability limit that [`critical_points`] scans, less one.
const LIMIT_STEPS: usize = 180;

/// Critical points of the mixture `z` by Heidemann and Khalil (1980) in the form of Michelsen and Heidemann (1981), found
/// without an envelope, ordered by temperature (THERMO-DESIGN 10). The stability limit is scanned in packing fraction
/// ([`stability_limit`]); every sign change of the cubic form at positive pressure starts [`critical_point_near`]. A sign
/// change where the limit jumps to another branch is not a critical point: no solution exists there and none is
/// returned (D161).
pub fn critical_points(eos: &CubicEos, z: &[f64]) -> Result<Vec<TpPoint>, FlashError> {
    if z.len() != eos.len() {
        return Err(FlashError::InvalidInput {
            what: "critical point: composition length",
            value: z.len() as f64,
        });
    }
    let mut out: Vec<TpPoint> = Vec::new();
    for w in stability_limit(eos, z, LIMIT_STEPS).windows(2) {
        if (w[0].cubic > 0.0) == (w[1].cubic > 0.0) || w[0].p.max(w[1].p) <= 0.0 {
            continue;
        }
        // The start: linear interpolation of the cubic form.
        let u = w[0].cubic / (w[0].cubic - w[1].cubic);
        let (t, v) = (w[0].t + u * (w[1].t - w[0].t), w[0].v + u * (w[1].v - w[0].v));
        if let Some(c) = critical_point_near(eos, z, t, v)
            && !out
                .iter()
                .any(|q| (q.t - c.t).abs() < 1e-6 * c.t && (q.p - c.p).abs() < 1e-6 * c.p)
        {
            out.push(c);
        }
    }
    out.sort_by(|a, b| a.t.total_cmp(&b.t));
    Ok(out)
}

/// The residuals of the criticality conditions of `z` at (T, v): the eigenvalue of the scaled Hessian nearest 0 and the
/// cubic form along its eigenvector, both 0 at a critical point. `v` in m3/mol, of the equation of state.
pub fn criticality(model: &dyn ThermoModel, z: &[f64], t: f64, v: f64) -> Option<(f64, f64)> {
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
    let idx: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let lam = eigen_near_zero(&hessian(model, t, v, &z, &idx).ok()?)?.0;
    Some((lam, cubic_form(model, t, v, &z, &idx)?))
}

/// The eigenvalue of the symmetric matrix `a` nearest 0 and its eigenvector, by inverse iteration.
pub(crate) fn eigen_near_zero(a: &DenseMatrix) -> Option<(f64, Vec<f64>)> {
    let n = a.n();
    let mut v = vec![1.0 / (n as f64).sqrt(); n];
    for _ in 0..200 {
        let old = v.clone();
        if lu_solve(&mut a.clone(), &mut v).is_err() {
            // Singular to rounding (the root itself). A shift of the diagonal, 100 times the solver's pivot limit,
            // leaves the eigenvectors as they are, and the eigenvalue is taken from `a`.
            // (at least 1, the ideal part of the diagonal: the one element of a pure component's matrix is 0).
            let big = (0..n).map(|i| a[(i, i)].abs()).fold(1.0, f64::max);
            let mut m = a.clone();
            for i in 0..n {
                m[(i, i)] += 100.0 * n as f64 * f64::EPSILON * big;
            }
            v.clone_from(&old);
            lu_solve(&mut m, &mut v).ok()?;
        }
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !norm.is_finite() || norm == 0.0 {
            return None;
        }
        // The sign that keeps the direction (it alternates when the eigenvalue is negative).
        let dot: f64 = v.iter().zip(&old).map(|(x, y)| x * y).sum();
        let scale = dot.signum() / norm;
        v.iter_mut().for_each(|x| *x *= scale);
        let moved = v.iter().zip(&old).fold(0.0_f64, |m, (x, y)| m.max((x - y).abs()));
        if moved < 1e-10 {
            // The Rayleigh quotient's error is the square of the vector's.
            let lam: f64 = a.mul_vec(&v)?.iter().zip(&v).map(|(x, y)| x * y).sum();
            return Some((lam, v));
        }
    }
    None
}

/// The cubic form of the criticality conditions at a point (T, v) of the stability limit: the derivative of the
/// quadratic form along the eigenvector of the eigenvalue nearest 0, signed so that it raises the mixture's b.
/// Central difference; the largest relative change of a mole number is 1e-4, whatever the trace components.
pub(crate) fn cubic_form(model: &dyn ThermoModel, t: f64, v: f64, z: &[f64], idx: &[usize]) -> Option<f64> {
    let n = z.len();
    let (_, u) = eigen_near_zero(&hessian(model, t, v, z, idx).ok()?)?;
    let mut dn = vec![0.0; n];
    for (a, &i) in idx.iter().enumerate() {
        dn[i] = z[i].sqrt() * u[a];
    }
    let dir: f64 = (0..n)
        .map(|i| dn[i] * model.critical(i).tc / model.critical(i).pc)
        .sum();
    if dir < 0.0 {
        dn.iter_mut().for_each(|d| *d = -*d);
    }
    let eps = 1e-4 / idx.iter().map(|&i| (dn[i] / z[i]).abs()).fold(0.0, f64::max);
    let plus: Vec<f64> = z.iter().zip(&dn).map(|(z, d)| z + eps * d).collect();
    let minus: Vec<f64> = z.iter().zip(&dn).map(|(z, d)| z - eps * d).collect();
    Some((quad(model, t, v, &plus, &dn).ok()? - quad(model, t, v, &minus, &dn).ok()?) / (2.0 * eps))
}

/// A point of the stability limit of a mixture.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LimitPoint {
    /// K, Pa, m3/mol (of the equation of state, untranslated).
    pub t: f64,
    pub p: f64,
    pub v: f64,
    /// The cubic form of the criticality conditions: a critical point lies where it changes sign.
    pub cubic: f64,
}

/// The stability limit of the mixture `z` at `steps + 1` volumes from b/v = 0.05 to 0.95: at each, the highest
/// temperature at which the scaled Hessian of the Helmholtz energy stops being positive definite, found by Cholesky
/// factorisation and bisection, and the sign of the cubic form there. Whether a mixture has a critical point is read
/// from it without an envelope (D159). Volumes with no limit above 10 K are left out.
pub fn stability_limit(eos: &CubicEos, z: &[f64], steps: usize) -> Vec<LimitPoint> {
    let n = z.len();
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
    let idx: Vec<usize> = (0..n).filter(|&i| z[i] > 0.0).collect();
    let omega_b = eos.config().family.constants().3;
    let b_mix: f64 = idx
        .iter()
        .map(|&i| z[i] * omega_b * fs_numerics::consts::R * eos.constants(i).tc / eos.constants(i).pc)
        .sum();
    let t_hi = 5.0 * idx.iter().map(|&i| eos.constants(i).tc).fold(0.0, f64::max);
    let stable = |t: f64, v: f64| -> Option<bool> {
        let mut h = hessian(eos, t, v, &z, &idx).ok()?;
        Some(cholesky_solve(&mut h, &mut vec![0.0; idx.len()]).is_ok())
    };
    let limit = |v: f64| -> Option<LimitPoint> {
        let mut hi = t_hi;
        if !stable(hi, v)? {
            return None;
        }
        let mut lo = hi / 1.05;
        while stable(lo, v)? {
            hi = lo;
            lo /= 1.05;
            if lo < 10.0 {
                return None;
            }
        }
        while hi - lo > 1e-13 * hi {
            let m = 0.5 * (lo + hi);
            if m <= lo || m >= hi {
                break;
            }
            if stable(m, v)? {
                hi = m;
            } else {
                lo = m;
            }
        }
        Some(LimitPoint {
            t: hi,
            p: CubicEos::pressure(eos, hi, v, &z).ok()?.p,
            v,
            cubic: cubic_form(eos, hi, v, &z, &idx)?,
        })
    };
    (0..=steps)
        .filter_map(|k| limit(b_mix / (0.05 + 0.9 * k as f64 / steps.max(1) as f64)))
        .collect()
}

/// Heidemann and Khalil's critical point nearest a starting temperature and molar volume (of the equation of state,
/// untranslated): the conditions of [`critical_points`] solved in brackets that grow around the start, without its
/// scan of volume and temperature. The eigenvalue followed is the one nearest 0; that it is the smallest is checked
/// at the solution. `None` when no critical point lies within 10 % in volume.
pub fn critical_point_near(model: &dyn ThermoModel, z: &[f64], t0: f64, v0: f64) -> Option<TpPoint> {
    let n = z.len();
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
    let idx: Vec<usize> = (0..n).filter(|&i| z[i] > 0.0).collect();
    let lam = |t: f64, v: f64| eigen_near_zero(&hessian(model, t, v, &z, &idx).ok()?);
    let spinodal = |v: f64| -> Option<f64> {
        let mut w = 1e-3;
        while w < 0.1 {
            let (lo, hi) = (t0 * (1.0 - w), t0 * (1.0 + w));
            if lam(lo, v)?.0 < 0.0 && lam(hi, v)?.0 > 0.0 {
                return brent(
                    |t| lam(t, v).map(|l| l.0).ok_or(()),
                    lo,
                    hi,
                    RootTol::x(1e-14, 1e-12),
                    200,
                )
                .ok()
                .map(|r| r.x);
            }
            w *= 2.0;
        }
        None
    };
    let cubic = |v: f64| -> Option<f64> {
        let t = spinodal(v)?;
        cubic_form(model, t, v, &z, &idx)
    };
    let mut w = 1e-3;
    while w < 0.1 {
        let (lo, hi) = (v0 * (1.0 - w), v0 * (1.0 + w));
        if (cubic(lo)? > 0.0) != (cubic(hi)? > 0.0) {
            let v = brent(|v| cubic(v).ok_or(()), lo, hi, RootTol::x(1e-13, 0.0), 200)
                .ok()?
                .x;
            let t = spinodal(v)?;
            // The smallest eigenvalue, not merely the one nearest 0.
            if min_eigen(&hessian(model, t, v, &z, &idx).ok()?).0 < -1e-8 {
                return None;
            }
            let p = model.pressure(t, v, &z).ok()?.p;
            return (p > 0.0).then_some(TpPoint { t, p });
        }
        w *= 2.0;
    }
    None
}

/// A two-phase envelope point at which a third phase is more stable (THERMO-DESIGN 10, task M4-3, D111): there the
/// two-phase envelope is not the true phase boundary.
#[derive(Debug, Clone, PartialEq)]
pub struct ThreePhaseFlag {
    /// Index in `Envelope::points`.
    pub index: usize,
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    /// The most negative tangent plane distance of the bulk phase (below [`BOUNDARY_TM`]); NaN when the stability
    /// test of the point failed.
    pub tm: f64,
    /// Composition of the incipient third phase, normalised (empty when the test failed).
    pub w: Vec<f64>,
}

/// A converged saturation point is on the boundary when its bulk phase is stable or has `|tm|` below this
/// (THERMO-DESIGN 8, "Every converged saturation point is verified"; the same rule for envelope points).
pub const BOUNDARY_TM: f64 = 1e-7;

/// The three-phase check of one envelope point (THERMO-DESIGN 10): the stability test of the bulk phase (`y` for
/// `beta >= 0.5`, else `x`) with the standard trials and the multiphase trials of M4-1 (pure-component trials, the
/// other phase, `z K^(+-1/3)`). The incipient phase lies on the tangent plane (`tm` about 0), so a trial with `tm`
/// below `-BOUNDARY_TM` is a third phase.
fn three_phase_point(
    model: &dyn ThermoModel,
    z: &[f64],
    beta: f64,
    index: usize,
    pt: &EnvelopePoint,
    o: &StabilityOptions,
) -> (Option<ThreePhaseFlag>, usize) {
    let present: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let (bulk, other) = if beta >= 0.5 { (&pt.y, &pt.x) } else { (&pt.x, &pt.y) };
    let trials = multiphase_trials(
        model,
        z,
        &present,
        &[bulk.clone(), other.clone()],
        &Screen::new(pt.t, pt.p, z.len()),
    );
    let flag = |tm: f64, w: Vec<f64>| ThreePhaseFlag {
        index,
        t: pt.t,
        p: pt.p,
        tm,
        w,
    };
    let (found, failed) = most_unstable(model, pt.t, pt.p, bulk, &trials, o);
    let f = match found {
        Err(_) => Some(flag(f64::NAN, Vec::new())),
        Ok(Some((tm, w))) if tm < -BOUNDARY_TM => {
            let s: f64 = w.iter().sum();
            Some(flag(tm, w.iter().map(|v| v / s).collect()))
        }
        Ok(_) => None,
    };
    (f, failed)
}

/// The trial of most negative `tm` that proves the phase `bulk` unstable, with the standard and the supplied trials,
/// and the number of supplied trials that failed. A trial can overflow (a heavy pseudo-component far below its dew
/// point: amounts of 1e30 and more), and its error ends the whole stability test; each supplied trial is then run by
/// itself, the failed ones are counted and the others still decide (D159). An error of the standard trials is the
/// result's.
#[allow(clippy::type_complexity, reason = "one private result, described above")]
fn most_unstable(
    model: &dyn ThermoModel,
    t: f64,
    p: f64,
    bulk: &[f64],
    trials: &[Vec<f64>],
    o: &StabilityOptions,
) -> (Result<Option<(f64, Vec<f64>)>, FlashError>, usize) {
    let run = |extra: Vec<Vec<f64>>, standard: bool| -> Result<Option<(f64, Vec<f64>)>, FlashError> {
        let opts = StabilityOptions {
            extra_trials: extra,
            standard_trials: standard,
            ..o.clone()
        };
        Ok(match stability(model, t, p, bulk, &opts)?.verdict {
            // Most negative first.
            StabilityVerdict::Unstable { trials } => trials.into_iter().next().map(|u| (u.tm, u.w)),
            StabilityVerdict::Stable => None,
        })
    };
    if let Ok(r) = run(trials.to_vec(), o.standard_trials) {
        return (Ok(r), 0);
    }
    let mut best = match run(Vec::new(), true) {
        Ok(b) => b,
        Err(e) => return (Err(e), 0),
    };
    let mut failed = 0;
    for w in trials {
        match run(vec![w.clone()], false) {
            Ok(Some(u)) if best.as_ref().is_none_or(|b| u.0 < b.0) => best = Some(u),
            Ok(_) => {}
            Err(_) => failed += 1,
        }
    }
    (Ok(best), failed)
}

/// How much the root nearest `z_factor` lies above the best root of the phase `c` in G/RT (0 with one root).
fn root_excess(model: &dyn ThermoModel, t: f64, p: f64, c: &[f64], z_factor: f64) -> Option<f64> {
    let a = model.eval(t, p, c, RootChoice::Liquid).ok()?;
    let b = model.eval(t, p, c, RootChoice::Vapour).ok()?;
    let g = |e: &fs_thermo::PhaseEval| {
        c.iter()
            .zip(&e.ln_phi)
            .map(|(c, l)| if *c > 0.0 { c * l } else { 0.0 })
            .sum::<f64>()
    };
    let (ga, gb) = (g(&a), g(&b));
    let own = if (a.z - z_factor).abs() <= (b.z - z_factor).abs() {
        ga
    } else {
        gb
    };
    Some(own - ga.min(gb))
}

/// The points with a phase on a root whose Gibbs energy exceeds its best root's by more than the corrector's
/// tolerance (1e-10).
fn metastable_roots(model: &dyn ThermoModel, points: &[EnvelopePoint]) -> Vec<MetastableRoot> {
    points
        .iter()
        .enumerate()
        .filter_map(|(index, q)| {
            let x = root_excess(model, q.t, q.p, &q.x, q.z_factors.0)?;
            let y = root_excess(model, q.t, q.p, &q.y, q.z_factors.1)?;
            let dg = x.max(y);
            (dg > 1e-10).then_some(MetastableRoot { index, dg })
        })
        .collect()
}

/// Whether the feed at the critical point `c` (compressibility factor `z_c`) has a more stable root or is unstable to
/// another phase (`tm < -BOUNDARY_TM`, the trials of the three-phase check), and the number of failed trials.
fn critical_metastable(
    model: &dyn ThermoModel,
    z: &[f64],
    c: &CriticalPoint,
    z_c: f64,
    o: &StabilityOptions,
) -> (Option<bool>, usize) {
    if root_excess(model, c.t, c.p, z, z_c).is_some_and(|dg| dg > 1e-10) {
        return (Some(true), 0);
    }
    let present: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let trials = multiphase_trials(model, z, &present, &[z.to_vec()], &Screen::new(c.t, c.p, z.len()));
    let (found, failed) = most_unstable(model, c.t, c.p, z, &trials, o);
    let m = found.ok().map(|f| f.is_some_and(|(tm, _)| tm < -BOUNDARY_TM));
    (m, failed)
}

/// The three-phase check of every point of `env` (THERMO-DESIGN 10; run by [`phase_envelope`] when
/// `EnvelopeOptions::max_phases >= 3`), for the feed `z` of the envelope; with the number of supplied trials that
/// failed.
pub fn three_phase_check(
    model: &dyn ThermoModel,
    z: &[f64],
    env: &Envelope,
    o: &StabilityOptions,
) -> (Vec<ThreePhaseFlag>, usize) {
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
    let mut flags = Vec::new();
    let mut failed = 0;
    for (k, pt) in env.points.iter().enumerate() {
        let (f, n) = three_phase_point(model, &z, env.beta, k, pt, o);
        flags.extend(f);
        failed += n;
    }
    (flags, failed)
}

/// The note of a three-phase check that found points off the true boundary.
fn three_phase_note(env: &Envelope) -> Option<String> {
    let failed = env.three_phase.iter().filter(|f| f.tm.is_nan()).count();
    let off: Vec<&ThreePhaseFlag> = env.three_phase.iter().filter(|f| !f.tm.is_nan()).collect();
    let mut parts = Vec::new();
    if !off.is_empty() {
        let (t0, t1) = off
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), f| (a.min(f.t), b.max(f.t)));
        let (p0, p1) = off
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), f| (a.min(f.p), b.max(f.p)));
        parts.push(format!(
            "three-phase check: the two-phase envelope is not the true boundary at {} of {} points ({t0:.2} to \
             {t1:.2} K, {p0:.4e} to {p1:.4e} Pa): a third phase is more stable there (three-phase envelopes are \
             later work)",
            off.len(),
            env.points.len()
        ));
    }
    if failed > 0 {
        parts.push(format!(
            "three-phase check: the stability test failed at {failed} points"
        ));
    }
    (!parts.is_empty()).then(|| parts.join("; "))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "tests")]
mod tests {
    use super::*;
    use fs_thermo::{CubicConstants, EosConfig, EosFamily};

    /// Methane and n-butane, PR (V026).
    fn binary() -> CubicEos {
        let c = |tc, pc, omega| CubicConstants {
            tc,
            pc,
            omega,
            water: false,
        };
        let mut cfg = EosConfig::new(EosFamily::PengRobinson, 2);
        cfg.kij.set(0, 1, 0.0133, 0.0, 0.0).unwrap();
        CubicEos::new(
            vec![c(190.564, 4_599_200.0, 0.011_42), c(425.125, 3_796_000.0, 0.201)],
            cfg,
        )
        .unwrap()
    }

    #[test]
    fn hermite_nodes_reproduces_a_polynomial() {
        // Four nodes with slopes determine a polynomial of degree 7.
        let f = |s: f64| 2.0 - s + 3.0 * (s * s) * (s * s) - 0.5 * (s * s * s) * (s * s * s) * s;
        let d = |s: f64| -1.0 + 12.0 * (s * s * s) - 3.5 * (s * s * s) * (s * s * s);
        let nodes: Vec<(f64, f64, f64)> = [0.4, 0.2, -0.2, -0.4].iter().map(|&s| (s, f(s), d(s))).collect();
        for s in [-0.4, -0.1, 0.0, 0.3, 0.4] {
            assert!((hermite_nodes(&nodes, s) - f(s)).abs() < 1e-13, "{s}");
        }
    }

    #[test]
    fn failed_trials_are_counted_and_the_others_decide() {
        let eos = binary();
        let z = [0.5, 0.5];
        let o = StabilityOptions::default();
        // An amount that overflowed: the stability test as a whole is an error.
        let bad = vec![f64::INFINITY, 1.0];
        let good = vec![0.1, 0.9];
        let opts = StabilityOptions {
            extra_trials: vec![bad.clone(), good.clone()],
            ..o.clone()
        };
        assert!(stability(&eos, 300.0, 3e6, &z, &opts).is_err());
        // Two-phase state: unstable, with the failed trial counted; the same tm as without it.
        let (r, failed) = most_unstable(&eos, 300.0, 3e6, &z, &[bad.clone(), good.clone()], &o);
        let (tm, _) = r.unwrap().unwrap();
        let (r0, failed0) = most_unstable(&eos, 300.0, 3e6, &z, std::slice::from_ref(&good), &o);
        assert_eq!((failed, failed0), (1, 0));
        assert!(tm < -1e-3 && (tm - r0.unwrap().unwrap().0).abs() < 1e-9);
        // Single-phase state: stable, and the failure still counted.
        let (r, failed) = most_unstable(&eos, 450.0, 1e6, &z, &[bad, good], &o);
        assert!(r.unwrap().is_none());
        assert_eq!(failed, 1);
    }

    #[test]
    fn local_critical_point_agrees_with_the_scan_and_invents_none() {
        let eos = binary();
        let z = [0.5, 0.5];
        // The reference script's critical point (V026, m39_critical_envelope.py; no engine code).
        let hk = TpPoint {
            t: 374.158_165_935,
            p: 9_853_707.02,
        };
        let scan = critical_points(&eos, &z).unwrap();
        assert_eq!(scan.len(), 1);
        assert!(
            (scan[0].t - hk.t).abs() < 1e-5 && (scan[0].p - hk.p).abs() < 1.0,
            "{scan:?}"
        );
        let zf = eos.eval(hk.t, hk.p, &z, RootChoice::Liquid).unwrap().z;
        let v = zf * fs_numerics::consts::R * hk.t / hk.p;
        let c = critical_point_near(&eos, &z, hk.t * 1.002, v * 0.99).unwrap();
        assert!((c.t - hk.t).abs() < 1e-5 && (c.p - hk.p).abs() < 1.0, "{c:?} {hk:?}");
        // Far from it, at a gas volume, there is none.
        assert!(critical_point_near(&eos, &z, 300.0, 10.0 * v).is_none());
        // The stability limit changes sign once.
        let limit = stability_limit(&eos, &z, 60);
        let n = limit
            .windows(2)
            .filter(|w| (w[0].cubic > 0.0) != (w[1].cubic > 0.0) && w[0].p.max(w[1].p) > 0.0)
            .count();
        assert_eq!(n, 1);
    }

    #[test]
    fn root_excess_is_zero_on_the_best_root_only() {
        let eos = binary();
        let c = [0.0, 1.0];
        // Butane at 300 K, 0.1 MPa: a gas with a metastable liquid root.
        let l = eos.eval(300.0, 1e5, &c, RootChoice::Liquid).unwrap();
        let v = eos.eval(300.0, 1e5, &c, RootChoice::Vapour).unwrap();
        assert_eq!(l.n_roots, 3);
        assert!(root_excess(&eos, 300.0, 1e5, &c, l.z).unwrap() > 0.1);
        assert!(root_excess(&eos, 300.0, 1e5, &c, v.z).unwrap() == 0.0);
    }
}
