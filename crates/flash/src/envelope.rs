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
//! The independent check of the critical point is [`critical_points`] (Heidemann and Khalil 1980, in the form of
//! Michelsen and Heidemann 1981): the smallest eigenvalue of the scaled Hessian of the Helmholtz energy at
//! constant T and V vanishes (solved for T at each volume), and so does the cubic form along its eigenvector
//! (solved for the volume).

use crate::multiphase::multiphase_trials;
use crate::saturation::wilson_start;
use crate::stability::{StabilityOptions, StabilityVerdict, stability};
use crate::{Fixed, FlashError};
use fs_numerics::{DenseMatrix, RootTol, brent, lu_solve, math};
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
        }
    }
}

/// One converged point of a line of constant vapour fraction.
#[derive(Debug, Clone, PartialEq)]
pub struct EnvelopePoint {
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    pub ln_k: Vec<f64>,
    /// Compositions of the phase of fraction `1 - beta` and of the phase of fraction `beta`, normalised.
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Index of the specified variable (`i < C`: ln K_i; `C`: ln T; `C + 1`: ln P).
    pub spec: usize,
    pub iterations: u32,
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

/// A traced line of constant vapour fraction.
#[derive(Debug, Clone, PartialEq)]
pub struct Envelope {
    pub beta: f64,
    /// In tracing order, from `p_min`.
    pub points: Vec<EnvelopePoint>,
    pub critical: Vec<TpPoint>,
    pub cricondenbar: Option<TpPoint>,
    pub cricondentherm: Option<TpPoint>,
    /// True when the line came back to `p_min` (or `t_min`) on its far side.
    pub complete: bool,
    /// Every stop reason and every event (step 9).
    pub notes: Vec<String>,
    /// Points where a third phase is more stable (THERMO-DESIGN 10; empty when `max_phases < 3`).
    pub three_phase: Vec<ThreePhaseFlag>,
}

const LN_K_CRIT: f64 = 0.01;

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
    }];
    let mut crit = Vec::new();
    // Step in the current specification's units, signed.
    let mut h = o.first_step;
    let mut spec = n + 1;
    let mut complete = false;
    let mut past = false;
    let mut out_pts = vec![point(&pts[0], past)];
    'trace: while out_pts.len() < o.max_points {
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
            notes.push(format!(
                "stopped at {:.4} K, {:.1} Pa: the step fell below 1e-10 (the line makes no progress)",
                t,
                math::exp(cur.xv[n + 1])
            ));
            break 'trace;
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
                    };
                }
                None => {
                    tries += 1;
                    h *= 0.5;
                    if tries > 8 {
                        notes.push(format!(
                            "stopped at {:.4} K, {:.1} Pa: the corrector failed after 8 step halvings",
                            t,
                            math::exp(cur.xv[n + 1])
                        ));
                        break 'trace;
                    }
                }
            }
        };
        // Step 7: the critical point, when ln K_ref changes sign.
        if (next.xv[r] < 0.0) != (cur.xv[r] < 0.0) {
            crit.push(critical_between(&line, cur, &next, r, &wide));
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
        // Keep only what the predictor needs (the output keeps every point).
        if pts.len() > 3 {
            pts.remove(0);
        }
    }
    if out_pts.len() >= o.max_points {
        notes.push(format!("stopped at the point limit ({})", o.max_points));
    }
    let mut env = Envelope {
        beta,
        points: out_pts,
        critical: crit,
        cricondenbar: None,
        cricondentherm: None,
        complete,
        notes,
        three_phase: Vec::new(),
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
    if o.max_phases >= 3 {
        env.three_phase = three_phase_check(model, &z, &env, &o.stability);
        if let Some(n) = three_phase_note(&env) {
            env.notes.push(n);
        }
    }
    Ok(env)
}

/// Step 7: the critical point between two converged points on either side of `ln K_r = 0`. A pair of points is
/// converged at `ln K_r = +-du` (each from the point on its side, with ln K_r specified), du = 0.01, else 0.02,
/// else 0.04, and the Hermite cubic through them is evaluated at 0. Falls back to the cubic through the two given
/// points if no pair converges.
fn critical_between(line: &Line<'_>, a: &Converged, b: &Converged, r: usize, o: &EnvelopeOptions) -> TpPoint {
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
fn hessian(eos: &CubicEos, t: f64, v: f64, z: &[f64], idx: &[usize]) -> Result<DenseMatrix, FlashError> {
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
fn quad(eos: &CubicEos, t: f64, v: f64, n: &[f64], dn: &[f64]) -> Result<f64, FlashError> {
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

/// Critical points of the mixture `z` by Heidemann and Khalil (1980) in the form of Michelsen and Heidemann
/// (1981), as the independent check of the envelope's (THERMO-DESIGN 10). The volume is scanned in packing
/// fraction b/v from 0.05 to 0.95; at each, the temperature where the smallest eigenvalue of the scaled Hessian
/// vanishes is found by Brent; every sign change of the cubic form (central difference along the eigenvector,
/// signed so that it raises the mixture's b) is refined by Brent. Ordered by temperature.
pub fn critical_points(eos: &CubicEos, z: &[f64]) -> Result<Vec<TpPoint>, FlashError> {
    let n = eos.len();
    if z.len() != n {
        return Err(FlashError::InvalidInput {
            what: "critical point: composition length",
            value: z.len() as f64,
        });
    }
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
    let idx: Vec<usize> = (0..n).filter(|&i| z[i] > 0.0).collect();
    let omega_b = eos.config().family.constants().3;
    let b_mix: f64 = idx
        .iter()
        .map(|&i| {
            let c = eos.constants(i);
            z[i] * omega_b * fs_numerics::consts::R * c.tc / c.pc
        })
        .sum();
    let b_i: Vec<f64> = (0..n)
        .map(|i| {
            let c = eos.constants(i);
            c.tc / c.pc
        })
        .collect();
    let t_hi = 5.0 * idx.iter().map(|&i| eos.constants(i).tc).fold(0.0, f64::max);
    let lam = |t: f64, v: f64| -> Result<f64, FlashError> { Ok(min_eigen(&hessian(eos, t, v, &z, &idx)?).0) };
    // Spinodal temperature at volume v: highest T below t_hi with lambda_min = 0.
    let spinodal = |v: f64| -> Option<f64> {
        let mut hi = t_hi;
        if lam(hi, v).ok()? <= 0.0 {
            return None;
        }
        let mut lo = hi;
        loop {
            lo /= 1.05;
            if lo < 10.0 {
                return None;
            }
            match lam(lo, v) {
                Ok(l) if l < 0.0 => break,
                Ok(_) => hi = lo,
                Err(_) => return None,
            }
        }
        brent(|t| lam(t, v), lo, hi, RootTol::x(1e-14, 1e-12), 200)
            .ok()
            .map(|r| r.x)
    };
    let cubic = |v: f64| -> Option<(f64, f64)> {
        let t = spinodal(v)?;
        let (_, u) = min_eigen(&hessian(eos, t, v, &z, &idx).ok()?);
        let mut dn = vec![0.0; n];
        for (a, &i) in idx.iter().enumerate() {
            dn[i] = z[i].sqrt() * u[a];
        }
        let dir: f64 = dn.iter().zip(&b_i).map(|(d, b)| d * b).sum();
        if dir < 0.0 {
            dn.iter_mut().for_each(|d| *d = -*d);
        }
        let norm = dn.iter().map(|d| d * d).sum::<f64>().sqrt();
        let eps = 1e-4 * idx.iter().map(|&i| z[i]).fold(f64::INFINITY, f64::min).min(1.0) / norm.max(1e-300);
        let plus: Vec<f64> = z.iter().zip(&dn).map(|(z, d)| z + eps * d).collect();
        let minus: Vec<f64> = z.iter().zip(&dn).map(|(z, d)| z - eps * d).collect();
        let c = (quad(eos, t, v, &plus, &dn).ok()? - quad(eos, t, v, &minus, &dn).ok()?) / (2.0 * eps);
        Some((c, t))
    };
    let mut out = Vec::new();
    let steps = 180;
    let eta = |k: usize| 0.05 + 0.9 * k as f64 / steps as f64;
    let mut prev: Option<(f64, f64)> = None;
    for k in 0..=steps {
        let v = b_mix / eta(k);
        let cur = cubic(v).map(|(c, _)| (v, c));
        if let (Some((v0, c0)), Some((v1, c1))) = (prev, cur)
            && (c0 > 0.0) != (c1 > 0.0)
        {
            let root = brent(
                |v| cubic(v).map(|(c, _)| c).ok_or(()),
                v1.min(v0),
                v1.max(v0),
                RootTol::x(1e-13, 0.0),
                200,
            );
            if let Ok(r) = root
                && let Some(t) = spinodal(r.x)
            {
                let p = eos.pressure(t, r.x, &z)?.p;
                // A mechanically meaningless root (negative pressure, at the spinodal of a very cold liquid) is
                // not a critical point.
                if p > 0.0 {
                    out.push(TpPoint { t, p });
                }
            }
        }
        prev = cur;
    }
    out.sort_by(|a, b| a.t.total_cmp(&b.t));
    Ok(out)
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
) -> Option<ThreePhaseFlag> {
    let present: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    let (bulk, other) = if beta >= 0.5 { (&pt.y, &pt.x) } else { (&pt.x, &pt.y) };
    let opts = StabilityOptions {
        extra_trials: multiphase_trials(model, z, &present, &[bulk.clone(), other.clone()]),
        ..o.clone()
    };
    let flag = |tm: f64, w: Vec<f64>| ThreePhaseFlag {
        index,
        t: pt.t,
        p: pt.p,
        tm,
        w,
    };
    let a = match stability(model, pt.t, pt.p, bulk, &opts) {
        Ok(a) => a,
        Err(_) => return Some(flag(f64::NAN, Vec::new())),
    };
    let StabilityVerdict::Unstable { trials } = a.verdict else {
        return None;
    };
    // Most negative first.
    let tr = trials.into_iter().next()?;
    if tr.tm >= -BOUNDARY_TM {
        return None;
    }
    let s: f64 = tr.w.iter().sum();
    Some(flag(tr.tm, tr.w.iter().map(|v| v / s).collect()))
}

/// The three-phase check of every point of `env` (THERMO-DESIGN 10; run by [`phase_envelope`] when
/// `EnvelopeOptions::max_phases >= 3`), for the feed `z` of the envelope.
pub fn three_phase_check(
    model: &dyn ThermoModel,
    z: &[f64],
    env: &Envelope,
    o: &StabilityOptions,
) -> Vec<ThreePhaseFlag> {
    let sum: f64 = z.iter().sum();
    let z: Vec<f64> = z.iter().map(|v| v / sum).collect();
    env.points
        .iter()
        .enumerate()
        .filter_map(|(k, pt)| three_phase_point(model, &z, env.beta, k, pt, o))
        .collect()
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
