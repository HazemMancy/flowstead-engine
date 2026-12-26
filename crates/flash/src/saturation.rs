//! Flashes at a fixed vapour fraction: bubble point, dew point, quality (THERMO-DESIGN 8.4, task M3-4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Unknowns `ln K_1 .. ln K_C` and `ln T` (pressure given) or `ln P` (temperature given); equations [M80]
//! `F_i = ln K_i + ln phi_i^V(y) - ln phi_i^L(x)`, `F_(C+1) = sum (y_i - x_i)` with `x_i = z_i / (1 - beta +
//! beta K_i)`, `y_i = K_i x_i` (not normalised). Full Newton with the analytic Jacobian of THERMO-DESIGN 8.4 and the
//! step limits there, from the Wilson estimate.
//!
//! All solutions (retrograde dew points) and the fall-back when Newton fails: THERMO-DESIGN 8.4 route 3 traces the
//! line of the given vapour fraction with the envelope tracer of section 10 (task M3-5, D74), and every crossing of
//! the given pressure or temperature is polished by the same Newton from the interpolated state. Only when the
//! trace fails, does not close, or a crossing does not converge does the scan of D68 run as well: the other axis
//! scanned with the PT flash, each change of side bracketed and polished by Newton (bisection with the PT flash if
//! that Newton fails). The primary solution follows D11. Every saturation point
//! (vapour fraction 0 or 1) is verified with a stability test of the bulk phase.

use crate::{
    FlashError, FlashOptions, StabilityOptions, StabilityVerdict, flash_pt, pure_saturation, stability, wilson_ln_k,
};
use fs_numerics::{DenseMatrix, lu_solve, math};
use fs_thermo::{PhaseLabel, RootChoice, ThermoModel};
use std::rc::Rc;

/// The temperature past which a cubic's attraction is not physical, and the component it comes from (D160).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlphaLimit {
    pub component: usize,
    /// K.
    pub t: f64,
}

/// Where the alpha function of the present component (mole fraction above 0) with the highest critical temperature
/// reaches zero; the next highest when that one's has no zero; `None` when none has. The limit is above that
/// component's critical temperature, because (1 + 1 / m)^2 > 1 for every m > 0 (D160).
pub fn alpha_limit(model: &dyn ThermoModel, z: &[f64]) -> Option<AlphaLimit> {
    (0..model.n_components().min(z.len()))
        .filter(|&i| z[i] > 0.0)
        .filter_map(|i| {
            model
                .alpha_zero(i)
                .map(|t| (model.critical(i).tc, AlphaLimit { component: i, t }))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, l)| l)
}

/// Which variable is fixed besides the vapour fraction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Fixed {
    /// Pressure, Pa: the temperature is solved for.
    Pressure(f64),
    /// Temperature, K: the pressure is solved for.
    Temperature(f64),
}

/// How a saturation point was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SatRoute {
    /// Newton from the Wilson estimate.
    Newton,
    /// Newton from a PT flash next to a bracket of the scan.
    ScanNewton,
    /// Bisection with the PT flash inside a bracket of the scan (Newton from its end failed), then Newton from the
    /// bisected state.
    ScanBisection,
    /// Newton from a crossing of the traced line of this vapour fraction (THERMO-DESIGN 8.4 route 3, task M3-5).
    Envelope,
}

/// One state at the specified vapour fraction.
#[derive(Debug, Clone, PartialEq)]
pub struct SaturationPoint {
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    /// The specified vapour fraction.
    pub vf: f64,
    /// Liquid and vapour compositions, normalised (at vf = 1 the liquid is the first drop; at vf = 0 the vapour is
    /// the first bubble).
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub iterations: u32,
    pub route: SatRoute,
    /// Smallest tangent plane distance of the bulk phase (vf 0 or 1); `None` for 0 < vf < 1.
    pub bulk_tm: Option<f64>,
}

/// All solutions; `primary` by the rule of D11 (THERMO-DESIGN 8.4).
#[derive(Debug, Clone, PartialEq)]
pub struct SaturationResult {
    pub primary: SaturationPoint,
    pub others: Vec<SaturationPoint>,
    pub notes: Vec<String>,
}

/// Tolerances and the scan of the fall-back route.
#[derive(Debug, Clone, PartialEq)]
pub struct SaturationOptions {
    /// Newton converges when `max |F| < tol`.
    pub tol: f64,
    pub max_newton: u32,
    /// Points of the scan (log-spaced).
    pub scan_points: usize,
    /// Scan range, K or Pa; `None`: from the components' critical constants (see [`scan_range`]).
    pub range: Option<(f64, f64)>,
    /// Options of the PT flashes of the scan.
    pub flash: FlashOptions,
    /// Warm start (route 1 of THERMO-DESIGN 8.4): ln K and the temperature and pressure of a previous solution;
    /// tried first.
    pub warm: Option<(Vec<f64>, f64, f64)>,
    /// Newton's estimate of its own error in ln K must also be at most this part of the largest |ln K| (D168): a control
    /// parameter, not from a source. At a solution whose phases have collapsed into one the estimate is about a third.
    pub resolved: f64,
    /// Use the scan of D68 instead of the traced line (route 3): for tests that compare the two routes.
    pub force_scan: bool,
}

impl Default for SaturationOptions {
    fn default() -> Self {
        Self {
            tol: 1e-10,
            max_newton: 50,
            scan_points: 120,
            range: None,
            flash: FlashOptions::default(),
            warm: None,
            resolved: 0.01,
            force_scan: false,
        }
    }
}

/// A vapour fraction of 0 or 1 is a saturation point; a bulk-phase tangent plane distance below this marks a
/// false saturation point (THERMO-DESIGN 8.4: inside a three-phase region).
const TM_BOUNDARY: f64 = -1e-7;
const TRIVIAL: f64 = 1e-8;
/// Traced points of a smaller |ln K| than this scatter (D159); used only to say how close a critical point is.
const CLEAR_OF_CRITICAL: f64 = 0.05;

fn check_feed(model: &dyn ThermoModel, vf: f64, z: &[f64]) -> Result<Vec<f64>, FlashError> {
    if !(0.0..=1.0).contains(&vf) {
        return Err(FlashError::InvalidInput {
            what: "vapour fraction",
            value: vf,
        });
    }
    if z.len() != model.n_components() {
        return Err(FlashError::InvalidInput {
            what: "composition length",
            value: z.len() as f64,
        });
    }
    let mut sum = 0.0;
    for &zi in z {
        if !(zi.is_finite() && zi >= 0.0) {
            return Err(FlashError::InvalidInput {
                what: "mole fraction",
                value: zi,
            });
        }
        sum += zi;
    }
    if !(sum > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "sum of mole fractions",
            value: sum,
        });
    }
    Ok(z.iter().map(|v| v / sum).collect())
}

fn normalise(v: &[f64]) -> Vec<f64> {
    let s: f64 = v.iter().sum();
    v.iter().map(|x| x / s).collect()
}

/// The Newton system of THERMO-DESIGN 8.4 from `ln_k` and the free variable (ln T or ln P).
struct Newton<'a> {
    model: &'a dyn ThermoModel,
    z: &'a [f64],
    vf: f64,
    fixed: Fixed,
    /// The largest |ln K| at which the residual was below its tolerance and the two phases could not be told apart.
    unresolved: std::cell::Cell<Option<f64>>,
}

/// The critical point a traced line crosses, and how fast the phases become alike towards it: the largest |ln K| over
/// |ln (P / Pc)| (or T) at the traced point nearest the crossing.
#[derive(Clone, Copy)]
struct Crossing {
    t: f64,
    p: f64,
    slope: f64,
}

/// Residuals, Jacobian, normalised liquid and vapour compositions.
type System = (Vec<f64>, DenseMatrix, Vec<f64>, Vec<f64>);

struct Converged {
    t: f64,
    p: f64,
    x: Vec<f64>,
    y: Vec<f64>,
    iterations: u32,
}

impl Newton<'_> {
    fn tp(&self, free: f64) -> (f64, f64) {
        match self.fixed {
            Fixed::Pressure(p) => (math::exp(free), p),
            Fixed::Temperature(t) => (t, math::exp(free)),
        }
    }

    /// Residuals and Jacobian at (ln K, free).
    fn system(&self, ln_k: &[f64], free: f64) -> Result<System, FlashError> {
        let n = self.z.len();
        let (t, p) = self.tp(free);
        let b = self.vf;
        let k: Vec<f64> = ln_k.iter().map(|&l| math::exp(l)).collect();
        let x: Vec<f64> = self.z.iter().zip(&k).map(|(z, k)| z / (1.0 - b + b * k)).collect();
        let y: Vec<f64> = x.iter().zip(&k).map(|(x, k)| k * x).collect();
        let (sx, sy): (f64, f64) = (x.iter().sum(), y.iter().sum());
        let (xn, yn) = (normalise(&x), normalise(&y));
        let (el, dl) = self.model.eval_with_derivs(t, p, &xn, RootChoice::Liquid)?;
        let (ev, dv) = self.model.eval_with_derivs(t, p, &yn, RootChoice::Vapour)?;
        let mut f = vec![0.0; n + 1];
        let mut jac = DenseMatrix::zeros(n + 1);
        for i in 0..n {
            // An absent component is no unknown: its row is the identity, so that it changes neither the number of
            // iterations nor a pivot (D169).
            if !(self.z[i] > 0.0) {
                jac[(i, i)] = 1.0;
                continue;
            }
            f[i] = ln_k[i] + ev.ln_phi[i] - el.ln_phi[i];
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
            jac[(i, n)] = match self.fixed {
                Fixed::Pressure(_) => t * (dv.dlnphi_dt[i] - dl.dlnphi_dt[i]),
                Fixed::Temperature(_) => p * (dv.dlnphi_dp[i] - dl.dlnphi_dp[i]),
            };
        }
        f[n] = sy - sx;
        for kk in 0..n {
            jac[(n, kk)] = if self.z[kk] > 0.0 {
                x[kk] * y[kk] / self.z[kk]
            } else {
                0.0
            };
        }
        Ok((f, jac, xn, yn))
    }

    /// Largest magnitude over the components present.
    fn largest(&self, v: &[f64]) -> f64 {
        v.iter()
            .zip(self.z)
            .filter(|(_, z)| **z > 0.0)
            .fold(0.0_f64, |m, (v, _)| m.max(v.abs()))
    }

    /// Whether the phases of a state within the residual tolerance can be told apart (D168). Beside a critical point the
    /// residual falls as the cube of ln K, so it is small there with or without a second phase. The Newton step `d`, the
    /// inverse Jacobian on the residual, is the error left in ln K: it must be small against ln K itself, and so must
    /// the step after it, as one step can be small by accident.
    fn resolved(&self, ln_k: &[f64], free: f64, d: &[f64], o: &SaturationOptions) -> bool {
        let n = self.z.len();
        let (size, step) = (self.largest(ln_k), self.largest(&d[..n]));
        if step > o.resolved * size {
            return false;
        }
        if step <= o.tol {
            return true;
        }
        let next: Vec<f64> = ln_k.iter().zip(d).map(|(l, d)| l + d).collect();
        let Ok((f, mut jac, _, _)) = self.system(&next, free + d[n]) else {
            return false;
        };
        let mut d: Vec<f64> = f.iter().map(|v| -v).collect();
        lu_solve(&mut jac, &mut d).is_ok() && self.largest(&d[..n]) <= o.resolved * self.largest(&next)
    }

    fn solve(&self, mut ln_k: Vec<f64>, mut free: f64, o: &SaturationOptions) -> Option<Converged> {
        let n = self.z.len();
        for it in 1..=o.max_newton {
            let Ok((f, mut jac, xn, yn)) = self.system(&ln_k, free) else {
                return None;
            };
            let fmax = f.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            if !fmax.is_finite() {
                return None;
            }
            let trivial = ln_k
                .iter()
                .zip(self.z)
                .filter(|(_, z)| **z > 0.0)
                .map(|(l, _)| l * l)
                .sum::<f64>()
                < TRIVIAL;
            if trivial {
                return None;
            }
            let mut d: Vec<f64> = f.iter().map(|v| -v).collect();
            let solved = lu_solve(&mut jac, &mut d).is_ok();
            if fmax < o.tol {
                if solved && self.resolved(&ln_k, free, &d, o) {
                    let (t, p) = self.tp(free);
                    return Some(Converged {
                        t,
                        p,
                        x: xn,
                        y: yn,
                        iterations: it - 1,
                    });
                }
                let size = self.largest(&ln_k);
                self.unresolved
                    .set(Some(self.unresolved.get().map_or(size, |s| s.max(size))));
            }
            if !solved {
                return None;
            }
            // Step limits of THERMO-DESIGN 8.4.
            let lim_free = match self.fixed {
                Fixed::Pressure(_) => 0.1,
                Fixed::Temperature(_) => 0.5,
            };
            let mut scale: f64 = 1.0;
            for (i, di) in d.iter().enumerate() {
                let lim = if i == n { lim_free } else { 1.0 };
                if di.abs() > lim {
                    scale = scale.min(lim / di.abs());
                }
            }
            if !scale.is_finite() || scale <= 0.0 {
                return None;
            }
            for i in 0..n {
                ln_k[i] += scale * d[i];
            }
            free += scale * d[n];
        }
        None
    }
}

/// Wilson estimate: the free variable that solves `sum z (K - 1) / (1 - vf + vf K) = 0` with Wilson K-values, by
/// bisection in its logarithm; returns (ln K, free).
pub(crate) fn wilson_start(model: &dyn ThermoModel, z: &[f64], vf: f64, fixed: Fixed) -> (Vec<f64>, f64) {
    let n = z.len();
    let at = |free: f64| -> Vec<f64> {
        let (t, p) = match fixed {
            Fixed::Pressure(p) => (math::exp(free), p),
            Fixed::Temperature(t) => (t, math::exp(free)),
        };
        (0..n).map(|i| wilson_ln_k(model, t, p, i)).collect()
    };
    let g = |free: f64| -> f64 {
        at(free)
            .iter()
            .zip(z)
            .map(|(l, zi)| {
                let k = math::exp(*l);
                zi * (k - 1.0) / (1.0 - vf + vf * k)
            })
            .sum()
    };
    // g rises with T and falls with P.
    let (mut lo, mut hi) = match fixed {
        Fixed::Pressure(_) => (math::ln(10.0), math::ln(5000.0)),
        Fixed::Temperature(_) => (math::ln(1e-3), math::ln(1e10)),
    };
    let rising = matches!(fixed, Fixed::Pressure(_));
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if (g(mid) > 0.0) == rising {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let free = 0.5 * (lo + hi);
    (at(free), free)
}

/// Default scan range: temperature from max(20 K, 0.25 min Tc) to 2.5 max Tc; pressure from 1 Pa to 6 max Pc.
pub fn scan_range(model: &dyn ThermoModel, z: &[f64], fixed: Fixed) -> (f64, f64) {
    let present = (0..model.n_components())
        .filter(|&i| z[i] > 0.0)
        .map(|i| model.critical(i));
    let (mut tmin, mut tmax, mut pmax) = (f64::INFINITY, 0.0_f64, 0.0_f64);
    for c in present {
        tmin = tmin.min(c.tc);
        tmax = tmax.max(c.tc);
        pmax = pmax.max(c.pc);
    }
    match fixed {
        Fixed::Pressure(_) => ((0.25 * tmin).max(20.0), 2.5 * tmax),
        Fixed::Temperature(_) => (1.0, 6.0 * pmax),
    }
}

/// Side of the specification at one scan point: `beta - vf` with one phase counted as just outside
/// (vapour above 1, liquid below 0). `None` if the PT flash failed there.
fn side(
    model: &dyn ThermoModel,
    z: &[f64],
    vf: f64,
    t: f64,
    p: f64,
    o: &FlashOptions,
) -> Option<(f64, Option<Vec<f64>>)> {
    let r = flash_pt(model, t, p, z, o).ok()?;
    if r.phases.len() == 2 {
        let (v, l) = (&r.phases[0], &r.phases[1]);
        let ln_k =
            v.x.iter()
                .zip(&l.x)
                .map(|(y, x)| if *x > 0.0 && *y > 0.0 { math::ln(y / x) } else { 0.0 })
                .collect();
        return Some((r.beta - vf, Some(ln_k)));
    }
    let b = if r.phases[0].label == PhaseLabel::Vapour {
        1.0 + 1e-9
    } else {
        -1e-9
    };
    Some((b - vf, None))
}

fn bulk_tm(model: &dyn ThermoModel, z: &[f64], t: f64, p: f64, o: &StabilityOptions) -> Option<f64> {
    let a = stability(model, t, p, z, o).ok()?;
    let m = a.trials.iter().map(|tr| tr.tm).fold(f64::INFINITY, f64::min);
    Some(match a.verdict {
        StabilityVerdict::Stable => m.max(0.0),
        StabilityVerdict::Unstable { .. } => m,
    })
}

/// What the phase of fraction vf of a solution is.
enum VapourSide {
    /// The loosest packed phase, and a gas: the solution has the vapour fraction asked for.
    Gas,
    /// The tighter packed phase: the solution has the vapour fraction 1 - vf.
    Swapped,
    /// The looser packed phase, but a liquid: two liquids.
    Liquid,
    /// The same, where the fluid has no critical point to tell by (D170).
    NoCriticalPoint,
}

/// With the warning of a name that could not be decided (D231).
fn vapour_side(model: &dyn ThermoModel, s: &SaturationPoint) -> Result<(VapourSide, Option<String>), FlashError> {
    let gas = model.eval(s.t, s.p, &s.y, RootChoice::Vapour)?;
    let liquid = model.eval(s.t, s.p, &s.x, RootChoice::Liquid)?;
    if crate::pt::looseness(model, &gas, &s.y) < crate::pt::looseness(model, &liquid, &s.x) {
        return Ok((VapourSide::Swapped, None));
    }
    let name = crate::name_phase(model, s.t, s.p, &s.y, &gas);
    let (name, warning) = crate::gas_or_liquid::name_or_warn(model, s.t, s.p, &s.y, gas.v, name)?;
    let side = match name {
        crate::DenseFluid::Gas => VapourSide::Gas,
        crate::DenseFluid::Liquid | crate::DenseFluid::Unstable => VapourSide::Liquid,
        crate::DenseFluid::NoCriticalPoint | crate::DenseFluid::CriticalPointUnknown => VapourSide::NoCriticalPoint,
    };
    Ok((side, warning))
}

/// One component present (THERMO-DESIGN 8.6): every vapour fraction is the saturation state, K = 1 (which the
/// mixture system would take for the trivial solution). Temperature given: [`pure_saturation`]; pressure given:
/// the temperature at which it equals that pressure, by bisection in T on [`pure_saturation`].
fn pure(model: &dyn ThermoModel, z: &[f64], i: usize, vf: f64, fixed: Fixed) -> Result<SaturationResult, FlashError> {
    let tc = model.critical(i).tc;
    let unreachable = |what: &'static str, value: f64, reason: String| FlashError::SpecNotReachable {
        spec: what,
        value,
        reason,
    };
    let (t, p, iterations) = match fixed {
        Fixed::Temperature(t) => match pure_saturation(model, t, i)? {
            Some(s) => (t, s.p, s.iterations),
            None => {
                return Err(unreachable(
                    "temperature",
                    t,
                    format!("a pure component has no saturation state at or above its critical temperature ({tc} K)"),
                ));
            }
        },
        Fixed::Pressure(p) => {
            let (mut lo, mut hi) = (0.2 * tc, tc);
            let mut top = None;
            // The highest temperature with a saturation state found (just below Tc).
            let mut gap = 1.0;
            for _ in 1..=40 {
                gap *= 0.5;
                let tt = tc * (1.0 - gap);
                match pure_saturation(model, tt, i)? {
                    Some(s) => top = Some((tt, s.p)),
                    None if top.is_some() => break,
                    // Nothing yet: far below Tc a heavy component's saturation pressure can be too small for the
                    // cubic's liquid root to be told from rounding (from about 0.53 Tc at omega 2.7, D165). Go on up.
                    None => {}
                }
            }
            let Some((t_top, p_top)) = top else {
                return Err(unreachable(
                    "pressure",
                    p,
                    "no saturation state found for this component".into(),
                ));
            };
            if p > p_top {
                return Err(unreachable(
                    "pressure",
                    p,
                    format!("above the critical pressure of this pure component (saturation reaches {p_top:.6e} Pa)"),
                ));
            }
            hi = hi.min(t_top);
            let mut n = 0;
            let mut lost = 0.0_f64;
            for _ in 0..100 {
                n += 1;
                let mid = 0.5 * (lo + hi);
                match pure_saturation(model, mid, i)? {
                    Some(s) if s.p > p => hi = mid,
                    Some(_) => lo = mid,
                    // Below `t_top` a state is only lost where its pressure is too small to resolve (see above).
                    None => {
                        lo = mid;
                        lost = mid;
                    }
                }
                if hi - lo < 1e-12 * hi {
                    break;
                }
            }
            if lost > 0.0 && lo - lost <= 1e-9 * lost {
                return Err(unreachable(
                    "pressure",
                    p,
                    format!("this pure component's saturation pressure is too small to resolve near {lost:.1} K"),
                ));
            }
            (0.5 * (lo + hi), p, n)
        }
    };
    Ok(SaturationResult {
        primary: SaturationPoint {
            t,
            p,
            vf,
            x: z.to_vec(),
            y: z.to_vec(),
            iterations,
            route: SatRoute::Newton,
            bulk_tm: None,
        },
        others: Vec::new(),
        notes: vec!["one component: bubble and dew point coincide (THERMO-DESIGN 8.6)".into()],
    })
}

/// Where a traced line of one vapour fraction comes from: [`trace`], or a line already traced with the same options.
type Lines<'a> = dyn FnMut(f64, &crate::EnvelopeOptions) -> Result<Rc<crate::Envelope>, FlashError> + 'a;

/// A new line for every call.
fn trace<'a>(model: &'a dyn ThermoModel, z: &'a [f64]) -> impl FnMut(f64, &crate::EnvelopeOptions) -> LineResult + 'a {
    move |vf, eo| crate::phase_envelope(model, z, vf, eo).map(Rc::new)
}

type LineResult = Result<Rc<crate::Envelope>, FlashError>;

/// The four saturation points of a stream: temperatures at its pressure, pressures at its temperature.
#[derive(Debug, Clone)]
pub struct SaturationPoints {
    /// Vapour fraction 0 at the pressure.
    pub bubble_t: Result<SaturationResult, FlashError>,
    /// Vapour fraction 1 at the pressure.
    pub dew_t: Result<SaturationResult, FlashError>,
    /// Vapour fraction 0 at the temperature.
    pub bubble_p: Result<SaturationResult, FlashError>,
    /// Vapour fraction 1 at the temperature.
    pub dew_p: Result<SaturationResult, FlashError>,
}

/// The bubble and dew points of `z` at pressure `p` (Pa) and at temperature `t` (K): what [`flash_p_vf`] and [`flash_t_vf`] give at the
/// vapour fractions 0 and 1, bit for bit, results and errors alike, in less time (D191). Two questions with the same options of
/// the traced line share it, and the lines are traced without the three-phase check of their points, which no saturation point
/// reads.
pub fn saturation_points(
    model: &dyn ThermoModel,
    t: f64,
    p: f64,
    z: &[f64],
    o: &SaturationOptions,
) -> SaturationPoints {
    let mut kept: Vec<(f64, crate::EnvelopeOptions, LineResult)> = Vec::new();
    // The composition the lines are traced for is the one `solve` checks and normalises.
    let mut point = |vf: f64, fixed: Fixed| -> Result<SaturationResult, FlashError> {
        let feed = check_feed(model, vf, z)?;
        let mut lines = |vf: f64, eo: &crate::EnvelopeOptions| -> LineResult {
            let eo = crate::EnvelopeOptions {
                max_phases: 2,
                ..eo.clone()
            };
            if let Some((_, _, line)) = kept.iter().find(|k| k.0.to_bits() == vf.to_bits() && k.1 == eo) {
                return line.clone();
            }
            let line = trace(model, &feed)(vf, &eo);
            kept.push((vf, eo, line.clone()));
            line
        };
        solve_with(model, z, vf, fixed, o, &mut lines)
    };
    let mut at_p = |vf: f64| {
        if p.is_finite() && p > 0.0 {
            point(vf, Fixed::Pressure(p))
        } else {
            flash_p_vf(model, p, vf, z, o)
        }
    };
    let (bubble_t, dew_t) = (at_p(0.0), at_p(1.0));
    let mut at_t = |vf: f64| {
        if t.is_finite() && t > 0.0 {
            point(vf, Fixed::Temperature(t))
        } else {
            flash_t_vf(model, t, vf, z, o)
        }
    };
    let (bubble_p, dew_p) = (at_t(0.0), at_t(1.0));
    SaturationPoints {
        bubble_t,
        dew_t,
        bubble_p,
        dew_p,
    }
}

fn solve(
    model: &dyn ThermoModel,
    z: &[f64],
    vf: f64,
    fixed: Fixed,
    o: &SaturationOptions,
) -> Result<SaturationResult, FlashError> {
    let feed = check_feed(model, vf, z)?;
    solve_with(model, z, vf, fixed, o, &mut trace(model, &feed))
}

fn solve_with(
    model: &dyn ThermoModel,
    z: &[f64],
    vf: f64,
    fixed: Fixed,
    o: &SaturationOptions,
    lines: &mut Lines<'_>,
) -> Result<SaturationResult, FlashError> {
    let z = check_feed(model, vf, z)?;
    let present: Vec<usize> = (0..z.len()).filter(|&i| z[i] > 0.0).collect();
    if let [i] = present[..] {
        return pure(model, &z, i, vf, fixed);
    }
    let nw = Newton {
        model,
        z: &z,
        vf,
        fixed,
        unresolved: std::cell::Cell::new(None),
    };
    let mut crossing = None;
    let limit = alpha_limit(model, &z);
    // Solutions past the limit are of the model's rising alpha, not of the fluid: never reported (D160).
    let mut unphysical: Vec<f64> = Vec::new();
    let mut drop_unphysical = |found: &mut Vec<SaturationPoint>| {
        found.retain(|s| {
            let ok = limit.is_none_or(|l| s.t <= l.t);
            if !ok {
                unphysical.push(s.t);
            }
            ok
        });
    };
    let mut found: Vec<SaturationPoint> = Vec::new();
    let mut unconfirmed: Vec<f64> = Vec::new();
    let point = |c: Converged, route| SaturationPoint {
        t: c.t,
        p: c.p,
        vf,
        x: c.x,
        y: c.y,
        iterations: c.iterations,
        route,
        bulk_tm: None,
    };
    if let Some((k, t, p)) = &o.warm
        && k.len() == z.len()
    {
        let free = match fixed {
            Fixed::Pressure(_) => math::ln(*t),
            Fixed::Temperature(_) => math::ln(*p),
        };
        if let Some(c) = nw.solve(k.clone(), free, o) {
            found.push(point(c, SatRoute::Newton));
        }
    }
    let (k0, f0) = wilson_start(model, &z, vf, fixed);
    if let Some(c) = nw.solve(k0, f0, o) {
        found.push(point(c, SatRoute::Newton));
    }
    // Route 3 (M3-5): every crossing of the traced line of this vapour fraction, each polished by Newton. The
    // scan of D68 runs only when the trace fails or a crossing does not converge.
    let mut route_notes = Vec::new();
    let need_scan = o.force_scan
        || match envelope_crossings(vf, fixed, &nw, o, lines) {
            Ok((pts, all, near)) => {
                crossing = near;
                for q in pts {
                    if !found
                        .iter()
                        .any(|s| (s.t / q.t - 1.0).abs() < 1e-7 && (s.p / q.p - 1.0).abs() < 1e-7)
                    {
                        found.push(q);
                    }
                }
                if !all {
                    route_notes
                        .push("a crossing of the traced line did not converge: the scan of D68 was run too".into());
                }
                !all
            }
            Err(e) => {
                route_notes.push(format!(
                    "the line of this vapour fraction could not be traced ({e}): the scan of D68 was run"
                ));
                true
            }
        };
    drop_unphysical(&mut found);
    let (lo, hi) = o.range.unwrap_or_else(|| scan_range(model, &z, fixed));
    let m = o.scan_points.max(2);
    let grid: Vec<f64> = (0..m)
        .map(|j| math::exp(math::ln(lo) + (math::ln(hi) - math::ln(lo)) * j as f64 / (m - 1) as f64))
        .collect();
    let tp = |v: f64| match fixed {
        Fixed::Pressure(p) => (v, p),
        Fixed::Temperature(t) => (t, v),
    };
    let sides: Vec<Option<(f64, Option<Vec<f64>>)>> = grid
        .iter()
        .filter(|_| need_scan)
        .map(|&v| {
            let (t, p) = tp(v);
            side(model, &z, vf, t, p, &o.flash)
        })
        .collect();
    for j in 0..sides.len().saturating_sub(1) {
        let (Some((ga, ka)), Some((gb, kb))) = (&sides[j], &sides[j + 1]) else {
            continue;
        };
        if (*ga > 0.0) == (*gb > 0.0) {
            continue;
        }
        let (a, b) = (grid[j], grid[j + 1]);
        if found.iter().any(|s| {
            let v = match fixed {
                Fixed::Pressure(_) => s.t,
                Fixed::Temperature(_) => s.p,
            };
            v >= a * (1.0 - 1e-9) && v <= b * (1.0 + 1e-9)
        }) {
            continue;
        }
        // Newton from the two-phase side of the bracket, at the bracket's middle.
        let start = ka.clone().or_else(|| kb.clone());
        let mid = 0.5 * (math::ln(a) + math::ln(b));
        let newton = start.and_then(|k| nw.solve(k, mid, o)).filter(|c| {
            let v = match fixed {
                Fixed::Pressure(_) => c.t,
                Fixed::Temperature(_) => c.p,
            };
            v >= a * (1.0 - 1e-6) && v <= b * (1.0 + 1e-6)
        });
        if let Some(c) = newton {
            found.push(point(c, SatRoute::ScanNewton));
            continue;
        }
        // Bisection with the PT flash.
        let (mut la, mut lb, mut g_a) = (math::ln(a), math::ln(b), *ga);
        let mut k_two = ka.clone().or_else(|| kb.clone());
        let mut iterations = 0;
        for _ in 0..80 {
            iterations += 1;
            let lm = 0.5 * (la + lb);
            let (t, p) = tp(math::exp(lm));
            let Some((gm, km)) = side(model, &z, vf, t, p, &o.flash) else {
                break;
            };
            if km.is_some() {
                k_two = km;
            }
            if (gm > 0.0) == (g_a > 0.0) {
                la = lm;
                g_a = gm;
            } else {
                lb = lm;
            }
        }
        // A bracket with no two-phase state in it is a change of label of one phase (a supercritical fluid
        // called liquid on one side and vapour on the other), not a saturation point.
        let Some(k) = k_two else {
            continue;
        };
        // Confirm with Newton from the bisected state: a point the equations do not hold at (the PT flash's phase
        // count changing spuriously near a critical point) is not reported.
        let lm = 0.5 * (la + lb);
        match nw.solve(k, lm, o) {
            Some(c) => {
                let v = match fixed {
                    Fixed::Pressure(_) => c.t,
                    Fixed::Temperature(_) => c.p,
                };
                if v >= a * (1.0 - 1e-6) && v <= b * (1.0 + 1e-6) {
                    let mut pt = point(c, SatRoute::ScanBisection);
                    pt.iterations += iterations;
                    found.push(pt);
                } else {
                    unconfirmed.push(math::exp(lm));
                }
            }
            None => unconfirmed.push(math::exp(lm)),
        }
    }
    drop_unphysical(&mut found);
    // D168: the traced critical point, where the phases at the given P or T must be so alike that a state may exist but not be
    // found. The residual falls as the cube of ln K, so its tolerance leaves about tol^(1/3) unresolved, or what the
    // solver met; a factor of 2 because the traced line only estimates |ln K|.
    let near = crossing.filter(|c| {
        let ratio = match fixed {
            Fixed::Pressure(p) => p / c.p,
            Fixed::Temperature(t) => t / c.t,
        };
        let size = nw.unresolved.get().unwrap_or(0.0).max(math::cbrt(o.tol));
        c.slope * math::ln(ratio).abs() <= 2.0 * size
    });
    let no_physical = |spec: &'static str, value: f64| {
        let t = unphysical.iter().copied().reduce(f64::min)?;
        limit.map(|limit| FlashError::NoPhysicalSaturation {
            spec,
            value,
            vf,
            t,
            limit,
        })
    };
    if found.is_empty() {
        let (what, value, axis, unit) = match fixed {
            Fixed::Pressure(p) => ("pressure", p, "temperature", "K"),
            Fixed::Temperature(t) => ("temperature", t, "pressure", "Pa"),
        };
        if let Some(e) = no_physical(what, value) {
            return Err(e);
        }
        if let Some(c) = near {
            return Err(FlashError::NearCritical {
                spec: what,
                value,
                vf,
                t: c.t,
                p: c.p,
            });
        }
        let edge = match fixed {
            Fixed::Pressure(_) => "above the cricondenbar of this fluid (or outside the scanned temperatures)",
            Fixed::Temperature(_) => "above the cricondentherm of this fluid (or outside the scanned pressures)",
        };
        return Err(FlashError::SpecNotReachable {
            spec: what,
            value,
            reason: format!(
                "no state with vapour fraction {vf} at this {what}: none found by Newton, on the traced line or \
                 on a scan of the {axis} from {lo:.6e} to {hi:.6e} {unit}; the {what} is {edge}{}",
                if nw.unresolved.get().is_some() {
                    "; a solution whose two phases could not be told apart was reached and not accepted (D168)"
                } else {
                    ""
                }
            ),
        });
    }
    // Same solution found twice (Newton and a bracket): keep one.
    found.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.p.total_cmp(&b.p)));
    found.dedup_by(|a, b| (a.t / b.t - 1.0).abs() < 1e-7 && (a.p / b.p - 1.0).abs() < 1e-7);
    if let Some(c) = near {
        route_notes.push(format!(
            "the critical point ({:.4} K, {:.6e} Pa) is too close to resolve: a state beside it may be missing here (D168)",
            c.t, c.p
        ));
    }
    if let Some(l) = limit {
        for t in &unphysical {
            route_notes.push(format!(
                "a solution of the equations at {t:.6} K is not reported: past {:.6} K the alpha function of component \
                 {} is beyond its zero (D160)",
                l.t, l.component
            ));
        }
    }
    // Every candidate must be the stable equilibrium (the PT flash is the arbiter): an interior vapour fraction
    // must be what the PT flash gives there; at a saturation point the bulk phase must be stable (tm >= -1e-7). A
    // Newton or scan solution on a metastable branch is rejected, with a note.
    let mut notes = route_notes;
    for v in &unconfirmed {
        notes.push(format!(
            "the PT flash changes side near {v:.6e} ({}), but the saturation equations do not converge there: not \
             reported (near a critical point)",
            match fixed {
                Fixed::Pressure(_) => "K",
                Fixed::Temperature(_) => "Pa",
            }
        ));
    }
    // Solutions at which the phase of fraction vf is not a gas (D163).
    let (mut two_liquids, mut no_critical_point) = (0, 0);
    let mut kept = Vec::with_capacity(found.len());
    for mut s in found {
        let ok = if vf <= 0.0 || vf >= 1.0 {
            s.bulk_tm = bulk_tm(model, &z, s.t, s.p, &o.flash.stability);
            s.bulk_tm.is_some_and(|tm| tm >= TM_BOUNDARY)
        } else {
            // Within 1e-6 of a saturation line the PT flash may report the bulk phase alone; its vapour fraction (0
            // or 1) is then within the same 1e-6 of vf, and the state is accepted (D85).
            flash_pt(model, s.t, s.p, &z, &o.flash).is_ok_and(|f| {
                let b = match &f.phases[..] {
                    [one] if one.label == PhaseLabel::Vapour => 1.0,
                    [_] => 0.0,
                    _ => f.beta,
                };
                (b - vf).abs() < 1e-6
            })
        };
        if ok {
            let (side, undecided) = vapour_side(model, &s)?;
            match side {
                VapourSide::Gas => {
                    // Only a solution that is reported leaves its warning, once (D234).
                    notes.extend(undecided.filter(|w| !notes.contains(w)));
                    kept.push(s);
                }
                VapourSide::Swapped => notes.push(format!(
                    "a solution of the equations at {:.6} K, {:.6} Pa has the phase of fraction {vf} as the tighter packed \
                     one, the liquid, and is not reported (D163)",
                    s.t, s.p
                )),
                VapourSide::NoCriticalPoint => {
                    no_critical_point += 1;
                    notes.push(format!(
                        "the state at {:.6} K, {:.6} Pa is not reported: this fluid has no critical point with this equation \
                         of state, and below the average critical temperature of its components its dense phase cannot be \
                         called a vapour (D170)",
                        s.t, s.p
                    ));
                }
                VapourSide::Liquid => {
                    two_liquids += 1;
                    notes.push(format!(
                        "the state at {:.6} K, {:.6} Pa is a split into two liquids, without a vapour, and is not reported \
                         (D163)",
                        s.t, s.p
                    ));
                }
            }
        } else {
            notes.push(format!(
                "a solution of the equations at {:.6} K, {:.6} Pa is not the stable equilibrium (metastable branch) \
                 and is not reported",
                s.t, s.p
            ));
        }
    }
    let mut found = kept;
    if found.is_empty() {
        let (what, value) = match fixed {
            Fixed::Pressure(p) => ("pressure", p),
            Fixed::Temperature(t) => ("temperature", t),
        };
        if let Some(e) = no_physical(what, value) {
            return Err(e);
        }
        let why = if two_liquids > 0 {
            Some("the only solution at this {what} is a split into two liquids, and neither has a vapour fraction")
        } else if no_critical_point > 0 {
            Some("the only solution at this {what} is between dense phases that cannot be called a vapour")
        } else {
            None
        };
        if let Some(why) = why {
            return Err(FlashError::SpecNotReachable {
                spec: what,
                value,
                reason: format!(
                    "no state with vapour fraction {vf}: {} ({})",
                    why.replace("{what}", what),
                    notes.join("; ")
                ),
            });
        }
        return Err(FlashError::SpecNotReachable {
            spec: what,
            value,
            reason: format!(
                "no stable state with vapour fraction {vf}: the solutions found are metastable ({})",
                notes.join("; ")
            ),
        });
    }
    // Primary (D11).
    let key = |s: &SaturationPoint| match fixed {
        Fixed::Pressure(_) => {
            if vf >= 0.5 {
                -s.t
            } else {
                s.t
            }
        }
        Fixed::Temperature(_) => {
            if vf >= 0.5 {
                s.p
            } else {
                -s.p
            }
        }
    };
    let ip = (0..found.len())
        .min_by(|&a, &b| key(&found[a]).total_cmp(&key(&found[b])))
        .unwrap_or(0);
    let primary = found.remove(ip);
    for s in &found {
        notes.push(format!(
            "another state with vapour fraction {vf} exists at {:.6} K, {:.6} Pa",
            s.t, s.p
        ));
    }
    Ok(SaturationResult {
        primary,
        others: found,
        notes,
    })
}

/// Temperature at pressure `p` (Pa) and vapour fraction `vf` (0: bubble point, 1: dew point).
pub fn flash_p_vf(
    model: &dyn ThermoModel,
    p: f64,
    vf: f64,
    z: &[f64],
    o: &SaturationOptions,
) -> Result<SaturationResult, FlashError> {
    if !(p.is_finite() && p > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "pressure",
            value: p,
        });
    }
    solve(model, z, vf, Fixed::Pressure(p), o)
}

/// Pressure at temperature `t` (K) and vapour fraction `vf`.
pub fn flash_t_vf(
    model: &dyn ThermoModel,
    t: f64,
    vf: f64,
    z: &[f64],
    o: &SaturationOptions,
) -> Result<SaturationResult, FlashError> {
    if !(t.is_finite() && t > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    solve(model, z, vf, Fixed::Temperature(t), o)
}

/// A saturation point as a PT-flash result (for `stream_props`; D73): the vapour (`y`, fraction vf) and the liquid
/// (`x`, fraction 1 - vf). At vf = 0 or 1 only the bulk phase is kept, so a bubble-point stream is one liquid and
/// a dew-point stream one vapour.
pub fn saturation_state(model: &dyn ThermoModel, s: &SaturationPoint) -> Result<crate::PtFlash, FlashError> {
    let mut phases = Vec::with_capacity(2);
    if s.vf > 0.0 {
        phases.push(crate::FlashPhase {
            label: PhaseLabel::Vapour,
            fraction: s.vf,
            x: s.y.clone(),
            eval: model.eval(s.t, s.p, &s.y, RootChoice::Vapour)?,
        });
    }
    if s.vf < 1.0 {
        phases.push(crate::FlashPhase {
            label: PhaseLabel::Liquid,
            fraction: 1.0 - s.vf,
            x: s.x.clone(),
            eval: model.eval(s.t, s.p, &s.x, RootChoice::Liquid)?,
        });
    }
    let pure = s.x.iter().filter(|&&v| v > 0.0).count() == 1;
    Ok(crate::PtFlash {
        t: s.t,
        p: s.p,
        beta: s.vf,
        phases,
        diagnostics: crate::FlashDiagnostics {
            route: if pure { crate::Route::Pure } else { crate::Route::Newton },
            ss_iterations: 0,
            dem_extrapolations: 0,
            newton_iterations: s.iterations as usize,
            residual: 0.0,
            dg: 0.0,
            stability: None,
        },
        free_water: None,
        notes: Vec::new(),
    })
}

/// Route 3 (THERMO-DESIGN 8.4, task M3-5): the line of vapour fraction `vf` traced from low pressure to the
/// critical point (its part before the critical point; past it the trace is the line of 1 - vf), and every
/// segment that crosses the given pressure or temperature polished by Newton from the interpolated state. Returns
/// the solutions and whether every crossing converged. For a temperature below the line's start, the start
/// pressure is lowered (1e5, 1e3, 10 Pa).
fn envelope_crossings(
    vf: f64,
    fixed: Fixed,
    nw: &Newton<'_>,
    o: &SaturationOptions,
    lines: &mut Lines<'_>,
) -> Result<(Vec<SaturationPoint>, bool, Option<Crossing>), FlashError> {
    let mut eo = crate::EnvelopeOptions::default();
    if let Fixed::Pressure(p) = fixed {
        eo.p_min = eo.p_min.min(0.5 * p);
    }
    let mut env = lines(vf, &eo)?;
    if let Fixed::Temperature(t) = fixed {
        for p_min in [1e3, 10.0] {
            if env.points.first().is_some_and(|p0| p0.t <= t) {
                break;
            }
            eo.p_min = p_min;
            env = lines(vf, &eo)?;
        }
    }
    let pre: Vec<&crate::EnvelopePoint> = env.points.iter().filter(|p| !p.past_critical).collect();
    let (target, val): (f64, fn(&crate::EnvelopePoint) -> f64) = match fixed {
        Fixed::Pressure(p) => (p, |e| e.p),
        Fixed::Temperature(t) => (t, |e| e.t),
    };
    let mut out = Vec::new();
    let mut all = true;
    for w in pre.windows(2) {
        let (a, b) = (w[0], w[1]);
        if (val(a) - target > 0.0) == (val(b) - target > 0.0) {
            continue;
        }
        // Linear interpolation in the logarithm of the crossing variable.
        let u = (math::ln(target) - math::ln(val(a))) / (math::ln(val(b)) - math::ln(val(a)));
        let k: Vec<f64> = a.ln_k.iter().zip(&b.ln_k).map(|(x, y)| x + u * (y - x)).collect();
        let free = match fixed {
            Fixed::Pressure(_) => math::ln(a.t) + u * (math::ln(b.t) - math::ln(a.t)),
            Fixed::Temperature(_) => math::ln(a.p) + u * (math::ln(b.p) - math::ln(a.p)),
        };
        match nw.solve(k, free, o) {
            Some(c) => out.push(SaturationPoint {
                t: c.t,
                p: c.p,
                vf,
                x: c.x,
                y: c.y,
                iterations: c.iterations,
                route: SatRoute::Envelope,
                bulk_tm: None,
            }),
            None => all = false,
        }
    }
    // The stretch from the last point before the critical point to the critical point itself.
    if let (Some(last), Some(c)) = (pre.last(), env.critical.first()) {
        let cv = match fixed {
            Fixed::Pressure(_) => c.p,
            Fixed::Temperature(_) => c.t,
        };
        if (val(last) - target > 0.0) != (cv - target > 0.0) {
            all = false;
        }
    }
    if !env.complete && env.critical.is_empty() {
        all = false;
    }
    // The traced point of least |ln K| that is still clear of the crossing, where the corrector is well conditioned (D159).
    let crossing = env.critical.first().and_then(|c| {
        let cv = match fixed {
            Fixed::Pressure(_) => c.p,
            Fixed::Temperature(_) => c.t,
        };
        env.points
            .iter()
            .map(|e| (nw.largest(&e.ln_k), math::ln(val(e) / cv).abs()))
            .filter(|&(size, distance)| size >= CLEAR_OF_CRITICAL && distance > 0.0)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(size, distance)| Crossing {
                t: c.t,
                p: c.p,
                slope: size / distance,
            })
    });
    Ok((out, all, crossing))
}
