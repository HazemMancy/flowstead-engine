//! TV and UV flashes, nested version (THERMO-DESIGN 8.7, task M3-10).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! TV: temperature and the overall molar volume are given; the pressure and the phase split are found by Brent in
//! `ln P` on `ln v(T, P, z) - ln V_spec`, where `v` is the overall molar volume of the nested PT flash. It decreases
//! with P, so the bracket is found by steps of x4 in P from the ideal-gas estimate `R T / V_spec` (or the guess),
//! inside 1e-6 Pa to 1e10 Pa. The volume is the equation of state's (translated by the volume shift, if any): the
//! thermodynamic volume that `u = h - P v` uses, not the reported liquid density of a liquid density method
//! (COSTALD), which is a correlation laid over the EOS and has no Helmholtz energy behind it (D85).
//!
//! A pure fluid below its critical temperature with `V_spec` between the saturated liquid and vapour volumes is
//! two-phase at the saturation pressure: the vapour fraction follows from the lever rule (8.6). A mixture whose
//! `v(P)` is too steep to resolve (a very narrow-boiling mixture) is solved, as in 8.5 step 5, for the vapour
//! fraction at the given temperature (Brent on `beta` with `flash_t_vf`).
//!
//! UV: the overall molar internal energy and volume are given; the outer Brent solves `u(T) = U_spec` (u increases
//! with T at constant V), each evaluation a TV flash warm-started at the previous pressure. The bracket is found
//! by steps of x1.15 in T inside 20 K to 3000 K, as for PH (8.5). The direct Newton version [M99] may replace it
//! later under the same tests.
//!
//! Convergence: TV until the bracket in `ln P` is below 1e-13 and accepted at `|v - V_spec| < 1e-10 V_spec`
//! (8.7); UV until the bracket in T is below 1e-9 K and accepted at `|u - U_spec| < 1e-7 max(1, |U_spec|)`, the PH
//! tolerance (D71).

use crate::ph::{T_MAX, T_MIN};
use crate::{FlashDiagnostics, FlashError, FlashOptions, FlashPhase, PtFlash, Route, SaturationOptions};
use crate::{flash_pt, flash_t_vf, pure_saturation};
use fs_numerics::consts::R;
use fs_numerics::{RootError, RootTol, brent, math};
use fs_thermo::{CubicPackage, PhaseLabel, RootChoice, ThermoModel};

/// Pressure limits of the TV search, Pa.
pub const P_MIN: f64 = 1e-6;
pub const P_MAX: f64 = 1e10;
/// Factor of the bracketing steps in P (TV) and in T (UV).
const P_STEP: f64 = 4.0;
const T_STEP: f64 = 1.15;
/// TV: bracket width in ln P, and the accepted volume residual relative to V_spec (8.7).
const LNP_TOL: f64 = 1e-13;
const V_TOL: f64 = 1e-10;
/// UV: bracket width in T, K, and the accepted residual relative to max(1, |U_spec|).
const T_TOL: f64 = 1e-9;
const U_TOL: f64 = 1e-7;

/// How the result was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VolumeRoute {
    /// The solve in pressure (and, for UV, in temperature) with nested PT flashes.
    Pressure,
    /// The vapour fraction at the given temperature: a pure fluid inside its two-phase region (lever rule), or a
    /// mixture whose v(P) jumps.
    VapourFraction,
}

/// Options of the TV and UV flashes.
#[derive(Debug, Clone, PartialEq)]
pub struct VolumeFlashOptions {
    /// Starting pressure, Pa (TV; default the ideal-gas estimate R T / V).
    pub p_guess: Option<f64>,
    /// Starting temperature, K (UV; default 298.15 K).
    pub t_guess: Option<f64>,
    /// Iterations of each one-dimensional solve.
    pub max_iter: u32,
    /// Options of the nested PT flashes (their `k_start` is managed by the solve).
    pub flash: FlashOptions,
}

impl Default for VolumeFlashOptions {
    fn default() -> Self {
        Self {
            p_guess: None,
            t_guess: None,
            max_iter: 200,
            flash: FlashOptions::default(),
        }
    }
}

/// Result of a TV or UV flash: the equilibrium state as a PT-flash result (so `stream_props` applies), its overall
/// molar volume (m3/mol) and, for UV, its overall molar internal energy (J/mol on the package's basis).
#[derive(Debug, Clone, PartialEq)]
pub struct VolumeFlash {
    pub flash: PtFlash,
    pub v: f64,
    pub u: Option<f64>,
    pub route: VolumeRoute,
    /// PT flashes evaluated.
    pub evaluations: u32,
}

/// Overall molar volume of a PT-flash result, m3/mol: the EOS volume of each phase, translated by the package's
/// volume shift, weighted by the phase fractions.
pub fn flash_volume_of(pkg: &CubicPackage, r: &PtFlash) -> f64 {
    r.phases
        .iter()
        .map(|ph| ph.fraction * (ph.eval.v - pkg.volume_shift.c(r.t, &ph.x)))
        .sum()
}

/// Overall molar internal energy of a PT-flash result, J/mol on the package's basis.
pub fn flash_internal_energy_of(pkg: &CubicPackage, r: &PtFlash) -> Result<f64, FlashError> {
    if let [ph] = &r.phases[..] {
        return Ok(pkg.phase_props(r.t, r.p, &ph.x, ph.eval.root)?.u);
    }
    let mut u = 0.0;
    for ph in &r.phases {
        u += ph.fraction * pkg.phase_props_as(r.t, r.p, &ph.x, ph.eval.root, ph.label)?.u;
    }
    Ok(u)
}

/// K-values of a two-phase result (vapour over liquid), for a warm start.
fn k_values(r: &PtFlash) -> Option<Vec<f64>> {
    let v = r.phases.iter().find(|ph| ph.label == PhaseLabel::Vapour)?;
    let l = r.phases.iter().find(|ph| ph.label == PhaseLabel::Liquid)?;
    (r.phases.len() == 2).then(|| v.x.iter().zip(&l.x).map(|(y, x)| y / x).collect())
}

fn check_inputs(name: &'static str, value: f64) -> Result<(), FlashError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(FlashError::InvalidInput { what: name, value })
    }
}

fn pure_index(z: &[f64]) -> Option<usize> {
    let mut present = z.iter().enumerate().filter(|(_, v)| **v > 0.0);
    match (present.next(), present.next()) {
        (Some((i, _)), None) => Some(i),
        _ => None,
    }
}

struct Tv<'a> {
    pkg: &'a CubicPackage,
    t: f64,
    z: &'a [f64],
    flash_options: &'a FlashOptions,
    warm: Option<Vec<f64>>,
    evaluations: u32,
}

impl Tv<'_> {
    fn flash(&mut self, p: f64) -> Result<PtFlash, FlashError> {
        let mut fo = self.flash_options.clone();
        fo.k_start = self.warm.clone();
        let r = flash_pt(&self.pkg.eos, self.t, p, self.z, &fo)?;
        self.evaluations += 1;
        if let Some(k) = k_values(&r) {
            self.warm = Some(k);
        }
        Ok(r)
    }

    /// `ln v(P) - ln V_spec` at `P = exp(lnp)`.
    fn residual(&mut self, lnp: f64, ln_v: f64) -> Result<f64, FlashError> {
        let r = self.flash(math::exp(lnp))?;
        Ok(math::ln(flash_volume_of(self.pkg, &r)) - ln_v)
    }
}

/// TV flash (THERMO-DESIGN 8.7): `t` K, `v` the overall molar volume in m3/mol, `z` the feed. Needs no enthalpy,
/// so a compound of the incomplete tier (D81) is allowed.
pub fn flash_tv(
    pkg: &CubicPackage,
    t: f64,
    v: f64,
    z: &[f64],
    o: &VolumeFlashOptions,
) -> Result<VolumeFlash, FlashError> {
    check_inputs("temperature", t)?;
    check_inputs("molar volume", v)?;
    let mut tv = Tv {
        pkg,
        t,
        z,
        flash_options: &o.flash,
        warm: None,
        evaluations: 0,
    };
    // A pure fluid below Tc with V inside the saturation volumes: two phases at Psat by the lever rule (8.6).
    if let Some(i) = pure_index(z)
        && let Some(sat) = pure_saturation(&pkg.eos, t, i)?
    {
        let shift = pkg.volume_shift.c(t, z);
        let (vl, vv) = (sat.liquid.v - shift, sat.vapour.v - shift);
        if (vl..=vv).contains(&v) {
            let beta = (v - vl) / (vv - vl);
            let flash = two_phase(pkg, t, sat.p, beta, z, z, Route::Pure, 0)?;
            return Ok(VolumeFlash {
                v: flash_volume_of(pkg, &flash),
                flash,
                u: None,
                route: VolumeRoute::VapourFraction,
                evaluations: 0,
            });
        }
    }
    let ln_v = math::ln(v);
    let p0 = o.p_guess.unwrap_or(R * t / v).clamp(P_MIN, P_MAX);
    let (lo, hi) = bracket_p(&mut tv, math::ln(p0), ln_v)?;
    let tol = RootTol {
        x_abs: LNP_TOL,
        x_rel: 0.0,
        f_abs: 0.0,
    };
    #[allow(clippy::float_cmp, reason = "an exact hit at the guess gives an empty bracket")]
    let exact = lo == hi;
    let lnp = match if exact {
        Ok(fs_numerics::Root {
            x: lo,
            f: 0.0,
            iterations: 0,
        })
    } else {
        brent(|x| tv.residual(x, ln_v), lo, hi, tol, o.max_iter)
    } {
        Ok(r) => r.x,
        Err(RootError::MaxIterations { best }) => best.x,
        // A root at a bracket end, where the warm-started flash's last digits flip the residual's sign between
        // calls: the end with the smaller residual (the tolerance check below decides).
        Err(RootError::NotBracketed { a, fa, b, fb }) => {
            if fa.abs() <= fb.abs() {
                a
            } else {
                b
            }
        }
        Err(RootError::Function { error: Some(e), .. }) => return Err(e),
        Err(_) => {
            return Err(FlashError::NotConverged {
                what: "TV flash: pressure solve",
                iterations: o.max_iter,
            });
        }
    };
    let flash = tv.flash(math::exp(lnp))?;
    let got = flash_volume_of(pkg, &flash);
    if (got - v).abs() < V_TOL * v {
        return Ok(VolumeFlash {
            flash,
            v: got,
            u: None,
            route: VolumeRoute::Pressure,
            evaluations: tv.evaluations,
        });
    }
    // v(P) too steep to resolve in ln P (a narrow-boiling two-phase state), or a jump: the vapour fraction at T (8.5
    // step 5, with T in place of P), bracketed by the PT flashes either side of the converged pressure.
    let p = math::exp(lnp);
    for f in [1e-9, 1e-7, 1e-5, 1e-3] {
        let below = tv.flash(p * (1.0 - f))?;
        let above = tv.flash(p * (1.0 + f))?;
        if flash_volume_of(pkg, &below) >= v && flash_volume_of(pkg, &above) <= v {
            let (b_hi, b_lo) = (vapour_fraction(&below), vapour_fraction(&above));
            return across_jump(pkg, t, v, z, (b_lo, b_hi), tv.evaluations);
        }
    }
    Err(FlashError::NotConverged {
        what: "TV flash: volume residual above tolerance and no bracket in the vapour fraction",
        iterations: o.max_iter,
    })
}

fn vapour_fraction(r: &PtFlash) -> f64 {
    match &r.phases[..] {
        [one] if one.label == PhaseLabel::Vapour => 1.0,
        [_] => 0.0,
        _ => r.beta,
    }
}

/// Steps of x4 in P from `lnp0` until `ln v - ln V_spec` changes sign; the bracket in ln P.
fn bracket_p(tv: &mut Tv<'_>, lnp0: f64, ln_v: f64) -> Result<(f64, f64), FlashError> {
    let (ln_min, ln_max, step) = (math::ln(P_MIN), math::ln(P_MAX), math::ln(P_STEP));
    let r0 = tv.residual(lnp0, ln_v)?;
    if r0 == 0.0 {
        return Ok((lnp0, lnp0));
    }
    // v too large: raise P.
    let up = r0 > 0.0;
    let mut a = lnp0;
    loop {
        if (up && a >= ln_max) || (!up && a <= ln_min) {
            return Err(FlashError::SpecNotReachable {
                spec: "molar volume",
                value: math::exp(ln_v),
                reason: format!(
                    "the specified volume is {} that of the fluid at {} Pa and {} K",
                    if up { "below" } else { "above" },
                    if up { P_MAX } else { P_MIN },
                    tv.t
                ),
            });
        }
        let b = if up {
            (a + step).min(ln_max)
        } else {
            (a - step).max(ln_min)
        };
        let rb = tv.residual(b, ln_v)?;
        if rb == 0.0 || (rb > 0.0) != up {
            return Ok(if up { (a, b) } else { (b, a) });
        }
        a = b;
    }
}

/// The state at vapour fraction `beta` on the saturation line at `t`, as a PT-flash result.
fn at_vapour_fraction(pkg: &CubicPackage, t: f64, beta: f64, z: &[f64]) -> Result<PtFlash, FlashError> {
    let s = flash_t_vf(&pkg.eos, t, beta, z, &SaturationOptions::default())?.primary;
    let route = if pure_index(z).is_some() {
        Route::Pure
    } else {
        Route::Newton
    };
    two_phase(pkg, s.t, s.p, beta, &s.y, &s.x, route, s.iterations as usize)
}

#[allow(
    clippy::too_many_arguments,
    reason = "a two-phase state is its T, P, split and both compositions"
)]
fn two_phase(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    beta: f64,
    y: &[f64],
    x: &[f64],
    route: Route,
    iterations: usize,
) -> Result<PtFlash, FlashError> {
    let model: &dyn ThermoModel = &pkg.eos;
    Ok(PtFlash {
        t,
        p,
        beta,
        phases: vec![
            FlashPhase {
                label: PhaseLabel::Vapour,
                fraction: beta,
                x: y.to_vec(),
                eval: model.eval(t, p, y, RootChoice::Vapour)?,
            },
            FlashPhase {
                label: PhaseLabel::Liquid,
                fraction: 1.0 - beta,
                x: x.to_vec(),
                eval: model.eval(t, p, x, RootChoice::Liquid)?,
            },
        ],
        diagnostics: FlashDiagnostics {
            route,
            ss_iterations: 0,
            dem_extrapolations: 0,
            newton_iterations: iterations,
            residual: 0.0,
            dg: 0.0,
            stability: None,
        },
        free_water: None,
        notes: vec![
            "TV flash: two phases at the saturation pressure of the given temperature; vapour fraction from the \
             specified volume (THERMO-DESIGN 8.6, 8.7)"
                .into(),
        ],
    })
}

fn across_jump(
    pkg: &CubicPackage,
    t: f64,
    v: f64,
    z: &[f64],
    (b_lo, b_hi): (f64, f64),
    evaluations: u32,
) -> Result<VolumeFlash, FlashError> {
    let tol = RootTol {
        x_abs: 1e-13,
        x_rel: 0.0,
        f_abs: 0.0,
    };
    let g = |b: f64| at_vapour_fraction(pkg, t, b, z).map(|f| flash_volume_of(pkg, &f) - v);
    let beta = match brent(g, b_lo, b_hi, tol, 200) {
        Ok(r) => r.x,
        Err(RootError::Function { error: Some(e), .. }) => return Err(e),
        Err(_) => {
            return Err(FlashError::NotConverged {
                what: "TV flash: vapour fraction across a jump of v(P)",
                iterations: 200,
            });
        }
    };
    let flash = at_vapour_fraction(pkg, t, beta, z)?;
    let got = flash_volume_of(pkg, &flash);
    if (got - v).abs() >= V_TOL * v {
        return Err(FlashError::NotConverged {
            what: "TV flash: volume residual above tolerance after the vapour-fraction solve",
            iterations: 200,
        });
    }
    Ok(VolumeFlash {
        flash,
        v: got,
        u: None,
        route: VolumeRoute::VapourFraction,
        evaluations,
    })
}

/// UV flash (THERMO-DESIGN 8.7): `u` the overall molar internal energy in J/mol on the package's basis, `v` the
/// overall molar volume in m3/mol, `z` the feed. A compound of the incomplete tier is refused (D81).
pub fn flash_uv(
    pkg: &CubicPackage,
    u: f64,
    v: f64,
    z: &[f64],
    o: &VolumeFlashOptions,
) -> Result<VolumeFlash, FlashError> {
    if !u.is_finite() {
        return Err(FlashError::InvalidInput {
            what: "internal energy",
            value: u,
        });
    }
    check_inputs("molar volume", v)?;
    for (c, &zi) in pkg.set.iter().zip(z) {
        if zi > 0.0
            && let Some(property) = c.missing_energy_property()
        {
            return Err(FlashError::IncompleteCompound {
                compound: c.name.to_string(),
                property,
            });
        }
    }
    let mut evaluations = 0;
    let mut p_last: Option<f64> = o.p_guess;
    let mut state = |t: f64, evaluations: &mut u32| -> Result<(f64, VolumeFlash), FlashError> {
        let inner = VolumeFlashOptions {
            p_guess: p_last,
            ..o.clone()
        };
        let f = flash_tv(pkg, t, v, z, &inner)?;
        *evaluations += f.evaluations;
        p_last = Some(f.flash.p);
        let ui = flash_internal_energy_of(pkg, &f.flash)?;
        Ok((ui - u, f))
    };
    let t0 = o.t_guess.unwrap_or(298.15).clamp(T_MIN, T_MAX);
    let (r0, _) = state(t0, &mut evaluations)?;
    let up = r0 < 0.0;
    let (mut a, mut ra) = (t0, r0);
    // A bracketing step that lands where the TV flash fails (inside a three-phase region, where the two-phase
    // flash is not single-valued: milestone 4) is retried with the step's square root, down to a factor 1 + 1e-4,
    // before the failure is returned (D85).
    let mut step = T_STEP;
    let exact = r0 == 0.0;
    let (lo, hi) = if exact {
        (t0, t0)
    } else {
        loop {
            if (up && a >= T_MAX) || (!up && a <= T_MIN) {
                return Err(FlashError::SpecNotReachable {
                    spec: "internal energy",
                    value: u,
                    reason: format!(
                        "the specified internal energy is {} that of the fluid at {} K and this volume",
                        if up { "above" } else { "below" },
                        if up { T_MAX } else { T_MIN }
                    ),
                });
            }
            let b = if up {
                (a * step).min(T_MAX)
            } else {
                (a / step).max(T_MIN)
            };
            let rb = match state(b, &mut evaluations) {
                Ok((rb, _)) => rb,
                Err(_) if step - 1.0 > 1e-4 => {
                    step = step.sqrt();
                    continue;
                }
                Err(e) => return Err(e),
            };
            if rb == 0.0 || (rb > 0.0) != (ra > 0.0) {
                break if up { (a, b) } else { (b, a) };
            }
            (a, ra) = (b, rb);
        }
    };
    let tol = RootTol {
        x_abs: T_TOL,
        x_rel: 0.0,
        f_abs: 0.0,
    };
    let mut ev2 = 0;
    let t = if exact {
        lo
    } else {
        match brent(|t| state(t, &mut ev2).map(|(r, _)| r), lo, hi, tol, o.max_iter) {
            Ok(r) => r.x,
            Err(RootError::MaxIterations { best }) => best.x,
            // As in TV: a root at a bracket end whose residual's sign flips between calls.
            Err(RootError::NotBracketed { a, fa, b, fb }) => {
                if fa.abs() <= fb.abs() {
                    a
                } else {
                    b
                }
            }
            Err(RootError::Function { error: Some(e), .. }) => return Err(e),
            Err(_) => {
                return Err(FlashError::NotConverged {
                    what: "UV flash: temperature solve",
                    iterations: o.max_iter,
                });
            }
        }
    };
    evaluations += ev2;
    let (r, mut f) = state(t, &mut evaluations)?;
    if r.abs() >= U_TOL * u.abs().max(1.0) {
        return Err(FlashError::NotConverged {
            what: "UV flash: internal-energy residual above tolerance (a jump of u(T) at constant V, such as the \
                   water alpha switch at 0.85 Tc, THERMO-DESIGN 1.2, has no exact solution here)",
            iterations: o.max_iter,
        });
    }
    f.u = Some(u + r);
    f.evaluations = evaluations;
    Ok(f)
}
