//! PH and PS flashes, Stage A (THERMO-DESIGN 8.5, task M3-6).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Pressure and the overall molar enthalpy (or entropy) are given; the temperature and the phase split are found
//! by a one-dimensional solve in T with a nested PT flash: `r(T) = h(T, P, z) - H_spec`, which increases with T.
//! The bracket is found by geometric steps (x 1.15) inside 20 K to 3000 K, then `safeguarded_newton` with
//! `dh/dT = Cp` for one phase and the secant of the last two evaluations for two. Each nested flash is warm-started
//! from the last two-phase K-values. Where `h(T)` jumps (a pure fluid or a very narrow-boiling mixture at its
//! saturation temperature) the bracket closes on the jump with `r` still large; the vapour fraction is then
//! solved for at the given pressure with the flash of THERMO-DESIGN 8.4 / 8.6 (a lever rule for a pure fluid,
//! Brent on the vapour fraction for a mixture), and the temperature is the one that flash returns.
//!
//! The water alpha switch at 0.85 Tc (THERMO-DESIGN 1.2) makes the property jump with no change of phase. Upward
//! (as 1.2 expected), a value inside it has no exact solution: the side closer in the property is returned, with
//! a note. With the shipped alphas the jump is downward (D71): a value inside it is reached on both sides, the
//! solve returns one of the two states, and a note says so.
//!
//! Convergence (a departure from the letter of 8.5, D71): the solve runs until the bracket is narrower than 1e-9 K
//! (Newton converges quadratically, so this costs one or two extra flashes), and the result is accepted when
//! `|r| < 1e-7 max(1, |H_spec|)`. The design's alternative `|r| < 1e-9 max(1, |H_spec|)` alone is too loose on
//! the formation basis, where |H| is of order 1e5 J/mol: it would allow 2.5e-6 K, above V027's 1e-6 K.

use crate::{FlashDiagnostics, FlashError, FlashOptions, FlashPhase, PtFlash, Route, SaturationOptions};
use crate::{flash_p_vf, flash_pt};
use fs_numerics::{RootError, RootTol, brent, safeguarded_newton};
use fs_thermo::{CubicPackage, EosFamily, PhaseLabel, PhaseProps, RootChoice, ThermoModel};

/// Lower and upper temperature limits of the search, K (THERMO-DESIGN 8.5 step 2).
pub const T_MIN: f64 = 20.0;
pub const T_MAX: f64 = 3000.0;
/// Factor of the bracketing steps.
const STEP: f64 = 1.15;
/// The solve narrows the temperature to this, K.
const T_TOL: f64 = 1e-9;
/// Accepted residual, relative to max(1, |spec|).
const R_TOL: f64 = 1e-7;
/// Half-width, K, of the check either side of a jump.
const JUMP_PROBE: f64 = 1e-6;

/// What is specified with the pressure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EnergySpec {
    /// Overall molar enthalpy, J/mol, on the package's basis.
    Enthalpy(f64),
    /// Overall molar entropy, J/(mol K), on the package's basis.
    Entropy(f64),
}

impl EnergySpec {
    fn value(self) -> f64 {
        match self {
            Self::Enthalpy(h) | Self::Entropy(h) => h,
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Enthalpy(_) => "enthalpy",
            Self::Entropy(_) => "entropy",
        }
    }

    /// The specified property of one phase and its temperature derivative at constant P and composition.
    fn of(self, pp: &PhaseProps, t: f64) -> (f64, f64) {
        match self {
            Self::Enthalpy(_) => (pp.h, pp.cp),
            Self::Entropy(_) => (pp.s, pp.cp / t),
        }
    }
}

/// How the result was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnergyRoute {
    /// The solve in temperature (Stage A, steps 1 to 4).
    Temperature,
    /// The vapour fraction at the given pressure, across a jump of h(T) (Stage A, step 5).
    VapourFraction,
}

/// Options of the PH and PS flashes.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyFlashOptions {
    /// Starting temperature, K (default 298.15 K, THERMO-DESIGN 8.5 step 1).
    pub t_guess: Option<f64>,
    /// Iterations of the temperature solve.
    pub max_iter: u32,
    /// Options of the nested PT flashes (their `k_start` is managed by the solve).
    pub flash: FlashOptions,
}

impl Default for EnergyFlashOptions {
    fn default() -> Self {
        Self {
            t_guess: None,
            max_iter: 200,
            flash: FlashOptions::default(),
        }
    }
}

/// Result of a PH or PS flash: the equilibrium state as a PT-flash result (so `stream_props` applies), the value
/// of the specified property at it, and how it was found.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyFlash {
    pub flash: PtFlash,
    /// Overall molar enthalpy or entropy of `flash`.
    pub value: f64,
    pub route: EnergyRoute,
    /// PT flashes evaluated in the temperature solve.
    pub evaluations: u32,
}

/// PH flash (THERMO-DESIGN 8.5): `p` Pa, `h` J/mol, `z` the feed.
pub fn flash_ph(
    pkg: &CubicPackage,
    p: f64,
    h: f64,
    z: &[f64],
    o: &EnergyFlashOptions,
) -> Result<EnergyFlash, FlashError> {
    flash_energy(pkg, p, EnergySpec::Enthalpy(h), z, o)
}

/// PS flash (THERMO-DESIGN 8.5): `p` Pa, `s` J/(mol K), `z` the feed.
pub fn flash_ps(
    pkg: &CubicPackage,
    p: f64,
    s: f64,
    z: &[f64],
    o: &EnergyFlashOptions,
) -> Result<EnergyFlash, FlashError> {
    flash_energy(pkg, p, EnergySpec::Entropy(s), z, o)
}

/// Overall molar enthalpy or entropy of a PT-flash result, with its temperature derivative for one phase.
pub fn flash_energy_of(pkg: &CubicPackage, r: &PtFlash, spec: EnergySpec) -> Result<(f64, Option<f64>), FlashError> {
    if let [ph] = &r.phases[..] {
        let pp = pkg.phase_props(r.t, r.p, &ph.x, ph.eval.root)?;
        let (v, d) = spec.of(&pp, r.t);
        return Ok((v, Some(d)));
    }
    let mut v = 0.0;
    for ph in &r.phases {
        let pp = pkg.phase_props_as(r.t, r.p, &ph.x, ph.eval.root, ph.label)?;
        v += ph.fraction * spec.of(&pp, r.t).0;
    }
    Ok((v, None))
}

/// Number of phases and their labels: the "phase state" compared across a jump.
fn phase_state(r: &PtFlash) -> Vec<PhaseLabel> {
    r.phases.iter().map(|ph| ph.label).collect()
}

/// K-values of a two-phase result (vapour over liquid), for a warm start.
fn k_values(r: &PtFlash) -> Option<Vec<f64>> {
    let v = r.phases.iter().find(|ph| ph.label == PhaseLabel::Vapour)?;
    let l = r.phases.iter().find(|ph| ph.label == PhaseLabel::Liquid)?;
    (r.phases.len() == 2).then(|| v.x.iter().zip(&l.x).map(|(y, x)| y / x).collect())
}

struct Solver<'a> {
    pkg: &'a CubicPackage,
    p: f64,
    z: &'a [f64],
    spec: EnergySpec,
    o: &'a EnergyFlashOptions,
    warm: Option<Vec<f64>>,
    last: Option<(f64, f64)>,
    evaluations: u32,
}

impl Solver<'_> {
    fn flash(&mut self, t: f64) -> Result<PtFlash, FlashError> {
        let mut fo = self.o.flash.clone();
        fo.k_start = self.warm.clone();
        let r = flash_pt(&self.pkg.eos, t, self.p, self.z, &fo)?;
        self.evaluations += 1;
        if let Some(k) = k_values(&r) {
            self.warm = Some(k);
        }
        Ok(r)
    }

    /// `(r(T), dr/dT)`; for two phases the secant to the previous evaluation (or 0, which makes the safeguarded
    /// Newton bisect, when there is none).
    fn residual(&mut self, t: f64) -> Result<(f64, f64, PtFlash), FlashError> {
        let r = self.flash(t)?;
        let (v, d) = flash_energy_of(self.pkg, &r, self.spec)?;
        let res = v - self.spec.value();
        let d = d.unwrap_or_else(|| match self.last {
            Some((t0, r0)) if (t - t0).abs() > 0.0 => (res - r0) / (t - t0),
            _ => 0.0,
        });
        self.last = Some((t, res));
        Ok((res, d, r))
    }
}

fn flash_energy(
    pkg: &CubicPackage,
    p: f64,
    spec: EnergySpec,
    z: &[f64],
    o: &EnergyFlashOptions,
) -> Result<EnergyFlash, FlashError> {
    let target = spec.value();
    if !(p.is_finite() && p > 0.0) {
        return Err(FlashError::InvalidInput {
            what: "pressure",
            value: p,
        });
    }
    if !target.is_finite() {
        return Err(FlashError::InvalidInput {
            what: spec.name(),
            value: target,
        });
    }
    let t0 = o.t_guess.unwrap_or(298.15).clamp(T_MIN, T_MAX);
    let mut sv = Solver {
        pkg,
        p,
        z,
        spec,
        o,
        warm: None,
        last: None,
        evaluations: 0,
    };
    let scale = target.abs().max(1.0);

    // Step 2: bracket.
    let (r0, _, f0) = sv.residual(t0)?;
    if r0 == 0.0 {
        return Ok(done(f0, target, EnergyRoute::Temperature, sv.evaluations));
    }
    let up = r0 < 0.0;
    let (mut ta, mut ra) = (t0, r0);
    let (lo, hi) = loop {
        if (up && ta >= T_MAX) || (!up && ta <= T_MIN) {
            return Err(FlashError::SpecNotReachable {
                spec: spec.name(),
                value: target,
                reason: format!(
                    "the specified {} is {} that of the fluid at {} K",
                    spec.name(),
                    if up { "above" } else { "below" },
                    if up { T_MAX } else { T_MIN }
                ),
            });
        }
        let tb = if up {
            (ta * STEP).min(T_MAX)
        } else {
            (ta / STEP).max(T_MIN)
        };
        let (rb, _, _) = sv.residual(tb)?;
        if rb == 0.0 || (rb > 0.0) != (ra > 0.0) {
            break if up { (ta, tb) } else { (tb, ta) };
        }
        (ta, ra) = (tb, rb);
    };

    // Steps 3, 4: safeguarded Newton on the bracket.
    let x0 = 0.5 * (lo + hi);
    let tol = RootTol {
        x_abs: T_TOL,
        x_rel: 0.0,
        f_abs: 0.0,
    };
    let root = safeguarded_newton(|t| sv.residual(t).map(|(r, d, _)| (r, d)), x0, lo, hi, tol, o.max_iter);
    let mut closed = true;
    let t = match root {
        Ok(r) => r.x,
        Err(RootError::MaxIterations { best }) => {
            closed = false;
            best.x
        }
        Err(RootError::Function { error: Some(e), .. }) => return Err(e),
        Err(_) => {
            return Err(FlashError::NotConverged {
                what: "PH/PS flash: temperature solve",
                iterations: o.max_iter,
            });
        }
    };
    let (r, _, mut f) = sv.residual(t)?;
    if r.abs() < R_TOL * scale {
        if let Some(n) = water_jump_note(&mut sv, spec)? {
            f.notes.push(n);
        }
        return Ok(done(f, target + r, EnergyRoute::Temperature, sv.evaluations));
    }

    // Step 5: a jump of h(T) inside the bracket.
    let below = sv.flash((t - JUMP_PROBE).max(T_MIN))?;
    let above = sv.flash((t + JUMP_PROBE).min(T_MAX))?;
    if phase_state(&below) == phase_state(&above) {
        if !closed {
            return Err(FlashError::NotConverged {
                what: "PH/PS flash: temperature solve (residual above tolerance, no jump of the phase state)",
                iterations: o.max_iter,
            });
        }
        // The property itself jumps with no change of phase: the water alpha switch at 0.85 Tc (THERMO-DESIGN
        // 1.2). No exact solution: the side closer in the specified property, with a note.
        let (vb, _) = flash_energy_of(pkg, &below, spec)?;
        let (va, _) = flash_energy_of(pkg, &above, spec)?;
        let (mut f, v) = if (vb - target).abs() <= (va - target).abs() {
            (below, vb)
        } else {
            (above, va)
        };
        f.notes.push(format!(
            "PH/PS flash: the {} jumps at {:.4} K without a change of phase (the water alpha switch at 0.85 Tc, \
             THERMO-DESIGN 1.2); no state has the specified value; the closer side is returned ({:+.6e} from the \
             specification)",
            spec.name(),
            t,
            v - target
        ));
        return Ok(done(f, v, EnergyRoute::Temperature, sv.evaluations));
    }
    let evaluations = sv.evaluations;
    across_jump(pkg, p, spec, z, evaluations)
}

/// Temperatures of the water alpha switch (THERMO-DESIGN 1.2) for the water components present.
fn water_switches(pkg: &CubicPackage, z: &[f64]) -> Vec<f64> {
    let eos = &pkg.eos;
    let fs_thermo::WaterAlpha::PengRobinson1980 { tr_switch, .. } = eos.config().water_alpha else {
        return Vec::new();
    };
    if !matches!(eos.config().family, EosFamily::PengRobinson | EosFamily::PengRobinson78) {
        return Vec::new();
    }
    (0..eos.len())
        .filter(|&i| z.get(i).is_some_and(|&v| v > 0.0) && eos.constants(i).water)
        .map(|i| tr_switch * eos.constants(i).tc)
        .collect()
}

/// A note when the specified value lies inside a downward jump of the property at the water alpha switch: the
/// property then takes it on both sides of the switch, and the result is one of two states (D71; THERMO-DESIGN
/// 1.2 expected an upward jump, with no solution).
fn water_jump_note(sv: &mut Solver<'_>, spec: EnergySpec) -> Result<Option<String>, FlashError> {
    let target = spec.value();
    for tsw in water_switches(sv.pkg, sv.z) {
        let below = sv.flash(tsw * (1.0 - 1e-12))?;
        let above = sv.flash(tsw * (1.0 + 1e-12))?;
        let (vb, _) = flash_energy_of(sv.pkg, &below, spec)?;
        let (va, _) = flash_energy_of(sv.pkg, &above, spec)?;
        if va < target && target < vb {
            return Ok(Some(format!(
                "PH/PS flash: the {} drops by {:.6e} at the water alpha switch ({tsw:.4} K, THERMO-DESIGN 1.2), so \
                 the specified value is reached on both sides of it; this is one of two states (D71)",
                spec.name(),
                vb - va
            )));
        }
    }
    Ok(None)
}

fn done(flash: PtFlash, value: f64, route: EnergyRoute, evaluations: u32) -> EnergyFlash {
    EnergyFlash {
        flash,
        value,
        route,
        evaluations,
    }
}

/// The two-phase state at vapour fraction `beta` on the saturation line at `p`, as a PT-flash result, and the
/// value of the specified property there.
fn at_vapour_fraction(
    pkg: &CubicPackage,
    p: f64,
    beta: f64,
    z: &[f64],
    spec: EnergySpec,
) -> Result<(PtFlash, f64), FlashError> {
    let s = flash_p_vf(&pkg.eos, p, beta, z, &SaturationOptions::default())?.primary;
    let model: &dyn ThermoModel = &pkg.eos;
    let pure = z.iter().filter(|&&v| v > 0.0).count() == 1;
    let phases = vec![
        FlashPhase {
            label: PhaseLabel::Vapour,
            fraction: beta,
            x: s.y.clone(),
            eval: model.eval(s.t, s.p, &s.y, RootChoice::Vapour)?,
        },
        FlashPhase {
            label: PhaseLabel::Liquid,
            fraction: 1.0 - beta,
            x: s.x.clone(),
            eval: model.eval(s.t, s.p, &s.x, RootChoice::Liquid)?,
        },
    ];
    let flash = PtFlash {
        t: s.t,
        p: s.p,
        beta,
        phases,
        diagnostics: FlashDiagnostics {
            route: if pure { Route::Pure } else { Route::Newton },
            ss_iterations: 0,
            dem_extrapolations: 0,
            newton_iterations: s.iterations as usize,
            residual: 0.0,
            dg: 0.0,
            stability: None,
        },
        notes: vec![format!(
            "PH/PS flash: the {} jumps at the saturation temperature; vapour fraction solved at the given pressure \
             (THERMO-DESIGN 8.5 step 5)",
            spec.name()
        )],
    };
    let (v, _) = flash_energy_of(pkg, &flash, spec)?;
    Ok((flash, v))
}

fn across_jump(
    pkg: &CubicPackage,
    p: f64,
    spec: EnergySpec,
    z: &[f64],
    evaluations: u32,
) -> Result<EnergyFlash, FlashError> {
    let target = spec.value();
    let pure = z.iter().filter(|&&v| v > 0.0).count() == 1;
    let beta = if pure {
        // Lever rule: x = y = the pure component, so the property is linear in beta.
        let (_, v0) = at_vapour_fraction(pkg, p, 0.0, z, spec)?;
        let (_, v1) = at_vapour_fraction(pkg, p, 1.0, z, spec)?;
        (target - v0) / (v1 - v0)
    } else {
        let tol = RootTol {
            x_abs: 1e-13,
            x_rel: 0.0,
            f_abs: 0.0,
        };
        let g = |b: f64| at_vapour_fraction(pkg, p, b, z, spec).map(|(_, v)| v - target);
        match brent(g, 0.0, 1.0, tol, 200) {
            Ok(r) => r.x,
            Err(RootError::Function { error: Some(e), .. }) => return Err(e),
            Err(_) => {
                return Err(FlashError::NotConverged {
                    what: "PH/PS flash: vapour fraction across the jump",
                    iterations: 200,
                });
            }
        }
    };
    if !(-1e-9..=1.0 + 1e-9).contains(&beta) {
        return Err(FlashError::NotConverged {
            what: "PH/PS flash: vapour fraction across the jump outside 0 to 1",
            iterations: 0,
        });
    }
    let beta = beta.clamp(0.0, 1.0);
    let (flash, value) = at_vapour_fraction(pkg, p, beta, z, spec)?;
    Ok(EnergyFlash {
        flash,
        value,
        route: EnergyRoute::VapourFraction,
        evaluations,
    })
}
