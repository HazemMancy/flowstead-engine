//! PH and PS flashes, Stage A (THERMO-DESIGN 8.5, task M3-6).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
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
//! a note. With the shipped alphas the jump is downward (D71): a value inside it is reached on both sides. Both
//! are solved for; the primary is the state below the switch (D11's lower-temperature rule, owner's ruling), the
//! other is `EnergyFlash::alternative`, and a note names the switch, both temperatures and the gap.
//!
//! Convergence (a departure from the letter of 8.5, D71): the solve runs until the bracket is narrower than 1e-9 K
//! (Newton converges quadratically, so this costs one or two extra flashes), and the result is accepted when
//! `|r| < 1e-7 max(1, |H_spec|)`. The design's alternative `|r| < 1e-9 max(1, |H_spec|)` alone is too loose on
//! the formation basis, where |H| is of order 1e5 J/mol: it would allow 2.5e-6 K, above V027's 1e-6 K.

use crate::free_water::{checked_feed, flash_free_water_any_t};
use crate::free_water_flash::{LeverSpec, lever_state};
use crate::{FlashDiagnostics, FlashError, FlashOptions, FlashPhase, NO_WATER_NOTE, PtFlash, Route, SaturationOptions};
use crate::{WaterHandling, flash_p_vf, flash_pt};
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
    /// The other state with the specified value, when there are two (inside the downward jump at the water alpha
    /// switch, D71): never a second primary answer, kept so it is not dropped silently.
    pub alternative: Option<AlternativeState>,
}

/// The second state of a PH or PS flash with two solutions (owner's ruling on D71).
#[derive(Debug, Clone, PartialEq)]
pub struct AlternativeState {
    /// K.
    pub t: f64,
    pub vapour_fraction: f64,
    /// The specified property at it.
    pub value: f64,
    pub flash: PtFlash,
}

/// PH flash (THERMO-DESIGN 8.5): `p` Pa, `h` J/mol, `z` the feed.
pub fn flash_ph(
    pkg: &CubicPackage,
    p: f64,
    h: f64,
    z: &[f64],
    o: &EnergyFlashOptions,
) -> Result<EnergyFlash, FlashError> {
    flash_energy(pkg, p, EnergySpec::Enthalpy(h), z, o, WaterHandling::Rigorous)
}

/// PS flash (THERMO-DESIGN 8.5): `p` Pa, `s` J/(mol K), `z` the feed.
pub fn flash_ps(
    pkg: &CubicPackage,
    p: f64,
    s: f64,
    z: &[f64],
    o: &EnergyFlashOptions,
) -> Result<EnergyFlash, FlashError> {
    flash_energy(pkg, p, EnergySpec::Entropy(s), z, o, WaterHandling::Rigorous)
}

/// PH flash with the given water handling (task M4-10, D114): [`flash_ph`] for [`WaterHandling::Rigorous`]; for
/// [`WaterHandling::FreeWater`] the same solve in T on the free-water PT flash, where pure liquid water cannot exist
/// with no aqueous phase (D114 ruling 3), and inside a jump of h(T) the lever rule at the jump (ruling 2). A feed
/// without water: the rigorous result with the no-water note alone (D105).
pub fn flash_ph_water(
    pkg: &CubicPackage,
    p: f64,
    h: f64,
    z: &[f64],
    o: &EnergyFlashOptions,
    water: WaterHandling,
) -> Result<EnergyFlash, FlashError> {
    flash_energy(pkg, p, EnergySpec::Enthalpy(h), z, o, water)
}

/// PS flash with the given water handling (as [`flash_ph_water`]).
pub fn flash_ps_water(
    pkg: &CubicPackage,
    p: f64,
    s: f64,
    z: &[f64],
    o: &EnergyFlashOptions,
    water: WaterHandling,
) -> Result<EnergyFlash, FlashError> {
    flash_energy(pkg, p, EnergySpec::Entropy(s), z, o, water)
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

/// K-values of a two-phase result (vapour over liquid), for a warm start; none from a result with free water (its
/// pure-water phase gives no K-values).
pub(crate) fn k_values(r: &PtFlash) -> Option<Vec<f64>> {
    if r.free_water.is_some() {
        return None;
    }
    let v = r.phases.iter().find(|ph| ph.label == PhaseLabel::Vapour)?;
    let l = r.phases.iter().find(|ph| ph.label == PhaseLabel::Liquid)?;
    // An absent component has no K-value; 1 stands in for it and is not used (D169: 0 / 0 stopped every PH, PS and TV
    // flash of a feed with a compound listed at zero as soon as it had two phases).
    let k = |(y, x): (&f64, &f64)| if *y == 0.0 && *x == 0.0 { 1.0 } else { y / x };
    (r.phases.len() == 2).then(|| v.x.iter().zip(&l.x).map(k).collect())
}

struct Solver<'a> {
    pkg: &'a CubicPackage,
    p: f64,
    z: &'a [f64],
    spec: EnergySpec,
    o: &'a EnergyFlashOptions,
    water: WaterHandling,
    warm: Option<Vec<f64>>,
    last: Option<(f64, f64)>,
    evaluations: u32,
}

impl Solver<'_> {
    fn flash(&mut self, t: f64) -> Result<PtFlash, FlashError> {
        let mut fo = self.o.flash.clone();
        fo.k_start = self.warm.clone();
        let r = match self.water {
            WaterHandling::Rigorous => flash_pt(&self.pkg.eos, t, self.p, self.z, &fo)?,
            WaterHandling::FreeWater => flash_free_water_any_t(self.pkg, t, self.p, self.z, &fo)?,
        };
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
    water: WaterHandling,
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
    // Incomplete compounds (D81): refused before any iteration, naming the compound and the missing property.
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
    if water == WaterHandling::FreeWater {
        // The refusals by component identity first (never a silent fallback); a feed without water is the
        // rigorous flash with the no-water note alone (D105).
        let (_, w) = checked_feed(pkg, z)?;
        if w.is_none() {
            let mut e = flash_energy(pkg, p, spec, z, o, WaterHandling::Rigorous)?;
            e.flash.notes.insert(0, NO_WATER_NOTE.to_string());
            if let Some(a) = &mut e.alternative {
                a.flash.notes.insert(0, NO_WATER_NOTE.to_string());
            }
            return Ok(e);
        }
    }
    let t0 = o.t_guess.unwrap_or(298.15).clamp(T_MIN, T_MAX);
    let mut sv = Solver {
        pkg,
        p,
        z,
        spec,
        o,
        water,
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
    let (t, closed) = solve_t(&mut sv, t0, r0, T_MIN, T_MAX)?;
    let (r, _, f) = sv.residual(t)?;
    if r.abs() < R_TOL * scale {
        if let Some(two) = water_two_states(&mut sv, spec)? {
            return Ok(two);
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
    if water == WaterHandling::FreeWater {
        // Owner's ruling D114 item 2: the lever rule at the jump.
        let flash = lever_state(pkg, &below, &above, t, p, z, LeverSpec::Energy(spec))?;
        let (value, _) = flash_energy_of(pkg, &flash, spec)?;
        return Ok(EnergyFlash {
            flash,
            value,
            route: EnergyRoute::VapourFraction,
            evaluations,
            alternative: None,
        });
    }
    across_jump(pkg, p, spec, z, evaluations)
}

/// Steps 2 to 4 from `(t0, r0)` within `[t_lo, t_hi]`: geometric bracketing towards the sign change, then the
/// safeguarded Newton. Returns the temperature and whether the bracket closed (false: iteration limit).
fn solve_t(sv: &mut Solver<'_>, t0: f64, r0: f64, t_lo: f64, t_hi: f64) -> Result<(f64, bool), FlashError> {
    let spec = sv.spec;
    let target = spec.value();
    let up = r0 < 0.0;
    let (mut ta, mut ra) = (t0, r0);
    let (lo, hi) = loop {
        if (up && ta >= t_hi) || (!up && ta <= t_lo) {
            return Err(FlashError::SpecNotReachable {
                spec: spec.name(),
                value: target,
                reason: format!(
                    "the specified {} is {} that of the fluid at {} K",
                    spec.name(),
                    if up { "above" } else { "below" },
                    if up { t_hi } else { t_lo }
                ),
            });
        }
        let tb = if up {
            (ta * STEP).min(t_hi)
        } else {
            (ta / STEP).max(t_lo)
        };
        let (rb, _, _) = sv.residual(tb)?;
        if rb == 0.0 || (rb > 0.0) != (ra > 0.0) {
            break if up { (ta, tb) } else { (tb, ta) };
        }
        (ta, ra) = (tb, rb);
    };
    let tol = RootTol {
        x_abs: T_TOL,
        x_rel: 0.0,
        f_abs: 0.0,
    };
    let max_iter = sv.o.max_iter;
    sv.last = None;
    let root = safeguarded_newton(
        |t| sv.residual(t).map(|(r, d, _)| (r, d)),
        0.5 * (lo + hi),
        lo,
        hi,
        tol,
        max_iter,
    );
    match root {
        Ok(r) => Ok((r.x, true)),
        Err(RootError::MaxIterations { best }) => Ok((best.x, false)),
        Err(RootError::Function { error: Some(e), .. }) => Err(e),
        Err(_) => Err(FlashError::NotConverged {
            what: "PH/PS flash: temperature solve",
            iterations: max_iter,
        }),
    }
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

/// Owner's ruling on D71: when the specified value lies inside the downward jump of the property at a water
/// alpha switch it is reached on both sides. Both states are solved for; the primary is the one below the switch
/// (D11's lower-temperature rule), the other is kept as `alternative`, and a note names the switch, both
/// temperatures and the gap. `None` when the value is not inside such a jump.
fn water_two_states(sv: &mut Solver<'_>, spec: EnergySpec) -> Result<Option<EnergyFlash>, FlashError> {
    let target = spec.value();
    let scale = target.abs().max(1.0);
    for tsw in water_switches(sv.pkg, sv.z) {
        let (t_b, t_a) = (tsw * (1.0 - 1e-12), tsw * (1.0 + 1e-12));
        let (rb, _, _) = sv.residual(t_b)?;
        let (ra, _, _) = sv.residual(t_a)?;
        if !(ra < 0.0 && rb > 0.0) {
            continue;
        }
        let mut state = |t0: f64, r0: f64, lo: f64, hi: f64| -> Result<Option<(PtFlash, f64)>, FlashError> {
            let (t, closed) = solve_t(sv, t0, r0, lo, hi)?;
            let (r, _, f) = sv.residual(t)?;
            Ok((closed && r.abs() < R_TOL * scale).then_some((f, target + r)))
        };
        let (Some((mut lo_f, lo_v)), Some((hi_f, hi_v))) = (state(t_b, rb, T_MIN, t_b)?, state(t_a, ra, t_a, T_MAX)?)
        else {
            continue;
        };
        let vf = |f: &PtFlash| -> f64 {
            f.phases
                .iter()
                .filter(|ph| ph.label == PhaseLabel::Vapour)
                .map(|ph| ph.fraction)
                .fold(0.0, |a, b| a + b)
        };
        lo_f.notes.push(format!(
            "PH/PS flash: the {} drops by {:.6e} at the water alpha switch ({tsw:.4} K, THERMO-DESIGN 1.2), so two \
             states have the specified value: {:.6} K (vapour fraction {:.8}), returned as primary by the \
             lower-temperature rule (D11, owner's ruling on D71), and {:.6} K (vapour fraction {:.8}), the \
             alternative",
            spec.name(),
            rb - ra,
            lo_f.t,
            vf(&lo_f),
            hi_f.t,
            vf(&hi_f)
        ));
        let alternative = Some(AlternativeState {
            t: hi_f.t,
            vapour_fraction: vf(&hi_f),
            value: hi_v,
            flash: hi_f,
        });
        return Ok(Some(EnergyFlash {
            flash: lo_f,
            value: lo_v,
            route: EnergyRoute::Temperature,
            evaluations: sv.evaluations,
            alternative,
        }));
    }
    Ok(None)
}

fn done(flash: PtFlash, value: f64, route: EnergyRoute, evaluations: u32) -> EnergyFlash {
    EnergyFlash {
        flash,
        value,
        route,
        evaluations,
        alternative: None,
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
        free_water: None,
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
        alternative: None,
    })
}
