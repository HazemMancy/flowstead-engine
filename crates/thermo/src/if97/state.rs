//! Pure-water states by IAPWS-IF97 (task M4-6, D125): fixed by (T, p), (p, vapour fraction), (T, vapour fraction),
//! (p, h) or (p, s). Regions 1, 2 and 4 only; a state in Region 3 or 5 or outside IF97 is refused with the reason.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The saturation line is Region 4 (Eqs. (30), (31)); the saturated liquid is Region 1 and the saturated vapour
//! Region 2 at (T_s, p_s), so two-phase states exist from 273.15 K (611.213 Pa) to 623.15 K (16.529 MPa) only;
//! above that the saturation line lies in Region 3. For (p, h) and (p, s) the backward equation gives the
//! starting temperature and a safeguarded Newton step on the basic equation finishes it, so that h(T, p) and
//! s(T, p) of the result reproduce the specification to rounding.

use super::{
    If97Error, P_MAX, Props, T_13, T_MAX, T_MIN, b23_t, p_13, psat, psat_min, region1, region1_t_ph, region1_t_ps,
    region2, region2_t_ph, region2_t_ps, tsat,
};

/// A pure-water state: one phase, or the saturated liquid and vapour with the vapour fraction (mass and mole
/// fractions are equal for a pure fluid).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    /// Temperature, K.
    pub t: f64,
    /// Pressure, Pa.
    pub p: f64,
    /// Vapour fraction, 0 to 1 (0 for a Region 1 state, 1 for a Region 2 state).
    pub vf: f64,
    /// The liquid (Region 1), if present.
    pub liquid: Option<Props>,
    /// The vapour (Region 2), if present.
    pub vapour: Option<Props>,
}

impl State {
    fn single(p: Props) -> Self {
        match p.region {
            super::Region::One => Self {
                t: p.t,
                p: p.p,
                vf: 0.0,
                liquid: Some(p),
                vapour: None,
            },
            _ => Self {
                t: p.t,
                p: p.p,
                vf: 1.0,
                liquid: None,
                vapour: Some(p),
            },
        }
    }

    fn mix(&self, f: impl Fn(&Props) -> f64) -> f64 {
        let l = self.liquid.as_ref().map_or(0.0, &f);
        let v = self.vapour.as_ref().map_or(0.0, &f);
        match (self.liquid.is_some(), self.vapour.is_some()) {
            (true, true) => (1.0 - self.vf) * l + self.vf * v,
            (true, false) => l,
            _ => v,
        }
    }

    /// Specific enthalpy of the whole state, J/kg.
    pub fn h(&self) -> f64 {
        self.mix(|p| p.h)
    }

    /// Specific entropy of the whole state, J/(kg K).
    pub fn s(&self) -> f64 {
        self.mix(|p| p.s)
    }

    /// Specific volume of the whole state, m3/kg.
    pub fn v(&self) -> f64 {
        self.mix(|p| p.v)
    }

    /// Specific internal energy of the whole state, J/kg.
    pub fn u(&self) -> f64 {
        self.mix(|p| p.u)
    }
}

fn check_p(p: f64) -> Result<(), If97Error> {
    if !(p.is_finite() && p > 0.0) {
        return Err(If97Error::InvalidInput {
            what: "pressure",
            value: p,
        });
    }
    if p > P_MAX {
        return Err(If97Error::NoState {
            what: format!("{p} Pa is above the 100 MPa of IAPWS-IF97"),
        });
    }
    Ok(())
}

fn check_vf(vf: f64) -> Result<(), If97Error> {
    if !(vf.is_finite() && (0.0..=1.0).contains(&vf)) {
        return Err(If97Error::InvalidInput {
            what: "vapour fraction",
            value: vf,
        });
    }
    Ok(())
}

/// The single-phase state at (T, p).
pub fn state_pt(t: f64, p: f64) -> Result<State, If97Error> {
    super::props_pt(t, p).map(State::single)
}

fn saturated(t: f64, p: f64, vf: f64) -> State {
    State {
        t,
        p,
        vf,
        liquid: (vf < 1.0).then(|| region1(t, p)),
        vapour: (vf > 0.0).then(|| region2(t, p)),
    }
}

/// The saturated state at `p` with vapour fraction `vf`: T_s(p) by Eq. (31); p from 611.213 Pa to p_s(623.15 K).
pub fn state_p_vf(p: f64, vf: f64) -> Result<State, If97Error> {
    check_p(p)?;
    check_vf(vf)?;
    let (lo, hi) = (psat_min(), p_13());
    if p < lo || p > hi {
        return Err(If97Error::NoState {
            what: format!(
                "no IAPWS-IF97 saturation state of Regions 1 and 2 at {p} Pa: the saturation line of Regions 1 and 2 \
                 runs from {lo} Pa to {hi:.1} Pa (623.15 K); above it is Region 3, which this engine does not have"
            ),
        });
    }
    Ok(saturated(tsat(p), p, vf))
}

/// The saturated state at `t` with vapour fraction `vf`: p_s(T) by Eq. (30); T from 273.15 K to 623.15 K.
pub fn state_t_vf(t: f64, vf: f64) -> Result<State, If97Error> {
    if !(t.is_finite() && t > 0.0) {
        return Err(If97Error::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    check_vf(vf)?;
    if !(T_MIN..=T_13).contains(&t) {
        return Err(If97Error::NoState {
            what: format!(
                "no IAPWS-IF97 saturation state of Regions 1 and 2 at {t} K: the saturation line of Regions 1 and 2 \
                 runs from 273.15 K to 623.15 K; above it is Region 3, which this engine does not have"
            ),
        });
    }
    Ok(saturated(t, psat(t), vf))
}

/// Which property fixes the state with the pressure.
#[derive(Clone, Copy)]
enum Spec {
    H,
    S,
}

impl Spec {
    fn of(self, p: &Props) -> f64 {
        match self {
            Self::H => p.h,
            Self::S => p.s,
        }
    }
    /// d(spec)/dT at constant p.
    fn slope(self, p: &Props) -> f64 {
        match self {
            Self::H => p.cp,
            Self::S => p.cp / p.t,
        }
    }
    fn name(self) -> &'static str {
        match self {
            Self::H => "enthalpy",
            Self::S => "entropy",
        }
    }
}

/// T in [lo, hi] with spec(T, p) = target, the basic equation `eval` increasing in T: Newton from `t0`, kept inside
/// the bracket by bisection. Converged when the step is below 1e-12 K relative or the residual at rounding.
fn solve_t(
    eval: fn(f64, f64) -> Props,
    spec: Spec,
    p: f64,
    target: f64,
    t0: f64,
    (mut lo, mut hi): (f64, f64),
) -> Props {
    let mut t = if t0.is_finite() {
        t0.clamp(lo, hi)
    } else {
        0.5 * (lo + hi)
    };
    let mut best = eval(t, p);
    for _ in 0..100 {
        let f = spec.of(&best) - target;
        if f == 0.0 {
            break;
        }
        if f > 0.0 {
            hi = t;
        } else {
            lo = t;
        }
        let mut next = t - f / spec.slope(&best);
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        let step = next - t;
        t = next;
        best = eval(t, p);
        if step.abs() <= 1e-12 * t || hi - lo <= 4.0 * f64::EPSILON * t {
            break;
        }
    }
    best
}

/// The state at pressure `p` with specific enthalpy or entropy `x` (`spec`).
fn state_px(p: f64, x: f64, spec: Spec) -> Result<State, If97Error> {
    check_p(p)?;
    if !x.is_finite() {
        return Err(If97Error::InvalidInput {
            what: spec.name(),
            value: x,
        });
    }
    let back1 = |p, x| match spec {
        Spec::H => region1_t_ph(p, x),
        Spec::S => region1_t_ps(p, x),
    };
    let back2 = |p, x| match spec {
        Spec::H => region2_t_ph(p, x),
        Spec::S => region2_t_ps(p, x),
    };
    let unit = match spec {
        Spec::H => "J/kg",
        Spec::S => "J/(kg K)",
    };
    let out_of = |lo: f64, hi: f64| If97Error::NoState {
        what: format!(
            "no IAPWS-IF97 state of Regions 1, 2 or 4 at {p} Pa with {} {x} {unit} (from {lo:.3} to {hi:.3} at this \
             pressure)",
            spec.name()
        ),
    };
    // Region 2 only: below the lowest saturation pressure.
    if p < psat_min() {
        let (a, b) = (spec.of(&region2(T_MIN, p)), spec.of(&region2(T_MAX, p)));
        if x < a || x > b {
            return Err(out_of(a, b));
        }
        return Ok(State::single(solve_t(region2, spec, p, x, back2(p, x), (T_MIN, T_MAX))));
    }
    let lowest = spec.of(&region1(T_MIN, p));
    let highest = spec.of(&region2(T_MAX, p));
    if x < lowest || x > highest {
        return Err(out_of(lowest, highest));
    }
    if p <= p_13() {
        let ts = tsat(p);
        let (l, v) = (region1(ts, p), region2(ts, p));
        let (xl, xv) = (spec.of(&l), spec.of(&v));
        if x < xl {
            return Ok(State::single(solve_t(region1, spec, p, x, back1(p, x), (T_MIN, ts))));
        }
        if x > xv {
            return Ok(State::single(solve_t(region2, spec, p, x, back2(p, x), (ts, T_MAX))));
        }
        let vf = (x - xl) / (xv - xl);
        return Ok(State {
            t: ts,
            p,
            vf,
            liquid: Some(l),
            vapour: Some(v),
        });
    }
    // Above p_s(623.15 K): Region 1 up to 623.15 K, Region 2 from the B23 line, Region 3 between.
    let x1 = spec.of(&region1(T_13, p));
    if x <= x1 {
        return Ok(State::single(solve_t(region1, spec, p, x, back1(p, x), (T_MIN, T_13))));
    }
    let tb = b23_t(p).max(T_13);
    let x2 = spec.of(&region2(tb, p));
    if x >= x2 {
        return Ok(State::single(solve_t(region2, spec, p, x, back2(p, x), (tb, T_MAX))));
    }
    Err(If97Error::NoState {
        what: format!(
            "{p} Pa with {} {x} {unit} is in IAPWS-IF97 Region 3 (between {x1:.3} and {x2:.3} at this pressure), \
             which this engine does not have",
            spec.name()
        ),
    })
}

/// The state at pressure `p` with specific enthalpy `h`, J/kg.
pub fn state_ph(p: f64, h: f64) -> Result<State, If97Error> {
    state_px(p, h, Spec::H)
}

/// The state at pressure `p` with specific entropy `s`, J/(kg K).
pub fn state_ps(p: f64, s: f64) -> Result<State, If97Error> {
    state_px(p, s, Spec::S)
}
