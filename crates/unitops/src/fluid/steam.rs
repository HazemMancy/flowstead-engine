//! Pure water by IAPWS-IF97, Regions 1, 2 and 4 (D125; docs/M6-DESIGN.md 3.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Per kilogram, on IF97's own basis (u = s = 0 for the saturated liquid at the triple point). The liquid is `liquid2` (D106).

use super::saturation::Point;
use super::{
    AmountBasis, Capabilities, Fluid, FluidError, FluidPhase, FluidState, Hint, Needed, PhaseData, PhaseTransport,
    StateSpec, StreamTransport, chosen,
};
use crate::notice::{Reason, ReasonCode};
use crate::stream::PhaseKey;
use fs_thermo::if97::state::{State, state_p_vf, state_ph, state_ps, state_pt, state_t_vf};
use fs_thermo::if97::{self, If97Error};
use fs_thermo::{Prop, ReasonCode as ThermoReason};
use fs_transport::water_iapws as w;

/// Molar mass of water used with IF97, kg/mol (IAPWS; owner's ruling, D125).
pub const MW: f64 = 18.015_268e-3;

const VAPOUR_TENSION: &str = "surface tension is reported for a liquid phase against the vapour";

#[derive(Debug, Clone)]
pub struct SteamFluid {
    water: String,
}

impl SteamFluid {
    /// `water`: the compound as the request spelled it.
    pub fn new(water: String) -> Self {
        Self { water }
    }

    fn state(&self, st: &State) -> FluidState {
        let phases: Vec<FluidPhase> = [
            st.liquid.map(|p| (p, PhaseKey::Liquid2, 1.0 - st.vf)),
            st.vapour.map(|p| (p, PhaseKey::Vapour, st.vf)),
        ]
        .into_iter()
        .flatten()
        .map(|(p, key, fraction)| FluidPhase {
            key,
            fraction,
            x: vec![1.0],
            data: PhaseData::Steam(p),
        })
        .collect();
        // The phase-weighted cp, as THERMO-DESIGN 4.1 for the cubic packages.
        let cp: f64 = phases.iter().map(|p| p.fraction * p.data.cp()).sum();
        let compressibility = match &phases[..] {
            [one] => one.data.compressibility(one.key),
            _ => Prop::NotApplicable {
                code: ThermoReason::SinglePhaseProperty,
            },
        };
        FluidState {
            t: st.t,
            p: st.p,
            z: vec![1.0],
            vapour_fraction: st.vf,
            h: Ok(st.h()),
            s: Ok(st.s()),
            cp: Ok(cp),
            v: st.v(),
            density: 1.0 / st.v(),
            molar_mass: MW,
            compressibility,
            phases,
            free_water: None,
            notices: Vec::new(),
        }
    }

    /// Every transport property of the state.
    pub fn transport(&self, s: &FluidState) -> StreamTransport {
        StreamTransport {
            phases: (0..s.phases.len())
                .map(|k| PhaseTransport {
                    viscosity: Some(self.viscosity(s, k)),
                    conductivity: self.conductivity(s, k),
                    surface_tension: self.surface_tension(s, k),
                })
                .collect(),
            notices: Vec::new(),
        }
    }

    /// The bubble and dew points by Region 4: one saturation line, so both are the same number.
    pub fn saturation(&self, s: &FluidState) -> Vec<Point> {
        let at_p = (s.p >= if97::psat_min() && s.p <= if97::PC).then(|| if97::tsat(s.p));
        let at_t = (if97::T_MIN..=if97::TC).contains(&s.t).then(|| if97::psat(s.t));
        let p_why = "no saturation state at this pressure: IAPWS-IF97 Region 4 runs from the triple point's 611 Pa to the critical 22.064 MPa";
        let t_why =
            "no saturation state at this temperature: IAPWS-IF97 Region 4 runs from 273.15 K to the critical 647.096 K";
        super::saturation::SATURATION
            .into_iter()
            .map(|key| {
                let (v, why) = if super::saturation::is_temperature(key) {
                    (at_p, p_why)
                } else {
                    (at_t, t_why)
                };
                (key, v.ok_or_else(|| Reason::new(ReasonCode::OutOfRange, why)))
            })
            .collect()
    }
}

fn props(s: &FluidState, phase: usize) -> Option<(&if97::Props, PhaseKey)> {
    match s.phases.get(phase) {
        Some(FluidPhase {
            data: PhaseData::Steam(p),
            key,
            ..
        }) => Some((p, *key)),
        _ => None,
    }
}

fn water(r: Result<f64, w::WaterRefusal>) -> Needed {
    match r {
        Ok(v) => Needed::plain(v),
        Err(e) => Needed::refused(ReasonCode::OutOfRange, e.text()),
    }
}

fn no_phase() -> Needed {
    Needed::refused(ReasonCode::NotApplicable, "the state has no such phase")
}

impl Fluid for SteamFluid {
    fn name(&self) -> &str {
        "Steam Tables (IAPWS-IF97)"
    }

    fn basis(&self) -> AmountBasis {
        AmountBasis::Mass
    }

    fn n_components(&self) -> usize {
        1
    }

    fn component(&self, _: usize) -> &str {
        &self.water
    }

    fn molar_mass(&self, _: usize) -> f64 {
        MW
    }

    fn capabilities(&self) -> Capabilities {
        Capabilities {
            energy: true,
            entropy: true,
            composition: false,
            bubble_point: true,
        }
    }

    fn flash(&self, spec: StateSpec, _: &[f64], _: Option<&Hint>) -> Result<FluidState, FluidError> {
        let st = match spec {
            StateSpec::Pt { p, t } => state_pt(t, p),
            StateSpec::PVf { p, vf } => state_p_vf(p, vf),
            StateSpec::TVf { t, vf } => state_t_vf(t, vf),
            StateSpec::Ph { p, h } => state_ph(p, h),
            StateSpec::Ps { p, s } => state_ps(p, s),
        }
        .map_err(FluidError::If97)?;
        Ok(self.state(&st))
    }

    fn phase_as_state(&self, s: &FluidState, phases: &[usize]) -> Result<FluidState, FluidError> {
        chosen(s, phases)?;
        let one = |key| {
            phases
                .iter()
                .find_map(|&k| props(s, k).filter(|(_, q)| *q == key).map(|(p, _)| *p))
        };
        let (liquid, vapour) = (one(PhaseKey::Liquid2), one(PhaseKey::Vapour));
        let vf = match (&liquid, &vapour) {
            (Some(_), Some(_)) => s.vapour_fraction,
            (_, Some(_)) => 1.0,
            _ => 0.0,
        };
        Ok(self.state(&State {
            t: s.t,
            p: s.p,
            vf,
            liquid,
            vapour,
        }))
    }

    fn bubble_pressure(&self, t: f64, _: &[f64]) -> Result<f64, FluidError> {
        if (if97::T_MIN..=if97::TC).contains(&t) {
            Ok(if97::psat(t))
        } else {
            Err(FluidError::If97(If97Error::NoState {
                what: format!("{t} K is outside the saturation line, 273.15 to 647.096 K"),
            }))
        }
    }

    fn reference_enthalpy(&self, _: &[f64]) -> Result<f64, FluidError> {
        Ok(0.0)
    }

    fn critical_pressure(&self, _: usize) -> Option<f64> {
        Some(if97::PC)
    }

    /// cp0 / cv0 of water vapour at `t` in the limit of zero pressure: the ideal-gas part of Region 2 (IAPWS R7-97(2012), Eq. 16 and
    /// Table 10), cp0 = -R tau^2 d2(gamma0)/d(tau)2 with tau = 540 K / T, and cv0 = cp0 - R.
    fn ideal_gas_gamma(&self, t: f64, _: &[f64]) -> Result<f64, FluidError> {
        if !(if97::T_MIN..=if97::T_MAX).contains(&t) {
            return Err(FluidError::NotAvailable(Reason::new(
                ReasonCode::OutOfRange,
                format!("{t} K is outside IAPWS-IF97 Region 2, 273.15 to 1073.15 K"),
            )));
        }
        let cp = ideal_cp_over_r(t);
        Ok(cp / (cp - 1.0))
    }

    fn viscosity(&self, s: &FluidState, phase: usize) -> Needed {
        // R12-08 with this phase's IF97 density (industrial use, section 3; D145).
        props(s, phase).map_or_else(no_phase, |(p, _)| water(w::viscosity_checked(s.t, p.density())))
    }

    fn conductivity(&self, s: &FluidState, phase: usize) -> Needed {
        // IAPWS 2011, industrial form, with this phase's IF97 state (D146).
        props(s, phase).map_or_else(no_phase, |(p, _)| water(w::conductivity_checked(p)))
    }

    fn surface_tension(&self, s: &FluidState, phase: usize) -> Needed {
        match props(s, phase) {
            None => no_phase(),
            Some((_, PhaseKey::Vapour)) => Needed::refused(ReasonCode::SinglePhaseProperty, VAPOUR_TENSION),
            Some(_) => water(w::surface_tension(s.t)),
        }
    }
}

/// cp0 / R of Region 2's ideal-gas part.
fn ideal_cp_over_r(t: f64) -> f64 {
    let tau = 540.0 / t;
    let power = |j: i32| {
        let base = if j < 0 { 1.0 / tau } else { tau };
        (0..j.unsigned_abs()).fold(1.0, |a, _| a * base)
    };
    // tau^2 times n j (j - 1) tau^(j - 2); the terms of j = 0 and 1 vanish.
    -if97::coeffs::R2_IDEAL
        .iter()
        .map(|&(j, n)| n * f64::from(j) * f64::from(j - 1) * power(j))
        .sum::<f64>()
}

#[cfg(test)]
mod tests;
