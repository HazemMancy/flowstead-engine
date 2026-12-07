//! Vapour or liquid label of a single phase, and where a property is reported (task M2-5).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! THERMO-DESIGN 4.5 and 4.1; ARCHITECTURE 7.2 (`Prop`). The phase identification parameter is Eq. 17 of
//! Venkatarathnam, G., Oellrich, L.R., Fluid Phase Equilib. 301 (2011) 225-233 [VO11], with the cubic
//! derivatives of its Appendix A (Eqs. A.6 to A.15), checked against the paper on 2026-11-14 (D50). Liquid or
//! liquid-like when Pi > 1 (Eq. 15), vapour when Pi <= 1 (Eq. 16). The high-temperature limitation of [VO11]
//! Sec. 4 (Pi > 1 in a hot gas) is handled by the paper's own rule: a single-root state with Pi > 1 is a gas when
//! Pi falls to 1 or below on the same isobar at a lower temperature.

use crate::ThermoError;
use crate::cubic::{CubicEos, CubicState, RootChoice};
use fs_numerics::consts::R;

/// Which phase a single phase is called.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhaseLabel {
    Vapour,
    Liquid,
}

/// Which rule of THERMO-DESIGN 4.5 gave the label.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LabelRule {
    /// Rule 1: several real roots; the largest is vapour, the smallest liquid.
    Roots,
    /// Rule 2: one real root; the phase identification parameter of [VO11].
    PhaseIdentification,
    /// Rule 2 with [VO11] Sec. 4: Pi > 1 here, but Pi <= 1 on the same isobar at a lower temperature.
    PhaseIdentificationHighTemperature,
    /// Rule 3: given by a converged flash.
    Flash,
    /// The HYSYS-style option of [`LabelConvention::HysysStyle`] decided a single-root state.
    HysysStyle,
}

/// How a single-root state is labelled (DECISIONS D58).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LabelConvention {
    /// THERMO-DESIGN 4.5 rule 2: the phase identification parameter of [VO11]. The default.
    #[default]
    PhaseIdentification,
    /// For HYSYS parity only. Liquid when `Z < 0.3` and `P kappa_T < 0.1` (isothermal compressibility below
    /// 0.1 / P), else vapour. The rule is HYSYS's documented convention as quoted by [VO11] p. 226; it is not
    /// taken from HYSYS's code and has not been checked against HYSYS output. It is not a physical criterion: a
    /// dense supercritical fluid (V014, CO2 320 K, 10 MPa, Z 0.39) is called vapour.
    HysysStyle,
}

/// Why a property is not given as a number (ARCHITECTURE 7.2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReasonCode {
    /// Z is reported for a vapour phase only (THERMO-DESIGN 4.1).
    ZVapourOnly,
    /// A single-phase property asked of a stream with more than one phase (4.1).
    SinglePhaseProperty,
    /// The value is not a finite number at this state (for example a mechanically unstable root).
    NotFinite,
}

/// A value that may not apply (ARCHITECTURE 7.2). Nothing is ever defaulted to zero.
#[derive(Debug, Clone, PartialEq)]
pub enum Prop<T> {
    Value(T),
    NotApplicable { code: ReasonCode },
    NotCalculated { code: ReasonCode, detail: String },
}

impl Prop<f64> {
    /// `Value` when finite, else `NotCalculated` naming the property.
    pub fn finite(v: f64, what: &str) -> Self {
        if v.is_finite() {
            Self::Value(v)
        } else {
            Self::NotCalculated {
                code: ReasonCode::NotFinite,
                detail: format!("{what} is not finite at this state"),
            }
        }
    }
}

impl<T: Copy> Prop<T> {
    pub fn value(&self) -> Option<T> {
        match self {
            Self::Value(v) => Some(*v),
            _ => None,
        }
    }
}

/// Note added when a pure component is above its critical temperature and pressure (THERMO-DESIGN 4.5).
pub const NOTE_SUPERCRITICAL: &str = "supercritical / dense phase: the vapour or liquid label is a convention here";

/// Temperature steps of the isobaric search of [VO11] Sec. 4, between T and the Kay pseudo-critical temperature.
const HIGH_T_STEPS: usize = 32;

impl CubicEos {
    /// The phase identification parameter Pi of [VO11] Eq. 17 at the solved state, from the cubic derivatives
    /// of its Appendix A.
    pub fn phase_identification(&self, t: f64, s: &CubicState) -> f64 {
        let (d1, d2) = self.d();
        let m = &s.mixture;
        let (v, a, da, b) = (s.v, m.a, m.da_dt, m.b);
        let g1 = 1.0 / (v - b);
        let g2 = 1.0 / (v + d1 * b);
        let g3 = 1.0 / (v + d2 * b);
        let g4 = g2 + g3;
        let g6 = g2 * g3;
        let d2p_dvdt = -R * g1 * g1 + da * g4 * g6;
        let dp_dt = R * g1 - da * g6;
        let d2p_dv2 = 2.0 * R * t * g1 * g1 * g1 - 2.0 * a * g6 * (g2 * g2 + g6 + g3 * g3);
        let dp_dv = -R * t * g1 * g1 + a * g4 * g6;
        v * (d2p_dvdt / dp_dt - d2p_dv2 / dp_dv)
    }

    /// The label of the solved state by rules 1 and 2 of THERMO-DESIGN 4.5, with Pi.
    pub fn phase_label(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        s: &CubicState,
    ) -> Result<(PhaseLabel, LabelRule, f64), ThermoError> {
        let pi = self.phase_identification(t, s);
        if s.n_roots > 1 {
            let largest = match s.root {
                RootChoice::Vapour => true,
                RootChoice::Liquid => false,
                RootChoice::MinGibbs => s.z >= self.solve(t, p, x, RootChoice::Vapour)?.z,
            };
            let label = if largest {
                PhaseLabel::Vapour
            } else {
                PhaseLabel::Liquid
            };
            return Ok((label, LabelRule::Roots, pi));
        }
        if pi <= 1.0 {
            return Ok((PhaseLabel::Vapour, LabelRule::PhaseIdentification, pi));
        }
        // [VO11] Sec. 4: a hot gas can have Pi > 1. Look for Pi <= 1 on the isobar below T, down to the Kay
        // pseudo-critical temperature (below it a single root with Pi > 1 is a liquid).
        let tpc: f64 = (0..self.len()).zip(x).map(|(i, xi)| xi * self.constants(i).tc).sum();
        if t > tpc {
            let ratio = tpc / t;
            for k in 1..=HIGH_T_STEPS {
                let tk = t * fs_numerics::math::pow(ratio, k as f64 / HIGH_T_STEPS as f64);
                let sk = self.solve(tk, p, x, RootChoice::Vapour)?;
                if self.phase_identification(tk, &sk) <= 1.0 {
                    return Ok((PhaseLabel::Vapour, LabelRule::PhaseIdentificationHighTemperature, pi));
                }
            }
        }
        Ok((PhaseLabel::Liquid, LabelRule::PhaseIdentification, pi))
    }

    /// The label of the solved state under a convention: rule 1 (several roots) always; for one root, rule 2 or
    /// the HYSYS-style option.
    pub fn phase_label_with(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        s: &CubicState,
        convention: LabelConvention,
    ) -> Result<(PhaseLabel, LabelRule, f64), ThermoError> {
        if convention == LabelConvention::PhaseIdentification || s.n_roots > 1 {
            return self.phase_label(t, p, x, s);
        }
        let pi = self.phase_identification(t, s);
        let (d1, d2) = self.d();
        let m = &s.mixture;
        let (v, b) = (s.v, m.b);
        let g1 = 1.0 / (v - b);
        let g2 = 1.0 / (v + d1 * b);
        let g3 = 1.0 / (v + d2 * b);
        let dp_dv = -R * t * g1 * g1 + m.a * (g2 + g3) * g2 * g3;
        // P kappa_T = -P / (v dP/dv).
        let p_kappa = -p / (v * dp_dv);
        let label = if s.z < 0.3 && p_kappa < 0.1 {
            PhaseLabel::Liquid
        } else {
            PhaseLabel::Vapour
        };
        Ok((label, LabelRule::HysysStyle, pi))
    }

    /// Whether a pure component is above its critical temperature and pressure. For mixtures the test needs the
    /// cricondenbar and cricondentherm (phase envelope, task M3-5); until then it is not made.
    pub fn is_supercritical_pure(&self, t: f64, p: f64, x: &[f64]) -> bool {
        let present: Vec<usize> = x
            .iter()
            .enumerate()
            .filter(|(_, xi)| **xi > 0.0)
            .map(|(i, _)| i)
            .collect();
        let [i] = present[..] else {
            return false;
        };
        let c = self.constants(i);
        t > c.tc && p > c.pc
    }
}
