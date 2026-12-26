//! The interface the flash algorithms use (docs/ARCHITECTURE.md section 4.4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::ThermoError;
use crate::cubic::{CubicEos, RootChoice};
use crate::helmholtz::{Helmholtz, PhaseDerivs, PressureEval};
use crate::label::PhaseLabel;
use crate::phase::{PhaseEval, Residual};

/// Critical constants of one component, as the model itself uses them: what the Wilson K-value estimate needs
/// (THERMO-DESIGN 7.2).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Critical {
    /// K.
    pub tc: f64,
    /// Pa.
    pub pc: f64,
    pub omega: f64,
}

/// A thermodynamic model as a flash sees it: phase evaluations at (T, P, x). Compositions are mole fractions
/// that sum to one; vectors have one entry per component.
pub trait ThermoModel: Send + Sync {
    /// Number of components.
    fn n_components(&self) -> usize;
    /// Critical constants of component `i` (`i < n_components()`).
    fn critical(&self, i: usize) -> Critical;
    /// Z, v, ln phi.
    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError>;
    /// The same with the derivatives of ln phi and v (THERMO-DESIGN 3.5).
    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError>;
    /// Residual properties (real minus ideal gas at the same T, P, x).
    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError>;
    /// Pressure and its derivatives at T, molar volume `v` and composition (one mole).
    fn pressure(&self, t: f64, v: f64, x: &[f64]) -> Result<PressureEval, ThermoError>;
    /// The reduced residual Helmholtz energy F(T, V, n) and its derivatives (THERMO-DESIGN 3.2), for the criticality
    /// conditions of Heidemann and Khalil.
    fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError>;
    /// Covolume b of the mixture, m3/mol: v / b measures how loosely a phase is packed (THERMO-DESIGN 4.5 rule 3).
    fn covolume(&self, x: &[f64]) -> f64;
    /// Vapour or liquid label of a single phase (THERMO-DESIGN 4.5, rules 1 and 2). Not cosmetic: the liquid density
    /// method, the reported Z and the transport methods are chosen by it, and a vapour fraction is counted by it.
    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError>;
    /// Where the alpha function of component `i` reaches zero, K, past which the model's attraction rises again and
    /// is not physical (D160); `None` when it has no such temperature.
    fn alpha_zero(&self, _i: usize) -> Option<f64> {
        None
    }
    /// Whether component `i` gets a pure-component trial phase in the multiphase stability test (THERMO-DESIGN
    /// 7.2 item 4). The heaviest and the lightest component get one in any case.
    fn multiphase_trial(&self, _i: usize) -> bool {
        false
    }
    /// ln phi of component `i` pure at T, P, on its root of lower Gibbs energy (D234). A model may override it for speed only.
    fn pure_ln_phi(&self, t: f64, p: f64, i: usize) -> Result<f64, ThermoError> {
        let mut x = vec![0.0; self.n_components()];
        let Some(xi) = x.get_mut(i) else {
            return Err(ThermoError::InvalidInput {
                what: "component index",
                value: i as f64,
            });
        };
        *xi = 1.0;
        Ok(self.eval(t, p, &x, RootChoice::MinGibbs)?.ln_phi[i])
    }
}

impl ThermoModel for CubicEos {
    fn n_components(&self) -> usize {
        self.len()
    }

    fn critical(&self, i: usize) -> Critical {
        let c = self.constants(i);
        Critical {
            tc: c.tc,
            pc: c.pc,
            omega: c.omega,
        }
    }

    fn covolume(&self, x: &[f64]) -> f64 {
        CubicEos::covolume(self, x)
    }

    fn alpha_zero(&self, i: usize) -> Option<f64> {
        CubicEos::alpha_zero(self, i)
    }

    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        CubicEos::eval(self, t, p, x, root)
    }

    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        CubicEos::eval_with_derivs(self, t, p, x, root)
    }

    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        CubicEos::residual(self, t, p, x, root)
    }

    fn pressure(&self, t: f64, v: f64, x: &[f64]) -> Result<PressureEval, ThermoError> {
        CubicEos::pressure(self, t, v, x)
    }

    fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        CubicEos::helmholtz(self, t, v, n)
    }

    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        let s = self.solve(t, p, x, root)?;
        Ok(self.phase_label(t, p, x, &s)?.0)
    }

    fn multiphase_trial(&self, i: usize) -> bool {
        CubicEos::multiphase_trial(self, i)
    }

    fn pure_ln_phi(&self, t: f64, p: f64, i: usize) -> Result<f64, ThermoError> {
        CubicEos::pure_ln_phi(self, t, p, i)
    }
}
