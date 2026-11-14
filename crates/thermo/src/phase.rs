//! Fugacity coefficients, residual properties and single-phase properties of the cubic (task M2-2).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! THERMO-DESIGN section 2 (closed-form ln phi), 3.6 (closed-form residual H, S, Cv, Cp for one mole) and 4
//! (Cp, Cv, speed of sound, Joule-Thomson). The derivatives through the reduced Helmholtz function (3.1 to 3.5)
//! are task M2-3 and must reproduce these closed forms to 1e-12. Where a property is reported (vapour only, ...)
//! is task M2-5: here every value is returned.

use crate::ThermoError;
use crate::cubic::{CubicEos, CubicState, RootChoice};
use crate::ideal::{self, Basis};
use fs_components::ComponentSet;
use fs_numerics::{consts::R, math};

/// One phase evaluation: what a flash needs.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseEval {
    pub z: f64,
    /// Molar volume from the EOS (untranslated), m3/mol.
    pub v: f64,
    pub ln_phi: Vec<f64>,
    /// Real roots above B at this state.
    pub n_roots: u8,
    pub root: RootChoice,
}

/// Residual properties at the same T, P, composition (real minus ideal gas), one mole.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residual {
    /// J/mol.
    pub h: f64,
    /// J/(mol K).
    pub s: f64,
    /// J/mol.
    pub g: f64,
    /// J/(mol K).
    pub cp: f64,
    /// J/(mol K), at the same T, V.
    pub cv: f64,
    /// (dP/dT) at constant v, Pa/K.
    pub dp_dt_v: f64,
    /// (dP/dv) at constant T, Pa mol/m3.
    pub dp_dv_t: f64,
}

/// L / B of THERMO-DESIGN 2. The logarithm is taken as ln_1p((d1 - d2) B / (Z + d2 B)): the same number as
/// ln((Z + d1 B) / (Z + d2 B)) without its loss of precision when B is small (a relative error of eps / B, found
/// in task M2-3 against the Helmholtz route; D46). No separate series is needed for the ideal-gas limit.
fn l_over_b(z: f64, b: f64, d1: f64, d2: f64) -> f64 {
    let dd = d1 - d2;
    math::ln_1p(dd * b / (z + d2 * b)) / (dd * b)
}

impl CubicEos {
    /// ln phi_i of the solved state (THERMO-DESIGN 2).
    pub fn ln_phi(&self, s: &CubicState) -> Vec<f64> {
        let (d1, d2) = self.d();
        let (z, a_, b_) = (s.z, s.a_dimless, s.b_dimless);
        let m = &s.mixture;
        let lb = l_over_b(z, b_, d1, d2);
        let ln_zb = math::ln(z - b_);
        m.a_i
            .iter()
            .zip(&m.b_i)
            .map(|(ai, bi)| {
                let bb = bi / m.b;
                bb * (z - 1.0) - ln_zb - a_ * (2.0 * ai / m.a - bb) * lb
            })
            .collect()
    }

    /// Z, v, ln phi at T, P, x.
    pub fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        let s = self.solve(t, p, x, root)?;
        Ok(PhaseEval {
            z: s.z,
            v: s.v,
            ln_phi: self.ln_phi(&s),
            n_roots: s.n_roots,
            root: s.root,
        })
    }

    /// Residual properties of the solved state, closed forms of THERMO-DESIGN 3.6 for one mole.
    pub fn residual_of(&self, t: f64, p: f64, s: &CubicState) -> Residual {
        let (d1, d2) = self.d();
        let m = &s.mixture;
        let (z, v, b) = (s.z, s.v, m.b);
        let rt = R * t;
        // L / b (molar b) = (L / B) P / (R T).
        let lb = l_over_b(z, s.b_dimless, d1, d2) * p / rt;
        let h = rt * (z - 1.0) + (t * m.da_dt - m.a) * lb;
        let sr = R * math::ln(z - s.b_dimless) + m.da_dt * lb;
        let cv = t * m.d2a_dt2 * lb;
        let q = (v + d1 * b) * (v + d2 * b);
        let dp_dt = R / (v - b) - m.da_dt / q;
        let dp_dv = -rt / ((v - b) * (v - b)) + m.a * (2.0 * v + (d1 + d2) * b) / (q * q);
        let cp = cv - t * dp_dt * dp_dt / dp_dv - R;
        Residual {
            h,
            s: sr,
            g: h - t * sr,
            cp,
            cv,
            dp_dt_v: dp_dt,
            dp_dv_t: dp_dv,
        }
    }

    /// Residual properties at T, P, x.
    pub fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        let s = self.solve(t, p, x, root)?;
        Ok(self.residual_of(t, p, &s))
    }
}

/// Properties that follow from the EOS, the ideal-gas Cp and the molar mass (THERMO-DESIGN 4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Derived {
    /// J/(mol K).
    pub cp: f64,
    pub cv: f64,
    /// m/s.
    pub speed_of_sound: f64,
    /// K/Pa.
    pub joule_thomson: f64,
    /// kg/m3 (untranslated EOS volume; volume shift and the liquid density method are task M2-4).
    pub density: f64,
    /// 1/Pa and 1/K.
    pub kappa_t: f64,
    pub beta_p: f64,
}

/// THERMO-DESIGN 4 from residual properties, `cp0` (J/(mol K)) and the molar mass `mw` (kg/mol).
pub fn derived(t: f64, v: f64, r: &Residual, cp0: f64, mw: f64) -> Derived {
    let cp = cp0 + r.cp;
    let cv = cp0 - R + r.cv;
    let dv_dt = -r.dp_dt_v / r.dp_dv_t;
    Derived {
        cp,
        cv,
        speed_of_sound: (-(v * v / mw) * (cp / cv) * r.dp_dv_t).sqrt(),
        joule_thomson: (t * dv_dt - v) / cp,
        density: mw / v,
        kappa_t: -1.0 / (v * r.dp_dv_t),
        beta_p: dv_dt / v,
    }
}

/// A component set with its cubic and its enthalpy basis: absolute properties of a phase.
#[derive(Debug, Clone)]
pub struct CubicPackage {
    pub set: ComponentSet,
    pub eos: CubicEos,
    pub basis: Basis,
}

/// The full property set of one phase on the package's basis.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseProps {
    pub z: f64,
    pub n_roots: u8,
    /// kg/mol.
    pub molar_mass: f64,
    /// m3/mol.
    pub molar_volume: f64,
    /// kg/m3.
    pub density: f64,
    /// J/mol and J/(mol K): ideal gas on the basis plus residual.
    pub h: f64,
    pub s: f64,
    pub g: f64,
    pub u: f64,
    pub cp: f64,
    pub cv: f64,
    pub speed_of_sound: f64,
    pub joule_thomson: f64,
    pub ln_phi: Vec<f64>,
    pub residual: Residual,
    /// Notes of the ideal-gas part (fallbacks, extrapolation).
    pub notes: Vec<String>,
}

impl CubicPackage {
    /// Properties of one phase at T, P, x with the given root choice.
    pub fn phase_props(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseProps, ThermoError> {
        let s = self.eos.solve(t, p, x, root)?;
        let r = self.eos.residual_of(t, p, &s);
        let cp0 = ideal::cp(&self.set, t, x)?;
        let h0 = ideal::h(&self.set, t, x, self.basis)?;
        let s0 = ideal::s(&self.set, t, p, x, self.basis)?;
        let mut mw = 0.0;
        for (c, xi) in self.set.iter().zip(x) {
            mw += xi * c.molar_mass.value;
        }
        let d = derived(t, s.v, &r, cp0.value, mw);
        let mut notes = cp0.notes;
        for n in h0.notes.into_iter().chain(s0.notes) {
            if !notes.contains(&n) {
                notes.push(n);
            }
        }
        let h = h0.value + r.h;
        let sv = s0.value + r.s;
        Ok(PhaseProps {
            z: s.z,
            n_roots: s.n_roots,
            molar_mass: mw,
            molar_volume: s.v,
            density: d.density,
            h,
            s: sv,
            g: h - t * sv,
            u: h - p * s.v,
            cp: d.cp,
            cv: d.cv,
            speed_of_sound: d.speed_of_sound,
            joule_thomson: d.joule_thomson,
            ln_phi: self.eos.ln_phi(&s),
            residual: r,
            notes,
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::{CubicConstants, CubicEos, EosConfig, EosFamily, RootChoice};

    /// V008 ln phi and H^r in the library tests, so they also run on wasm32 in CI.
    #[test]
    fn v008_on_every_target() {
        let c = CubicConstants {
            tc: 190.564,
            pc: 4_599_200.0,
            omega: 0.01142,
            water: false,
        };
        let eos = CubicEos::new(vec![c], EosConfig::new(EosFamily::PengRobinson, 1));
        let s = eos
            .as_ref()
            .ok()
            .and_then(|e| e.solve(300.0, 5e6, &[1.0], RootChoice::MinGibbs).ok().map(|s| (e, s)));
        assert!(s.is_some_and(|(e, s)| {
            let r = e.residual_of(300.0, 5e6, &s);
            (e.ln_phi(&s)[0] / -0.103_837_829_9 - 1.0).abs() < 1e-8 && (r.h / -902.357_957 - 1.0).abs() < 1e-8
        }));
    }
}
