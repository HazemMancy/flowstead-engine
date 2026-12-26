//! Fugacity coefficients, residual properties and single-phase properties of the cubic (task M2-2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! THERMO-DESIGN section 2 (closed-form ln phi), 3.6 (closed-form residual H, S, Cv, Cp for one mole) and 4
//! (Cp, Cv, speed of sound, Joule-Thomson). The derivatives through the reduced Helmholtz function (3.1 to 3.5)
//! are task M2-3 and must reproduce these closed forms to 1e-12. Where a property is reported (vapour only, ...)
//! is task M2-5: here every value is returned.

use crate::ThermoError;
use crate::cubic::{CubicEos, CubicState, RootChoice};
use crate::density::{self, LiquidDensityMethod, VolumeShift};
use crate::ideal::{self, Basis};
use crate::label::{LabelConvention, LabelRule, NOTE_SUPERCRITICAL, PhaseLabel, Prop, ReasonCode};
use crate::pseudo_density::PseudoDensity;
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
        let s = self.solve_plain(t, p, x, root)?;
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
    /// kg/m3, from the `v` given ([`CubicPackage::phase_props`] passes the translated volume).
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

/// A component set with its cubic, its enthalpy basis, the liquid density method and the volume shift: absolute
/// properties of a phase.
#[derive(Debug, Clone)]
pub struct CubicPackage {
    pub set: ComponentSet,
    pub eos: CubicEos,
    pub basis: Basis,
    /// THERMO-DESIGN 4.4; default COSTALD (D8).
    pub liquid_density: LiquidDensityMethod,
    /// THERMO-DESIGN 4.3; default none (D8).
    pub volume_shift: VolumeShift,
    /// The density of dense phases with pseudo-components (D164), used with the default liquid density method.
    pub pseudo_density: Option<PseudoDensity>,
    /// How a single-root state is labelled; default the phase identification parameter (D58).
    pub label_convention: LabelConvention,
}

/// The full property set of one phase on the package's basis. Where a property is reported follows
/// THERMO-DESIGN 4.1: `z` for a vapour only; speed of sound and Joule-Thomson for either single phase.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseProps {
    pub label: PhaseLabel,
    pub label_rule: LabelRule,
    /// Phase identification parameter of THERMO-DESIGN 4.5 at the EOS state.
    pub phase_identification: f64,
    pub z: Prop<f64>,
    pub n_roots: u8,
    /// kg/mol.
    pub molar_mass: f64,
    /// m3/mol.
    pub molar_volume: f64,
    /// Molar volume of the EOS root, untranslated, m3/mol.
    pub eos_volume: f64,
    /// kg/m3.
    pub density: f64,
    /// J/mol and J/(mol K): ideal gas on the basis plus residual.
    pub h: f64,
    pub s: f64,
    pub g: f64,
    pub u: f64,
    pub cp: f64,
    pub cv: f64,
    pub speed_of_sound: Prop<f64>,
    pub joule_thomson: Prop<f64>,
    pub ln_phi: Vec<f64>,
    pub residual: Residual,
    /// Notes of the ideal-gas part (fallbacks, extrapolation).
    pub notes: Vec<String>,
}

impl CubicPackage {
    /// The defaults of D8: COSTALD liquid density with the constants of [`density::costald_constants`], no
    /// volume shift.
    pub fn new(set: ComponentSet, eos: CubicEos, basis: Basis) -> Self {
        let costald = set.iter().map(density::costald_constants).collect();
        Self {
            set,
            eos,
            basis,
            liquid_density: LiquidDensityMethod::Costald(costald),
            volume_shift: VolumeShift::None,
            pseudo_density: None,
            label_convention: LabelConvention::PhaseIdentification,
        }
    }

    /// Properties of one phase at T, P, x with the given root choice. A volume shift `c` changes `v` by `-c`,
    /// `H` and `G` by `-c P`, `ln phi_i` by `-c_i P / (R T)`, and through `v` the speed of sound and the
    /// Joule-Thomson coefficient; `S`, `U`, `Cp`, `Cv` are unchanged (THERMO-DESIGN 4.3). The liquid density
    /// method then replaces the molar volume and density of a liquid phase only (4.4).
    /// The label comes from rules 1 and 2 of 4.5.
    pub fn phase_props(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseProps, ThermoError> {
        self.props(t, p, x, root, None, None, true)
    }

    /// As [`Self::phase_props`] with the label a converged flash gave the phase (rule 3 of 4.5).
    pub fn phase_props_as(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
        label: PhaseLabel,
    ) -> Result<PhaseProps, ThermoError> {
        self.props(t, p, x, root, Some(label), None, true)
    }

    /// As [`Self::phase_props`] for a single phase whose bubble pressure `bubble` (Pa) is known: a liquid gets the
    /// default COSTALD pressure correction from it (D65, D70). The caller computes it (a flash at vapour fraction
    /// 0, task M3-4); this crate has no flash.
    pub fn phase_props_bubble(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
        bubble: f64,
    ) -> Result<PhaseProps, ThermoError> {
        self.props(t, p, x, root, None, Some(bubble), true)
    }

    /// The volumetric properties only (label, Z, molar mass, molar volume, density, ln phi), for a phase with a
    /// compound of the incomplete tier (D81 ruling B). `label` and `bubble` as in [`Self::phase_props_as`] and
    /// [`Self::phase_props_bubble`]. Everything that needs the ideal-gas part (h, s, g, u, cp, cv, speed of
    /// sound, Joule-Thomson) is NaN and must not be reported: the caller reports it as not calculated, with the
    /// reason.
    pub fn phase_props_without_energy(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
        label: Option<PhaseLabel>,
        bubble: Option<f64>,
    ) -> Result<PhaseProps, ThermoError> {
        self.props(t, p, x, root, label, bubble, false)
    }

    /// True when the liquid density method uses the liquid's bubble pressure (the COSTALD Chueh-Prausnitz
    /// corrections, D65, D70): a caller with a single-phase liquid then supplies it through
    /// [`Self::phase_props_bubble`].
    ///
    /// The default needs it for a water-rich phase only (D167).
    pub fn needs_bubble_pressure(&self, x: &[f64]) -> bool {
        match self.liquid_density {
            LiquidDensityMethod::Costald(_) | LiquidDensityMethod::CostaldHysys(_) => self.water_rich(x),
            LiquidDensityMethod::CostaldCp69Published(..) => true,
            _ => false,
        }
    }

    /// More than half water by mole (D91).
    fn water_rich(&self, x: &[f64]) -> bool {
        self.set
            .iter()
            .zip(x)
            .any(|(c, x)| c.family == fs_components::Family::Water && *x > 0.5)
    }

    /// The warning of a phase rich in carbon dioxide, where the default density method is known to be off (D167).
    fn density_warning(&self, x: &[f64]) -> Option<String> {
        let co2 = self.set.iter().zip(x).find(|(c, _)| c.cas == "124-38-9")?.1;
        // Beside other components: at least 3 % of them.
        (density::CO2_NOTICE..=0.97)
            .contains(co2)
            .then(|| density::NOTE_DENSE_CO2.to_string())
    }

    /// The molar volume reported for a phase, whether it is that of a dense phase by state (D164, D167), and its notes.
    /// `s` the EOS state, `v_t` its translated volume, `bubble` the liquid's bubble pressure when known.
    fn reported_volume(
        &self,
        (t, p): (f64, f64),
        x: &[f64],
        (s, v_t): (&CubicState, f64),
        label: PhaseLabel,
        bubble: Option<f64>,
    ) -> Result<(f64, bool, Vec<String>), ThermoError> {
        // By the state of the phase and not its label: phases with pseudo-components (D164), else the default method
        // (D167), which water-rich phases do not take.
        let pseudo = match &self.pseudo_density {
            Some(d) if matches!(self.liquid_density, LiquidDensityMethod::Costald(_)) && d.applies(x) => {
                Some(d.volume(&self.eos, &self.volume_shift, t, p, x, (s.v, s.mixture.b))?)
            }
            _ => None,
        };
        let has_pseudo = pseudo.is_some();
        let dense = match (pseudo, &self.liquid_density) {
            (Some(q), _) => q,
            (None, LiquidDensityMethod::Costald(k) | LiquidDensityMethod::CostaldHysys(k)) if !self.water_rich(x) => {
                let end = match self.liquid_density {
                    LiquidDensityMethod::CostaldHysys(_) => density::DenseEnd::Hysys,
                    _ => density::DenseEnd::Stretch,
                };
                let mut q = density::dense_volume(
                    &self.eos,
                    k,
                    |t| self.volume_shift.c(t, x),
                    (t, p),
                    x,
                    (s.v, s.mixture.b),
                    end,
                )?;
                if let Some((_, n)) = &mut q {
                    n.extend(self.density_warning(x));
                }
                q
            }
            _ => None,
        };
        if let Some((v, n)) = dense {
            return Ok((v, true, n));
        }
        if label == PhaseLabel::Liquid && !has_pseudo {
            // A liquid of a converged two-phase flash is at its bubble pressure (D65).
            let (v, n) = density::liquid_volume_at(&self.liquid_density, t, p, x, v_t, bubble)?;
            return Ok((v, false, n));
        }
        Ok((v_t, false, Vec::new()))
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "one private body for the four public entry points; each argument is a state or a mode"
    )]
    fn props(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
        given: Option<PhaseLabel>,
        bubble: Option<f64>,
        energy: bool,
    ) -> Result<PhaseProps, ThermoError> {
        let s = self.eos.solve(t, p, x, root)?;
        let r = self.eos.residual_of(t, p, &s);
        let c = self.volume_shift.c(t, x);
        let dc = self.volume_shift.dc_dt(x);
        let v_t = s.v - c;
        // A temperature-dependent shift (THERMO-DESIGN 4.3, D69): P(T, v_t) = P_EOS(T, v_t + c(T)), so
        // (dP/dT)_v gains (dP/dv)_T dc/dT; Cp is unchanged (c linear in T) and Cv follows from Cp - Cv.
        let r_t = if dc == 0.0 {
            r
        } else {
            let mut q = r;
            let pt = r.dp_dt_v + r.dp_dv_t * dc;
            q.cv += t * (pt * pt - r.dp_dt_v * r.dp_dt_v) / r.dp_dv_t;
            q.dp_dt_v = pt;
            q
        };
        let (cp0, h0, s0) = if energy {
            (
                ideal::cp(&self.set, t, x)?,
                ideal::h(&self.set, t, x, self.basis)?,
                ideal::s(&self.set, t, p, x, self.basis)?,
            )
        } else {
            let none = || ideal::Noted {
                value: f64::NAN,
                notes: Vec::new(),
            };
            (none(), none(), none())
        };
        let mut mw = 0.0;
        for (c, xi) in self.set.iter().zip(x) {
            mw += xi * c.molar_mass.value;
        }
        let d = derived(t, v_t, &r_t, cp0.value, mw);
        let mut notes = cp0.notes;
        let (label, label_rule, pi) = match given {
            Some(l) => (l, LabelRule::Flash, self.eos.phase_identification(t, &s)),
            None => self.eos.phase_label_with(t, p, x, &s, self.label_convention)?,
        };
        notes.extend(self.volume_shift.note());
        if label_rule != LabelRule::Flash && self.eos.is_supercritical_pure(t, p, x) {
            notes.push(NOTE_SUPERCRITICAL.into());
        }
        // A density that cannot be computed never stops the phase (D173): the EOS volume stands, with a warning.
        let at_bubble = given.map(|_| p).or(bubble);
        let (v_rep, corrected) = match self.reported_volume((t, p), x, (&s, v_t), label, at_bubble) {
            Ok((v, corrected, n)) if v.is_finite() && v > 0.0 => {
                notes.extend(n);
                (v, corrected)
            }
            bad => {
                let cause = match bad {
                    Err(e) => e.to_string(),
                    Ok((v, ..)) => format!("molar volume {v} m3/mol"),
                };
                notes.push(density::fallback_note(
                    &format!("this phase at {t:.2} K and {p:.0} Pa"),
                    &cause,
                    "Its volume is that of the equation of state",
                ));
                (v_t, false)
            }
        };
        density::add_fallbacks(notes.iter().filter(|n| n.starts_with(density::FALLBACK)).count());
        for n in h0.notes.into_iter().chain(s0.notes) {
            if !notes.contains(&n) {
                notes.push(n);
            }
        }
        let h = h0.value + r.h - (c - t * dc) * p;
        let sv = s0.value + r.s + dc * p;
        let rt = R * t;
        Ok(PhaseProps {
            label,
            label_rule,
            phase_identification: pi,
            z: match label {
                // Z of the reported volume, so that Z and density agree (D164, D167).
                PhaseLabel::Vapour if corrected => Prop::Value(p * v_rep / rt),
                PhaseLabel::Vapour => Prop::Value(s.z),
                PhaseLabel::Liquid => Prop::NotApplicable {
                    code: ReasonCode::ZVapourOnly,
                },
            },
            n_roots: s.n_roots,
            molar_mass: mw,
            molar_volume: v_rep,
            eos_volume: s.v,
            density: mw / v_rep,
            h,
            s: sv,
            g: h - t * sv,
            u: h - p * v_t,
            cp: d.cp,
            cv: d.cv,
            speed_of_sound: Prop::finite(d.speed_of_sound, "speed of sound"),
            joule_thomson: Prop::finite(d.joule_thomson, "Joule-Thomson coefficient"),
            ln_phi: self
                .eos
                .ln_phi(&s)
                .into_iter()
                .enumerate()
                .map(|(i, l)| l - self.volume_shift.c_i(t, i) * p / rt)
                .collect(),
            residual: r,
            notes,
        })
    }
}

/// Overall properties of a stream of one or more phases (THERMO-DESIGN 4.2), reported by the rules of 4.1.
#[derive(Debug, Clone, PartialEq)]
pub struct OverallProps {
    /// Phases present (phase fraction above zero).
    pub n_phases: usize,
    /// kg/mol, m3/mol, kg/m3.
    pub molar_mass: f64,
    pub molar_volume: f64,
    pub density: f64,
    /// J/mol, J/(mol K).
    pub h: f64,
    pub s: f64,
    /// The mole-weighted phase Cp, J/(mol K): not the effective heat capacity including phase change (4.1).
    pub cp_mole_weighted: f64,
    /// For a single phase as the phase reports them; for several phases `NotApplicable` (4.1).
    pub z: Prop<f64>,
    pub speed_of_sound: Prop<f64>,
    pub joule_thomson: Prop<f64>,
}

/// THERMO-DESIGN 4.2 from phase fractions `beta_k` (mole basis, summing to 1) and the phases' properties.
pub fn overall(phases: &[(f64, &PhaseProps)]) -> Result<OverallProps, ThermoError> {
    let mut sum = 0.0;
    for (b, _) in phases {
        if !(b.is_finite() && *b >= 0.0) {
            return Err(ThermoError::InvalidInput {
                what: "phase fraction",
                value: *b,
            });
        }
        sum += b;
    }
    if !((sum - 1.0).abs() <= 1e-10) {
        return Err(ThermoError::InvalidInput {
            what: "sum of phase fractions",
            value: sum,
        });
    }
    let present: Vec<&PhaseProps> = phases.iter().filter(|(b, _)| *b > 0.0).map(|(_, p)| *p).collect();
    let w = |f: fn(&PhaseProps) -> f64| phases.iter().map(|(b, p)| b * f(p)).sum::<f64>();
    let (mw, v) = (w(|p| p.molar_mass), w(|p| p.molar_volume));
    let single = |f: fn(&PhaseProps) -> &Prop<f64>| match present[..] {
        [one] => f(one).clone(),
        _ => Prop::NotApplicable {
            code: ReasonCode::SinglePhaseProperty,
        },
    };
    Ok(OverallProps {
        n_phases: present.len(),
        molar_mass: mw,
        molar_volume: v,
        density: mw / v,
        h: w(|p| p.h),
        s: w(|p| p.s),
        cp_mole_weighted: w(|p| p.cp),
        z: single(|p| &p.z),
        speed_of_sound: single(|p| &p.speed_of_sound),
        joule_thomson: single(|p| &p.joule_thomson),
    })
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
