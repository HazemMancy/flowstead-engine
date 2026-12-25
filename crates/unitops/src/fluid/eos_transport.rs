//! Transport properties of the phases of an [`EosFluid`]: which method each phase takes, and against which phase its tension is.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use super::eos::EosFluid;
use super::{FluidState, Needed, PhaseData, PhaseTransport, StreamTransport};
use crate::notice::{Notice, NoticeCode, Reason, ReasonCode, Severity};
use crate::stream::PhaseKey;
use fs_components::ComponentSet;
use fs_transport::water_iapws as w;
use fs_transport::{PhaseKind, PhaseState, SurfaceRole, TransportError, Transported};

const VISCOSITY: &str = "viscosity";
const CONDUCTIVITY: &str = "thermalConductivity";
const TENSION: &str = "surfaceTension";
const VAPOUR_TENSION: &str = "surface tension is reported for a liquid phase against the vapour";
const AS_PURE_WATER: &str = " (aqueous liquid as pure water, dissolved components neglected)";

/// Which methods a phase takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    Vapour,
    Liquid,
    /// The aqueous liquid (liquid2): pure-water IAPWS values, dissolved components neglected and said (D141 Q5); with solvents their
    /// solution's viscosity (D179), the other two refused above 1 mass % of them (D178).
    Aqueous,
    /// A vapour of pure water, x_water = 1 (the only component at x > 0): IAPWS R12-08 and IAPWS 2011 at the IF97 vapour density at its
    /// T and P, as the Steam Tables package (D153 Q-D13, THERMO-DESIGN 12A.6).
    WaterVapour,
}

/// The reason of a transport method's error (D143; codes D145): a method not built is `NotImplemented`, a missing datum `MissingData`, a
/// refusal (a state the method cannot evaluate) `OutOfRange`.
fn error_reason(e: &TransportError) -> Reason {
    use TransportError as E;
    let code = match e {
        E::NotBuilt(_) | E::Pending(_) => ReasonCode::NotImplemented,
        E::MissingData { .. } => ReasonCode::MissingData,
        E::Refused(_) => ReasonCode::OutOfRange,
        E::NotFinite(_) => ReasonCode::NotFinite,
    };
    Reason::new(code, e.text())
}

/// As [`error_reason`]; a phase that has no other side to stand against is `NotApplicable` (D145 Q3c).
fn tension_reason(e: &TransportError) -> Reason {
    let mut r = error_reason(e);
    if let TransportError::Refused(t) = e
        && [
            fs_transport::NO_VAPOUR,
            fs_transport::LIGHTER_SIDE,
            fs_transport::NOT_PAIRED,
        ]
        .contains(&t.as_str())
    {
        r.code = ReasonCode::NotApplicable;
    }
    r
}

/// A method's result for a phase: its warnings, then its information (D166).
fn needed(
    key: PhaseKey,
    property: &'static str,
    r: Result<Transported, TransportError>,
    why: fn(&TransportError) -> Reason,
) -> Needed {
    match r {
        Ok(v) => {
            let say =
                |level: Severity| move |t: String| Notice::new(level, NoticeCode::Transport, t).of(key, Some(property));
            Needed::Value {
                value: v.value,
                notices: (v.warnings.into_iter().map(say(Severity::Warning)))
                    .chain(v.info.into_iter().map(say(Severity::Info)))
                    .collect(),
            }
        }
        Err(e) => Needed::Refused {
            reason: why(&e),
            notices: Vec::new(),
        },
    }
}

/// An IAPWS water value, or its refusal (D141 Q10).
fn water(r: Result<f64, w::WaterRefusal>, note: &str) -> Needed {
    match r {
        Ok(v) => Needed::plain(v),
        Err(e) => Needed::refused(ReasonCode::OutOfRange, format!("{}{note}", e.text())),
    }
}

/// D165: a further hydrocarbon liquid that is mainly, by mass, pseudo-components boiling above [`fs_components::TWU_TB_MAX`]. Such cuts
/// come from the assumed end of a distillation curve, and the EOS separates them from the crude (HYSYS does too, from 400 K, R18).
/// `liquids`: the key and composition of each non-aqueous liquid.
fn heavy_liquid_warnings(set: &ComponentSet, liquids: &[(PhaseKey, &[f64])]) -> Vec<Notice> {
    if liquids.len() < 2 {
        return Vec::new();
    }
    let share = |x: &[f64]| {
        let (mut heavy, mut all) = (0.0, 0.0);
        for (c, &xi) in set.iter().zip(x) {
            let m = xi * c.molar_mass.value;
            all += m;
            if c.origin == fs_components::Origin::Hypothetical
                && c.tb.as_ref().is_some_and(|t| t.value > fs_components::TWU_TB_MAX)
            {
                heavy += m;
            }
        }
        heavy / all
    };
    liquids
        .iter()
        .filter(|(_, x)| share(x) > 0.5)
        .map(|(key, _)| {
            Notice::warning(
                NoticeCode::HeavyLiquid,
                format!(
                    "{key}: this separate liquid is mainly pseudo-components boiling above {:.0} K. Their constants are \
                     extrapolated, and often their amounts too (from the assumed end of the distillation curve): no \
                     measurement confirms that it separates (D165)",
                    fs_components::TWU_TB_MAX
                ),
            )
        })
        .collect()
}

impl EosFluid {
    /// The phase for the transport methods.
    fn at<'a>(&'a self, s: &'a FluidState, k: usize) -> PhaseState<'a> {
        let p = &s.phases[k];
        PhaseState {
            t: s.t,
            p: s.p,
            x: &p.x,
            components: &self.transport_components,
            density: p.data.density(),
            molar_mass: p.data.molar_mass(),
        }
    }

    /// Weight of the liquid methods by the density of the phase (D171). The one place that asks the cubic for it.
    fn liquid_weight(&self, s: &FluidState, k: usize) -> Option<f64> {
        match &s.phases[k].data {
            PhaseData::Eos(q) => fs_thermo::dense::liquid_weight(&self.pkg.eos, &s.phases[k].x, q.eos_volume),
            PhaseData::Steam(_) => None,
        }
    }

    fn role(&self, s: &FluidState, k: usize, aqueous: Option<usize>) -> Role {
        let p = &s.phases[k];
        if p.key == PhaseKey::Vapour {
            // D153 Q-D13: pure water is x_water = 1, i.e. water is the only component at x > 0.
            let pure = self.water_fraction(&p.x).to_bits() == 1.0_f64.to_bits()
                && p.x
                    .iter()
                    .enumerate()
                    .all(|(i, &x)| x == 0.0 || self.water_components().any(|w| w == i));
            if pure { Role::WaterVapour } else { Role::Vapour }
        } else if aqueous == Some(k) {
            Role::Aqueous
        } else {
            Role::Liquid
        }
    }

    /// Whether pure water may stand for an aqueous phase, with what to tell the user, or why not (D177, D178).
    fn water_stands(&self, s: &FluidState, k: usize) -> Result<Option<Notice>, Reason> {
        match fs_transport::solvents::water_for_solution(&self.at(s, k)) {
            Ok(note) => Ok(note.map(|(text, warn)| {
                let level = if warn { Severity::Warning } else { Severity::Info };
                Notice::new(level, NoticeCode::Transport, text).of(s.phases[k].key, None)
            })),
            Err(why) => Err(Reason::new(ReasonCode::OutOfRange, why)),
        }
    }

    /// Viscosity, Pa s; `None` where the methods say nothing: an aqueous phase whose water may not stand for it and that no solution
    /// method takes.
    fn viscosity_of(
        &self,
        s: &FluidState,
        k: usize,
        role: Role,
        weight: Option<f64>,
        water_stands: bool,
    ) -> Option<Needed> {
        let (st, key) = (self.at(s, k), s.phases[k].key);
        Some(match role {
            Role::Vapour | Role::Liquid => needed(
                key,
                VISCOSITY,
                fs_transport::viscosity_by_density(&self.transport, kind(role), &st, weight),
                error_reason,
            ),
            Role::WaterVapour => water(w::pure_water_vapour_viscosity(st.t, st.p), ""),
            // With a solvent in it, the viscosity is that of the solution (D179); else pure water's, R12-08 with the IF97 liquid density
            // (D141 Q5b).
            Role::Aqueous => match fs_transport::solution_viscosity::viscosity(&st, true) {
                Some(r) => needed(key, VISCOSITY, r, error_reason),
                None if water_stands => water(w::aqueous_liquid_viscosity(st.t, st.p), AS_PURE_WATER),
                None => return None,
            },
        })
    }

    /// Thermal conductivity, W/(m K): the chosen method (D146, D148), by the density of the phase whatever its name (D171); IAPWS 2011 for
    /// water.
    fn conductivity_of(
        &self,
        s: &FluidState,
        k: usize,
        role: Role,
        weight: Option<f64>,
        stands: &Result<Option<Notice>, Reason>,
    ) -> Needed {
        let (st, key) = (self.at(s, k), s.phases[k].key);
        match (role, stands) {
            (Role::Vapour | Role::Liquid, _) => needed(
                key,
                CONDUCTIVITY,
                fs_transport::thermal_conductivity_by_density(&self.transport, kind(role), &st, weight),
                error_reason,
            ),
            (Role::WaterVapour, _) => water(w::pure_water_vapour_conductivity(st.t, st.p), ""),
            (Role::Aqueous, Ok(_)) => water(w::aqueous_liquid_conductivity(st.t, st.p), AS_PURE_WATER),
            (Role::Aqueous, Err(why)) => Needed::refused(why.code, why.text.clone()),
        }
    }

    /// Surface tension, N/m: of a non-aqueous phase against the lighter coexisting one, the vapour if present (D145, ruling (b)); of the
    /// aqueous liquid against the vapour, or with none the lightest other phase (D178, amends D141 Q6).
    fn tension_of(
        &self,
        s: &FluidState,
        k: usize,
        aqueous: Option<usize>,
        stands: &Result<Option<Notice>, Reason>,
    ) -> Needed {
        let key = s.phases[k].key;
        let others: Vec<usize> = (0..s.phases.len()).filter(|&i| aqueous != Some(i)).collect();
        let row = |i: usize| (s.phases[i].key == PhaseKey::Vapour, s.phases[i].data.density());
        if aqueous == Some(k) {
            if let Err(why) = stands {
                return Needed::refused(why.code, why.text.clone());
            }
            let pure = water(w::surface_tension(s.t), AS_PURE_WATER);
            let lightest = others.iter().copied().min_by(|&a, &b| {
                let (a, b) = (row(a), row(b));
                b.0.cmp(&a.0).then(a.1.total_cmp(&b.1))
            });
            return match lightest {
                Some(o) if pure.value().is_ok() => {
                    let name = match s.phases[o].key {
                        PhaseKey::Vapour => "the vapour",
                        other => other.name(),
                    };
                    let r = fs_transport::water_interface::tension(&self.at(s, o), name);
                    needed(key, TENSION, r, tension_reason)
                }
                _ => pure,
            };
        }
        let roles = fs_transport::surface_roles(&others.iter().map(|&i| row(i)).collect::<Vec<_>>());
        let role = others.iter().zip(roles).find(|(i, _)| **i == k).map(|(_, r)| r);
        let r = match role {
            Some(SurfaceRole::Against(o)) => {
                fs_transport::surface_tension(&self.transport, &self.at(s, k), Some(&self.at(s, others[o])))
            }
            Some(SurfaceRole::Alone) => fs_transport::surface_tension(&self.transport, &self.at(s, k), None),
            Some(SurfaceRole::OtherSide) if key == PhaseKey::Vapour => {
                return Needed::refused(ReasonCode::SinglePhaseProperty, VAPOUR_TENSION);
            }
            Some(SurfaceRole::OtherSide) => Err(TransportError::Refused(fs_transport::LIGHTER_SIDE.into())),
            Some(SurfaceRole::NotPaired) | None => Err(TransportError::Refused(fs_transport::NOT_PAIRED.into())),
        };
        needed(key, TENSION, r, tension_reason)
    }

    /// Every transport property of the state, with its messages in the order they are reported: phase by phase, then the heavy liquids,
    /// then the tensions, the aqueous phase's first.
    pub fn transport(&self, s: &FluidState) -> StreamTransport {
        let aqueous = self.liquids_of(s).aqueous;
        let mut notices = Vec::new();
        let mut phases = Vec::with_capacity(s.phases.len());
        for k in 0..s.phases.len() {
            let role = self.role(s, k, aqueous);
            let stands = match role {
                Role::Aqueous => self.water_stands(s, k),
                _ => Ok(None),
            };
            // Asked once for both properties. The water methods do not use it.
            let weight = match role {
                Role::Vapour | Role::Liquid => self.liquid_weight(s, k),
                Role::Aqueous | Role::WaterVapour => None,
            };
            let viscosity = self.viscosity_of(s, k, role, weight, stands.is_ok());
            let conductivity = self.conductivity_of(s, k, role, weight, &stands);
            let surface_tension = self.tension_of(s, k, aqueous, &stands);
            notices.extend(stands.ok().flatten());
            notices.extend(viscosity.iter().flat_map(|v| v.notices()).cloned());
            notices.extend(conductivity.notices().iter().cloned());
            phases.push(PhaseTransport {
                viscosity,
                conductivity,
                surface_tension,
            });
        }
        let oils: Vec<(PhaseKey, &[f64])> = s
            .phases
            .iter()
            .enumerate()
            .filter(|(k, p)| p.key != PhaseKey::Vapour && aqueous != Some(*k))
            .map(|(_, p)| (p.key, p.x.as_slice()))
            .collect();
        notices.extend(heavy_liquid_warnings(&self.pkg.set, &oils));
        let rest = (0..phases.len()).filter(|k| aqueous != Some(*k));
        for k in aqueous.into_iter().chain(rest) {
            notices.extend(phases[k].surface_tension.notices().iter().cloned());
        }
        StreamTransport { phases, notices }
    }

    fn with_role(
        &self,
        s: &FluidState,
        k: usize,
        f: impl FnOnce(Option<usize>, Role, Result<Option<Notice>, Reason>) -> Needed,
    ) -> Needed {
        if !matches!(s.phases.get(k).map(|p| &p.data), Some(PhaseData::Eos(_))) {
            return Needed::refused(ReasonCode::NotApplicable, "the state has no such phase");
        }
        let aqueous = self.liquids_of(s).aqueous;
        let role = self.role(s, k, aqueous);
        let stands = match role {
            Role::Aqueous => self.water_stands(s, k),
            _ => Ok(None),
        };
        let note = stands.clone().ok().flatten();
        f(aqueous, role, stands).with_first(note)
    }

    pub(super) fn phase_viscosity(&self, s: &FluidState, k: usize) -> Needed {
        self.with_role(s, k, |_, role, stands| {
            self.viscosity_of(s, k, role, self.liquid_weight(s, k), stands.is_ok())
                .unwrap_or_else(|| {
                    let why = stands.err().map_or_else(|| "no method".to_string(), |r| r.text);
                    Needed::refused(ReasonCode::OutOfRange, why)
                })
        })
    }

    pub(super) fn phase_conductivity(&self, s: &FluidState, k: usize) -> Needed {
        self.with_role(s, k, |_, role, stands| {
            self.conductivity_of(s, k, role, self.liquid_weight(s, k), &stands)
        })
    }

    pub(super) fn phase_tension(&self, s: &FluidState, k: usize) -> Needed {
        self.with_role(s, k, |aqueous, _, stands| self.tension_of(s, k, aqueous, &stands))
    }
}

fn kind(role: Role) -> PhaseKind {
    match role {
        Role::Vapour | Role::WaterVapour => PhaseKind::Vapour,
        Role::Liquid | Role::Aqueous => PhaseKind::Liquid,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fs_transport::NotBuilt;

    /// Ruling (b): the lighter side, a middle phase of three with no vapour, and a lone phase are `NotApplicable`, each with its named
    /// text (D145).
    #[test]
    fn surface_roles_refusals_are_not_applicable() {
        for text in [
            fs_transport::LIGHTER_SIDE,
            fs_transport::NOT_PAIRED,
            fs_transport::NO_VAPOUR,
        ] {
            let r = tension_reason(&TransportError::Refused(text.into()));
            assert_eq!((r.code, r.text.as_str()), (ReasonCode::NotApplicable, text));
        }
    }

    #[test]
    fn each_transport_error_maps_to_its_reason_code() {
        let of = |e: TransportError| {
            let r = error_reason(&e);
            (r.code, r.text)
        };
        assert_eq!(
            of(TransportError::NotBuilt(NotBuilt {
                method: "m",
                task: "M5-9",
            })),
            (
                ReasonCode::NotImplemented,
                "m: not built; arrives with task M5-9".into()
            )
        );
        assert_eq!(
            of(TransportError::MissingData {
                method: "liquid viscosity (Lohrenz-Bray-Clark)",
                compound: "X".into(),
                item: "Vc",
            }),
            (
                ReasonCode::MissingData,
                "liquid viscosity (Lohrenz-Bray-Clark): X has no Vc".into()
            )
        );
        assert_eq!(
            of(TransportError::Refused("no methane reference density".into())),
            (ReasonCode::OutOfRange, "no methane reference density".into())
        );
    }
}
