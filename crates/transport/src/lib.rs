//! Transport properties: viscosity, thermal conductivity, surface tension.
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Design: docs/ARCHITECTURE.md section 4.6, docs/THERMO-DESIGN.md section 12A; rulings D141, scaffold D142.
//! Scaffolding only (task M5-0b): the method selection and the dispatch exist; no method is built, so every
//! dispatch returns [`NotBuilt`] naming the method and the task that builds it. No equation or constant is here.
//! M5-1 (vapour viscosity), M5-2 (liquid viscosity), M5-3 (conductivity) and M5-4 (surface tension, water) replace
//! the `NotBuilt` arms and add the inputs (T, P, composition, phase properties) their methods need.

pub mod liquid_viscosity;

/// Vapour viscosity method (D141 Q2). Default Chung 1988.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum VapourViscosity {
    #[default]
    Chung,
    LeeGonzalezEakin,
}

/// Liquid viscosity method (D141 Q3). Default Pedersen corresponding states.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LiquidViscosity {
    #[default]
    PedersenCs,
    Lbc,
}

/// Thermal conductivity method (D141 Q12: Chung only).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Conductivity {
    #[default]
    Chung,
}

/// Surface tension method (D141): Macleod-Sugden with Weinaug-Katz mixing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SurfaceTension {
    #[default]
    MacleodSugden,
}

/// Method selection. Water is by the IAPWS releases always (THERMO-DESIGN 12A.6); the density input is the reported
/// phase density (D141 Q4); neither is an option.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct TransportConfig {
    pub vapour_viscosity: VapourViscosity,
    pub liquid_viscosity: LiquidViscosity,
    pub thermal_conductivity: Conductivity,
    pub surface_tension: SurfaceTension,
}

/// Which kind of phase a single-phase property is asked of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhaseKind {
    Vapour,
    Liquid,
}

/// The method is selected but not built yet. `text` names the method and the task that builds it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NotBuilt {
    pub method: &'static str,
    pub task: &'static str,
}

impl NotBuilt {
    /// Reason text for the contract.
    pub fn text(&self) -> String {
        format!("{}: not built; arrives with task {}", self.method, self.task)
    }
}

/// Component data a transport method may need, in SI (taken from `fs_components::Compound`). Missing values stay
/// `None`; each method decides whether it refuses, warns or needs none (D141 Q9).
#[derive(Debug, Clone, PartialEq)]
pub struct TransportComponent {
    pub name: String,
    /// kg/mol.
    pub molar_mass: f64,
    /// K, Pa.
    pub tc: f64,
    pub pc: f64,
    pub omega: f64,
    /// m3/mol.
    pub vc: Option<f64>,
    /// C m.
    pub dipole: Option<f64>,
    /// Chung association factor kappa (D141 Q9).
    pub chung_kappa: Option<f64>,
}

impl TransportComponent {
    pub fn from_compound(c: &fs_components::Compound) -> Self {
        Self {
            name: c.name.to_string(),
            molar_mass: c.molar_mass.value,
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            vc: c.vc.map(|v| v.value),
            dipole: c.dipole.map(|v| v.value),
            chung_kappa: c.chung_kappa.map(|v| v.value),
        }
    }
}

/// One phase at its state: what a viscosity method takes (12A.1). The density is the reported phase density
/// (D141 Q4: COSTALD liquid by default, EOS vapour).
#[derive(Debug, Clone, Copy)]
pub struct PhaseState<'a> {
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    /// Mole fractions, in the order of `components`.
    pub x: &'a [f64],
    pub components: &'a [TransportComponent],
    /// Reported phase density, kg/m3, and the phase molar mass, kg/mol.
    pub density: f64,
    pub molar_mass: f64,
}

impl PhaseState<'_> {
    /// Molar density, mol/m3, from the reported density.
    pub fn molar_density(&self) -> f64 {
        self.density / self.molar_mass
    }
}

/// A computed transport value with its warnings (outside a validity range, a defaulted datum; D141 Q9, Q10).
#[derive(Debug, Clone, PartialEq)]
pub struct Transported {
    pub value: f64,
    pub warnings: Vec<String>,
}

/// Why a transport value is not given.
#[derive(Debug, Clone, PartialEq)]
pub enum TransportError {
    NotBuilt(NotBuilt),
    /// A compound lacks a datum the method needs (never a silent zero, 12A.1).
    MissingData {
        method: &'static str,
        compound: String,
        item: &'static str,
    },
    /// The state is outside what the method can evaluate at all (not a range warning).
    Refused(String),
}

impl TransportError {
    /// Reason text for the contract.
    pub fn text(&self) -> String {
        match self {
            Self::NotBuilt(nb) => nb.text(),
            Self::MissingData { method, compound, item } => format!("{method}: {compound} has no {item}"),
            Self::Refused(t) => t.clone(),
        }
    }
}

impl From<NotBuilt> for TransportError {
    fn from(nb: NotBuilt) -> Self {
        Self::NotBuilt(nb)
    }
}

/// Viscosity, Pa s, of one phase by the selected method. M5-1 owns the vapour arms, M5-2 the liquid arms.
pub fn viscosity(cfg: &TransportConfig, kind: PhaseKind, _state: &PhaseState) -> Result<Transported, TransportError> {
    Err(match kind {
        PhaseKind::Vapour => match cfg.vapour_viscosity {
            VapourViscosity::Chung => NotBuilt {
                method: "vapour viscosity (Chung)",
                task: "M5-1",
            },
            VapourViscosity::LeeGonzalezEakin => NotBuilt {
                method: "vapour viscosity (Lee-Gonzalez-Eakin)",
                task: "M5-1",
            },
        },
        PhaseKind::Liquid => match cfg.liquid_viscosity {
            LiquidViscosity::PedersenCs => NotBuilt {
                method: "liquid viscosity (Pedersen corresponding states)",
                task: "M5-2",
            },
            LiquidViscosity::Lbc => NotBuilt {
                method: "liquid viscosity (Lohrenz-Bray-Clark)",
                task: "M5-2",
            },
        },
    }
    .into())
}

/// Thermal conductivity, W/(m K), of one phase by the selected method. Not built (M5-3).
pub fn thermal_conductivity(cfg: &TransportConfig, _kind: PhaseKind) -> Result<f64, NotBuilt> {
    match cfg.thermal_conductivity {
        Conductivity::Chung => Err(NotBuilt {
            method: "thermal conductivity (Chung)",
            task: "M5-3",
        }),
    }
}

/// Surface tension, N/m, of a liquid phase against the vapour. Not built (M5-4).
pub fn surface_tension(cfg: &TransportConfig) -> Result<f64, NotBuilt> {
    match cfg.surface_tension {
        SurfaceTension::MacleodSugden => Err(NotBuilt {
            method: "surface tension (Macleod-Sugden, Weinaug-Katz mixing)",
            task: "M5-4",
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_the_d141_methods() {
        let c = TransportConfig::default();
        assert_eq!(c.vapour_viscosity, VapourViscosity::Chung);
        assert_eq!(c.liquid_viscosity, LiquidViscosity::PedersenCs);
        assert_eq!(c.thermal_conductivity, Conductivity::Chung);
        assert_eq!(c.surface_tension, SurfaceTension::MacleodSugden);
    }

    fn methane() -> Vec<TransportComponent> {
        vec![TransportComponent {
            name: "methane".into(),
            molar_mass: 0.016_043,
            tc: 190.56,
            pc: 4.599e6,
            omega: 0.011,
            vc: Some(9.86e-5),
            dipole: None,
            chung_kappa: None,
        }]
    }

    #[test]
    fn every_method_reports_not_built() {
        let comps = methane();
        let st = PhaseState {
            t: 300.0,
            p: 1e5,
            x: &[1.0],
            components: &comps,
            density: 0.65,
            molar_mass: 0.016_043,
        };
        for v in [VapourViscosity::Chung, VapourViscosity::LeeGonzalezEakin] {
            let c = TransportConfig {
                vapour_viscosity: v,
                ..Default::default()
            };
            assert!(
                viscosity(&c, PhaseKind::Vapour, &st)
                    .unwrap_err()
                    .text()
                    .contains("not built")
            );
        }
        for l in [LiquidViscosity::PedersenCs, LiquidViscosity::Lbc] {
            let c = TransportConfig {
                liquid_viscosity: l,
                ..Default::default()
            };
            assert!(
                viscosity(&c, PhaseKind::Liquid, &st)
                    .unwrap_err()
                    .text()
                    .contains("not built")
            );
        }
        let c = TransportConfig::default();
        for k in [PhaseKind::Vapour, PhaseKind::Liquid] {
            assert!(thermal_conductivity(&c, k).unwrap_err().text().contains("M5-3"));
        }
        assert!(surface_tension(&c).unwrap_err().text().contains("M5-4"));
    }
}
