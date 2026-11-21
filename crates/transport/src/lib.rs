//! Transport properties: viscosity, thermal conductivity, surface tension.
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Design: docs/ARCHITECTURE.md section 4.6, docs/THERMO-DESIGN.md section 12A; rulings D141, scaffold D142.
//! Scaffolding only (task M5-0b): the method selection and the dispatch exist; no method is built, so every
//! dispatch returns [`NotBuilt`] naming the method and the task that builds it. No equation or constant is here.
//! M5-1 (vapour viscosity), M5-2 (liquid viscosity), M5-3 (conductivity) and M5-4 (surface tension, water) replace
//! the `NotBuilt` arms and add the inputs (T, P, composition, phase properties) their methods need.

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

/// Viscosity, Pa s, of one phase by the selected method. Not built (M5-1, M5-2).
pub fn viscosity(cfg: &TransportConfig, kind: PhaseKind) -> Result<f64, NotBuilt> {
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
    })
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

    #[test]
    fn every_method_reports_not_built() {
        for v in [VapourViscosity::Chung, VapourViscosity::LeeGonzalezEakin] {
            let c = TransportConfig {
                vapour_viscosity: v,
                ..Default::default()
            };
            assert!(
                viscosity(&c, PhaseKind::Vapour)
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
                viscosity(&c, PhaseKind::Liquid)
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
