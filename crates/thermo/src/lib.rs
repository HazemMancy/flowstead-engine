//! Thermodynamic models for Flowstead Engine.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md section 4.4, docs/THERMO-DESIGN.md. Milestone 1 provides the ideal gas
//! ([`ideal`], task M1-6); milestone 2 the cubic equations of state ([`cubic`], task M2-1 onwards).

pub mod characterised;
pub mod cpa;
pub mod cubic;
pub mod dense;
pub mod density;
pub mod gerg;
pub mod helmholtz;
pub mod ideal;
pub mod if97;
pub mod kij;
pub mod label;
pub mod lkp;
pub mod model;
pub mod phase;
pub mod pseudo_density;

pub use cubic::{
    CubicConstants, CubicEos, CubicState, EosConfig, EosFamily, HYSYS_SQRT_TR_SWITCH, KijMatrix, Mixture,
    PR78_OMEGA_SWITCH, QuantumGas, RootChoice, WaterAlpha, alpha_k1, multiphase_trial_flags, quantum_gas,
};
pub use density::{CostaldConstants, LiquidDensityMethod, RackettConstants, ShiftMethod, VolumeShift};
pub use helmholtz::{Helmholtz, PhaseDerivs, PressureEval};
pub use kij::{
    GlycolGas, HydrocarbonKij, KijEntry, KijSource, KijTable, WaterKij, database_kij, database_kij_with,
    glycol_gas_pair, water_below_standard_reason, water_cpa_listed_reason, water_placeholder_reason,
};
pub use label::{LabelConvention, LabelRule, PhaseLabel, Prop, ReasonCode};
pub use model::{Critical, ThermoModel};
pub use phase::{CubicPackage, Derived, OverallProps, PhaseEval, PhaseProps, Residual, derived, overall};
pub use pseudo_density::{DensityConstants, DensityDatum, PseudoDensity};

use core::fmt;

/// Why a thermodynamic calculation was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum ThermoError {
    /// An input outside its domain (T or P not positive, composition not finite or not summing to 1, ...).
    InvalidInput { what: &'static str, value: f64 },
    /// A compound lacks data the requested calculation needs.
    MissingData { compound: String, property: &'static str },
    /// The literature reference set was asked for, and the compound has only the HYSYS value (an owner
    /// exception allowed on the default HYSYS-parity basis only; D27, D66, D81 ruling A).
    MissingLiterature { compound: String, property: &'static str },
    /// The compound's ideal-gas heat capacity may not be used at this temperature (a strict range, D86, D88).
    OutOfRange { compound: String, t: f64, lo: f64, hi: f64 },
    /// The cubic has no root above B at this state (THERMO-DESIGN 1.5; not expected for A, B > 0).
    NoRoot { t: f64, p: f64 },
}

impl fmt::Display for ThermoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput { what, value } => write!(f, "invalid {what}: {value}"),
            Self::MissingData { compound, property } => write!(f, "{compound} has no {property} in the database"),
            Self::MissingLiterature { compound, property } => write!(
                f,
                "{compound} has no class A {property} in the database for the literature reference set; \
                 available on the default (HYSYS-parity) basis"
            ),
            Self::OutOfRange { compound, t, lo, hi } => write!(
                f,
                "{compound}: the ideal-gas heat capacity is valid from {lo} to {hi} K only (the range of its source, D86, D88); \
                 heat capacity, enthalpy and entropy are refused at {t:.2} K"
            ),
            Self::NoRoot { t, p } => write!(f, "the equation of state has no volume root at {t} K, {p} Pa"),
        }
    }
}

impl std::error::Error for ThermoError {}
