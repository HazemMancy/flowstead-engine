//! Thermodynamic models for Flowstead Engine.
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Design: docs/ARCHITECTURE.md section 4.4, docs/THERMO-DESIGN.md. Milestone 1 provides the ideal gas
//! ([`ideal`], task M1-6); the cubic equations of state follow in milestone 2.

pub mod ideal;

use core::fmt;

/// Why a thermodynamic calculation was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum ThermoError {
    /// An input outside its domain (T or P not positive, composition not finite or not summing to 1, ...).
    InvalidInput { what: &'static str, value: f64 },
    /// A compound lacks data the requested calculation needs.
    MissingData { compound: String, property: &'static str },
}

impl fmt::Display for ThermoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput { what, value } => write!(f, "invalid {what}: {value}"),
            Self::MissingData { compound, property } => write!(f, "{compound} has no {property} in the database"),
        }
    }
}

impl std::error::Error for ThermoError {}
