//! Phase equilibrium.
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Design: docs/ARCHITECTURE.md section 4.5, docs/THERMO-DESIGN.md sections 7 to 10. Built so far: phase
//! stability analysis ([`stability`], task M3-2).

pub mod stability;

pub use stability::{
    StabilityAnalysis, StabilityOptions, StabilityVerdict, TrialOutcome, TrialReport, TrialStart, UnstableTrial,
    stability, tm, wilson_ln_k,
};

use core::fmt;
use fs_numerics::NumericsError;
use fs_thermo::ThermoError;

/// Why a phase-equilibrium calculation was refused or failed.
#[derive(Debug, Clone, PartialEq)]
pub enum FlashError {
    /// An input outside its domain (composition of the wrong length, negative or not finite, all zero, ...).
    InvalidInput { what: &'static str, value: f64 },
    /// The thermodynamic model refused a state.
    Thermo(ThermoError),
    /// A linear-algebra step failed (not expected: reported, never hidden).
    Numerics(NumericsError),
}

impl fmt::Display for FlashError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput { what, value } => write!(f, "invalid {what}: {value}"),
            Self::Thermo(e) => write!(f, "{e}"),
            Self::Numerics(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for FlashError {}

impl From<ThermoError> for FlashError {
    fn from(e: ThermoError) -> Self {
        Self::Thermo(e)
    }
}

impl From<NumericsError> for FlashError {
    fn from(e: NumericsError) -> Self {
        Self::Numerics(e)
    }
}
