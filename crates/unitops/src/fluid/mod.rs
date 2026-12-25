//! The one interface through which a unit sees its fluid (docs/M6-DESIGN.md 3.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! A unit never sees an equation of state or IF97. It multiplies [`crate::stream::Flow::amount`] by a value of the state, so the same
//! code works per mole and per kilogram. Later packages (CPA, GERG-2008, Lee-Kesler-Plocker) come below [`eos::EosFluid`], not beside it
//! (docs/PACKAGES-DESIGN.md 2).

pub mod blackoil;
pub mod eos;
mod eos_transport;
pub mod saturation;
pub mod steam;

use crate::notice::{Notice, Reason, ReasonCode};
use crate::stream::PhaseKey;
use fs_flash::FlashError;
use fs_thermo::if97::{self, If97Error};
use fs_thermo::{PhaseProps, Prop, ReasonCode as ThermoReason};
use std::fmt;

/// What one unit of amount is: J, m3 and entropy are per that unit. Equations of state: mole. IF97 and black oil: kilogram.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AmountBasis {
    Mole,
    Mass,
}

/// What fixes a state: K, Pa, vapour fraction on the mole basis, enthalpy and entropy per unit of amount.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StateSpec {
    Pt { p: f64, t: f64 },
    PVf { p: f64, vf: f64 },
    TVf { t: f64, vf: f64 },
    Ph { p: f64, h: f64 },
    Ps { p: f64, s: f64 },
}

/// A warm start. It may shorten the path of a flash and move its last bits, so the reported pass of a flowsheet uses none from an
/// earlier pass (docs/M6-DESIGN.md 12.3).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Hint {
    pub t: Option<f64>,
    pub k: Option<Vec<f64>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Capabilities {
    pub energy: bool,
    pub entropy: bool,
    pub composition: bool,
    pub bubble_point: bool,
}

/// A property a unit asks for: never a bare number (docs/M6-DESIGN.md 12.1).
#[derive(Debug, Clone, PartialEq)]
pub enum Needed {
    Value { value: f64, notices: Vec<Notice> },
    Refused { reason: Reason, notices: Vec<Notice> },
}

impl Needed {
    pub(crate) fn refused(code: ReasonCode, text: impl Into<String>) -> Self {
        Self::Refused {
            reason: Reason::new(code, text),
            notices: Vec::new(),
        }
    }

    pub(crate) fn plain(value: f64) -> Self {
        Self::Value {
            value,
            notices: Vec::new(),
        }
    }

    pub fn notices(&self) -> &[Notice] {
        match self {
            Self::Value { notices, .. } | Self::Refused { notices, .. } => notices,
        }
    }

    pub(crate) fn with_first(self, first: Option<Notice>) -> Self {
        let join = |notices: Vec<Notice>| first.into_iter().chain(notices).collect();
        match self {
            Self::Value { value, notices } => Self::Value {
                value,
                notices: join(notices),
            },
            Self::Refused { reason, notices } => Self::Refused {
                reason,
                notices: join(notices),
            },
        }
    }

    pub fn value(&self) -> Result<f64, &Reason> {
        match self {
            Self::Value { value, .. } => Ok(*value),
            Self::Refused { reason, .. } => Err(reason),
        }
    }
}

/// The three transport properties of one phase. `viscosity` is `None` where the methods give neither a value nor a reason.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseTransport {
    pub viscosity: Option<Needed>,
    pub conductivity: Needed,
    pub surface_tension: Needed,
}

/// All transport properties of a stream at once, for its report, with every message once and in the order of the calculation.
#[derive(Debug, Clone, PartialEq)]
pub struct StreamTransport {
    pub phases: Vec<PhaseTransport>,
    pub notices: Vec<Notice>,
}

/// The properties of a phase, by the kind of model they come from.
#[derive(Debug, Clone, PartialEq)]
pub enum PhaseData {
    /// Per mole. The energy values are NaN when the state's `h` is a reason.
    Eos(Box<PhaseProps>),
    /// Per kilogram.
    Steam(if97::Props),
}

impl PhaseData {
    /// Enthalpy per unit of amount.
    pub fn h(&self) -> f64 {
        match self {
            Self::Eos(p) => p.h,
            Self::Steam(p) => p.h,
        }
    }

    pub fn s(&self) -> f64 {
        match self {
            Self::Eos(p) => p.s,
            Self::Steam(p) => p.s,
        }
    }

    pub fn cp(&self) -> f64 {
        match self {
            Self::Eos(p) => p.cp,
            Self::Steam(p) => p.cp,
        }
    }

    pub fn cv(&self) -> f64 {
        match self {
            Self::Eos(p) => p.cv,
            Self::Steam(p) => p.cv,
        }
    }

    /// The reported volume, m3 per unit of amount.
    pub fn v(&self) -> f64 {
        match self {
            Self::Eos(p) => p.molar_volume,
            Self::Steam(p) => p.v,
        }
    }

    /// kg/m3.
    pub fn density(&self) -> f64 {
        match self {
            Self::Eos(p) => p.density,
            Self::Steam(p) => p.density(),
        }
    }

    /// kg/mol.
    pub fn molar_mass(&self) -> f64 {
        match self {
            Self::Eos(p) => p.molar_mass,
            Self::Steam(_) => steam::MW,
        }
    }

    /// Z, reported for a vapour only.
    pub fn compressibility(&self, key: PhaseKey) -> Prop<f64> {
        match self {
            Self::Eos(p) => p.z.clone(),
            Self::Steam(p) if key == PhaseKey::Vapour => Prop::Value(p.p * p.v / (if97::R * p.t)),
            Self::Steam(_) => Prop::NotApplicable {
                code: ThermoReason::ZVapourOnly,
            },
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct FluidPhase {
    pub key: PhaseKey,
    /// Of the state's amount.
    pub fraction: f64,
    /// On the amount basis, as `FluidState::z`.
    pub x: Vec<f64>,
    pub data: PhaseData,
}

/// One equilibrium state, per unit of amount.
#[derive(Debug, Clone, PartialEq)]
pub struct FluidState {
    pub t: f64,
    pub p: f64,
    pub z: Vec<f64>,
    pub vapour_fraction: f64,
    /// Overall enthalpy, entropy and phase-weighted heat capacity; or why there is none: a compound without data (D81), black oil.
    pub h: Result<f64, Reason>,
    pub s: Result<f64, Reason>,
    pub cp: Result<f64, Reason>,
    /// The reported volume.
    pub v: f64,
    pub density: f64,
    pub molar_mass: f64,
    pub compressibility: Prop<f64>,
    pub phases: Vec<FluidPhase>,
    /// The phase taken as pure water by the free-water mode (D105).
    pub free_water: Option<usize>,
    pub notices: Vec<Notice>,
}

impl FluidState {
    pub fn phase(&self, key: PhaseKey) -> Option<&FluidPhase> {
        self.phases.iter().find(|p| p.key == key)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum FluidError {
    /// `what`: the calculation, as the user reads it ("PH flash"). `notices`: what was found on the way.
    Flash {
        what: &'static str,
        error: FlashError,
        notices: Vec<Notice>,
    },
    If97(If97Error),
    /// The fluid cannot be asked this.
    Input(String),
    /// The state has no enthalpy.
    NoEnergy(Reason),
    NotAvailable(Reason),
}

impl FluidError {
    pub fn notices(&self) -> &[Notice] {
        match self {
            Self::Flash { notices, .. } => notices,
            _ => &[],
        }
    }
}

impl fmt::Display for FluidError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Flash { what, error, .. } => write!(f, "{what}: {error}"),
            Self::If97(e) => write!(f, "IAPWS-IF97: {e}"),
            Self::Input(t) => f.write_str(t),
            Self::NoEnergy(r) => write!(f, "energy balance refused: {r}"),
            Self::NotAvailable(r) => write!(f, "{r}"),
        }
    }
}

pub trait Fluid: Send + Sync + fmt::Debug {
    fn name(&self) -> &str;
    fn basis(&self) -> AmountBasis;
    fn n_components(&self) -> usize;
    /// As the request spelled it.
    fn component(&self, i: usize) -> &str;
    /// kg/mol.
    fn molar_mass(&self, i: usize) -> f64;
    fn capabilities(&self) -> Capabilities;
    /// `z`: fractions on the amount basis.
    fn flash(&self, spec: StateSpec, z: &[f64], hint: Option<&Hint>) -> Result<FluidState, FluidError>;
    /// Some phases of `s` as a stream of their own: the same T, P, compositions and properties, without a new flash.
    fn phase_as_state(&self, s: &FluidState, phases: &[usize]) -> Result<FluidState, FluidError>;
    /// Bubble pressure at `t`, for NPSH and valve sizing only.
    fn bubble_pressure(&self, t: f64, z: &[f64]) -> Result<f64, FluidError>;
    /// Enthalpy to subtract from a tear stream: the ideal gas at 298.15 K, on the fluid's own basis; 0 for IF97.
    fn reference_enthalpy(&self, z: &[f64]) -> Result<f64, FluidError>;
    /// Pa.
    fn critical_pressure(&self, i: usize) -> Option<f64>;
    /// Cp0 / Cv0 of the ideal gas at `t`.
    fn ideal_gas_gamma(&self, t: f64, z: &[f64]) -> Result<f64, FluidError>;
    /// Temperatures at which the enthalpy of the model jumps without a change of phase. There a state with a given enthalpy may not exist.
    fn enthalpy_switches(&self, _z: &[f64]) -> Vec<f64> {
        Vec::new()
    }
    /// Pa s.
    fn viscosity(&self, s: &FluidState, phase: usize) -> Needed;
    /// W/(m K).
    fn conductivity(&self, s: &FluidState, phase: usize) -> Needed;
    /// N/m, against the phase the phase stands against in `s`.
    fn surface_tension(&self, s: &FluidState, phase: usize) -> Needed;
}

/// The phases `which` of `s`, checked, and the sum of their fractions.
fn chosen(s: &FluidState, which: &[usize]) -> Result<f64, FluidError> {
    let twice = which.iter().enumerate().any(|(i, k)| which[..i].contains(k));
    if which.is_empty() || twice || which.iter().any(|&k| k >= s.phases.len()) {
        return Err(FluidError::Input(format!(
            "phases {which:?} asked of a state with {} phases",
            s.phases.len()
        )));
    }
    let sum: f64 = which.iter().map(|&k| s.phases[k].fraction).sum();
    if sum > 0.0 {
        Ok(sum)
    } else {
        Err(FluidError::Input(
            "a stream cannot be made of phases of zero amount".into(),
        ))
    }
}
