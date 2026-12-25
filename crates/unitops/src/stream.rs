//! A material stream as the units pass it on (docs/M6-DESIGN.md 3.2, 5.5).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::fluid::{AmountBasis, Fluid, FluidState, StateSpec};
use std::fmt;

/// A phase by the contract's name. `Liquid2` is the aqueous liquid, or the denser of two hydrocarbon liquids (D91, D101, D108).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum PhaseKey {
    Vapour,
    Liquid1,
    Liquid2,
    Liquid3,
}

impl PhaseKey {
    pub fn name(self) -> &'static str {
        match self {
            Self::Vapour => "vapour",
            Self::Liquid1 => "liquid1",
            Self::Liquid2 => "liquid2",
            Self::Liquid3 => "liquid3",
        }
    }
}

impl fmt::Display for PhaseKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A flow in mol/s, and the same in the fluid's own amount per second. Both are kept, because converting back and forth would change
/// last bits; a unit with one inlet and one outlet copies it unchanged.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Flow {
    pub molar: f64,
    pub amount: f64,
}

/// A flow as the user gave it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FlowSpec {
    /// mol/s.
    Molar(f64),
    /// kg/s.
    Mass(f64),
}

impl FlowSpec {
    /// `molar_mass` is that of the calculated state, kg/mol.
    pub fn flow(self, molar_mass: f64, basis: AmountBasis) -> Flow {
        let molar = match self {
            Self::Molar(n) => n,
            Self::Mass(m) => m / molar_mass,
        };
        let amount = match basis {
            AmountBasis::Mole => molar,
            AmountBasis::Mass => molar * molar_mass,
        };
        Flow { molar, amount }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum StreamState {
    /// A state; `flow` is `None` for a stream specified without one. A flow of zero keeps its state.
    Flowing { flow: Option<Flow>, state: Box<FluidState> },
    /// No flow and no state: only a temperature and a pressure.
    Empty { t: f64, p: f64 },
}

impl StreamState {
    pub fn new(flow: Option<Flow>, state: FluidState) -> Self {
        Self::Flowing {
            flow,
            state: Box::new(state),
        }
    }

    pub fn state(&self) -> Option<&FluidState> {
        match self {
            Self::Flowing { state, .. } => Some(state),
            Self::Empty { .. } => None,
        }
    }

    pub fn flow(&self) -> Option<Flow> {
        match self {
            Self::Flowing { flow, .. } => *flow,
            Self::Empty { .. } => Some(Flow {
                molar: 0.0,
                amount: 0.0,
            }),
        }
    }

    pub fn t(&self) -> f64 {
        match self {
            Self::Flowing { state, .. } => state.t,
            Self::Empty { t, .. } => *t,
        }
    }

    pub fn p(&self) -> f64 {
        match self {
            Self::Flowing { state, .. } => state.p,
            Self::Empty { p, .. } => *p,
        }
    }
}

/// A stream nothing feeds, as the request specifies it.
#[derive(Debug, Clone, PartialEq)]
pub struct Feed {
    pub z: Vec<f64>,
    pub spec: StateSpec,
    pub flow: Option<FlowSpec>,
}

impl Feed {
    pub fn solve(&self, fluid: &dyn Fluid) -> Result<StreamState, crate::fluid::FluidError> {
        let state = fluid.flash(self.spec, &self.z, None)?;
        let flow = self.flow.map(|f| f.flow(state.molar_mass, fluid.basis()));
        Ok(StreamState::new(flow, state))
    }
}
