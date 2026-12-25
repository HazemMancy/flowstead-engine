//! What every unit operation is to the solver (docs/M6-DESIGN.md 3.3, 5).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::fluid::{Fluid, FluidError, Hint};
use crate::notice::{Notice, Reason};
use crate::spec::{SpecError, SpecSet};
use crate::stream::{PhaseKey, StreamState};
use std::collections::BTreeMap;
use std::fmt;

/// The object types of the contract.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ObjectKind {
    MaterialStream,
    EnergyStream,
    Heater,
    Cooler,
    HeatExchanger,
    AirCooler,
    Pump,
    Compressor,
    Expander,
    Valve,
    PipeSegment,
    OrificePlate,
    ReliefValve,
    Mixer,
    Splitter,
    ComponentSplitter,
    Separator,
    ThreePhaseSeparator,
    Tank,
    Recycle,
    EnergyRecycle,
    Adjust,
    Set,
    Controller,
    /// Solids, columns, reactors, and a type nobody knows.
    Other,
}

impl ObjectKind {
    /// By the contract's name.
    pub fn of(name: &str) -> Self {
        match name {
            "material_stream" => Self::MaterialStream,
            "energy_stream" => Self::EnergyStream,
            "heater" => Self::Heater,
            "cooler" => Self::Cooler,
            "heat_exchanger" => Self::HeatExchanger,
            "air_cooler" => Self::AirCooler,
            "pump" => Self::Pump,
            "compressor" => Self::Compressor,
            "expander" => Self::Expander,
            "valve" => Self::Valve,
            "pipe_segment" => Self::PipeSegment,
            "orifice_plate" => Self::OrificePlate,
            "relief_valve" => Self::ReliefValve,
            "mixer" => Self::Mixer,
            "splitter" => Self::Splitter,
            "component_splitter" => Self::ComponentSplitter,
            "separator" => Self::Separator,
            "three_phase_separator" => Self::ThreePhaseSeparator,
            "tank" => Self::Tank,
            "recycle" => Self::Recycle,
            "energy_recycle" => Self::EnergyRecycle,
            "adjust" => Self::Adjust,
            "set" => Self::Set,
            "controller" => Self::Controller,
            _ => Self::Other,
        }
    }

    pub fn is_stream(self) -> bool {
        matches!(self, Self::MaterialStream | Self::EnergyStream)
    }

    /// Set, Adjust and controller refer to other objects; they stand in no flow path.
    pub fn is_logic(self) -> bool {
        matches!(self, Self::Adjust | Self::Set | Self::Controller)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Inlet,
    Outlet,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PortKind {
    Material,
    Energy,
}

/// A port, numbered as the app numbers it (docs/M6-DESIGN.md 5.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Port {
    pub index: u8,
    pub side: Side,
    pub kind: PortKind,
    pub required: bool,
    pub label: &'static str,
    /// Any higher number is a port of the same kind (the mixer's inlets).
    pub and_more: bool,
}

impl Port {
    const fn new(index: u8, side: Side, kind: PortKind, label: &'static str) -> Self {
        Self {
            index,
            side,
            kind,
            required: matches!(kind, PortKind::Material),
            label,
            and_more: false,
        }
    }

    pub const fn inlet(index: u8, label: &'static str) -> Self {
        Self::new(index, Side::Inlet, PortKind::Material, label)
    }

    pub const fn outlet(index: u8, label: &'static str) -> Self {
        Self::new(index, Side::Outlet, PortKind::Material, label)
    }

    pub const fn energy_in(index: u8, label: &'static str) -> Self {
        Self::new(index, Side::Inlet, PortKind::Energy, label)
    }

    pub const fn energy_out(index: u8, label: &'static str) -> Self {
        Self::new(index, Side::Outlet, PortKind::Energy, label)
    }

    #[must_use]
    pub const fn optional(mut self) -> Self {
        self.required = false;
        self
    }

    #[must_use]
    pub const fn and_more(mut self) -> Self {
        self.and_more = true;
        self
    }
}

/// The port of a list with this side and number.
pub fn find_port(ports: &[Port], side: Side, index: i32) -> Option<&Port> {
    ports.iter().find(|p| {
        let own = i32::from(p.index);
        p.side == side && (own == index || (p.and_more && index > own))
    })
}

/// A pump's or compressor's curve as the request gives it (docs/M6-DESIGN.md 8.4). m3/s at the inlet, m, rpm.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CurveDef {
    pub points: Vec<CurvePointDef>,
    pub speed: Option<f64>,
    pub speed_lines: Vec<(f64, Vec<CurvePointDef>)>,
    pub operating_speed: Option<f64>,
    pub fit: Option<String>,
    pub order: Option<i64>,
    pub path: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurvePointDef {
    pub flow: f64,
    pub head: f64,
    pub efficiency: Option<f64>,
    pub npshr: Option<f64>,
}

/// A run of pipe or a fitting as the request gives it (docs/M6-DESIGN.md 10.2). m.
#[derive(Debug, Clone, PartialEq)]
pub struct PipeSectionDef {
    pub fitting: Option<String>,
    pub length: Option<f64>,
    pub elevation_change: Option<f64>,
    pub count: i64,
    pub inner_diameter: Option<f64>,
    pub outer_diameter: Option<f64>,
    pub roughness: Option<f64>,
    pub increments: Option<i64>,
    pub k: Option<f64>,
}

/// Everything the request says about one unit.
#[derive(Debug, Clone, PartialEq)]
pub struct UnitDef {
    pub id: String,
    pub kind: ObjectKind,
    pub specs: SpecSet,
    pub refs: BTreeMap<String, String>,
    pub curve: Option<CurveDef>,
    pub pipe_sections: Vec<PipeSectionDef>,
}

/// Whether the pass is one of a loop's or the one that is reported (docs/M6-DESIGN.md 11.5).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Pass {
    Iterating,
    Final,
}

/// Starting values a unit keeps from one pass of a loop to the next.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct UnitHint {
    pub states: Vec<Hint>,
}

#[derive(Debug)]
pub struct UnitInput<'a> {
    pub fluid: &'a dyn Fluid,
    /// By position in the list of the unit's material inlets, in the order of their port numbers.
    pub inlets: &'a [Option<&'a StreamState>],
    /// W, by position in the list of its energy inlets.
    pub energy_in: &'a [Option<f64>],
    pub hint: &'a mut UnitHint,
    pub p_atm: f64,
    pub pass: Pass,
}

/// A value outside a unit's limits, answered from the nearest point inside while a loop iterates.
#[derive(Debug, Clone, PartialEq)]
pub struct Provisional {
    pub limit: &'static str,
    pub value: f64,
    pub bound: f64,
}

/// Energy a unit exchanges beside the enthalpy of its streams, W (docs/M6-DESIGN.md 5.3).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct EnergyTerms {
    /// Q, added to the fluid.
    pub heat: f64,
    /// W, done on the fluid.
    pub work: f64,
    /// Rise of the fluid's kinetic and potential energy (the pipe's).
    pub mechanical: f64,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct UnitOutput {
    pub outlets: Vec<Option<StreamState>>,
    pub energy_out: Vec<Option<f64>>,
    pub energy: EnergyTerms,
    pub notices: Vec<Notice>,
    /// Empty in the final pass.
    pub provisional: Vec<Provisional>,
}

/// A unit's own results: every key of [`UnitOp::keys`] has a number or a reason (D20).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Report {
    pub values: BTreeMap<&'static str, f64>,
    pub reasons: BTreeMap<&'static str, Reason>,
    pub texts: BTreeMap<&'static str, String>,
    pub profiles: BTreeMap<&'static str, Vec<f64>>,
    pub notices: Vec<Notice>,
}

/// Which ports have a stream, by position as in [`UnitInput`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Connected {
    pub inlets: Vec<bool>,
    pub outlets: Vec<bool>,
}

pub trait UnitOp: Send + Sync + fmt::Debug {
    /// The keys of its results.
    fn keys(&self) -> &'static [&'static str];

    /// Its specifications against its connections, before anything is solved.
    fn check(&self, _connected: &Connected, _fluid: &dyn Fluid) -> Result<Vec<Notice>, SpecError> {
        Ok(Vec::new())
    }

    /// The outlets only. Called in every pass of a recycle.
    fn solve(&self, i: &mut UnitInput) -> Result<UnitOutput, UnitError>;

    /// Results that no other unit needs. Called once, after convergence.
    fn report(&self, i: &UnitInput, o: &UnitOutput) -> Report;

    /// What a Set, an Adjust or a backward specification may change.
    fn specs_mut(&mut self) -> &mut SpecSet;
}

#[derive(Debug, Clone, PartialEq)]
pub enum UnitError {
    Spec(SpecError),
    Fluid(FluidError),
    Infeasible(String),
    PropertyRefused {
        property: &'static str,
        phase: PhaseKey,
        reason: Reason,
    },
    NotConverged {
        what: &'static str,
        iterations: u32,
        residual: f64,
    },
    /// The task that brings the unit.
    NotBuilt(&'static str),
    /// A unit broke its own balance: a fault of this engine, never a result.
    Balance(String),
}

impl fmt::Display for UnitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Spec(e) => write!(f, "{e}"),
            Self::Fluid(e) => write!(f, "{e}"),
            Self::Infeasible(t) => f.write_str(t),
            Self::PropertyRefused {
                property,
                phase,
                reason,
            } => write!(
                f,
                "{property} of the {phase} phase is needed and not available: {reason}"
            ),
            Self::NotConverged {
                what,
                iterations,
                residual,
            } => write!(
                f,
                "{what} did not converge in {iterations} iterations (last residual {residual:e})"
            ),
            Self::NotBuilt(task) => write!(f, "not built yet; arrives with task {task}"),
            Self::Balance(t) => write!(f, "internal error: {t}"),
        }
    }
}

impl From<FluidError> for UnitError {
    fn from(e: FluidError) -> Self {
        Self::Fluid(e)
    }
}

impl From<SpecError> for UnitError {
    fn from(e: SpecError) -> Self {
        Self::Spec(e)
    }
}
