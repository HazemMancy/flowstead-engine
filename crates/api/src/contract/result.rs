//! The answer of a solve (docs/M6-DESIGN.md 4.4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum SolveStatus {
    Converged,
    Failed,
    Invalid,
    Timeout,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ObjectStatus {
    Solved,
    Error,
    NotSolved,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MessageLevel {
    Info,
    Warning,
    Error,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SolverMessage {
    pub level: MessageLevel,
    pub text: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub object_id: Option<String>,
}

/// Why a property key has no number (D20). A closed list.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub enum ReasonCode {
    /// Z is reported for a vapour phase only.
    ZVapourOnly,
    /// A single-phase property asked of a stream with more than one phase.
    SinglePhaseProperty,
    /// Not a finite number at this state.
    NotFinite,
    /// Not calculated by this build yet (the text names the milestone).
    NotImplemented,
    /// Not calculated: a compound of the stream lacks a class A property this value needs (the text names the
    /// compound and the property; D81).
    MissingData,
    /// Not calculated: free-water mode takes the aqueous phase as pure water, so its dissolved gas is not computed
    /// (D93, D105).
    FreeWater,
    /// No water dew point: the stream has no water, or water is not a compound of the flowsheet (D113).
    NoWater,
    /// The water dew-point solver refused or found no root; the text is the engine's reason (D113).
    WaterDewFailed,
    /// The property does not apply to this phase as it stands, e.g. a liquid's surface tension when the stream has
    /// no vapour phase (D145, amending D142 Q-C).
    NotApplicable,
    /// The method or release refuses the state: outside its stated range (D141 Q10); the text names the bound
    /// (D145, amending D142 Q-C).
    OutOfRange,
    /// The stream or phase has no flow and no state (docs/M6-DESIGN.md 5.5; task M6-1B).
    NoFlow,
    /// An optional input is absent; the text names it (D191).
    NotSpecified,
    /// The request did not ask for it (`saturationFor`; D191).
    NotRequested,
    /// In a loop that did not converge (docs/M6-DESIGN.md 11.8; task M6-7).
    NotConverged,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct Reason {
    pub code: ReasonCode,
    pub text: String,
}

#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
pub struct PhaseResult {
    #[serde(default)]
    pub properties: BTreeMap<String, f64>,
    /// Mole fractions by compound name, as the request spelled it.
    #[serde(default)]
    pub composition: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub reasons: BTreeMap<String, Reason>,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct ObjectResult {
    pub status: ObjectStatus,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    #[serde(default)]
    pub properties: BTreeMap<String, f64>,
    /// Material streams only: "overall", "vapour", "liquid1", "liquid2", "liquid3"; absent phases omitted. liquid2 is
    /// the aqueous liquid, always (D91, D108): the free-water phase, or a liquid above 0.5 water, with any number of
    /// liquids; liquid1 the hydrocarbon-rich liquid, absent when there is none; with three liquids, liquid1 and liquid3
    /// are the other two by density, the lighter liquid1 (D101).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phases: Option<BTreeMap<String, PhaseResult>>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub reasons: BTreeMap<String, Reason>,
    /// Material streams, when the flowsheet's `waterDew` is true (D113).
    #[serde(default, rename = "waterDew", skip_serializing_if = "Option::is_none")]
    pub water_dew: Option<WaterDewBlock>,
    /// Text results by key, e.g. a pipe's `flowRegime` (task M6-6).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub texts: BTreeMap<String, String>,
    /// Profiles along a unit, SI, each list of a unit as long as the others (tasks M6-5, M6-6).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub profiles: BTreeMap<String, Vec<f64>>,
    /// Engine addition: an object of a loop that did not converge, as the last pass left it (docs/M6-DESIGN.md 11.8; task
    /// M6-7). Not a result.
    #[serde(default, rename = "lastPass", skip_serializing_if = "Option::is_none")]
    pub last_pass: Option<LastPass>,
}

impl ObjectResult {
    /// A result with nothing in it yet.
    pub(crate) fn new(status: ObjectStatus) -> Self {
        Self {
            status,
            error: None,
            properties: BTreeMap::new(),
            phases: None,
            reasons: BTreeMap::new(),
            water_dew: None,
            texts: BTreeMap::new(),
            profiles: BTreeMap::new(),
            last_pass: None,
        }
    }
}

/// Numbers of the last pass of a loop that did not converge.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
pub struct LastPass {
    #[serde(default)]
    pub properties: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phases: Option<BTreeMap<String, PhaseResult>>,
}

/// What a water dew point or content is against (D95): liquid water (B1; metastable subcooled liquid below 0 C) or
/// ice Ih (B2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum DewBasis {
    Liquid,
    Ice,
}

/// The gas a water content's standard volume is of (D112).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ContentBasis {
    WetGas,
    DryGas,
}

/// A named standard reference condition (K, Pa).
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct StandardReference {
    pub name: String,
    pub temperature: f64,
    pub pressure: f64,
}

/// One water dew or frost point (K, Pa), with the engine's notes.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct WaterDewPoint {
    pub basis: DewBasis,
    pub temperature: f64,
    pub pressure: f64,
    #[serde(default)]
    pub notes: Vec<String>,
}

/// A saturated water content: mole fraction, mg/Sm3, lb/MMscf (engine units, D113) and mg/Nm3 (D121), each with its reference.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct WaterContent {
    pub basis: DewBasis,
    pub mole_fraction: f64,
    pub content_basis: ContentBasis,
    pub mg_per_sm3: f64,
    pub mg_reference: StandardReference,
    pub lb_per_mmscf: f64,
    pub lb_reference: StandardReference,
    pub mg_per_nm3: f64,
    pub nm_reference: StandardReference,
    #[serde(default)]
    pub notes: Vec<String>,
}

/// A stream's water dew point and saturated water content (D113). `dewPoint`: dew T at the stream's pressure;
/// `dewPressure`: dew P at the stream's temperature; `content`: the saturated content of the stream's dry gas at its
/// T and P. The ice members only below 0 C (D95 B2); where the engine found no frost point, the liquid member's notes
/// say why. A liquid member with no number has an entry in `reasons`.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct WaterDewBlock {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dew_point: Option<WaterDewPoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frost_point: Option<WaterDewPoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dew_pressure: Option<WaterDewPoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frost_pressure: Option<WaterDewPoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub content: Option<WaterContent>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ice_content: Option<WaterContent>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub reasons: BTreeMap<String, Reason>,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SolveResult {
    pub status: SolveStatus,
    /// Always 0: wall-clock time would make results differ between runs (ARCHITECTURE 8).
    pub elapsed_ms: i64,
    /// Passes of the last converged solve of the recycles (task M6-7); omitted without one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub iterations: Option<u32>,
    pub engine_version: String,
    /// Non-nullable in the app's model; always empty (ARCHITECTURE 6).
    pub dwsim_version: String,
    pub messages: Vec<SolverMessage>,
    pub objects: BTreeMap<String, ObjectResult>,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct EngineError {
    pub code: String,
    pub message: String,
}
