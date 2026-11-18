//! The wire contract: serde types for the part of Flowstead's contract this build answers (ARCHITECTURE 6).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Written from `reference/flowstead/contracts/Model.cs` and `Results.cs` (the specification),
//! `shared/openapi.yaml` and the recorded fixtures. camelCase properties, snake_case enum values, nulls omitted on
//! write, unknown properties ignored on read. Maps are ordered (`BTreeMap`) so a result serialises to the same
//! bytes every time (ARCHITECTURE 8). Only the fields task M3-7 needs are declared; the rest are ignored on read
//! and arrive with the methods that use them.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// A specification value: SI number and the unit the user typed it in (the unit is for display only).
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct Spec {
    pub si: f64,
    #[serde(default)]
    pub unit: String,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SimObject {
    pub id: String,
    #[serde(default)]
    pub tag: String,
    /// snake_case object type, e.g. `material_stream`, `valve`. Kept as text: an unknown type becomes a
    /// per-object error, not a refusal of the whole request.
    #[serde(rename = "type")]
    pub kind: String,
    #[serde(default)]
    pub specs: BTreeMap<String, Spec>,
    /// Overall mole fractions by compound name (material streams).
    #[serde(default)]
    pub composition: BTreeMap<String, f64>,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Connection {
    pub from_object: String,
    #[serde(default)]
    pub from_port: i32,
    pub to_object: String,
    #[serde(default)]
    pub to_port: i32,
}

/// k_ij between compounds `a` and `b` (symmetric), replacing the engine's value for that pair.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BinaryParameter {
    pub a: String,
    pub b: String,
    pub kij: f64,
}

fn one_atm() -> f64 {
    101_325.0
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Flowsheet {
    #[serde(default)]
    pub property_package: Option<String>,
    #[serde(default)]
    pub compounds: Vec<String>,
    #[serde(default = "one_atm")]
    pub atmospheric_pressure_pa: f64,
    #[serde(default)]
    pub objects: Vec<SimObject>,
    #[serde(default)]
    pub connections: Vec<Connection>,
    /// null: the engine's default (COSTALD); "costald"; "eos".
    #[serde(default)]
    pub liquid_density: Option<String>,
    /// null: the engine's default (none); "none".
    #[serde(default)]
    pub volume_shift: Option<String>,
    #[serde(default)]
    pub interaction_parameters: Vec<BinaryParameter>,
    /// null: the engine's default (formation basis); "formation".
    #[serde(default)]
    pub enthalpy_basis: Option<String>,
    /// null: the engine's default (rigorous three-phase flash); "rigorous"; "free_water" (the aqueous phase taken as
    /// pure water, THERMO-DESIGN 9, D93, D105).
    #[serde(default)]
    pub water_handling: Option<String>,
}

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
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SolveResult {
    pub status: SolveStatus,
    /// Always 0: wall-clock time would make results differ between runs (ARCHITECTURE 8).
    pub elapsed_ms: i64,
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
