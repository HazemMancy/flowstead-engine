//! The request of a solve: the flowsheet and everything in it (docs/M6-DESIGN.md 4.2, 4.3).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Each struct keeps what it does not declare in `other`; [`super::unread`] names it to the user. A list or map given as
//! null is empty.

// serde's code for `flatten` names f32; no field here is one.
#![allow(clippy::disallowed_types)]

use super::{Hypothetical, null_is_default};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::BTreeMap;

/// Fields of a request that no struct declares, by name.
pub type Other = BTreeMap<String, Value>;

/// A specification value: SI number and the unit the user typed it in (the unit is for display only).
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
pub struct Spec {
    pub si: f64,
    #[serde(default, deserialize_with = "null_is_default")]
    pub unit: String,
    #[serde(flatten)]
    pub other: Other,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SimObject {
    pub id: String,
    #[serde(default, deserialize_with = "null_is_default")]
    pub tag: String,
    /// snake_case object type, e.g. `material_stream`, `valve`. Kept as text: an unknown type becomes a
    /// per-object error, not a refusal of the whole request.
    #[serde(rename = "type")]
    pub kind: String,
    /// By specification key; the keys of each type are in `contract/keys.rs`.
    #[serde(default, deserialize_with = "null_is_default")]
    pub specs: BTreeMap<String, Spec>,
    /// Overall mole fractions by compound name (material streams).
    #[serde(default, deserialize_with = "null_is_default")]
    pub composition: BTreeMap<String, f64>,
    /// Other objects and method choices, by key (`contract/keys.rs`).
    #[serde(
        default,
        deserialize_with = "null_is_default",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub refs: BTreeMap<String, String>,
    /// Pump and compressor: the performance curve (docs/M6-DESIGN.md 8.4; task M6-4).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curve: Option<PerformanceCurve>,
    /// Pipe segment: straight runs and fittings in flow order (docs/M6-DESIGN.md 10.2; task M6-6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pipe_sections: Option<Vec<PipeSection>>,
    #[serde(flatten)]
    pub other: Other,
}

/// A performance curve at its rated speed. Flow: actual inlet m3/s; head m; speeds rpm.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PerformanceCurve {
    #[serde(default, deserialize_with = "null_is_default")]
    pub points: Vec<CurvePoint>,
    /// Speed of `points`, rpm.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub speed: Option<f64>,
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
    pub speed_lines: Vec<SpeedLine>,
    /// The speed it runs at, rpm. null: `speed`, or the one that meets a given pressure.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub operating_speed: Option<f64>,
    /// null or "linear"; "polynomial".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fit: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub order: Option<i64>,
    /// Compressor: null or "adiabatic"; "polytropic".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
    #[serde(flatten)]
    pub other: Other,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SpeedLine {
    /// rpm.
    pub speed: f64,
    #[serde(default, deserialize_with = "null_is_default")]
    pub points: Vec<CurvePoint>,
    #[serde(flatten)]
    pub other: Other,
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct CurvePoint {
    /// Actual inlet volume flow, m3/s.
    pub flow: f64,
    /// m.
    pub head: f64,
    /// 0 to 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub efficiency: Option<f64>,
    /// Pumps: net positive suction head required, m.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub npshr: Option<f64>,
    #[serde(flatten)]
    pub other: Other,
}

fn one() -> i64 {
    1
}

/// A straight run of pipe, or a fitting (`fitting` given). Lengths and diameters in m.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PipeSection {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fitting: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub elevation_change: Option<f64>,
    /// How many times it repeats.
    #[serde(default = "one")]
    pub count: i64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inner_diameter: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outer_diameter: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub roughness: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub increments: Option<i64>,
    /// Resistance coefficient of a `user_k` fitting, on the velocity head.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub k: Option<f64>,
    #[serde(flatten)]
    pub other: Other,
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
    #[serde(flatten)]
    pub other: Other,
}

/// k_ij between compounds `a` and `b` (symmetric), replacing the engine's value for that pair.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BinaryParameter {
    pub a: String,
    pub b: String,
    pub kij: f64,
    /// NRTL and UNIQUAC parameters of the app, cal/mol and -: the models are milestone 8. Not used and not yet named to the
    /// user: what they mean beside `kij` is with the owner (D191).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub a12: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub a21: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha12: Option<f64>,
    #[serde(flatten)]
    pub other: Other,
}

/// A black oil by its stock-tank oil and gas (docs/M6-DESIGN.md 10.4; task M6-6B).
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BlackOil {
    pub name: String,
    /// 60 F / 60 F.
    pub oil_specific_gravity: f64,
    /// Air = 1.
    pub gas_specific_gravity: f64,
    /// Standard m3 of gas per m3 of stock-tank oil.
    pub gas_oil_ratio: f64,
    /// Fraction of the liquid volume, 0 to below 1.
    #[serde(default)]
    pub water_cut: f64,
    /// Dead-oil kinematic viscosities, m2/s, at two temperatures, K: all four or none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity1: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity_temperature1: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity2: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity_temperature2: Option<f64>,
    #[serde(flatten)]
    pub other: Other,
}

fn one_atm() -> f64 {
    101_325.0
}

/// The contract version this build reads.
pub const SCHEMA_VERSION: i64 = 1;

fn schema_version() -> i64 {
    SCHEMA_VERSION
}

#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Flowsheet {
    /// Absent: 1. Any other value makes the solve invalid.
    #[serde(default = "schema_version")]
    pub schema_version: i64,
    /// One of the names of `packages.rs`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub property_package: Option<String>,
    #[serde(default, deserialize_with = "null_is_default")]
    pub compounds: Vec<String>,
    /// Pseudo-components (Flowstead `Model.cs`; D152 Q-B8, D156 Q-G1 as amended by D190 and D191): each name also listed in
    /// `compounds`. What one lacks is estimated, and each estimate is named in a message.
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
    pub hypotheticals: Vec<Hypothetical>,
    /// The app's reference for gauge pressures, Pa. Not used in a solve.
    #[serde(default = "one_atm")]
    pub atmospheric_pressure_pa: f64,
    #[serde(default, deserialize_with = "null_is_default")]
    pub objects: Vec<SimObject>,
    #[serde(default, deserialize_with = "null_is_default")]
    pub connections: Vec<Connection>,
    /// null: the engine's default (COSTALD, D167); "costald"; "eos"; "costaldHysys" (HYSYS's rule at every
    /// temperature; its density can rise with temperature above a reduced temperature of 0.95).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid_density: Option<String>,
    /// null: the engine's default (none); "none"; "pedersen" (Pedersen et al. 2024 Eq. 5.6 for the hypotheticals,
    /// Eq. 4.46 / 4.49 for the database compounds) or "pedersenT" (Eq. 5.9, linear in T, for the hypotheticals)
    /// (D156 Q-G3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volume_shift: Option<String>,
    /// The app's choice of vapour viscosity: null, or "lge" (Lee-Gonzalez-Eakin). `transport.vapourViscosity` says the same
    /// in the engine's own names; both given and different is invalid (D191).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_viscosity: Option<String>,
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
    pub interaction_parameters: Vec<BinaryParameter>,
    /// The material streams that get their bubble and dew points, by id. null or absent: every one; empty: none (reason
    /// `notRequested`) (D191).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub saturation_for: Option<Vec<String>>,
    /// null: the engine's default (formation basis); "formation".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub enthalpy_basis: Option<String>,
    /// null: the engine's default (rigorous three-phase flash); "rigorous"; "free_water" (the aqueous phase taken as
    /// pure water, THERMO-DESIGN 9, D93, D105).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub water_handling: Option<String>,
    /// null or false: off (the default); true: the water dew point and saturated water content of every solved
    /// material stream, in its `waterDew` block (THERMO-DESIGN 9 "Water dew point", D95, D111; contract D113).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub water_dew: Option<bool>,
    /// The gas the water content's standard volume is of: null (the default, wet gas, decided by HYSYS R15, D119),
    /// "wet_gas" or "dry_gas" (D113).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub water_content_basis: Option<String>,
    /// Transport-property methods (D141 Q1, D142). null: the defaults (Chung, Pedersen corresponding states, Chung,
    /// Macleod-Sugden).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub transport: Option<TransportSelection>,
    /// For the Black Oil package (task M6-6B); with another package the solve is invalid.
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
    pub black_oils: Vec<BlackOil>,
    /// Not read before milestone 8: kept as they came.
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
    pub reactions: Vec<Value>,
    #[serde(flatten)]
    pub other: Other,
}

/// The `transport` object (D142). Each field null or absent: the default. An unknown value is an error.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TransportSelection {
    /// "chung" (default) | "leeGonzalezEakin".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_viscosity: Option<String>,
    /// "pedersenCs" (default) | "lbc" | "pedersenCsTwu1985" (petroleum phases cut by cut, D166) | "pedersenCsPedersen2024" |
    /// "pedersenCsLindeloff2004" (with that form of the heavy-oil correlation, D162). "pedersenCs" takes the cut-by-cut method for
    /// petroleum phases from API 20 up.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid_viscosity: Option<String>,
    /// Vapour thermal conductivity: "chung" (default) | "pedersenCs".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal_conductivity: Option<String>,
    /// Hydrocarbon-liquid thermal conductivity (D146 C13; D148): "riceTeja" (default) | "chung" | "pedersenCs".
    /// With the defaults, viscosity and conductivity of a dense fluid go by its density, whatever its name (D171).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid_thermal_conductivity: Option<String>,
    /// "macleodSugden" (default; Weinaug-Katz mixing included).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<String>,
    #[serde(flatten)]
    pub other: Other,
}
