//! A hypothetical component of a flowsheet.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

// serde's code for `flatten` names f32; no field here is one.
#![allow(clippy::disallowed_types)]

use super::null_is_default;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::BTreeMap;

/// A hypothetical (pseudo) component (Flowstead `Model.cs` `Hypothetical`): SI, K, Pa; molecular weight kg/kmol; SG
/// at 60 F / 60 F. The critical constants and acentric factor are the equation of state's: liquid density uses its own,
/// from the boiling point and SG, whatever is given here (D164). The boiling point or the molecular weight is needed; `solve` estimates the rest and names each estimate
/// (docs/M6-DESIGN.md 4.5, D191). A compound given by its structure (`smiles`, `jobackGroups`) is refused.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Hypothetical {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub normal_boiling_point: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molecular_weight: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_gravity: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub critical_temperature: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub critical_pressure: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub acentric_factor: Option<f64>,
    /// Engine addition (D156 Q-G1): critical volume, m3/mol (the engine's own unit, so a result's value comes back
    /// bit for bit).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub critical_volume: Option<f64>,
    /// Engine addition (D156 Q-G1): the carbon number that selects the hydrocarbon k_ij (D152 Q-B6, D154).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub carbon_number: Option<f64>,
    /// Engine addition (D156 Q-G3): density at 15 C, kg/m3, for the Pedersen C7+ volume shift; null: 1000 SG
    /// (D152 Q-B12).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_15c: Option<f64>,
    /// Engine addition (D156 Q-G2): the Pedersen coefficient set the critical constants belong to ("srk", "pr",
    /// "pr78"); null for constants that are not EOS-specific (assay cuts). A flowsheet must use that package.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eos_set: Option<String>,
    /// Engine addition (D176): the correction of its viscosity from the measured ones of the `assay`, temperatures K rising; empty: none.
    /// The `assay` result gives it; a caller sends it back with the hypothetical, or the correction is lost.
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
    pub viscosity_correction: Vec<ViscosityCorrectionPoint>,
    /// A compound by its structure (Flowstead `Model.cs`): not built, the solve is invalid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub joback_groups: Option<Value>,
    /// Fields that are not declared, by name.
    #[serde(flatten)]
    pub other: BTreeMap<String, Value>,
}

/// One knot of a viscosity correction (D176): what is added to ln ln Z of Twu 1985 at `temperature`, K; linear in ln T between the
/// knots, constant outside them.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ViscosityCorrectionPoint {
    pub temperature: f64,
    pub value: f64,
}
