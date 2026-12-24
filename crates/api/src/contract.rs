//! The wire contract: serde types for the part of Flowstead's contract this build answers (ARCHITECTURE 6).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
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
    /// Pseudo-components (Flowstead `Model.cs`; D152 Q-B8, D156 Q-G1): each name also listed in `compounds`. Every
    /// property is required, never estimated here; an `assay` or `characterizeFluid` result gives them all.
    #[serde(default)]
    pub hypotheticals: Vec<Hypothetical>,
    #[serde(default = "one_atm")]
    pub atmospheric_pressure_pa: f64,
    #[serde(default)]
    pub objects: Vec<SimObject>,
    #[serde(default)]
    pub connections: Vec<Connection>,
    /// null: the engine's default (COSTALD, D167); "costald"; "eos"; "costaldHysys" (HYSYS's rule at every
    /// temperature; its density can rise with temperature above a reduced temperature of 0.95).
    #[serde(default)]
    pub liquid_density: Option<String>,
    /// null: the engine's default (none); "none"; "pedersen" (Pedersen et al. 2024 Eq. 5.6 for the hypotheticals,
    /// Eq. 4.46 / 4.49 for the database compounds) or "pedersenT" (Eq. 5.9, linear in T, for the hypotheticals)
    /// (D156 Q-G3).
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
    /// null or false: off (the default); true: the water dew point and saturated water content of every solved
    /// material stream, in its `waterDew` block (THERMO-DESIGN 9 "Water dew point", D95, D111; contract D113).
    #[serde(default)]
    pub water_dew: Option<bool>,
    /// The gas the water content's standard volume is of: null (the default, wet gas, decided by HYSYS R15, D119),
    /// "wet_gas" or "dry_gas" (D113).
    #[serde(default)]
    pub water_content_basis: Option<String>,
    /// Transport-property methods (D141 Q1, D142). null: the defaults (Chung, Pedersen corresponding states, Chung,
    /// Macleod-Sugden).
    #[serde(default)]
    pub transport: Option<TransportSelection>,
}

/// The `transport` object (D142). Each field null or absent: the default. An unknown value is an error.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TransportSelection {
    /// "chung" (default) | "leeGonzalezEakin".
    #[serde(default)]
    pub vapour_viscosity: Option<String>,
    /// "pedersenCs" (default) | "lbc" | "pedersenCsTwu1985" (petroleum phases cut by cut, D166) | "pedersenCsPedersen2024" |
    /// "pedersenCsLindeloff2004" (with that form of the heavy-oil correlation, D162). "pedersenCs" takes the cut-by-cut method for
    /// petroleum phases from API 20 up.
    #[serde(default)]
    pub liquid_viscosity: Option<String>,
    /// Vapour thermal conductivity: "chung" (default) | "pedersenCs".
    #[serde(default)]
    pub thermal_conductivity: Option<String>,
    /// Hydrocarbon-liquid thermal conductivity (D146 C13; D148): "riceTeja" (default) | "chung" | "pedersenCs".
    /// With the defaults, viscosity and conductivity of a dense fluid go by its density, whatever its name (D171).
    #[serde(default)]
    pub liquid_thermal_conductivity: Option<String>,
    /// "macleodSugden" (default; Weinaug-Katz mixing included).
    #[serde(default)]
    pub surface_tension: Option<String>,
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

/// A hypothetical (pseudo) component (Flowstead `Model.cs` `Hypothetical`): SI, K, Pa; molecular weight kg/kmol; SG
/// at 60 F / 60 F. The critical constants and acentric factor are the equation of state's: liquid density uses its own,
/// from the boiling point and SG, whatever is given here (D164). Structure fields (`smiles`, `jobackGroups`) are not declared yet.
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
    #[serde(default, deserialize_with = "null_is_empty", skip_serializing_if = "Vec::is_empty")]
    pub viscosity_correction: Vec<ViscosityCorrectionPoint>,
}

/// One knot of a viscosity correction (D176): what is added to ln ln Z of Twu 1985 at `temperature`, K; linear in ln T between the
/// knots, constant outside them.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ViscosityCorrectionPoint {
    pub temperature: f64,
    pub value: f64,
}

/// One point of a distillation curve (Flowstead `Petroleum.cs` `AssayPoint`): percent 0-100, value in SI.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AssayPoint {
    pub percent: f64,
    pub value: f64,
}

/// One cut of an assay (Flowstead `Petroleum.cs` `AssayCut`): boiling range K (null for a bulk plus fraction), NBP
/// K, SG, molecular weight kg/kmol, fraction on the curve's basis, mole fraction.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AssayCut {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_temperature: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end_temperature: Option<f64>,
    pub normal_boiling_point: f64,
    pub specific_gravity: f64,
    pub molecular_weight: f64,
    pub fraction: f64,
    pub mole_fraction: f64,
}

/// Engine addition to `AssayResult` (D150 Q-A1 (a)): what each pseudo-component is and how each property was
/// obtained. Carbon numbers for the compositional route (`characterizeFluid`); density at 15 C kg/m3.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PseudoComponentInfo {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_carbon_number: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub last_carbon_number: Option<u32>,
    /// Mole-mean carbon number (the k_ij selector, D152 Q-B6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub carbon_number: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_15c: Option<f64>,
    /// Property name to method id.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub methods: BTreeMap<String, String>,
    /// PNA split of an assay cut, volume fractions (reported only); null where none is reported (M > 200, D154
    /// Q-E9) and for `characterizeFluid` (D155 Q-F5).
    #[serde(default)]
    pub paraffins_volume_fraction: Option<f64>,
    #[serde(default)]
    pub naphthenes_volume_fraction: Option<f64>,
    #[serde(default)]
    pub aromatics_volume_fraction: Option<f64>,
}

/// The result of `assay` and `characterizeFluid` (Flowstead `Petroleum.cs` `AssayResult`, D150 Q-A1; owned by
/// M5A-3, D152 Q-B9): pseudo-components as hypotheticals, the whole sample's composition in mole fractions, the cuts
/// and TBP of an assay (empty for a compositional fluid), bulk SG, molecular weight (kg/kmol) and Watson K of the
/// pseudo-components, warnings. `pseudoComponents` and `methods` are engine additions (optional on read).
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AssayResult {
    #[serde(default)]
    pub hypotheticals: Vec<Hypothetical>,
    #[serde(default)]
    pub composition: BTreeMap<String, f64>,
    #[serde(default)]
    pub cuts: Vec<AssayCut>,
    #[serde(default)]
    pub tbp: Vec<AssayPoint>,
    pub specific_gravity: f64,
    pub molecular_weight: f64,
    pub watson_k: f64,
    #[serde(default)]
    pub warnings: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pseudo_components: Vec<PseudoComponentInfo>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub methods: Vec<String>,
    /// Engine addition (D156 Q-G9): echoed bulk properties under Flowstead's `PetroleumKeys` names
    /// (`sulfurWeightPercent`, `kinematicViscosity40C`, `kinematicViscosity100C`).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub properties: BTreeMap<String, f64>,
    /// Engine addition (D156 Q-G9): one check per measured kinematic viscosity.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub viscosity_checks: Vec<ViscosityCheck>,
}

/// One measured single-carbon-number fraction, or the plus fraction, of a `characterizeFluid` request: amount on
/// the fluid's basis (any scale), molar mass kg/kmol, density at 15 C kg/m3.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CarbonNumberFraction {
    pub carbon_number: u32,
    pub amount: f64,
    pub molecular_weight: f64,
    /// Required for the plus fraction; for a measured SCN, null takes [PCS24] Table 5.6 when the fluid names a
    /// `generalizedDensity` column, else it is refused.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_15c: Option<f64>,
}

/// A defined compound of a reservoir fluid: database name, alias or CAS, and its amount.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct DefinedAmount {
    pub compound: String,
    pub amount: f64,
}

/// One reservoir fluid of a `characterizeFluid` request.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ReservoirFluid {
    /// Label used in the names of weaved pseudo-components.
    #[serde(default)]
    pub name: String,
    /// Share of the blend (mole basis); null is 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fraction: Option<f64>,
    #[serde(default)]
    pub defined: Vec<DefinedAmount>,
    /// Measured SCNs, contiguous, ending just below the plus fraction.
    #[serde(default)]
    pub carbon_numbers: Vec<CarbonNumberFraction>,
    pub plus: CarbonNumberFraction,
    /// "paraffinic" or "aromaticNaphthenic" ([PCS24] Table 5.6) for SCNs without a density.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub generalized_density: Option<String>,
}

/// `characterizeFluid` (D150 Q-A1 (a), D152): the compositional route, a sibling of `assay` returning
/// `AssayResult`. [PCS24] plus-fraction split, optional equal-weight lumping, mixing or weaving of several fluids.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CharacterizeFluidRequest {
    pub fluids: Vec<ReservoirFluid>,
    /// The property package the Pedersen coefficients belong to, named as in a flowsheet: SRK or Peng-Robinson
    /// (PR76) or PR78 (D152 Q-B10).
    pub property_package: String,
    /// Last carbon number of the split; null is 80 ([PCS24] p. 133).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub c_max: Option<u32>,
    /// SCN molar masses: "table2.3ThenEq5.22" (null) or "eq5.22".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scn_molecular_weight: Option<String>,
    /// Equal-weight groups of the C(first measured)+ fraction; null: no lumping.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub groups: Option<usize>,
    /// Several fluids: "mix" (null) or "weave".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blend: Option<String>,
}

#[cfg(test)]
mod assay_result_tests {
    use super::*;

    /// camelCase on the wire, optional engine additions omitted when empty, Flowstead's fields always present.
    #[test]
    fn assay_result_wire_shape() {
        let r = AssayResult {
            hypotheticals: vec![Hypothetical {
                name: "C7".into(),
                molecular_weight: Some(95.0),
                ..Default::default()
            }],
            composition: BTreeMap::from([("C7".to_string(), 1.0)]),
            specific_gravity: 0.727,
            molecular_weight: 95.0,
            watson_k: 11.6,
            ..Default::default()
        };
        let v = serde_json::to_value(&r).unwrap_or_default();
        for k in [
            "hypotheticals",
            "composition",
            "cuts",
            "tbp",
            "specificGravity",
            "molecularWeight",
            "watsonK",
            "warnings",
        ] {
            assert!(v.get(k).is_some(), "{k}");
        }
        assert!(v.get("pseudoComponents").is_none() && v.get("methods").is_none());
        assert_eq!(v["hypotheticals"][0]["molecularWeight"], 95.0);
        assert!(v["hypotheticals"][0].get("criticalTemperature").is_none());
        let back: AssayResult = serde_json::from_value(v).unwrap_or_default();
        assert_eq!(back, r);
    }
}

// ---- assay (task M5A-2, D154) ------------------------------------------------------------------------------------

/// Methods of an `assay` request (engine addition, D150 Q-A1 (a); null means the engine default, D16).
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct AssayMethods {
    /// D86 to TBP: "daubert1994" (default) or "riaziDaubert1986" (D150 Q-A3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub d86: Option<String>,
    /// D2887 to TBP: "asTbp" (default since D177: the curve is the TBP, on its mass basis, every point kept), "daubertDirect" (no
    /// point below 10 %), "viaD86Daubert", "viaD86RiaziDaubert" (D150 Q-A4).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub d2887: Option<String>,
    /// Curve ends: "asGiven" (default) or "riazi" (Eq. 3.35, D151 Q-C11).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ends: Option<String>,
    /// Tc, Pc, MW (single hypotheticals) and Vc: "twu" (default, D165; continued by Kesler-Lee above a
    /// boiling point of 1060 K, with a warning), "leeKesler" (the default before), "riaziDaubert" (D150 Q-A11).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub critical: Option<String>,
    /// Acentric factor: "leeKesler" (default; Lee-Kesler 1975, held above a boiling point of 1150 K with a warning,
    /// D165) or "edmister".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub acentric: Option<String>,
}

/// `assay` (Flowstead `Petroleum.cs` `AssayRequest`, D150 Q-A1 (a)): a distillation curve with bulk properties and
/// light ends, cut into pseudo-components. SI: K, Pa, kg/kmol; SG 60 F / 60 F; percents 0-100; light-end fractions
/// 0-1 of the whole sample. Engine additions are optional (null = engine default).
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct AssayRequest {
    /// Flowstead sends the flowsheet; the pseudo-components do not depend on it, so it is accepted and not read.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flowsheet: Option<serde_json::Value>,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curve_type: Option<String>,
    /// What a TBP curve's percents count (default volume). D86 and D1160 are volume and D2887 mass by definition:
    /// "volume", which Flowstead always sends, is ignored there (D155 Q-F2); `methods` records the basis used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub basis: Option<String>,
    #[serde(default)]
    pub points: Vec<AssayPoint>,
    /// SG 60 F / 60 F curve, percents on the curve's basis (D154 Q-E7, Q-E10): each cut it covers takes its average.
    #[serde(default)]
    pub gravity: Vec<AssayPoint>,
    /// Molecular-weight curve, kg/kmol, percents on the curve's basis (D154 Q-E7, Q-E10).
    #[serde(default)]
    pub molecular_weights: Vec<AssayPoint>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bulk_specific_gravity: Option<f64>,
    /// Engine addition: bulk API gravity (alternative to `bulkSpecificGravity`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bulk_api_gravity: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bulk_molecular_weight: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bulk_boiling_point: Option<f64>,
    /// Number of cuts (default 10). With `cutTemperatures`, 10 is ignored with a warning, since Flowstead always
    /// sends it (D155 Q-F1); any other count is refused.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cuts: Option<usize>,
    #[serde(default)]
    pub cut_temperatures: Vec<f64>,
    #[serde(default)]
    pub light_ends: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub light_ends_basis: Option<String>,
    #[serde(default)]
    pub light_ends_in_curve: bool,
    /// Engine addition: D1160 pressure, Pa (default 10 mmHg).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub d1160_pressure: Option<f64>,
    /// Engine addition: the lab corrected the D86 for thermal cracking (D150 Q-A6); echoed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cracking_corrected: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub methods: Option<AssayMethods>,
    /// Engine addition (D154 Q-E1): SG of the residue above an open-ended curve's last point (required then).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub residue_specific_gravity: Option<f64>,
    /// Engine addition: residue API gravity (alternative to `residueSpecificGravity`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub residue_api_gravity: Option<f64>,
    /// Engine addition (D154 Q-E1): residue MW, kg/kmol; without it the residue takes the cuts' Watson K (warned).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub residue_molecular_weight: Option<f64>,
    /// Engine addition (D154 Q-E2): a TBP curve without its 0 % point starts at the normal boiling point of the
    /// heaviest light end given beside it (`lightEndsInCurve` false). Null is off (D16).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_at_light_ends: Option<bool>,
    /// Engine addition (D156 Q-G8): the assays of a blend, each with its fraction. The outer request gives the
    /// name, cuts and methods of the blend; each inner assay its own curve, bulk properties and light ends.
    #[serde(default, deserialize_with = "null_is_empty", skip_serializing_if = "Vec::is_empty")]
    pub blend: Vec<AssayBlendPart>,
    /// Basis of the blend fractions: "volume" (null), "mass", "mole" (D156 Q-G8).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blend_basis: Option<String>,
    /// "mix" (null: one set of pseudo-components) or "weave" (each assay keeps its own) (D156 Q-G7).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blend_mode: Option<String>,
    /// Engine addition (D150 Q-A21, D156 Q-G9): bulk sulfur, weight percent; echoed, never used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bulk_sulfur_weight_percent: Option<f64>,
    /// Engine addition (D150 Q-A21, D156 Q-G9, D176): measured kinematic viscosities of the whole sample, m2/s, each temperature once.
    /// The pseudo-components are corrected to return them (`viscosityCorrection`), and `viscosityChecks` says so for each.
    #[serde(default, deserialize_with = "null_is_empty", skip_serializing_if = "Vec::is_empty")]
    pub kinematic_viscosities: Vec<KinematicViscosityPoint>,
}

/// A list field where null means empty (D16).
fn null_is_empty<'de, D, T>(d: D) -> Result<Vec<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de>,
{
    Ok(Option::<Vec<T>>::deserialize(d)?.unwrap_or_default())
}

/// One assay of a blend (D156 Q-G8): fraction on the blend's basis.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct AssayBlendPart {
    pub assay: AssayRequest,
    pub fraction: f64,
}

/// A measured kinematic viscosity: temperature K, value m2/s (D156 Q-G9).
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct KinematicViscosityPoint {
    pub temperature: f64,
    pub value: f64,
}

/// The engine's check of a measured kinematic viscosity (D156 Q-G9, D176): the liquid of a PT flash of the whole sample at the
/// temperature and 101.325 kPa (Peng-Robinson, no volume shift), its viscosity over its density, as `solve` gives them with the
/// result's hypotheticals. `engine` and `relativeDifference` null with `reason` when not computed; `reason` also when not `used`.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ViscosityCheck {
    pub temperature: f64,
    pub measured: f64,
    #[serde(default)]
    pub engine: Option<f64>,
    /// (engine - measured) / measured.
    #[serde(default)]
    pub relative_difference: Option<f64>,
    /// Liquid mole fraction of the sample at the state (1 when it is all liquid).
    #[serde(default)]
    pub liquid_fraction: Option<f64>,
    /// The cut-by-cut method without this measurement, m2/s (D176).
    #[serde(default)]
    pub untuned: Option<f64>,
    /// The pseudo-components are corrected to return it (D176).
    #[serde(default)]
    pub used: bool,
    /// The assay of a blend it was given with; absent for the request's own (D176).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assay: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
}

/// `petroleumProperties` (Flowstead `Petroleum.cs` `PetroleumPropertiesRequest`; D157): a stream's distillation curves
/// and bulk petroleum properties from its composition. The stream is taken whole, as given.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct PetroleumPropertiesRequest {
    pub flowsheet: Flowsheet,
    /// Overall mole fractions, by the flowsheet's compound names.
    pub composition: BTreeMap<String, f64>,
    /// What the TBP's percents count: "volume" (default), "mass", "mole". The other curves have their standard basis.
    #[serde(default)]
    pub tbp_basis: Option<String>,
    /// Engine addition: method choices. null: the defaults.
    #[serde(default)]
    pub methods: Option<PetroleumMethods>,
}

/// Methods of `petroleumProperties`; null means the engine default (D16).
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct PetroleumMethods {
    /// TBP to D86: "daubert1994" (default) | "riaziDaubert1986".
    #[serde(default)]
    pub d86: Option<String>,
    /// TBP to D2887: "asTbp" (default: the TBP on mass) | "daubertDirect" (D177), as `assay` reads one.
    #[serde(default)]
    pub d2887: Option<String>,
}

/// One distillation curve: kind "tbp", "d86", "d2887" or "d1160"; pressure Pa; points percent and K.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DistillationCurveResult {
    pub kind: String,
    pub basis: String,
    pub pressure: f64,
    pub points: Vec<AssayPoint>,
}

/// The result of `petroleumProperties`; properties under Flowstead's `PetroleumKeys` names, SI. `methods` is an engine
/// addition.
#[derive(Debug, Clone, PartialEq, Default, Deserialize, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PetroleumPropertiesResult {
    #[serde(default)]
    pub curves: Vec<DistillationCurveResult>,
    #[serde(default)]
    pub properties: BTreeMap<String, f64>,
    #[serde(default)]
    pub warnings: Vec<String>,
    #[serde(default)]
    pub methods: Vec<String>,
}
