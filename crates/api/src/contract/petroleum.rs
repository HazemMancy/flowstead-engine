//! The types of `assay`, `characterizeFluid` and `petroleumProperties`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use super::{Flowsheet, Hypothetical, null_is_default};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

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
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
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
    #[serde(default, deserialize_with = "null_is_default", skip_serializing_if = "Vec::is_empty")]
    pub kinematic_viscosities: Vec<KinematicViscosityPoint>,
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
