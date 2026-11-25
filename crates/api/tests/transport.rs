//! The transport keys of the contract (D141 Q1, Q13; D142). No method is built: every key carries a reason.
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use serde_json::{Value, json};

fn solve(fs: &Value) -> Value {
    let doc = fs_api::handle("solve", &fs.to_string());
    let v: Value = serde_json::from_str(&doc).unwrap();
    assert!(v.get("error").is_none(), "{doc}");
    v["result"].clone()
}

fn flowsheet(transport: Option<Value>) -> Value {
    let mut fs = json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": ["Methane", "N-hexane"],
        "objects": [{
            "id": "feed", "type": "material_stream",
            "specs": { "temperature": { "si": 300.0 }, "pressure": { "si": 1.0e6 }, "molarFlow": { "si": 1.0 } },
            "composition": { "Methane": 0.5, "N-hexane": 0.5 }
        }],
        "connections": []
    });
    if let Some(t) = transport {
        fs["transport"] = t;
    }
    fs
}

/// The liquid1 viscosity value, Pa s (M5-2, D144); it carries no reason.
fn liquid_viscosity(r: &Value) -> f64 {
    let p = &r["objects"]["feed"]["phases"]["liquid1"];
    assert!(
        p["reasons"].get("viscosity").is_none(),
        "liquid1.viscosity has a reason"
    );
    p["properties"]["viscosity"].as_f64().expect("liquid1 viscosity value")
}

fn reason<'a>(r: &'a Value, phase: &str, key: &str) -> &'a Value {
    let p = &r["objects"]["feed"]["phases"][phase];
    assert!(p["properties"].get(key).is_none(), "{phase}.{key} has a value");
    &p["reasons"][key]
}

#[test]
fn keys_present_with_reasons_and_default_methods() {
    let r = solve(&flowsheet(None));
    assert_eq!(r["objects"]["feed"]["status"], "solved");
    let phases = r["objects"]["feed"]["phases"].as_object().unwrap();
    assert!(phases.contains_key("vapour") && phases.contains_key("liquid1"));
    for k in ["viscosity", "thermalConductivity", "surfaceTension"] {
        let o = reason(&r, "overall", k);
        assert_eq!(o["code"], "singlePhaseProperty", "{k}");
    }
    let v = reason(&r, "vapour", "viscosity");
    assert_eq!(v["code"], "notImplemented");
    assert!(v["text"].as_str().unwrap().contains("Chung") && v["text"].as_str().unwrap().contains("not built"));
    // M5-2 (D144): Pedersen CS is built; the liquid carries a value, Pa s, and no reason.
    let l = liquid_viscosity(&r);
    assert!(l > 0.0 && l.is_finite(), "{l}");
    assert!(
        reason(&r, "vapour", "thermalConductivity")["text"]
            .as_str()
            .unwrap()
            .contains("Chung")
    );
    assert!(
        reason(&r, "liquid1", "thermalConductivity")["text"]
            .as_str()
            .unwrap()
            .contains("Chung")
    );
    // Built by M5-4 (D145): a value against the vapour; tests in surface_tension.rs.
    assert!(
        r["objects"]["feed"]["phases"]["liquid1"]["properties"]["surfaceTension"]
            .as_f64()
            .unwrap()
            > 0.0
    );
    assert_eq!(reason(&r, "vapour", "surfaceTension")["code"], "singlePhaseProperty");
}

#[test]
fn selected_methods_are_named() {
    let t = json!({ "vapourViscosity": "leeGonzalezEakin", "liquidViscosity": "lbc", "thermalConductivity": "chung",
                    "surfaceTension": "macleodSugden" });
    let r = solve(&flowsheet(Some(t)));
    assert!(
        reason(&r, "vapour", "viscosity")["text"]
            .as_str()
            .unwrap()
            .contains("Lee-Gonzalez-Eakin")
    );
    // M5-2 (D144): LBC is built and selected: a value, different from the default method's.
    let lbc = liquid_viscosity(&r);
    let pedersen = liquid_viscosity(&solve(&flowsheet(None)));
    assert!(lbc > 0.0 && lbc.is_finite() && lbc != pedersen, "{lbc} {pedersen}");
}

#[test]
fn unknown_method_is_an_error() {
    for (k, v) in [
        ("vapourViscosity", "pedersenCs"),
        ("liquidViscosity", "chung"),
        ("thermalConductivity", "lbc"),
        ("surfaceTension", "parachor"),
    ] {
        let doc = fs_api::handle("solve", &flowsheet(Some(json!({ k: v }))).to_string());
        let r: Value = serde_json::from_str(&doc).unwrap();
        let s = r.to_string();
        assert!(s.contains("is not available") && s.contains(k), "{k}: {s}");
    }
}

/// The reason codes added by D145 (amending D142 Q-C) serialise camelCase.
#[test]
fn reason_codes_of_d145_serialise() {
    use fs_api::contract::ReasonCode;
    assert_eq!(
        serde_json::to_value(ReasonCode::NotApplicable).unwrap(),
        "notApplicable"
    );
    assert_eq!(serde_json::to_value(ReasonCode::OutOfRange).unwrap(), "outOfRange");
}
