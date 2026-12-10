//! `assay` / `characterizeFluid` contract (task M5A-2b, D155): what Flowstead's `Petroleum.cs` sends, a round trip
//! per field, and null = engine default for every optional field (D16).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_api::contract::{AssayRequest, AssayResult};
use fs_api::handle;
use serde_json::{Value, json};

fn points(v: &[(f64, f64)]) -> Value {
    v.iter().map(|&(p, t)| json!({"percent": p, "value": t})).collect()
}

/// Flowstead's `AssayRequest` as its C# serialiser writes it: every property, at the contract's defaults.
fn flowstead() -> Value {
    json!({
        "flowsheet": {"objects": []},
        "name": "crude",
        "curveType": "tbp",
        "basis": "volume",
        "points": points(&[(0.0, 300.0), (10.0, 370.0), (30.0, 470.0), (50.0, 560.0), (70.0, 660.0), (90.0, 790.0),
            (100.0, 900.0)]),
        "gravity": [],
        "molecularWeights": [],
        "bulkSpecificGravity": 0.85,
        "bulkMolecularWeight": null,
        "bulkBoilingPoint": null,
        "cuts": 10,
        "cutTemperatures": [],
        "lightEnds": {},
        "lightEndsBasis": "volume",
        "lightEndsInCurve": false
    })
}

fn with(mut req: Value, key: &str, v: Value) -> Value {
    req[key] = v;
    req
}

fn without(mut req: Value, key: &str) -> Value {
    req.as_object_mut().unwrap().remove(key);
    req
}

fn call(method: &str, req: &Value) -> Value {
    serde_json::from_str(&handle(method, &req.to_string())).unwrap()
}

fn ok(req: &Value) -> AssayResult {
    let out = call("assay", req);
    assert!(out.get("error").is_none(), "{out}");
    serde_json::from_value(out["result"].clone()).unwrap()
}

fn refused(req: &Value) -> String {
    let out = call("assay", req);
    assert_eq!(out["error"]["code"], "invalid_request", "{out}");
    out["error"]["message"].as_str().unwrap().to_string()
}

/// A D86, D2887 or D1160 curve as Flowstead sends it, with `basis` at its default "volume".
fn lab_curve(kind: &str) -> Value {
    let mut r = flowstead();
    r["curveType"] = json!(kind);
    r["points"] = points(&[
        (0.0, 310.0),
        (10.0, 340.0),
        (30.0, 370.0),
        (50.0, 390.0),
        (70.0, 410.0),
        (90.0, 440.0),
        (95.0, 455.0),
        (100.0, 465.0),
    ]);
    if kind != "d86" {
        // Higher boiling, inside the D2887 range and above where D1160's Watson-K correction is refused (D151).
        for p in r["points"].as_array_mut().unwrap() {
            p["value"] = json!(p["value"].as_f64().unwrap() + 100.0);
        }
    }
    r
}

/// Every field, Flowstead's and the engine's, set away from its default.
fn every_field() -> Value {
    json!({
        "flowsheet": {"objects": []},
        "name": "x",
        "curveType": "d1160",
        "basis": "mass",
        "points": points(&[(10.0, 400.0), (90.0, 600.0)]),
        "gravity": points(&[(10.0, 0.8), (90.0, 0.9)]),
        "molecularWeights": points(&[(10.0, 150.0), (90.0, 400.0)]),
        "bulkSpecificGravity": 0.85,
        "bulkApiGravity": 35.0,
        "bulkMolecularWeight": 200.0,
        "bulkBoilingPoint": 500.0,
        "cuts": 5,
        "cutTemperatures": [450.0, 500.0],
        "lightEnds": {"propane": 0.01},
        "lightEndsBasis": "mole",
        "lightEndsInCurve": true,
        "d1160Pressure": 2000.0,
        "crackingCorrected": true,
        "methods": {"d86": "riaziDaubert1986", "d2887": "viaD86Daubert", "ends": "riazi", "critical": "twu",
            "acentric": "edmister"},
        "residueSpecificGravity": 0.95,
        "residueApiGravity": 17.0,
        "residueMolecularWeight": 600.0,
        "startAtLightEnds": true,
        "blend": [{"assay": {"name": "y", "points": points(&[(0.0, 400.0), (100.0, 600.0)]), "gravity": [],
            "molecularWeights": [], "cutTemperatures": [], "lightEnds": {}, "lightEndsInCurve": false},
            "fraction": 1.0}],
        "blendBasis": "mass",
        "blendMode": "weave",
        "bulkSulfurWeightPercent": 1.5,
        "kinematicViscosities": [{"temperature": 313.15, "value": 2.0e-6}]
    })
}

#[test]
fn every_field_parses_and_round_trips() {
    let wire = every_field();
    let parsed: AssayRequest = serde_json::from_value(wire.clone()).unwrap();
    assert_eq!(serde_json::to_value(&parsed).unwrap(), wire);
    let flowstead_request: AssayRequest = serde_json::from_value(flowstead()).unwrap();
    assert_eq!(flowstead_request.cuts, Some(10));
}

#[test]
fn unknown_fields_are_refused() {
    assert!(refused(&with(flowstead(), "cutz", json!(5))).contains("cutz"));
    assert!(refused(&with(flowstead(), "methods", json!({"mwMethod": "twu"}))).contains("mwMethod"));
}

#[test]
fn flowstead_default_request_runs() {
    assert_eq!(ok(&flowstead()).cuts.len(), 10);
}

/// D155 Q-F1.
#[test]
fn cut_temperatures_win_over_the_default_count() {
    let req = with(flowstead(), "cutTemperatures", json!([450.0, 600.0]));
    let r = ok(&req);
    assert_eq!(r.cuts.len(), 3);
    assert!(r.warnings.contains(&"cuts ignored: cutTemperatures given".to_string()));
    let quiet = ok(&without(req.clone(), "cuts"));
    assert_eq!(quiet.cuts, r.cuts);
    assert!(!quiet.warnings.iter().any(|w| w.starts_with("cuts ignored")));
    assert!(refused(&with(req, "cuts", json!(8))).contains("not both"));
}

/// D155 Q-F2: the contract default "volume" does not refuse a curve whose basis is fixed.
#[test]
fn default_basis_on_lab_curves() {
    for (kind, used) in [("d86", "volume"), ("d2887", "mass"), ("d1160", "volume")] {
        let mut req = lab_curve(kind);
        // The conversions do not give a 0 % point; a light end inside the curve covers the head.
        req["lightEnds"] = json!({"n-pentane": 0.12});
        req["lightEndsInCurve"] = json!(true);
        let r = ok(&req);
        let note = format!("percent basis: curve {used}, TBP and cuts volume");
        assert!(r.methods.contains(&note), "{kind}: {:?}", r.methods);
        assert_eq!(ok(&without(req.clone(), "basis")), r);
    }
    assert!(refused(&with(lab_curve("d86"), "basis", json!("mass"))).contains("by definition"));
    assert!(refused(&with(lab_curve("d2887"), "basis", json!("mole"))).contains("by definition"));
    assert!(!ok(&flowstead()).methods.iter().any(|m| m.starts_with("percent basis")));
}

/// D155 Q-F5.
#[test]
fn pna_is_numbers_or_null() {
    let doc = call("assay", &flowstead());
    let infos = doc["result"]["pseudoComponents"].as_array().unwrap();
    let r = ok(&flowstead());
    for (info, cut) in infos.iter().zip(&r.cuts) {
        let keys = ["paraffins", "naphthenes", "aromatics"].map(|k| format!("{k}VolumeFraction"));
        if cut.molecular_weight <= 200.0 {
            let sum: f64 = keys.iter().map(|k| info[k].as_f64().unwrap()).sum();
            assert!((sum - 1.0).abs() < 1e-12, "{sum}");
        } else {
            assert!(keys.iter().all(|k| info.get(k).is_some_and(Value::is_null)), "{info}");
        }
        assert!(keys.iter().all(|k| info["methods"].get(k).is_none()));
    }
    assert!(r.cuts.iter().any(|c| c.molecular_weight <= 200.0));
    assert!(r.cuts.iter().any(|c| c.molecular_weight > 200.0));
}

/// D155 Q-F6.
#[test]
fn light_ends_keep_the_requested_names() {
    let r = ok(&with(
        flowstead(),
        "lightEnds",
        json!({"PROPANE": 0.01, "n-butane": 0.02}),
    ));
    assert!(r.composition.contains_key("PROPANE") && r.composition.contains_key("n-butane"));
    assert!(r.composition["n-butane"] > r.composition["PROPANE"]);
}

/// D16: omitted, null and the explicit default give the same output.
#[test]
fn null_is_the_default_for_every_optional_field() {
    let base = flowstead();
    let reference = ok(&base);
    let explicit = [
        ("curveType", json!("tbp")),
        ("basis", json!("volume")),
        ("cuts", json!(10)),
        ("lightEndsBasis", json!("volume")),
        ("startAtLightEnds", json!(false)),
        ("blend", json!([])),
        ("kinematicViscosities", json!([])),
        ("methods", json!({})),
        (
            "methods",
            json!({"d86": null, "d2887": null, "ends": null, "critical": null, "acentric": null}),
        ),
        (
            "methods",
            json!({"d86": "daubert1994", "d2887": "daubertDirect", "ends": "asGiven", "critical": "leeKesler",
                "acentric": "leeKesler"}),
        ),
    ];
    for (key, default) in explicit {
        assert_eq!(ok(&with(base.clone(), key, default)), reference, "{key} explicit");
        assert_eq!(ok(&with(base.clone(), key, Value::Null)), reference, "{key} null");
        assert_eq!(ok(&without(base.clone(), key)), reference, "{key} omitted");
    }
    // No explicit value stands for these: null and omitted only.
    for key in [
        "flowsheet",
        "bulkApiGravity",
        "bulkMolecularWeight",
        "bulkBoilingPoint",
        "d1160Pressure",
        "crackingCorrected",
        "residueSpecificGravity",
        "residueApiGravity",
        "residueMolecularWeight",
        "bulkSulfurWeightPercent",
    ] {
        if key == "bulkSulfurWeightPercent" {
            assert_eq!(ok(&without(base.clone(), key)), reference, "{key} omitted");
            continue;
        }
        assert_eq!(ok(&with(base.clone(), key, Value::Null)), reference, "{key} null");
        assert_eq!(ok(&without(base.clone(), key)), reference, "{key} omitted");
    }
    let d1160 = with(
        with(lab_curve("d1160"), "lightEnds", json!({"n-pentane": 0.12})),
        "lightEndsInCurve",
        json!(true),
    );
    let ten_mmhg = 10.0 * 101_325.0 / 760.0;
    assert_eq!(ok(&with(d1160.clone(), "d1160Pressure", json!(ten_mmhg))), ok(&d1160));
}

/// Each engine option, set, reaches the engine.
#[test]
fn every_option_has_its_effect() {
    let base = ok(&flowstead());
    let differs = |key: &str, v: Value| assert_ne!(ok(&with(flowstead(), key, v)), base, "{key}");
    differs("cuts", json!(6));
    differs("bulkMolecularWeight", json!(150.0));
    differs("methods", json!({"critical": "twu"}));
    differs("methods", json!({"acentric": "edmister"}));
    assert_eq!(
        ok(&with(
            without(flowstead(), "bulkSpecificGravity"),
            "bulkApiGravity",
            json!(141.5 / 0.85 - 131.5)
        ))
        .cuts
        .len(),
        10
    );
}

#[test]
fn invalid_options_are_refused() {
    for (key, v, text) in [
        ("curveType", json!("efv"), "curveType"),
        ("basis", json!("weight"), "basis"),
        ("lightEndsBasis", json!("weight"), "lightEndsBasis"),
        ("methods", json!({"d86": "x"}), "methods.d86"),
        ("methods", json!({"d2887": "x"}), "methods.d2887"),
        ("methods", json!({"ends": "x"}), "methods.ends"),
        ("methods", json!({"acentric": "x"}), "methods.acentric"),
        ("d1160Pressure", json!(1333.0), "pressure"),
        ("crackingCorrected", json!(true), "D86"),
        ("bulkBoilingPoint", json!(500.0), "bulkBoilingPoint"),
        ("residueApiGravity", json!(-200.0), "residueApiGravity"),
        ("cuts", json!(1), "cut"),
    ] {
        let m = refused(&with(flowstead(), key, v));
        assert!(m.contains(text), "{key}: {m}");
    }
}

/// D16 for `characterizeFluid`.
#[test]
fn characterize_fluid_null_is_the_default() {
    let fluid = json!({
        "name": "oil",
        "defined": [{ "compound": "methane", "amount": 40.0 }],
        "plus": { "carbonNumber": 7, "amount": 60.0, "molecularWeight": 220.0, "density15c": 850.0 }
    });
    let base = json!({ "propertyPackage": "SRK", "fluids": [fluid] });
    let run = |req: &Value| {
        let out = call("characterizeFluid", req);
        assert!(out.get("error").is_none(), "{out}");
        out["result"].clone()
    };
    let reference = run(&base);
    for (key, default) in [
        ("cMax", Some(json!(80))),
        ("scnMolecularWeight", Some(json!("table2.3ThenEq5.22"))),
        ("groups", None),
        ("blend", None),
    ] {
        assert_eq!(run(&with(base.clone(), key, Value::Null)), reference, "{key} null");
        if let Some(d) = default {
            assert_eq!(run(&with(base.clone(), key, d)), reference, "{key} explicit");
        }
    }
    for (key, v) in [
        ("fraction", json!(1.0)),
        ("fraction", Value::Null),
        ("generalizedDensity", Value::Null),
    ] {
        let mut r = base.clone();
        r["fluids"][0][key] = v;
        assert_eq!(run(&r), reference, "{key}");
    }
}
