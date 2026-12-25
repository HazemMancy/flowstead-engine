//! The contract of a solve (task M6-1A, D191): unknown and unused fields, `invalid` requests, message levels, the stream keys.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

use serde_json::{Value, json};

fn solve(fs: &Value) -> Value {
    let doc: Value = serde_json::from_str(&fs_api::handle("solve", &fs.to_string())).unwrap();
    assert!(doc["error"].is_null(), "{doc}");
    doc["result"].clone()
}

/// A stream of methane and propane, solved on its own.
fn one(specs: Value) -> Value {
    json!({"propertyPackage": "PR", "compounds": ["Methane", "Propane"], "saturationFor": [], "objects": [
        {"id": "s", "tag": "S", "type": "material_stream", "specs": specs, "composition": {"Methane": 0.7, "Propane": 0.3}}]})
}

fn tp() -> Value {
    json!({"temperature": {"si": 300.0}, "pressure": {"si": 5e6}, "molarFlow": {"si": 1.0}})
}

fn said(r: &Value, level: &str, text: &str) -> bool {
    r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .any(|m| m["level"] == level && m["text"].as_str().unwrap().contains(text))
}

fn invalid(fs: &Value, text: &str) {
    let r = solve(fs);
    assert_eq!(r["status"], "invalid", "{r}");
    assert!(said(&r, "error", text), "{r}");
}

#[test]
fn a_request_with_unknown_fields_everywhere_is_solved_and_each_is_named() {
    let mut fs = one(tp());
    fs["wibble"] = json!({"a": 1});
    fs["transport"] = json!({"viscocity": "x"});
    fs["objects"][0]["colour"] = json!("red");
    fs["objects"][0]["specs"]["temprature"] = json!({"si": 1.0});
    fs["objects"][0]["specs"]["pressure"]["note"] = json!("typed");
    fs["objects"][0]["refs"] = json!({"taps": "corner"});
    let r = solve(&fs);
    assert_eq!(r["status"], "converged");
    for t in [
        "'wibble'",
        "'viscocity' of transport",
        "'colour'",
        "'temprature'",
        "'note' of the specification pressure",
        "'taps'",
    ] {
        assert!(said(&r, "warning", t), "{t}: {r}");
    }
    assert_eq!(r["objects"], solve(&one(tp()))["objects"]);
    // null is absent.
    let mut fs = one(tp());
    fs["wibble"] = Value::Null;
    fs["objects"][0]["curve"] = Value::Null;
    fs["objects"][0]["refs"] = Value::Null;
    fs["hypotheticals"] = Value::Null;
    assert_eq!(solve(&fs), solve(&one(tp())));
}

#[test]
fn the_apps_own_fields_are_one_info_message() {
    let mut fs = one(tp());
    fs["sizingCriteria"] = json!({});
    fs["objects"][0]["x"] = json!(1.0);
    fs["objects"][0]["y"] = json!(2.0);
    let r = solve(&fs);
    assert!(said(&r, "info", "not used in a solve: sizingCriteria, x, y"), "{r}");
    assert!(
        !r["messages"]
            .as_array()
            .unwrap()
            .iter()
            .any(|m| m["level"] == "warning"),
        "{r}"
    );
}

#[test]
fn what_a_later_milestone_uses_is_said() {
    let mut fs = one(tp());
    fs["objects"].as_array_mut().unwrap().extend([
        json!({"id": "v", "type": "valve", "specs": {"outletPressure": {"si": 1e6}, "ratedCv": {"si": 100.0}}}),
        json!({"id": "o", "type": "material_stream", "specs": {"temperature": {"si": 280.0}}}),
        json!({"id": "p", "type": "pipe_segment", "refs": {"flowPatternMap": "transition", "nps": "6"},
            "pipeSections": [{"length": 10.0}]}),
    ]);
    fs["connections"] = json!([{"fromObject": "s", "toObject": "v"}, {"fromObject": "v", "toObject": "o"}]);
    fs["reactions"] = json!([{"id": "r"}]);
    let r = solve(&fs);
    assert!(said(&r, "info", "milestone 6): ratedCv"), "{r}");
    assert!(said(&r, "info", "milestone 6): flowPatternMap"));
    assert!(said(&r, "info", "milestone 6): pipeSections"));
    assert!(said(&r, "info", "not used in a solve: nps"));
    assert!(said(
        &r,
        "warning",
        "a unit calculates, and not used by this build yet (milestone 6): temperature"
    ));
    assert!(said(&r, "warning", "reactions"));
}

#[test]
fn requests_that_cannot_be_read_as_meant_are_invalid() {
    let with = |k: &str, v: Value| {
        let mut fs = one(tp());
        fs[k] = v;
        fs
    };
    invalid(&with("schemaVersion", json!(2)), "schemaVersion 2");
    invalid(&with("vapourViscosity", json!("chung")), "'chung' is not available");
    invalid(
        &with(
            "blackOils",
            json!([{"name": "b", "oilSpecificGravity": 0.85, "gasSpecificGravity": 0.7, "gasOilRatio": 100.0}]),
        ),
        "Black Oil package",
    );
    let mut fs = with("vapourViscosity", json!("lge"));
    fs["transport"] = json!({"vapourViscosity": "chung"});
    invalid(&fs, "different methods");
    let mut fs = one(tp());
    let s = fs["objects"][0].clone();
    fs["objects"].as_array_mut().unwrap().push(s);
    invalid(&fs, "the id 's'");
}

/// The app's `vapourViscosity: "lge"` is the engine's `transport.vapourViscosity: "leeGonzalezEakin"`; until D191 it had no effect.
#[test]
fn the_apps_vapour_viscosity_is_used() {
    let mu = |r: &Value| {
        r["objects"]["s"]["phases"]["vapour"]["properties"]["viscosity"]
            .as_f64()
            .unwrap()
    };
    let mut app = one(tp());
    app["vapourViscosity"] = json!("lge");
    let mut engine = one(tp());
    engine["transport"] = json!({"vapourViscosity": "leeGonzalezEakin"});
    assert_eq!(mu(&solve(&app)), mu(&solve(&engine)));
    assert_ne!(mu(&solve(&app)), mu(&solve(&one(tp()))));
    app["transport"] = json!({"vapourViscosity": "leeGonzalezEakin"});
    assert_eq!(mu(&solve(&app)), mu(&solve(&engine)));
}

/// Ruling C8: `error` for an object that failed, `warning` for one that was not calculated.
#[test]
fn levels_of_an_objects_text() {
    let mut fs = one(json!({"temperature": {"si": 300.0}}));
    fs["objects"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id": "h", "type": "heater"}));
    let r = solve(&fs);
    assert_eq!(r["status"], "failed");
    let level = |id: &str| {
        let m = r["messages"]
            .as_array()
            .unwrap()
            .iter()
            .find(|m| m["objectId"] == id)
            .unwrap();
        m["level"].clone()
    };
    assert_eq!(level("s"), "error");
    assert_eq!(level("h"), "warning");
}

#[test]
fn flows() {
    let mut specs = tp();
    specs["molarFlow"] = json!({"si": -1.0});
    let r = solve(&one(specs.clone()));
    assert_eq!(r["objects"]["s"]["status"], "error");
    assert!(said(&r, "error", "negative"));
    // Zero is a flow: the state is specified, so its numbers stay.
    specs["molarFlow"] = json!({"si": 0.0});
    let r = solve(&one(specs.clone()));
    let v = &r["objects"]["s"]["phases"]["overall"]["properties"];
    assert_eq!(v["stdLiquidVolumeFlow"], 0.0);
    assert!(v["density"].as_f64().unwrap() > 0.0);
    specs.as_object_mut().unwrap().remove("molarFlow");
    let r = solve(&one(specs));
    let q = &r["objects"]["s"]["phases"]["overall"]["reasons"];
    for k in ["molarFlow", "stdLiquidVolumeFlow"] {
        assert_eq!(q[k]["code"], "notSpecified");
    }
}

/// A typed enthalpy without a named basis is warned (Q3 of D191); with the basis named it is not.
#[test]
fn an_enthalpy_without_a_basis_is_warned() {
    let mut fs = one(json!({"pressure": {"si": 1e6}, "massEnthalpy": {"si": -3.4e6}}));
    assert!(said(&solve(&fs), "warning", "names no enthalpyBasis"));
    fs["enthalpyBasis"] = json!("formation");
    let r = solve(&fs);
    assert_eq!(r["objects"]["s"]["status"], "solved");
    assert!(!said(&r, "warning", "enthalpyBasis"));
}

#[test]
fn saturation_for() {
    let mut fs = one(tp());
    let keys = [
        "bubblePointTemperature",
        "dewPointTemperature",
        "bubblePointPressure",
        "dewPointPressure",
    ];
    let r = solve(&fs);
    for k in keys {
        assert_eq!(r["objects"]["s"]["reasons"][k]["code"], "notRequested");
    }
    fs["saturationFor"] = json!(["s", "ghost"]);
    let r = solve(&fs);
    assert!(said(&r, "warning", "'ghost'"));
    let asked = r["objects"]["s"].clone();
    for k in keys {
        assert_ne!(
            asked["properties"][k].is_number(),
            asked["reasons"][k].is_object(),
            "{k}: {asked}"
        );
    }
    fs.as_object_mut().unwrap().remove("saturationFor");
    assert_eq!(solve(&fs)["objects"]["s"], asked);
}

/// A stream fixed at its bubble or dew point has that point as its own state.
#[test]
fn a_saturated_stream_returns_its_own_point() {
    for (vf, key) in [(0.0, "bubblePointTemperature"), (1.0, "dewPointTemperature")] {
        let mut fs = one(json!({"pressure": {"si": 2e6}, "vapourFraction": {"si": vf}}));
        fs["saturationFor"] = Value::Null;
        let p = solve(&fs)["objects"]["s"]["properties"].clone();
        assert_eq!(p[key], p["temperature"], "{p}");
    }
}

/// At 27.58 MPa heating ends the two-phase region of this oil in a liquid: its one bubble temperature is above the stream's (D191).
#[test]
fn a_bubble_temperature_above_a_two_phase_stream() {
    let r = solve(
        &json!({"propertyPackage": "PR", "compounds": ["Methane", "N-decane"], "objects": [
        {"id": "s", "type": "material_stream", "composition": {"Methane": 0.8, "N-decane": 0.2},
            "specs": {"temperature": {"si": 310.927778}, "pressure": {"si": 27579029.17267344}}}]}),
    );
    let s = &r["objects"]["s"];
    assert!(
        s["phases"]["vapour"].is_object() && s["phases"]["liquid1"].is_object(),
        "{r}"
    );
    let t = s["properties"]["bubblePointTemperature"].as_f64().unwrap();
    assert!((t - 469.6634).abs() < 1e-3, "{t}");
}

/// Parameters of an activity model are named with the pair and the k_ij used, and move no number (D191, provisional).
#[test]
fn activity_parameters_are_warned() {
    let mut fs = one(tp());
    fs["interactionParameters"] = json!([{"a": "Methane", "b": "Propane", "kij": 0.0}]);
    let before = solve(&fs);
    fs["interactionParameters"][0]["a12"] = json!(100.0);
    fs["interactionParameters"][0]["a21"] = json!(-50.0);
    let r = solve(&fs);
    assert!(said(&r, "warning", "Methane / Propane: a12, a21 not used"), "{r}");
    assert!(said(&r, "warning", "its k_ij is 0, as"), "{r}");
    assert_eq!(r["objects"], before["objects"]);
}

/// The dew point of a wet gas is its water dew point where that comes first (Q2 of D191); IF97 has one saturation line.
#[test]
fn wet_gas_and_steam() {
    // Gas a of HYSYS batch R12 (V048) with 2 % water: the vapour-fraction flash finds neither of its dew points.
    let fs = json!({"propertyPackage": "PR", "waterDew": true,
        "compounds": ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane", "Water"],
        "objects": [{"id": "s", "type": "material_stream",
            "specs": {"temperature": {"si": 298.15}, "pressure": {"si": 3e6}},
            "composition": {"Nitrogen": 0.0098, "Carbon dioxide": 0.0196, "Methane": 0.8624, "Ethane": 0.0588,
                "Propane": 0.0294, "Water": 0.02}}]});
    let r = solve(&fs);
    let s = &r["objects"]["s"];
    assert!(said(&r, "info", "dewPointPressure: the water dew point"), "{r}");
    let close = |a: &Value, b: &Value| (a.as_f64().unwrap() / b.as_f64().unwrap() - 1.0).abs() < 1e-9;
    assert!(close(
        &s["properties"]["dewPointTemperature"],
        &s["waterDew"]["dewPoint"]["temperature"]
    ));
    assert!(close(
        &s["properties"]["dewPointPressure"],
        &s["waterDew"]["dewPressure"]["pressure"]
    ));
    assert!(!r.to_string().contains("cricondentherm"), "{r}");
    let steam = |t: f64, p: f64| {
        solve(&json!({"propertyPackage": "IF97", "compounds": ["Water"], "objects": [{"id": "s", "type": "material_stream",
            "composition": {"Water": 1.0}, "specs": {"temperature": {"si": t}, "pressure": {"si": p}, "massFlow": {"si": 999.016}}}]}))
            ["objects"]["s"]
            .clone()
    };
    let s = steam(300.0, 101_325.0);
    let v = &s["properties"];
    assert_eq!(v["bubblePointTemperature"], v["dewPointTemperature"]);
    assert!((v["dewPointTemperature"].as_f64().unwrap() - 373.1243).abs() < 1e-4);
    assert!((v["dewPointPressure"].as_f64().unwrap() / 3536.58941 - 1.0).abs() < 1e-8);
    let std = s["phases"]["liquid2"]["properties"]["stdLiquidVolumeFlow"]
        .as_f64()
        .unwrap();
    assert!((std - 1.0).abs() < 1e-12, "{std}");
    let s = steam(700.0, 23e6);
    for k in ["dewPointTemperature", "dewPointPressure"] {
        assert_eq!(s["reasons"][k]["code"], "outOfRange");
    }
}
