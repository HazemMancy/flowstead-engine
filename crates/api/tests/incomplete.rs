//! Streams and units with a compound of the incomplete tier (owner's ruling B on D81): MEA has no ideal-gas Cp.
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! A stream fixed by T and P (or by a vapour fraction) is reported with T, P, vapour fraction and density, and its
//! enthalpy, entropy and heat capacity are reasons, never numbers. A stream fixed by H is refused. A unit that
//! needs an energy balance fails with the reason.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use serde_json::{Value, json};

fn solve(fs: &Value) -> Value {
    let doc = fs_api::handle("solve", &fs.to_string());
    let v: Value = serde_json::from_str(&doc).unwrap();
    assert!(v.get("error").is_none(), "{doc}");
    v["result"].clone()
}

fn flowsheet(feed_specs: Value, unit: Option<(&str, Value)>) -> Value {
    let mut objects = vec![json!({
        "id": "feed", "type": "material_stream", "specs": feed_specs,
        "composition": { "Water": 0.9, "MEA": 0.1 }
    })];
    let mut connections = vec![];
    if let Some((kind, specs)) = unit {
        objects.push(json!({ "id": "u", "type": kind, "specs": specs }));
        objects.push(json!({ "id": "out", "type": "material_stream" }));
        connections.push(json!({ "fromObject": "feed", "fromPort": 0, "toObject": "u", "toPort": 0 }));
        connections.push(json!({ "fromObject": "u", "fromPort": 0, "toObject": "out", "toPort": 0 }));
    }
    json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": ["Water", "MEA"],
        "objects": objects,
        "connections": connections
    })
}

const REASON: &str = "Monoethanolamine has no ideal-gas heat capacity in the database (incomplete compound, D81)";

fn tp() -> Value {
    json!({ "temperature": { "si": 330.0 }, "pressure": { "si": 1.0e5 }, "molarFlow": { "si": 1.0 } })
}

#[test]
fn tp_stream_reported_without_energy() {
    let r = solve(&flowsheet(tp(), None));
    let f = &r["objects"]["feed"];
    assert_eq!(f["status"], "solved", "{f}");
    let p = &f["properties"];
    assert_eq!(p["temperature"], 330.0);
    assert_eq!(p["pressure"], 1.0e5);
    assert_eq!(p["vapourFraction"], 0.0);
    let ov = &f["phases"]["overall"];
    let rho = ov["properties"]["density"].as_f64().unwrap();
    // A water-rich liquid: the density is a real number of the right size (COSTALD with the PR constants).
    assert!(rho.is_finite() && (800.0..1200.0).contains(&rho), "{rho}");
    for (where_, props, reasons) in [
        ("stream", p, &f["reasons"]),
        ("overall", &ov["properties"], &ov["reasons"]),
        (
            "liquid1",
            &f["phases"]["liquid1"]["properties"],
            &f["phases"]["liquid1"]["reasons"],
        ),
    ] {
        for key in ["massEnthalpy", "massEntropy", "massHeatCapacity"] {
            if where_ == "stream" && key != "massEnthalpy" {
                continue;
            }
            assert!(props.get(key).is_none(), "{where_} {key}: {props}");
            assert_eq!(reasons[key]["code"], "missingData", "{where_} {key}");
            assert!(
                reasons[key]["text"].as_str().unwrap().contains(REASON),
                "{where_} {key}: {}",
                reasons[key]["text"]
            );
        }
    }
    let doc = fs_api::handle("solve", &flowsheet(tp(), None).to_string());
    assert!(!doc.contains("NaN") && !doc.contains("null"), "{doc}");
}

#[test]
fn enthalpy_specified_stream_refused() {
    let specs = json!({ "pressure": { "si": 1.0e5 }, "massEnthalpy": { "si": -1.5e7 } });
    let r = solve(&flowsheet(specs, None));
    let f = &r["objects"]["feed"];
    assert_eq!(f["status"], "error", "{f}");
    assert!(f["error"].as_str().unwrap().contains(REASON), "{f}");
    assert!(f.get("phases").is_none() || f["phases"].is_null(), "{f}");
}

#[test]
fn heater_and_valve_refused() {
    for (kind, specs) in [
        ("heater", json!({ "outletTemperature": { "si": 360.0 } })),
        ("valve", json!({ "outletPressure": { "si": 0.5e5 } })),
    ] {
        let r = solve(&flowsheet(tp(), Some((kind, specs))));
        assert_eq!(r["objects"]["feed"]["status"], "solved");
        let u = &r["objects"]["u"];
        assert_eq!(u["status"], "error", "{kind}: {u}");
        let e = u["error"].as_str().unwrap();
        assert!(
            e.starts_with("energy balance refused: ") && e.contains(REASON),
            "{kind}: {e}"
        );
        assert_ne!(r["objects"]["out"]["status"], "solved", "{kind}");
        assert_ne!(r["status"], "converged");
    }
}
