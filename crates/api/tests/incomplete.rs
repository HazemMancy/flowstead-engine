//! Streams and units with a compound of the incomplete tier (owner's ruling B on D81): sulfolane has no ideal-gas Cp.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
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
        "composition": { "Sulfolane": 1.0 }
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
        "compounds": ["Sulfolane"],
        "objects": objects,
        "connections": connections
    })
}

const REASON: &str = "Sulfolane has no ideal-gas heat capacity in the database (incomplete compound, D81)";

fn tp() -> Value {
    json!({ "temperature": { "si": 320.0 }, "pressure": { "si": 1.0e5 }, "molarFlow": { "si": 1.0 } })
}

#[test]
fn tp_stream_reported_without_energy() {
    let r = solve(&flowsheet(tp(), None));
    let f = &r["objects"]["feed"];
    assert_eq!(f["status"], "solved", "{f}");
    let p = &f["properties"];
    assert_eq!(p["temperature"], 320.0);
    assert_eq!(p["pressure"], 1.0e5);
    assert_eq!(p["vapourFraction"], 0.0);
    let ov = &f["phases"]["overall"];
    let rho = ov["properties"]["density"].as_f64().unwrap();
    // A liquid (sulfolane boils near 560 K): the density is a finite liquid-like number.
    assert!(rho.is_finite() && rho > 500.0, "{rho}");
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

/// D91 (L2): water / sulfolane 0.9 / 0.1 at 300 K, 10 bar splits into two dense phases (k_ij 0, D88). Both are
/// reported as liquids: liquid1 the sulfolane-rich one, liquid2 the aqueous one; vapourFraction 0; every phase's
/// fraction reported, summing to 1.
#[test]
fn two_liquids_keyed_liquid1_and_liquid2() {
    let fs = json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": ["Water", "Sulfolane"],
        "objects": [{ "id": "s", "type": "material_stream",
            "specs": { "temperature": { "si": 300.0 }, "pressure": { "si": 1.0e6 } },
            "composition": { "Water": 0.9, "Sulfolane": 0.1 } }],
        "connections": []
    });
    let r = solve(&fs);
    let st = &r["objects"]["s"];
    assert_eq!(st["status"], "solved", "{st}");
    assert_eq!(st["properties"]["vapourFraction"], 0.0);
    let ph = &st["phases"];
    assert!(ph.get("vapour").is_none(), "{ph}");
    let w = |k: &str| ph[k]["composition"]["Water"].as_f64().unwrap();
    assert!(w("liquid2") > 0.5 && w("liquid1") < w("liquid2"), "{ph}");
    let f = |k: &str| ph[k]["properties"]["phaseMoleFraction"].as_f64().unwrap();
    assert!((f("liquid1") + f("liquid2") - 1.0).abs() < 1e-12);
}

/// Contract change D101 (owner's ruling on D100): three liquid-like phases. Water / CO2 / n-hexadecane 0.2 / 0.6 /
/// 0.2 at 280 K, 8 MPa (above CO2's triple point) splits into an aqueous, a CO2-rich and a hexadecane-rich liquid:
/// liquid2 the aqueous one, liquid1 and liquid3 the other two by density (lighter = liquid1), with the note.
#[test]
fn three_liquids_keyed_liquid1_liquid2_liquid3() {
    let fs = json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": ["Water", "Carbon dioxide", "N-hexadecane"],
        "objects": [{ "id": "s", "type": "material_stream",
            "specs": { "temperature": { "si": 280.0 }, "pressure": { "si": 8.0e6 } },
            "composition": { "Water": 0.2, "Carbon dioxide": 0.6, "N-hexadecane": 0.2 } }],
        "connections": []
    });
    let r = solve(&fs);
    let st = &r["objects"]["s"];
    assert_eq!(st["status"], "solved", "{st}");
    assert_eq!(st["properties"]["vapourFraction"], 0.0);
    let ph = &st["phases"];
    assert!(ph.get("vapour").is_none(), "{ph}");
    let w = |k: &str| ph[k]["composition"]["Water"].as_f64().unwrap();
    let d = |k: &str| ph[k]["properties"]["density"].as_f64().unwrap();
    let f = |k: &str| ph[k]["properties"]["phaseMoleFraction"].as_f64().unwrap();
    assert!(w("liquid2") > 0.5 && w("liquid1") < 0.5 && w("liquid3") < 0.5, "{ph}");
    assert!(d("liquid1") < d("liquid3"), "{ph}");
    assert!((f("liquid1") + f("liquid2") + f("liquid3") - 1.0).abs() < 1e-12);
    let notes = r.to_string();
    assert!(
        notes.contains("three liquid phases; liquid1/liquid3 ordered by density"),
        "{r}"
    );
    assert!(!notes.contains("solid CO2"), "{r}");
}
