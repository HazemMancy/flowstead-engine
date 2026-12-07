//! The water dew point and water content in the flowsheet contract (task M4-11; owner's rulings D112 item 6 and
//! D113): `waterDew`, `waterContentBasis`, the `waterDew` block of a solved material stream.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_flash::{EOS_BASIS_NOTE, FREE_WATER_NOTE, FROST_NOTE, SOUR_WARNING, SUBCOOLED_NOTE};
use serde_json::{Value, json};

fn solve(fs: &Value) -> Value {
    let doc = fs_api::handle("solve", &fs.to_string());
    let v: Value = serde_json::from_str(&doc).unwrap();
    assert!(v.get("error").is_none(), "{doc}");
    v["result"].clone()
}

/// HYSYS R13 gas a (dry), with water `y`.
fn gas_a(y: f64) -> Value {
    let dry = [
        ("Nitrogen", 0.01),
        ("Carbon dioxide", 0.02),
        ("Methane", 0.88),
        ("Ethane", 0.06),
        ("Propane", 0.03),
    ];
    let mut c = serde_json::Map::new();
    for (n, x) in dry {
        c.insert(n.into(), json!(x * (1.0 - y)));
    }
    c.insert("Water".into(), json!(y));
    Value::Object(c)
}

/// HYSYS R13 sour gas s (dry), with water `y`.
fn gas_s(y: f64) -> Value {
    let dry = [
        ("Nitrogen", 0.01),
        ("Carbon dioxide", 0.10),
        ("Hydrogen sulfide", 0.05),
        ("Methane", 0.762062),
        ("Ethane", 0.051959),
        ("Propane", 0.025979),
    ];
    let mut c = serde_json::Map::new();
    for (n, x) in dry {
        c.insert(n.into(), json!(x * (1.0 - y)));
    }
    c.insert("Water".into(), json!(y));
    Value::Object(c)
}

fn flowsheet(composition: Value, t: f64, p: f64) -> Value {
    let compounds: Vec<String> = composition.as_object().unwrap().keys().cloned().collect();
    json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": compounds,
        "objects": [{
            "id": "feed", "type": "material_stream",
            "specs": { "temperature": { "si": t }, "pressure": { "si": p } },
            "composition": composition
        }],
        "connections": [],
        "waterDew": true
    })
}

fn notes(v: &Value) -> Vec<String> {
    v["notes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|n| n.as_str().unwrap().to_string())
        .collect()
}

fn messages(r: &Value) -> Vec<String> {
    r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m["text"].as_str().unwrap().to_string())
        .collect()
}

/// Off by default: no `waterDew` block, so every existing output is unchanged.
#[test]
fn off_by_default() {
    let mut fs = flowsheet(gas_a(1e-3), 300.0, 7e6);
    fs.as_object_mut().unwrap().remove("waterDew");
    let r = solve(&fs);
    assert!(r["objects"]["feed"].get("waterDew").is_none(), "{r}");
    fs["waterDew"] = json!(false);
    let r = solve(&fs);
    assert!(r["objects"]["feed"].get("waterDew").is_none(), "{r}");
}

/// Every member names its basis, its references and its content basis; the default content basis is wet gas,
/// decided by HYSYS R15 (D119), no longer provisional. The specifications are mutual inverses through the contract: a stream at the
/// saturated content of (T, P) has its dew T at P equal to T and its dew P at T equal to P.
#[test]
fn block_and_round_trip() {
    let (t, p) = (300.0, 7e6);
    let r = solve(&flowsheet(gas_a(1e-3), t, p));
    let b = &r["objects"]["feed"]["waterDew"];
    for k in ["dewPoint", "dewPressure", "content"] {
        assert_eq!(b[k]["basis"], "liquid", "{k}: {b}");
    }
    assert!(b.get("frostPoint").is_none() && b.get("iceContent").is_none(), "{b}");
    assert!(b.get("reasons").is_none(), "{b}");
    let c = &b["content"];
    assert_eq!(c["contentBasis"], "wet_gas");
    assert!(c.get("contentBasisProvisional").is_none(), "{c}");
    assert_eq!(c["mgReference"]["name"], "15 C, 101.325 kPa (ISO 13443)");
    assert_eq!(c["mgReference"]["temperature"], 288.15);
    assert_eq!(c["mgReference"]["pressure"], 101_325.0);
    assert_eq!(c["lbReference"]["name"], "60 F, 14.696 psia");
    assert_eq!(
        c["nmReference"]["name"],
        "normal conditions, 0 C and 101.325 kPa (DIN 1343)"
    );
    assert_eq!(c["nmReference"]["temperature"], 273.15);
    assert_eq!(c["nmReference"]["pressure"], 101_325.0);
    let (mg, nm) = (c["mgPerSm3"].as_f64().unwrap(), c["mgPerNm3"].as_f64().unwrap());
    assert!((nm / mg - 288.15 / 273.15).abs() < 1e-12 * nm / mg, "{c}");
    let n = notes(c);
    assert!(n.iter().any(|s| s.contains("wet (saturated) gas")), "{n:?}");
    assert!(!n.iter().any(|s| s.contains("provisional")), "{n:?}");
    assert!(
        messages(&r)
            .iter()
            .any(|m| m.contains("water dew point and water content") && !m.contains("provisional")),
        "{r}"
    );
    // The dew T of this stream is at its own P; its dew P at its own T.
    assert_eq!(b["dewPoint"]["pressure"], p);
    assert_eq!(b["dewPressure"]["temperature"], t);

    let y = c["moleFraction"].as_f64().unwrap();
    let r2 = solve(&flowsheet(gas_a(y), t, p));
    let b2 = &r2["objects"]["feed"]["waterDew"];
    let td = b2["dewPoint"]["temperature"].as_f64().unwrap();
    let pd = b2["dewPressure"]["pressure"].as_f64().unwrap();
    assert!((td - t).abs() < 1e-6, "dew T {td} K at the saturated content of {t} K");
    assert!(
        (pd / p - 1.0).abs() < 1e-8,
        "dew P {pd} Pa at the saturated content of {p} Pa"
    );
}

/// `waterContentBasis`: "dry_gas" gives y / (1 - y) per standard volume, not provisional; an unknown value is invalid.
#[test]
fn content_basis_key() {
    let mut fs = flowsheet(gas_a(1e-3), 300.0, 7e6);
    let wet = solve(&fs)["objects"]["feed"]["waterDew"]["content"].clone();
    fs["waterContentBasis"] = json!("wet_gas");
    let named = solve(&fs)["objects"]["feed"]["waterDew"]["content"].clone();
    assert_eq!(named["mgPerSm3"], wet["mgPerSm3"]);
    fs["waterContentBasis"] = json!("dry_gas");
    let dry = solve(&fs)["objects"]["feed"]["waterDew"]["content"].clone();
    assert_eq!(dry["contentBasis"], "dry_gas");
    let y = wet["moleFraction"].as_f64().unwrap();
    assert_eq!(dry["moleFraction"], wet["moleFraction"]);
    for k in ["mgPerSm3", "lbPerMmscf", "mgPerNm3"] {
        let ratio = dry[k].as_f64().unwrap() / wet[k].as_f64().unwrap();
        assert!((ratio * (1.0 - y) - 1.0).abs() < 1e-12, "{k}: {ratio}");
    }
    fs["waterContentBasis"] = json!("per_dry_gas");
    let r = solve(&fs);
    assert_eq!(r["status"], "invalid", "{r}");
    assert!(
        messages(&r)
            .iter()
            .any(|m| m.contains("water content basis 'per_dry_gas'"))
    );
}

/// Below 0 C: the dew point (B1) with the subcooled and EOS-basis notes, the frost point (B2) beside it, and the
/// content against ice beside the liquid one.
#[test]
fn below_zero() {
    let r = solve(&flowsheet(gas_a(1e-4), 263.15, 1e6));
    let b = &r["objects"]["feed"]["waterDew"];
    let (d, f) = (&b["dewPoint"], &b["frostPoint"]);
    assert_eq!(f["basis"], "ice", "{b}");
    let (td, tf) = (d["temperature"].as_f64().unwrap(), f["temperature"].as_f64().unwrap());
    assert!(td < tf && tf < 273.15, "dew {td} K, frost {tf} K");
    assert!(notes(d).iter().any(|n| n == SUBCOOLED_NOTE), "{d}");
    assert!(notes(f).iter().any(|n| n == FROST_NOTE), "{f}");
    for m in [d, f] {
        assert!(notes(m).iter().any(|n| n.starts_with(EOS_BASIS_NOTE)), "{m}");
    }
    assert_eq!(b["frostPressure"]["basis"], "ice", "{b}");
    assert_eq!(b["iceContent"]["basis"], "ice", "{b}");
    let (yl, yi) = (
        b["content"]["moleFraction"].as_f64().unwrap(),
        b["iceContent"]["moleFraction"].as_f64().unwrap(),
    );
    assert!(yi < yl, "ice {yi}, liquid {yl}");
}

/// Free-water mode inherits the free-water note and the sour warning; a refusal is `waterDewFailed` with the engine's
/// text and a warning on the stream.
#[test]
fn free_water_and_refusals() {
    let mut fs = flowsheet(gas_s(1e-3), 320.0, 1e7);
    fs["waterHandling"] = json!("free_water");
    let r = solve(&fs);
    let b = &r["objects"]["feed"]["waterDew"];
    for k in ["dewPoint", "dewPressure", "content"] {
        let n = notes(&b[k]);
        assert!(n.iter().any(|s| s == FREE_WATER_NOTE), "{k}: {n:?}");
        assert!(n.iter().any(|s| s == SOUR_WARNING), "{k}: {n:?}");
    }

    // Rigorous: 10 % methanol condenses first as a methanol-rich liquid, so no aqueous dew point.
    let comp = json!({ "Methane": 0.8991, "Methanol": 0.0999, "Water": 0.001 });
    let r = solve(&flowsheet(comp, 320.0, 5e6));
    let f = &r["objects"]["feed"];
    assert_eq!(f["status"], "solved", "{f}");
    let why = &f["waterDew"]["reasons"]["dewPoint"];
    assert_eq!(why["code"], "waterDewFailed", "{f}");
    assert!(why["text"].as_str().unwrap().contains("non-aqueous"), "{why}");
    assert!(f["waterDew"].get("dewPoint").is_none());
    assert!(
        r["messages"].as_array().unwrap().iter().any(|m| m["level"] == "warning"
            && m["objectId"] == "feed"
            && m["text"].as_str().unwrap().starts_with("dewPoint: ")),
        "{r}"
    );
}

/// No water in the stream: dew point and dew pressure are `noWater`; the saturated content of the dry gas is given.
/// Water not a compound: all three are `noWater`.
#[test]
fn no_water() {
    let r = solve(&flowsheet(gas_a(0.0), 300.0, 7e6));
    let b = &r["objects"]["feed"]["waterDew"];
    for k in ["dewPoint", "dewPressure"] {
        assert_eq!(b["reasons"][k]["code"], "noWater", "{b}");
        assert_eq!(b["reasons"][k]["text"], "the stream has no water");
    }
    assert!(b["content"]["moleFraction"].as_f64().unwrap() > 0.0, "{b}");

    let r = solve(&flowsheet(json!({ "Methane": 0.9, "Ethane": 0.1 }), 300.0, 7e6));
    let b = &r["objects"]["feed"]["waterDew"];
    for k in ["dewPoint", "dewPressure", "content"] {
        assert_eq!(b["reasons"][k]["code"], "noWater", "{b}");
        assert_eq!(b["reasons"][k]["text"], "water is not a compound of this flowsheet");
    }
}

/// A valve outlet gets its block too, at the outlet's T and P.
#[test]
fn valve_outlet() {
    let mut fs = flowsheet(gas_a(1e-3), 320.0, 7e6);
    let objects = fs["objects"].as_array_mut().unwrap();
    objects[0]["specs"]["molarFlow"] = json!({ "si": 1.0 });
    objects.push(json!({ "id": "v", "type": "valve", "specs": { "outletPressure": { "si": 3e6 } } }));
    objects.push(json!({ "id": "out", "type": "material_stream" }));
    fs["connections"] = json!([
        { "fromObject": "feed", "toObject": "v" },
        { "fromObject": "v", "toObject": "out" }
    ]);
    let r = solve(&fs);
    let out = &r["objects"]["out"];
    assert_eq!(out["status"], "solved", "{out}");
    let b = &out["waterDew"];
    assert_eq!(b["dewPoint"]["pressure"], 3e6, "{b}");
    assert_eq!(b["dewPressure"]["temperature"], out["properties"]["temperature"]);
    assert!(r["objects"]["v"].get("waterDew").is_none());
}
