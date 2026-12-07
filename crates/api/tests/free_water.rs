//! `waterHandling` in the flowsheet contract (owner's rulings on D103, recorded as D105); every flash, D114).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! null or "rigorous": the rigorous flash. "free_water": every flash of feed streams and valve outlets in free-water mode; the
//! aqueous phase's composition gives water alone and its dissolved gas is the reason `freeWater`, never 0. Its
//! properties stay numbers. A feed without water gets the rigorous result with the no-water note alone.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use serde_json::{Value, json};

fn solve(fs: &Value) -> Value {
    let doc = fs_api::handle("solve", &fs.to_string());
    let v: Value = serde_json::from_str(&doc).unwrap();
    assert!(v.get("error").is_none(), "{doc}");
    v["result"].clone()
}

/// V030's feed (methane, propane, n-hexane, water 0.5, 0.1, 0.2, 0.2) at 313.15 K, 2.0 MPa: three phases.
fn flowsheet(water_handling: Option<&str>, composition: Value, specs: Value) -> Value {
    let mut fs = json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": ["Methane", "Propane", "N-hexane", "Water"],
        "objects": [{
            "id": "feed", "type": "material_stream", "specs": specs, "composition": composition
        }],
        "connections": []
    });
    if let Some(w) = water_handling {
        fs["waterHandling"] = json!(w);
    }
    fs
}

fn v030() -> Value {
    json!({ "Methane": 0.5, "Propane": 0.1, "N-hexane": 0.2, "Water": 0.2 })
}

fn tp() -> Value {
    json!({ "temperature": { "si": 313.15 }, "pressure": { "si": 2.0e6 }, "molarFlow": { "si": 1.0 } })
}

fn messages(r: &Value) -> Vec<String> {
    r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m["text"].as_str().unwrap().to_string())
        .collect()
}

#[test]
fn free_water_aqueous_phase_reported_as_pure_water() {
    let r = solve(&flowsheet(Some("free_water"), v030(), tp()));
    let f = &r["objects"]["feed"];
    assert_eq!(f["status"], "solved", "{f}");
    let aq = &f["phases"]["liquid2"];
    let comp = aq["composition"].as_object().unwrap();
    assert_eq!(comp.len(), 1, "{aq}");
    assert_eq!(comp["Water"], 1.0);
    let why = &aq["reasons"]["composition"];
    assert_eq!(why["code"], "freeWater", "{aq}");
    assert_eq!(why["text"], "dissolved gas not calculated: free-water mode");
    for k in [
        "density",
        "massEnthalpy",
        "massEntropy",
        "phaseMoleFraction",
        "molarFlow",
    ] {
        assert!(aq["properties"][k].as_f64().is_some_and(f64::is_finite), "{k}: {aq}");
    }
    // The other phases keep every compound.
    for key in ["vapour", "liquid1"] {
        assert_eq!(f["phases"][key]["composition"].as_object().unwrap().len(), 4, "{key}");
        assert!(f["phases"][key]["reasons"].get("composition").is_none(), "{key}");
    }
    let m = messages(&r);
    assert!(
        m.iter()
            .any(|t| t == "free-water mode: aqueous phase taken as pure water; dissolved gas not computed"),
        "{m:?}"
    );
}

#[test]
fn rigorous_by_default_and_by_name() {
    let a = solve(&flowsheet(None, v030(), tp()));
    let b = solve(&flowsheet(Some("rigorous"), v030(), tp()));
    assert_eq!(a, b);
    let aq = &a["objects"]["feed"]["phases"]["liquid2"];
    assert_eq!(aq["composition"].as_object().unwrap().len(), 4, "{aq}");
    assert!(aq["reasons"].get("composition").is_none());
}

#[test]
fn unknown_water_handling_is_invalid() {
    let r = solve(&flowsheet(Some("approximate"), v030(), tp()));
    assert_eq!(r["status"], "invalid", "{r}");
    assert!(
        r["messages"].to_string().contains("water handling 'approximate'"),
        "{r}"
    );
}

/// Owner's ruling 2 (D105): no water in the feed is not refused; the no-water note alone.
#[test]
fn feed_without_water() {
    let comp = json!({ "Methane": 0.7, "Propane": 0.2, "N-hexane": 0.1, "Water": 0.0 });
    let r = solve(&flowsheet(Some("free_water"), comp, tp()));
    assert_eq!(r["objects"]["feed"]["status"], "solved", "{r}");
    let m = messages(&r);
    assert!(
        m.iter()
            .any(|t| t == "free-water mode: no water in the feed, so no aqueous phase"),
        "{m:?}"
    );
    assert!(
        !m.iter()
            .any(|t| t.starts_with("free-water mode: aqueous phase taken as pure water")),
        "{m:?}"
    );
}

/// The free-water `liquid2` of a stream: water alone, the `freeWater` reason.
fn assert_free_water_phase(st: &Value) {
    let aq = &st["phases"]["liquid2"];
    let comp = aq["composition"].as_object().unwrap();
    assert_eq!(comp.len(), 1, "{aq}");
    assert_eq!(aq["reasons"]["composition"]["code"], "freeWater", "{aq}");
}

/// Task M4-10 (D114): streams fixed by P-VF, T-VF, PH or PS use the free-water flashes; no "PT flash only"
/// warning; the PH and PS streams at the PT stream's own enthalpy and entropy give its temperature back; the
/// vapour fraction is the whole stream's.
#[test]
fn non_pt_streams_use_free_water() {
    let pt = solve(&flowsheet(Some("free_water"), v030(), tp()));
    let f = &pt["objects"]["feed"];
    let h = f["phases"]["overall"]["properties"]["massEnthalpy"].as_f64().unwrap();
    let s = f["phases"]["overall"]["properties"]["massEntropy"].as_f64().unwrap();
    let cases = [
        (
            "P-VF",
            json!({ "pressure": { "si": 2.0e6 }, "vapourFraction": { "si": 0.5 } }),
        ),
        (
            "T-VF",
            json!({ "temperature": { "si": 313.15 }, "vapourFraction": { "si": 0.5 } }),
        ),
        (
            "PH",
            json!({ "pressure": { "si": 2.0e6 }, "massEnthalpy": { "si": h } }),
        ),
        ("PS", json!({ "pressure": { "si": 2.0e6 }, "massEntropy": { "si": s } })),
    ];
    for (kind, specs) in cases {
        let r = solve(&flowsheet(Some("free_water"), v030(), specs));
        let st = &r["objects"]["feed"];
        assert_eq!(st["status"], "solved", "{kind}: {st}");
        assert_free_water_phase(st);
        let m = messages(&r);
        assert!(
            !m.iter().any(|t| t.contains("applies to PT flash only")),
            "{kind}: {m:?}"
        );
        assert!(
            m.iter()
                .any(|t| t == "free-water mode: aqueous phase taken as pure water; dissolved gas not computed"),
            "{kind}: {m:?}"
        );
        let t = st["properties"]["temperature"].as_f64().unwrap();
        let vf = st["properties"]["vapourFraction"].as_f64().unwrap();
        match kind {
            "PH" | "PS" => assert!((t - 313.15).abs() < 1e-6, "{kind}: {t}"),
            _ => assert!((vf - 0.5).abs() < 1e-9, "{kind}: {vf}"),
        }
    }
}

/// Owner's ruling (D106, amends D91 / D101): an aqueous phase is always liquid2, in both modes; liquid1 is absent
/// when there is no hydrocarbon liquid.
#[test]
fn gas_and_water_aqueous_is_liquid2() {
    let fs = |w: Option<&str>| {
        let mut fs = json!({
            "propertyPackage": "Peng-Robinson (PR)",
            "compounds": ["Methane", "Water"],
            "objects": [{
                "id": "feed", "type": "material_stream", "specs": tp(),
                "composition": { "Methane": 0.9, "Water": 0.1 }
            }],
            "connections": []
        });
        if let Some(w) = w {
            fs["waterHandling"] = json!(w);
        }
        fs
    };
    for w in [None, Some("free_water")] {
        let r = solve(&fs(w));
        let ph = r["objects"]["feed"]["phases"].as_object().unwrap();
        let keys: Vec<&str> = ph.keys().map(String::as_str).collect();
        assert_eq!(keys, ["liquid2", "overall", "vapour"], "{w:?}: {keys:?}");
        assert!(ph["liquid2"]["composition"]["Water"].as_f64().unwrap() > 0.99);
    }
}

/// A valve outlet under free-water mode (D114): its PH flash is the free-water one; the outlet's free water is
/// `liquid2` with the `freeWater` reason; the free-water note names the outlet; no "PT flash only" warning.
#[test]
fn valve_outlet_free_water() {
    let mut fs = flowsheet(Some("free_water"), v030(), tp());
    fs["objects"].as_array_mut().unwrap().extend([
        json!({ "id": "v", "type": "valve", "specs": { "outletPressure": { "si": 1.0e6 } } }),
        json!({ "id": "out", "type": "material_stream" }),
    ]);
    fs["connections"] = json!([
        { "fromObject": "feed", "fromPort": 0, "toObject": "v", "toPort": 0 },
        { "fromObject": "v", "fromPort": 0, "toObject": "out", "toPort": 0 }
    ]);
    let r = solve(&fs);
    let out = &r["objects"]["out"];
    assert_eq!(out["status"], "solved", "{out}");
    assert_free_water_phase(out);
    let m = messages(&r);
    assert!(!m.iter().any(|t| t.contains("applies to PT flash only")), "{m:?}");
    let notes: Vec<&Value> = r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|x| x["objectId"] == "out")
        .collect();
    assert!(
        notes
            .iter()
            .any(|x| x["text"] == "free-water mode: aqueous phase taken as pure water; dissolved gas not computed"),
        "{notes:?}"
    );
}
