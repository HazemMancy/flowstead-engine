//! D177 through the API: solvents have no silent viscosity, traces take no property away, complete curves are accepted.
#![allow(clippy::unwrap_used, reason = "test file")]

use serde_json::{Value, json};

fn call(method: &str, request: &Value) -> Value {
    serde_json::from_str(&fs_api::handle(method, &request.to_string())).unwrap()
}

/// The result of one stream at T and P.
fn stream(z: &[(&str, f64)], t: f64, p: f64) -> Value {
    let names: Vec<&str> = z.iter().map(|c| c.0).collect();
    let composition: serde_json::Map<String, Value> = z.iter().map(|c| (c.0.to_string(), json!(c.1))).collect();
    call(
        "solve",
        &json!({
            "propertyPackage": "pr", "compounds": names,
            "objects": [{ "id": "s", "type": "material_stream", "composition": composition,
                "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } } }]
        }),
    )["result"]
        .clone()
}

fn phase<'a>(r: &'a Value, name: &str) -> &'a Value {
    let p = &r["objects"]["s"]["phases"][name];
    assert!(p.is_object(), "{name}: {r}");
    p
}

fn said(r: &Value, level: &str, text: &str) -> bool {
    (r["messages"].as_array().unwrap().iter())
        .any(|m| m["level"] == level && m["text"].as_str().unwrap().contains(text))
}

const TRANSPORT: [&str; 3] = ["viscosity", "thermalConductivity", "surfaceTension"];

/// 37 mass % monoethanolamine had the viscosity of pure water, about a third of its own, without a word.
#[test]
fn solutions_are_refused_and_dilute_ones_warned() {
    for z in [
        [("Water", 0.85), ("Monoethanolamine", 0.15)],
        [("Water", 0.6), ("Methanol", 0.4)],
    ] {
        let r = stream(&z, 298.15, 5e5);
        for k in TRANSPORT {
            let why = &phase(&r, "liquid2")["reasons"][k];
            assert_eq!(why["code"], "outOfRange", "{k}");
            assert!(why["text"].as_str().unwrap().contains(z[1].0));
        }
    }
    let r = stream(&[("Water", 0.99435), ("Methanol", 0.00565)], 298.15, 5e5);
    assert!(TRANSPORT.iter().all(|k| phase(&r, "liquid2")["properties"][k].is_f64()));
    assert!(said(&r, "warning", "those of pure water"));
    // Dissolved gas is no solvent: a value, and a note.
    let r = stream(&[("Water", 0.99), ("Carbon dioxide", 0.01)], 298.15, 5e6);
    assert!(phase(&r, "liquid2")["properties"]["viscosity"].is_f64());
    assert!(said(&r, "warning", "those of pure water") || said(&r, "info", "those of pure water"));
    let r = stream(&[("Water", 1.0)], 298.15, 5e5);
    assert!(!said(&r, "warning", "pure water") && !said(&r, "info", "those of pure water"));
}

/// The hydrocarbon method read 2 times too low on methanol, 20 to 35 on an amine and a glycol.
#[test]
fn hydrocarbon_methods_refuse_solvents() {
    for name in ["Methanol", "Ethanol", "Monoethanolamine", "Propylene glycol"] {
        let r = stream(&[(name, 1.0)], 298.15, 5e5);
        let why = &phase(&r, "liquid1")["reasons"]["viscosity"];
        assert_eq!(why["code"], "outOfRange", "{name}");
        assert!(why["text"].as_str().unwrap().contains(name));
    }
    let r = stream(&[("Hydrogen sulfide", 1.0)], 290.0, 3e6);
    assert!(phase(&r, "liquid1")["properties"]["viscosity"].is_f64() && !said(&r, "warning", "polar"));
    let r = stream(&[("Ammonia", 1.0)], 280.0, 2e6);
    assert!(phase(&r, "liquid1")["properties"]["viscosity"].is_f64() && said(&r, "warning", "polar"));
}

/// A gas analysis with its traces keeps every property of the gas without them, nearly the same.
#[test]
fn traces_take_nothing_away() {
    let base = [
        ("Methane", 0.80),
        ("Ethane", 0.08),
        ("Propane", 0.05),
        ("N-butane", 0.03),
        ("N-hexane", 0.04),
    ];
    let clean = stream(&base, 270.0, 5e6);
    for (trace, x) in [
        ("Helium", 2e-4),
        ("Hydrogen sulfide", 1e-4),
        ("Argon", 1e-4),
        ("Carbon dioxide", 1e-3),
    ] {
        let mut z: Vec<(&str, f64)> = base.iter().map(|c| (c.0, c.1 * (1.0 - x))).collect();
        z.push((trace, x));
        let r = stream(&z, 270.0, 5e6);
        for (ph, key) in [
            ("vapour", "viscosity"),
            ("vapour", "thermalConductivity"),
            ("liquid1", "viscosity"),
            ("liquid1", "thermalConductivity"),
            ("liquid1", "surfaceTension"),
        ] {
            let of = |r: &Value| phase(r, ph)["properties"][key].as_f64();
            let (a, b) = (of(&clean).unwrap(), of(&r));
            let b = b.unwrap_or_else(|| panic!("{trace}: no {ph} {key}: {}", phase(&r, ph)["reasons"][key]));
            assert!((b / a - 1.0).abs() < 0.01, "{trace}: {ph} {key} {a} {b}");
        }
        assert!(said(&r, "warning", trace), "{trace}");
    }
}

fn assay(kind: &str, first: f64, methods: &Value) -> Value {
    let t = [0.0, 25.0, 40.0, 70.0, 95.0, 120.0, 150.0, 165.0, 190.0];
    let points: Vec<Value> = ([0.0, 5.0, 10.0, 30.0, 50.0, 70.0, 90.0, 95.0, 100.0].iter().zip(t))
        .map(|(p, t)| json!({ "percent": p, "value": first + t }))
        .collect();
    call(
        "assay",
        &json!({ "name": "a", "curveType": kind, "points": points, "bulkSpecificGravity": 0.90, "methods": methods }),
    )
}

/// Complete D2887 and D1160 curves were refused: "the curve has no 0 % point".
#[test]
fn complete_curves_are_accepted() {
    let r = assay("d2887", 480.0, &json!({}))["result"].clone();
    assert_eq!(r["tbp"].as_array().unwrap().len(), 9, "{r}");
    assert_eq!(r["tbp"][0]["value"], 480.0);
    assert_eq!(r["cuts"].as_array().unwrap().len(), 10);
    let r = assay("d1160", 480.0, &json!({}))["result"].clone();
    assert_eq!(
        (&r["tbp"][0]["percent"], &r["tbp"][6]["percent"]),
        (&json!(0.0), &json!(100.0)),
        "{r}"
    );
    // The old conversion by name still has no 0 % point.
    let e = assay("d2887", 480.0, &json!({ "d2887": "daubertDirect" }));
    assert!(e["error"]["message"].is_string());
    // A start the correction cannot take is dropped with the reason, and the curve then has none.
    let e = assay("d1160", 300.0, &json!({}));
    assert!(e["error"]["message"].is_string());
}

/// A D2887 curve goes in and comes out of the stream as it was, inside the method that rebuilds a TBP.
#[test]
fn d2887_round_trip() {
    let a = assay("d2887", 480.0, &json!({}))["result"].clone();
    let names: Vec<&String> = a["composition"].as_object().unwrap().keys().collect();
    let r = call(
        "petroleumProperties",
        &json!({ "flowsheet": { "propertyPackage": "pr", "compounds": names, "hypotheticals": a["hypotheticals"] },
            "composition": a["composition"] }),
    )["result"]
        .clone();
    let sd = r["curves"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["kind"] == "d2887")
        .unwrap();
    assert_eq!(sd["basis"], "mass");
    for (p, want) in [
        (10.0, 520.0),
        (30.0, 550.0),
        (50.0, 575.0),
        (70.0, 600.0),
        (90.0, 630.0),
    ] {
        let got = (sd["points"].as_array().unwrap().iter())
            .find(|q| q["percent"] == p)
            .unwrap()["value"]
            .as_f64()
            .unwrap();
        assert!((got - want).abs() < 3.0, "{p} %: {got} {want}");
    }
}
