//! The glycols through the contract (D180): warnings at the level of warnings, k_ij named, standard volume and saturation points.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use serde_json::{Value, json};

fn solve(composition: Value, t: f64, p: f64) -> Value {
    let compounds: Vec<&String> = composition.as_object().unwrap().keys().collect();
    let request = json!({
        "propertyPackage": "pr", "compounds": compounds, "saturationFor": ["s"],
        "objects": [{ "id": "s", "type": "material_stream", "composition": composition,
            "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } } }]
    });
    let r: Value = serde_json::from_str(&fs_api::handle("solve", &request.to_string())).unwrap();
    r["result"].clone()
}

fn texts(r: &Value, level: &str) -> Vec<String> {
    (r["messages"].as_array().unwrap().iter())
        .filter(|m| m["level"] == level)
        .map(|m| m["text"].as_str().unwrap().to_string())
        .collect()
}

/// Gas dried by triethylene glycol: what is wrong and by how much is a warning, not information; the k_ij and their tests are named.
#[test]
fn drying_warns_at_the_level_of_a_warning() {
    let r = solve(
        json!({ "Methane": 0.9, "Water": 0.005, "Triethylene glycol": 0.095 }),
        300.0,
        7e6,
    );
    let (warnings, info) = (texts(&r, "warning"), texts(&r, "info"));
    for text in [
        "Water in gas over triethylene glycol: about 10 % off on average",
        "Glycol in the gas is overestimated",
        "Liquid heat capacity of triethylene glycol",
    ] {
        assert_eq!(
            warnings.iter().filter(|w| w.contains(text)).count(),
            1,
            "{text}: {warnings:?}"
        );
        assert!(!info.iter().any(|w| w.contains(text)), "{text} twice");
    }
    for pair in ["six sources by the engine", "one value for methane, ethane and propane"] {
        assert!(
            info.iter().any(|w| w.starts_with("k_ij") && w.contains(pair)),
            "{pair}: {info:?}"
        );
    }
}

/// The keys of D191 on aqueous glycols: the standard volume is that of the measured densities at 60 F within 0.3 %, and the saturation points are there,
/// in order, with the bubble point of Chouireb et al. 2018 (or Kamihama et al. 2012) within 2 K.
#[test]
fn stream_keys_of_aqueous_glycols() {
    for (name, mass, rho60, x, t, p, limit) in [
        ("Ethylene glycol", 62.068, 1116.46, 0.674, 384.51, 101.3e3, 1.0),
        ("Diethylene glycol", 106.121, 1120.22, 0.589, 379.09, 7e4, 2.0),
        ("Triethylene glycol", 150.174, 1127.22, 0.6, 392.66, 1e5, 2.0),
        ("Propylene glycol", 76.095, 1039.48, 0.7012, 340.15, 20.026e3, 1.0),
    ] {
        let r = solve(json!({ "Water": x, name: 1.0 - x }), t - 20.0, p);
        let s = &r["objects"]["s"];
        let volume = s["phases"]["overall"]["properties"]["stdLiquidVolumeFlow"]
            .as_f64()
            .unwrap();
        let measured = (x * 18.015 / 999.016 + (1.0 - x) * mass / rho60) * 1e-3;
        assert!((volume / measured - 1.0).abs() < 3e-3, "{name}: {volume} {measured}");
        let key = |k: &str| s["properties"][k].as_f64().unwrap();
        assert!(
            (key("bubblePointTemperature") - t).abs() < limit,
            "{name}: {}",
            key("bubblePointTemperature")
        );
        assert!(key("bubblePointTemperature") < key("dewPointTemperature"), "{name}");
        assert!(key("bubblePointPressure") > key("dewPointPressure"), "{name}");
    }
}
