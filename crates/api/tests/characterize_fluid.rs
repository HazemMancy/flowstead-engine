//! `characterizeFluid` (task M5A-3, D152): the compositional route returns `AssayResult`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_api::contract::AssayResult;
use serde_json::{Value, json};

fn request(package: &str, groups: Option<usize>) -> Value {
    json!({
        "propertyPackage": package,
        "groups": groups,
        "fluids": [{
            "name": "oil",
            "defined": [
                { "compound": "nitrogen", "amount": 0.5 },
                { "compound": "carbon dioxide", "amount": 2.0 },
                { "compound": "methane", "amount": 40.0 },
                { "compound": "ethane", "amount": 7.0 },
                { "compound": "propane", "amount": 5.0 },
                { "compound": "n-butane", "amount": 3.5 },
                { "compound": "n-pentane", "amount": 2.5 },
                { "compound": "n-hexane", "amount": 2.0 }
            ],
            "carbonNumbers": [
                { "carbonNumber": 7, "amount": 3.0, "molecularWeight": 96.0, "density15c": 738.0 },
                { "carbonNumber": 8, "amount": 3.2, "molecularWeight": 107.0, "density15c": 765.0 }
            ],
            "plus": { "carbonNumber": 9, "amount": 31.3, "molecularWeight": 280.0, "density15c": 875.0 }
        }]
    })
}

fn call(req: &Value) -> Value {
    serde_json::from_str(&fs_api::handle("characterizeFluid", &req.to_string())).unwrap()
}

#[test]
fn lumped_fluid_result() {
    let doc = call(&request("SRK", Some(4)));
    let r: AssayResult = serde_json::from_value(doc["result"].clone()).unwrap_or_else(|e| panic!("{doc}: {e}"));
    assert_eq!(r.hypotheticals.len(), 4);
    assert_eq!(r.pseudo_components.len(), 4);
    assert_eq!(r.composition.len(), 8 + 4);
    let z: f64 = r.composition.values().sum();
    assert!((z - 1.0).abs() < 1e-12);
    // The groups cover C7 to C80 without gaps.
    let pc = &r.pseudo_components;
    assert_eq!(pc[0].first_carbon_number, Some(7));
    assert_eq!(pc[3].last_carbon_number, Some(80));
    for w in pc.windows(2) {
        assert_eq!(w[1].first_carbon_number.unwrap(), w[0].last_carbon_number.unwrap() + 1);
    }
    for (h, p) in r.hypotheticals.iter().zip(pc) {
        assert_eq!(h.name, p.name);
        assert!(h.normal_boiling_point.unwrap() < h.critical_temperature.unwrap());
        assert!(p.methods.contains_key("carbonNumber"));
        assert_eq!(p.methods["enthalpyOfFormation"], "convention-pseudo-zero");
    }
    // Bulk C7+: the input's mole-mean molar mass is conserved by the split and the lumping.
    let m_in = (3.0 * 96.0 + 3.2 * 107.0 + 31.3 * 280.0) / 37.5;
    assert!(
        (r.molecular_weight - m_in).abs() / m_in < 1e-9,
        "{}",
        r.molecular_weight
    );
    assert!(r.watson_k > 10.0 && r.watson_k < 13.5, "{}", r.watson_k);
    assert!(r.cuts.is_empty() && r.tbp.is_empty());
    assert!(!r.methods.is_empty());
}

#[test]
fn no_groups_keeps_every_scn() {
    let doc = call(&request("Peng-Robinson", None));
    let r: AssayResult = serde_json::from_value(doc["result"].clone()).unwrap_or_else(|e| panic!("{doc}: {e}"));
    assert_eq!(r.hypotheticals.len(), 80 - 7 + 1);
}

/// PR78 (D152 Q-B10): the PR set's omega above 0.49 back-solved, below kept; Tc and Pc unchanged.
#[test]
fn pr78_backsolves_omega() {
    let get = |p: &str| -> AssayResult {
        let doc = call(&request(p, None));
        serde_json::from_value(doc["result"].clone()).unwrap_or_else(|e| panic!("{doc}: {e}"))
    };
    let (pr, pr78) = (get("Peng-Robinson"), get("PR78"));
    let mut moved = 0;
    for (a, b) in pr.hypotheticals.iter().zip(&pr78.hypotheticals) {
        assert_eq!(a.critical_temperature, b.critical_temperature);
        assert_eq!(a.critical_pressure, b.critical_pressure);
        let (wa, wb) = (a.acentric_factor.unwrap(), b.acentric_factor.unwrap());
        if wa <= 0.49 {
            assert_eq!(wa, wb, "{}", a.name);
        } else {
            assert!(wb != wa, "{}", a.name);
            moved += 1;
        }
    }
    assert!(moved > 0);
    assert!(pr78.methods.iter().any(|m| m.contains("PR78")));
}

#[test]
fn refusals() {
    for (req, code) in [
        (request("NRTL", Some(3)), "invalid_request"),
        (json!({ "propertyPackage": "SRK", "fluids": [] }), "invalid_request"),
        (json!({ "propertyPackage": "SRK" }), "invalid_request"),
    ] {
        let doc = call(&req);
        assert_eq!(doc["error"]["code"], code, "{doc}");
    }
    let mut no_density = request("SRK", None);
    no_density["fluids"][0]["plus"]
        .as_object_mut()
        .unwrap()
        .remove("density15c");
    let doc = call(&no_density);
    assert!(
        doc["error"]["message"].as_str().unwrap().contains("density15c"),
        "{doc}"
    );
}
