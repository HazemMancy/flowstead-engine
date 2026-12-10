//! `assay` API (task M5A-2, D154): the request shape, the shared `AssayResult`, and the refusals.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_api::contract::AssayResult;
use fs_api::handle;
use serde_json::{Value, json};

fn crude() -> Value {
    json!({
        "name": "crude",
        "curveType": "tbp",
        "basis": "volume",
        "points": [
            {"percent": 0.0, "value": 300.0}, {"percent": 10.0, "value": 370.0}, {"percent": 30.0, "value": 470.0},
            {"percent": 50.0, "value": 560.0}, {"percent": 70.0, "value": 660.0}, {"percent": 90.0, "value": 790.0},
            {"percent": 100.0, "value": 900.0}
        ],
        "bulkSpecificGravity": 0.85,
        "cuts": 8
    })
}

fn ok(req: &Value) -> AssayResult {
    let out: Value = serde_json::from_str(&handle("assay", &req.to_string())).unwrap();
    assert!(out.get("error").is_none(), "{out}");
    serde_json::from_value(out["result"].clone()).unwrap()
}

fn refused(req: &Value) -> String {
    let out: Value = serde_json::from_str(&handle("assay", &req.to_string())).unwrap();
    assert_eq!(out["error"]["code"], "invalid_request", "{out}");
    out["error"]["message"].as_str().unwrap().to_string()
}

#[test]
fn cuts_a_curve_into_the_shared_result() {
    let r = ok(&crude());
    assert_eq!(r.cuts.len(), 8);
    assert_eq!(r.hypotheticals.len(), 8);
    assert_eq!(r.pseudo_components.len(), 8);
    let vol: f64 = r.cuts.iter().map(|c| c.fraction).sum();
    let mole: f64 = r.composition.values().sum();
    assert!((vol - 1.0).abs() < 1e-12 && (mole - 1.0).abs() < 1e-12);
    // one Watson K matched to bulk SG (volume-additive)
    let sg: f64 = r.cuts.iter().map(|c| c.fraction * c.specific_gravity).sum();
    assert!((sg - 0.85).abs() < 1e-10, "{sg}");
    assert!((r.specific_gravity - 0.85).abs() < 1e-10);
    for (c, h) in r.cuts.iter().zip(&r.hypotheticals) {
        assert_eq!(c.name, h.name);
        assert!(c.start_temperature.unwrap() < c.normal_boiling_point);
        assert!(c.normal_boiling_point < c.end_temperature.unwrap());
        assert!(h.critical_temperature.unwrap() > c.normal_boiling_point);
        // One Kw for every cut (Q-A9): (1.8 Tb)^(1/3) / SG the same, checked as SG^3 Tb^-1 constant.
        let first = &r.cuts[0];
        let cube = |x: f64| x * x * x;
        let k0 = cube(first.specific_gravity) / first.normal_boiling_point;
        assert!((cube(c.specific_gravity) / c.normal_boiling_point / k0 - 1.0).abs() < 1e-10);
    }
    // The bulk Kw is by MeABP (shared definition, D154), inside the range of petroleum fractions.
    assert!(r.watson_k > 10.0 && r.watson_k < 13.5, "{}", r.watson_k);
    assert!(r.pseudo_components.iter().all(|p| p.carbon_number.is_some()));
    assert!(!r.tbp.is_empty());
}

#[test]
fn light_ends_enter_the_composition() {
    let mut req = crude();
    req["lightEnds"] = json!({"Propane": 0.01, "n-Butane": 0.02});
    let r = ok(&req);
    assert_eq!(r.composition.len(), 10);
    let mole: f64 = r.composition.values().sum();
    assert!((mole - 1.0).abs() < 1e-12);
    assert!(r.composition.keys().any(|k| k.to_ascii_lowercase().contains("propane")));
}

#[test]
fn refusals() {
    let mut a = crude();
    a["points"] = json!([]);
    assert!(refused(&a).contains("not built"));
    let mut b = crude();
    b["gravity"] = json!([{"percent": 50.0, "value": 0.8}]);
    assert!(refused(&b).contains("at least two points"));
    let mut c = crude();
    c["cutTemperatures"] = json!([400.0, 500.0]);
    assert!(refused(&c).contains("not both"));
    let mut d = crude();
    d.as_object_mut().unwrap().remove("bulkSpecificGravity");
    refused(&d);
    let mut e = crude();
    e["points"].as_array_mut().unwrap().pop();
    assert!(refused(&e).contains("end"));
    let mut f = crude();
    f["methods"] = json!({"critical": "nope"});
    assert!(refused(&f).contains("methods.critical"));
}

#[test]
fn residue_and_start_at_light_ends() {
    // An assay in Table 4.3's shape: light ends beside a TBP curve without its 0 % point, open above 90 %.
    let req = json!({
        "name": "crude",
        "points": [
            {"percent": 10.0, "value": 360.0}, {"percent": 30.0, "value": 450.0}, {"percent": 50.0, "value": 540.0},
            {"percent": 70.0, "value": 640.0}, {"percent": 90.0, "value": 760.0}
        ],
        "bulkSpecificGravity": 0.86,
        "lightEnds": {"n-butane": 0.01, "n-pentane": 0.02},
        "startAtLightEnds": true,
        "residueApiGravity": 12.9,
        "cuts": 6
    });
    let r = ok(&req);
    assert_eq!(r.cuts.len(), 7);
    let res = r.cuts.last().unwrap();
    assert!(res.name.starts_with("RES[crude]") && res.end_temperature.is_none());
    assert!((res.specific_gravity - 141.5 / (12.9 + 131.5)).abs() < 1e-12);
    // 10 % of the curve material, which is 97 % of the sample by volume (3 % light ends beside it).
    assert!((res.fraction - 0.1 * 0.97).abs() < 1e-12);
    assert!(r.warnings.iter().any(|w| w.starts_with("start-at-heaviest-light-end")));
    assert!(r.warnings.iter().any(|w| w.starts_with("residue-tb-kw-equal")));
    let mole: f64 = r.composition.values().sum();
    assert!((mole - 1.0).abs() < 1e-12);
    // With its MW the residue's Tb follows from it; residue SG twice, or on a closed curve, is refused.
    let mut m = req.clone();
    m["residueMolecularWeight"] = json!(600.0);
    assert!((ok(&m).cuts.last().unwrap().molecular_weight - 600.0).abs() < 1e-9);
    let mut both = req.clone();
    both["residueSpecificGravity"] = json!(0.98);
    assert!(refused(&both).contains("not both"));
    let mut d86 = req.clone();
    d86["curveType"] = json!("d86");
    assert!(refused(&d86).contains("TBP curve only"));
    assert!(
        refused(&{
            let mut c = crude();
            c["residueSpecificGravity"] = json!(0.98);
            c
        })
        .contains("reaches 100 %")
    );
}

/// D154 Q-E7: an SG curve over the whole curve sets every cut's SG (its volume average on a volume curve, linear
/// here, so the cut's mid-percent value); the bulk SG is then compared, not matched (Q-E12).
#[test]
fn gravity_curve_sets_the_cut_sg() {
    let mut a = crude();
    a["gravity"] = json!([{"percent": 0.0, "value": 0.70}, {"percent": 100.0, "value": 1.0}]);
    let r = ok(&a);
    let mut lo = 0.0;
    for c in &r.cuts {
        let mid = lo + 50.0 * c.fraction;
        assert!(
            (c.specific_gravity - (0.70 + 0.003 * mid)).abs() < 1e-12,
            "{}",
            c.specific_gravity
        );
        lo += 100.0 * c.fraction;
    }
    assert!(
        r.warnings.iter().any(|w| w.starts_with("bulk-sg-compared")),
        "{:?}",
        r.warnings
    );
}
