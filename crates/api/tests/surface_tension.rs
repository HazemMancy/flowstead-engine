//! Surface tension and water transport through `api.solve` (task M5-4, D145): Macleod-Sugden / Weinaug-Katz for
//! hydrocarbon liquids against the vapour; IAPWS R1-76(2014) and R12-08 for water (Steam Tables, aqueous liquid2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_transport::water_iapws;
use serde_json::{Value, json};

fn solve(fs: &Value) -> Value {
    let doc = fs_api::handle("solve", &fs.to_string());
    let v: Value = serde_json::from_str(&doc).unwrap();
    assert!(v.get("error").is_none(), "{doc}");
    v["result"].clone()
}

fn stream(pkg: &str, comps: &[&str], z: &[f64], t: f64, p: f64) -> Value {
    let composition: serde_json::Map<String, Value> =
        comps.iter().zip(z).map(|(c, x)| ((*c).to_string(), json!(x))).collect();
    json!({
        "propertyPackage": pkg,
        "compounds": comps,
        "objects": [{
            "id": "s", "type": "material_stream",
            "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } },
            "composition": composition
        }],
        "connections": []
    })
}

fn phase<'a>(r: &'a Value, ph: &str) -> &'a Value {
    &r["objects"]["s"]["phases"][ph]
}

/// Database parachors (data/transport/parachor.toml): Methane 72.6 (Quayle 1953 Table 26), n-hexane 270.8
/// (Quayle 1953 Table 6).
fn parachor(name: &str) -> f64 {
    match name {
        "Methane" => 72.6,
        "N-hexane" => 270.8,
        "Propane" => 150.8,
        _ => panic!("{name}"),
    }
}

/// Weinaug-Katz Eq. 6 recomputed from the reported phase compositions and densities (identity, 1e-12 relative).
fn hand_sigma(r: &Value, comps: &[&str]) -> f64 {
    let (l, v) = (phase(r, "liquid1"), phase(r, "vapour"));
    // kg/m3 over g/mol is 1e3 mol/m3, so x 1e-3 gives mol/cm3.
    let rho = |p: &Value| {
        p["properties"]["density"].as_f64().unwrap() / p["properties"]["molecularWeight"].as_f64().unwrap() * 1e-3
    };
    let (dl, dv) = (rho(l), rho(v));
    let s: f64 = comps
        .iter()
        .map(|c| {
            let x = l["composition"][*c].as_f64().unwrap();
            let y = v["composition"][*c].as_f64().unwrap();
            parachor(c) * (dl * x - dv * y)
        })
        .sum();
    s * s * s * s * 1e-3
}

#[test]
fn hydrocarbon_liquid_against_vapour() {
    let comps = ["Methane", "N-hexane"];
    let r = solve(&stream("Peng-Robinson (PR)", &comps, &[0.5, 0.5], 300.0, 1e6));
    let got = phase(&r, "liquid1")["properties"]["surfaceTension"].as_f64().unwrap();
    let hand = hand_sigma(&r, &comps);
    assert!((got - hand).abs() <= 1e-9 * hand, "{got} vs {hand}");
    // n-hexane near 300 K with some methane: below pure hexane's 0.0179 N/m, well above 0.
    assert!(got > 0.008 && got < 0.018, "{got}");
    assert_eq!(
        phase(&r, "vapour")["reasons"]["surfaceTension"]["code"],
        "singlePhaseProperty"
    );
    // Component order does not change the value (V061, 1e-12).
    let r2 = solve(&stream(
        "Peng-Robinson (PR)",
        &["N-hexane", "Methane"],
        &[0.5, 0.5],
        300.0,
        1e6,
    ));
    let got2 = phase(&r2, "liquid1")["properties"]["surfaceTension"].as_f64().unwrap();
    assert!((got - got2).abs() <= 1e-12 * got, "{got} vs {got2}");
}

#[test]
fn no_vapour_and_missing_parachor_are_reasons() {
    let r = solve(&stream("Peng-Robinson (PR)", &["N-hexane"], &[1.0], 300.0, 1e6));
    let reason = &phase(&r, "liquid1")["reasons"]["surfaceTension"];
    assert_eq!(reason["code"], "notApplicable");
    assert!(
        reason["text"]
            .as_str()
            .unwrap()
            .contains("lighter coexisting non-aqueous phase"),
        "{reason}"
    );
    // Helium has no parachor (D145 Q2b): refused, named.
    let r = solve(&stream(
        "Peng-Robinson (PR)",
        &["Helium", "N-hexane"],
        &[0.3, 0.7],
        300.0,
        1e6,
    ));
    let reason = &phase(&r, "liquid1")["reasons"]["surfaceTension"];
    assert_eq!(reason["code"], "missingData");
    assert!(
        reason["text"].as_str().unwrap().contains("Helium has no parachor"),
        "{reason}"
    );
}

#[test]
fn steam_tables_water() {
    // Compressed liquid at 25 C, 1 bar: one liquid2 phase.
    let r = solve(&stream("IAPWS-IF97", &["Water"], &[1.0], 298.15, 1e5));
    let l = &phase(&r, "liquid2")["properties"];
    let rho = l["density"].as_f64().unwrap();
    // The reported density is 1/v, so the identity holds to rounding (1e-12).
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
    assert!(close(
        l["viscosity"].as_f64().unwrap(),
        water_iapws::viscosity_t_rho(298.15, rho)
    ));
    assert!((l["viscosity"].as_f64().unwrap() * 1e6 - 890.0).abs() < 2.0);
    // R1-76(2014) Table 1 at 25 C: 71.97 mN/m.
    assert!((l["surfaceTension"].as_f64().unwrap() * 1e3 - 71.97).abs() <= 0.005);
    // Superheated steam at 200 C, 1 bar: viscosity from the IF97 vapour density; no surface tension.
    let r = solve(&stream("IAPWS-IF97", &["Water"], &[1.0], 473.15, 1e5));
    let v = phase(&r, "vapour");
    let rho = v["properties"]["density"].as_f64().unwrap();
    assert!(close(
        v["properties"]["viscosity"].as_f64().unwrap(),
        water_iapws::viscosity_t_rho(473.15, rho)
    ));
    assert_eq!(v["reasons"]["surfaceTension"]["code"], "singlePhaseProperty");
    // Between IF97's 273.15 K and the releases' triple point 273.16 K: both refused, naming the bound (Q4a, Q4d).
    let r = solve(&stream("IAPWS-IF97", &["Water"], &[1.0], 273.155, 1e5));
    for k in ["viscosity", "surfaceTension"] {
        let reason = &phase(&r, "liquid2")["reasons"][k];
        assert_eq!(reason["code"], "outOfRange", "{k}");
        assert!(reason["text"].as_str().unwrap().contains("273.16"), "{reason}");
    }
}

#[test]
fn aqueous_liquid_of_a_mixture() {
    let r = solve(&stream(
        "Peng-Robinson (PR)",
        &["Methane", "Water"],
        &[0.5, 0.5],
        300.0,
        5e6,
    ));
    let a = &phase(&r, "liquid2")["properties"];
    assert_eq!(
        a["viscosity"].as_f64().unwrap(),
        water_iapws::aqueous_liquid_viscosity(300.0, 5e6).unwrap()
    );
    against_gas(&r, 300.0, 5e6);
}

/// The tension of `liquid2` is that against the vapour (D178): Whitson and Brule's rule by hand from the reported density and composition, a gas
/// above 1.4 times its critical temperature.
fn against_gas(r: &Value, t: f64, p: f64) {
    let sw = water_iapws::surface_tension(t).unwrap();
    let v = phase(r, "vapour");
    let y = v["composition"]["Water"].as_f64().unwrap();
    let d = (fs_thermo::if97::region1(t, p).density() - v["properties"]["density"].as_f64().unwrap()) * 1e-3;
    let hand = y * sw + (1.0 - y) * (0.015 + (sw - 0.015) * d);
    let got = phase(r, "liquid2")["properties"]["surfaceTension"].as_f64().unwrap();
    assert!((got / hand - 1.0).abs() < 1e-12 && got < 0.99 * sw, "{got} {hand}");
}

/// A `liquid2` that is the denser of two hydrocarbon liquids (D91) is not aqueous: no pure-water values (D145).
/// Carbon dioxide / n-hexadecane at 290 K, 120 bar splits into two liquids, both below their critical temperatures; the
/// one with more n-hexadecane has the higher reported density. (Methane / n-decane at 100 F, 3000 psia, used here before D163, is a gas
/// above its critical temperature beside a liquid.)
#[test]
fn hydrocarbon_liquid2_is_not_water() {
    let r = solve(&stream(
        "Peng-Robinson (PR)",
        &["Carbon dioxide", "N-hexadecane"],
        &[0.8, 0.2],
        290.0,
        1.2e7,
    ));
    assert!(r["objects"]["s"]["phases"].get("vapour").is_none(), "{r}");
    let l2 = phase(&r, "liquid2");
    assert!(l2["composition"]["N-hexadecane"].as_f64().unwrap() > 0.2, "{l2}");
    // No vapour: the denser phase has its surface tension against the lighter (ruling (b)), Weinaug-Katz, never
    // IAPWS water's 0.07 N/m; the lighter phase has a reason.
    let l1 = phase(&r, "liquid1");
    let st = l2["properties"]["surfaceTension"]
        .as_f64()
        .expect("denser phase has a value");
    assert!(st > 0.0 && st < 0.01, "{st}");
    assert_eq!(l1["reasons"]["surfaceTension"]["code"], "notApplicable", "{l1}");
    assert!(
        l1["reasons"]["surfaceTension"]["text"]
            .as_str()
            .unwrap()
            .contains("denser coexisting")
    );
    // Viscosity by the hydrocarbon liquid method (Pedersen corresponding states, M5-2), not IAPWS R12-08.
    let mu = l2["properties"]["viscosity"]
        .as_f64()
        .expect("liquid2 viscosity is a value");
    let water = water_iapws::aqueous_liquid_viscosity(290.0, 1.2e7).unwrap();
    assert!((mu - water).abs() > 0.1 * water, "{mu} vs water {water}");
    assert!(l2["reasons"].get("viscosity").is_none(), "{l2}");
}

/// Three phases: vapour, hydrocarbon liquid and water. The hydrocarbon liquid against the vapour; the aqueous phase
/// against the vapour too (D178); the vapour a reason (D145, ruling (b)).
#[test]
fn three_phases_with_water() {
    let comps = ["Methane", "N-decane", "Water"];
    let r = solve(&stream("Peng-Robinson (PR)", &comps, &[0.4, 0.3, 0.3], 320.0, 2e6));
    let phases = r["objects"]["s"]["phases"].as_object().unwrap();
    assert!(
        phases.contains_key("vapour") && phases.contains_key("liquid1") && phases.contains_key("liquid2"),
        "{phases:?}"
    );
    let l1 = phase(&r, "liquid1")["properties"]["surfaceTension"].as_f64().unwrap();
    assert!(l1 > 0.01 && l1 < 0.03, "{l1}");
    against_gas(&r, 320.0, 2e6);
    assert_eq!(
        phase(&r, "vapour")["reasons"]["surfaceTension"]["code"],
        "singlePhaseProperty"
    );
}
