//! Temperatures past the alpha function's zero, through the API (D160).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::panic)]

use fs_flash::{
    EnergyFlashOptions, FlashError, FlashOptions, SaturationOptions, WaterHandling, alpha_limit, flash_p_vf,
    flash_ph_water, flash_ps_water, flash_pt, stability, stream_props,
};
use fs_thermo::{CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, quantum_gas};
use serde_json::{Value, json};
use std::path::Path;

fn read(path: &str) -> Value {
    let file = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation")
        .join(path);
    serde_json::from_str(&std::fs::read_to_string(file).unwrap()).unwrap()
}

/// The R17b fluid (Pedersen et al. 2024 Table 5.4, three groups) as a flowsheet with one stream.
fn r17b(specs: Value) -> Value {
    let case = read("cases/m5a/V068-identities-table-5.4-pr-lumped.json");
    let request = case["input"]["fluid"]["characterizeFluid"].to_string();
    let doc: Value = serde_json::from_str(&fs_api::handle("characterizeFluid", &request)).unwrap();
    let r = &doc["result"];
    let names: Vec<&String> = r["composition"].as_object().unwrap().keys().collect();
    json!({
        "propertyPackage": "Peng-Robinson (PR)", "compounds": names, "hypotheticals": r["hypotheticals"],
        "objects": [{ "id": "s", "type": "material_stream", "specs": specs, "composition": r["composition"] }],
        "connections": []
    })
}

fn methane_decane(specs: Value) -> Value {
    json!({
        "propertyPackage": "SRK", "compounds": ["Methane", "N-decane"],
        "objects": [{ "id": "s", "type": "material_stream", "specs": specs,
            "composition": { "Methane": 0.6, "N-decane": 0.4 } }],
        "connections": []
    })
}

fn package(fs: &Value) -> (CubicPackage, Vec<f64>) {
    let pkg = fs_api::package(&serde_json::from_value(fs.clone()).unwrap()).unwrap();
    let comp = fs["objects"][0]["composition"].as_object().unwrap();
    let z = fs["compounds"].as_array().unwrap().iter();
    (pkg, z.map(|n| comp[n.as_str().unwrap()].as_f64().unwrap()).collect())
}

fn solve(fs: &Value) -> Value {
    serde_json::from_str::<Value>(&fs_api::handle("solve", &fs.to_string())).unwrap()["result"].clone()
}

fn has_info(r: &Value, parts: &[&str]) -> bool {
    r["messages"].as_array().unwrap().iter().any(|m| {
        let text = m["text"].as_str().unwrap();
        m["level"] == "info" && parts.iter().all(|p| text.contains(p))
    })
}

/// The refusal in plain words on the object; the temperature found and the component in an info message.
#[test]
fn refused_with_the_detail_in_a_message() {
    let at = |p: f64| json!({ "pressure": { "si": p }, "vapourFraction": { "si": 0.0 }, "molarFlow": { "si": 1.0 } });
    let free_water = |mut fs: Value| {
        fs["waterHandling"] = json!("free_water");
        fs
    };
    for (fs, component) in [
        (r17b(at(1.0e9)), "C19-C80"),
        (methane_decane(at(2.0e9)), "N-decane"),
        (free_water(r17b(at(1.0e9))), "C19-C80"),
        (free_water(methane_decane(at(2.0e9))), "N-decane"),
    ] {
        let r = solve(&fs);
        let text = r["objects"]["s"].to_string();
        assert_ne!(r["objects"]["s"]["status"], "solved", "{text}");
        assert!(text.contains("No physical saturation state was found there"), "{text}");
        assert!(
            has_info(&r, &["solution only at", "not reported", component, "reaches zero at"]),
            "{}",
            r["messages"]
        );
    }
}

/// A PT flash at the user's temperature keeps its result, with an info message past the limit and none below it.
#[test]
fn a_given_temperature_past_the_limit_is_told() {
    let at = |t: f64| {
        methane_decane(json!({ "temperature": { "si": t }, "pressure": { "si": 1.0e6 }, "molarFlow": { "si": 1.0 } }))
    };
    let limit = {
        let (pkg, z) = package(&at(300.0));
        alpha_limit(&pkg.eos, &z).unwrap().t
    };
    for (t, told) in [(300.0, false), (limit - 1.0, false), (limit + 1.0, true)] {
        let r = solve(&at(t));
        assert_eq!(r["objects"]["s"]["status"], "solved", "{t} K: {r}");
        assert_eq!(
            has_info(&r, &["beyond the range", "N-decane"]),
            told,
            "{t} K: {}",
            r["messages"]
        );
    }
}

/// PH and PS at 1 and 2 GPa: the phases of the temperature the property came from, one but for 110 K, up to the 3000 K cap; a
/// property from 120,000 K is refused, never answered with a split state. No standard trial splits the feed from 110 K to the
/// limit.
#[test]
fn ph_and_ps_at_the_same_pressures() {
    for fs in [r17b(json!({})), methane_decane(json!({}))] {
        let (pkg, z) = package(&fs);
        let limit = alpha_limit(&pkg.eos, &z).unwrap().t;
        let e = EnergyFlashOptions::default();
        for p in [1.0e9, 2.0e9] {
            for t in [110.0, 300.0, 1000.0, 1800.0, 2900.0, 1.2e5] {
                let f = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
                // At 110 K the gas drops 0.6 % of a second phase rich in carbon dioxide, G/RT 0.001 lower (D233).
                assert!(f.phases.len() == 1 || !(111.0..3000.0).contains(&t), "{t} K, {p} Pa");
                let s = stream_props(&pkg, &f).unwrap();
                for r in [
                    flash_ph_water(&pkg, p, s.overall.h, &z, &e, WaterHandling::Rigorous),
                    flash_ps_water(&pkg, p, s.overall.s, &z, &e, WaterHandling::Rigorous),
                ] {
                    match r {
                        Ok(r) if t < 3000.0 => {
                            assert_eq!(r.flash.phases.len(), f.phases.len());
                            assert!((r.flash.t - t).abs() < 1e-4, "{} against {t}", r.flash.t);
                        }
                        Err(FlashError::SpecNotReachable { .. }) if t > 3000.0 => {}
                        other => panic!("{t} K, {p} Pa: {other:?}"),
                    }
                }
            }
            let mut t = 110.0;
            while t < limit {
                let r = stability(&pkg.eos, t, p, &z, &FlashOptions::default().stability).unwrap();
                assert!(r.is_stable(), "{t} K, {p} Pa");
                t *= 1.1;
            }
        }
        assert!(matches!(
            flash_p_vf(&pkg.eos, 2.0e9, 0.0, &z, &SaturationOptions::default()),
            Err(FlashError::NoPhysicalSaturation { .. })
        ));
    }
}

/// Over the compound database the zero is at least 2.5 times the critical temperature; hydrogen and helium have none.
#[test]
fn the_limit_over_the_database() {
    let mut lowest = f64::INFINITY;
    for c in fs_components::Database::builtin().compounds() {
        for family in [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk] {
            let constants = CubicConstants {
                tc: c.tc.value,
                pc: c.pc.value,
                omega: c.omega.value,
                water: c.cas == "7732-18-5",
            };
            let mut cfg = EosConfig::new(family, 1);
            cfg.quantum[0] = quantum_gas(c.cas, c.molar_mass.value);
            match CubicEos::new(vec![constants], cfg).unwrap().alpha_zero(0) {
                Some(t) => lowest = lowest.min(t / c.tc.value),
                None => assert!(["1333-74-0", "7440-59-7"].contains(&c.cas), "{}", c.name),
            }
        }
    }
    assert!((2.51..2.52).contains(&lowest), "{lowest}");
}
