//! Flowstead benchmarks 01, 02, 03 and 05 through `handle("solve", ...)` (task M3-7).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The recorded values in `reference/flowstead/benchmarks/*/expected.json` come from the old DWSIM-based engine:
//! black-box numbers that prove that engine's repeatability, not correctness (VALIDATION 1, D6). They are compared
//! and printed, not asserted. What is asserted: the result document is well formed; every key of the D20 rule has
//! a number or a reason; values that are inputs come back unchanged; material balances close; the same request
//! gives the same bytes.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use serde_json::Value;
use std::path::PathBuf;

fn bench(name: &str) -> (Value, Value) {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../reference/flowstead/benchmarks")
        .join(name);
    let read = |f: &str| -> Value { serde_json::from_str(&std::fs::read_to_string(dir.join(f)).unwrap()).unwrap() };
    (read("input.json"), read("expected.json"))
}

fn solve(input: &Value) -> Value {
    let doc = fs_api::handle("solve", &input["flowsheet"].to_string());
    let v: Value = serde_json::from_str(&doc).unwrap();
    assert!(v.get("error").is_none(), "{doc}");
    v["result"].clone()
}

fn at<'a>(v: &'a Value, path: &str) -> Option<&'a Value> {
    // Paths are dot separated; compound names may contain spaces but not dots.
    path.split('.').try_fold(v, |v, k| v.get(k))
}

/// Compare with the recorded DWSIM values; returns (within tolerance, total) and prints each difference.
fn compare(name: &str, result: &Value, expected: &Value) -> (usize, usize) {
    let mut ok = 0;
    let checks = expected["checks"].as_array().unwrap();
    for c in checks {
        let path = c["path"].as_str().unwrap();
        let want = c["expected"].as_f64().unwrap();
        let got = at(result, path).and_then(Value::as_f64);
        let tol = c["tol"]["abs"]
            .as_f64()
            .unwrap_or(0.0)
            .max(c["tol"]["rel"].as_f64().unwrap_or(0.0) * want.abs());
        match got {
            Some(g) if (g - want).abs() <= tol => ok += 1,
            Some(g) => println!(
                "{name} {path}: ours {g}, DWSIM {want} ({:+.3e} relative)",
                g / want - 1.0
            ),
            None => println!("{name} {path}: absent"),
        }
    }
    println!("{name}: {ok} of {} within the recorded tolerance", checks.len());
    (ok, checks.len())
}

/// Every phase key of the contract has a number or a reason (D20); flows and compositions balance.
fn check_stream(r: &Value, z_input: &Value) {
    assert_eq!(r["status"], "solved", "{r}");
    let phases = r["phases"].as_object().unwrap();
    let keys = [
        "phaseMoleFraction",
        "molarFlow",
        "massFlow",
        "volumeFlow",
        "massEnthalpy",
        "massEntropy",
        "massHeatCapacity",
        "density",
        "molecularWeight",
        "viscosity",
        "thermalConductivity",
        "surfaceTension",
        "compressibilityFactor",
    ];
    for (name, ph) in phases {
        for k in keys {
            let has_value = ph["properties"].get(k).is_some();
            let has_reason = ph.get("reasons").and_then(|x| x.get(k)).is_some();
            assert!(
                has_value ^ has_reason,
                "{name}.{k}: value {has_value}, reason {has_reason}"
            );
        }
    }
    // Overall composition is the input, normalised.
    for (c, x) in z_input.as_object().unwrap() {
        let got = phases["overall"]["composition"][c].as_f64().unwrap();
        assert!((got - x.as_f64().unwrap()).abs() < 1e-12, "{c}");
    }
    // Phase molar flows and component flows add up to the stream's.
    let n = r["properties"]["molarFlow"].as_f64().unwrap();
    let parts: Vec<&Value> = phases.iter().filter(|(k, _)| *k != "overall").map(|(_, v)| v).collect();
    let sum: f64 = parts
        .iter()
        .map(|p| p["properties"]["molarFlow"].as_f64().unwrap())
        .sum();
    assert!((sum / n - 1.0).abs() < 1e-12);
    let m: f64 = parts
        .iter()
        .map(|p| p["properties"]["massFlow"].as_f64().unwrap())
        .sum();
    assert!((m / r["properties"]["massFlow"].as_f64().unwrap() - 1.0).abs() < 1e-12);
    for c in z_input.as_object().unwrap().keys() {
        let comp: f64 = parts
            .iter()
            .map(|p| p["properties"]["phaseMoleFraction"].as_f64().unwrap() * p["composition"][c].as_f64().unwrap())
            .sum();
        assert!(
            (comp - phases["overall"]["composition"][c].as_f64().unwrap()).abs() < 1e-12,
            "{c}"
        );
    }
}

#[test]
fn benchmark_01_single_phase_gas() {
    let (input, expected) = bench("01-single-phase-gas");
    let r = solve(&input);
    assert_eq!(r["status"], "converged", "{r}");
    let gas = &r["objects"]["gas"];
    check_stream(gas, &input["flowsheet"]["objects"][0]["composition"]);
    assert_eq!(gas["properties"]["temperature"], 313.15);
    assert_eq!(gas["properties"]["pressure"], 7.0e6);
    assert_eq!(gas["properties"]["vapourFraction"], 1.0);
    assert!(gas["phases"].get("liquid1").is_none());
    assert!(
        gas["phases"]["vapour"]["properties"]["compressibilityFactor"]
            .as_f64()
            .is_some()
    );
    let (ok, n) = compare("01", &r, &expected);
    assert!(ok > 0 && n > 0);
}

/// Benchmark 02 (D125): pure water at 1 atm, vapour fraction 0 and 1, with Steam Tables (IAPWS-IF97). Asserted
/// against the benchmark's own IAPWS-IF97 references (Tsat 373.1243 K within 0.01 K, latent heat 2256.4 kJ/kg
/// within 0.1 %); the recorded DWSIM numbers are compared and printed (the liquid is liquid2 here, D106).
#[test]
fn benchmark_02_dew_bubble_point() {
    let (input, expected) = bench("02-dew-bubble-point");
    let r = solve(&input);
    assert_eq!(r["status"], "converged", "{r}");
    let (b, d) = (&r["objects"]["bubble"], &r["objects"]["dew"]);
    for (s, vf, phase, absent) in [(b, 0.0, "liquid2", "vapour"), (d, 1.0, "vapour", "liquid2")] {
        check_stream(s, &input["flowsheet"]["objects"][0]["composition"]);
        assert_eq!(s["properties"]["vapourFraction"], vf);
        assert_eq!(s["properties"]["pressure"], 101_325.0);
        assert!(
            s["phases"].get(phase).is_some() && s["phases"].get(absent).is_none(),
            "{s}"
        );
    }
    for c in expected["reference"].as_array().unwrap() {
        let path = c["path"].as_str().unwrap();
        let mut got = at(&r, path).and_then(Value::as_f64).unwrap();
        if let Some(minus) = c["minus"].as_str() {
            got -= at(&r, minus).and_then(Value::as_f64).unwrap();
        }
        let want = c["expected"].as_f64().unwrap();
        let tol = c["tol"]["abs"]
            .as_f64()
            .unwrap_or(0.0)
            .max(c["tol"]["rel"].as_f64().unwrap_or(0.0) * want.abs());
        assert!((got - want).abs() <= tol, "{}: {got} against {want}", c["label"]);
    }
    let (ok, n) = compare("02", &r, &expected);
    assert!(ok > 0 && n > 0);
    // The same request with Peng-Robinson still tests the vapour-fraction specification of the cubic path (D73).
    let mut pr = input.clone();
    pr["flowsheet"]["propertyPackage"] = "Peng-Robinson (PR)".into();
    let q = solve(&pr);
    assert_eq!(q["status"], "converged", "{q}");
    let t = |s: &Value| s["properties"]["temperature"].as_f64().unwrap();
    assert_eq!(t(&q["objects"]["bubble"]), t(&q["objects"]["dew"]));
    println!("02: IF97 Tsat {:.4} K, PR {:.4} K", t(b), t(&q["objects"]["bubble"]));
}

/// Steam Tables (IAPWS-IF97) refusals and warnings (D125): pure water only; Region 3 and 5 states an object error
/// naming the region; a (p, h) feed and a valve; options that do not apply ignored with one warning.
#[test]
fn steam_tables_rules() {
    let doc = |fs: Value| -> Value {
        let d: Value = serde_json::from_str(&fs_api::handle("solve", &fs.to_string())).unwrap();
        d["result"].clone()
    };
    let stream = |id: &str, specs: Value| {
        serde_json::json!({"id": id, "tag": id, "type": "material_stream", "specs": specs,
            "composition": {"Water": 1.0}})
    };
    let mixed = doc(
        serde_json::json!({"propertyPackage": "IAPWS-IF97", "compounds": ["Water", "Methane"],
        "objects": []}),
    );
    assert_eq!(mixed["status"], "invalid");
    assert!(mixed.to_string().contains("pure water only"));
    let basis = doc(serde_json::json!({"propertyPackage": "if97", "compounds": ["Water"],
        "enthalpyBasis": "formation", "objects": []}));
    assert_eq!(basis["status"], "invalid");
    let r = doc(serde_json::json!({
        "propertyPackage": "Steam Tables (IAPWS-IF97)", "compounds": ["Water"], "waterDew": true,
        "liquidDensity": "eos",
        "objects": [
            stream("r3", serde_json::json!({"temperature": {"si": 700.0}, "pressure": {"si": 50e6}})),
            stream("r5", serde_json::json!({"temperature": {"si": 1200.0}, "pressure": {"si": 1e6}})),
            stream("hp", serde_json::json!({"pressure": {"si": 5e6}, "massEnthalpy": {"si": 3.0e6},
                "massFlow": {"si": 2.0}})),
            {"id": "v", "tag": "V", "type": "valve", "specs": {"outletPressure": {"si": 101_325.0}}},
            {"id": "out", "tag": "OUT", "type": "material_stream", "specs": {}, "composition": {"Water": 1.0}}
        ],
        "connections": [{"fromObject": "hp", "toObject": "v"}, {"fromObject": "v", "toObject": "out"}]
    }));
    assert_eq!(r["status"], "failed", "{r}");
    assert!(r["objects"]["r3"]["error"].as_str().unwrap().contains("Region 3"));
    assert!(r["objects"]["r5"]["error"].as_str().unwrap().contains("Region 5"));
    let hp = &r["objects"]["hp"];
    check_stream(hp, &serde_json::json!({"Water": 1.0}));
    assert!((hp["properties"]["massEnthalpy"].as_f64().unwrap() / 3.0e6 - 1.0).abs() < 1e-12);
    let out = &r["objects"]["out"];
    check_stream(out, &serde_json::json!({"Water": 1.0}));
    assert!((out["properties"]["massEnthalpy"].as_f64().unwrap() / 3.0e6 - 1.0).abs() < 1e-12);
    assert!((out["properties"]["massFlow"].as_f64().unwrap() - 2.0).abs() < 1e-12);
    let warned = r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|m| m["text"].as_str().unwrap().starts_with("ignored with Steam Tables"))
        .count();
    assert_eq!(warned, 1);
    assert!(r.to_string().contains("waterDew, liquidDensity"));
}

/// D73: a feed stream given by pressure and mass enthalpy (or entropy) is the PH (PS) flash of that state: the
/// stream of benchmark 03 given by T, P and by P with its own enthalpy or entropy is the same stream.
#[test]
fn feed_by_enthalpy_or_entropy() {
    let (input, _) = bench("03-two-phase-flash");
    let base = solve(&input);
    let feed = &base["objects"]["feed"];
    let t = feed["properties"]["temperature"].as_f64().unwrap();
    for key in ["massEnthalpy", "massEntropy"] {
        let value = if key == "massEnthalpy" {
            feed["properties"]["massEnthalpy"].as_f64().unwrap()
        } else {
            feed["phases"]["overall"]["properties"]["massEntropy"].as_f64().unwrap()
        };
        let mut f = input.clone();
        let specs = f["flowsheet"]["objects"][0]["specs"].as_object_mut().unwrap();
        specs.remove("temperature");
        specs.insert(key.into(), serde_json::json!({"si": value}));
        let r = solve(&f);
        assert_eq!(r["status"], "converged", "{r}");
        let g = &r["objects"]["feed"];
        let dt = g["properties"]["temperature"].as_f64().unwrap() - t;
        let dvf = g["properties"]["vapourFraction"].as_f64().unwrap()
            - feed["properties"]["vapourFraction"].as_f64().unwrap();
        assert!(dt.abs() < 1e-6 && dvf.abs() < 1e-8, "{key}: dT {dt}, dvf {dvf}");
    }
}

#[test]
fn benchmark_03_two_phase_flash() {
    let (input, expected) = bench("03-two-phase-flash");
    let r = solve(&input);
    assert_eq!(r["status"], "converged", "{r}");
    let feed = &r["objects"]["feed"];
    check_stream(feed, &input["flowsheet"]["objects"][0]["composition"]);
    let ph = &feed["phases"];
    assert!(ph["liquid1"]["reasons"]["compressibilityFactor"]["code"] == "zVapourOnly");
    assert!(ph["overall"]["reasons"]["compressibilityFactor"]["code"] == "singlePhaseProperty");
    compare("03", &r, &expected);
}

/// Benchmark 05 and VALIDATION V028 (M3-6, D71): the valve by a PH flash at the outlet pressure. Identity
/// (blocking): outlet molar enthalpy equals the inlet's within 1e-6 J/mol, molar flow conserved to 1e-12 relative.
/// Accuracy: outlet temperature within 3 K of GERG-2008 (CoolProp 8.0.0), 290.1517 K. DWSIM's 288.0347 K is
/// compared and printed, not asserted.
#[test]
fn benchmark_05_jt_valve() {
    let (input, expected) = bench("05-jt-valve-letdown");
    let r = solve(&input);
    assert_eq!(r["status"], "converged", "{r}");
    let (hp, v, lp) = (&r["objects"]["hp"], &r["objects"]["v"], &r["objects"]["lp"]);
    let z = &input["flowsheet"]["objects"][0]["composition"];
    check_stream(hp, z);
    check_stream(lp, z);
    assert_eq!(v["status"], "solved");
    assert_eq!(v["properties"]["outletPressure"], 2.0e6);
    assert_eq!(v["properties"]["pressureDrop"], 5.0e6);
    assert_eq!(lp["properties"]["pressure"], 2.0e6);
    let molar_h = |s: &Value| {
        s["properties"]["massEnthalpy"].as_f64().unwrap()
            * s["phases"]["overall"]["properties"]["molecularWeight"]
                .as_f64()
                .unwrap()
            * 1e-3
    };
    let dh = molar_h(lp) - molar_h(hp);
    assert!(dh.abs() < 1e-6, "outlet minus inlet molar enthalpy {dh:e} J/mol");
    let (n_in, n_out) = (
        hp["properties"]["molarFlow"].as_f64().unwrap(),
        lp["properties"]["molarFlow"].as_f64().unwrap(),
    );
    assert!((n_out / n_in - 1.0).abs() <= 1e-12);
    let t_out = lp["properties"]["temperature"].as_f64().unwrap();
    println!(
        "V028: outlet {t_out:.4} K, drop {:.3} K; GERG-2008 290.1517 K ({:+.3} K); DWSIM 288.0347 K ({:+.3} K); \
         dH {dh:+.2e} J/mol",
        313.15 - t_out,
        t_out - 290.1517,
        t_out - 288.0347
    );
    assert!((t_out - 290.1517).abs() <= 3.0, "{t_out}");
    assert_eq!(lp["properties"]["vapourFraction"], 1.0);
    compare("05", &r, &expected);
}

/// A stream with no vapour reports vapourFraction 0, never "-0.0".
#[test]
fn no_negative_zero() {
    let f = r#"{"propertyPackage":"Peng-Robinson (PR)","compounds":["N-heptane"],"objects":[{"id":"s","type":"material_stream","specs":{"temperature":{"si":298.15},"pressure":{"si":1e6}},"composition":{"N-heptane":1}}]}"#;
    let doc = fs_api::handle("solve", f);
    assert!(doc.contains("\"vapourFraction\":0.0"), "{doc}");
    assert!(!doc.contains("-0.0"), "{doc}");
}

#[test]
fn same_request_same_bytes() {
    let (input, _) = bench("03-two-phase-flash");
    let f = input["flowsheet"].to_string();
    assert_eq!(fs_api::handle("solve", &f), fs_api::handle("solve", &f));
}

#[test]
fn requests_that_cannot_be_modelled() {
    let doc = |m: &str, p: &str| -> Value { serde_json::from_str(&fs_api::handle(m, p)).unwrap() };
    assert_eq!(doc("solve", "{not json")["error"]["code"], "invalid_request");
    assert_eq!(doc("exportDwsim", "{}")["error"]["code"], "unsupported");
    assert_eq!(doc("phaseEnvelope", "{}")["error"]["code"], "not_implemented");
    assert_eq!(doc("nonsense", "{}")["error"]["code"], "unknown_method");
    assert_eq!(doc("ping", "")["result"]["status"], "ok");
    let bad = r#"{"propertyPackage":"NRTL","compounds":["Methane"],"objects":[]}"#;
    let r = doc("solve", bad);
    assert_eq!(r["result"]["status"], "invalid");
    let unknown = r#"{"propertyPackage":"Peng-Robinson (PR)","compounds":["Unobtainium"],"objects":[]}"#;
    assert_eq!(doc("solve", unknown)["result"]["status"], "invalid");
}
