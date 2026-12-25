//! D171 through the API: viscosity and conductivity of a dense fluid do not depend on the name of its phase.
#![allow(clippy::unwrap_used, reason = "test file")]

use serde_json::{Value, json};

/// (phase name, viscosity Pa s, conductivity W/(m K)) of the only phase of a stream.
fn solve(package: &str, z: &[(&str, f64)], t: f64, p: f64) -> (String, f64, Option<f64>) {
    let names: Vec<&str> = z.iter().map(|c| c.0).collect();
    let composition: serde_json::Map<String, Value> = z.iter().map(|c| (c.0.to_string(), json!(c.1))).collect();
    let request = json!({
        "propertyPackage": package,
        "compounds": names,
        "saturationFor": [],
        "objects": [{
            "id": "s", "type": "material_stream",
            "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } },
            "composition": composition
        }]
    });
    let doc: Value = serde_json::from_str(&fs_api::handle("solve", &request.to_string())).unwrap();
    let phases = doc["result"]["objects"]["s"]["phases"].as_object().unwrap().clone();
    let one: Vec<_> = phases.iter().filter(|(k, _)| *k != "overall").collect();
    assert_eq!(one.len(), 1, "{t} K, {p} Pa: {phases:?}");
    let q = &one[0].1["properties"];
    (
        one[0].0.clone(),
        q["viscosity"].as_f64().unwrap(),
        q["thermalConductivity"].as_f64(),
    )
}

/// Within 0.002 K of the temperature where the name changes from liquid to vapour both properties change by less than
/// 0.2 %; before D171 the viscosity of carbon dioxide fell by up to 39 % there.
#[test]
fn no_step_where_the_name_changes() {
    let co2 = [("Carbon dioxide", 1.0)];
    let impure = [("Carbon dioxide", 0.95), ("Nitrogen", 0.05)];
    let rich = [
        ("Methane", 0.70),
        ("Ethane", 0.12),
        ("Propane", 0.08),
        ("N-butane", 0.05),
        ("N-pentane", 0.03),
        ("N-hexane", 0.02),
    ];
    for package in ["pr", "srk"] {
        for (z, p) in [(&co2[..], 1.1e7), (&impure[..], 1.3e7), (&rich[..], 2.5e7)] {
            let (mut lo, mut hi) = (230.0, 400.0);
            assert!(solve(package, z, lo, p).0.starts_with("liquid"));
            assert_eq!(solve(package, z, hi, p).0, "vapour");
            while hi - lo > 0.002 {
                let t = 0.5 * (lo + hi);
                if solve(package, z, t, p).0 == "vapour" {
                    hi = t;
                } else {
                    lo = t;
                }
            }
            let (a, b) = (solve(package, z, lo, p), solve(package, z, hi, p));
            assert!((b.1 / a.1 - 1.0).abs() < 2e-3, "{package} {lo}: {a:?} {b:?}");
            let (ka, kb) = (a.2.unwrap(), b.2.unwrap());
            assert!((kb / ka - 1.0).abs() < 2e-3, "{package} {lo}: {a:?} {b:?}");
        }
    }
}

/// Dense carbon dioxide against the reference equations (CoolProp 8.0.0: Laesecke and Muzny 2017, Huber et al. 2016).
#[test]
fn dense_carbon_dioxide() {
    for (t, p, mu, k) in [
        (290.0, 1.0e+07, 8.7392e-05, 0.1002),
        (303.0, 1.0e+07, 6.6971e-05, 0.0844),
        (305.0, 1.0e+07, 6.3605e-05, 0.0818),
        (300.0, 2.0e+07, 9.4049e-05, 0.1060),
        (320.0, 2.0e+07, 7.2476e-05, 0.0888),
    ] {
        for package in ["pr", "srk"] {
            let v = solve(package, &[("Carbon dioxide", 1.0)], t, p);
            let (dm, dk) = (v.1 / mu - 1.0, v.2.unwrap() / k - 1.0);
            assert!(dm.abs() < 0.15 && dk.abs() < 0.15, "{package} {t} K: {dm:+.3} {dk:+.3}");
        }
    }
}
