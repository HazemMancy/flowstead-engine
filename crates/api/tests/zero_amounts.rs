//! A compound listed with an amount of zero changes no bit of a result (D169): every number of `solve` with it equals the
//! number without it, over single-phase, two-phase and aqueous streams, unit operations and every transport method.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use serde_json::{Value, json};

/// Compounds that differ from the rest in some method: no COSTALD constants, no transport data, polar, quantum, water,
/// the lightest or the heaviest of the list.
const EXTRA: [&str; 12] = [
    "hydrogen",
    "helium",
    "methanol",
    "ethanol",
    "monoethanolamine",
    "propylene glycol",
    "r134a",
    "water",
    "ethane",
    "n-eicosane",
    "hydrogen sulfide",
    "sulfolane",
];

type Feed = &'static [(&'static str, f64)];
const FEEDS: [Feed; 5] = [
    &[("n-pentane", 0.3), ("n-heptane", 0.4), ("n-octane", 0.3)],
    &[("propane", 0.5), ("n-butane", 0.5)],
    &[("methane", 0.2), ("n-decane", 0.8)],
    &[
        ("methane", 0.6),
        ("carbon dioxide", 0.1),
        ("n-hexane", 0.2),
        ("water", 0.1),
    ],
    &[("n-decane", 0.5), ("n-hexadecane", 0.5)],
];

/// vapourViscosity, liquidViscosity, thermalConductivity, liquidThermalConductivity.
const TRANSPORT: [[&str; 4]; 3] = [
    ["chung", "pedersenCs", "chung", "riceTeja"],
    ["leeGonzalezEakin", "lbc", "pedersenCs", "chung"],
    ["chung", "pedersenCs", "chung", "pedersenCs"],
];

/// A stream and a valve on it (half the pressure), so that the PT and the PH flash are both tested.
fn solve(
    water: &str,
    package: &str,
    feed: Feed,
    extra: Option<&str>,
    (t, p): (f64, f64),
    methods: &[&str; 4],
) -> Value {
    let mut names: Vec<&str> = feed.iter().map(|f| f.0).collect();
    let mut comp: serde_json::Map<String, Value> = feed.iter().map(|&(n, z)| (n.to_owned(), json!(z))).collect();
    if let Some(e) = extra {
        names.push(e);
        comp.insert(e.to_owned(), json!(0.0));
    }
    // The bubble and dew points are the costly part: tested on one state of each feed.
    let points = package == "pr" && (t - 420.0).abs() < 1.0 && methods == &TRANSPORT[0];
    let fs = json!({
        "saturationFor": if points { Value::Null } else { json!([]) },
        "propertyPackage": package,
        "waterHandling": water,
        "compounds": names,
        "transport": {
            "vapourViscosity": methods[0], "liquidViscosity": methods[1],
            "thermalConductivity": methods[2], "liquidThermalConductivity": methods[3]
        },
        "objects": [{
            "id": "s", "type": "material_stream",
            "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } },
            "composition": comp
        },
        { "id": "v", "type": "valve", "specs": { "outletPressure": { "si": 0.5 * p } } },
        { "id": "out", "type": "material_stream" }],
        "connections": [{ "fromObject": "s", "toObject": "v" }, { "fromObject": "v", "toObject": "out" }]
    });
    let doc: Value = serde_json::from_str(&fs_api::handle("solve", &fs.to_string())).unwrap();
    assert!(doc["error"].is_null(), "{doc}");
    doc["result"].clone()
}

/// Every number and text of `a` and `b` that differs, the entries of `extra` in compositions apart.
fn differences(path: &str, a: &Value, b: &Value, extra: &str, out: &mut Vec<String>) {
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            for k in x.keys().chain(y.keys().filter(|k| !x.contains_key(*k))) {
                // The water dew point says whether water is listed or not.
                if k.eq_ignore_ascii_case(extra) || (extra == "water" && k == "waterDew") {
                    continue;
                }
                let null = Value::Null;
                differences(
                    &format!("{path}/{k}"),
                    x.get(k).unwrap_or(&null),
                    y.get(k).unwrap_or(&null),
                    extra,
                    out,
                );
            }
        }
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => {
            for (i, (p, q)) in x.iter().zip(y).enumerate() {
                differences(&format!("{path}/{i}"), p, q, extra, out);
            }
        }
        _ if a == b => {}
        _ => out.push(format!("{path}: {a} against {b}")),
    }
}

#[test]
fn a_compound_at_zero_changes_no_bit() {
    let mut all = Vec::new();
    let mut run = |water: &str, package: &str, feed: Feed, state: (f64, f64), methods: &[&str; 4]| {
        let base = solve(water, package, feed, None, state, methods);
        assert_eq!(base["objects"]["s"]["status"], "solved", "{base}");
        for e in EXTRA {
            if feed.iter().any(|f| f.0 == e) {
                continue;
            }
            let with = solve(water, package, feed, Some(e), state, methods);
            let mut d = Vec::new();
            differences("", &with["objects"], &base["objects"], e, &mut d);
            for x in d {
                all.push(format!(
                    "{package} {water} {} + {e} {state:?} {}: {x}",
                    feed[0].0, methods[1]
                ));
            }
        }
    };
    for package in ["pr", "srk"] {
        for feed in FEEDS {
            for state in [(300.0, 1e7), (300.0, 5e5), (420.0, 2e6)] {
                for methods in &TRANSPORT {
                    run("rigorous", package, feed, state, methods);
                }
                if feed.iter().any(|f| f.0 == "water") {
                    run("free_water", package, feed, state, &TRANSPORT[0]);
                }
            }
        }
    }
    assert!(all.is_empty(), "{} differences:\n{}", all.len(), all.join("\n"));
}

/// `petroleumProperties` of a stream.
#[test]
fn petroleum_properties_ignore_a_compound_at_zero() {
    let run = |extra: Option<&str>| -> Value {
        let mut parts = vec![
            ("n-pentane", 0.2),
            ("n-heptane", 0.3),
            ("n-octane", 0.3),
            ("n-decane", 0.2),
        ];
        parts.extend(extra.map(|e| (e, 0.0)));
        let req = json!({
            "flowsheet": { "compounds": parts.iter().map(|p| p.0).collect::<Vec<_>>() },
            "composition": parts.iter().map(|p| (p.0.to_owned(), json!(p.1))).collect::<serde_json::Map<_, _>>(),
        });
        let doc: Value = serde_json::from_str(&fs_api::handle("petroleumProperties", &req.to_string())).unwrap();
        assert!(doc["error"].is_null(), "{extra:?}: {doc}");
        doc["result"].clone()
    };
    let base = run(None);
    for e in EXTRA {
        let mut d = Vec::new();
        differences("", &run(Some(e)), &base, e, &mut d);
        assert!(d.is_empty(), "{e}: {}", d.join("\n"));
    }
}
