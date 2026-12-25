//! What is no flowsheet, what is only unfinished, and relief valves (docs/M6-DESIGN.md 5.1, 5.8, 11.2; D192).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use serde_json::{Value, json};

fn stream(id: &str) -> Value {
    json!({"id": id, "type": "material_stream", "composition": {"Methane": 0.9, "Propane": 0.1},
        "specs": {"temperature": {"si": 300.0}, "pressure": {"si": 5e6}, "molarFlow": {"si": 1.0}}})
}

fn object(id: &str, kind: &str) -> Value {
    json!({"id": id, "type": kind, "specs": {"outletPressure": {"si": 1e6}}})
}

fn solve(objects: &[Value], connections: &[(&str, i32, &str, i32)]) -> Value {
    let connections: Vec<Value> = connections
        .iter()
        .map(|(a, i, b, j)| json!({"fromObject": a, "fromPort": i, "toObject": b, "toPort": j}))
        .collect();
    let fs = json!({"propertyPackage": "PR", "compounds": ["Methane", "Propane"], "saturationFor": [],
        "objects": objects, "connections": connections});
    let doc: Value = serde_json::from_str(&fs_api::handle("solve", &fs.to_string())).unwrap();
    doc["result"].clone()
}

fn on<'a>(r: &'a Value, id: &str) -> Vec<(&'a str, &'a str)> {
    r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|m| m["objectId"] == id)
        .map(|m| (m["level"].as_str().unwrap(), m["text"].as_str().unwrap()))
        .collect()
}

const TRAIN: [(&str, i32, &str, i32); 2] = [("s", 0, "v", 0), ("v", 0, "o", 0)];

fn train() -> Vec<Value> {
    vec![
        stream("s"),
        object("v", "valve"),
        json!({"id": "o", "type": "material_stream"}),
    ]
}

/// One stream to two valves would give each the full flow: mass from nothing. Before D192 it was reported as converged.
#[test]
fn a_wrong_graph_is_invalid_and_says_why() {
    let more = [
        train(),
        vec![
            object("u", "valve"),
            json!({"id": "x", "type": "material_stream"}),
            stream("s2"),
        ],
    ]
    .concat();
    for (extra, words) in [
        (("s", 0, "u", 0), "stream 's' has two consumers, 'v' and 'u'"),
        (("u", 0, "o", 0), "stream 'o' has two sources, 'v' and 'u'"),
        (
            ("s2", 0, "v", 0),
            "streams 's' and 's2' are both on inlet port 0 of 'v'",
        ),
        (("s2", 0, "u", 4), "'u' has no inlet port 4"),
        (("u", 0, "gone", 0), "'gone', which is not an object of this flowsheet"),
        (("v", 0, "u", 0), "'v' and 'u' are joined directly"),
    ] {
        let r = solve(&more, &[&TRAIN[..], &[extra]].concat());
        assert_eq!(r["status"], "invalid", "{words}");
        assert!(r["objects"].as_object().unwrap().is_empty());
        let m = r["messages"].as_array().unwrap();
        assert!(m.len() == 1 && m[0]["level"] == "error");
        assert!(m[0]["text"].as_str().unwrap().contains(words), "{}", m[0]["text"]);
    }
}

/// What is only unfinished is solved as far as it goes.
#[test]
fn an_unfinished_flowsheet_is_not_invalid() {
    let r = solve(&train(), &[("s", 0, "v", 0)]);
    assert_eq!(r["objects"]["v"]["status"], "solved");
    let r = solve(&train()[1..], &[("v", 0, "o", 0)]);
    assert_eq!(r["status"], "failed");
    assert_eq!(on(&r, "v"), [("warning", "the valve's inlet stream is not solved")]);
}

#[test]
fn a_loop_is_never_solved() {
    let o = [
        object("v", "valve"),
        json!({"id": "a", "type": "material_stream"}),
        object("u", "valve"),
        json!({"id": "b", "type": "material_stream"}),
        stream("s"),
    ];
    let r = solve(
        &o,
        &[("v", 0, "a", 0), ("a", 0, "u", 0), ("u", 0, "b", 0), ("b", 0, "v", 0)],
    );
    assert_eq!(r["status"], "failed");
    for id in ["v", "a", "u", "b"] {
        assert_eq!(r["objects"][id]["status"], "not_solved", "{id}");
        assert!(r["objects"][id]["properties"].as_object().unwrap().is_empty());
    }
    assert_eq!(r["objects"]["s"]["status"], "solved");
}

/// A relief valve marks what it protects. It is left out with one information, does not count as a consumer, and does not fail the solve.
#[test]
fn a_relief_valve_is_left_out() {
    let o = [train(), vec![object("psv", "relief_valve")]].concat();
    let without = solve(&train(), &TRAIN);
    for extra in [vec![], vec![("s", 0, "psv", 0)], vec![("v", 0, "psv", 0)]] {
        let r = solve(&o, &[&TRAIN[..], &extra].concat());
        assert_eq!(r["status"], "converged", "{r}");
        assert_eq!(r["objects"]["psv"]["status"], "not_solved");
        assert_eq!(
            on(&r, "psv").first().unwrap(),
            &("info", "relief is a separate calculation (milestone 8)")
        );
        assert_eq!(on(&r, "psv").len(), 1);
        for id in ["s", "v", "o"] {
            assert_eq!(r["objects"][id], without["objects"][id], "{id}");
        }
    }
}

#[test]
fn a_relief_valve_in_a_flow_path_is_an_error() {
    let o = [
        stream("s"),
        object("psv", "relief_valve"),
        json!({"id": "flare", "type": "material_stream"}),
    ];
    let r = solve(&o, &[("s", 0, "psv", 0), ("psv", 0, "flare", 0)]);
    assert_eq!(r["status"], "failed");
    assert_eq!(r["objects"]["psv"]["status"], "error");
    assert_eq!(r["objects"]["flare"]["status"], "not_solved");
    assert_eq!(on(&r, "psv")[0].0, "error");
}
