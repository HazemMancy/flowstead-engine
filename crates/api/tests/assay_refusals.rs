//! What `assay` says when a curve cannot be cut (task D174): the cause, the cut's data and what to check. The curves are
//! made up.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use fs_api::handle;
use serde_json::{Value, json};

fn assay(points: &[(f64, f64)], sg: f64, ends: &str) -> Value {
    let p: Value = points.iter().map(|&(p, t)| json!({"percent": p, "value": t})).collect();
    let q = json!({"name": "x", "curveType": "tbp", "basis": "volume", "points": p, "cuts": 10,
        "bulkSpecificGravity": sg, "methods": {"ends": ends}});
    serde_json::from_str(&handle("assay", &q.to_string())).unwrap()
}

fn refused(points: &[(f64, f64)], sg: f64, ends: &str) -> String {
    let v = assay(points, sg, ends);
    v["error"]["message"]
        .as_str()
        .unwrap_or_else(|| panic!("not refused: {v}"))
        .to_string()
}

fn has(text: &str, parts: &[&str]) {
    for p in parts {
        assert!(text.contains(p), "'{p}' is not in: {text}");
    }
}

/// A light crude's curve, degrees F.
const LIGHT_F: [(f64, f64); 8] = [
    (0.0, 80.0),
    (10.0, 200.0),
    (25.0, 350.0),
    (40.0, 480.0),
    (55.0, 620.0),
    (70.0, 760.0),
    (85.0, 950.0),
    (100.0, 1300.0),
];

/// Read rightly the curve passes. Converted twice, a cut has a critical temperature below its boiling point: the refusal
/// names the cut, its data, the place and the unit to check, and converts nothing.
#[test]
fn a_curve_in_the_wrong_unit_is_refused_with_the_hint() {
    let right: Vec<(f64, f64)> = LIGHT_F.iter().map(|&(p, f)| (p, (f - 32.0) / 1.8 + 273.15)).collect();
    let v = assay(&right, 0.82, "asGiven");
    assert!(v["error"].is_null(), "{v}");
    assert!(!v.to_string().contains("watson-k-outside-range"), "{v}");
    let twice: Vec<(f64, f64)> = LIGHT_F.iter().map(|&(p, f)| (p, f * 1.8 + 32.0 + 273.15)).collect();
    let e = refused(&twice, 0.82, "asGiven");
    has(
        &e,
        &[
            "'NBP[x]",
            " boils at ",
            " with SG 0.",
            "Watson K 1",
            "8.5 to 13.5",
            "critical temperature",
            "inside the given curve",
            "degrees F",
        ],
    );
}

/// Inside the given curve too, a cut whose critical pressure is below 1 atm has no normal boiling point.
#[test]
fn a_cut_without_a_normal_boiling_point_is_refused_inside_the_curve() {
    let points = [(0.0, 700.0), (30.0, 1000.0), (60.0, 1200.0), (100.0, 1620.0)];
    let e = refused(&points, 1.05, "asGiven");
    has(
        &e,
        &[
            "critical pressure, 0.",
            "is below 1 atm",
            "no normal boiling point",
            "inside the given curve",
        ],
    );
}

/// Beyond the last given point the advice is about the end of the curve, with that point.
#[test]
fn an_extrapolated_cut_is_refused_with_the_last_given_point() {
    let points = [(5.0, 380.0), (15.0, 450.0), (30.0, 560.0), (40.0, 660.0), (50.0, 790.0)];
    let e = refused(&points, 0.90, "riazi");
    has(
        &e,
        &[
            "beyond the last given point (50.0 %, 790.0 K)",
            "give a 100 % point",
            "asGiven",
            "residue's SG",
        ],
    );
    // The advice works.
    let mut closed = points.to_vec();
    closed.insert(0, (0.0, 320.0));
    closed.push((100.0, 1088.706));
    let v = assay(&closed, 0.90, "asGiven");
    assert!(v["error"].is_null(), "{v}");
}

/// The refusals before any cut: each names its own reason and a way out.
#[test]
fn refusals_before_a_cut_name_the_way_out() {
    // Ends at 99.5 %: the ends option would not extend it, so it is not advised.
    let nearly = [(0.0, 320.0), (30.0, 480.0), (60.0, 640.0), (99.5, 900.0)];
    let e = refused(&nearly, 0.85, "riazi");
    has(
        &e,
        &[
            "no end point (100 %)",
            "at 99 % or above",
            "give a 100 % point",
            "residue's SG",
        ],
    );
    assert!(!e.contains("turn on"), "{e}");
    // Ends at 60 %, option off: the option is advised.
    let e = refused(&nearly[..3], 0.85, "asGiven");
    has(&e, &["no end point (100 %)", "turn on the Eq. 3.35 ends option"]);
    // Points that do not follow Eq. 3.35.
    let line = [
        (10.0, 350.0),
        (30.0, 420.0),
        (50.0, 475.0),
        (70.0, 510.0),
        (90.0, 545.0),
    ];
    let e = refused(&line, 0.78, "riazi");
    has(
        &e,
        &["do not follow the equation", "Give a 0 % and a 100 % point", "asGiven"],
    );
    // A bulk SG that no Watson K gives.
    let e = refused(&[(0.0, 350.0), (50.0, 400.0), (100.0, 450.0)], 0.30, "asGiven");
    has(
        &e,
        &["no Watson K between 5 and 25", "contradict each other", "degrees F"],
    );
}

/// Outside the published range of petroleum the bulk Watson K is a warning, never a refusal.
#[test]
fn an_odd_watson_k_is_a_warning() {
    let points = [(0.0, 480.0), (50.0, 500.0), (100.0, 520.0)];
    for (sg, odd) in [(0.70, true), (0.80, false)] {
        let v = assay(&points, sg, "asGiven");
        assert!(v["error"].is_null(), "{v}");
        let w = v["result"]["warnings"].to_string();
        assert_eq!(w.contains("watson-k-outside-range"), odd, "SG {sg}: {w}");
        if odd {
            has(&w, &["bulk Watson K, 13.", "8.5 to 13.5", "Whitson and Brule"]);
        }
    }
}
