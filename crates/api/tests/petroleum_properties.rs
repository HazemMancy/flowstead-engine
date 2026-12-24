//! `petroleumProperties` (task M5A-5, D157): the contract, the round trip with `assay`, every refusal and warning.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_api::contract::{DistillationCurveResult, PetroleumPropertiesResult};
use fs_api::handle;
use serde_json::{Value, json};

fn call(method: &str, req: &Value) -> Value {
    serde_json::from_str(&handle(method, &req.to_string())).unwrap()
}

fn ok(req: &Value) -> PetroleumPropertiesResult {
    let out = call("petroleumProperties", req);
    assert!(out.get("error").is_none(), "{out}");
    serde_json::from_value(out["result"].clone()).unwrap()
}

fn refused(req: &Value) -> String {
    let out = call("petroleumProperties", req);
    assert_eq!(out["error"]["code"], "invalid_request", "{out}");
    out["error"]["message"].as_str().unwrap().to_string()
}

fn curve<'a>(r: &'a PetroleumPropertiesResult, kind: &str) -> Option<&'a DistillationCurveResult> {
    r.curves.iter().find(|c| c.kind == kind)
}

fn at(c: &DistillationCurveResult, p: f64) -> f64 {
    c.points.iter().find(|q| q.percent == p).unwrap().value
}

fn warned(r: &PetroleumPropertiesResult, code: &str) -> Option<String> {
    r.warnings.iter().find(|w| w.starts_with(&format!("{code}:"))).cloned()
}

/// A stream of database compounds.
fn stream(parts: &[(&str, f64)]) -> Value {
    json!({
        "flowsheet": {"compounds": parts.iter().map(|p| p.0).collect::<Vec<_>>()},
        "composition": parts.iter().map(|p| (p.0.to_string(), json!(p.1))).collect::<serde_json::Map<_, _>>(),
    })
}

/// The stream of an assay's whole sample, as Flowstead sends it.
fn assay_stream(assay: &Value) -> Value {
    let out = call("assay", assay);
    assert!(out.get("error").is_none(), "{out}");
    let r = &out["result"];
    json!({
        "flowsheet": {
            "propertyPackage": "Peng-Robinson (PR)",
            "compounds": r["composition"].as_object().unwrap().keys().collect::<Vec<_>>(),
            "hypotheticals": r["hypotheticals"],
        },
        "composition": r["composition"],
        "tbpBasis": "volume",
    })
}

fn kerosene() -> Value {
    let points: Value = [
        (0.0, 440.0),
        (10.0, 452.0),
        (30.0, 467.0),
        (50.0, 480.0),
        (70.0, 496.0),
        (90.0, 516.0),
        (100.0, 530.0),
    ]
    .iter()
    .map(|&(p, t)| json!({"percent": p, "value": t}))
    .collect();
    json!({"name": "k", "curveType": "d86", "bulkSpecificGravity": 0.81, "cuts": 20, "points": points})
}

/// D86 in, D86 out, through `assay` and back (V071 has the bands; this is the API path).
#[test]
fn assay_round_trip() {
    let r = ok(&assay_stream(&kerosene()));
    let d86 = curve(&r, "d86").unwrap();
    assert_eq!(
        (d86.basis.as_str(), d86.pressure, d86.points.len()),
        ("volume", 101_325.0, 7)
    );
    for (p, t) in [
        (10.0, 452.0),
        (30.0, 467.0),
        (50.0, 480.0),
        (70.0, 496.0),
        (90.0, 516.0),
    ] {
        assert!((at(d86, p) - t).abs() < 1.0, "{p}: {}", at(d86, p));
    }
    let tbp = curve(&r, "tbp").unwrap();
    assert_eq!((tbp.basis.as_str(), tbp.points.len()), ("volume", 13));
    assert_eq!(curve(&r, "d2887").unwrap().basis, "mass");
    assert!((r.properties["specificGravity"] - 0.81).abs() < 1e-12);
    let api = r.properties["apiGravity"];
    assert!((141.5 / (api + 131.5) - 0.81).abs() < 1e-12);
    // The cuts' own Watson K and molar mass are the assay's.
    let a = call("assay", &kerosene());
    for (k, f) in [("watsonK", "watsonK"), ("molecularWeight", "molecularWeight")] {
        let want = a["result"][f].as_f64().unwrap();
        assert!((r.properties[k] / want - 1.0).abs() < 1e-12, "{k}");
    }
    assert!(warned(&r, "tbp-ends-estimated").unwrap().contains("no upper bound"));
    let not = warned(&r, "not-reported").unwrap();
    assert!(not.contains("density15C") && not.contains("reidVapourPressure"));
    assert!(!r.properties.contains_key("density15C"));
}

/// null is the default, and the optional method and the basis do what they say.
#[test]
fn options() {
    let base = assay_stream(&kerosene());
    let reference = ok(&base);
    for (k, v) in [
        ("tbpBasis", Value::Null),
        ("methods", Value::Null),
        ("methods", json!({"d86": null})),
        ("methods", json!({"d86": "daubert1994"})),
    ] {
        let mut q = base.clone();
        q[k] = v;
        assert_eq!(ok(&q), reference, "{k}");
    }
    let mut q = base.clone();
    q["methods"] = json!({"d86": "riaziDaubert1986"});
    let rd = ok(&q);
    assert!(rd.methods.iter().any(|m| m.contains("eq-3.15")));
    assert_ne!(curve(&rd, "d86"), curve(&reference, "d86"));
    for b in ["mass", "mole"] {
        let mut q = base.clone();
        q["tbpBasis"] = json!(b);
        let r = ok(&q);
        assert_eq!(curve(&r, "tbp").unwrap().basis, b);
        assert_ne!(
            curve(&r, "tbp").unwrap().points,
            curve(&reference, "tbp").unwrap().points
        );
        assert_eq!(curve(&r, "d86"), curve(&reference, "d86"));
    }
}

/// Q-I5: water, chemicals and permanent gases are named with their mass fraction; the curve is the petroleum's.
#[test]
fn non_petroleum_components_are_left_out() {
    let dry = ok(&stream(&[("N-octane", 0.5), ("N-decane", 0.5)]));
    let wet = ok(&stream(&[
        ("N-octane", 0.3),
        ("N-decane", 0.3),
        ("Water", 0.2),
        ("Methanol", 0.1),
        ("Propylene glycol", 0.05),
        ("Hydrogen", 0.05),
    ]));
    assert_eq!(dry.curves, wet.curves);
    for (k, v) in &dry.properties {
        assert!((wet.properties[k] / v - 1.0).abs() < 1e-14, "{k}");
    }
    let w = warned(&wet, "left-out").unwrap();
    let m = [
        0.3 * 114.232,
        0.3 * 142.286,
        0.2 * 18.015,
        0.1 * 32.042,
        0.05 * 76.095,
        0.05 * 2.016,
    ];
    let want = 100.0 * m[3] / m.iter().sum::<f64>();
    let got: f64 = w
        .split("Methanol (")
        .nth(1)
        .unwrap()
        .split(' ')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!((got - want).abs() < 1e-3, "{got} {want}");
    for n in ["Water", "Propylene glycol", "Hydrogen"] {
        assert!(w.contains(n), "{w}");
    }
    assert!(warned(&dry, "left-out").is_none());
}

/// Q-I5, Q-I7: N2, CO2 and H2S stay; the unstabilised-stream warning follows the reported points.
#[test]
fn light_ends() {
    let r = ok(&stream(&[
        ("Nitrogen", 0.02),
        ("Carbon dioxide", 0.03),
        ("Hydrogen sulfide", 0.02),
        ("Methane", 0.3),
        ("N-octane", 0.33),
        ("N-decane", 0.3),
    ]));
    assert!(warned(&r, "left-out").is_none());
    assert!((at(curve(&r, "tbp").unwrap(), 0.0) - 77.35).abs() < 0.01);
    let w = warned(&r, "light-ends").unwrap();
    assert!(w.contains("D86 does not apply") && w.contains("volume %"), "{w}");
    // A trace of propane does not reach the lowest reported point.
    let r = ok(&stream(&[("Propane", 0.001), ("N-octane", 0.5), ("N-decane", 0.499)]));
    assert!(warned(&r, "light-ends").is_none());
}

/// Q-I6: compounds without a liquid SG in Riazi Table 2.1 are labelled.
#[test]
fn other_specific_gravities_are_labelled() {
    let r = ok(&stream(&[
        ("Neopentane", 0.2),
        ("Isobutene", 0.2),
        ("1,3-butadiene", 0.2),
        ("Ethylene", 0.1),
        ("N-octane", 0.3),
    ]));
    let w = warned(&r, "specific-gravity-source").unwrap();
    assert_eq!(w.matches("COSTALD").count(), 3, "{w}");
    assert_eq!(w.matches("database standard liquid density").count(), 1, "{w}");
}

/// Curves outside a method's range are left out with the reason; the TBP and properties stay.
#[test]
fn curves_out_of_range() {
    let r = ok(&stream(&[("N-butane", 0.5), ("N-pentane", 0.5)]));
    assert!(curve(&r, "tbp").is_some() && r.properties.len() == 5);
    // D2887 is the TBP on mass (D177); by the Daubert conversion it is out of range.
    assert!(curve(&r, "d2887").is_some() && curve(&r, "d1160").is_none());
    assert!(warned(&r, "d1160-left-out").unwrap().contains("478 K"));
    // A heavy stream has a D1160 at 10 mmHg, and its D86 50 % point is above the 315 C limit.
    let r = ok(&stream(&[("N-eicosane", 1.0)]));
    let d = curve(&r, "d1160").unwrap();
    assert!((d.pressure - 1333.22).abs() < 0.01);
    assert!(warned(&r, "d86-left-out").unwrap().contains("315"));
}

/// Q-I4: a wide residue and a lone pseudo-component.
#[test]
fn end_points_left_out() {
    let hypo = |n: &str, tb: f64, mw: f64, sg: f64| json!({"name": n, "normalBoilingPoint": tb, "molecularWeight": mw, "specificGravity": sg});
    let h = [
        hypo("A", 430.0, 110.0, 0.75),
        hypo("B", 450.0, 140.0, 0.79),
        hypo("C", 470.0, 170.0, 0.82),
        hypo("R", 620.0, 600.0, 1.0),
    ];
    let mut q = json!({"flowsheet": {"compounds": ["A", "B", "C", "R"], "hypotheticals": h},
        "composition": {"A": 0.3, "B": 0.3, "C": 0.3, "R": 0.1}});
    let r = ok(&q);
    let w = warned(&r, "tbp-points-left-out").unwrap();
    assert!(w.contains("100 %") && w.contains("limit of 100 K"), "{w}");
    assert!(curve(&r, "tbp").unwrap().points.last().unwrap().percent < 100.0);
    assert!(
        r.warnings.iter().any(|w| w.contains("the TBP has no point there")),
        "{:#?}",
        r
    );
    q["composition"] = json!({"A": 1.0});
    let r = ok(&q);
    assert!(
        warned(&r, "tbp-points-left-out")
            .unwrap()
            .contains("only pseudo-component")
    );
    assert!(curve(&r, "tbp").unwrap().points.is_empty() && curve(&r, "d86").is_none());
}

/// The gap ruling: points between far-apart pseudo-components stay, are named, and mark what is built from them.
#[test]
fn gaps_are_named() {
    let hypo = |n: &str, tb: f64, mw: f64, sg: f64| json!({"name": n, "normalBoilingPoint": tb, "molecularWeight": mw, "specificGravity": sg});
    // Equal volumes of four cuts with nothing between 420 and 540 K.
    let h = [
        hypo("A", 400.0, 100.0, 0.75),
        hypo("B", 420.0, 100.0, 0.75),
        hypo("C", 540.0, 100.0, 0.75),
        hypo("D", 560.0, 100.0, 0.75),
    ];
    let mut q = json!({"flowsheet": {"compounds": ["A", "B", "C", "D"], "hypotheticals": h},
        "composition": {"A": 0.25, "B": 0.25, "C": 0.25, "D": 0.25}});
    let r = ok(&q);
    let w = warned(&r, "tbp-gap").unwrap();
    assert!(
        w.contains("50 % between B (Tb 420.0 K) and C (Tb 540.0 K)") && w.contains("the true curve has a step there"),
        "{w}"
    );
    assert!(curve(&r, "tbp").unwrap().points.iter().any(|p| p.percent == 50.0));
    // Daubert's chains start at 50 %: every point of D86 and D2887 rests on it.
    let w = warned(&r, "d86-gap").unwrap();
    for p in &curve(&r, "d86").unwrap().points {
        assert!(
            w.split(" built from")
                .next()
                .unwrap()
                .contains(&format!("{} %", p.percent)),
            "{w}"
        );
    }
    assert!(warned(&r, "d2887-gap").is_some());
    // Riazi-Daubert works point by point. On this nearly flat naphtha its points fall: the curve is left out.
    q["methods"] = json!({"d86": "riaziDaubert1986"});
    let r = ok(&q);
    assert!(warned(&r, "d86-left-out").unwrap().contains("do not rise") && curve(&r, "d86").is_none());
    // On a steeper stream the 50 % point is marked and the 10 % point is not touched.
    for (i, tb) in [370.0, 430.0, 550.0, 610.0].iter().enumerate() {
        q["flowsheet"]["hypotheticals"][i]["normalBoilingPoint"] = json!(tb);
    }
    let r = ok(&q);
    let w = warned(&r, "d86-gap").unwrap();
    let points = w.split(" built from").next().unwrap();
    assert!(points.contains(" 50 %") && !points.contains(" 10 %"), "{w}");
    // Close cuts: no warning.
    assert!(
        !ok(&assay_stream(&kerosene()))
            .warnings
            .iter()
            .any(|w| w.contains("-gap:"))
    );
}

#[test]
fn refusals() {
    let base = stream(&[("N-octane", 0.5), ("N-decane", 0.5)]);
    let with = |k: &str, v: Value| {
        let mut q = base.clone();
        q[k] = v;
        q
    };
    for (q, want) in [
        (
            with("tbpBasis", json!("weight")),
            "tbpBasis 'weight' (volume, mass, mole)",
        ),
        (with("methods", json!({"d86": "x"})), "methods.d86 'x'"),
        (with("methods", json!({"d87": "x"})), "unknown field"),
        (with("pressure", json!(1.0)), "unknown field"),
        (with("composition", json!({})), "composition is empty"),
        (
            with("composition", json!({"N-octane": 0.5, "N-decane": 0.4})),
            "sum to 0.9, not 1",
        ),
        (
            with("composition", json!({"N-octane": 1.5, "N-decane": -0.5})),
            "has mole fraction -0.5",
        ),
        (
            with("composition", json!({"Benzene": 1.0})),
            "'Benzene' is not one of the flowsheet's compounds",
        ),
        (
            stream(&[("Unobtainium", 1.0)]),
            "neither a database compound nor a hypothetical",
        ),
        (stream(&[("Water", 0.5), ("Methanol", 0.5)]), "no hydrocarbon"),
        (stream(&[("Nitrogen", 1.0)]), "no hydrocarbon"),
    ] {
        let m = refused(&q);
        assert!(
            m.starts_with("petroleumProperties: ") && m.contains(want),
            "{want}: {m}"
        );
    }
    let hypo = |h: Value| json!({"flowsheet": {"compounds": ["X"], "hypotheticals": h}, "composition": {"X": 1.0}});
    let x = json!({"name": "X", "normalBoilingPoint": 400.0, "molecularWeight": 110.0, "specificGravity": 0.75});
    assert!(refused(&hypo(json!([x, x]))).contains("given twice"));
    for k in ["normalBoilingPoint", "molecularWeight", "specificGravity"] {
        let mut h = x.clone();
        h[k] = Value::Null;
        assert!(refused(&hypo(json!([h]))).contains(&format!("{k} is not given")));
        h[k] = json!(-1.0);
        assert!(refused(&hypo(json!([h]))).contains("is not valid"));
    }
    let missing = json!({"composition": {"N-octane": 1.0}});
    assert!(refused(&missing).contains("flowsheet"));
}
