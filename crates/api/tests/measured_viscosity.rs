//! Measured viscosities of an assay correct its pseudo-components (D176).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_api::contract::AssayResult;
use fs_api::handle;
use serde_json::{Value, json};

/// A made-up crude; `heavy` below API 20.
fn crude(name: &str, heavy: bool) -> Value {
    let curve = if heavy {
        [450.0, 560.0, 690.0, 800.0, 880.0, 960.0, 1010.0]
    } else {
        [310.0, 390.0, 490.0, 580.0, 680.0, 800.0, 920.0]
    };
    let points: Vec<Value> = [0.0, 10.0, 30.0, 50.0, 70.0, 90.0, 100.0]
        .iter()
        .zip(curve)
        .map(|(p, t)| json!({"percent": p, "value": t}))
        .collect();
    json!({"name": name, "points": points, "bulkSpecificGravity": if heavy { 0.975 } else { 0.86 }})
}

fn with(mut a: Value, points: &[(f64, f64)]) -> Value {
    a["kinematicViscosities"] = points
        .iter()
        .map(|(t, v)| json!({"temperature": t, "value": v}))
        .collect();
    a
}

fn call(method: &str, req: &Value) -> Value {
    serde_json::from_str(&handle(method, &req.to_string())).unwrap()
}

/// The result as it comes over the wire.
fn assay(req: &Value) -> AssayResult {
    let out = call("assay", req);
    assert!(out.get("error").is_none(), "{out}");
    serde_json::from_value(out["result"].clone()).unwrap()
}

fn flowsheet(r: &AssayResult, t: f64, p: f64, method: Option<&str>) -> Value {
    json!({
        "propertyPackage": "pr", "compounds": r.composition.keys().collect::<Vec<_>>(), "hypotheticals": r.hypotheticals,
        "transport": {"liquidViscosity": method},
        "saturationFor": [],
        "objects": [{"id": "s", "type": "material_stream",
            "specs": {"temperature": {"si": t}, "pressure": {"si": p}, "molarFlow": {"si": 1.0}}, "composition": r.composition}],
        "connections": []
    })
}

/// Kinematic viscosity of the liquid, m2/s, by `solve`, or the reason; and the messages.
fn stream(r: &AssayResult, t: f64, p: f64, method: Option<&str>) -> (Result<f64, String>, String) {
    let out = call("solve", &flowsheet(r, t, p, method));
    let l = &out["result"]["objects"]["s"]["phases"]["liquid1"];
    let messages = out["result"]["messages"].to_string();
    let v = match (
        l["properties"]["viscosity"].as_f64(),
        l["properties"]["density"].as_f64(),
    ) {
        (Some(mu), Some(rho)) => Ok(mu / rho),
        _ => Err(l["reasons"]["viscosity"]["text"].to_string()),
    };
    (v, messages)
}

const ATM: f64 = 101_325.0;
const NAMED: Option<&str> = Some("pedersenCsTwu1985");

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a / b - 1.0).abs() <= tol
}

fn has(r: &AssayResult, code: &str) -> bool {
    r.warnings.iter().any(|w| w.starts_with(code))
}

/// One, two and three points, light and heavy: a stream of the oil, from the result sent back as JSON text, has the user's numbers.
#[test]
fn a_stream_has_the_measured_viscosities() {
    let light = [(313.15, 9.0e-6), (333.15, 5.5e-6), (373.15, 2.6e-6)];
    let heavy = [(313.15, 3.0e-3), (333.15, 7.0e-4), (373.15, 9.0e-5)];
    for (is_heavy, all) in [(false, light), (true, heavy)] {
        for n in 1..=3 {
            let r = assay(&with(crude("a", is_heavy), &all[..n]));
            assert_eq!(r.viscosity_checks.len(), n);
            assert!(has(&r, "viscosity-correction-on-hypotheticals"));
            for (c, (t, v)) in r.viscosity_checks.iter().zip(&all[..n]) {
                assert!(
                    c.used && c.reason.is_none() && near(c.engine.unwrap(), *v, 1e-9),
                    "{c:?}"
                );
                assert!(!near(c.untuned.unwrap(), *v, 0.01), "{c:?}");
                assert!(near(stream(&r, *t, ATM, None).0.unwrap(), *v, 1e-9), "{t} {v}");
            }
            // Every cut has the points as its knots.
            for h in &r.hypotheticals {
                assert_eq!(h.viscosity_correction.len(), n);
            }
        }
    }
}

/// Without a measured point nothing changes; with one, nothing but the correction.
#[test]
fn only_the_correction_differs() {
    let plain = assay(&crude("a", false));
    assert!(plain.hypotheticals.iter().all(|h| h.viscosity_correction.is_empty()));
    assert!(!serde_json::to_string(&plain).unwrap().contains("viscosityCorrection"));
    let mut tuned = assay(&with(crude("a", false), &[(313.15, 9.0e-6)]));
    // One point: one number for all cuts, whatever their boiling point.
    let k = tuned.hypotheticals[0].viscosity_correction.clone();
    assert!(tuned.hypotheticals.iter().all(|h| h.viscosity_correction == k) && k.len() == 1);
    // A caller that drops the field has the uncorrected oil again.
    tuned
        .hypotheticals
        .iter_mut()
        .for_each(|h| h.viscosity_correction.clear());
    assert_eq!(tuned.hypotheticals, plain.hypotheticals);
    assert_eq!(tuned.composition, plain.composition);
    let at = |r| stream(r, 350.0, 1e6, None).0.unwrap();
    assert_eq!(at(&tuned), at(&plain));
}

/// The viscosity falls with temperature everywhere and has no step, also with points that bend it, by the name of the method (no range).
#[test]
fn falls_with_temperature_without_a_step() {
    for (heavy, points) in [
        (false, vec![(313.15, 9.0e-6)]),
        // Nearly flat, then steep.
        (false, vec![(300.0, 9.0e-6), (320.0, 8.5e-6), (340.0, 3.0e-6)]),
        (true, vec![(330.0, 9.0e-4), (370.0, 1.0e-4)]),
    ] {
        let r = assay(&with(crude("a", heavy), &points));
        assert!(r.viscosity_checks.iter().all(|c| c.used), "{:?}", r.warnings);
        let mut last: Option<f64> = None;
        for k in 0..=90 {
            let v = stream(&r, 250.0 + 5.0 * f64::from(k), 2e7, NAMED).0.unwrap();
            assert!(v > 0.0 && last.is_none_or(|l| v < l), "{points:?} {k} {v} {last:?}");
            last = Some(v);
        }
        for (t, _) in &points {
            let v = |t: f64| stream(&r, t, 2e7, NAMED).0.unwrap();
            assert!(near(v(t - 1e-6), v(t + 1e-6), 1e-6));
        }
    }
}

/// Below API 20: refused without a measured viscosity; with one a value at every hotter temperature, never corresponding states, and
/// refused far colder; the named method always answers.
#[test]
fn a_heavy_oil_has_an_answer_near_and_above_its_points() {
    let plain = assay(&crude("a", true));
    assert!(
        stream(&plain, 333.15, ATM, None)
            .0
            .unwrap_err()
            .contains("no viscosity method here is reliable")
    );
    let r = assay(&with(crude("a", true), &[(333.15, 7.0e-4)]));
    for dt in [-59.0, -40.0, -20.0, 0.0, 30.0, 70.0, 150.0, 300.0] {
        let (default, messages) = stream(&r, 333.15 + dt, 2e7, None);
        assert_eq!(default, stream(&r, 333.15 + dt, 2e7, NAMED).0, "{dt}");
        assert!(default.is_ok(), "{dt} {default:?}");
        assert_eq!(
            messages.contains("K hotter than the hottest measured"),
            dt > 33.0,
            "{dt} {messages}"
        );
        assert_eq!(
            messages.contains("K colder than the coldest measured"),
            dt < -33.0,
            "{dt} {messages}"
        );
        assert!(!messages.contains("4 times too low on average"), "{messages}");
    }
    let (v, _) = stream(&r, 333.15 - 61.0, 2e7, None);
    assert!(v.unwrap_err().contains("61 K colder than the coldest measured"));
    assert!(stream(&r, 333.15 - 61.0, 2e7, NAMED).0.is_ok());
    // A light oil is not refused there.
    let light = assay(&with(crude("b", false), &[(333.15, 5.5e-6)]));
    assert!(stream(&light, 333.15 - 60.0, 2e7, None).0.is_ok());
    // Other methods say that they do not use it.
    for m in ["pedersenCsLindeloff2004", "lbc"] {
        assert!(
            stream(&r, 400.0, 2e7, Some(m)).1.contains("not used by this method"),
            "{m}"
        );
    }
}

/// Points that contradict each other: the assay is calculated without any, and says which.
#[test]
fn contradicting_points_are_not_used() {
    let plain = assay(&crude("a", false));
    for pts in [
        vec![(313.15, 5.0e-6), (333.15, 6.0e-6)],
        vec![(333.15, 5.0e-6), (313.15, 5.0e-6), (293.15, 9e-6)],
    ] {
        let r = assay(&with(crude("a", false), &pts));
        assert_eq!(r.hypotheticals, plain.hypotheticals);
        assert!(has(&r, "bulk-viscosity-not-used") && !has(&r, "viscosity-correction-on-hypotheticals"));
        for c in &r.viscosity_checks {
            assert!(!c.used && c.engine.is_some());
            let why = c.reason.as_ref().unwrap();
            assert!(why.contains("313.15") && why.contains("333.15"), "{why}");
        }
    }
}

#[test]
fn doubtful_points_are_warned_and_used() {
    let one = |t, v| assay(&with(crude("a", false), &[(t, v)]));
    let says = |r: &AssayResult, text: &str| {
        r.warnings
            .iter()
            .any(|w| w.starts_with("bulk-viscosity-cold") && w.contains(text))
    };
    let no_gain = "better than no point";
    let cool = one(293.15, 1.5e-5);
    assert!(says(&cool, "as a gel") && !says(&cool, no_gain));
    let cold = one(283.15, 2.0e-5);
    assert!(says(&cold, no_gain) && cold.viscosity_checks[0].used);
    // Not with a second point, nor for a heavy oil.
    let two = assay(&with(crude("a", false), &[(283.15, 2.0e-5), (313.15, 9.0e-6)]));
    assert!(says(&two, "as a gel") && !says(&two, no_gain));
    assert!(!says(&assay(&with(crude("h", true), &[(283.15, 0.5)])), no_gain));
    let fine = one(313.15, 9.0e-6);
    assert!(
        !has(&fine, "bulk-viscosity-cold") && !has(&fine, "bulk-viscosity-far"),
        "{:?}",
        fine.warnings
    );
    let far = one(313.15, 9.0e-4);
    assert!(has(&far, "bulk-viscosity-far") && far.viscosity_checks[0].used);
    let steep = assay(&with(crude("a", false), &[(313.15, 9.0e-5), (333.15, 5.5e-6)]));
    assert!(has(&steep, "bulk-viscosity-slope") && steep.viscosity_checks.iter().all(|c| c.used));
}

fn blend(parts: &[(Value, f64)], mode: &str) -> Value {
    let parts: Vec<Value> = parts.iter().map(|(a, f)| json!({"assay": a, "fraction": f})).collect();
    json!({"name": "mix", "blend": parts, "blendMode": mode})
}

/// The corrections of a blend's assays go to its cuts: with itself an oil is unchanged, mixed and woven agree, tuned with untuned lies
/// between, and a point of the blend itself goes on top.
#[test]
fn blends_carry_the_corrections() {
    let a = with(crude("a", false), &[(313.15, 9.0e-6), (373.15, 2.6e-6)]);
    let mut same = a.clone();
    same["name"] = "b".into();
    let alone = assay(&a);
    let twice = assay(&blend(&[(a.clone(), 0.3), (same, 0.7)], "mix"));
    for t in [300.0, 340.0, 420.0] {
        let v = |r| stream(r, t, 1e6, None).0.unwrap();
        assert!(near(v(&twice), v(&alone), 1e-9), "{t}");
    }
    let heavy = with(crude("h", true), &[(333.15, 7.0e-4)]);
    let parts = [(a.clone(), 0.5), (heavy, 0.5)];
    let (mix, weave) = (assay(&blend(&parts, "mix")), assay(&blend(&parts, "weave")));
    let untuned = assay(&blend(&[(crude("a", false), 0.5), (crude("h", true), 0.5)], "mix"));
    let h = assay(&parts[1].0);
    for t in [320.0, 360.0, 420.0] {
        let v = |r| stream(r, t, 2e6, NAMED).0.unwrap();
        assert!(near(v(&mix), v(&weave), 0.05), "{t} {} {}", v(&mix), v(&weave));
        assert!(!near(v(&mix), v(&untuned), 0.05));
        assert!(v(&alone) < v(&mix) && v(&mix) < v(&h));
    }
    let names: Vec<_> = mix.viscosity_checks.iter().map(|c| c.assay.clone().unwrap()).collect();
    assert_eq!(names, ["a", "a", "h"]);
    let mut on_top = blend(&parts, "mix");
    on_top["kinematicViscosities"] = json!([{"temperature": 323.15, "value": 6.0e-5}]);
    let r = assay(&on_top);
    assert!(near(stream(&r, 323.15, ATM, None).0.unwrap(), 6.0e-5, 1e-9));
    assert_eq!(r.viscosity_checks.last().unwrap().assay, None);
}

/// A tuned oil diluted to nothing ends at the diluent; a trace of it changes nothing.
#[test]
fn the_correction_fades_with_dilution() {
    let r = assay(&with(crude("a", true), &[(333.15, 7.0e-4)]));
    let diluted = |r: &AssayResult, f: f64| {
        let mut d = r.clone();
        d.composition.values_mut().for_each(|v| *v *= 1.0 - f);
        d.composition.insert("n-heptane".into(), f);
        stream(&d, 350.0, 1e6, NAMED).0.unwrap()
    };
    let plain = assay(&crude("a", true));
    let mut last = f64::INFINITY;
    for f in [0.0, 1e-6, 0.2, 0.5, 0.8, 0.9, 0.95, 0.99, 0.999_999] {
        let v = diluted(&r, f);
        assert!(v < last, "{f} {v} {last}");
        last = v;
    }
    assert!(near(last, diluted(&plain, 0.999_999), 1e-5));
    assert!(near(diluted(&r, 1e-6), stream(&r, 350.0, 1e6, NAMED).0.unwrap(), 1e-4));
}

#[test]
fn a_correction_that_cannot_be_is_refused_by_name() {
    let r = assay(&with(crude("a", false), &[(313.15, 9.0e-6), (333.15, 5.5e-6)]));
    let refused = |knots: Value| {
        let mut fs = flowsheet(&r, 320.0, 1e6, None);
        fs["hypotheticals"][1]["viscosityCorrection"] = knots;
        let out = call("solve", &fs);
        assert_eq!(out["result"]["status"], "invalid", "{out}");
        assert!(out.to_string().contains(&r.hypotheticals[1].name));
    };
    refused(json!([{"temperature": 333.15, "value": 0.1}, {"temperature": 313.15, "value": 0.1}]));
    refused(json!([{"temperature": 313.15, "value": 0.0}, {"temperature": 333.15, "value": 2.0}]));
    refused(json!([{"temperature": -1.0, "value": 0.0}]));
}
