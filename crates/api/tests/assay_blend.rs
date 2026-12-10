//! Assay blending (D156 Q-G7, Q-G8) and the bulk sulfur and viscosity inputs (D150 Q-A21, D156 Q-G9).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_api::contract::AssayResult;
use fs_api::handle;
use serde_json::{Value, json};

fn crude(name: &str, sg: f64, shift: f64) -> Value {
    json!({
        "name": name,
        "curveType": "tbp",
        "points": [
            {"percent": 0.0, "value": 300.0 + shift}, {"percent": 10.0, "value": 370.0 + shift},
            {"percent": 30.0, "value": 470.0 + shift}, {"percent": 50.0, "value": 560.0 + shift},
            {"percent": 70.0, "value": 660.0 + shift}, {"percent": 90.0, "value": 790.0 + shift},
            {"percent": 100.0, "value": 900.0 + shift}
        ],
        "bulkSpecificGravity": sg
    })
}

fn kerosene() -> Value {
    json!({
        "name": "kero",
        "curveType": "tbp",
        "points": [
            {"percent": 0.0, "value": 420.0}, {"percent": 30.0, "value": 470.0}, {"percent": 70.0, "value": 510.0},
            {"percent": 100.0, "value": 560.0}
        ],
        "bulkSpecificGravity": 0.80
    })
}

fn open_crude() -> Value {
    json!({
        "name": "heavy",
        "curveType": "tbp",
        "points": [
            {"percent": 0.0, "value": 340.0}, {"percent": 20.0, "value": 480.0}, {"percent": 40.0, "value": 590.0},
            {"percent": 60.0, "value": 700.0}
        ],
        "bulkSpecificGravity": 0.92,
        "residueSpecificGravity": 1.0
    })
}

fn call(req: &Value) -> Value {
    serde_json::from_str(&handle("assay", &req.to_string())).unwrap()
}

fn ok(req: &Value) -> AssayResult {
    let out = call(req);
    assert!(out.get("error").is_none(), "{out}");
    serde_json::from_value(out["result"].clone()).unwrap()
}

fn refused(req: &Value) -> String {
    let out = call(req);
    assert_eq!(out["error"]["code"], "invalid_request", "{out}");
    out["error"]["message"].as_str().unwrap().to_string()
}

fn blend(parts: Value, extra: Value) -> Value {
    let mut r = json!({ "name": "mix", "cuts": 8, "blend": parts });
    for (k, v) in extra.as_object().unwrap() {
        r[k] = v.clone();
    }
    r
}

/// A blend of one assay at fraction 1 is that assay, number for number (D156 Q-G7).
#[test]
fn blend_of_one_is_the_assay() {
    let mut alone = crude("a", 0.85, 0.0);
    alone["cuts"] = 8.into();
    let a = ok(&alone);
    let b = ok(&blend(
        json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 1.0 }]),
        json!({}),
    ));
    assert_eq!(a.cuts.len(), b.cuts.len());
    for (x, y) in a.cuts.iter().zip(&b.cuts) {
        assert_eq!(
            (
                x.normal_boiling_point,
                x.specific_gravity,
                x.molecular_weight,
                x.fraction,
                x.mole_fraction
            ),
            (
                y.normal_boiling_point,
                y.specific_gravity,
                y.molecular_weight,
                y.fraction,
                y.mole_fraction
            )
        );
    }
    for (x, y) in a.hypotheticals.iter().zip(&b.hypotheticals) {
        assert_eq!(x.critical_temperature, y.critical_temperature);
        assert_eq!(x.acentric_factor, y.acentric_factor);
        assert_eq!(x.critical_volume, y.critical_volume);
    }
    assert_eq!(
        (a.specific_gravity, a.molecular_weight, a.watson_k),
        (b.specific_gravity, b.molecular_weight, b.watson_k)
    );
    assert!(b.hypotheticals[0].name.starts_with("NBP[mix]"));
}

/// An assay blended with itself (two names, half each) gives the assay's own cuts within round-off.
#[test]
fn blend_with_itself_is_the_assay() {
    let mut alone = crude("a", 0.85, 0.0);
    alone["cuts"] = 8.into();
    let a = ok(&alone);
    for basis in ["volume", "mass", "mole"] {
        let b = ok(&blend(
            json!([
                { "assay": crude("a", 0.85, 0.0), "fraction": 0.5 },
                { "assay": crude("b", 0.85, 0.0), "fraction": 0.5 }
            ]),
            json!({ "blendBasis": basis }),
        ));
        assert_eq!(a.cuts.len(), b.cuts.len(), "{basis}");
        let close = |u: f64, v: f64, what: &str| assert!((u - v).abs() <= 1e-12 * v.abs(), "{basis} {what}: {u} {v}");
        for (x, y) in a.cuts.iter().zip(&b.cuts) {
            close(y.normal_boiling_point, x.normal_boiling_point, "Tb");
            close(y.specific_gravity, x.specific_gravity, "SG");
            close(y.molecular_weight, x.molecular_weight, "MW");
            close(y.fraction, x.fraction, "fraction");
            close(y.mole_fraction, x.mole_fraction, "mole fraction");
        }
        close(b.specific_gravity, a.specific_gravity, "bulk SG");
        close(b.molecular_weight, a.molecular_weight, "bulk MW");
    }
}

/// Two different assays: fractions sum to 1, the cuts' bulk SG and MW are the blend of the assays' exactly.
#[test]
fn two_assays_conserve_mass_volume_and_moles() {
    let a = ok(&{
        let mut x = crude("a", 0.85, 0.0);
        x["cuts"] = 8.into();
        x
    });
    let k = ok(&{
        let mut x = kerosene();
        x["cuts"] = 4.into();
        x
    });
    for (basis, fa) in [("volume", 0.7), ("mass", 0.4), ("mole", 0.25)] {
        let b = ok(&blend(
            json!([{ "assay": crude("a", 0.85, 0.0), "fraction": fa }, { "assay": kerosene(), "fraction": 1.0 - fa }]),
            json!({ "blendBasis": basis }),
        ));
        let sum_mole: f64 = b.cuts.iter().map(|c| c.mole_fraction).sum();
        let sum_vol: f64 = b.cuts.iter().map(|c| c.fraction).sum();
        assert!(
            (sum_mole - 1.0).abs() < 1e-13 && (sum_vol - 1.0).abs() < 1e-13,
            "{basis}"
        );
        // Expected bulk SG and MW from the two samples (no light ends): masses on the blend basis.
        let (sa, sk, ma, mk) = (
            a.specific_gravity,
            k.specific_gravity,
            a.molecular_weight,
            k.molecular_weight,
        );
        let (wa, wk) = match basis {
            "volume" => (fa * sa, (1.0 - fa) * sk),
            "mass" => (fa, 1.0 - fa),
            _ => (fa * ma, (1.0 - fa) * mk),
        };
        let sg = (wa + wk) / (wa / sa + wk / sk);
        // On the mole basis the masses follow each sample's MW, which depends on the cutting (below): within 1e-4.
        let tol = if basis == "mole" { 1e-4 } else { 1e-12 };
        assert!(
            (b.specific_gravity - sg).abs() < tol * sg,
            "{basis} SG {} {sg}",
            b.specific_gravity
        );
        // MW: a cut's MW (Eq. 2.51) depends on where it is cut, as on the assay route, so the blend's is checked
        // against its own cuts (mole-additive), and against the assays cut alone within 0.5 %.
        let mw: f64 = b.cuts.iter().map(|c| c.mole_fraction * c.molecular_weight).sum();
        assert!(
            (b.molecular_weight - mw).abs() < 1e-12 * mw,
            "{basis} MW {} {mw}",
            b.molecular_weight
        );
        let mw_alone = (wa + wk) / (wa / ma + wk / mk);
        assert!(
            (b.molecular_weight / mw_alone - 1.0).abs() < 5e-3,
            "{basis} MW {} {mw_alone}",
            b.molecular_weight
        );
        // Cuts rise and stay inside their slices.
        for w in b.cuts.windows(2) {
            assert!(w[1].normal_boiling_point > w[0].normal_boiling_point);
        }
        for c in &b.cuts {
            assert!(c.normal_boiling_point >= c.start_temperature.unwrap());
            assert!(c.normal_boiling_point <= c.end_temperature.unwrap());
        }
    }
}

/// An open-ended assay: the blend's cut range ends at its last point; everything above is one residue lump.
#[test]
fn open_assay_ends_in_one_residue_lump() {
    let b = ok(&blend(
        json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.5 }, { "assay": open_crude(), "fraction": 0.5 }]),
        json!({}),
    ));
    let res: Vec<_> = b.cuts.iter().filter(|c| c.name.starts_with("RES[mix]")).collect();
    assert_eq!(res.len(), 1, "{:?}", b.cuts.iter().map(|c| &c.name).collect::<Vec<_>>());
    assert!(res[0].end_temperature.is_none());
    assert_eq!(res[0].start_temperature, Some(700.0));
    assert!(res[0].normal_boiling_point > 700.0);
    assert!(
        b.cuts
            .iter()
            .filter(|c| c.end_temperature.is_some())
            .all(|c| c.end_temperature.unwrap() <= 700.0)
    );
    assert!(b.warnings.iter().any(|w| w.starts_with("blend-residue-tb-kw-equal")));
    let s: f64 = b.cuts.iter().map(|c| c.mole_fraction).sum();
    assert!((s - 1.0).abs() < 1e-13);
}

#[test]
fn weave_keeps_each_assays_cuts() {
    let b = ok(&blend(
        json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.6 }, { "assay": kerosene(), "fraction": 0.4 }]),
        json!({ "blendMode": "weave" }),
    ));
    assert_eq!(b.cuts.len(), 16);
    assert!(b.cuts.iter().any(|c| c.name.starts_with("NBP[a]")));
    assert!(b.cuts.iter().any(|c| c.name.starts_with("NBP[kero]")));
    let s: f64 = b.cuts.iter().map(|c| c.mole_fraction).sum();
    assert!((s - 1.0).abs() < 1e-13);
}

#[test]
fn light_ends_merge_by_compound() {
    let mut a = crude("a", 0.85, 0.0);
    a["lightEnds"] = json!({ "propane": 0.01, "n-butane": 0.02 });
    let mut k = kerosene();
    k["lightEnds"] = json!({ "n-butane": 0.01 });
    let b = ok(&blend(
        json!([{ "assay": a, "fraction": 0.5 }, { "assay": k, "fraction": 0.5 }]),
        json!({}),
    ));
    assert!(b.composition.contains_key("propane") && b.composition.contains_key("n-butane"));
    let z: f64 = b.composition.values().sum();
    assert!((z - 1.0).abs() < 1e-12);
}

#[test]
fn blend_refusals() {
    let two = json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.5 }, { "assay": kerosene(), "fraction": 0.4 }]);
    assert!(refused(&blend(two, json!({}))).contains("sum to"));
    let parts = json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.5 }, { "assay": kerosene(), "fraction": 0.5 }]);
    assert!(refused(&blend(parts.clone(), json!({ "bulkSpecificGravity": 0.8 }))).contains("bulkSpecificGravity"));
    assert!(refused(&blend(parts.clone(), json!({ "blendMode": "stir" }))).contains("blendMode"));
    assert!(refused(&blend(parts.clone(), json!({ "blendBasis": "weight" }))).contains("blendBasis"));
    let mut inner = kerosene();
    inner["blend"] = json!([{ "assay": kerosene(), "fraction": 1.0 }]);
    let nested = json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.5 }, { "assay": inner, "fraction": 0.5 }]);
    assert!(refused(&blend(nested, json!({}))).contains("blend inside a blend"));
    let mut cut = kerosene();
    cut["cuts"] = 5.into();
    let p = json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.5 }, { "assay": cut, "fraction": 0.5 }]);
    assert!(refused(&blend(p, json!({}))).contains("cuts belong"));
    // Flowstead's always-sent cuts: 10 on an inner assay is accepted (D155 Q-F1).
    let mut ten = kerosene();
    ten["cuts"] = 10.into();
    ok(&blend(
        json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.5 }, { "assay": ten, "fraction": 0.5 }]),
        json!({}),
    ));
    let same = json!([{ "assay": kerosene(), "fraction": 0.5 }, { "assay": kerosene(), "fraction": 0.5 }]);
    assert!(refused(&blend(same, json!({}))).contains("named"));
    let mut one = crude("a", 0.85, 0.0);
    one["blendBasis"] = "mass".into();
    assert!(refused(&one).contains("blend only"));
}

#[test]
fn sulfur_echoed_and_blended_on_mass() {
    let mut a = crude("a", 0.85, 0.0);
    a["bulkSulfurWeightPercent"] = 1.0.into();
    let r = ok(&a);
    assert_eq!(r.properties["sulfurWeightPercent"], 1.0);
    let mut k = kerosene();
    k["bulkSulfurWeightPercent"] = 3.0.into();
    let b = ok(&blend(
        json!([{ "assay": a, "fraction": 0.5 }, { "assay": k, "fraction": 0.5 }]),
        json!({ "blendBasis": "mass" }),
    ));
    assert!((b.properties["sulfurWeightPercent"] - 2.0).abs() < 1e-14);
    let mut bad = crude("a", 0.85, 0.0);
    bad["bulkSulfurWeightPercent"] = 120.0.into();
    assert!(refused(&bad).contains("bulkSulfurWeightPercent"));
}

#[test]
fn viscosity_compared_report_only() {
    let mut a = kerosene();
    a["kinematicViscosities"] =
        json!([{ "temperature": 313.15, "value": 1.5e-6 }, { "temperature": 373.15, "value": 1.0 }]);
    let r = ok(&a);
    assert_eq!(r.properties["kinematicViscosity40C"], 1.5e-6);
    assert_eq!(r.properties["kinematicViscosity100C"], 1.0);
    assert_eq!(r.viscosity_checks.len(), 2);
    for c in &r.viscosity_checks {
        let nu = c.engine.unwrap_or_else(|| panic!("{c:?}"));
        assert!(nu > 1e-7 && nu < 1e-4, "{nu}");
        assert_eq!(c.liquid_fraction, Some(1.0));
    }
    assert_eq!(
        r.warnings
            .iter()
            .filter(|w| w.starts_with("bulk-viscosity-compared"))
            .count(),
        2
    );
    // 1 m2/s is far off: warned as a mismatch, never tuned.
    assert!(
        r.warnings
            .iter()
            .any(|w| w.starts_with("bulk-viscosity-mismatch") && w.contains("373.15"))
    );
    let mut three = kerosene();
    three["kinematicViscosities"] = json!([
        { "temperature": 300.0, "value": 1e-6 }, { "temperature": 310.0, "value": 1e-6 }, { "temperature": 320.0, "value": 1e-6 }
    ]);
    assert!(refused(&three).contains("one or two"));
    let mut inner = kerosene();
    inner["kinematicViscosities"] = json!([{ "temperature": 313.15, "value": 1.5e-6 }]);
    let p = json!([{ "assay": crude("a", 0.85, 0.0), "fraction": 0.5 }, { "assay": inner, "fraction": 0.5 }]);
    assert!(refused(&blend(p, json!({}))).contains("do not blend linearly"));
}
