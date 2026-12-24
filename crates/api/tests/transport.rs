//! The transport keys of the contract (D141 Q1, Q13; D142). Vapour (M5-1, D143) and liquid (M5-2, D144) viscosity and
//! the thermal conductivity (M5-3, D146: Chung, Pedersen corresponding states, IAPWS 2011 for water) are built; the
//! vapour conductivity defaults to Chung (D148) and the hydrocarbon liquid to Rice-Teja (D148 stage 2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use serde_json::{Value, json};

fn solve(fs: &Value) -> Value {
    let doc = fs_api::handle("solve", &fs.to_string());
    let v: Value = serde_json::from_str(&doc).unwrap();
    assert!(v.get("error").is_none(), "{doc}");
    v["result"].clone()
}

fn flowsheet(transport: Option<Value>) -> Value {
    let mut fs = json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": ["Methane", "N-hexane"],
        "objects": [{
            "id": "feed", "type": "material_stream",
            "specs": { "temperature": { "si": 300.0 }, "pressure": { "si": 1.0e6 }, "molarFlow": { "si": 1.0 } },
            "composition": { "Methane": 0.5, "N-hexane": 0.5 }
        }],
        "connections": []
    });
    if let Some(t) = transport {
        fs["transport"] = t;
    }
    fs
}

/// The liquid1 viscosity value, Pa s (M5-2, D144); it carries no reason.
fn liquid_viscosity(r: &Value) -> f64 {
    let p = &r["objects"]["feed"]["phases"]["liquid1"];
    assert!(
        p["reasons"].get("viscosity").is_none(),
        "liquid1.viscosity has a reason"
    );
    p["properties"]["viscosity"].as_f64().expect("liquid1 viscosity value")
}

fn reason<'a>(r: &'a Value, phase: &str, key: &str) -> &'a Value {
    let p = &r["objects"]["feed"]["phases"][phase];
    assert!(p["properties"].get(key).is_none(), "{phase}.{key} has a value");
    &p["reasons"][key]
}

#[test]
fn keys_present_with_reasons_and_default_methods() {
    let r = solve(&flowsheet(None));
    assert_eq!(r["objects"]["feed"]["status"], "solved");
    let phases = r["objects"]["feed"]["phases"].as_object().unwrap();
    assert!(phases.contains_key("vapour") && phases.contains_key("liquid1"));
    for k in ["viscosity", "thermalConductivity", "surfaceTension"] {
        let o = reason(&r, "overall", k);
        assert_eq!(o["code"], "singlePhaseProperty", "{k}");
    }
    // M5-1 (D143): the vapour viscosity is Chung's, a number in Pa s.
    let v = r["objects"]["feed"]["phases"]["vapour"]["properties"]["viscosity"]
        .as_f64()
        .unwrap();
    assert!((5e-6..30e-6).contains(&v), "{v}");
    // M5-2 (D144): Pedersen CS is built; the liquid carries a value, Pa s, and no reason.
    let l = liquid_viscosity(&r);
    assert!(l > 0.0 && l.is_finite(), "{l}");
    // D148: the vapour default is Chung, a value near the chosen one below; the liquid default is Rice-Teja, a value
    // near the n-hexane-rich liquid's 0.12 W/(m K) (CoolProp 8.0.0, n-hexane liquid at 300 K).
    let kv = r["objects"]["feed"]["phases"]["vapour"]["properties"]["thermalConductivity"]
        .as_f64()
        .unwrap();
    assert!((0.01..0.06).contains(&kv), "{kv}");
    let p = &r["objects"]["feed"]["phases"]["liquid1"];
    assert!(p["reasons"].get("thermalConductivity").is_none(), "{p}");
    let kl = p["properties"]["thermalConductivity"].as_f64().unwrap();
    assert!((0.08..0.16).contains(&kl), "{kl}");
    // Chosen: Chung on both phases, W/(m K); methane-rich vapour near 0.03, n-hexane-rich liquid near 0.12 (CoolProp
    // 8.0.0: methane 0.034 at 300 K, 1 MPa; n-hexane liquid 0.12 at 300 K).
    let r = solve(&flowsheet(Some(
        json!({ "thermalConductivity": "chung", "liquidThermalConductivity": "chung" }),
    )));
    for (phase, lo, hi) in [("vapour", 0.01, 0.06), ("liquid1", 0.06, 0.2)] {
        let p = &r["objects"]["feed"]["phases"][phase];
        assert!(p["reasons"].get("thermalConductivity").is_none(), "{phase}");
        let k = p["properties"]["thermalConductivity"].as_f64().unwrap();
        assert!((lo..hi).contains(&k), "{phase}: {k}");
    }
    // Built by M5-4 (D145): a value against the vapour; tests in surface_tension.rs.
    assert!(
        r["objects"]["feed"]["phases"]["liquid1"]["properties"]["surfaceTension"]
            .as_f64()
            .unwrap()
            > 0.0
    );
    assert_eq!(reason(&r, "vapour", "surfaceTension")["code"], "singlePhaseProperty");
}

#[test]
fn selected_methods_are_named() {
    let t = json!({ "vapourViscosity": "leeGonzalezEakin", "liquidViscosity": "lbc", "thermalConductivity": "chung",
                    "surfaceTension": "macleodSugden" });
    let r = solve(&flowsheet(Some(t)));
    let v = r["objects"]["feed"]["phases"]["vapour"]["properties"]["viscosity"]
        .as_f64()
        .unwrap();
    assert!((5e-6..30e-6).contains(&v), "{v}");
    // M5-2 (D144): LBC is built and selected: a value, different from the default method's.
    let lbc = liquid_viscosity(&r);
    let pedersen = liquid_viscosity(&solve(&flowsheet(None)));
    assert!(lbc > 0.0 && lbc.is_finite() && lbc != pedersen, "{lbc} {pedersen}");
    // D146 C13: each phase's conductivity by Pedersen corresponding states when selected, different from Chung's.
    let k = |r: &Value, phase: &str| {
        r["objects"]["feed"]["phases"][phase]["properties"]["thermalConductivity"]
            .as_f64()
            .unwrap()
    };
    let cs = solve(&flowsheet(Some(
        json!({ "thermalConductivity": "pedersenCs", "liquidThermalConductivity": "pedersenCs" }),
    )));
    let chung = solve(&flowsheet(Some(
        json!({ "thermalConductivity": "chung", "liquidThermalConductivity": "chung" }),
    )));
    for (phase, lo, hi) in [("vapour", 0.01, 0.06), ("liquid1", 0.05, 0.2)] {
        let (a, b) = (k(&cs, phase), k(&chung, phase));
        assert!(a > lo && a < hi && (a / b - 1.0).abs() > 1e-6, "{phase}: {a} {b}");
    }
}

#[test]
fn rice_teja_liquid_when_chosen() {
    // D148: Rice-Teja over the reference library, chosen by name (it is also the default). Methane-n-hexane and
    // methane-n-butane take each key component's own reference. A liquid near its critical point (n-hexane rich at
    // 480 K) is above every reference's Tr 0.9: it has a value, on the same curve (D171). With 5 % nitrogen it is refused,
    // and the reason names nitrogen; 1 % is left out, with a warning (D177).
    let r = solve(&flowsheet(Some(json!({ "liquidThermalConductivity": "riceTeja" }))));
    let k = r["objects"]["feed"]["phases"]["liquid1"]["properties"]["thermalConductivity"]
        .as_f64()
        .unwrap();
    assert!(k > 0.08 && k < 0.16, "{k}");
    let mut fs = flowsheet(Some(json!({ "liquidThermalConductivity": "riceTeja" })));
    fs["compounds"] = json!(["Methane", "N-butane"]);
    fs["objects"][0]["specs"]["pressure"] = json!({ "si": 2.0e6 });
    fs["objects"][0]["composition"] = json!({ "Methane": 0.2, "N-butane": 0.8 });
    let r = solve(&fs);
    let k = r["objects"]["feed"]["phases"]["liquid1"]["properties"]["thermalConductivity"]
        .as_f64()
        .unwrap();
    assert!(k > 0.06 && k < 0.14, "{k}");
    let hot = |t: f64| {
        let mut fs = flowsheet(Some(json!({ "liquidThermalConductivity": "riceTeja" })));
        fs["objects"][0]["specs"]["temperature"] = json!({ "si": t });
        fs["objects"][0]["specs"]["pressure"] = json!({ "si": 3.0e6 });
        fs["objects"][0]["composition"] = json!({ "Methane": 0.1, "N-hexane": 0.9 });
        fs
    };
    let k: Vec<f64> = (0..=60)
        .map(|i| {
            let r = solve(&hot(420.0 + f64::from(i)));
            r["objects"]["feed"]["phases"]["liquid1"]["properties"]["thermalConductivity"]
                .as_f64()
                .unwrap()
        })
        .collect();
    // Falling with temperature by less than 1.5 % per kelvin, through the hand-over: no step.
    for w in k.windows(2) {
        assert!(w[1] < w[0] && w[1] / w[0] > 0.985, "{k:?}");
    }
    let mut fs = hot(450.0);
    fs["objects"][0]["specs"]["pressure"] = json!({ "si": 2.0e7 });
    fs["compounds"] = json!(["Methane", "N-hexane", "Nitrogen"]);
    fs["objects"][0]["composition"] = json!({ "Methane": 0.1, "N-hexane": 0.89, "Nitrogen": 0.01 });
    let r = solve(&fs);
    assert!(r["objects"]["feed"]["phases"]["liquid1"]["properties"]["thermalConductivity"].is_f64());
    assert!(
        warnings(&r)
            .iter()
            .any(|w| w.contains("Nitrogen (1.00 mol %) left out"))
    );
    fs["objects"][0]["composition"] = json!({ "Methane": 0.1, "N-hexane": 0.85, "Nitrogen": 0.05 });
    let r = solve(&fs);
    let why = reason(&r, "liquid1", "thermalConductivity").to_string();
    assert!(
        why.contains("Rice-Teja") && why.to_lowercase().contains("nitrogen"),
        "{why}"
    );
}

#[test]
fn unknown_method_is_an_error() {
    for (k, v) in [
        ("vapourViscosity", "pedersenCs"),
        ("liquidViscosity", "chung"),
        ("thermalConductivity", "lbc"),
        ("liquidThermalConductivity", "lbc"),
        ("surfaceTension", "parachor"),
    ] {
        let doc = fs_api::handle("solve", &flowsheet(Some(json!({ k: v }))).to_string());
        let r: Value = serde_json::from_str(&doc).unwrap();
        let s = r.to_string();
        assert!(s.contains("is not available") && s.contains(k), "{k}: {s}");
    }
}

/// The reason codes added by D145 (amending D142 Q-C) serialise camelCase.
#[test]
fn reason_codes_of_d145_serialise() {
    use fs_api::contract::ReasonCode;
    assert_eq!(
        serde_json::to_value(ReasonCode::NotApplicable).unwrap(),
        "notApplicable"
    );
    assert_eq!(serde_json::to_value(ReasonCode::OutOfRange).unwrap(), "outOfRange");
}

fn warnings(r: &Value) -> Vec<String> {
    r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|m| m["level"] == "warning" && m["objectId"] == "feed")
        .map(|m| m["text"].as_str().unwrap().to_string())
        .collect()
}

/// D143 Q7, Q8: LGE outside its data range warns, as a solver warning of the stream naming phase and property.
#[test]
fn lge_warns_outside_its_range() {
    let r = solve(&flowsheet(Some(json!({ "vapourViscosity": "leeGonzalezEakin" }))));
    let w = warnings(&r);
    assert!(
        w.iter()
            .any(|t| t.starts_with("vapour viscosity: Lee-Gonzalez-Eakin: T = 300.00 K")),
        "{w:?}"
    );
    // The default Chung at 300 K, 1 MPa on this vapour: no warning.
    assert!(
        warnings(&solve(&flowsheet(None)))
            .iter()
            .all(|t| !t.contains("viscosity"))
    );
}

/// D143 Q3: a polar compound without a dipole moment is refused with `missingData`, naming it. R134a is one: NSRDS-NBS
/// 10 has no row for it (D153).
#[test]
fn chung_refuses_polar_compound_without_dipole() {
    let mut fs = methane_and("R134a", 0.1);
    fs["transport"] = json!({ "thermalConductivity": "chung" });
    let r = solve(&fs);
    let v = reason(&r, "vapour", "viscosity");
    assert_eq!(v["code"], "missingData");
    let t = v["text"].as_str().unwrap();
    assert!(t.contains("R134a") && t.contains("dipole moment"), "{t}");
    // D153 Q-D12: the conductivity of a phase with a polar component is refused, dipole or not.
    let k = reason(&r, "vapour", "thermalConductivity");
    assert_eq!(k["code"], "outOfRange");
    assert_eq!(
        k["text"],
        "thermal conductivity (Chung): R134a is polar: Chung's polar beta not in the engine (D153 Q-D7); taken without it up to 5 \
         mol % (D177)"
    );
}

/// D153 Q-D6: methane with 29 mol % water lies on Chung's dense-term pole: the viscosity is refused (`outOfRange`,
/// naming the singularity); 10 mol % water is computed. The conductivity is refused for any polar component (Q-D12).
#[test]
fn chung_refuses_singular_polar_mixture() {
    let mut fs = methane_and("Water", 0.29);
    fs["transport"] = json!({ "thermalConductivity": "chung" });
    let r = solve(&fs);
    let v = reason(&r, "vapour", "viscosity");
    assert_eq!(v["code"], "outOfRange");
    let t = v["text"].as_str().unwrap();
    assert!(t.contains("Chung dense-fluid term singular for this mu_r"), "{t}");
    let k = reason(&r, "vapour", "thermalConductivity");
    assert_eq!(k["code"], "outOfRange");
    assert!(
        k["text"]
            .as_str()
            .unwrap()
            .contains("Chung's polar beta not in the engine"),
        "{k}"
    );
    let ok = solve(&methane_and("Water", 0.1));
    let v10 = &ok["objects"]["feed"]["phases"]["vapour"]["properties"]["viscosity"];
    assert!(
        v10.is_f64(),
        "10 % water: {}",
        ok["objects"]["feed"]["phases"]["vapour"]
    );
}

/// A methane stream with mole fraction `x` of `other` at 400 K and 1 bar (vapour).
fn methane_and(other: &str, x: f64) -> Value {
    json!({
        "propertyPackage": "Peng-Robinson (PR)",
        "compounds": ["Methane", other],
        "objects": [{
            "id": "feed", "type": "material_stream",
            "specs": { "temperature": { "si": 400.0 }, "pressure": { "si": 1.0e5 }, "molarFlow": { "si": 1.0 } },
            "composition": { "Methane": 1.0 - x, other: x }
        }],
        "connections": []
    })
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

/// D146: water by IAPWS 2011 (Huber et al. 2012), industrial form: the Steam Tables liquid and vapour from their own
/// IF97 phase, and the aqueous liquid2 of a mixture as pure water at its T and P.
#[test]
fn water_conductivity() {
    use fs_transport::water_iapws as w;
    let r = solve(&stream("IAPWS-IF97", &["Water"], &[1.0], 298.15, 1e5));
    let l = &r["objects"]["s"]["phases"]["liquid2"];
    let k = l["properties"]["thermalConductivity"]
        .as_f64()
        .expect("liquid2 conductivity");
    let want = w::conductivity_checked(&fs_thermo::if97::region1(298.15, 1e5)).unwrap();
    assert_eq!(k, want);
    assert!((0.60..0.62).contains(&k), "{k}");
    let r = solve(&stream("IAPWS-IF97", &["Water"], &[1.0], 450.0, 1e5));
    let v = r["objects"]["s"]["phases"]["vapour"]["properties"]["thermalConductivity"]
        .as_f64()
        .expect("vapour conductivity");
    assert!((0.02..0.04).contains(&v), "{v}");
    let r = solve(&stream(
        "Peng-Robinson (PR)",
        &["Methane", "N-decane", "Water"],
        &[0.4, 0.3, 0.3],
        320.0,
        2e6,
    ));
    let l2 = &r["objects"]["s"]["phases"]["liquid2"];
    assert_eq!(
        l2["properties"]["thermalConductivity"]
            .as_f64()
            .expect("aqueous conductivity"),
        w::aqueous_liquid_conductivity(320.0, 2e6).unwrap(),
        "{l2}"
    );
}

/// D153 Q-D13: a pure-water vapour (x_water = 1) under a cubic package takes IAPWS R12-08 and IAPWS 2011 at the IF97
/// density at its T and P, so it equals the Steam Tables package's vapour to round-off; no Chung warning.
#[test]
fn pure_water_vapour_is_iapws() {
    for (t, p) in [(400.0, 1e5), (450.0, 1e5), (600.0, 1e6), (800.0, 5e6)] {
        let pr = solve(&stream("Peng-Robinson (PR)", &["Water"], &[1.0], t, p));
        let st = solve(&stream("IAPWS-IF97", &["Water"], &[1.0], t, p));
        let (a, b) = (
            &pr["objects"]["s"]["phases"]["vapour"],
            &st["objects"]["s"]["phases"]["vapour"],
        );
        for k in ["viscosity", "thermalConductivity"] {
            let (x, y) = (
                a["properties"][k].as_f64().expect(k),
                b["properties"][k].as_f64().expect(k),
            );
            assert!((x / y - 1.0).abs() < 1e-12, "{t} K {p} Pa {k}: PR {x} Steam Tables {y}");
        }
        let msgs = serde_json::to_string(&pr["messages"]).unwrap();
        assert!(!msgs.contains("Chung"), "{msgs}");
    }
    // Water with methane is not pure: the gas method (THERMO-DESIGN 12A.6); its conductivity is refused (D153 Q-D12).
    let r = solve(&stream(
        "Peng-Robinson (PR)",
        &["Methane", "Water"],
        &[0.9, 0.1],
        450.0,
        1e5,
    ));
    let v = &r["objects"]["s"]["phases"]["vapour"];
    assert!(v["properties"]["viscosity"].is_f64());
    assert_eq!(v["reasons"]["thermalConductivity"]["code"], "outOfRange");
}

/// D162: a heavy oil through the API. Each form by name gives its own value and says so; `pedersenCs` equals the
/// cut-by-cut one (D166); a flowsheet of database compounds does not depend on the form.
#[test]
fn heavy_oil_form_by_name() {
    let req = json!({ "propertyPackage": "srk", "groups": 6, "fluids": [{
        "name": "oil", "defined": [], "carbonNumbers": [],
        "plus": { "carbonNumber": 7, "amount": 1.0, "molecularWeight": 300.0, "density15c": 920.0 } }] });
    let a: Value = serde_json::from_str(&fs_api::handle("characterizeFluid", &req.to_string())).unwrap();
    let a = &a["result"];
    let names: Vec<&String> = a["composition"].as_object().unwrap().keys().collect();
    let run = |method: &str| {
        let fs = json!({
            "propertyPackage": "srk", "compounds": names, "hypotheticals": a["hypotheticals"],
            "transport": { "liquidViscosity": method },
            "objects": [{ "id": "feed", "type": "material_stream", "composition": a["composition"],
                "specs": { "temperature": { "si": 320.0 }, "pressure": { "si": 1.0e6 }, "molarFlow": { "si": 1.0 } } }]
        });
        let r = solve(&fs);
        (liquid_viscosity(&r), r["messages"].to_string())
    };
    let (p24, p24_text) = run("pedersenCsPedersen2024");
    let (l04, l04_text) = run("pedersenCsLindeloff2004");
    let (default, _) = run("pedersenCs");
    let (twu, twu_text) = run("pedersenCsTwu1985");
    assert!(twu_text.contains("Twu 1985"));
    // Inside its class the accuracy is information, not a warning (D166).
    let messages: Vec<Value> = serde_json::from_str(&twu_text).unwrap();
    let level = messages
        .iter()
        .find(|m| {
            m["text"].as_str().unwrap().contains("liquid1 viscosity: ")
                && m["text"].as_str().unwrap().contains("Twu 1985")
        })
        .unwrap();
    assert_eq!(level["level"], "info");
    assert!(p24 > 0.0 && l04 > 0.0 && (p24 / l04 - 1.0).abs() > 0.05, "{p24} {l04}");
    // API 22 and gas-free: cut by cut (D166).
    assert_eq!(default.to_bits(), twu.to_bits());
    assert!(p24_text.contains("heavy-oil correlation of Pedersen et al. 2024") && p24_text.contains("an estimate"));
    assert!(l04_text.contains("heavy-oil correlation of Lindeloff et al. 2004"));
    let defined = |m: &str| liquid_viscosity(&solve(&flowsheet(Some(json!({ "liquidViscosity": m })))));
    let d = defined("pedersenCs").to_bits();
    assert_eq!(d, defined("pedersenCsTwu1985").to_bits());
    assert_eq!(d, defined("pedersenCsPedersen2024").to_bits());
    assert_eq!(d, defined("pedersenCsLindeloff2004").to_bits());
}
