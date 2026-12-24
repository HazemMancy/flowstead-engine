//! D177 through the API: solvents have no silent viscosity, traces take no property away, complete curves are accepted.
#![allow(clippy::unwrap_used, reason = "test file")]

use serde_json::{Value, json};

fn call(method: &str, request: &Value) -> Value {
    serde_json::from_str(&fs_api::handle(method, &request.to_string())).unwrap()
}

/// The result of one stream at T and P.
fn stream(z: &[(&str, f64)], t: f64, p: f64) -> Value {
    let names: Vec<&str> = z.iter().map(|c| c.0).collect();
    let composition: serde_json::Map<String, Value> = z.iter().map(|c| (c.0.to_string(), json!(c.1))).collect();
    call(
        "solve",
        &json!({
            "propertyPackage": "pr", "compounds": names,
            "saturationFor": [],
            "objects": [{ "id": "s", "type": "material_stream", "composition": composition,
                "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } } }]
        }),
    )["result"]
        .clone()
}

fn phase<'a>(r: &'a Value, name: &str) -> &'a Value {
    let p = &r["objects"]["s"]["phases"][name];
    assert!(p.is_object(), "{name}: {r}");
    p
}

fn said(r: &Value, level: &str, text: &str) -> bool {
    (r["messages"].as_array().unwrap().iter())
        .any(|m| m["level"] == level && m["text"].as_str().unwrap().contains(text))
}

const TRANSPORT: [&str; 3] = ["viscosity", "thermalConductivity", "surfaceTension"];

/// 37 mass % monoethanolamine had the viscosity of pure water, about a third of its own, without a word. Since D179 it has its own; conductivity and tension
/// stay refused.
#[test]
fn solutions_have_a_viscosity_and_no_conductivity_or_tension() {
    for z in [
        [("Water", 0.85), ("Monoethanolamine", 0.15)],
        [("Water", 0.6), ("Methanol", 0.4)],
    ] {
        let r = stream(&z, 298.15, 5e5);
        for k in ["thermalConductivity", "surfaceTension"] {
            let why = &phase(&r, "liquid2")["reasons"][k];
            assert_eq!(why["code"], "outOfRange", "{k}");
            assert!(why["text"].as_str().unwrap().contains(z[1].0));
        }
        assert!(phase(&r, "liquid2")["properties"]["viscosity"].as_f64().unwrap() > 1.4e-3);
        assert!(phase(&r, "liquid2")["reasons"]["viscosity"].is_null());
        assert!(said(&r, "info", "own regression") || said(&r, "warning", "own regression"));
    }
    let r = stream(&[("Water", 0.99492), ("Methanol", 0.00508)], 298.15, 5e5);
    assert!(TRANSPORT.iter().all(|k| phase(&r, "liquid2")["properties"][k].is_f64()));
    assert!(said(&r, "warning", "conductivity is that of pure water"));
    // Dissolved gas is no solvent: a value, and a note.
    let r = stream(&[("Water", 0.99), ("Carbon dioxide", 0.01)], 298.15, 5e6);
    assert!(phase(&r, "liquid2")["properties"]["viscosity"].is_f64());
    assert!(said(&r, "warning", "those of pure water") || said(&r, "info", "those of pure water"));
    let r = stream(&[("Water", 1.0)], 298.15, 5e5);
    assert!(!said(&r, "warning", "pure water") && !said(&r, "info", "those of pure water"));
}

/// The hydrocarbon method read 2 times too low on methanol, 20 to 35 on an amine and a glycol. Pure solvents have their own (D179), at 298.15 K, mPa s:
/// CoolProp 8.0.0 for the alcohols, the mean of the measured points for the others.
#[test]
fn pure_solvents_have_their_own_viscosity() {
    for (name, measured) in [
        ("Methanol", 0.5441),
        ("Ethanol", 1.0830),
        ("Monoethanolamine", 18.6),
        ("Propylene glycol", 43.5),
    ] {
        let r = stream(&[(name, 1.0)], 298.15, 5e5);
        let v = phase(&r, "liquid1")["properties"]["viscosity"].as_f64().unwrap() * 1e3;
        assert!((v / measured - 1.0).abs() < 0.05, "{name} {v}");
    }
    // Half solvent, half hydrocarbon: neither method.
    let r = stream(&[("Ethanol", 0.5), ("Toluene", 0.5)], 298.15, 5e5);
    let why = &phase(&r, "liquid1")["reasons"]["viscosity"];
    assert!(why["code"] == "outOfRange" && why["text"].as_str().unwrap().contains("Ethanol"));
    let r = stream(&[("Hydrogen sulfide", 1.0)], 290.0, 3e6);
    assert!(phase(&r, "liquid1")["properties"]["viscosity"].is_f64() && !said(&r, "warning", "polar"));
    let r = stream(&[("Ammonia", 1.0)], 280.0, 2e6);
    assert!(phase(&r, "liquid1")["properties"]["viscosity"].is_f64() && said(&r, "warning", "polar"));
}

/// D178: alcohols in hydrocarbons to 10 mol % have a value and a warning, more alcohol none; pure sulfolane its own (D179).
#[test]
fn measured_solvents_in_hydrocarbons_are_warned() {
    let mu = |z: &[(&str, f64)], t: f64| {
        let r = stream(z, t, 2e5);
        (
            phase(&r, "liquid1")["properties"]["viscosity"].as_f64(),
            said(&r, "warning", "the method is for hydrocarbons"),
        )
    };
    assert!(matches!(
        mu(&[("Toluene", 0.901), ("Ethanol", 0.099)], 298.15),
        (Some(_), true)
    ));
    assert!(mu(&[("Toluene", 0.89), ("Ethanol", 0.11)], 298.15).0.is_none());
    assert!(mu(&[("Sulfolane", 1.0)], 390.0).0.is_some());
    assert!(mu(&[("Sulfolane", 0.9), ("Monoethanolamine", 0.1)], 390.0).0.is_none());
}

/// D178: a trace of a compound without a dipole moment or a critical volume takes nothing away, much of it does.
#[test]
fn compounds_without_a_dipole_moment_or_volume() {
    let clean = stream(&[("Methane", 0.9), ("Ethane", 0.1)], 420.0, 1e5);
    for (name, some, much) in [
        ("R134a", 0.04, 0.06),
        ("Monoethanolamine", 0.01, 0.06),
        ("Sulfolane", 0.004, 0.006),
    ] {
        let at = |x: f64| {
            stream(
                &[("Methane", 0.9 * (1.0 - x)), ("Ethane", 0.1 * (1.0 - x)), (name, x)],
                420.0,
                1e5,
            )
        };
        for key in ["viscosity", "thermalConductivity"] {
            let of = |r: &Value| phase(r, "vapour")["properties"][key].as_f64();
            let (a, b) = (of(&clean).unwrap(), of(&at(1e-9)).unwrap());
            assert!((b / a - 1.0).abs() < 1e-6, "{name} {key} {a} {b}");
            assert!(of(&at(some)).is_some() && of(&at(much)).is_none(), "{name} {key}");
        }
        assert!(said(&at(some), "warning", name));
    }
}

/// D178: carbon dioxide is left out of a liquid's conductivity up to 20 mol %, the other traces beside it up to 2; a phase of it with methane keeps its own
/// method.
#[test]
fn carbon_dioxide_in_a_liquid_has_its_own_limit() {
    let k = |z: &[(&str, f64)]| {
        let r = stream(z, 313.15, 1e7);
        phase(&r, "liquid1")["properties"]["thermalConductivity"].as_f64()
    };
    let pure = k(&[("N-decane", 1.0)]).unwrap();
    // Kian and Scurto 2017: 124.5 mW/(m K) with 20.0 mol % at 40 C.
    let with = k(&[("N-decane", 0.8), ("Carbon dioxide", 0.2)]).unwrap();
    assert!((with / pure - 1.0).abs() < 1e-3 && (with / 0.1245 - 1.0).abs() < 0.05);
    assert!(k(&[("N-decane", 0.795), ("Carbon dioxide", 0.205)]).is_none());
    assert!(k(&[("N-decane", 0.8), ("Carbon dioxide", 0.185), ("Nitrogen", 0.015)]).is_some());
    assert!(k(&[("N-decane", 0.87), ("Carbon dioxide", 0.1), ("Nitrogen", 0.03)]).is_none());
}

/// D178: water's tension is that against the phase beside it, the vapour first, and the message says which.
#[test]
fn water_against_gas_and_oil() {
    let st = |z: &[(&str, f64)], t: f64, p: f64| {
        let r = stream(z, t, p);
        (phase(&r, "liquid2")["properties"]["surfaceTension"].as_f64(), r)
    };
    // Measured: 30.8 mN/m under carbon dioxide (10.1021/acs.jced.6b00858); pure water has 67.9.
    let (s, r) = st(&[("Water", 0.5), ("Carbon dioxide", 0.5)], 323.15, 1e7);
    assert!((s.unwrap() * 1e3 / 30.8 - 1.0).abs() < 0.1 && said(&r, "warning", "against the vapour"));
    let (s, r) = st(&[("Water", 0.5), ("Carbon dioxide", 0.5)], 323.15, 3e7);
    assert!(s.is_none() && phase(&r, "liquid2")["reasons"]["surfaceTension"]["code"] == "outOfRange");
    let (s, r) = st(&[("Water", 0.5), ("N-hexane", 0.5)], 300.0, 2e6);
    assert!((0.048..0.054).contains(&s.unwrap()) && said(&r, "warning", "against liquid1"));
    let (_, r) = st(&[("Water", 0.3), ("Methane", 0.4), ("N-decane", 0.3)], 320.0, 5e6);
    assert!(said(&r, "warning", "against the vapour"));
    let (s, r) = st(&[("Water", 1.0)], 298.15, 1e7);
    assert!((s.unwrap() - 0.07197).abs() < 1e-5 && !said(&r, "warning", "tension"));
}

/// D178: the tension does not step where the name of the other phase changes and its density does not.
#[test]
fn water_tension_does_not_depend_on_the_name() {
    let z = [
        ("Water", 0.4),
        ("Methane", 0.42),
        ("Ethane", 0.072),
        ("Propane", 0.06),
        ("N-butane", 0.03),
        ("N-hexane", 0.018),
    ];
    let mut names = std::collections::BTreeSet::new();
    let mut last: Option<f64> = None;
    for i in 0..60 {
        let r = stream(&z, 270.0 + f64::from(i) * 0.5 + 4.0, 3e7);
        let phases = &r["objects"]["s"]["phases"];
        names.extend(["liquid1", "vapour"].into_iter().filter(|n| phases[n].is_object()));
        let s = phase(&r, "liquid2")["properties"]["surfaceTension"].as_f64().unwrap();
        assert!(last.is_none_or(|l| (s / l - 1.0).abs() < 5e-3), "{i}: {last:?} {s}");
        last = Some(s);
    }
    assert_eq!(names.len(), 2, "the sweep crosses the change of name");
}

/// A gas analysis with its traces keeps every property of the gas without them, nearly the same.
#[test]
fn traces_take_nothing_away() {
    let base = [
        ("Methane", 0.80),
        ("Ethane", 0.08),
        ("Propane", 0.05),
        ("N-butane", 0.03),
        ("N-hexane", 0.04),
    ];
    let clean = stream(&base, 270.0, 5e6);
    for (trace, x) in [
        ("Helium", 2e-4),
        ("Hydrogen sulfide", 1e-4),
        ("Argon", 1e-4),
        ("Carbon dioxide", 1e-3),
    ] {
        let mut z: Vec<(&str, f64)> = base.iter().map(|c| (c.0, c.1 * (1.0 - x))).collect();
        z.push((trace, x));
        let r = stream(&z, 270.0, 5e6);
        for (ph, key) in [
            ("vapour", "viscosity"),
            ("vapour", "thermalConductivity"),
            ("liquid1", "viscosity"),
            ("liquid1", "thermalConductivity"),
            ("liquid1", "surfaceTension"),
        ] {
            let of = |r: &Value| phase(r, ph)["properties"][key].as_f64();
            let (a, b) = (of(&clean).unwrap(), of(&r));
            let b = b.unwrap_or_else(|| panic!("{trace}: no {ph} {key}: {}", phase(&r, ph)["reasons"][key]));
            assert!((b / a - 1.0).abs() < 0.01, "{trace}: {ph} {key} {a} {b}");
        }
        assert!(said(&r, "warning", trace), "{trace}");
    }
}

fn assay(kind: &str, first: f64, methods: &Value) -> Value {
    let t = [0.0, 25.0, 40.0, 70.0, 95.0, 120.0, 150.0, 165.0, 190.0];
    let points: Vec<Value> = ([0.0, 5.0, 10.0, 30.0, 50.0, 70.0, 90.0, 95.0, 100.0].iter().zip(t))
        .map(|(p, t)| json!({ "percent": p, "value": first + t }))
        .collect();
    call(
        "assay",
        &json!({ "name": "a", "curveType": kind, "points": points, "bulkSpecificGravity": 0.90, "methods": methods }),
    )
}

/// Complete D2887 and D1160 curves were refused: "the curve has no 0 % point".
#[test]
fn complete_curves_are_accepted() {
    let r = assay("d2887", 480.0, &json!({}))["result"].clone();
    assert_eq!(r["tbp"].as_array().unwrap().len(), 9, "{r}");
    assert_eq!(r["tbp"][0]["value"], 480.0);
    assert_eq!(r["cuts"].as_array().unwrap().len(), 10);
    let r = assay("d1160", 480.0, &json!({}))["result"].clone();
    assert_eq!(
        (&r["tbp"][0]["percent"], &r["tbp"][6]["percent"]),
        (&json!(0.0), &json!(100.0)),
        "{r}"
    );
    // The old conversion by name still has no 0 % point.
    let e = assay("d2887", 480.0, &json!({ "d2887": "daubertDirect" }));
    assert!(e["error"]["message"].is_string());
    // A start the correction cannot take is dropped with the reason, and the curve then has none.
    let e = assay("d1160", 300.0, &json!({}));
    assert!(e["error"]["message"].is_string());
}

/// A D2887 curve goes in and comes out of the stream as it was, inside the method that rebuilds a TBP.
#[test]
fn d2887_round_trip() {
    let a = assay("d2887", 480.0, &json!({}))["result"].clone();
    let names: Vec<&String> = a["composition"].as_object().unwrap().keys().collect();
    let r = call(
        "petroleumProperties",
        &json!({ "flowsheet": { "propertyPackage": "pr", "compounds": names, "hypotheticals": a["hypotheticals"] },
            "composition": a["composition"] }),
    )["result"]
        .clone();
    let sd = r["curves"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["kind"] == "d2887")
        .unwrap();
    assert_eq!(sd["basis"], "mass");
    for (p, want) in [
        (10.0, 520.0),
        (30.0, 550.0),
        (50.0, 575.0),
        (70.0, 600.0),
        (90.0, 630.0),
    ] {
        let got = (sd["points"].as_array().unwrap().iter())
            .find(|q| q["percent"] == p)
            .unwrap()["value"]
            .as_f64()
            .unwrap();
        assert!((got - want).abs() < 3.0, "{p} %: {got} {want}");
    }
}

/// D179: across temperature, composition and pressure through the API: every state has a value, falling with temperature, without a step; also where the aqueous
/// phase loses its name (50 mol % water) and at today's old limit of 1 mass %.
#[test]
fn solutions_have_no_step_through_the_api() {
    for (name, t0, t1) in [
        ("Methanol", 245.0, 371.0),
        ("Ethanol", 270.0, 351.0),
        ("Propylene glycol", 255.0, 448.0),
        ("Monoethanolamine", 285.0, 391.0),
        ("Methyl diethanolamine", 280.0, 391.0),
    ] {
        let mut names = std::collections::BTreeSet::new();
        let mut mu = |x: f64, t: f64, p: f64| {
            let r = stream(&[(name, x), ("Water", 1.0 - x)], t, p);
            let phases = &r["objects"]["s"]["phases"];
            let key = ["liquid1", "liquid2"]
                .into_iter()
                .find(|k| phases[k].is_object())
                .unwrap();
            assert!(!phases["vapour"].is_object(), "{name} {x} {t} {p}");
            names.insert(key);
            phases[key]["properties"]["viscosity"]
                .as_f64()
                .unwrap_or_else(|| panic!("{name} {x} {t}: {}", phases[key]["reasons"]))
        };
        for p in [2e6, 1e7] {
            for i in 0..=4 {
                let x = f64::from(i) * 0.25;
                let x = x.clamp(1e-4, 1.0);
                let mut last = f64::INFINITY;
                for j in 0..=5 {
                    let t = t0 + (t1 - t0) * f64::from(j) / 5.0;
                    let v = mu(x, t, p);
                    assert!(v < last, "{name} {x} {t}: {last} {v}");
                    last = v;
                }
            }
        }
        for x in [0.5, 0.002, 0.004, 0.006] {
            let t = 0.5 * (t0 + t1);
            let (a, b) = (mu(x * (1.0 - 1e-7), t, 2e6), mu(x * (1.0 + 1e-7), t, 2e6));
            assert!((a / b - 1.0).abs() < 1e-6, "{name} {x}: {a} {b}");
        }
        assert_eq!(names.len(), 2, "{name}: the sweep crosses the change of name");
    }
}

/// D179: a rich amine is never given its lean viscosity in silence.
#[test]
fn loaded_amine_through_the_api() {
    let r = stream(
        &[("Water", 0.86), ("Monoethanolamine", 0.11), ("Carbon dioxide", 0.03)],
        313.15,
        1e7,
    );
    let l = phase(&r, "liquid2");
    if l["composition"]["Carbon dioxide"].as_f64().unwrap() > 1e-3 && l["properties"]["viscosity"].is_f64() {
        assert!(said(&r, "warning", "no amine chemistry") && said(&r, "warning", "raised"));
    } else {
        assert_eq!(l["reasons"]["viscosity"]["code"], "outOfRange");
    }
    let r = stream(
        &[
            ("Water", 0.86),
            ("Methyl diethanolamine", 0.11),
            ("Carbon dioxide", 0.03),
        ],
        313.15,
        1e7,
    );
    let l = phase(&r, "liquid2");
    assert!(l["reasons"]["viscosity"]["code"] == "outOfRange" || said(&r, "warning", "no tested correction"));
}
