//! The density of phases with pseudo-components (task D164): the given density comes back, the volume behaves with T
//! and P, the label plays no part, and streams without pseudo-components are untouched.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_api::contract::Flowsheet;
use fs_api::{handle, package};
use fs_components::PseudoMethod;
use fs_flash::{FlashOptions, critical_points, flash_pt, stream_props};
use fs_thermo::{CubicPackage, PhaseLabel, Prop, RootChoice};
use serde_json::{Value, json};

const T_60F: f64 = (60.0 - 32.0) / 1.8 + 273.15;
const RHO_W: f64 = 999.016;
const ATM: f64 = 101_325.0;

fn call(method: &str, req: &Value) -> Value {
    let v: Value = serde_json::from_str(&handle(method, &req.to_string())).unwrap();
    assert!(v["error"].is_null(), "{method}: {v}");
    v["result"].clone()
}

struct Fluid {
    flowsheet: Value,
    z: Vec<f64>,
}

fn fluid(result: &Value, pkg: &str) -> Fluid {
    let c = result["composition"].as_object().unwrap();
    Fluid {
        flowsheet: json!({"propertyPackage": pkg, "compounds": c.keys().collect::<Vec<_>>(),
            "hypotheticals": result["hypotheticals"]}),
        z: c.values().map(|x| x.as_f64().unwrap()).collect(),
    }
}

fn pkg_of(f: &Value) -> CubicPackage {
    package(&serde_json::from_value::<Flowsheet>(f.clone()).unwrap()).unwrap()
}

fn assay(points: &[(f64, f64)], sg: f64) -> Value {
    let p: Value = points.iter().map(|&(p, t)| json!({"percent": p, "value": t})).collect();
    call(
        "assay",
        &json!({"name": "a", "points": p, "bulkSpecificGravity": sg, "cuts": 10}),
    )
}

/// Hondo Monterey, Riazi (2005) Table 4.3 (V069).
fn hondo() -> Value {
    assay(
        &[
            (0.0, 293.15),
            (15.1245, 448.15),
            (30.119, 568.15),
            (36.2809, 616.483),
            (61.3084, 838.15),
            (100.0, 1088.706),
        ],
        0.9377,
    )
}

fn kerosene() -> Value {
    assay(
        &[
            (0.0, 420.0),
            (10.0, 440.0),
            (30.0, 465.0),
            (50.0, 485.0),
            (70.0, 505.0),
            (90.0, 530.0),
            (100.0, 545.0),
        ],
        0.80,
    )
}

/// The fluid of a V068 case file, characterised for `pkg`.
fn case_fluid(file: &str, key: &str, pkg: &str) -> Fluid {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/cases/m5a")
        .join(file);
    let c: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut q = c["input"][key]["characterizeFluid"].clone();
    q["propertyPackage"] = json!(pkg);
    q["groups"] = json!(3);
    fluid(&call("characterizeFluid", &q), pkg)
}

/// The same fluid unlumped, to C80.
fn unlumped(file: &str, key: &str, pkg: &str) -> Value {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/cases/m5a")
        .join(file);
    let c: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut q = c["input"][key]["characterizeFluid"].clone();
    q["propertyPackage"] = json!(pkg);
    q.as_object_mut().unwrap().remove("groups");
    call("characterizeFluid", &q)
}

fn fluids() -> Vec<(String, Fluid)> {
    let mut out = Vec::new();
    for p in ["PR", "SRK"] {
        out.push((format!("Hondo {p}"), fluid(&hondo(), p)));
        out.push((format!("kerosene {p}"), fluid(&kerosene(), p)));
        for (n, f, k) in [
            ("Table 5.4", "V068-transport-table-5.4-pr-lumped.json", "fluid"),
            ("V067 gas", "V068-lumping-v067-gas-pr.json", "unlumped"),
            ("V067 oil", "V068-lumping-v067-oil-pr.json", "unlumped"),
        ] {
            out.push((format!("{n} {p}"), case_fluid(f, k, p)));
        }
    }
    out
}

fn volume(p: &CubicPackage, z: &[f64], t: f64, pr: f64) -> f64 {
    p.phase_props_without_energy(t, pr, z, RootChoice::Liquid, None, Some(pr))
        .unwrap()
        .molar_volume
}

/// The input datum: one pseudo-component at 60 F or 15 C, and an assay's own bulk SG at 60 F, to 1e-9.
#[test]
fn the_given_density_comes_back() {
    for (r, sg) in [(hondo(), 0.9377), (kerosene(), 0.80)] {
        for p in ["PR", "PR78", "SRK"] {
            let f = fluid(&r, p);
            let pk = pkg_of(&f.flowsheet);
            let m: f64 = pk.set.iter().zip(&f.z).map(|(c, x)| x * c.molar_mass.value).sum();
            let rho = m / volume(&pk, &f.z, T_60F, ATM);
            assert!((rho / (sg * RHO_W) - 1.0).abs() < 1e-9, "{p} {rho}");
        }
        // Each cut alone; and with a density at 15 C given instead.
        for h in r["hypotheticals"].as_array().unwrap() {
            let mut one = json!({"propertyPackage": "PR", "compounds": [h["name"]], "hypotheticals": [h]});
            let m = h["molecularWeight"].as_f64().unwrap() / 1000.0;
            let want = h["specificGravity"].as_f64().unwrap() * RHO_W;
            assert!((m / volume(&pkg_of(&one), &[1.0], T_60F, ATM) / want - 1.0).abs() < 1e-12);
            one["hypotheticals"][0]["density15c"] = json!(800.0);
            assert!((m / volume(&pkg_of(&one), &[1.0], 288.15, ATM) / 800.0 - 1.0).abs() < 1e-12);
        }
    }
}

/// The kerosene and Hondo with a component the database has no COSTALD constants for.
fn with_extra(r: &Value, pkg: &str, extra: &str, x: f64) -> Fluid {
    let mut f = fluid(r, pkg);
    f.flowsheet["compounds"].as_array_mut().unwrap().push(json!(extra));
    for z in &mut f.z {
        *z *= 1.0 - x;
    }
    f.z.push(x);
    f
}

/// Fluids holding hydrogen, helium, an alcohol, a glycol, an amine or a refrigerant.
fn fluids_with_extras() -> Vec<(String, Fluid)> {
    let mut out = Vec::new();
    for (e, x) in [
        ("Hydrogen", 0.02),
        ("Hydrogen", 0.15),
        ("Helium", 0.01),
        ("Methanol", 0.05),
        ("Propylene glycol", 0.02),
        ("Monoethanolamine", 0.02),
        ("R134a", 0.10),
    ] {
        for p in ["PR", "SRK"] {
            out.push((format!("kerosene + {x} {e}, {p}"), with_extra(&kerosene(), p, e, x)));
        }
        out.push((format!("Hondo + {x} {e}, PR"), with_extra(&hondo(), "PR", e, x)));
    }
    out
}

/// A component without COSTALD constants enters continuously: a trace moves the density by next to nothing, on both sides
/// of `Tr_m` 0.90, with and without a volume shift.
#[test]
fn a_trace_without_constants_does_not_move_the_density() {
    for r in [hondo(), kerosene()] {
        for e in [
            "Hydrogen",
            "Helium",
            "Methanol",
            "Ethanol",
            "Propylene glycol",
            "Monoethanolamine",
            "R134a",
        ] {
            for shift in [Value::Null, json!("pedersen")] {
                let mut f = with_extra(&r, "PR", e, 0.0);
                f.flowsheet["volumeShift"] = shift;
                let p = pkg_of(&f.flowsheet);
                for (t, q) in [(300.0, 1e6), (500.0, 5e6), (640.0, 2e7), (700.0, 5e7)] {
                    let rho = |x: f64| {
                        let g = with_extra(&r, "PR", e, x);
                        p.phase_props_without_energy(t, q, &g.z, RootChoice::Liquid, None, None)
                            .unwrap()
                            .density
                    };
                    let (a, b, c) = (rho(0.0), rho(1e-6), rho(1e-3));
                    assert!((b / a - 1.0).abs() < 1e-5, "{e} {t} K: {a} {b}");
                    assert!((c / a - 1.0).abs() < 5e-3, "{e} {t} K: {a} {c}");
                }
            }
        }
    }
}

/// The EOS partial molar volumes: they sum to the molar volume, and are the derivative of nV.
#[test]
fn partial_molar_volumes() {
    let f = with_extra(&kerosene(), "PR", "Hydrogen", 0.1);
    let p = pkg_of(&f.flowsheet);
    let (t, q) = (500.0, 1e7);
    let s = p.eos.solve(t, q, &f.z, RootChoice::Liquid).unwrap();
    let v = p.eos.partial_molar_volumes(t, &s);
    let sum: f64 = v.iter().zip(&f.z).map(|(v, x)| v * x).sum();
    assert!((sum / s.v - 1.0).abs() < 1e-12);
    for i in [0, f.z.len() - 1] {
        let nv = |d: f64| {
            let mut n = f.z.clone();
            n[i] += d;
            let total: f64 = n.iter().sum();
            let x: Vec<f64> = n.iter().map(|n| n / total).collect();
            total * p.eos.solve(t, q, &x, RootChoice::Liquid).unwrap().v
        };
        let num = (nv(1e-5) - nv(-1e-5)) / 2e-5;
        assert!((num / v[i] - 1.0).abs() < 1e-6, "{i}: {num} {}", v[i]);
    }
}

/// Density never rises with T nor falls with P, 0.35 to 2.4 times the pseudo-critical temperature of the COSTALD
/// mixture, 1 to 1000 bar; and along each isobar and isotherm it takes no step the EOS volume does not take.
#[test]
fn density_is_monotonic_and_continuous() {
    let ps = [1e5, 3e5, 1e6, 3e6, 5e6, 1e7, 2e7, 3e7, 5e7, 1e8];
    for (n, f) in fluids().into_iter().chain(fluids_with_extras()) {
        let p = pkg_of(&f.flowsheet);
        let mut eos = p.clone();
        eos.pseudo_density = None;
        eos.liquid_density = fs_thermo::LiquidDensityMethod::Eos;
        let kay: f64 = p.set.iter().zip(&f.z).map(|(c, x)| x * c.tc.value).sum();
        let grid: Vec<f64> = (0..=120).map(|i| kay * (0.4 + 0.02 * f64::from(i))).collect();
        let rows: Vec<Vec<(f64, f64)>> = ps
            .iter()
            .map(|&q| {
                grid.iter()
                    .map(|&t| (volume(&p, &f.z, t, q), volume(&eos, &f.z, t, q)))
                    .collect()
            })
            .collect();
        for (r, q) in rows.iter().zip(ps) {
            for (i, w) in r.windows(2).enumerate() {
                assert!(w[1].0 >= w[0].0, "{n}: density rises at {} K, {q} Pa", grid[i + 1]);
            }
        }
        for i in 0..grid.len() {
            for a in 1..ps.len() {
                assert!(
                    rows[a][i].0 <= rows[a - 1][i].0,
                    "{n}: density falls with P at {} K, {} Pa",
                    grid[i],
                    ps[a]
                );
            }
        }
        // Fine isotherms and isobars: a jump in the correction would show against the EOS volume's own step.
        for t in [0.7, 0.85, 0.95, 1.0, 1.1, 1.3].map(|r| r * kay) {
            let mut last: Option<(f64, f64)> = None;
            for i in 0..=500 {
                let q = 1e6 * (1.0 + 0.3 * f64::from(i));
                let now = (volume(&p, &f.z, t, q), volume(&eos, &f.z, t, q));
                if let Some(l) = last {
                    let (a, b) = ((now.0 / l.0 - 1.0).abs(), (now.1 / l.1 - 1.0).abs());
                    assert!(a < 4.0 * b + 2e-3, "{n}: step {a:.2e} (EOS {b:.2e}) at {t} K, {q} Pa");
                }
                last = Some(now);
            }
        }
    }
}

/// Two phases close to a critical point: the gap between the reported densities closes with the EOS's own.
#[test]
fn merging_phases_meet() {
    let mut n = 0;
    for (name, f) in fluids().into_iter().chain(fluids_with_extras()) {
        let p = pkg_of(&f.flowsheet);
        for c in critical_points(&p.eos, &f.z).unwrap() {
            let gap = |d: f64| -> Option<(f64, f64)> {
                let r = flash_pt(&p.eos, c.t, c.p * (1.0 - d), &f.z, &FlashOptions::default()).ok()?;
                (r.phases.len() == 2).then_some(())?;
                let s = stream_props(&p, &r).ok()?;
                let rho = |k: usize| s.phases[k].props.density;
                let m = |k: usize| s.phases[k].props.molar_mass / r.phases[k].eval.v;
                Some(((rho(0) - rho(1)).abs() / rho(0), (m(0) - m(1)).abs() / m(0)))
            };
            if let Some((g, e)) = gap(5e-4)
                && e < 0.06
            {
                n += 1;
                assert!(g < 1.6 * e + 1e-3, "{name}: {g} against the EOS's {e}");
            }
        }
    }
    assert!(n >= 6, "{n}");
}

/// Over the fluids' flashes, 250 to 600 K and 20 to 400 bar: a phase reported as vapour keeps the EOS volume up to the EOS
/// critical density (3.951 b on PR, 3.847 b on SRK). A denser one, which a gas above its critical temperature can be since
/// D170, has the density of its state, the same as with the name liquid. Its Z is that of the reported volume.
#[test]
fn reported_vapours_have_the_density_of_their_state() {
    let (mut light, mut dense) = (0, 0);
    for (name, f) in fluids() {
        let p = pkg_of(&f.flowsheet);
        for t in [250.0, 350.0, 450.0, 600.0] {
            for q in [2e6, 1e7, 2e7, 4e7] {
                let Ok(r) = flash_pt(&p.eos, t, q, &f.z, &FlashOptions::default()) else {
                    continue;
                };
                let s = stream_props(&p, &r).unwrap();
                for (ph, flashed) in s.phases.iter().zip(&r.phases) {
                    if ph.props.label != PhaseLabel::Vapour {
                        continue;
                    }
                    let (v, b) = (flashed.eval.v, p.eos.covolume(&ph.x));
                    let what = format!("{name} {t} K {q} Pa");
                    if v > 3.96 * b {
                        light += 1;
                        assert_eq!(ph.props.molar_volume, v, "{what}");
                    } else if v < 3.84 * b {
                        dense += 1;
                        let as_liquid = p
                            .phase_props_as(t, q, &ph.x, flashed.eval.root, PhaseLabel::Liquid)
                            .unwrap();
                        assert_eq!(ph.props.molar_volume, as_liquid.molar_volume, "{what}");
                    }
                    let Prop::Value(z) = ph.props.z else {
                        panic!("{what}: no Z")
                    };
                    let expected = q * ph.props.molar_volume / (fs_numerics::consts::R * t);
                    assert!((z / expected - 1.0).abs() < 1e-12, "{what}: {z} against {expected}");
                }
            }
        }
    }
    assert!(light > 25 && dense > 0, "{light} {dense}");
}

/// The stretch above `Tr_m` 0.90 needs COSTALD's volume there below the EOS critical volume. Pseudo-components of the
/// characterisation, normal boiling point 300 to 1150 K and Watson K 9.5 to 13.5, never miss it with any set of EOS
/// constants on any EOS (the density's own constants are not the EOS's), nor do the test fluids; a density far too low for the critical constants does, and falls back to the EOS volume with a warning.
#[test]
fn an_inconsistent_density_falls_back() {
    let note = |p: &CubicPackage, z: &[f64], t: f64, q: f64| {
        p.phase_props_without_energy(t, q, z, RootChoice::Liquid, None, None)
            .unwrap()
            .notes
            .iter()
            .any(|n| n.contains("too low for their critical"))
    };
    let mut n = 0;
    let (mut missed, mut fell_back) = (Vec::new(), false);
    for i in 0..=17 {
        let tb = 300.0 + 50.0 * f64::from(i);
        for k in 0..=8 {
            let kw = 9.5 + 0.5 * f64::from(k);
            let sg = fs_numerics::math::cbrt(1.8 * tb) / kw;
            for critical in [PseudoMethod::LeeKesler, PseudoMethod::Twu, PseudoMethod::RiaziDaubert] {
                let c = fs_components::characterise(
                    &fs_components::HypotheticalSpec {
                        name: "X".into(),
                        nbp: Some(tb),
                        sg: Some(sg),
                        ..Default::default()
                    },
                    fs_components::Characterisation {
                        critical,
                        ..Default::default()
                    },
                    0,
                );
                // Riazi-Daubert gives nothing usable at the heaviest corner.
                let Ok(c) = c.map(|c| c.compound) else { continue };
                let mut h = json!({"name": "X", "normalBoilingPoint": tb, "specificGravity": sg,
                    "molecularWeight": c.molar_mass.value * 1e3, "criticalTemperature": c.tc.value,
                    "criticalPressure": c.pc.value, "acentricFactor": c.omega.value,
                    "criticalVolume": c.vc.unwrap().value, "carbonNumber": 10.0});
                for pk in ["PR", "PR78", "SRK"] {
                    let p = pkg_of(&json!({"propertyPackage": pk, "compounds": ["X"], "hypotheticals": [h]}));
                    for tr in [0.90, 0.93, 0.97] {
                        for q in [c.pc.value, 1e7, 1e8] {
                            n += 1;
                            if note(&p, &[1.0], tr * c.tc.value, q) {
                                missed.push(format!("Tb {tb} Kw {kw} {critical:?} {pk} Tr {tr} {q:.3e} Pa"));
                            }
                        }
                    }
                }
                if i == 4 && k == 4 && critical == PseudoMethod::LeeKesler {
                    // A third of the density the EOS constants go with.
                    h["specificGravity"] = json!(sg / 3.0);
                    let p = pkg_of(&json!({"propertyPackage": "PR", "compounds": ["X"], "hypotheticals": [h]}));
                    fell_back = [0.5, 0.6, 0.7, 0.8, 0.9, 0.93, 0.97, 0.99]
                        .iter()
                        .any(|r| note(&p, &[1.0], r * c.tc.value, 1e7));
                }
            }
        }
    }
    // One corner is missed and falls back: Riazi-Daubert's EOS constants on PR and PR78 at Tb 1150 K, SG 1.34 (accepted).
    assert!(
        missed.len() <= 12 && missed.iter().all(|m| m.starts_with("Tb 1150 Kw 9.5 RiaziDaubert PR")),
        "{} of {n}: {missed:#?}",
        missed.len()
    );
    assert!(fell_back);
    assert!(n > 12_000, "{n}");
    for (name, f) in fluids() {
        let p = pkg_of(&f.flowsheet);
        let kay: f64 = p.set.iter().zip(&f.z).map(|(c, x)| x * c.tc.value).sum();
        for r in 0..30 {
            for q in [1e6, 1e7, 1e8] {
                assert!(!note(&p, &f.z, kay * (0.8 + 0.05 * f64::from(r)), q), "{name}");
            }
        }
    }
}

/// Each single cut of a Pedersen characterisation up to C80, whose EOS constants are far from the density's own (Tc 1442
/// against about 1200 K at C80): the stretch never runs backwards, and density falls with T and rises with P.
#[test]
fn single_pedersen_cuts() {
    let mut n = 0;
    for (file, key) in [
        ("V068-transport-table-5.4-pr-lumped.json", "fluid"),
        ("V068-lumping-v067-oil-pr.json", "unlumped"),
    ] {
        for pkg in ["PR", "PR78", "SRK"] {
            let r = unlumped(file, key, pkg);
            let cuts = r["hypotheticals"].as_array().unwrap();
            assert!(cuts.iter().any(|h| h["carbonNumber"] == 80.0), "no C80");
            for h in cuts {
                let p = pkg_of(&json!({"propertyPackage": pkg, "compounds": [h["name"]], "hypotheticals": [h]}));
                let tc = h["criticalTemperature"].as_f64().unwrap();
                let mut below: Option<Vec<f64>> = None;
                for i in 0..=36 {
                    let t = tc * (0.3 + 0.025 * f64::from(i));
                    let row: Vec<f64> = [1e5, 1e6, 1e7, 1e8]
                        .iter()
                        .map(|&q| {
                            let s = p
                                .phase_props_without_energy(t, q, &[1.0], RootChoice::Liquid, None, None)
                                .unwrap();
                            assert!(
                                !s.notes.iter().any(|n| n.contains("too low for their critical")),
                                "{pkg} {} {t} K {q} Pa",
                                h["name"]
                            );
                            n += 1;
                            s.density
                        })
                        .collect();
                    assert!(
                        row.windows(2).all(|w| w[1] >= w[0]),
                        "{pkg} {} {t} K: {row:?}",
                        h["name"]
                    );
                    if let Some(b) = &below {
                        assert!(
                            b.iter().zip(&row).all(|(b, r)| r <= b),
                            "{pkg} {} {t} K: {row:?}",
                            h["name"]
                        );
                    }
                    below = Some(row);
                }
            }
        }
    }
    assert!(n > 60_000, "{n}");
}

/// Energies, phase split and fugacities are the EOS's: only volumes change.
#[test]
fn only_the_volume_changes() {
    for (n, f) in fluids() {
        let p = pkg_of(&f.flowsheet);
        let mut q = p.clone();
        q.pseudo_density = None;
        let a = p.phase_props(320.0, 5e6, &f.z, RootChoice::Liquid).unwrap();
        let b = q.phase_props(320.0, 5e6, &f.z, RootChoice::Liquid).unwrap();
        assert_eq!(
            (a.h, a.s, a.g, a.u, a.cp, a.cv, &a.ln_phi),
            (b.h, b.s, b.g, b.u, b.cp, b.cv, &b.ln_phi),
            "{n}"
        );
    }
}

fn solve(fs: &Value, comp: &Value, t: f64, p: f64) -> Value {
    let mut q = fs.clone();
    q["saturationFor"] = json!([]);
    q["objects"] = json!([{"id": "s", "type": "material_stream", "composition": comp,
        "specs": {"temperature": {"si": t}, "pressure": {"si": p}, "molarFlow": {"si": 1.0}}}]);
    call("solve", &q)
}

fn texts(r: &Value, level: &str) -> Vec<String> {
    r["messages"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|m| m["level"] == level)
        .map(|m| m["text"].as_str().unwrap().to_string())
        .collect()
}

/// A stream or aqueous phase without pseudo-components in a flowsheet that has some keeps today's density.
#[test]
fn other_streams_and_water_keep_the_default() {
    let k = kerosene();
    let h = k["hypotheticals"].as_array().unwrap();
    let names: Vec<&str> = h.iter().map(|x| x["name"].as_str().unwrap()).collect();
    let mut all = vec!["N-hexane", "N-decane", "Water"];
    all.extend(&names);
    let with = json!({"propertyPackage": "PR", "compounds": all, "hypotheticals": h});
    let without = json!({"propertyPackage": "PR", "compounds": ["N-hexane", "N-decane", "Water"]});
    let comp = json!({"N-hexane": 0.5, "N-decane": 0.5});
    let rho = |r: &Value, ph: &str| {
        r["objects"]["s"]["phases"][ph]["properties"]["density"]
            .as_f64()
            .unwrap()
    };
    let (a, b) = (solve(&with, &comp, 320.0, 5e6), solve(&without, &comp, 320.0, 5e6));
    assert!((rho(&a, "liquid1") / rho(&b, "liquid1") - 1.0).abs() < 1e-12);
    // Oil and water: the water phase is as dense as water with hexane.
    let mut oil = k["composition"].as_object().unwrap().clone();
    for v in oil.values_mut() {
        *v = json!(v.as_f64().unwrap() * 0.5);
    }
    oil.insert("Water".into(), json!(0.5));
    let a = solve(&with, &json!(oil), 320.0, 5e5);
    let b = solve(&without, &json!({"N-hexane": 0.5, "Water": 0.5}), 320.0, 5e5);
    assert!((rho(&a, "liquid2") / rho(&b, "liquid2") - 1.0).abs() < 1e-3);
}

/// The messages say what was used, and a very heavy oil is warned about in plain words.
#[test]
fn messages() {
    let run = |r: &Value| solve(&fluid(r, "PR").flowsheet, &r["composition"], 300.0, 1e5);
    let (h, k) = (run(&hondo()), run(&kerosene()));
    for r in [&h, &k] {
        let info = texts(r, "info");
        assert!(
            info.iter().any(|t| t.contains("its own density") && t.contains("D164")),
            "{info:?}"
        );
        assert!(!info.iter().any(|t| t.contains("volume from the EOS")), "{info:?}");
    }
    let w = texts(&h, "warning");
    assert!(
        w.iter()
            .any(|t| t.contains("acentric factor above 1") && t.contains("55 to 79 %")),
        "{w:?}"
    );
    assert!(
        !texts(&k, "warning")
            .iter()
            .any(|t| t.contains("acentric factor above 1"))
    );
    // liquidDensity "eos" is the EOS's, as asked.
    let mut f = fluid(&kerosene(), "PR").flowsheet;
    f["liquidDensity"] = json!("eos");
    let e = solve(&f, &kerosene()["composition"], 300.0, 1e5);
    assert!(!texts(&e, "info").iter().any(|t| t.contains("D164")));
    // A user's gas with a critical temperature below 60 F: its density at 60 F is no liquid's, so it has no COSTALD constants. It is
    // named as such, with a warning when it is most of the liquid.
    for (x, level, text) in [
        (0.1, "info", "adds its partial molar volume"),
        (0.3, "warning", "more than a quarter of this phase"),
        (0.6, "warning", "own density is not reproduced"),
    ] {
        let mut comp = kerosene()["composition"].as_object().unwrap().clone();
        for v in comp.values_mut() {
            *v = json!(v.as_f64().unwrap() * (1.0 - x));
        }
        comp.insert("X".into(), json!(x));
        let mut f = fluid(&kerosene(), "PR").flowsheet;
        f["compounds"].as_array_mut().unwrap().push(json!("X"));
        f["hypotheticals"].as_array_mut().unwrap().push(
            json!({"name": "X", "normalBoilingPoint": 140.0, "molecularWeight": 28.0, "criticalTemperature": 270.0,
            "criticalPressure": 5e6, "acentricFactor": 0.1, "specificGravity": 0.35, "criticalVolume": 1.3e-4, "carbonNumber": 2.0}),
        );
        let w = texts(&solve(&f, &json!(comp), 300.0, 5e6), level);
        assert!(w.iter().any(|t| t.contains(text)), "{x}: {w:?}");
        // The notice of the coming limit is given between a quarter and a half only.
        let near = w.iter().any(|t| t.contains("more than a quarter of this phase"));
        assert_eq!(near, x == 0.3, "{x}: {w:?}");
    }
    // A small part of the liquid by mass is warned about, a large one is not (D164, D167).
    for (share, warned) in [(1e-6, true), (0.05, true), (0.30, false)] {
        let mut f = fluid(&kerosene(), "PR").flowsheet;
        f["compounds"].as_array_mut().unwrap().push(json!("N-decane"));
        let mut comp = kerosene()["composition"].as_object().unwrap().clone();
        for v in comp.values_mut() {
            *v = json!(v.as_f64().unwrap() * share);
        }
        comp.insert("N-decane".into(), json!(1.0 - share));
        let w = texts(&solve(&f, &json!(comp), 300.0, 1e5), "warning");
        let n = w.iter().filter(|t| t.contains("less than 10 % of this phase")).count();
        assert_eq!(n, usize::from(warned), "{share}: {w:?}");
    }
    assert!(!texts(&k, "warning").iter().any(|t| t.contains("less than 10 %")));
}

/// The density of a cut depends on its boiling point, SG and molar mass, not on the critical constants its equation of
/// state uses, whether they come from a characterisation set or from the user.
#[test]
fn eos_constants_do_not_enter_the_density() {
    let rho = |pkg: &str, scale: [f64; 3]| {
        let mut h = kerosene()["hypotheticals"][5].clone();
        for (k, f) in ["criticalTemperature", "criticalPressure", "acentricFactor"]
            .iter()
            .zip(scale)
        {
            h[*k] = json!(h[*k].as_f64().unwrap() * f);
        }
        let p = pkg_of(&json!({"propertyPackage": pkg, "compounds": [h["name"]], "hypotheticals": [h]}));
        volume(&p, &[1.0], 450.0, 3e7)
    };
    let want = rho("PR", [1.0; 3]);
    for pkg in ["PR", "PR78", "SRK"] {
        for scale in [
            [1.0; 3],
            [1.05, 1.0, 1.0],
            [1.0, 0.8, 1.0],
            [1.0, 1.0, 0.3],
            [0.97, 1.2, 1.5],
        ] {
            assert_eq!(rho(pkg, scale), want, "{pkg} {scale:?}");
        }
    }
}

/// D165: Hondo Monterey is one liquid at 300 and 350 K and 1 atm on every EOS, as HYSYS gives it (R17a). A crude whose
/// last cuts boil above Twu's own range (EC00506 of V073, to 1360 K) is accepted, with a warning for each step. It
/// still drops a small heavy phase, a known limit: its last three cuts, 1.2 mol % with M 1600 to 3500, are
/// extrapolated from a curve that ends at 923 K.
#[test]
fn hondo_is_one_liquid_and_heavier_crudes_are_accepted() {
    let points = [
        (2.3, 313.15),
        (9.0, 393.15),
        (18.9, 473.15),
        (33.1, 573.15),
        (48.9, 673.15),
        (64.3, 773.15),
        (75.5, 873.15),
        (80.0, 923.15),
    ];
    let p: Value = points.iter().map(|&(p, t)| json!({"percent": p, "value": t})).collect();
    let dense = call(
        "assay",
        &json!({"name": "b", "curveType": "tbp", "basis": "mass", "points": p, "cuts": 10,
            "bulkSpecificGravity": 0.8714, "methods": {"ends": "riazi"}}),
    );
    let last = dense["hypotheticals"].as_array().unwrap().last().unwrap();
    assert!(last["normalBoilingPoint"].as_f64().unwrap() > 1200.0);
    let text = dense["warnings"].to_string();
    assert!(
        text.contains("critical-constants-continued") && text.contains("acentric-factor-held"),
        "{text}"
    );
    // The second liquid of such a crude is named as unconfirmed; a crude that stays one liquid has no such warning.
    for (r, warned) in [(&dense, true), (&hondo(), false)] {
        let f = fluid(r, "pr");
        let w = texts(&solve(&f.flowsheet, &r["composition"], 300.0, ATM), "warning");
        let named = w
            .iter()
            .any(|t| t.contains("no measurement confirms that it separates"));
        assert_eq!(named, warned, "{w:?}");
    }
    for p in ["pr", "pr78", "srk"] {
        let f = fluid(&hondo(), p);
        let pkg = pkg_of(&f.flowsheet);
        for t in [300.0, 350.0] {
            let r = flash_pt(&pkg.eos, t, ATM, &f.z, &FlashOptions::default()).unwrap();
            assert_eq!(r.phases.len(), 1, "{p} at {t} K");
        }
    }
}

/// D173: a curve that starts far below ambient gives a first cut that is close to its critical temperature at 60 F, where the
/// pressure term of Thomson et al. 1982 has no value at 1 atm. Such a crude (made up) calculates everywhere, falls in density with
/// T and rises with P, and gives its SG back. A start still colder gives a cut without a liquid volume at 60 F.
#[test]
fn a_crude_with_a_very_light_first_cut_calculates() {
    let crude = |start: f64| {
        assay(
            &[
                (0.0, start),
                (3.0, 290.0),
                (6.0, 375.0),
                (14.0, 475.0),
                (30.0, 600.0),
                (60.0, 805.0),
                (100.0, 1088.706),
            ],
            0.91,
        )
    };
    for (start, exact) in [(140.0, true), (133.0, true), (100.0, false)] {
        let r = crude(start);
        for pk in ["PR", "PR78", "SRK"] {
            let f = fluid(&r, pk);
            let p = pkg_of(&f.flowsheet);
            let light = p.pseudo_density.as_ref().unwrap().constants(&p.set)[0];
            assert_eq!(light.is_some(), exact, "{start} {pk}: {light:?}");
            let rho = |t: f64, p_: f64| {
                let q = p
                    .phase_props_without_energy(t, p_, &f.z, RootChoice::Liquid, None, None)
                    .unwrap();
                assert!(
                    !q.notes.iter().any(|n| n.starts_with(fs_thermo::density::FALLBACK)),
                    "{:?}",
                    q.notes
                );
                q.density
            };
            let sg = rho(T_60F, ATM) / RHO_W;
            assert!(
                (sg / 0.91 - 1.0).abs() < if exact { 1e-6 } else { 5e-3 },
                "{start} {pk}: SG {sg}"
            );
            for q in [5e6, 1e7, 3e7] {
                let row: Vec<f64> = (0..=25).map(|k| rho(250.0 + 10.0 * f64::from(k), q)).collect();
                assert!(row.windows(2).all(|w| w[1] < w[0]), "{start} {pk} {q}: {row:?}");
                assert!(row[5] > rho(300.0, 1e6), "{start} {pk} {q}");
            }
            for (t, q) in [(250.0, 1e5), (300.0, 1e5), (400.0, 1e6), (500.0, 3e7)] {
                let s = solve(&f.flowsheet, &r["composition"], t, q);
                assert!(texts(&s, "error").is_empty(), "{start} {pk} {t} {q}: {s}");
            }
        }
    }
}

/// D173: a component whose density data give nothing usable is warned about by name, and the stream still solves.
#[test]
fn a_failing_density_warns_and_does_not_stop_the_stream() {
    let mut f = fluid(&kerosene(), "PR").flowsheet;
    // The correlation gives a critical temperature below this boiling point, so the given constants are used; the acentric factor makes COSTALD's volume
    // negative.
    f["hypotheticals"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name": "X", "normalBoilingPoint": 900.0,
        "molecularWeight": 110.0, "specificGravity": 0.6, "criticalTemperature": 1000.0, "criticalPressure": 2.8e6,
        "acentricFactor": 9.0, "criticalVolume": 4e-4, "carbonNumber": 8.0}));
    f["compounds"].as_array_mut().unwrap().push(json!("X"));
    let mut comp = kerosene()["composition"].as_object().unwrap().clone();
    for v in comp.values_mut() {
        *v = json!(v.as_f64().unwrap() * 0.95);
    }
    comp.insert("X".into(), json!(0.05));
    let s = solve(&f, &json!(comp), 300.0, 1e6);
    assert!(texts(&s, "error").is_empty(), "{s}");
    let w = texts(&s, "warning");
    assert!(
        w.iter()
            .any(|t| t.contains("density method failed: X:") && t.contains("volume flow")),
        "{w:?}"
    );
}
