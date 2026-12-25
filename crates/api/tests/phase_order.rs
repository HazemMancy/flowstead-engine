//! Which phase is the vapour: the loosest packed of an equilibrium, by v / b, if it is a gas (D163); and which dense fluid
//! is a gas: one above its critical temperature (D170).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::panic)]

use fs_flash::{
    DenseFluid, FlashError, FlashOptions, SaturationOptions, critical_points, dense_fluid, flash_p_vf, flash_pt,
    flash_t_vf,
};
use fs_thermo::{CubicPackage, PhaseLabel};
use serde_json::{Value, json};

fn package(name: &str, compounds: Value, hypotheticals: Value) -> CubicPackage {
    let fs = json!({ "propertyPackage": name, "compounds": compounds, "hypotheticals": hypotheticals });
    fs_api::package(&serde_json::from_value(fs).unwrap()).unwrap()
}

/// Oil 1 of Lindeloff et al. (2004) Table 1: C7+ 57.99 mol %, M 296, 955 kg/m3, in three groups.
fn oil_1() -> (CubicPackage, Vec<f64>) {
    let defined: Vec<Value> = [
        ("nitrogen", 0.9),
        ("carbon dioxide", 0.14),
        ("methane", 38.78),
        ("ethane", 2.03),
        ("propane", 0.06),
        ("isobutane", 0.01),
        ("n-butane", 0.05),
        ("n-hexane", 0.04),
    ]
    .iter()
    .map(|(c, a)| json!({ "compound": c, "amount": a }))
    .collect();
    let request = json!({
        "propertyPackage": "srk", "cMax": 80, "groups": 3,
        "fluids": [{ "name": "oil1", "defined": defined, "carbonNumbers": [],
            "plus": { "carbonNumber": 7, "amount": 57.99, "molecularWeight": 296, "density15c": 955.0 } }]
    });
    let doc: Value = serde_json::from_str(&fs_api::handle("characterizeFluid", &request.to_string())).unwrap();
    let r = &doc["result"];
    let composition = r["composition"].as_object().unwrap();
    let names: Vec<&String> = composition.keys().collect();
    let z = composition.values().map(|v| v.as_f64().unwrap()).collect();
    (package("SRK", json!(names), r["hypotheticals"].clone()), z)
}

fn molar_mass(pkg: &CubicPackage, x: &[f64]) -> f64 {
    pkg.set.iter().zip(x).map(|(c, x)| c.molar_mass.value * x).sum()
}

const T: f64 = 328.15;

/// From 115 bar the oil has the larger Z. The gas is still the vapour, and beta its fraction, falling with pressure.
#[test]
fn a_heavy_oil_is_the_liquid() {
    let (pkg, z) = oil_1();
    let mut last = 1.0;
    for p in [60e5, 104.4e5, 115e5, 138.9e5, 202.6e5, 242e5] {
        let f = flash_pt(&pkg.eos, T, p, &z, &FlashOptions::default()).unwrap();
        let [gas, oil] = &f.phases[..] else {
            panic!("{p}: {} phases", f.phases.len())
        };
        assert_eq!((gas.label, oil.label), (PhaseLabel::Vapour, PhaseLabel::Liquid));
        assert!(
            molar_mass(&pkg, &gas.x) < 0.018 && molar_mass(&pkg, &oil.x) > 0.18,
            "{p}"
        );
        assert_eq!(f.beta.to_bits(), gas.fraction.to_bits());
        assert!(f.beta < last);
        assert_eq!(oil.eval.z > gas.eval.z, p > 110e5, "{p}");
        last = f.beta;
    }
}

/// Refused before D163 as "no stable state": vapour fractions 0.02 to 0.2, where the oil has the larger Z.
#[test]
fn vapour_fractions_of_a_heavy_oil_are_found() {
    let (pkg, z) = oil_1();
    for (vf, bar) in [
        (0.02, 245.32),
        (0.05, 224.83),
        (0.0831, 202.61),
        (0.15, 158.88),
        (0.2, 127.27),
    ] {
        let r = flash_t_vf(&pkg.eos, T, vf, &z, &SaturationOptions::default()).unwrap();
        assert!((r.primary.p / 1e5 - bar).abs() < 0.01, "{vf}: {}", r.primary.p);
        assert!(molar_mass(&pkg, &r.primary.y) < 0.018);
        let f = flash_pt(&pkg.eos, T, r.primary.p, &z, &FlashOptions::default()).unwrap();
        assert!((f.beta - vf).abs() < 1e-7, "{vf}: {}", f.beta);
    }
}

/// The phase rich in `light` comes first; `densest` and `largest_z` say which phase the two other measures would
/// have called the vapour wrongly.
struct Hard {
    light: &'static str,
    heavy: &'static str,
    z: f64,
    t: f64,
    bar: f64,
    light_is_denser: bool,
    heavy_has_larger_z: bool,
}

#[test]
fn hard_cases() {
    let case = |light, heavy, z, t, bar, light_is_denser, heavy_has_larger_z| Hard {
        light,
        heavy,
        z,
        t,
        bar,
        light_is_denser,
        heavy_has_larger_z,
    };
    let co2 = "Carbon dioxide";
    for c in [
        case(co2, "Water", 0.5, 300.0, 200.0, true, false),
        case(co2, "Water", 0.5, 310.0, 1000.0, true, false),
        case(co2, "Water", 0.5, 400.0, 1000.0, true, false),
        case("Hydrogen", "N-hexadecane", 0.6, 300.0, 200.0, false, true),
        case("Nitrogen", "N-decane", 0.6, 300.0, 300.0, false, true),
        case("Nitrogen", "N-decane", 0.6, 400.0, 400.0, false, true),
        case("Methane", "N-eicosane", 0.5, 320.0, 100.0, false, true),
        case(co2, "N-hexadecane", 0.8, 290.0, 60.0, true, true),
        case(co2, "N-hexadecane", 0.8, 300.0, 100.0, true, true),
    ] {
        let pkg = package("Peng-Robinson (PR)", json!([c.light, c.heavy]), json!([]));
        let f = flash_pt(&pkg.eos, c.t, c.bar * 1e5, &[c.z, 1.0 - c.z], &FlashOptions::default()).unwrap();
        let what = format!("{} / {} at {} K, {} bar", c.light, c.heavy, c.t, c.bar);
        let [a, b] = &f.phases[..] else {
            panic!("{what}: {} phases", f.phases.len())
        };
        assert!(a.x[0] > b.x[0], "{what}");
        let density = |k: usize| molar_mass(&pkg, &f.phases[k].x) / f.phases[k].eval.v;
        assert_eq!(density(0) > density(1), c.light_is_denser, "{what}");
        assert_eq!(b.eval.z > a.eval.z, c.heavy_has_larger_z, "{what}");
    }
}

fn stream(pkg: &str, composition: &Value, t: f64, p: f64) -> Value {
    let compounds: Vec<&String> = composition.as_object().unwrap().keys().collect();
    let fs = json!({
        "propertyPackage": pkg, "compounds": compounds, "connections": [],
        "objects": [{ "id": "s", "type": "material_stream", "composition": composition,
            "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } } }]
    });
    let doc: Value = serde_json::from_str(&fs_api::handle("solve", &fs.to_string())).unwrap();
    let s = doc["result"]["objects"]["s"].clone();
    assert_eq!(s["status"], "solved", "{doc}");
    s
}

fn lean_gas() -> Value {
    json!({ "Nitrogen": 0.01, "Carbon dioxide": 0.02, "Methane": 0.88, "Ethane": 0.06, "Propane": 0.02, "N-butane": 0.01 })
}

/// Pipeline gas is a gas at every pressure, with a conductivity. Before D170 it was a liquid from 150 bar at 280 K, and
/// its conductivity was refused.
#[test]
fn a_dense_lean_gas_is_a_gas() {
    for pkg in ["Peng-Robinson (PR)", "SRK"] {
        for t in [280.0, 310.0, 350.0] {
            for bar in [50.0, 100.0, 150.0, 200.0, 300.0, 500.0] {
                let s = stream(pkg, &lean_gas(), t, bar * 1e5);
                assert_eq!(s["properties"]["vapourFraction"], 1.0, "{pkg} {t} K {bar} bar");
                let k = s["phases"]["vapour"]["properties"]["thermalConductivity"].as_f64();
                assert!(k.is_some_and(|k| k > 0.02), "{pkg} {t} K {bar} bar: {k:?}");
            }
        }
    }
}

/// The gas beside a heavy oil at 202.6 and 242 bar, where its phase identification parameter is above 1, is reported as
/// the vapour, with a vapour fraction. Before D163 it was a second liquid.
#[test]
fn the_dense_gas_beside_an_oil_is_the_vapour() {
    let (pkg, z) = oil_1();
    for (p, fraction) in [(202.6e5, 0.0831), (242e5, 0.0248)] {
        let f = flash_pt(&pkg.eos, T, p, &z, &FlashOptions::default()).unwrap();
        let s = fs_flash::stream_props(&pkg, &f).unwrap();
        assert_eq!(s.phases[0].label, PhaseLabel::Vapour);
        assert_eq!(s.phases[1].label, PhaseLabel::Liquid);
        assert!(
            (s.phases[0].fraction - fraction).abs() < 1e-3,
            "{}",
            s.phases[0].fraction
        );
        assert!(s.phases[0].props.molar_mass < 0.018);
    }
}

/// The dense fluid changes name at the critical temperature of Heidemann and Khalil, which the test does not compute; a live
/// oil stays a liquid far above the mole-fraction average of the critical temperatures.
#[test]
fn the_name_changes_at_the_critical_temperature() {
    let rich = json!(["Methane", "Ethane", "Propane", "N-butane", "N-pentane", "N-hexane"]);
    let rich = (
        package("Peng-Robinson (PR)", rich, json!([])),
        vec![0.70, 0.12, 0.08, 0.05, 0.03, 0.02],
    );
    let average = |pkg: &CubicPackage, z: &[f64]| (0..z.len()).map(|i| z[i] * pkg.eos.constants(i).tc).sum::<f64>();
    for (pkg, z) in [rich, oil_1()] {
        let tc = critical_points(&pkg.eos, &z).unwrap().last().unwrap().t;
        assert!(tc > average(&pkg, &z) + 40.0);
        for (t, gas) in [
            (0.8 * tc, false),
            (0.999 * tc, false),
            (1.001 * tc, true),
            (1.3 * tc, true),
        ] {
            let v = pkg.eos.eval(t, 6e7, &z, fs_thermo::RootChoice::MinGibbs).unwrap().v;
            assert_eq!(
                dense_fluid(&pkg.eos, &z, t, v).unwrap() == DenseFluid::Gas,
                gas,
                "{t} K, Tc {tc} K"
            );
        }
    }
}

/// Two liquids have no vapour fraction: the flash at one is refused, and says why.
#[test]
fn a_split_into_two_liquids_has_no_vapour_fraction() {
    for (name, compounds, z, p, vf) in [
        ("SRK", ["Methane", "N-decane"], [0.6, 0.4], 2.0e9, 0.0),
        (
            "Peng-Robinson (PR)",
            ["Carbon dioxide", "N-hexadecane"],
            [0.8, 0.2],
            1.2e7,
            0.5,
        ),
        ("Peng-Robinson (PR)", ["N-hexane", "Water"], [0.5, 0.5], 1.0e7, 0.5),
    ] {
        let pkg = package(name, json!(compounds), json!([]));
        match flash_p_vf(&pkg.eos, p, vf, &z, &SaturationOptions::default()) {
            Err(FlashError::SpecNotReachable { .. } | FlashError::NoPhysicalSaturation { .. }) => {}
            // Another state, with a vapour, may exist at that pressure.
            Ok(r) => {
                for s in std::iter::once(&r.primary).chain(&r.others) {
                    let y = pkg.eos.eval(s.t, s.p, &s.y, fs_thermo::RootChoice::Vapour).unwrap();
                    assert_eq!(
                        fs_flash::name_phase(&pkg.eos, s.t, s.p, &s.y, &y).unwrap(),
                        DenseFluid::Gas,
                        "{compounds:?} at {} K",
                        s.t
                    );
                }
            }
            Err(e) => panic!("{compounds:?}: {e}"),
        }
    }
}

/// The gas of Pedersen et al. (2024) Table 5.12, in three groups.
fn table_5_12_gas(package_name: &str, case: &str) -> (CubicPackage, Vec<f64>) {
    let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/cases/m5a")
        .join(case);
    let case: Value = serde_json::from_str(&std::fs::read_to_string(file).unwrap()).unwrap();
    let request = case["input"]["lumped"]["characterizeFluid"].to_string();
    let doc: Value = serde_json::from_str(&fs_api::handle("characterizeFluid", &request)).unwrap();
    let r = &doc["result"];
    let composition = r["composition"].as_object().unwrap();
    let names: Vec<&String> = composition.keys().collect();
    let z = composition.values().map(|v| v.as_f64().unwrap()).collect();
    (package(package_name, json!(names), r["hypotheticals"].clone()), z)
}

/// Below the mole-fraction average of the critical temperatures (221 K) the exact one decides (D170). With PR it is 190.6 K:
/// the dense fluid at 202.5 K is a gas with a dew point. With SRK this fluid has no critical point: refused, and it says so.
#[test]
fn below_the_average_the_exact_critical_temperature_decides() {
    let o = SaturationOptions::default();
    let (pkg, z) = table_5_12_gas("Peng-Robinson (PR)", "V068-lumping-v067-gas-pr.json");
    let r = flash_p_vf(&pkg.eos, 77.1241e5, 1.0, &z, &o).unwrap();
    let all: Vec<f64> = std::iter::once(r.primary.t)
        .chain(r.others.iter().map(|s| s.t))
        .collect();
    assert!(all.iter().any(|t| (t - 202.496).abs() < 0.01), "{all:?}");
    let (pkg, z) = table_5_12_gas("SRK", "V068-lumping-v067-gas-srk.json");
    assert!(critical_points(&pkg.eos, &z).unwrap().is_empty());
    let r = flash_p_vf(&pkg.eos, 85.5498e5, 1.0, &z, &o).unwrap();
    assert!(r.others.iter().chain([&r.primary]).all(|s| s.t > 300.0));
    assert!(
        r.notes
            .iter()
            .any(|n| n.contains("no critical point with this equation of state")),
        "{:?}",
        r.notes
    );
}
