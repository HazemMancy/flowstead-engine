//! Flowsheet hypotheticals (D156 Q-G1, Q-G2, Q-G3): an `assay` or `characterizeFluid` result, sent through JSON as
//! Flowstead would, gives `solve` the route's own compounds bit for bit and the route's own package.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use crate::build::build_model;
use crate::contract::{AssayRequest, AssayResult, CharacterizeFluidRequest, Flowsheet, Hypothetical};
use crate::{assay, characterize};
use fs_components::{Compound, Sourced};
use fs_flash::{FlashOptions, flash_pt};
use fs_thermo::EosFamily;
use fs_thermo::characterised::{C7PlusShift, characterised_package};
use fs_thermo::ideal::Basis;
use serde_json::json;

fn bits(a: &Option<Sourced<f64>>) -> Option<u64> {
    a.as_ref().map(|v| v.value.to_bits())
}

/// Every numeric property of a compound the engine reads, bit for bit.
fn same_compound(a: &Compound, b: &Compound) {
    let n = &a.name;
    assert_eq!(a.molar_mass.value.to_bits(), b.molar_mass.value.to_bits(), "{n} M");
    assert_eq!(a.tc.value.to_bits(), b.tc.value.to_bits(), "{n} Tc");
    assert_eq!(a.pc.value.to_bits(), b.pc.value.to_bits(), "{n} Pc");
    assert_eq!(a.omega.value.to_bits(), b.omega.value.to_bits(), "{n} omega");
    for (what, x, y) in [
        ("Vc", &a.vc, &b.vc),
        ("Tb", &a.tb, &b.tb),
        ("hf", &a.hf_ig_298, &b.hf_ig_298),
        ("s0", &a.s_ig_298, &b.s_ig_298),
        ("parachor", &a.parachor, &b.parachor),
        ("carbon number", &a.carbon_number, &b.carbon_number),
        ("std density", &a.std_liquid_density, &b.std_liquid_density),
        ("V*", &a.costald_vstar, &b.costald_vstar),
        ("Z_RA", &a.z_ra, &b.z_ra),
        ("dipole", &a.dipole, &b.dipole),
    ] {
        assert_eq!(bits(x), bits(y), "{n} {what}");
    }
    assert_eq!(a.cp_ig.map(|c| c.value), b.cp_ig.map(|c| c.value), "{n} cp");
    assert_eq!(a.family, b.family, "{n} family");
    assert_eq!(a.origin, b.origin, "{n} origin");
    assert_eq!(a.cp_ig_strict, b.cp_ig_strict, "{n}");
}

/// The result as Flowstead receives it: through JSON text. serde_json's default float parsing is best-effort
/// (within one unit in the last place); its `float_roundtrip` feature is exact but moves existing outputs at that
/// level, a separate ruling (D156).
fn wire(r: &AssayResult) -> AssayResult {
    serde_json::from_str(&serde_json::to_string(r).unwrap()).unwrap()
}

fn flowsheet(package: &str, r: &AssayResult, shift: Option<&str>) -> Flowsheet {
    let names: Vec<String> = r.composition.keys().cloned().collect();
    serde_json::from_value(json!({
        "propertyPackage": package,
        "compounds": names,
        "hypotheticals": r.hypotheticals,
        "volumeShift": shift,
    }))
    .unwrap()
}

fn crude() -> AssayRequest {
    serde_json::from_value(json!({
        "name": "crude",
        "curveType": "tbp",
        "basis": "volume",
        "points": [
            {"percent": 0.0, "value": 310.0}, {"percent": 10.0, "value": 370.0}, {"percent": 30.0, "value": 470.0},
            {"percent": 50.0, "value": 560.0}, {"percent": 70.0, "value": 660.0}, {"percent": 90.0, "value": 790.0},
            {"percent": 100.0, "value": 900.0}
        ],
        "bulkSpecificGravity": 0.85,
        "cuts": 8,
        "lightEnds": { "propane": 0.01, "n-butane": 0.02 },
        "lightEndsBasis": "volume",
        "lightEndsInCurve": false
    }))
    .unwrap()
}

fn condensate(package: &str, groups: Option<usize>) -> CharacterizeFluidRequest {
    serde_json::from_value(json!({
        "propertyPackage": package,
        "groups": groups,
        "fluids": [{
            "name": "oil",
            "defined": [
                { "compound": "nitrogen", "amount": 0.5 }, { "compound": "carbon dioxide", "amount": 2.0 },
                { "compound": "methane", "amount": 60.0 }, { "compound": "ethane", "amount": 7.0 },
                { "compound": "propane", "amount": 5.0 }, { "compound": "n-butane", "amount": 3.5 },
                { "compound": "n-pentane", "amount": 2.5 }, { "compound": "n-hexane", "amount": 2.0 }
            ],
            "carbonNumbers": [
                { "carbonNumber": 7, "amount": 3.0, "molecularWeight": 96.0, "density15c": 738.0 },
                { "carbonNumber": 8, "amount": 3.2, "molecularWeight": 107.0, "density15c": 765.0 }
            ],
            "plus": { "carbonNumber": 9, "amount": 11.3, "molecularWeight": 220.0, "density15c": 845.0 }
        }]
    }))
    .unwrap()
}

fn hypothetical_count(fs: &Flowsheet) -> usize {
    fs.hypotheticals.len()
}

#[test]
fn assay_cuts_round_trip_bit_for_bit() {
    for critical in [None, Some("twu"), Some("riaziDaubert")] {
        let mut req = crude();
        if let Some(c) = critical {
            req.methods = Some(serde_json::from_value(json!({ "critical": c })).unwrap());
        }
        let (r, cuts) = assay::run_full(&req).unwrap();
        let fs = flowsheet("pr", &r, None);
        assert_eq!(hypothetical_count(&fs), cuts.len());
        let mut info = Vec::new();
        let m = build_model(&fs, &mut info).unwrap();
        for c in &cuts {
            let i = m.pkg.set.index_of(&c.name).unwrap();
            same_compound(m.pkg.set.get(i).unwrap(), c);
        }
        // The light ends are the database's own.
        assert!(m.pkg.set.index_of("propane").is_some());
    }
}

#[test]
fn characterised_fluid_round_trip_and_package() {
    for (package, family) in [
        ("srk", EosFamily::Srk),
        ("pr", EosFamily::PengRobinson),
        ("pr78", EosFamily::PengRobinson78),
    ] {
        for groups in [None, Some(3)] {
            let f = characterize::characterise(&condensate(package, groups)).unwrap();
            let r = characterize::result(&f);
            for shift in [None, Some("pedersen"), Some("pedersenT")] {
                // The flowsheet lists the compounds in the fluid's own order.
                let mut fs = flowsheet(package, &r, shift);
                fs.compounds = (0..f.set.len())
                    .map(|i| f.set.requested_name(i).unwrap().to_string())
                    .collect();
                let mut info = Vec::new();
                let m = build_model(&fs, &mut info).unwrap_or_else(|e| panic!("{package} {shift:?}: {e}"));
                for (a, b) in m.pkg.set.iter().zip(f.set.iter()) {
                    same_compound(a, b);
                }
                let c7 = match shift {
                    None => C7PlusShift::None,
                    Some("pedersen") => C7PlusShift::Constant,
                    _ => C7PlusShift::TemperatureDependent,
                };
                let rust = characterised_package(
                    &f,
                    family,
                    c7,
                    fs_thermo::HydrocarbonKij::Pedersen2024 { family },
                    Basis::default(),
                )
                .unwrap();
                assert_eq!(m.pkg.eos.config().kij, rust.eos.config().kij, "{package} k_ij");
                for t in [250.0, 320.0, 400.0] {
                    for (i, j) in [(0usize, 1usize), (2, f.set.len() - 1)] {
                        assert_eq!(
                            m.pkg.volume_shift.c_i(t, i).to_bits(),
                            rust.volume_shift.c_i(t, i).to_bits(),
                            "{package} {shift:?} c {i}"
                        );
                        assert_eq!(
                            m.pkg.volume_shift.c_i(t, j).to_bits(),
                            rust.volume_shift.c_i(t, j).to_bits(),
                            "{package} {shift:?} c {j}"
                        );
                    }
                }
                let o = FlashOptions::default();
                for (t, p) in [(280.0, 5.0e6), (330.0, 12.0e6), (380.0, 2.0e6)] {
                    let a = flash_pt(&m.pkg.eos, t, p, &f.z, &o).unwrap();
                    let b = flash_pt(&rust.eos, t, p, &f.z, &o).unwrap();
                    assert_eq!(a.beta.to_bits(), b.beta.to_bits(), "{package} {groups:?} {t} {p}");
                    assert_eq!(a.phases.len(), b.phases.len());
                    for (x, y) in a.phases.iter().zip(&b.phases) {
                        assert_eq!(x.x, y.x, "{package} {groups:?} {t} {p}");
                    }
                }
            }
        }
    }
}

/// D191 (O6 of D190): what an assay cut lacks is estimated and named, one property at a time or all but its boiling point; a given
/// value stays.
#[test]
fn a_missing_property_is_estimated_and_named() {
    let (r, _) = assay::run_full(&crude()).unwrap();
    let base = flowsheet("pr", &r, None);
    type Blank = (&'static str, fn(&mut Hypothetical));
    let blank: [Blank; 8] = [
        ("normal boiling point", |h| h.normal_boiling_point = None),
        ("molecular weight", |h| h.molecular_weight = None),
        ("specific gravity", |h| h.specific_gravity = None),
        ("critical temperature", |h| h.critical_temperature = None),
        ("critical pressure", |h| h.critical_pressure = None),
        ("acentric factor", |h| h.acentric_factor = None),
        ("critical volume", |h| h.critical_volume = None),
        ("carbon number", |h| h.carbon_number = None),
    ];
    for (what, f) in blank {
        let mut fs = base.clone();
        f(&mut fs.hypotheticals[2]);
        let mut info = Vec::new();
        let m = build_model(&fs, &mut info).unwrap();
        let said: Vec<&String> = info.iter().filter(|t| t.contains(": estimated ")).collect();
        assert_eq!(said.len(), 1, "{info:?}");
        assert!(said[0].starts_with(&fs.hypotheticals[2].name), "{}", said[0]);
        let list = said[0].split(". A value").next().unwrap();
        for (other, _) in blank {
            assert_eq!(list.contains(other), other == what, "{what}: {list}");
        }
        // The given ones are untouched.
        let c = m
            .pkg
            .set
            .get(m.pkg.set.index_of(&fs.hypotheticals[2].name).unwrap())
            .unwrap();
        if let Some(tc) = fs.hypotheticals[2].critical_temperature {
            assert_eq!(c.tc.value.to_bits(), tc.to_bits());
        }
        if let Some(w) = fs.hypotheticals[2].acentric_factor {
            assert_eq!(c.omega.value.to_bits(), w.to_bits());
        }
    }
    // Nothing missing: no message.
    let mut info = Vec::new();
    build_model(&base, &mut info).unwrap();
    assert!(!info.iter().any(|t| t.contains(": estimated ")));
}

#[test]
fn hypotheticals_that_cannot_be_completed() {
    let one = |f: &dyn Fn(&mut Hypothetical)| {
        let mut h = Hypothetical {
            name: "X".into(),
            normal_boiling_point: Some(400.0),
            ..Default::default()
        };
        f(&mut h);
        crate::hypothetical::complete(&h)
    };
    let refused = |f: &dyn Fn(&mut Hypothetical), what: &str| {
        let e = one(f).unwrap_err();
        assert!(e.contains(what) && e.contains("'X'"), "{e}");
    };
    refused(&|h| h.normal_boiling_point = None, "boiling point or the molar mass");
    refused(&|h| h.eos_set = Some("pr".into()), "characterizeFluid");
    refused(&|h| h.smiles = Some("CCO".into()), "not built");
    refused(&|h| h.joback_groups = Some(json!({"1": 2})), "not built");
    refused(&|h| h.critical_temperature = Some(390.0), "not above Tb");
    refused(&|h| h.critical_volume = Some(-1.0), "criticalVolume");
    refused(&|h| h.molecular_weight = Some(0.0), "molar mass");
    refused(&|h| h.normal_boiling_point = Some(110.0), "110");
    refused(
        &|h| {
            h.viscosity_correction = vec![crate::contract::ViscosityCorrectionPoint {
                temperature: 300.0,
                value: 0.1,
            }];
        },
        "viscosityCorrection",
    );
    // An empty structure is none, and a measured density goes before the Watson factor.
    let (h, text) = one(&|h| {
        h.smiles = Some(" ".into());
        h.density_15c = Some(810.0);
    })
    .unwrap();
    assert_eq!(h.specific_gravity, Some(0.81));
    assert!(text.unwrap().contains("specific gravity 0.81 (density15c / 1000)"));
    // From the molecular weight alone.
    let (h, text) = one(&|h| {
        h.normal_boiling_point = None;
        h.molecular_weight = Some(142.0);
    })
    .unwrap();
    assert!((430.0..460.0).contains(&h.normal_boiling_point.unwrap()), "{text:?}");
}

/// Names must fit the compounds.
#[test]
fn hypothetical_names_are_checked() {
    let (r, _) = assay::run_full(&crude()).unwrap();
    let base = flowsheet("pr", &r, None);
    // Not listed in compounds; listed twice; a database name.
    let mut fs = base.clone();
    fs.compounds.retain(|c| *c != fs.hypotheticals[0].name);
    assert!(
        build_model(&fs, &mut Vec::new())
            .err()
            .unwrap()
            .contains("not listed in compounds")
    );
    let mut fs = base.clone();
    fs.hypotheticals.push(fs.hypotheticals[0].clone());
    assert!(build_model(&fs, &mut Vec::new()).err().unwrap().contains("given twice"));
    let mut fs = base.clone();
    fs.hypotheticals[0].name = "propane".into();
    assert!(
        build_model(&fs, &mut Vec::new())
            .err()
            .unwrap()
            .contains("database compound")
    );
}

#[test]
fn eos_set_must_match_the_package() {
    let f = characterize::characterise(&condensate("srk", Some(3))).unwrap();
    let r = characterize::result(&f);
    assert!(r.hypotheticals.iter().all(|h| h.eos_set.as_deref() == Some("srk")));
    for package in ["pr", "pr78"] {
        let e = build_model(&flowsheet(package, &r, None), &mut Vec::new())
            .err()
            .unwrap();
        assert!(e.contains("srk set"), "{e}");
    }
    build_model(&flowsheet("srk", &r, None), &mut Vec::new()).unwrap();
    let mut fs = flowsheet("srk", &r, None);
    fs.hypotheticals[0].eos_set = Some("lk".into());
    assert!(build_model(&fs, &mut Vec::new()).err().unwrap().contains("eosSet"));
}

#[test]
fn unknown_volume_shift_lists_the_choices() {
    let (r, _) = assay::run_full(&crude()).unwrap();
    let e = build_model(&flowsheet("pr", &r, Some("peneloux")), &mut Vec::new())
        .err()
        .unwrap();
    assert!(e.contains("pedersen, pedersenT"), "{e}");
}

/// Through JSON text (`wire`): the same compounds within the parser's last-place error.
#[test]
fn json_round_trip_within_parser_rounding() {
    let close = |u: f64, v: f64, what: &str| assert!((u - v).abs() <= 1e-14 * v.abs(), "{what}: {u} {v}");
    let (r, cuts) = assay::run_full(&crude()).unwrap();
    let m = build_model(&flowsheet("pr", &wire(&r), None), &mut Vec::new()).unwrap();
    for c in &cuts {
        let a = m.pkg.set.get(m.pkg.set.index_of(&c.name).unwrap()).unwrap();
        close(a.tc.value, c.tc.value, "Tc");
        close(a.pc.value, c.pc.value, "Pc");
        close(a.omega.value, c.omega.value, "omega");
        close(a.molar_mass.value, c.molar_mass.value, "M");
        close(a.vc.unwrap().value, c.vc.unwrap().value, "Vc");
        close(a.tb.unwrap().value, c.tb.unwrap().value, "Tb");
        assert_eq!(a.carbon_number.unwrap().value, c.carbon_number.unwrap().value);
    }
}

/// The whole path through `handle`: an assay crude solved as a feed stream.
#[test]
fn assay_crude_solves_as_a_feed_stream() {
    let (r, _) = assay::run_full(&crude()).unwrap();
    let mut fs = serde_json::to_value(flowsheet("pr", &wire(&r), None)).unwrap();
    fs["objects"] = json!([{
        "id": "feed", "type": "material_stream",
        "specs": { "temperature": { "si": 450.0 }, "pressure": { "si": 2.0e5 }, "molarFlow": { "si": 1.0 } },
        "composition": r.composition
    }]);
    let out: serde_json::Value = serde_json::from_str(&crate::handle("solve", &fs.to_string())).unwrap();
    let feed = &out["result"]["objects"]["feed"];
    assert_eq!(feed["status"], "solved", "{out}");
    let vf = feed["properties"]["vapourFraction"].as_f64().unwrap();
    assert!(vf > 0.0 && vf < 1.0, "{vf}");
}
