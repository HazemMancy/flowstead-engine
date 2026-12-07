//! Water with Peng-Robinson (task M4-0 step 1, D90): the water alpha's vapour pressure against IAPWS-IF97 Region 4,
//! the SW92 option's low-temperature warning, and the gas water content at V030's conditions.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::print_stdout)]

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, flash_pt, pure_saturation, stream_props};
use fs_thermo::ideal::Basis;
use fs_thermo::{
    CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, WaterAlpha, WaterKij, database_kij_with,
};

/// PR for the named compounds with the given water alpha and water-pair k_ij set, the database constants.
fn package(names: &[&str], alpha: WaterAlpha, water: WaterKij) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let base = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let table = database_kij_with(&set, HydrocarbonKij::default(), water).unwrap();
    let config = EosConfig {
        water_alpha: alpha,
        kij: table.matrix,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

/// Water's PR vapour pressure (database constants) with the default PR1980 alpha and with SW92 Eq. 9, against
/// IAPWS-IF97 Region 4, 0 to 325 C. The default stays within 4 % (the owner's session: -3.3 % at 0 C); SW92 is
/// low below 75 C (owner's session with SW92's own constants: -7.5 % at 25 C).
#[test]
fn water_vapour_pressure_by_alpha() {
    let db = Database::builtin();
    let if97 = db.find("Water").unwrap().vapour_pressure.unwrap().value;
    let mut rows = Vec::new();
    for tc in [0.01, 15.0, 25.0, 50.0, 75.0, 100.0, 150.0, 200.0, 250.0, 300.0, 325.0] {
        let t = tc + 273.15;
        let reference = if97.psat(t);
        let dev = |alpha| {
            let pkg = package(&["Water"], alpha, WaterKij::Engine);
            let s = pure_saturation(&pkg.eos, t, 0).unwrap().unwrap();
            100.0 * (s.p / reference - 1.0)
        };
        let (pr80, sw92) = (dev(WaterAlpha::PR1980), dev(WaterAlpha::SW92));
        println!("{tc:>6.2} C: IF97 {reference:.2} Pa; PR1980 {pr80:+.2} %; SW92 Eq. 9 {sw92:+.2} %");
        rows.push((tc, pr80, sw92));
        assert!(pr80.abs() < 4.0, "{tc} C: PR1980 {pr80}");
    }
    let at = |c: f64| rows.iter().find(|r| (r.0 - c).abs() < 1e-9).unwrap();
    assert!(at(25.0).2 < -5.0, "SW92 at 25 C: {}", at(25.0).2);
    assert!(at(25.0).2 < at(25.0).1, "SW92 below PR1980 at 25 C");
}

/// The SW92 option warns below 75 C and not above; the default does not warn.
#[test]
fn sw92_option_warns_below_75_c() {
    let note = "SW92 water alpha underpredicts water vapour pressure below 75 C";
    let z = [0.5, 0.5];
    for (alpha, water, t, warned) in [
        (WaterAlpha::SW92, WaterKij::SoreideWhitson1992, 298.15, true),
        (WaterAlpha::SW92, WaterKij::SoreideWhitson1992, 373.15, false),
        (WaterAlpha::PR1980, WaterKij::Engine, 298.15, false),
    ] {
        let pkg = package(&["Water", "Methane"], alpha, water);
        let r = flash_pt(&pkg.eos, t, 2e6, &z, &FlashOptions::default()).unwrap();
        let sp = stream_props(&pkg, &r).unwrap();
        assert_eq!(sp.notes.iter().any(|n| n.contains(note)), warned, "{alpha:?} {t} K");
    }
}

/// V030's conditions (313.15 K, 2.0 MPa) for the water-methane binary, the main gas of V030's feed: the gas water
/// content against V030's Raoult estimate 0.00369 (VALIDATION V030, 10 %). A proxy until the three-phase flash
/// (M4-1): V030 itself has a hydrocarbon liquid as well.
#[test]
fn v030_conditions_methane_binary() {
    for (name, alpha, water) in [
        ("default", WaterAlpha::PR1980, WaterKij::Engine),
        ("SW92 option", WaterAlpha::SW92, WaterKij::SoreideWhitson1992),
    ] {
        let pkg = package(&["Water", "Methane"], alpha, water);
        let r = flash_pt(&pkg.eos, 313.15, 2.0e6, &[0.2, 0.8], &FlashOptions::default()).unwrap();
        assert_eq!(r.phases.len(), 2);
        let y = r.phases.iter().map(|ph| ph.x[0]).fold(f64::INFINITY, f64::min);
        println!(
            "{name}: y_water {y:.6} ({:+.2} % against the Raoult estimate 0.00369)",
            100.0 * (y / 0.00369 - 1.0)
        );
        assert!((y / 0.00369 - 1.0).abs() < 0.10, "{name}: {y}");
    }
}
