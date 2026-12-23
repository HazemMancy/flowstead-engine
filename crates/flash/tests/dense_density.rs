//! The density of dense phases (D167): no rise with temperature, no fall with pressure, no jump, one volume for a liquid and
//! a vapour that become equal at a critical point, and the warning of the composition where it is known to be off.
//! Measured densities: validation case V075.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, critical_points, flash_pt};
use fs_thermo::density::{NOTE_DENSE_CO2, costald_constants, costald_mixture};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosFamily, PhaseLabel, RootChoice};

fn package(names: &[&str], family: EosFamily) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let eos = CubicEos::from_set(&set, family).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

type Fluid = (&'static [&'static str], &'static [f64]);
/// Fluids on which the method before D167 failed one of these tests, and some on which it did not.
const FLUIDS: [Fluid; 10] = [
    (&["Methane"], &[1.0]),
    (&["Nitrogen"], &[1.0]),
    (&["Hydrogen sulfide"], &[1.0]),
    (&["N-dodecane"], &[1.0]),
    (
        &["Methane", "Ethane", "Propane", "Nitrogen"],
        &[0.9, 0.06, 0.025, 0.015],
    ),
    (&["Methane", "N-butane"], &[0.8, 0.2]),
    (&["Methane", "N-decane"], &[0.6, 0.4]),
    (&["Methane", "N-decane"], &[0.9, 0.1]),
    (&["Carbon dioxide", "Methane"], &[0.7, 0.3]),
    (&["Propane", "N-pentane"], &[0.5, 0.5]),
];
const FAMILIES: [EosFamily; 2] = [EosFamily::PengRobinson, EosFamily::Srk];

/// Density of a single-phase state, `None` when the flash finds more phases.
fn density(pkg: &CubicPackage, z: &[f64], t: f64, p: f64) -> Option<f64> {
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    let [ph] = r.phases.as_slice() else { return None };
    let q = pkg
        .phase_props_without_energy(t, p, z, ph.eval.root, None, None)
        .unwrap();
    Some(q.density)
}

fn tcm(pkg: &CubicPackage, z: &[f64]) -> f64 {
    let c: Vec<_> = pkg.set.iter().map(|c| costald_constants(c).unwrap()).collect();
    costald_mixture(&c, z).tcm
}

#[test]
fn density_falls_with_temperature_and_rises_with_pressure() {
    for family in FAMILIES {
        for (names, z) in FLUIDS {
            let pkg = package(names, family);
            let tcm = tcm(&pkg, z);
            let mut last: Vec<Option<f64>> = Vec::new();
            for p in [2e6, 5e6, 1e7, 2e7, 5e7, 1e8] {
                let row: Vec<Option<f64>> = (0..=90)
                    .map(|k| density(&pkg, z, tcm * (0.36 + 0.01 * f64::from(k)), p))
                    .collect();
                for (k, w) in row.windows(2).enumerate() {
                    if let [Some(a), Some(b)] = w {
                        assert!(b < a, "{names:?} {family:?} {p} Pa: {a} to {b} kg/m3 at step {k}");
                    }
                }
                for (k, (a, b)) in last.iter().zip(&row).enumerate() {
                    if let (Some(a), Some(b)) = (a, b) {
                        assert!(b > a, "{names:?} {family:?} up to {p} Pa: {a} to {b} kg/m3 at {k}");
                    }
                }
                last = row;
            }
        }
    }
}

/// The two temperatures where the method changes: Tr_m 0.34 (below it Chueh and Prausnitz's Eq. 6 is held) and 0.95.
#[test]
fn no_jump_where_the_method_changes() {
    for family in FAMILIES {
        for (names, z) in FLUIDS {
            let pkg = package(names, family);
            let tcm = tcm(&pkg, z);
            for tr in [0.34, 0.95] {
                for p in [2e7, 1e8] {
                    let (a, b) = (
                        density(&pkg, z, tcm * (tr - 1e-9), p),
                        density(&pkg, z, tcm * (tr + 1e-9), p),
                    );
                    if let (Some(a), Some(b)) = (a, b) {
                        assert!(
                            (b / a - 1.0).abs() < 1e-7,
                            "{names:?} {family:?} Tr {tr}, {p} Pa: {a} {b}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn liquid_and_vapour_meet_at_the_critical_point() {
    let mut n = 0;
    for family in FAMILIES {
        for names in [
            ["Carbon dioxide", "Methane"],
            ["Carbon dioxide", "N-decane"],
            ["Methane", "N-hexane"],
        ] {
            let pkg = package(&names, family);
            for x in [0.3, 0.5, 0.9] {
                let z = [x, 1.0 - x];
                for c in critical_points(&pkg.eos, &z).unwrap() {
                    let of = |l| {
                        pkg.phase_props_without_energy(c.t, c.p, &z, RootChoice::Liquid, Some(l), None)
                            .unwrap()
                            .density
                    };
                    let (l, v) = (of(PhaseLabel::Liquid), of(PhaseLabel::Vapour));
                    assert_eq!(l.to_bits(), v.to_bits(), "{names:?} {x} {family:?}: {l} against {v}");
                    n += 1;
                }
            }
        }
    }
    assert!(n >= 12, "{n} critical points");
}

/// `costaldHysys` is the default up to Tr_m 0.95, meets it there and the EOS volume at 1.0; between them its density
/// rises with T, which is why it is not the default (D167).
#[test]
fn hysys_rule_differs_above_0_95_only() {
    let pkg = package(&["Methane"], EosFamily::PengRobinson);
    let mut hysys = pkg.clone();
    let fs_thermo::LiquidDensityMethod::Costald(c) = pkg.liquid_density.clone() else {
        panic!("default")
    };
    hysys.liquid_density = fs_thermo::LiquidDensityMethod::CostaldHysys(c);
    let (tcm, p) = (tcm(&pkg, &[1.0]), 3e7);
    let rho = |k: &CubicPackage, tr: f64| density(k, &[1.0], tcm * tr, p).unwrap();
    for tr in [0.36, 0.5, 0.8, 0.95 - 1e-9] {
        assert_eq!(rho(&pkg, tr).to_bits(), rho(&hysys, tr).to_bits(), "{tr}");
    }
    assert!((rho(&hysys, 0.95 + 1e-9) / rho(&pkg, 0.95) - 1.0).abs() < 1e-7);
    let mut eos = pkg.clone();
    eos.liquid_density = fs_thermo::LiquidDensityMethod::Eos;
    for tr in [1.0, 1.05] {
        assert!((rho(&hysys, tr) / rho(&eos, tr) - 1.0).abs() < 1e-12, "{tr}");
    }
    assert!(rho(&hysys, 1.0) > 1.04 * rho(&hysys, 0.95) && rho(&pkg, 1.0) < rho(&pkg, 0.95));
}

#[test]
fn a_warning_names_the_composition_that_is_off() {
    let has = |names: &[&str], z: &[f64], note: &str| {
        let pkg = package(names, EosFamily::PengRobinson);
        let q = pkg
            .phase_props_without_energy(300.0, 4e7, z, RootChoice::Liquid, None, None)
            .unwrap();
        q.notes.iter().any(|n| n == note)
    };
    let co2 = ["Carbon dioxide", "N-decane"];
    assert!(has(&co2, &[0.4, 0.6], NOTE_DENSE_CO2) && !has(&co2, &[0.2, 0.8], NOTE_DENSE_CO2));
    assert!(!has(&["Carbon dioxide"], &[1.0], NOTE_DENSE_CO2));
}
