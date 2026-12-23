//! Liquids with components that the database has no COSTALD constants for (D169 part 2): a trace changes the density by a
//! trace, density falls with temperature and rises with pressure, no jump at Tr_m 0.95, one volume at a critical point.
//! At x = 0: `zero_amounts.rs`. Measured densities: validation case V075.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use fs_components::{ComponentSet, Database};
use fs_flash::stream::{StreamProps, stream_props_without_energy};
use fs_flash::{FlashOptions, critical_points, flash_pt};
use fs_thermo::density::{costald_constants, costald_mixture};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosFamily, PhaseLabel, RootChoice};

fn package(names: &[&str], family: EosFamily) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let eos = CubicEos::from_set(&set, family).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

/// Constants from Hankinson and Thomson's Table 6 (the first four) or from one measured density (the last four).
const EXTRA: [&str; 8] = [
    "Hydrogen",
    "Helium",
    "Methanol",
    "Ethanol",
    "Monoethanolamine",
    "Methyl diethanolamine",
    "Propylene glycol",
    "R134a",
];
const FEEDS: [(&[&str], &[f64]); 4] = [
    (&["N-pentane", "N-heptane", "N-octane"], &[0.3, 0.4, 0.3]),
    (&["Propane", "N-butane"], &[0.5, 0.5]),
    (&["Methane", "N-decane"], &[0.2, 0.8]),
    (&["N-decane", "N-hexadecane"], &[0.5, 0.5]),
];

fn stream(names: &[&str], z: &[f64], family: EosFamily, t: f64, p: f64) -> StreamProps {
    let pkg = package(names, family);
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    stream_props_without_energy(&pkg, &r).unwrap()
}

#[test]
fn a_trace_changes_the_density_by_a_trace() {
    for family in [EosFamily::PengRobinson, EosFamily::Srk] {
        for (names, z) in FEEDS {
            for (t, p) in [(300.0, 1e7), (300.0, 1e8), (450.0, 5e7), (600.0, 1e8)] {
                let base = stream(names, z, family, t, p);
                for e in EXTRA {
                    let mut n = names.to_vec();
                    n.push(e);
                    let mut x: Vec<f64> = z.iter().map(|v| v * (1.0 - 1e-6)).collect();
                    x.push(1e-6);
                    let s = stream(&n, &x, family, t, p);
                    let d = s.phases[0].props.density / base.phases[0].props.density - 1.0;
                    assert!(d.abs() < 1e-5, "{names:?} + 1e-6 {e} at {t} K, {p} Pa: {d:e}");
                }
            }
        }
    }
}

fn density(pkg: &CubicPackage, z: &[f64], t: f64, p: f64) -> Option<f64> {
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    let s = stream_props_without_energy(pkg, &r).unwrap();
    let [q] = s.phases.as_slice() else { return None };
    Some(q.props.density)
}

const MIXED: [(&[&str], &[f64]); 6] = [
    (&["N-decane", "Hydrogen"], &[0.85, 0.15]),
    (&["Methane", "Hydrogen"], &[0.8, 0.2]),
    (&["Nitrogen", "Helium"], &[0.9, 0.1]),
    (&["N-heptane", "Ethanol"], &[0.6, 0.4]),
    (&["Propane", "R134a"], &[0.6, 0.4]),
    (&["Water", "Monoethanolamine"], &[0.4, 0.6]),
];

#[test]
fn density_falls_with_temperature_and_rises_with_pressure() {
    for family in [EosFamily::PengRobinson, EosFamily::Srk] {
        for (names, z) in MIXED {
            let pkg = package(names, family);
            let k: Vec<_> = pkg.set.iter().map(costald_constants).collect();
            let (c, x): (Vec<_>, Vec<f64>) = k.iter().zip(z).filter_map(|(k, x)| k.map(|k| (k, *x))).unzip();
            let sum: f64 = x.iter().sum();
            let y: Vec<f64> = x.iter().map(|v| v / sum).collect();
            let tcm = costald_mixture(&c, &y).tcm;
            let mut last: Vec<Option<f64>> = Vec::new();
            for p in [5e6, 1e7, 2e7, 5e7, 1e8] {
                let at = |tr: f64| density(&pkg, z, tcm * tr, p);
                let row: Vec<Option<f64>> = (0..=160).map(|k| at(0.45 + 0.005 * f64::from(k))).collect();
                for (k, w) in row.windows(2).enumerate() {
                    if let [Some(a), Some(b)] = w {
                        assert!(b < a, "{names:?} {family:?} {p} Pa: {a} to {b} kg/m3 at step {k}");
                        // A jump would stand out from the slope.
                        assert!(
                            p < 5e7 || b / a > 0.97,
                            "{names:?} {family:?} {p} Pa: {a} to {b} kg/m3 at step {k}"
                        );
                    }
                }
                for (a, b) in last.iter().zip(&row) {
                    if let (Some(a), Some(b)) = (a, b) {
                        assert!(b > a, "{names:?} {family:?} up to {p} Pa: {a} to {b} kg/m3");
                    }
                }
                last = row;
            }
        }
    }
}

#[test]
fn liquid_and_vapour_meet_at_the_critical_point() {
    let mut n = 0;
    for (names, z) in MIXED {
        let pkg = package(names, EosFamily::PengRobinson);
        for c in critical_points(&pkg.eos, z).unwrap() {
            let of = |l| {
                pkg.phase_props_without_energy(c.t, c.p, z, RootChoice::Liquid, Some(l), None)
                    .unwrap()
                    .density
            };
            assert_eq!(
                of(PhaseLabel::Liquid).to_bits(),
                of(PhaseLabel::Vapour).to_bits(),
                "{names:?}"
            );
            n += 1;
        }
    }
    assert!(n >= 5, "{n}");
}
