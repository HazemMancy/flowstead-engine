//! Compressed-liquid densities of monoethanolamine and diethanolamine: Scholz and Span, Int. J. Thermophys. 42 (2021)
//! 70, doi 10.1007/s10765-021-02808-x, Tables 5 and 6 (CC BY 4.0, licence class A; owner's transcription in
//! `validation/literature/amine-density/`). 293 to 423 K, 5 to 90 MPa, expanded uncertainty about 0.1 % (k = 2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Validation data for the default density method (D167, D169). DEA has no critical constants, so its test waits (D76).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use fs_components::{ComponentSet, Database};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosFamily, RootChoice};

/// Half a unit of the last printed digit of columns 3, 4 and 5 (rho_exp, rho_EOS, deviation), per row.
fn rounding(file: &str) -> Vec<[f64; 3]> {
    let path = format!(
        "{}/../../validation/literature/amine-density/{file}",
        env!("CARGO_MANIFEST_DIR")
    );
    let half = |d: &str| {
        let decimals = d.split('.').nth(1).map_or(0, str::len) as i32;
        0.5 * fs_numerics::math::pow(10.0, -f64::from(decimals))
    };
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            [half(f[3]), half(f[4]), half(f[5])]
        })
        .collect()
}

/// (T K, p MPa, rho_exp kg/m3, rho_EOS kg/m3, deviation %, U %) per row.
fn table(file: &str) -> Vec<[f64; 6]> {
    let path = format!(
        "{}/../../validation/literature/amine-density/{file}",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<f64> = l.split(',').map(|v| v.parse().unwrap()).collect();
            [f[0], f[1], f[3], f[4], f[5], f[6]]
        })
        .collect()
}

const MEA: &str = "scholz2021-table5-MEA.csv";
const DEA: &str = "scholz2021-table6-DEA.csv";

/// The transcription: 140 MEA and 120 DEA rows in the paper's ranges; every printed deviation equals
/// (rho_exp / rho_EOS - 1) x 100 within the rounding of the three printed values; every uncertainty about 0.1 %.
#[test]
fn transcription_is_consistent() {
    for (file, n) in [(MEA, 140), (DEA, 120)] {
        let rows = table(file);
        assert_eq!(rows.len(), n, "{file}");
        for (r, [hr, he, hd]) in rows.iter().zip(rounding(file)) {
            let [t, p, rho, eos, dev, u] = *r;
            assert!(
                (293.0..=424.0).contains(&t) && (4.0..=91.0).contains(&p),
                "{file}: {r:?}"
            );
            // The printed deviation is computed from unrounded densities: its rounding plus that of both densities.
            let tol = hd + 100.0 * (hr / rho + he / eos) + 1e-9;
            assert!((100.0 * (rho / eos - 1.0) - dev).abs() <= tol, "{file}: {r:?}");
            assert!(u > 0.09 && u < 0.2, "{file}: {r:?}");
        }
    }
}

/// The engine's default liquid density against every point. Returns the worst and mean relative gaps.
fn worst_gap(name: &str, file: &str) -> (f64, f64) {
    let set = ComponentSet::from_names(Database::builtin(), &[name]).expect("in the database (Q12)");
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let pkg = CubicPackage::new(set, eos, Basis::default());
    let (mut worst, mut sum) = (0.0_f64, 0.0);
    let rows = table(file);
    for [t, p, rho, ..] in &rows {
        let q = pkg
            .phase_props_without_energy(*t, p * 1e6, &[1.0], RootChoice::Liquid, None, None)
            .unwrap();
        let d = q.density / rho - 1.0;
        worst = if d.abs() > worst.abs() { d } else { worst };
        sum += d;
    }
    (worst, sum / rows.len() as f64)
}

/// Monoethanolamine (Herrig 2018 constants, D77), 140 points, none of which set anything: V* comes from one density of
/// another paper at 298 K and 1 atm (D169). The gap is pinned at what was measured, so a change is noticed; no accuracy
/// is claimed. The Peng-Robinson volume, used before, was 3.73 % too dense on average, 5.35 % at worst.
#[test]
fn monoethanolamine_against_scholz_span_2021() {
    let (worst, mean) = worst_gap("Monoethanolamine", MEA);
    println!(
        "MEA, 140 points: mean {:+.2} %, worst {:+.2} %",
        100.0 * mean,
        100.0 * worst
    );
    assert!(worst.abs() < 0.04 && mean.abs() < 0.02, "{worst} {mean}");
}

/// Diethanolamine, 120 points: pending until it has critical constants (Q12, D76, D77).
#[test]
#[ignore = "diethanolamine has no critical constants yet (Q12; the only modern measurement, Nikitin et al. 2025, is not obtained)"]
fn diethanolamine_against_scholz_span_2021() {
    let (worst, mean) = worst_gap("Diethanolamine", DEA);
    println!(
        "DEA, 120 points: mean {:+.2} %, worst {:+.2} %",
        100.0 * mean,
        100.0 * worst
    );
    assert!(worst.abs() < 0.02, "{worst}");
}
