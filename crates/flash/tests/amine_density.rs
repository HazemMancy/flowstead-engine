//! Compressed-liquid densities of monoethanolamine and diethanolamine: Scholz and Span, Int. J. Thermophys. 42 (2021)
//! 70, doi 10.1007/s10765-021-02808-x, Tables 5 and 6 (CC BY 4.0, licence class A; owner's transcription in
//! `validation/literature/amine-density/`). 293 to 423 K, 5 to 90 MPa, expanded uncertainty about 0.1 % (k = 2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Validation data for COSTALD with the Chueh-Prausnitz 1969 correction (D65, D70, D72). The paper gives no
//! critical constants, so MEA and DEA are still Q12 gaps and the density test waits (D76).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use fs_components::{ComponentSet, Database};
use fs_flash::{SaturationOptions, flash_t_vf};
use fs_thermo::density::liquid_volume_at;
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

/// The engine's default liquid density (COSTALD with the Chueh-Prausnitz 1969 correction from the liquid's own
/// bubble pressure, D72) against every point, by the path `stream_props` takes for a single-phase liquid (bubble
/// pressure by `flash_t_vf`, then `liquid_volume_at`). Called directly because MEA has no ideal-gas Cp yet, which
/// the full phase properties need and the density does not. Returns the worst and mean relative gaps and the notes.
fn worst_gap(name: &str, file: &str) -> (f64, f64, Vec<String>) {
    let set = ComponentSet::from_names(Database::builtin(), &[name]).expect("in the database (Q12)");
    let mw = set.get(0).unwrap().molar_mass.value;
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let pkg = CubicPackage::new(set, eos, Basis::default());
    let (mut worst, mut sum, mut notes) = (0.0_f64, 0.0, Vec::new());
    let rows = table(file);
    for [t, p, rho, ..] in &rows {
        let p = p * 1e6;
        let v_eos = pkg.eos.solve(*t, p, &[1.0], RootChoice::Liquid).unwrap().v;
        let pb = flash_t_vf(&pkg.eos, *t, 0.0, &[1.0], &SaturationOptions::default())
            .unwrap()
            .primary
            .p;
        let (v, n) = liquid_volume_at(&pkg.liquid_density, *t, p, &[1.0], v_eos, Some(pb)).unwrap();
        let d = mw / v / rho - 1.0;
        worst = if d.abs() > worst.abs() { d } else { worst };
        sum += d;
        for m in n {
            if !notes.contains(&m) {
                notes.push(m);
            }
        }
    }
    (worst, sum / rows.len() as f64, notes)
}

/// Monoethanolamine (Herrig 2018 constants, D77), 140 points: reported, not tuned. Hankinson and Thomson (1979)
/// Table 6 has no characteristic volume for MEA and their Eq. 26 does not cover amines, so the engine uses the
/// Peng-Robinson volume for this liquid, with its note: what is measured here is that volume. The test asserts the
/// note and that the gap stays what it is now (recorded in VALIDATION 8.13), so a change is noticed.
#[test]
fn monoethanolamine_against_scholz_span_2021() {
    let (worst, mean, notes) = worst_gap("Monoethanolamine", MEA);
    println!(
        "MEA, 140 points: mean {:+.2} %, worst {:+.2} %; notes {notes:?}",
        100.0 * mean,
        100.0 * worst
    );
    assert!(
        notes
            .iter()
            .any(|n| n.contains("no characteristic volume") || n.contains("from the EOS")),
        "{notes:?}"
    );
    // Measured 2026-11-15: mean +3.73 %, worst +5.35 % (the Peng-Robinson volume; no COSTALD constants).
    assert!(worst.abs() < 0.06 && mean > 0.03 && mean < 0.045, "{worst} {mean}");
}

/// Diethanolamine, 120 points: pending until it has critical constants (Q12, D76, D77).
#[test]
#[ignore = "diethanolamine has no critical constants yet (Q12; the only modern measurement, Nikitin et al. 2025, is not obtained)"]
fn diethanolamine_against_scholz_span_2021() {
    let (worst, mean, _) = worst_gap("Diethanolamine", DEA);
    println!(
        "DEA, 120 points: mean {:+.2} %, worst {:+.2} %",
        100.0 * mean,
        100.0 * worst
    );
    assert!(worst.abs() < 0.02, "{worst}");
}
