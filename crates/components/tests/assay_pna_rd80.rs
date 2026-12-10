//! D154 Q-E9 (coordinator's ruling (a)): PNA is reported only for M <= 200, by [R05] Eqs. 3.77-3.78 with I by Eq. 2.115
//! and M by Eq. 2.51 (the engine's route), and its accuracy is measured on independent data: Riazi and Daubert (1980)
//! Table II (p. 291, 42 light fractions with measured PNA) and Table III (p. 292, the 12 heavy fractions printed with a
//! Tb), transcribed in `validation/literature/riazi-daubert-1980/`. Measured PNA there are mole fractions; the
//! correlations give volume fractions (the difference is far below the errors pinned here).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
#![allow(
    clippy::approx_constant,
    reason = "a pinned max deviation, 0.4342, happens to be near log10(e)"
)]

use fs_components::assay::cut::{PNA_M_MAX, pna};
use fs_components::riazi_daubert_api_mw;

/// (table, Tb K, SG 60/60, xP, xN, xA).
fn rows() -> Vec<(String, f64, f64, [f64; 3])> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/literature/riazi-daubert-1980/riazi-daubert-1980-tables-ii-iii-pna.csv");
    let text = std::fs::read_to_string(&path).unwrap();
    text.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let v = |i: usize| f[i].parse::<f64>().unwrap();
            (f[0].to_owned(), (v(3) - 32.0) / 1.8 + 273.15, v(6), [v(7), v(8), v(9)])
        })
        .collect()
}

#[test]
fn pna_accuracy_on_riazi_daubert_1980() {
    let all = rows();
    assert_eq!(all.len(), 54);
    let mut dev = [Vec::new(), Vec::new(), Vec::new()];
    let mut outside = 0;
    for (table, tb, sg, x) in &all {
        let m = riazi_daubert_api_mw(*tb, *sg);
        let p = pna(*tb, *sg, m);
        if m > PNA_M_MAX {
            // Every Table III fraction (M by Eq. 2.51 223-515) and Table II nos. 7, 8 (222, 218): no PNA.
            assert!(p.is_none());
            outside += 1;
            continue;
        }
        assert_eq!(table, "II");
        let p = p.unwrap();
        for (k, v) in [p.paraffins, p.naphthenes, p.aromatics].into_iter().enumerate() {
            dev[k].push(v - x[k]);
        }
    }
    assert_eq!(outside, 14);
    // Pinned (AAD, max) on Table II's 40 fractions with M <= 200: xP, xN, xA.
    let pinned = [(0.0752, 0.2810), (0.1299, 0.4342), (0.0860, 0.2834)];
    for (d, (aad, max)) in dev.iter().zip(pinned) {
        let a = d.iter().map(|e| e.abs()).sum::<f64>() / d.len() as f64;
        let m = d.iter().fold(0.0_f64, |z, e| z.max(e.abs()));
        assert!(
            (a - aad).abs() < 5e-4 && (m - max).abs() < 5e-4,
            "AAD {a:.4} max {m:.4}"
        );
    }
}

/// No PNA above M 200, at the boundary and beyond.
#[test]
fn no_pna_above_m_200() {
    assert!(pna(450.0, 0.80, 200.0).is_some());
    assert!(pna(450.0, 0.80, 200.0 + 1e-9).is_none());
    assert!(pna(700.0, 0.90, 400.0).is_none());
}
