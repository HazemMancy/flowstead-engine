//! Chueh and Prausnitz (1969) liquid compressibility (D65): the owner's ruled tests where the data are in hand.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use fs_thermo::density::{CP69_TR_MAX, CP69_TR_MIN, cp69_beta_s, cp69_density, cp69_reduced_compressibility};

/// Test 1: Eq. 6 against the three points read from Fig. 1, within 2 % (log-scale figure).
#[test]
fn eq6_reproduces_figure_1() {
    for (w, tr, fig) in [(0.0, 0.4, 0.021), (0.349, 0.4, 0.010), (0.0, 0.7, 0.0706)] {
        let g = cp69_reduced_compressibility(tr, w).unwrap();
        assert!((g / fig - 1.0).abs() <= 0.02, "w {w}, Tr {tr}: {g} against {fig}");
    }
}

/// The stated range and a negative acentric factor give no value: nothing is extrapolated.
#[test]
fn outside_the_range_no_value() {
    assert!(cp69_reduced_compressibility(CP69_TR_MIN, 0.1).is_some());
    assert!(cp69_reduced_compressibility(CP69_TR_MAX, 0.1).is_some());
    assert!(cp69_reduced_compressibility(0.39, 0.1).is_none());
    assert!(cp69_reduced_compressibility(0.99, 0.1).is_none());
    assert!(cp69_reduced_compressibility(0.7, -0.02).is_none());
    assert!(cp69_beta_s(100.0, 190.0, 1e-4, f64::NAN).is_none());
}

/// Eq. 5 with n = 9: no correction at or below Ps; above it the density rises, by close to beta_s (P - Ps) when
/// that is small; units: beta_s from Eq. 6 is 1/Pa.
#[test]
fn eq5_form_and_units() {
    assert_eq!(cp69_density(500.0, 1e-9, 1e6, 1e6), 500.0);
    assert_eq!(cp69_density(500.0, 1e-9, 5e5, 1e6), 500.0);
    let rho = cp69_density(500.0, 1e-9, 2e6, 1e6);
    assert!((rho / 500.0 - 1.0 - 1e-3).abs() < 1e-5, "{rho}");
    // Propane-like liquid at Tr 0.7: beta_s of order 1e-9 1/Pa.
    let b = cp69_beta_s(0.7 * 369.89, 369.89, 2.0e-4, 0.1521).unwrap();
    assert!((1e-10..1e-8).contains(&b), "{b}");
}
