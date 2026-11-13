//! V007 (docs/VALIDATION.md): water's vapour-pressure equation, IAPWS-IF97 Region 4, against the release's
//! computer-program verification values (IAPWS R7-97(2012), Tables 35 and 36). Tolerance 1e-8 relative.
#![allow(clippy::unwrap_used, reason = "test file")]

use fs_components::{Database, VapourPressure};

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

fn water() -> VapourPressure {
    Database::builtin()
        .find("Water")
        .unwrap()
        .vapour_pressure
        .unwrap()
        .value
}

#[test]
fn v007_saturation_pressure_table_35() {
    let vp = water();
    for (t, p_mpa) in [
        (300.0, 0.353_658_941e-2),
        (500.0, 0.263_889_776e1),
        (600.0, 0.123_443_146e2),
    ] {
        let p = vp.psat(t);
        assert!(
            rel(p, p_mpa * 1e6) < 1e-8,
            "T = {t} K: {p} Pa against {} Pa",
            p_mpa * 1e6
        );
    }
}

#[test]
fn v007_saturation_temperature_table_36() {
    let vp = water();
    for (p_mpa, t_ref) in [(0.1, 0.372_755_919e3), (1.0, 0.453_035_632e3), (10.0, 0.584_149_488e3)] {
        let t = vp.tsat(p_mpa * 1e6);
        assert!(rel(t, t_ref) < 1e-8, "p = {p_mpa} MPa: {t} K against {t_ref} K");
    }
}

/// Equations 30 and 31 are exact inverses of equation 29, so the round trip holds to rounding over the range.
#[test]
fn psat_and_tsat_are_inverse_over_the_range() {
    let vp = water();
    let (t0, t1) = vp.t_range();
    let mut worst: f64 = 0.0;
    for k in 0..=1000 {
        let t = t0 + (t1 - t0) * f64::from(k) / 1000.0;
        worst = worst.max(rel(vp.tsat(vp.psat(t)), t));
    }
    assert!(worst < 1e-12, "worst round-trip error {worst}");
}

#[test]
fn range_ends_match_the_release() {
    let vp = water();
    let (p0, p1) = vp.p_range();
    assert!(rel(vp.psat(273.15), p0) < 1e-6, "{}", vp.psat(273.15));
    assert!(rel(vp.psat(647.096), p1) < 1e-6, "{}", vp.psat(647.096));
    // The water entry names its source, and the source is registered.
    let w = Database::builtin().find("Water").unwrap();
    let src = w.vapour_pressure.unwrap().source;
    assert!(Database::builtin().source(src).is_some(), "{src}");
    // No other compound has a vapour-pressure equation yet (none is defaulted).
    assert_eq!(
        Database::builtin()
            .compounds()
            .iter()
            .filter(|c| c.vapour_pressure.is_some())
            .count(),
        1
    );
}
