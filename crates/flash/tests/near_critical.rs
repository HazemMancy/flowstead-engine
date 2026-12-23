//! Beside a critical point a solution counts only if its two phases can be told apart (D168).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use fs_flash::{
    EnvelopeOptions, FlashError, SaturationOptions, SaturationPoint, flash_p_vf, flash_pt, flash_t_vf, phase_envelope,
    pure_saturation,
};
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily};

fn eos(family: EosFamily, c: &[(f64, f64, f64)]) -> CubicEos {
    let constants = c
        .iter()
        .map(|&(tc, pc, omega)| CubicConstants {
            tc,
            pc,
            omega,
            water: false,
        })
        .collect();
    CubicEos::new(constants, EosConfig::new(family, c.len())).unwrap()
}

/// Nitrogen with 10 % of a heavy component, critical at 881.7295 K and 29.65249 MPa. Going up in temperature at a
/// pressure above that, the vapour fraction falls: the line there is a bubble line, and there is no dew point.
fn heavy() -> CubicEos {
    eos(EosFamily::Srk, &[(126.192, 3_395_800.0, 0.0372), (900.0, 7.0e5, 1.2)])
}

/// Methane, ethane, propane, critical at 234.3971 K and 7.421804 MPa, on the bubble side below it.
fn light() -> CubicEos {
    eos(
        EosFamily::PengRobinson,
        &[
            (190.564, 4_599_200.0, 0.01142),
            (305.322, 4_872_200.0, 0.0995),
            (369.89, 4_251_200.0, 0.1521),
        ],
    )
}

const LIGHT: [f64; 3] = [0.8, 0.15, 0.05];

fn critical(m: &CubicEos, z: &[f64]) -> (f64, f64) {
    let c = phase_envelope(m, z, 1.0, &EnvelopeOptions::default()).unwrap().critical[0];
    (c.t, c.p)
}

/// Every state found within 2 % of the critical temperature.
fn beside(m: &CubicEos, z: &[f64], tc: f64, p: f64, vf: f64) -> Vec<SaturationPoint> {
    match flash_p_vf(m, p, vf, z, &SaturationOptions::default()) {
        Ok(r) => std::iter::once(r.primary)
            .chain(r.others)
            .filter(|s| (s.t / tc - 1.0).abs() < 0.02)
            .collect(),
        Err(FlashError::SpecNotReachable { .. } | FlashError::NearCritical { .. }) => Vec::new(),
        Err(e) => panic!("{e}"),
    }
}

fn largest_ln_k(s: &SaturationPoint) -> f64 {
    s.x.iter()
        .zip(&s.y)
        .map(|(x, y)| fs_numerics::math::ln(y / x).abs())
        .fold(0.0, f64::max)
}

/// The case that found the fault: a "dew point" at 881.494 K whose two phases were one (0.89999 and 0.90000), accepted or
/// not by the last bit of the feed.
#[test]
fn a_collapsed_dew_point_is_not_a_solution() {
    let m = heavy();
    for z in [[0.9, 0.1], [0.9, 1.0 - 0.9]] {
        assert!(beside(&m, &z, 881.73, 3.0e7, 1.0).is_empty());
        // The bubble point that ends the isobar: beside this critical point the liquid has the larger Z (D163).
        let bubble = beside(&m, &z, 881.73, 3.0e7, 0.0);
        assert_eq!(bubble.len(), 1);
        assert!((bubble[0].t - 881.502_06).abs() < 1e-4, "{}", bubble[0].t);
    }
}

/// The bubble line ends at the critical pressure from below, the dew line from above: each is found on its side only, and
/// |ln K| grows with the distance.
#[test]
fn only_the_line_that_is_there() {
    let m = light();
    let (tc, pc) = critical(&m, &LIGHT);
    for (side, real) in [(-1.0, 0.0), (1.0, 1.0)] {
        let sizes: Vec<f64> = [3e-4, 3e-3]
            .iter()
            .map(|d| {
                let p = pc * (1.0 + side * d);
                assert!(beside(&m, &LIGHT, tc, p, 1.0 - real).is_empty(), "{side} {d}");
                let s = beside(&m, &LIGHT, tc, p, real);
                assert_eq!(s.len(), 1, "{side} {d}");
                largest_ln_k(&s[0])
            })
            .collect();
        assert!((sizes[1] / sizes[0] / 10.0 - 1.0).abs() < 0.1, "{sizes:?}");
    }
}

/// At the critical pressure itself nothing can be resolved: the refusal says so, with the critical point, and does not
/// say that there is no such state. Well away from it a state that is not there is refused as before.
#[test]
fn the_refusal_names_the_critical_point() {
    let (m, z) = (heavy(), [0.9, 0.1]);
    let (tc, pc) = critical(&m, &z);
    let ask = |d: f64| flash_p_vf(&m, pc * (1.0 + d), 1.0, &z, &SaturationOptions::default()).unwrap_err();
    for d in [-1e-4, -1e-6, 0.0, 1e-6, 1e-4] {
        assert!(
            matches!(ask(d), FlashError::NearCritical { t, p, .. } if t == tc && p == pc),
            "{d}: {}",
            ask(d)
        );
    }
    let e = ask(1e-6);
    let text = e.to_string();
    assert!(
        text.contains("too close to the critical point") && text.contains("881.7295 K"),
        "{text}"
    );
    assert!(
        text.contains("whether the state exists is not known") && !text.contains("no state"),
        "{text}"
    );
    let e = flash_p_vf(&m, 3.0e7, 1.0, &z, &SaturationOptions::default()).unwrap_err();
    assert!(matches!(e, FlashError::SpecNotReachable { .. }), "{e}");
    // With another state to return, the note says that one beside the critical point may be missing.
    let (m, z) = (light(), LIGHT);
    let (tc, pc) = critical(&m, &z);
    let r = flash_p_vf(&m, pc, 1.0, &z, &SaturationOptions::default()).unwrap();
    assert!(
        r.primary.t > tc + 5.0 && r.notes.iter().any(|n| n.contains("D168")),
        "{:?}",
        r.notes
    );
    let e = flash_t_vf(&m, tc, 0.0, &z, &SaturationOptions::default()).unwrap_err();
    assert!(
        matches!(
            e,
            FlashError::NearCritical {
                spec: "temperature",
                ..
            }
        ),
        "{e}"
    );
}

/// An interior vapour fraction beside the critical point is what the PT flash gives there.
#[test]
fn an_interior_vapour_fraction_beside_the_critical_point() {
    let m = light();
    let (tc, pc) = critical(&m, &LIGHT);
    for d in [-1e-2, -1e-3, -3e-4] {
        let s = beside(&m, &LIGHT, tc, pc * (1.0 + d), 0.5);
        assert_eq!(s.len(), 1, "{d}");
        assert!(largest_ln_k(&s[0]) > 1e-3);
        let f = flash_pt(&m, s[0].t, s[0].p, &LIGHT, &SaturationOptions::default().flash).unwrap();
        assert!((f.beta - 0.5).abs() < 1e-6, "{d}: {}", f.beta);
    }
}

/// A pure compound has its own route and is found up to its critical pressure.
#[test]
fn a_pure_compound_near_its_critical_pressure() {
    let m = eos(EosFamily::PengRobinson, &[(369.89, 4_251_200.0, 0.1521)]);
    for f in [0.999, 0.9999] {
        for vf in [0.0, 0.5, 1.0] {
            let r = flash_p_vf(&m, f * 4_251_200.0, vf, &[1.0], &SaturationOptions::default()).unwrap();
            let back = pure_saturation(&m, r.primary.t, 0).unwrap().unwrap().p;
            assert!((back / (f * 4_251_200.0) - 1.0).abs() < 1e-8, "{f}: {back}");
        }
    }
}

/// D165: far below Tc a heavy cut's saturation pressure is lost in rounding. That must not hide the states above:
/// the boiling point at 1 atm is found for every omega, and the saturation pressure there is 1 atm.
#[test]
fn a_heavy_cut_boils_whatever_is_lost_far_below_tc() {
    for family in [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk] {
        for k in 0..400 {
            let omega = 2.0 + 0.0025 * f64::from(k);
            let e = eos(family, &[(1305.4, 1.792e5, omega)]);
            let s = flash_p_vf(&e, 101_325.0, 0.0, &[1.0], &SaturationOptions::default())
                .unwrap_or_else(|x| panic!("{family:?} omega {omega}: {x:?}"));
            let p = pure_saturation(&e, s.primary.t, 0).unwrap().unwrap().p;
            assert!((p / 101_325.0 - 1.0).abs() < 1e-9, "{family:?} omega {omega}: {p}");
        }
    }
}
