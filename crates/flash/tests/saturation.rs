//! Flashes at a fixed vapour fraction (task M3-4, THERMO-DESIGN 8.4; VALIDATION V029).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_flash::{
    FlashError, FlashOptions, SatRoute, SaturationOptions, flash_p_vf, flash_pt, flash_t_vf, pure_saturation,
};
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily};

fn eos(c: &[(f64, f64, f64)]) -> CubicEos {
    let consts = c
        .iter()
        .map(|&(tc, pc, omega)| CubicConstants {
            tc,
            pc,
            omega,
            water: false,
        })
        .collect();
    CubicEos::new(consts, EosConfig::new(EosFamily::PengRobinson, c.len())).unwrap()
}

/// The lean gas of V018 (N2, CO2, C1, C2, C3; k_ij = 0) with n-decane appended.
const LEAN: [(f64, f64, f64); 6] = [
    (126.192, 3_395_800.0, 0.0372),
    (304.1282, 7_377_300.0, 0.22394),
    (190.564, 4_599_200.0, 0.01142),
    (305.322, 4_872_200.0, 0.0995),
    (369.89, 4_251_200.0, 0.1521),
    (617.7, 2_103_000.0, 0.4884),
];
const Z_LEAN: [f64; 5] = [0.01, 0.02, 0.88, 0.06, 0.03];

fn lean_with(decane: f64) -> Vec<f64> {
    let mut z: Vec<f64> = Z_LEAN.iter().map(|v| v * (1.0 - decane)).collect();
    z.push(decane);
    z
}

/// V029: dew temperatures at 2.0 MPa of the lean gas with traces of n-decane, against the reference script's
/// independent bisection (VALIDATION V029): 1e-4 K, the first drop's n-decane to 1e-6, and the liquid fraction 5 K
/// below the dew point to 1 %.
#[test]
fn v029_trace_heavy_end_dew_points() {
    let m = eos(&LEAN);
    let o = SaturationOptions::default();
    for (dec, t_ref, x10, liq5) in [
        (0.0, 219.984484, None, None),
        (1e-6, 236.025610, Some(0.38188688), Some(1.827e-6)),
        (1e-5, 256.965470, Some(0.62283977), Some(6.539e-6)),
        (1e-4, 286.102110, Some(0.77116497), Some(3.913e-5)),
    ] {
        let z = lean_with(dec);
        let r = flash_p_vf(&m, 2.0e6, 1.0, &z, &o).unwrap();
        let s = &r.primary;
        println!(
            "n-decane {dec:e}: dew {:.6} K ({:?}, {} others), first drop C10 {:.8}",
            s.t,
            s.route,
            r.others.len(),
            s.x[5]
        );
        assert!((s.t - t_ref).abs() < 1e-4, "{dec}: {} against {t_ref}", s.t);
        if let Some(x) = x10 {
            assert!((s.x[5] - x).abs() < 1e-6, "{dec}: x_C10 {} against {x}", s.x[5]);
        }
        if let Some(l) = liq5 {
            let f = flash_pt(&m, t_ref - 5.0, 2.0e6, &z, &FlashOptions::default()).unwrap();
            assert_eq!(f.phases.len(), 2, "{dec}: two phases 5 K below the dew point");
            let liq = f.phases[1].fraction;
            assert!((liq / l - 1.0).abs() < 0.01, "{dec}: liquid fraction {liq} against {l}");
        }
        // The bulk vapour at its dew point is stable or on the boundary.
        assert!(s.bulk_tm.is_some_and(|tm| tm > -1e-7), "{:?}", s.bulk_tm);
    }
}

/// A pure fluid: the bubble and the dew pressure at T are its saturation pressure, and the bubble and dew
/// temperatures at that pressure are T (propane and CO2 of V021, V022).
#[test]
fn pure_fluids_agree_with_pure_saturation() {
    for (c, t) in [
        ((369.89, 4_251_200.0, 0.1521), 300.0),
        ((304.1282, 7_377_300.0, 0.22394), 250.0),
    ] {
        let m = eos(&[c]);
        let ps = pure_saturation(&m, t, 0).unwrap().unwrap().p;
        let o = SaturationOptions::default();
        for vf in [0.0, 0.5, 1.0] {
            let r = flash_t_vf(&m, t, vf, &[1.0], &o).unwrap();
            assert!(
                (r.primary.p / ps - 1.0).abs() < 1e-7,
                "vf {vf}: {} against {ps}",
                r.primary.p
            );
            let r = flash_p_vf(&m, ps, vf, &[1.0], &o).unwrap();
            assert!((r.primary.t - t).abs() < 1e-5, "vf {vf}: {} against {t}", r.primary.t);
        }
    }
}

/// Inside the envelope: a PT flash at the found (T, P) gives the specified vapour fraction, and the two
/// specifications invert each other (V023 fluid: C1 / C2 / C3).
#[test]
fn round_trips_with_the_pt_flash() {
    let m = eos(&[
        (190.564, 4_599_200.0, 0.01142),
        (305.322, 4_872_200.0, 0.0995),
        (369.89, 4_251_200.0, 0.1521),
    ]);
    let z = [0.8, 0.15, 0.05];
    let o = SaturationOptions::default();
    for vf in [0.0, 0.1, 0.5, 0.9, 1.0] {
        let r = flash_p_vf(&m, 3.0e6, vf, &z, &o).unwrap();
        let s = &r.primary;
        if vf > 0.0 && vf < 1.0 {
            let f = flash_pt(&m, s.t, s.p, &z, &FlashOptions::default()).unwrap();
            assert!((f.beta - vf).abs() < 1e-8, "vf {vf}: PT flash beta {}", f.beta);
        }
        let back = flash_t_vf(&m, s.t, vf, &z, &o).unwrap();
        let all: Vec<f64> = std::iter::once(back.primary.p)
            .chain(back.others.iter().map(|x| x.p))
            .collect();
        assert!(all.iter().any(|p| (p / 3.0e6 - 1.0).abs() < 1e-7), "vf {vf}: {all:?}");
    }
}

/// Retrograde region: methane / n-butane 0.9 / 0.1 at 300 K, above the mixture's critical temperature (between 280
/// and 300 K) and below its cricondentherm, has two dew pressures (about 5.1 and 8.5 MPa); both are returned, the
/// lower is primary (D11).
#[test]
fn retrograde_two_dew_pressures() {
    let m = eos(&[(190.564, 4_599_200.0, 0.01142), (425.125, 3_796_000.0, 0.201)]);
    let z = [0.9, 0.1];
    let r = flash_t_vf(&m, 300.0, 1.0, &z, &SaturationOptions::default()).unwrap();
    println!(
        "primary {:.2} Pa, others {:?}",
        r.primary.p,
        r.others.iter().map(|s| s.p).collect::<Vec<_>>()
    );
    assert_eq!(r.others.len(), 1, "{:?}", r.notes);
    assert!(r.primary.p < r.others[0].p);
    assert!(!r.notes.is_empty());
    // Both are dew points: a PT flash just above the lower and just below the upper is two-phase.
    for p in [r.primary.p * 1.01, r.others[0].p * 0.99] {
        let f = flash_pt(&m, 300.0, p, &z, &FlashOptions::default()).unwrap();
        assert_eq!(f.phases.len(), 2, "at {p}");
    }
}

/// No solution: above the cricondenbar, a typed error with the reason; bad inputs refused.
#[test]
fn no_solution_and_bad_inputs() {
    let m = eos(&[
        (190.564, 4_599_200.0, 0.01142),
        (305.322, 4_872_200.0, 0.0995),
        (369.89, 4_251_200.0, 0.1521),
    ]);
    let z = [0.8, 0.15, 0.05];
    match flash_p_vf(&m, 20.0e6, 1.0, &z, &SaturationOptions::default()) {
        Err(FlashError::SpecNotReachable { reason, .. }) => assert!(reason.contains("cricondenbar"), "{reason}"),
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        flash_p_vf(&m, 2e6, 1.5, &z, &SaturationOptions::default()),
        Err(FlashError::InvalidInput { .. })
    ));
    assert!(matches!(
        flash_t_vf(&m, -1.0, 0.5, &z, &SaturationOptions::default()),
        Err(FlashError::InvalidInput { .. })
    ));
    assert!(matches!(
        flash_p_vf(&m, 2e6, 0.5, &[1.0, 0.0], &SaturationOptions::default()),
        Err(FlashError::InvalidInput { .. })
    ));
}

/// The Newton route alone converges from the Wilson estimate on an ordinary case, quadratically.
#[test]
fn newton_route_from_wilson() {
    let m = eos(&[
        (190.564, 4_599_200.0, 0.01142),
        (305.322, 4_872_200.0, 0.0995),
        (369.89, 4_251_200.0, 0.1521),
    ]);
    let r = flash_p_vf(&m, 3.0e6, 0.0, &[0.8, 0.15, 0.05], &SaturationOptions::default()).unwrap();
    assert_eq!(r.primary.route, SatRoute::Newton);
    assert!(r.primary.iterations <= 12, "{}", r.primary.iterations);
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64) / ((1_u64 << 53) as f64)
    }
}

/// Random database mixtures (2 to 5 of methane to n-decane, N2, CO2), PR, a pressure from 0.1 to 6 MPa, vapour
/// fraction 0, 0.3 or 1. Every solution: the temperature specification at its T gives back its P (one of the
/// solutions), a PT flash at an interior vapour fraction returns it, a saturation point has a stable bulk phase or
/// says so in a note. "No solution" must be the typed SpecNotReachable. Solutions below 0.3 times the heaviest
/// component's critical temperature are counted, not checked: far below its melting point the cubic EOS has no
/// physical meaning (a nitrogen / n-butane bubble point at 37 K). More cases:
/// `SEED=<u64> NCASES=<n> cargo test --release -p fs-flash --test saturation random_mixtures`.
#[test]
fn random_mixtures() {
    const POOL: &[&str] = &[
        "Methane",
        "Ethane",
        "Propane",
        "N-butane",
        "Isobutane",
        "N-pentane",
        "N-hexane",
        "N-heptane",
        "N-decane",
        "Nitrogen",
        "Carbon dioxide",
    ];
    let mut rng = Rng(std::env::var("SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(7));
    let n_cases: usize = std::env::var("NCASES").ok().and_then(|v| v.parse().ok()).unwrap_or(24);
    let (mut solved, mut unreachable, mut total, mut too_cold, mut close_pairs) = (0, 0, 0, 0, 0);
    for case in 0..n_cases {
        let nc = 2 + (rng.next() * 4.0) as usize;
        let mut names: Vec<&str> = Vec::new();
        while names.len() < nc {
            let n = POOL[((rng.next() * POOL.len() as f64) as usize).min(POOL.len() - 1)];
            if !names.contains(&n) {
                names.push(n);
            }
        }
        let raw: Vec<f64> = (0..nc).map(|_| 0.05 + rng.next()).collect();
        let s: f64 = raw.iter().sum();
        let z: Vec<f64> = raw.iter().map(|v| v / s).collect();
        let p = 1e5 * fs_numerics::math::pow(60.0, rng.next());
        let vf = [0.0, 0.3, 1.0][case % 3];
        let set = fs_components::ComponentSet::from_names(fs_components::Database::builtin(), &names).unwrap();
        let m = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
        let label = format!("case {case}: {names:?} z {z:?} P {p} vf {vf}");
        total += 1;
        match flash_p_vf(&m, p, vf, &z, &SaturationOptions::default()) {
            Ok(r) => {
                solved += 1;
                let tc_max = set.iter().map(|c| c.tc.value).fold(0.0, f64::max);
                for sp in std::iter::once(&r.primary).chain(&r.others) {
                    if sp.t < 0.3 * tc_max {
                        too_cold += 1;
                        continue;
                    }
                    let back = flash_t_vf(&m, sp.t, vf, &z, &SaturationOptions::default());
                    let found = |b: &Result<fs_flash::SaturationResult, FlashError>| {
                        b.as_ref().is_ok_and(|b| {
                            std::iter::once(&b.primary)
                                .chain(&b.others)
                                .any(|q| (q.p / p - 1.0).abs() < 1e-6)
                        })
                    };
                    if !found(&back) {
                        // A close pair at a cricondentherm (a near-double root at fixed T, D74): warm-started from
                        // this solution, the temperature specification must return it.
                        let ln_k =
                            sp.x.iter()
                                .zip(&sp.y)
                                .map(|(x, y)| {
                                    if *x > 0.0 && *y > 0.0 {
                                        fs_numerics::math::ln(y / x)
                                    } else {
                                        0.0
                                    }
                                })
                                .collect();
                        let o = SaturationOptions {
                            warm: Some((ln_k, sp.t, p)),
                            ..SaturationOptions::default()
                        };
                        let warm = flash_t_vf(&m, sp.t, vf, &z, &o);
                        assert!(found(&warm), "{label}: T {} cold {back:?} warm {warm:?}", sp.t);
                        close_pairs += 1;
                    }
                    if vf > 0.0 && vf < 1.0 {
                        let f = flash_pt(&m, sp.t, p, &z, &FlashOptions::default()).unwrap();
                        assert!((f.beta - vf).abs() < 1e-7, "{label}: PT beta {}", f.beta);
                    } else {
                        let ok = sp.bulk_tm.is_some_and(|tm| tm > -1e-7) || !r.notes.is_empty();
                        assert!(ok, "{label}: bulk tm {:?}", sp.bulk_tm);
                    }
                }
            }
            Err(FlashError::SpecNotReachable { .. }) => unreachable += 1,
            Err(e) => panic!("{label}: {e}"),
        }
    }
    println!(
        "{total} cases: {solved} solved, {unreachable} not reachable, {too_cold} solutions below 0.3 Tc,max, \
         {close_pairs} found back only warm-started (close pairs at a cricondentherm, D74)"
    );
    assert!(solved * 2 > total, "most random states have a solution");
}
