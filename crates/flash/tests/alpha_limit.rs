//! Solutions past the alpha function's zero are not saturation states (D160).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use fs_flash::{EnvelopeOptions, FlashError, SaturationOptions, alpha_limit, flash_p_vf, flash_t_vf, phase_envelope};
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, ThermoModel, WaterAlpha, quantum_gas};

const N2: (f64, f64, f64) = (126.192, 3_395_800.0, 0.0372);
const C1: (f64, f64, f64) = (190.564, 4_599_200.0, 0.01142);
const C2: (f64, f64, f64) = (305.322, 4_872_200.0, 0.0995);
const C3: (f64, f64, f64) = (369.89, 4_251_200.0, 0.1521);
const C10: (f64, f64, f64) = (617.7, 2_103_000.0, 0.4884);
const WATER: (f64, f64, f64) = (647.096, 22_064_000.0, 0.3443);
const HELIUM: (f64, f64, f64) = (5.1953, 227_610.0, -0.3836);

fn constants(c: &[(f64, f64, f64)]) -> Vec<CubicConstants> {
    c.iter()
        .map(|&(tc, pc, omega)| CubicConstants {
            tc,
            pc,
            omega,
            water: tc == WATER.0,
        })
        .collect()
}

fn eos(family: EosFamily, c: &[(f64, f64, f64)]) -> CubicEos {
    CubicEos::new(constants(c), EosConfig::new(family, c.len())).unwrap()
}

const FAMILIES: [EosFamily; 3] = [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk];

/// The zero is where a(T) stops falling and starts rising, above the critical temperature.
#[test]
fn the_zero_is_the_minimum_of_a() {
    for family in FAMILIES {
        let m = eos(family, &[N2, C1, C10, WATER]);
        for i in 0..4 {
            let t = m.alpha_zero(i).unwrap();
            assert!(t > 1.5 * m.critical(i).tc);
            assert!(m.a_pure(i, 0.999 * t).1 < 0.0 && m.a_pure(i, 1.001 * t).1 > 0.0);
            assert!(m.a_pure(i, t).0 < 1e-12 * m.a_pure(i, m.critical(i).tc).0);
        }
    }
}

/// The present component with the highest Tc sets the limit; one without a zero (helium, hydrogen as quantum gases,
/// a negative m, the Soreide-Whitson water alpha) passes it to the next; none, no limit.
#[test]
fn which_component_sets_the_limit() {
    let m = eos(EosFamily::PengRobinson, &[N2, C10, C1]);
    let l = alpha_limit(&m, &[0.4, 0.1, 0.5]).unwrap();
    assert_eq!((l.component, l.t), (1, m.alpha_zero(1).unwrap()));
    // Mole fraction 0 is not present.
    assert_eq!(alpha_limit(&m, &[0.4, 0.0, 0.6]).unwrap().component, 2);

    let mut cfg = EosConfig::new(EosFamily::PengRobinson, 2);
    cfg.water_alpha = WaterAlpha::SW92;
    let m = CubicEos::new(constants(&[C1, WATER]), cfg).unwrap();
    assert_eq!(m.alpha_zero(1), None);
    assert_eq!(alpha_limit(&m, &[0.5, 0.5]).unwrap().component, 0);

    // m < 0: alpha falls nowhere to zero. As a quantum gas, helium has none either.
    let m = eos(EosFamily::PengRobinson, &[HELIUM]);
    assert_eq!(alpha_limit(&m, &[1.0]), None);
    let mut cfg = EosConfig::new(EosFamily::Srk, 2);
    cfg.quantum = vec![quantum_gas("7440-59-7", 4.0026), quantum_gas("1333-74-0", 2.01588)];
    let m = CubicEos::new(constants(&[HELIUM, (33.145, 1_296_400.0, -0.219)]), cfg).unwrap();
    assert_eq!(alpha_limit(&m, &[0.5, 0.5]), None);
}

/// Helium in nitrogen, an alpha that rises at every temperature: still solved.
#[test]
fn a_helium_mixture_still_solves() {
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, 2);
    cfg.quantum[0] = quantum_gas("7440-59-7", 4.0026);
    let m = CubicEos::new(constants(&[HELIUM, N2]), cfg).unwrap();
    let r = flash_p_vf(&m, 1.0e6, 1.0, &[0.05, 0.95], &SaturationOptions::default()).unwrap();
    assert!((90.0..110.0).contains(&r.primary.t), "{}", r.primary.t);
}

/// Methane / n-decane, SRK, k_ij 0: at 2 GPa the only solution is near 1.8e5 K, at 200,000 K near 3 GPa.
#[test]
fn a_solution_past_the_limit_is_refused() {
    let m = eos(EosFamily::Srk, &[C1, C10]);
    let (z, o) = ([0.6, 0.4], SaturationOptions::default());
    let limit = alpha_limit(&m, &z).unwrap();
    match flash_p_vf(&m, 2.0e9, 0.0, &z, &o) {
        Err(e @ FlashError::NoPhysicalSaturation { t, limit: l, .. }) => {
            assert!(t > 1e5 && l == limit, "{e:?}");
            assert_eq!(
                e.to_string(),
                "a state with vapour fraction 0 was asked for at pressure 2000000000 Pa. No physical saturation \
                 state was found there"
            );
        }
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        flash_t_vf(&m, 2.0e5, 0.0, &z, &o),
        Err(FlashError::NoPhysicalSaturation {
            spec: "temperature",
            ..
        })
    ));
}

/// Nitrogen and a heavy component at 100 MPa, vapour fraction 0.881: a state at 747.6 K and a solution near 13,130 K with
/// distinct phases (|ln K| 3.1). As the hotter, the second would be the primary (D11); it is not returned.
#[test]
fn the_physical_root_is_returned_when_there_is_one() {
    let m = eos(EosFamily::Srk, &[N2, (900.0, 7.0e5, 1.2)]);
    for heavy in [0.1, 1.0 - 0.9, 0.101] {
        let z = [1.0 - heavy, heavy];
        let o = SaturationOptions {
            warm: Some((vec![0.9782, -3.1273], 13_129.6, 1.0e8)),
            ..SaturationOptions::default()
        };
        let r = flash_p_vf(&m, 1.0e8, 0.881, &z, &o).unwrap();
        let plain = flash_p_vf(&m, 1.0e8, 0.881, &z, &SaturationOptions::default()).unwrap();
        assert!((r.primary.t - plain.primary.t).abs() < 1e-6, "{}", r.primary.t);
        assert!((r.primary.t - 747.6).abs() < 5.0, "{}", r.primary.t);
        assert!(r.others.iter().all(|s| s.t < r.primary.t));
        assert!(r.notes.iter().any(|n| n.contains("D160")), "{:?}", r.notes);
    }
}

/// Just below the cricondenbar a dew point far below the limit; just above it the refusal names the cricondenbar.
#[test]
fn around_a_cricondenbar() {
    for family in FAMILIES {
        let m = eos(family, &[C1, C2, C3]);
        let (z, o) = ([0.8, 0.15, 0.05], SaturationOptions::default());
        let top = phase_envelope(&m, &z, 1.0, &EnvelopeOptions::default())
            .unwrap()
            .cricondenbar
            .unwrap();
        let r = flash_p_vf(&m, 0.999 * top.p, 1.0, &z, &o).unwrap();
        assert!((r.primary.t - top.t).abs() < 10.0, "{} against {}", r.primary.t, top.t);
        assert!(r.primary.t < 0.2 * alpha_limit(&m, &z).unwrap().t);
        match flash_p_vf(&m, 1.001 * top.p, 1.0, &z, &o) {
            Err(FlashError::SpecNotReachable { reason, .. }) => assert!(reason.contains("cricondenbar"), "{reason}"),
            other => panic!("{other:?}"),
        }
    }
}

/// A pure component above its critical pressure is refused as before, also at 1 GPa.
#[test]
fn a_pure_component_above_pc() {
    let m = eos(EosFamily::PengRobinson, &[C10]);
    for p in [1.01 * C10.1, 1.0e9] {
        match flash_p_vf(&m, p, 0.0, &[1.0], &SaturationOptions::default()) {
            Err(FlashError::SpecNotReachable { reason, .. }) => {
                assert!(reason.contains("critical pressure"), "{reason}")
            }
            other => panic!("{other:?}"),
        }
    }
}
