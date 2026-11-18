//! Pure-water states by IAPWS-IF97 (task M4-6, D125): saturation, (p, h) and (p, s) round trips, the backward
//! equations' consistency with the basic equations as the release states it, and the refusals.

use fs_thermo::if97::{
    self, If97Error, P_2AB, T_13, T_MAX, T_MIN, b23_t, p_13, psat, region1, region1_t_ph, region1_t_ps, region2,
    region2_t_ph, region2_t_ps,
    state::{state_p_vf, state_ph, state_ps, state_pt, state_t_vf},
};

/// Benchmark 02's states: water at 101.325 kPa, vapour fraction 0 and 1. T_s by Eq. (31); the latent heat from
/// Regions 1 and 2 at (T_s, p).
#[test]
fn saturation_at_one_atmosphere() {
    let (l, v) = (state_p_vf(101_325.0, 0.0).unwrap(), state_p_vf(101_325.0, 1.0).unwrap());
    assert_eq!(l.t.to_bits(), v.t.to_bits());
    assert!((l.t - 373.124).abs() < 1e-3, "T_s {}", l.t);
    assert!(l.vapour.is_none() && v.liquid.is_none());
    let latent = v.h() - l.h();
    println!(
        "1 atm: T_s {:.6} K, h' {:.3} J/kg, h'' {:.3} J/kg, latent {:.3} J/kg",
        l.t,
        l.h(),
        v.h(),
        latent
    );
    assert!((latent - 2_256.4e3).abs() < 0.001 * 2_256.4e3);
    let half = state_p_vf(101_325.0, 0.5).unwrap();
    assert!((half.h() - 0.5 * (l.h() + v.h())).abs() < 1e-6);
    // T-VF gives the same state back.
    let t = state_t_vf(l.t, 0.0).unwrap();
    assert!((t.p - 101_325.0).abs() < 1e-6 * 101_325.0);
}

/// PT -> PH -> T and PT -> PS -> T over Regions 1 and 2, both sides of the saturation line and above 16.53 MPa:
/// the Newton finish on the basic equation reproduces T to 1e-8 K (worst 1e-9 K, the rounding of h(T) and s(T)
/// of the basic equations, about 1e-12 relative).
#[test]
fn ph_ps_round_trips() {
    let mut worst: f64 = 0.0;
    for &p in &[
        700.0, 5e3, 101_325.0, 1e6, 3.9e6, 4.1e6, 10e6, 16e6, 17e6, 25e6, 60e6, 100e6,
    ] {
        for k in 0..=40 {
            let t = T_MIN + (T_MAX - T_MIN) * f64::from(k) / 40.0;
            let Ok(st) = state_pt(t, p) else { continue };
            for (back, what) in [(state_ph(p, st.h()).unwrap(), "h"), (state_ps(p, st.s()).unwrap(), "s")] {
                let dt = (back.t - t).abs();
                worst = worst.max(dt);
                assert!(dt < 1e-8, "{what}: {t} K, {p} Pa -> {} K", back.t);
                assert_eq!(back.vf.to_bits(), st.vf.to_bits());
            }
        }
    }
    println!("PH / PS round trips: worst {worst:e} K");
}

/// Two-phase (p, h) and (p, s) states: the vapour fraction by the lever rule at T_s.
#[test]
fn two_phase_ph_ps() {
    for &p in &[1e3, 101_325.0, 1e6, 10e6, 16e6] {
        let (l, v) = (state_p_vf(p, 0.0).unwrap(), state_p_vf(p, 1.0).unwrap());
        for x in [0.0, 0.25, 0.5, 0.9, 1.0] {
            let h = (1.0 - x) * l.h() + x * v.h();
            let s = (1.0 - x) * l.s() + x * v.s();
            for st in [state_ph(p, h).unwrap(), state_ps(p, s).unwrap()] {
                assert_eq!(st.t.to_bits(), l.t.to_bits());
                assert!((st.vf - x).abs() < 1e-12, "{p} Pa, x {x}: {}", st.vf);
            }
        }
    }
}

/// The release's numerical consistency of the backward equations (Eqs. (12), (14), Tables 23 and 28): the
/// tolerated |dT| is 25 mK in Region 1, 10 mK in subregions 2a and 2b, 25 mK in 2c. Checked on a grid.
#[test]
fn backward_equations_within_the_release_tolerances() {
    let mut worst = [0.0f64; 3];
    for &p in &[1e3, 0.1e6, 1e6, 3e6, 5e6, 10e6, 20e6, 40e6, 70e6, 100e6] {
        for k in 0..=100 {
            let t = T_MIN + (T_MAX - T_MIN) * f64::from(k) / 100.0;
            if t <= T_13 && p >= psat(t) {
                let r = region1(t, p);
                for back in [region1_t_ph(p, r.h), region1_t_ps(p, r.s)] {
                    worst[0] = worst[0].max((back - t).abs());
                }
            } else if (t > T_13 || p < psat(t)) && (p <= p_13() || t >= b23_t(p)) {
                let r = region2(t, p);
                // 2c (25 mK) lies above 4 MPa below about s = 5.85 kJ/(kg K); the B2bc line of T(p,h) is between
                // 5.81 and 5.85 kJ/(kg K), so the 2c tolerance is used up to 5.86.
                let tol = if p > P_2AB && r.s < 5.86e3 { 25e-3 } else { 10e-3 };
                for back in [region2_t_ph(p, r.h), region2_t_ps(p, r.s)] {
                    let d = (back - t).abs();
                    assert!(d <= tol, "{t} K, {p} Pa: backward {back}");
                    worst[1] = worst[1].max(d);
                }
            }
        }
    }
    assert!(worst[0] <= 25e-3, "Region 1: {} K", worst[0]);
    println!(
        "backward |dT| worst: Region 1 {:.2} mK, Region 2 {:.2} mK",
        worst[0] * 1e3,
        worst[1] * 1e3
    );
}

/// Refusals: Regions 3 and 5, saturation above 623.15 K, out of range.
#[test]
fn refusals_name_the_region() {
    let msg = |e: If97Error| e.to_string();
    assert!(msg(state_pt(700.0, 50e6).unwrap_err()).contains("Region 3"));
    assert!(msg(state_pt(1200.0, 1e6).unwrap_err()).contains("Region 5"));
    assert!(msg(state_p_vf(20e6, 0.0).unwrap_err()).contains("Region 3"));
    assert!(msg(state_t_vf(640.0, 1.0).unwrap_err()).contains("Region 3"));
    // 25 MPa between the 623.15 K liquid and the B23 vapour: Region 3.
    let (h1, h2) = (region1(T_13, 25e6).h, region2(b23_t(25e6), 25e6).h);
    assert!(msg(state_ph(25e6, 0.5 * (h1 + h2)).unwrap_err()).contains("Region 3"));
    assert!(state_ph(1e6, -1e6).is_err() && state_ph(1e6, 1e8).is_err());
    assert!(state_p_vf(1e6, 1.5).is_err() && state_pt(300.0, 200e6).is_err());
    assert!(if97::props_pt(250.0, 1e5).is_err());
}
