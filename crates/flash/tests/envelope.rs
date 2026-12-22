//! Phase envelopes and critical points (task M3-5, THERMO-DESIGN 10; VALIDATION V026).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Every result is checked against something computed another way:
//! - the critical point of the envelope against Heidemann-Khalil (`critical_points`), within 0.05 K and 0.5 kPa
//!   (THERMO-DESIGN 10); Heidemann-Khalil itself against the exact pure-component limit (the EOS reproduces its
//!   own Tc and Pc);
//! - every envelope point against the PT flash with its stability analysis (the phase count changes across the
//!   point) and against the fixed-vapour-fraction flash at its temperature by the D68 scan (another route);
//! - the cricondenbar and cricondentherm against PT flashes just beyond them (no two-phase state) and just inside
//!   (two-phase states exist).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_flash::{
    CriticalOrigin, Envelope, EnvelopeOptions, FlashOptions, SaturationOptions, critical_points, flash_pt, flash_t_vf,
    phase_envelope,
};
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily};

fn k(tc: f64, pc: f64, omega: f64) -> CubicConstants {
    CubicConstants {
        tc,
        pc,
        omega,
        water: false,
    }
}
// The constants of the reference script (VALIDATION section 2).
const N2: (f64, f64, f64) = (126.192, 3_395_800.0, 0.0372);
const CO2: (f64, f64, f64) = (304.1282, 7_377_300.0, 0.223_94);
const C1: (f64, f64, f64) = (190.564, 4_599_200.0, 0.011_42);
const C2: (f64, f64, f64) = (305.322, 4_872_200.0, 0.0995);
const C3: (f64, f64, f64) = (369.89, 4_251_200.0, 0.1521);
const NC4: (f64, f64, f64) = (425.125, 3_796_000.0, 0.201);

fn eos(c: &[(f64, f64, f64)], kij: &[(usize, usize, f64)]) -> CubicEos {
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, c.len());
    for &(i, j, v) in kij {
        cfg.kij.set(i, j, v, 0.0, 0.0).unwrap();
    }
    CubicEos::new(c.iter().map(|&(a, b, w)| k(a, b, w)).collect(), cfg).unwrap()
}

struct Fluid {
    name: &'static str,
    eos: CubicEos,
    z: Vec<f64>,
}

fn fluids() -> Vec<Fluid> {
    vec![
        Fluid {
            name: "V018 lean gas",
            eos: eos(&[N2, CO2, C1, C2, C3], &[]),
            z: vec![0.01, 0.02, 0.88, 0.06, 0.03],
        },
        Fluid {
            name: "V023 C1/C2/C3",
            eos: eos(&[C1, C2, C3], &[]),
            z: vec![0.8, 0.15, 0.05],
        },
        Fluid {
            name: "V025 C1/nC4",
            eos: eos(&[C1, NC4], &[(0, 1, 0.0133)]),
            z: vec![0.5, 0.5],
        },
    ]
}

fn two_phase(e: &CubicEos, t: f64, p: f64, z: &[f64]) -> bool {
    flash_pt(e, t, p, z, &FlashOptions::default()).unwrap().phases.len() == 2
}

/// Heidemann-Khalil against the exact limit: for a pure component the EOS's critical point is its own Tc, Pc.
#[test]
fn heidemann_khalil_pure_components() {
    for c in [N2, CO2, C1, C2, C3, NC4] {
        let r = critical_points(&eos(&[c], &[]), &[1.0]).unwrap();
        assert_eq!(r.len(), 1, "{c:?}");
        assert!(
            (r[0].t / c.0 - 1.0).abs() < 1e-12 && (r[0].p / c.1 - 1.0).abs() < 1e-10,
            "{c:?}: {r:?}"
        );
    }
}

/// THERMO-DESIGN 10 and V026: each envelope traced end to end (from 0.1 MPa through the critical point back to
/// 0.1 MPa), one critical point, within 0.05 K and 0.5 kPa of Heidemann-Khalil.
#[test]
fn envelopes_end_to_end_and_critical_points() {
    for f in fluids() {
        let env = phase_envelope(&f.eos, &f.z, 1.0, &EnvelopeOptions::default()).unwrap();
        assert!(env.complete, "{}: {:?}", f.name, env.notes);
        assert_eq!(env.critical.len(), 1, "{}", f.name);
        let hk = critical_points(&f.eos, &f.z).unwrap();
        assert_eq!(hk.len(), 1, "{}: {hk:?}", f.name);
        // The traced crossing: the critical point reported is itself Heidemann-Khalil's (D161).
        assert_eq!(env.critical[0].origin, CriticalOrigin::HeidemannKhalil);
        let (c, h) = (env.critical[0].crossing, hk[0]);
        println!(
            "{}: {} points; critical {:.5} K {:.3} kPa (Heidemann-Khalil {:.5} K {:.3} kPa; {:+.1e} K, {:+.2} Pa); \
             cricondenbar {:?}; cricondentherm {:?}",
            f.name,
            env.points.len(),
            c.t,
            c.p / 1e3,
            h.t,
            h.p / 1e3,
            c.t - h.t,
            c.p - h.p,
            env.cricondenbar,
            env.cricondentherm
        );
        assert!((c.t - h.t).abs() < 0.05 && (c.p - h.p).abs() < 500.0, "{}", f.name);
        assert!(
            env.cricondenbar.is_some() && env.cricondentherm.is_some(),
            "{}: {:?}",
            f.name,
            env.notes
        );
        // The trace starts on the dew branch and ends on the bubble branch.
        assert!(!env.points[0].past_critical && env.points.last().unwrap().past_critical);
    }
}

/// V026 closed: the binary's critical point by the envelope and by Heidemann-Khalil agree (as above), and both
/// agree with the critical point located by the PT flash alone in `pt.rs` (374.1536 K, 9853.06 kPa; bisection of
/// the flash's phase count to 1e-4 K, a third route) within that locator's resolution.
#[test]
fn v026_critical_point() {
    let f = &fluids()[2];
    let hk = critical_points(&f.eos, &f.z).unwrap()[0];
    println!(
        "V026 critical point (Heidemann-Khalil): {:.5} K, {:.3} kPa",
        hk.t,
        hk.p / 1e3
    );
    assert!(
        (hk.t - 374.1536).abs() < 0.01 && (hk.p - 9_853_060.0).abs() < 1000.0,
        "{hk:?}"
    );
}

/// Every envelope point is a phase boundary for the PT flash: a small step one way or the other in T or P changes
/// the number of phases (at a cricondentherm the boundary is vertical, at a cricondenbar horizontal, so one of the
/// two directions always crosses). Points within |ln K| < 0.05 of the critical point are left out (the flash's
/// phase count is not a sharp test there).
#[test]
fn envelope_points_are_phase_boundaries() {
    for f in fluids() {
        let env = phase_envelope(&f.eos, &f.z, 1.0, &EnvelopeOptions::default()).unwrap();
        let mut checked = 0;
        for p in &env.points {
            if p.ln_k.iter().fold(0.0_f64, |m, v| m.max(v.abs())) < 0.05 {
                continue;
            }
            let d = 1e-4;
            let by_t = two_phase(&f.eos, p.t * (1.0 - d), p.p, &f.z) != two_phase(&f.eos, p.t * (1.0 + d), p.p, &f.z);
            let by_p = two_phase(&f.eos, p.t, p.p * (1.0 - d), &f.z) != two_phase(&f.eos, p.t, p.p * (1.0 + d), &f.z);
            assert!(
                by_t || by_p,
                "{} {:.4} K {:.1} Pa: not a phase boundary",
                f.name,
                p.t,
                p.p
            );
            checked += 1;
        }
        println!(
            "{}: {checked} of {} points confirmed by the PT flash",
            f.name,
            env.points.len()
        );
    }
}

/// Every envelope point against the fixed-vapour-fraction flash at its temperature, two ways:
/// - the default route (the traced line, then Newton): one of its solutions has the point's pressure within 1e-7;
/// - the D68 scan (PT-flash brackets, then Newton; a separate route): the same, except the upper dew points
///   between the cricondentherm and the critical point (a temperature with two dew pressures), which the scan
///   misses: 10 points over the three fluids (the cricondentherms among them), counted here. The PT flash confirms them as phase boundaries
///   (`envelope_points_are_phase_boundaries`), so it is the scan that falls short (D74).
#[test]
fn envelope_points_against_the_saturation_flashes() {
    let mut scan_misses = 0;
    for f in fluids() {
        let env = phase_envelope(&f.eos, &f.z, 1.0, &EnvelopeOptions::default()).unwrap();
        let ct = env.cricondentherm.unwrap();
        let crit = env.critical[0];
        let (mut worst, mut n) = (0.0_f64, 0);
        for p in &env.points {
            if p.ln_k.iter().fold(0.0_f64, |m, v| m.max(v.abs())) < 0.05 {
                continue;
            }
            let vf = if p.past_critical { 0.0 } else { 1.0 };
            let best = |o: &SaturationOptions| {
                let r = flash_t_vf(&f.eos, p.t, vf, &f.z, o).unwrap();
                std::iter::once(&r.primary)
                    .chain(&r.others)
                    .map(|s| (s.p / p.p - 1.0).abs())
                    .fold(f64::INFINITY, f64::min)
            };
            let d = best(&SaturationOptions::default());
            // At the cricondentherm the two dew pressures of a temperature merge (a double root of the equations at
            // fixed T): Newton there is accurate to about the square root of its tolerance.
            let at_ct = (p.t - ct.t).abs() < 1e-6;
            assert!(d < if at_ct { 1e-3 } else { 1e-7 }, "{} {:.4} K: {d:e}", f.name, p.t);
            if !at_ct {
                worst = worst.max(d);
            }
            let scan = best(&SaturationOptions {
                force_scan: true,
                ..SaturationOptions::default()
            });
            if scan >= if at_ct { 1e-3 } else { 1e-7 } {
                let upper_dew = !p.past_critical && p.p > ct.p && p.t > crit.t;
                assert!(upper_dew, "{} {:.4} K {:.1} Pa: the scan misses it", f.name, p.t, p.p);
                scan_misses += 1;
            }
            n += 1;
        }
        println!("{}: {n} points, default route worst {worst:.1e} relative", f.name);
    }
    println!("upper dew points the D68 scan misses: {scan_misses}");
    assert_eq!(scan_misses, 10);
}

/// The cricondenbar and the cricondentherm: no two-phase PT-flash state 0.1 % beyond them, some 0.1 % inside.
#[test]
fn cricondenbar_and_cricondentherm() {
    for f in fluids() {
        let env: Envelope = phase_envelope(&f.eos, &f.z, 1.0, &EnvelopeOptions::default()).unwrap();
        let (cb, ct) = (env.cricondenbar.unwrap(), env.cricondentherm.unwrap());
        let (tmin, tmax) = env
            .points
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), p| (a.min(p.t), b.max(p.t)));
        let (pmax, pmin) = (cb.p * 1.2, 1e5);
        let ts: Vec<f64> = (0..=300).map(|i| tmin + (tmax - tmin) * i as f64 / 300.0).collect();
        let ps: Vec<f64> = (0..=300)
            .map(|i| pmin * fs_numerics::math::pow(pmax / pmin, i as f64 / 300.0))
            .collect();
        assert!(
            !ts.iter().any(|&t| two_phase(&f.eos, t, cb.p * 1.001, &f.z)),
            "{}: above the cricondenbar",
            f.name
        );
        assert!(
            ts.iter().any(|&t| two_phase(&f.eos, t, cb.p * 0.999, &f.z)),
            "{}",
            f.name
        );
        assert!(
            !ps.iter().any(|&p| two_phase(&f.eos, ct.t * 1.001, p, &f.z)),
            "{}: above the cricondentherm",
            f.name
        );
        assert!(
            ps.iter().any(|&p| two_phase(&f.eos, ct.t * 0.999, p, &f.z)),
            "{}",
            f.name
        );
    }
}

/// The same request gives the same envelope (determinism, D3).
#[test]
fn deterministic() {
    let f = &fluids()[1];
    let o = EnvelopeOptions::default();
    assert_eq!(
        phase_envelope(&f.eos, &f.z, 1.0, &o).unwrap(),
        phase_envelope(&f.eos, &f.z, 1.0, &o).unwrap()
    );
}

/// A quality line (THERMO-DESIGN 10, beta = 0.3) of the V023 fluid: every point (outside |ln K| < 0.05 of the
/// critical point) is a PT-flash state with vapour fraction 0.3 before the critical point and 0.7 after it (the
/// line continues as the 1 - beta line), within 1e-7; its critical point is the mixture's (Heidemann-Khalil).
#[test]
fn quality_line() {
    let f = &fluids()[1];
    let env = phase_envelope(&f.eos, &f.z, 0.3, &EnvelopeOptions::default()).unwrap();
    assert_eq!(env.critical.len(), 1, "{:?}", env.notes);
    let hk = critical_points(&f.eos, &f.z).unwrap()[0];
    let c = env.critical[0].crossing;
    assert!((c.t - hk.t).abs() < 0.05 && (c.p - hk.p).abs() < 500.0);
    let mut n = 0;
    for p in &env.points {
        if p.ln_k.iter().fold(0.0_f64, |m, v| m.max(v.abs())) < 0.05 {
            continue;
        }
        let r = flash_pt(&f.eos, p.t, p.p, &f.z, &FlashOptions::default()).unwrap();
        let want = if p.past_critical { 0.7 } else { 0.3 };
        assert!(
            (r.beta - want).abs() < 1e-7,
            "{:.4} K {:.1} Pa: beta {}",
            p.t,
            p.p,
            r.beta
        );
        n += 1;
    }
    println!(
        "quality line 0.3: {} points, {n} checked by the PT flash",
        env.points.len()
    );
}
