//! Task K1 (D182), step K4: the present flashes with the CPA model, unchanged. Tests only.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, reason = "test file")]

#[path = "../../thermo/tests/cpa_sets/mod.rs"]
mod cpa_sets;

use cpa_sets::model;
use fs_flash::{
    FlashOptions, SaturationOptions, StabilityOptions, TrialOutcome, flash_p_vf, flash_pt, flash_t_vf, pure_saturation,
    stability, tm,
};
use fs_numerics::math;
use fs_thermo::cpa::{CpaEos, CpaPair, CrossRule};
use fs_thermo::{PhaseLabel, RootChoice, ThermoModel};

/// ln f_water at x_water, without its pressure.
fn ln_f(m: &CpaEos, t: f64, p: f64, x: f64) -> f64 {
    let e = m.eval(t, p, &[x, 1.0 - x], RootChoice::MinGibbs).unwrap();
    math::ln(x) + e.ln_phi[0]
}

/// Whether the binary has a split at T, P: ln f_water falls somewhere as x_water rises (D181 rules, correction to W5).
fn falls(m: &CpaEos, t: f64, p: f64) -> bool {
    let mut last = f64::NEG_INFINITY;
    for k in 0..=320 {
        // Dense at both ends.
        let s = 12.0 * (f64::from(k) / 160.0 - 1.0);
        let x = 1.0 / (1.0 + math::exp(-s));
        let f = ln_f(m, t, p, x);
        if f < last - 1e-9 {
            return true;
        }
        last = f;
    }
    false
}

/// TEG + water and MEG + water, 250 to 480 K at 100 bar, 250 to 370 K at 1 and 10 bar: the scan finds no split, so the
/// engine's stability test must find none. Any trial that did not converge is counted and must not have voted.
fn no_false_split(glycol: &str) {
    let m = model(&["Water", glycol]);
    let (mut feeds, mut unconverged, mut voted, mut split) = (0, 0, 0, Vec::new());
    let mut states: Vec<(f64, f64)> = (0..=23).map(|k| (250.0 + 10.0 * f64::from(k), 1e7)).collect();
    // Below 1 bar's boiling point of water every feed is a liquid at the lower pressures too.
    states.extend((0..=12).flat_map(|k| [1e5, 1e6].map(|p| (250.0 + 10.0 * f64::from(k), p))));
    for (t, p) in states {
        assert!(!falls(&m, t, p), "{glycol} {t} {p}: the scan has a split");
        for k in 1..40 {
            let x = f64::from(k) / 40.0;
            for x in [x, 1e-4 * x, 1.0 - 1e-4 * x] {
                feeds += 1;
                let a = stability(&m, t, p, &[x, 1.0 - x], &StabilityOptions::default()).unwrap();
                for r in &a.trials {
                    if r.outcome == TrialOutcome::NotConverged {
                        unconverged += 1;
                        voted += usize::from(r.tm < -1e-6);
                    }
                }
                if !a.is_stable() {
                    split.push((t, p, x));
                }
            }
        }
    }
    println!(
        "{glycol} + water: {feeds} feeds, {} called split, {unconverged} trials not converged, {voted} of them with tm < 0",
        split.len()
    );
    assert!(split.is_empty(), "{split:?}");
    assert_eq!(voted, 0);
}

#[test]
fn no_false_split_teg() {
    no_false_split("TEG");
}

#[test]
fn no_false_split_meg() {
    no_false_split("MEG");
}

/// Trials stopped early on purpose: the engine counts one as proof only when the tangent plane distance at its own
/// composition is negative, which holds for no composition of a stable feed. So none may be called a split.
#[test]
fn stopped_trials_are_no_split() {
    let mut stopped = 0;
    for glycol in ["TEG", "MEG"] {
        let m = model(&["Water", glycol]);
        for max_iterations in [0, 1, 2, 3, 4, 5, 6, 8] {
            let o = StabilityOptions {
                max_iterations,
                ..StabilityOptions::default()
            };
            for t in [250.0, 300.0, 400.0] {
                for k in 1..20 {
                    let x = f64::from(k) / 20.0;
                    let a = stability(&m, t, 1e7, &[x, 1.0 - x], &o).unwrap();
                    stopped += a
                        .trials
                        .iter()
                        .filter(|r| r.outcome == TrialOutcome::NotConverged)
                        .count();
                    assert!(a.is_stable(), "{glycol} {t} K {x} after {max_iterations}");
                }
            }
        }
    }
    println!("{stopped} trials stopped before convergence, none called a split");
    assert!(stopped > 500);
}

/// The same check sees a real split: TEG + water with a strongly positive k.
#[test]
fn a_real_split_is_seen() {
    let names = ["Water", "TEG"];
    let c: Vec<_> = names.iter().map(|n| cpa_sets::compound(n)).collect();
    let m = CpaEos::new(
        &c,
        &[CpaPair {
            i: 0,
            j: 1,
            kij: [0.35, 0.0, 0.0],
            rule: CrossRule::None,
        }],
    )
    .unwrap();
    assert!(falls(&m, 300.0, 1e6));
    let (mut seen, o) = (0, StabilityOptions::default());
    for k in 1..40 {
        let x = f64::from(k) / 40.0;
        let a = stability(&m, 300.0, 1e6, &[x, 1.0 - x], &o).unwrap();
        if let fs_flash::StabilityVerdict::Unstable { trials } = &a.verdict {
            seen += 1;
            // Any trial counted as proof has a negative tangent plane distance when it is computed afresh.
            for u in trials {
                assert!(tm(&m, 300.0, 1e6, &[x, 1.0 - x], &u.w).unwrap() < 0.0);
            }
        }
    }
    println!("a real split: {seen} of 39 feeds");
    assert!(seen > 10);
}

const FEEDS: [(&[&str], &[f64]); 4] = [
    (&["Water", "Methanol"], &[0.6, 0.4]),
    (&["Water", "Carbon dioxide", "Methane"], &[0.3, 0.2, 0.5]),
    (&["Water", "MEG", "Methane", "Propane"], &[0.25, 0.15, 0.5, 0.1]),
    (&["Water", "Methanol", "Methane", "N-heptane"], &[0.3, 0.1, 0.4, 0.2]),
];

/// PT flash, two and three phases: equal fugacities to 1e-9, mass balance to 1e-12, every phase stable.
#[test]
fn pt_flash() {
    let (mut counts, mut worst, mut balance) = ([0usize; 4], 0.0f64, 0.0f64);
    for (names, z) in FEEDS {
        let m = model(names);
        for max_phases in [2, 3] {
            let o = FlashOptions {
                max_phases,
                ..FlashOptions::default()
            };
            for t in [260.0, 300.0, 340.0, 380.0, 420.0, 480.0] {
                for p in [1e5, 1e6, 5e6, 1.5e7] {
                    let f = flash_pt(&m, t, p, z, &o).unwrap_or_else(|e| panic!("{names:?} {t} {p}: {e:?}"));
                    counts[f.phases.len()] += 1;
                    for (i, zi) in z.iter().enumerate() {
                        let sum: f64 = f.phases.iter().map(|q| q.fraction * q.x[i]).sum();
                        balance = balance.max((sum - zi).abs());
                        let lf: Vec<f64> = f.phases.iter().map(|q| math::ln(q.x[i]) + q.eval.ln_phi[i]).collect();
                        for v in &lf {
                            worst = worst.max((v - lf[0]).abs());
                        }
                    }
                    if max_phases == 3 {
                        for q in &f.phases {
                            let s = stability(&m, t, p, &q.x, &StabilityOptions::default()).unwrap();
                            if let fs_flash::StabilityVerdict::Unstable { trials } = &s.verdict {
                                assert!(trials[0].tm > -1e-7, "{names:?} {t} {p}: {trials:?}");
                            }
                        }
                    }
                }
            }
        }
    }
    println!(
        "PT flash: {} one-phase, {} two-phase, {} three-phase; ln f {worst:.1e} (1e-9); balance {balance:.1e} (1e-12)",
        counts[1], counts[2], counts[3]
    );
    assert!(worst < 1e-9 && balance < 1e-12 && counts[2] > 50 && counts[3] > 10);
}

/// Bubble and dew points: equal fugacities, and T of a point at P leads back to P.
#[test]
fn bubble_and_dew() {
    let o = SaturationOptions::default();
    let mut worst = 0.0f64;
    for (names, z, p) in [
        (&["Water", "Methanol"][..], &[0.6, 0.4][..], 101_325.0),
        (&["Water", "MEG"], &[0.5, 0.5], 101_325.0),
        (&["Water", "TEG"], &[0.3, 0.7], 101_325.0),
        (&["Water", "Methanol", "MEG"], &[0.5, 0.2, 0.3], 5e5),
    ] {
        let m = model(names);
        let mut t = [0.0; 2];
        for (k, vf) in [0.0, 1.0].into_iter().enumerate() {
            let s = flash_p_vf(&m, p, vf, z, &o).unwrap().primary;
            t[k] = s.t;
            let l = m.eval(s.t, p, &s.x, RootChoice::Liquid).unwrap();
            let v = m.eval(s.t, p, &s.y, RootChoice::Vapour).unwrap();
            for i in 0..z.len() {
                let d = math::ln(s.x[i]) + l.ln_phi[i] - math::ln(s.y[i]) - v.ln_phi[i];
                worst = worst.max(d.abs());
            }
            let back = flash_t_vf(&m, s.t, vf, z, &o).unwrap().primary;
            assert!(
                (back.p / p - 1.0).abs() < 1e-7,
                "{names:?} vf {vf}: {} against {p}",
                back.p
            );
        }
        println!("{names:?} {z:?}: bubble {:.3} K, dew {:.3} K", t[0], t[1]);
        assert!(t[1] > t[0]);
    }
    println!("bubble and dew points: ln f {worst:.1e} (1e-9)");
    assert!(worst < 1e-9);
}

/// Pure water: the saturation pressure within the 3 % the D181 rules ask of the set against the steam tables (IF97
/// saturation at 300, 373.15 and 450 K: 0.0035368, 0.101418, 0.93220 MPa), and labels on both sides of it.
#[test]
fn pure_water() {
    let m = model(&["Water"]);
    let mut sum = 0.0;
    for (t, p) in [(300.0, 3536.8), (373.15, 101_418.0), (450.0, 932_200.0)] {
        let s = pure_saturation(&m, t, 0).unwrap().unwrap();
        println!("water {t} K: {:.0} Pa (steam tables {p})", s.p);
        sum += (s.p / p - 1.0).abs() / 3.0;
        for (f, label) in [(1.01, PhaseLabel::Liquid), (0.99, PhaseLabel::Vapour)] {
            let q = flash_pt(&m, t, s.p * f, &[1.0], &FlashOptions::default()).unwrap();
            assert_eq!((q.phases.len(), q.phases[0].label), (1, label));
        }
    }
    assert!(sum < 0.03, "{sum}");
}

/// Labels of single-root states with bonds: cold liquids are liquids, dilute gases are gases.
#[test]
fn labels() {
    let mut wrong = Vec::new();
    for names in [
        &["Water"][..],
        &["Water", "Methanol"],
        &["Water", "MEG"],
        &["Water", "TEG"],
    ] {
        let m = model(names);
        let x = vec![1.0 / names.len() as f64; names.len()];
        for t in [250.0, 275.0, 300.0, 350.0, 400.0, 450.0] {
            for p in [5e6, 2e7, 1e8] {
                if m.label(t, p, &x, RootChoice::MinGibbs).unwrap() != PhaseLabel::Liquid {
                    let pi = m.phase_identification_at(t, p, &x, RootChoice::MinGibbs).unwrap();
                    wrong.push(format!("{names:?} {t} K {p:.0} Pa Pi {pi:.3}"));
                }
            }
            if t >= 350.0 && m.label(t, 10.0, &x, RootChoice::MinGibbs).unwrap() != PhaseLabel::Vapour {
                wrong.push(format!("{names:?} {t} K 10 Pa"));
            }
        }
    }
    println!("labels: {} wrong {wrong:?}", wrong.len());
    assert!(wrong.is_empty());
}
