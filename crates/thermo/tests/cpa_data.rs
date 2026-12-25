//! Task D185: the CPA constants and pairs of the database. Limits were fixed before the first score (DECISIONS D185).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::type_complexity,
    reason = "test file"
)]

mod cpa_sets;

use fs_components::{ComponentSet, Database};
use fs_numerics::math;
use fs_thermo::cpa::pairs::{PAIRS, Standing, find, from_database};
use fs_thermo::cpa::{CpaEos, CrossRule, Scheme};
use fs_thermo::{CubicEos, EosFamily, HydrocarbonKij, RootChoice, ThermoError, database_kij};

fn set(names: &[&str]) -> ComponentSet {
    ComponentSet::from_names(Database::builtin(), names).unwrap()
}

fn model(names: &[&str]) -> CpaEos {
    from_database(&set(names)).unwrap().0
}

fn text(e: &ThermoError) -> String {
    e.to_string()
}

/// The database holds the constants the paper tests of D182 use, to the last bit.
#[test]
fn constants_are_the_papers() {
    let names = [
        ("Water", "Water"),
        ("Methanol", "Methanol"),
        ("MEG", "Ethylene glycol"),
        ("PG", "Propylene glycol"),
        ("DEG", "Diethylene glycol"),
        ("TEG", "Triethylene glycol"),
    ];
    for (short, name) in names {
        let s = set(&[name]);
        let f = s.iter().next().unwrap().cpa.unwrap().value.fitted.unwrap();
        let p = cpa_sets::compound(short);
        let fs_thermo::cpa::Physical::Fitted { a0, b, c1, tc } = p.physical else {
            panic!("{name}")
        };
        let (Scheme::FourC(bond) | Scheme::TwoB(bond)) = p.scheme else {
            panic!("{name}")
        };
        assert_eq!(
            [f.a0, f.b, f.c1, f.tc, f.energy, f.beta],
            [a0, b, c1, tc, bond.energy, bond.beta],
            "{name}"
        );
    }
}

/// Every pair builds, once, with compounds of the database; the kernel repeats the scoring program, which shares no
/// code with it: 1e-6 on ln phi.
#[test]
fn every_pair_against_the_scoring_program() {
    for (i, p) in PAIRS.iter().enumerate() {
        assert!(!p.source.is_empty());
        assert!(
            PAIRS[i + 1..]
                .iter()
                .all(|q| (q.a, q.b) != (p.a, p.b) && (q.b, q.a) != (p.a, p.b))
        );
        assert_eq!(find(p.b, p.a), Some(p));
        let (_, used) = from_database(&set(&[p.b, p.a])).unwrap();
        assert_eq!(used, [p]);
    }
    let (mut worst, mut n) = (0.0_f64, 0);
    for l in include_str!("cpa_pairs_reference.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let v = |i: usize| f[i].parse::<f64>().unwrap();
        let root = if f[5] == "V" {
            RootChoice::Vapour
        } else {
            RootChoice::Liquid
        };
        let e = model(&f[..2]).eval(v(2), v(3), &[v(4), 1.0 - v(4)], root).unwrap();
        for i in 0..2 {
            let d = (e.ln_phi[i] - v(6 + i)).abs();
            assert!(d < 1e-6, "{l}: {d}");
            worst = worst.max(d);
        }
        n += 1;
    }
    println!("{n} states, ln phi within {worst:.1e}");
    assert_eq!(n, 2 * PAIRS.len());
}

/// A compound without constants and a pair without an entry are errors that name them, never a default.
#[test]
fn nothing_is_defaulted() {
    for name in ["Methyl diethanolamine", "Sulfolane", "Ammonia"] {
        let e = from_database(&set(&["Water", name])).unwrap_err();
        println!("{}", text(&e));
        assert!(text(&e).contains(name) && text(&e).contains("CPA constants"));
    }
    for (a, b) in [
        ("Water", "N-pentane"),
        ("Triethylene glycol", "Benzene"),
        ("Water", "Oxygen"),
        ("Ethylene glycol", "Triethylene glycol"),
    ] {
        let e = from_database(&set(&["Methane", a, b])).unwrap_err();
        println!("{}", text(&e));
        assert!(text(&e).contains(a), "{e}");
        assert!(matches!(e, ThermoError::MissingData { .. }));
    }
}

/// Without an associating compound the model is the engine's SRK with its k_ij, to the last bit.
#[test]
fn hydrocarbons_are_the_engines_srk() {
    let names = [
        "Nitrogen",
        "Methane",
        "Carbon dioxide",
        "Hydrogen",
        "N-hexane",
        "Benzene",
        "Hydrogen sulfide",
    ];
    let s = set(&names);
    let (cpa, used) = from_database(&s).unwrap();
    assert!(used.is_empty());
    let kij = database_kij(&s, HydrocarbonKij::default()).unwrap().matrix;
    let plain = CubicEos::from_set(&s, EosFamily::Srk).unwrap();
    let mut config = plain.config().clone();
    config.kij = kij;
    let srk = CubicEos::new((0..names.len()).map(|i| plain.constants(i)).collect(), config).unwrap();
    assert_eq!(cpa.srk().config(), srk.config());
    let x = [0.05, 0.5, 0.1, 0.05, 0.1, 0.1, 0.1];
    for t in [220.0, 300.0, 420.0] {
        for p in [1e5, 3e6, 2e7] {
            for root in [RootChoice::Liquid, RootChoice::Vapour] {
                let (a, b) = (cpa.eval(t, p, &x, root).unwrap(), srk.eval(t, p, &x, root).unwrap());
                assert_eq!(a.v.to_bits(), b.v.to_bits());
                for (u, w) in a.ln_phi.iter().zip(&b.ln_phi) {
                    assert_eq!(u.to_bits(), w.to_bits());
                }
            }
        }
    }
}

/// No false liquid split of water with an alcohol, glycol or monoethanolamine, 250 to 480 K at 1, 10 and 100 bar:
/// ln f of water rises with its share all along the liquid (no iteration).
#[test]
fn no_false_split() {
    let grid: Vec<f64> = (0..=24)
        .map(|i| math::pow(10.0, -6.0 + f64::from(i) / 6.0))
        .chain((1..100).map(|i| 0.01 + 0.0098 * f64::from(i)))
        .chain((0..=24).map(|i| 1.0 - math::pow(10.0, -2.0 - f64::from(i) / 6.0)))
        .collect();
    let step = if cfg!(debug_assertions) { 40 } else { 10 };
    for p in PAIRS
        .iter()
        .filter(|p| !matches!(p.rule, CrossRule::None | CrossRule::Solvation { .. }))
    {
        let m = model(&[p.a, p.b]);
        for t in (250..=480).step_by(step) {
            for pressure in [1e5, 1e6, 1e7] {
                let mut last = f64::NEG_INFINITY;
                for &x in &grid {
                    let e = m
                        .eval(f64::from(t), pressure, &[x, 1.0 - x], RootChoice::MinGibbs)
                        .unwrap();
                    if e.z > 0.3 {
                        last = f64::NEG_INFINITY;
                        continue;
                    }
                    let f = math::ln(x) + e.ln_phi[0];
                    assert!(f > last - 1e-9, "{} and {}: {t} K, {pressure} Pa, x {x}", p.a, p.b);
                    last = f;
                }
            }
        }
    }
}

fn literature(file: &str) -> Vec<Vec<String>> {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../validation/literature/");
    std::fs::read_to_string(format!("{dir}{file}"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| l.split(',').map(str::to_string).collect())
        .collect()
}

/// Two phases of a feed by substitution; mole fractions of the phase on the vapour root.
fn vapour(m: &CpaEos, t: f64, p: f64, z: &[f64], mut x: Vec<f64>, mut y: Vec<f64>) -> Vec<f64> {
    for _ in 0..400 {
        let l = m.eval(t, p, &x, RootChoice::Liquid).unwrap().ln_phi;
        let v = m.eval(t, p, &y, RootChoice::Vapour).unwrap().ln_phi;
        let k: Vec<f64> = l.iter().zip(&v).map(|(a, b)| math::exp(a - b)).collect();
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let f = 0.5 * (lo + hi);
            let g: f64 = z
                .iter()
                .zip(&k)
                .map(|(z, k)| z * (k - 1.0) / (1.0 + f * (k - 1.0)))
                .sum();
            if g > 0.0 { lo = f } else { hi = f }
        }
        let new: Vec<f64> = z.iter().zip(&k).map(|(z, k)| z / (1.0 + lo * (k - 1.0))).collect();
        let s: f64 = new.iter().sum();
        let d: f64 = new
            .iter()
            .zip(&x)
            .map(|(a, b)| (a / s / b - 1.0).abs())
            .fold(0.0, f64::max);
        x = new.iter().map(|v| v / s).collect();
        let w: Vec<f64> = x.iter().zip(&k).map(|(x, k)| x * k).collect();
        let s: f64 = w.iter().sum();
        y = w.iter().map(|v| v / s).collect();
        if d < 1e-9 {
            return y;
        }
    }
    panic!("no flash at {t} K, {p} Pa");
}

/// Water in methane and ethane over triethylene glycol (Trancoso 2024, Table 19), 23 measurements no fit has seen.
/// **Recorded failure:** 15.9 % on average, limit 10. Peng-Robinson as shipped: 15.3 %, failed too.
#[test]
fn water_in_gas_dried_by_teg() {
    let mut e = Vec::new();
    for r in literature("glycols/dried-methane-ethane.csv") {
        let v = |i: usize| r[i].parse::<f64>().unwrap();
        let m = model(&[
            if r[0] == "C1" { "Methane" } else { "Ethane" },
            "Water",
            "Triethylene glycol",
        ]);
        let (w, g) = (v(4) / 18.015_28, (100.0 - v(4)) / 150.17);
        let z = [0.6, 0.4 * w / (w + g), 0.4 * g / (w + g)];
        let y = vapour(
            &m,
            v(3),
            1e6 * v(2),
            &z,
            vec![0.03, 0.1, 0.87],
            vec![1.0 - 1.001e-4, 1e-4, 1e-7],
        );
        e.push((v(4), 100.0 * (1e6 * y[1] / v(6) - 1.0)));
    }
    let mean = |lo: f64, hi: f64, f: &dyn Fn(f64) -> f64| {
        let q: Vec<f64> = e.iter().filter(|e| e.0 >= lo && e.0 < hi).map(|e| f(e.1)).collect();
        q.iter().sum::<f64>() / q.len() as f64
    };
    let all = mean(0.0, 9.0, &f64::abs);
    let bias = |lo, hi| mean(lo, hi, &|v| v);
    println!(
        "{} states: {all:.1} %; bias at 0.4, 1, 2 and 5 mass % water {:+.0} {:+.0} {:+.0} {:+.0}",
        e.len(),
        bias(0.0, 0.7),
        bias(0.7, 1.5),
        bias(1.5, 3.0),
        bias(3.0, 9.0)
    );
    assert_eq!(e.len(), 23);
    assert!((all - 15.9).abs() < 0.3 && all > 10.0);
    let p = find("Water", "Triethylene glycol").unwrap();
    assert!(matches!(p.standing, Standing::BelowStandard(s) if s.contains("Peng-Robinson is the better package")));
}

/// Bubble temperature at `p` of the liquid `x`, and the vapour.
fn bubble_t(m: &CpaEos, p: f64, x: [f64; 2], guess: f64) -> (f64, [f64; 2]) {
    let (mut t, mut y) = (guess, x);
    for _ in 0..300 {
        let l = m.eval(t, p, &x, RootChoice::Liquid).unwrap().ln_phi;
        let v = m.eval(t, p, &y, RootChoice::Vapour).unwrap().ln_phi;
        let k = [x[0] * math::exp(l[0] - v[0]), x[1] * math::exp(l[1] - v[1])];
        let s = k[0] + k[1];
        y = [k[0] / s, k[1] / s];
        let d = math::ln(s) * t * t / 5000.0;
        t -= d;
        if d.abs() < 1e-8 {
            return (t, y);
        }
    }
    panic!("bubble temperature at {p} Pa, {x:?}");
}

/// The limits of the polar pairs on papers no k_ij was fitted to: bubble temperature 1.0 K, vapour 0.02. **Recorded
/// failure: monoethanolamine**, 1.4 K.
#[test]
fn water_with_alcohols_and_amine() {
    let points = literature("water-pairs/fit_points.csv");
    let mut failed = Vec::new();
    for (name, dt, dy) in [
        ("Methanol", 0.53, 0.0112),
        ("Ethanol", 0.28, 0.0083),
        ("Monoethanolamine", 1.41, 0.0080),
    ] {
        let m = model(&["Water", name]);
        let mut e = [(0.0, 0); 2];
        for r in points.iter().filter(|r| r[0] == name) {
            let v = |i: usize| r[i].parse::<f64>().unwrap();
            let x = [v(4), 1.0 - v(4)];
            if r[1] == "bubble_t" {
                e[0].0 += (bubble_t(&m, v(3), x, v(5)).0 - v(5)).abs();
                e[0].1 += 1;
            } else if r[1] == "y_w_p" {
                e[1].0 += (bubble_t(&m, v(3), x, v(2)).1[0] - v(5)).abs();
                e[1].1 += 1;
            }
        }
        let [t, y] = e.map(|(s, n)| s / f64::from(n));
        println!("{name}: bubble T {t:.2} K, vapour {y:.4}, {} points", e[0].1);
        assert!((t - dt).abs() < 0.02 && (y - dy).abs() < 3e-4);
        if t > 1.0 || y > 0.02 {
            failed.push(name);
        }
        let below = matches!(find("Water", name).unwrap().standing, Standing::BelowStandard(_));
        assert_eq!(below, failed.contains(&name));
    }
    assert_eq!(failed, ["Monoethanolamine"], "the recorded failure, and no other");
}
