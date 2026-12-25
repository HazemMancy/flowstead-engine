//! Task M2-6: `eval` and `eval_with_derivs` of the cubic for 5, 12 and 30 components (Peng-Robinson).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Tracked, not gating, until milestone 7 sets limits (ARCHITECTURE section 10). Run:
//! `cargo bench -p fs-thermo --bench eval`. Numbers are recorded in docs/STATUS.md with the machine they ran on.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    missing_docs,
    reason = "benchmark file; criterion's macros"
)]

#[path = "../tests/cpa_sets/mod.rs"]
mod cpa_sets;

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use fs_components::{ComponentSet, Database};
use fs_thermo::lkp::LkpEos;
use fs_thermo::{CubicEos, EosFamily, RootChoice, ThermoModel};
use std::hint::black_box;

/// The first `n` of a natural-gas-to-condensate list, methane first. Mole fractions fall geometrically.
const NAMES: [&str; 30] = [
    "Methane",
    "Ethane",
    "Propane",
    "Isobutane",
    "N-butane",
    "Isopentane",
    "N-pentane",
    "N-hexane",
    "Nitrogen",
    "Carbon dioxide",
    "Hydrogen sulfide",
    "Water",
    "N-heptane",
    "N-octane",
    "N-nonane",
    "N-decane",
    "N-undecane",
    "N-dodecane",
    "Benzene",
    "Toluene",
    "Ethylbenzene",
    "o-Xylene",
    "m-Xylene",
    "p-Xylene",
    "Cyclopentane",
    "Cyclohexane",
    "Neopentane",
    "Ethylene",
    "Propylene",
    "Carbon monoxide",
];

fn mixture(n: usize) -> (CubicEos, Vec<f64>) {
    let set = ComponentSet::from_names(Database::builtin(), &NAMES[..n]).expect("database compounds");
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).expect("eos");
    let mut raw = Vec::with_capacity(n);
    let mut v = 1.0;
    for _ in 0..n {
        raw.push(v);
        v *= 0.8;
    }
    let sum: f64 = raw.iter().sum();
    (eos, raw.iter().map(|v| v / sum).collect())
}

fn bench(c: &mut Criterion) {
    let (t, p) = (320.0, 5e6);
    for n in [5, 12, 30] {
        let (eos, x) = mixture(n);
        for (root, name) in [(RootChoice::Vapour, "vapour"), (RootChoice::Liquid, "liquid")] {
            c.bench_with_input(BenchmarkId::new(format!("eval/{name}"), n), &n, |b, _| {
                b.iter(|| eos.eval(black_box(t), black_box(p), black_box(&x), root).expect("eval"));
            });
            c.bench_with_input(BenchmarkId::new(format!("eval_with_derivs/{name}"), n), &n, |b, _| {
                b.iter(|| {
                    eos.eval_with_derivs(black_box(t), black_box(p), black_box(&x), root)
                        .expect("eval_with_derivs")
                });
            });
        }
    }
}

/// CPA (D182) against the engine's SRK on the same number of compounds: 3 and 10, 0 to 3 of them associating.
fn bench_cpa(c: &mut Criterion) {
    let inert = [
        "Methane",
        "Ethane",
        "Propane",
        "Isobutane",
        "N-butane",
        "N-pentane",
        "N-hexane",
        "N-heptane",
        "N-octane",
        "N-decane",
    ];
    let bonding = ["Water", "Methanol", "MEG"];
    for n in [3usize, 10] {
        for k in 0..=3usize {
            let names: Vec<&str> = bonding[..k].iter().chain(&inert[..n - k]).copied().collect();
            let m = cpa_sets::model(&names);
            let x = vec![1.0 / n as f64; n];
            if k == 0 {
                c.bench_function(&format!("cpa/{n}/srk of the engine"), |b| {
                    b.iter(|| {
                        m.srk()
                            .eval(black_box(320.0), black_box(5e6), black_box(&x), RootChoice::MinGibbs)
                            .expect("eval")
                    });
                });
            }
            c.bench_function(&format!("cpa/{n}/{k} associating"), |b| {
                b.iter(|| {
                    m.eval(black_box(320.0), black_box(5e6), black_box(&x), RootChoice::MinGibbs)
                        .expect("eval")
                });
            });
            c.bench_function(&format!("cpa/{n}/{k} associating, derivatives"), |b| {
                b.iter(|| {
                    m.eval_with_derivs(black_box(320.0), black_box(5e6), black_box(&x), RootChoice::MinGibbs)
                        .expect("eval_with_derivs")
                });
            });
        }
    }
}

/// Task K2 (D183): Lee-Kesler-Plocker against Peng-Robinson on the same hydrocarbons, one ln phi of a gas, of a liquid
/// and of the stabler of both below the pseudo-critical temperature.
fn bench_lkp(c: &mut Criterion) {
    for names in [
        vec!["Methane", "Propane", "N-hexane"],
        vec![
            "Methane",
            "Ethane",
            "Propane",
            "Isobutane",
            "N-butane",
            "Isopentane",
            "N-pentane",
            "N-hexane",
            "N-heptane",
            "N-octane",
        ],
    ] {
        let n = names.len();
        let set = ComponentSet::from_names(Database::builtin(), &names).expect("database compounds");
        let lkp = LkpEos::from_set(&set).expect("lkp");
        let pr = CubicEos::from_set(&set, EosFamily::PengRobinson).expect("eos");
        let x = vec![1.0 / n as f64; n];
        for (name, model) in [("lkp", &lkp as &dyn ThermoModel), ("pr", &pr)] {
            for (root, side) in [
                (RootChoice::Vapour, "vapour"),
                (RootChoice::Liquid, "liquid"),
                (RootChoice::MinGibbs, "stable"),
            ] {
                c.bench_function(&format!("ln phi/{name}/{n}/{side}"), |b| {
                    b.iter(|| {
                        model
                            .eval(black_box(300.0), black_box(1e6), black_box(&x), root)
                            .expect("eval")
                    });
                });
            }
            c.bench_function(&format!("ln phi and derivatives/{name}/{n}/stable"), |b| {
                b.iter(|| {
                    model
                        .eval_with_derivs(black_box(300.0), black_box(1e6), black_box(&x), RootChoice::MinGibbs)
                        .expect("eval")
                });
            });
        }
    }
}

criterion_group!(benches, bench, bench_cpa, bench_lkp);
criterion_main!(benches);
