//! Task K3 (D184): the time of GERG-2008 against Peng-Robinson on the same feeds, for the owner's decision on task D189.
//! Not a check: run on an idle computer with
//! `cargo test --release -p fs-flash --test gerg_speed -- --ignored --nocapture`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods,
    reason = "a measurement of time, not a calculation"
)]

#[path = "../../thermo/tests/gerg_set/mod.rs"]
mod gerg_set;

use fs_flash::{FlashOptions, SaturationOptions, flash_pt, saturation_points};
use fs_thermo::{RootChoice, ThermoModel};
use gerg_set::{NAMES, gerg, peng_robinson};
use std::hint::black_box;
use std::time::Instant;

/// The shortest of 9 batches, in microseconds a call; each batch takes about `ms` milliseconds.
fn time(ms: f64, mut f: impl FnMut()) -> f64 {
    let start = Instant::now();
    let mut calls = 0u32;
    while start.elapsed().as_secs_f64() < 0.3e-3 * ms || calls < 1 {
        f();
        calls += 1;
    }
    let batch = ((0.001 * ms) / (start.elapsed().as_secs_f64() / f64::from(calls)))
        .ceil()
        .max(1.0) as u32;
    (0..9)
        .map(|_| {
            let start = Instant::now();
            for _ in 0..batch {
                f();
            }
            1e6 * start.elapsed().as_secs_f64() / f64::from(batch)
        })
        .fold(f64::INFINITY, f64::min)
}

/// A feed that falls geometrically in the order given.
fn feed(names: &[&str], ratio: f64) -> Vec<f64> {
    let raw: Vec<f64> = (0..names.len()).map(|k| ratio.powf(k as f64)).collect();
    let sum: f64 = raw.iter().sum();
    raw.iter().map(|v| v / sum).collect()
}

fn row(what: &str, ms: f64, models: &[&dyn ThermoModel; 2], f: impl Fn(&dyn ThermoModel)) {
    let [g, p] = models.map(|m| time(ms, || f(m)));
    println!("{what}: GERG {g:.2} us, Peng-Robinson {p:.2} us, {:.1} times", g / p);
}

#[test]
#[ignore = "measures time; run by hand on an idle computer"]
fn speed() {
    let three = ["Methane", "Propane", "N-hexane"];
    let ten = [
        "Methane",
        "Ethane",
        "Propane",
        "Nitrogen",
        "Carbon dioxide",
        "Isobutane",
        "N-butane",
        "Isopentane",
        "N-pentane",
        "N-hexane",
    ];
    // All but water.
    let twenty: Vec<&str> = ten
        .iter()
        .copied()
        .chain(NAMES.iter().copied().filter(|n| *n != "Water" && !ten.contains(n)))
        .collect();
    assert_eq!(twenty.len(), 20);
    let all: Vec<&str> = twenty.iter().copied().chain(["Water"]).collect();
    for names in [&three[..], &ten, &all] {
        let x = feed(names, 0.7);
        let (g, p) = (gerg(names), peng_robinson(names));
        let m: [&dyn ThermoModel; 2] = [&g, &p];
        for (t, p, what) in [(300.0, 5e6, "gas or dense"), (220.0, 3e6, "two roots or liquid")] {
            let e = g.eval(t, p, &x, RootChoice::MinGibbs).unwrap();
            println!(
                "{} compounds, {t} K, {p} Pa: {} roots, Z {:.3}",
                names.len(),
                e.n_roots,
                e.z
            );
            row(&format!("  ln phi, {what}"), 4.0, &m, |m| {
                black_box(m.eval(black_box(t), p, &x, RootChoice::MinGibbs).unwrap());
            });
            row("  ln phi with derivatives", 4.0, &m, |m| {
                black_box(m.eval_with_derivs(black_box(t), p, &x, RootChoice::MinGibbs).unwrap());
            });
        }
    }
    for names in [&three[..], &ten, &twenty] {
        let x = feed(names, 0.7);
        let (g, p) = (gerg(names), peng_robinson(names));
        let m: [&dyn ThermoModel; 2] = [&g, &p];
        for (t, p) in [(300.0, 3e6), (450.0, 3e6)] {
            let n = flash_pt(&g, t, p, &x, &FlashOptions::default()).unwrap().phases.len();
            row(
                &format!("PT flash, {} compounds, {t} K, {p} Pa, {n} phases", names.len()),
                20.0,
                &m,
                |m| {
                    black_box(flash_pt(m, black_box(t), p, &x, &FlashOptions::default()).unwrap());
                },
            );
        }
    }
    for names in [&ten[..], &twenty] {
        let x = feed(names, 0.7);
        let (g, p) = (gerg(names), peng_robinson(names));
        let m: [&dyn ThermoModel; 2] = [&g, &p];
        let o = SaturationOptions::default();
        for m in m {
            let s = saturation_points(m, 300.0, 3e6, &x, &o);
            for (n, r) in [
                ("bubble T", s.bubble_t),
                ("dew T", s.dew_t),
                ("bubble P", s.bubble_p),
                ("dew P", s.dew_p),
            ] {
                match r {
                    Ok(r) => println!(
                        "  {n}: {:.2} K, {:.0} Pa, {:?}",
                        r.primary.t, r.primary.p, r.primary.route
                    ),
                    Err(e) => println!("  {n}: {}", e.to_string().chars().take(90).collect::<String>()),
                }
            }
        }
        row(
            &format!("four bubble and dew points, {} compounds", names.len()),
            100.0,
            &m,
            |m| {
                black_box(saturation_points(m, black_box(300.0), 3e6, &x, &o));
            },
        );
    }
}
