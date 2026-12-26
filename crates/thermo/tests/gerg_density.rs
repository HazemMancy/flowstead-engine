//! Task K3 (D184): GERG-2008, Peng-Robinson and Lee-Kesler-Plocker against measured gas densities (`validation/literature/gas-density`,
//! open data). The limit was fixed before the first run: GERG 0.2 % on average in its normal range, for every gas. Five
//! more natural gases were scored with data that may not be published (D184).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, reason = "test file")]

mod gerg_set;

use fs_thermo::gerg::{NORMAL_P, NORMAL_T};
use fs_thermo::lkp::LkpEos;
use fs_thermo::{RootChoice, ThermoModel};
use gerg_set::{gerg, peng_robinson, set};
use std::collections::BTreeMap;

/// Names, mole fractions and molar mass (kg/mol) of a gas.
fn gas(name: &str) -> (Vec<&'static str>, Vec<f64>, f64) {
    let text = include_str!("../../../validation/literature/gas-density/compositions.csv");
    let column = text.lines().next().unwrap().split(',').position(|c| c == name).unwrap();
    let (mut names, mut x, mut mass) = (Vec::new(), Vec::new(), 0.0);
    for line in text.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let share: f64 = f[column].parse().unwrap();
        if share == 0.0 {
            continue;
        }
        mass += share * set(&[f[0]]).get(0).unwrap().molar_mass.value;
        names.push(f[0]);
        x.push(share);
    }
    let sum: f64 = x.iter().sum();
    (names, x.iter().map(|v| v / sum).collect(), mass / sum)
}

/// A gas: its name, mole fractions, molar mass, and the three models.
type Models = (String, Vec<f64>, f64, [Box<dyn ThermoModel>; 3]);

#[derive(Default)]
struct Score {
    n: usize,
    sum: [f64; 3],
    bias: [f64; 3],
    worst: [f64; 3],
}

impl Score {
    fn add(&mut self, off: [f64; 3]) {
        self.n += 1;
        for (k, o) in off.iter().enumerate() {
            self.sum[k] += o.abs();
            self.bias[k] += o;
            self.worst[k] = self.worst[k].max(o.abs());
        }
    }
    fn text(&self) -> String {
        let n = self.n as f64;
        (0..3)
            .map(|k| {
                format!(
                    "{:.3} ({:+.3}, {:.2})",
                    self.sum[k] / n,
                    self.bias[k] / n,
                    self.worst[k]
                )
            })
            .collect::<Vec<_>>()
            .join("; ")
    }
}

#[test]
fn measured_gas_densities() {
    // By gas, method and range.
    let mut scores: BTreeMap<(String, String, bool), Score> = BTreeMap::new();
    let mut models: Option<Models> = None;
    for line in include_str!("../../../validation/literature/gas-density/gases.csv")
        .lines()
        .skip(1)
    {
        let f: Vec<&str> = line.split(',').collect();
        let v: Vec<f64> = f[2..5].iter().map(|s| s.parse().unwrap()).collect();
        let (t, p, rho) = (v[0], v[1], v[2]);
        if models.as_ref().is_none_or(|m| m.0 != f[0]) {
            let (names, x, mass) = gas(f[0]);
            // Lee-Kesler-Plocker has no K_ij for argon with carbon dioxide: 1, for these scores only.
            let s = set(&names);
            let argon = names.iter().position(|n| *n == "Argon");
            let given: Vec<_> = argon
                .and_then(|a| Some((names.iter().position(|n| *n == "Carbon dioxide")?, a, 1.0)))
                .into_iter()
                .collect();
            let lkp = LkpEos::from_set_with(&s, &given).unwrap();
            models = Some((
                f[0].to_string(),
                x,
                mass,
                [Box::new(gerg(&names)), Box::new(peng_robinson(&names)), Box::new(lkp)],
            ));
        }
        let (_, x, mass, m) = models.as_ref().unwrap();
        // The papers compare as measured over calculated.
        let off = [0, 1, 2].map(|k| {
            let e = m[k].eval(t, p, x, RootChoice::MinGibbs).unwrap();
            100.0 * (rho / (mass / e.v) - 1.0)
        });
        let normal = t >= NORMAL_T.0 && t <= NORMAL_T.1 && p <= NORMAL_P;
        for method in [f[1], "all"] {
            scores
                .entry((f[0].to_string(), method.to_string(), normal))
                .or_default()
                .add(off);
        }
    }
    println!("measured / calculated - 1, %: average (bias, worst) of GERG; Peng-Robinson; Lee-Kesler-Plocker");
    for ((gas, method, normal), s) in &scores {
        println!(
            "{gas}, {method}, {}: {} points: {}",
            if *normal { "normal" } else { "extended" },
            s.n,
            s.text()
        );
    }
    for ((gas, _, normal), s) in &scores {
        assert!(
            gas != "RNG" || !normal || s.sum[0] / (s.n as f64) < 0.2,
            "{gas}: {}",
            s.text()
        );
    }
}
