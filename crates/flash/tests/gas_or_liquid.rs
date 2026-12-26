//! D231: the name of a dense fluid by ln phi at T and P alone, for a model without F(T, V, n), against the present way.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, reason = "test file")]

#[path = "../../thermo/tests/cpa_sets/mod.rs"]
mod cpa_sets;

use fs_components::{ComponentSet, Database};
use fs_flash::{
    DenseFluid, EnvelopeOptions, Expansion, FlashError, FlashOptions, SaturationOptions, StabilityOptions,
    critical_points, critical_temperature_below, dense_fluid, expansion, expansion_at_pressure, flash_pt, flash_t_vf,
    is_undecided_warning, name_phase, phase_envelope, stability, stream_props,
};
use fs_numerics::{DenseMatrix, consts::R, math};
use fs_thermo::lkp::{LkpEos, Side};
use fs_thermo::{
    Critical, CubicEos, CubicPackage, EosFamily, Helmholtz, PhaseDerivs, PhaseEval, PhaseLabel, PressureEval, Residual,
    RootChoice, ThermoError, ThermoModel,
};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

const G: RootChoice = RootChoice::MinGibbs;

/// A model with its Helmholtz energy, its pressure at a volume and its label taken away.
struct NoF<'a>(&'a dyn ThermoModel);

const REFUSED: ThermoError = ThermoError::InvalidInput {
    what: "request: this test model has no F(T, V, n)",
    value: 0.0,
};

impl ThermoModel for NoF<'_> {
    fn n_components(&self) -> usize {
        self.0.n_components()
    }
    fn critical(&self, i: usize) -> Critical {
        self.0.critical(i)
    }
    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        self.0.eval(t, p, x, root)
    }
    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        self.0.eval_with_derivs(t, p, x, root)
    }
    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        self.0.residual(t, p, x, root)
    }
    fn pressure(&self, _: f64, _: f64, _: &[f64]) -> Result<PressureEval, ThermoError> {
        Err(REFUSED)
    }
    fn helmholtz(&self, _: f64, _: f64, _: &[f64]) -> Result<Helmholtz, ThermoError> {
        Err(REFUSED)
    }
    fn covolume(&self, x: &[f64]) -> f64 {
        self.0.covolume(x)
    }
    /// By the roots; with one root there is nothing to tell by.
    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        if self.0.eval(t, p, x, root)?.n_roots == 1 {
            return Err(REFUSED);
        }
        self.0.label(t, p, x, root)
    }
}

/// 30 mixtures, mole parts of: N2, CO2, H2S, H2, C1, C2, C3, nC4, nC5, nC6, nC7, nC8, nC10, nC12, nC16.
const NAMES: [&str; 15] = [
    "Nitrogen",
    "Carbon dioxide",
    "Hydrogen sulfide",
    "Hydrogen",
    "Methane",
    "Ethane",
    "Propane",
    "N-butane",
    "N-pentane",
    "N-hexane",
    "N-heptane",
    "N-octane",
    "N-decane",
    "N-dodecane",
    "N-hexadecane",
];
#[rustfmt::skip]
const MIXTURES: [(&str, [f64; 15]); 30] = [
    ("natural gas 1",  [1.0, 1.0, 0.0, 0.0, 95.0, 2.5, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("natural gas 2",  [2.0, 1.0, 0.0, 0.0, 88.0, 6.0, 2.0, 0.7, 0.3, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("natural gas 3",  [0.5, 3.0, 1.0, 0.0, 80.0, 9.0, 4.0, 1.5, 0.7, 0.3, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("natural gas 4",  [10.0, 0.5, 0.0, 0.0, 82.0, 5.0, 1.5, 0.6, 0.2, 0.1, 0.1, 0.0, 0.0, 0.0, 0.0]),
    ("natural gas 5",  [0.0, 0.0, 0.0, 0.0, 90.0, 7.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("sour gas",       [1.0, 10.0, 20.0, 0.0, 62.0, 4.0, 2.0, 0.6, 0.3, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("rich gas",       [0.0, 1.0, 0.0, 0.0, 70.0, 12.0, 8.0, 5.0, 3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("condensate 1",   [0.5, 2.0, 0.0, 0.0, 74.0, 8.0, 4.0, 3.0, 2.0, 1.5, 2.0, 1.5, 1.0, 0.5, 0.0]),
    ("condensate 2",   [0.2, 1.0, 0.0, 0.0, 68.0, 9.0, 6.0, 4.0, 2.5, 2.0, 2.5, 2.0, 1.5, 0.8, 0.5]),
    ("condensate 3",   [1.0, 5.0, 2.0, 0.0, 77.0, 6.0, 3.0, 2.0, 1.0, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5]),
    ("condensate 4",   [0.0, 0.0, 0.0, 0.0, 85.0, 5.0, 2.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0]),
    ("condensate 5",   [0.3, 0.7, 0.0, 0.0, 60.0, 10.0, 8.0, 6.0, 4.0, 3.0, 3.0, 2.0, 2.0, 1.0, 0.0]),
    ("CO2 rich 1",     [0.0, 95.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("CO2 rich 2",     [4.0, 90.0, 1.0, 1.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("CO2 rich 3",     [1.0, 80.0, 0.0, 0.0, 14.0, 3.0, 1.0, 0.6, 0.4, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("CO2 rich 4",     [0.0, 70.0, 0.0, 0.0, 15.0, 3.0, 3.0, 2.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0]),
    ("CO2 rich 5",     [0.0, 98.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("H2 rich 1",      [0.0, 0.0, 0.0, 90.0, 8.0, 1.5, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("H2 rich 2",      [5.0, 5.0, 0.0, 75.0, 12.0, 2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("H2 rich 3",      [0.0, 0.0, 3.0, 60.0, 20.0, 8.0, 5.0, 3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("H2 rich 4",      [25.0, 0.0, 0.0, 74.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("oil, volatile 1",[0.5, 1.5, 0.0, 0.0, 55.0, 8.0, 6.0, 5.0, 4.0, 3.0, 4.0, 4.0, 4.0, 3.0, 2.0]),
    ("oil, volatile 2",[0.2, 0.8, 0.0, 0.0, 48.0, 9.0, 7.0, 6.0, 5.0, 4.0, 5.0, 5.0, 5.0, 3.0, 2.0]),
    ("live oil 1",     [0.3, 1.0, 0.0, 0.0, 38.0, 7.0, 6.0, 5.0, 5.0, 5.0, 7.0, 7.0, 8.0, 6.0, 5.0]),
    ("live oil 2",     [0.5, 0.2, 0.0, 0.0, 30.0, 3.0, 3.0, 3.0, 3.0, 4.0, 8.0, 10.0, 12.0, 12.0, 11.0]),
    ("live oil 3",     [0.0, 20.0, 2.0, 0.0, 25.0, 4.0, 4.0, 4.0, 4.0, 4.0, 6.0, 7.0, 8.0, 7.0, 5.0]),
    ("dead oil 1",     [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 3.0, 6.0, 10.0, 18.0, 20.0, 18.0, 14.0, 10.0]),
    ("dead oil 2",     [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 20.0, 18.0, 18.0]),
    ("LPG",            [0.0, 0.0, 0.0, 0.0, 0.5, 3.0, 60.0, 35.0, 1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
    ("gasoline",       [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 10.0, 25.0, 28.0, 20.0, 15.0, 0.0, 0.0, 0.0]),
];

/// The compounds present, and their mole fractions.
fn present(parts: &[f64; 15]) -> (Vec<&'static str>, Vec<f64>) {
    let sum: f64 = parts.iter().sum();
    (0..15)
        .filter(|&i| parts[i] > 0.0)
        .map(|i| (NAMES[i], parts[i] / sum))
        .unzip()
}

#[derive(Default)]
struct Tally {
    states: usize,
    unstable: usize,
    asked: usize,
    /// The expansion ends otherwise; the name is another; only the reason for the same name is.
    expansion: Vec<String>,
    name: Vec<String>,
    reason: Vec<String>,
    /// The mole-fraction average of the critical temperatures alone would name it otherwise; of these, those farther than
    /// 1 % from the critical temperature.
    by_average: [usize; 2],
}

/// From 0.4 to 2 times the critical temperature, close together near it.
fn temperatures(tc: f64) -> Vec<f64> {
    let near = [0.0011, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1];
    let mut t: Vec<f64> = near.iter().flat_map(|d| [1.0 - d, 1.0 + d]).collect();
    t.extend([0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 1.15, 1.2, 1.3, 1.4, 1.6, 2.0]);
    t.iter().map(|r| r * tc).collect()
}

/// Every `every`th state of one mixture, 20 to 1200 bar.
fn compare(name: &str, m: &CubicEos, z: &[f64], every: usize, out: &mut Tally) {
    let average: f64 = (0..z.len()).map(|i| z[i] * m.critical(i).tc).sum();
    let tc = critical_points(m, z).unwrap().last().map_or(average, |c| c.t);
    let states = temperatures(tc).into_iter().flat_map(|t| (0..22).map(move |k| (t, k)));
    for (t, k) in states.step_by(every) {
        let p = 2e6 * math::pow(60.0, f64::from(k) / 21.0);
        let e = m.eval(t, p, z, G).unwrap();
        let hidden = NoF(m);
        out.states += 1;
        let by_v = expansion(m, z, t, e.v).unwrap();
        let by_p = expansion_at_pressure(&hidden, z, t, p, G).unwrap();
        // One phase cannot be there: both must see it.
        if by_v == Expansion::Unstable || by_p == Expansion::Unstable {
            out.unstable += 1;
            assert_eq!(by_v, by_p, "{name} {t} {p}");
            continue;
        }
        out.asked += usize::from(m.label(t, p, z, G).unwrap() == PhaseLabel::Liquid);
        let a = name_phase(m, t, p, z, &e).unwrap();
        let b = name_phase(&hidden, t, p, z, &e).unwrap();
        let line = format!(
            "{name}, T/Tc {:.4}, {:.0} bar: {by_v:?}, {a:?}; new {by_p:?}, {b:?}",
            t / tc,
            p / 1e5
        );
        if (a == DenseFluid::Gas) != (t > average) && m.label(t, p, z, G).unwrap() == PhaseLabel::Liquid {
            out.by_average[0] += 1;
            out.by_average[1] += usize::from((t / tc - 1.0).abs() > 0.01);
        }
        if by_v != by_p {
            out.expansion.push(line.clone());
        }
        if (a == DenseFluid::Gas) != (b == DenseFluid::Gas) {
            out.name.push(line);
        } else if a != b {
            out.reason.push(line);
        }
    }
}

fn agreement(every: usize) -> Tally {
    let jobs: Vec<(usize, EosFamily)> = (0..30)
        .flat_map(|i| [(i, EosFamily::PengRobinson), (i, EosFamily::Srk)])
        .collect();
    let next = AtomicUsize::new(0);
    let parts = std::thread::scope(|s| {
        let threads: Vec<_> = (0..2)
            .map(|_| {
                s.spawn(|| {
                    let mut t = Tally::default();
                    while let Some(&(i, family)) = jobs.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let (names, z) = present(&MIXTURES[i].1);
                        let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
                        let m = CubicEos::from_set(&set, family).unwrap();
                        compare(&format!("{} {family:?}", MIXTURES[i].0), &m, &z, every, &mut t);
                    }
                    t
                })
            })
            .collect();
        threads.into_iter().map(|t| t.join().unwrap()).collect::<Vec<_>>()
    });
    let mut all = Tally::default();
    for t in parts {
        all.states += t.states;
        all.unstable += t.unstable;
        all.asked += t.asked;
        all.expansion.extend(t.expansion);
        all.name.extend(t.name);
        all.reason.extend(t.reason);
        all.by_average[0] += t.by_average[0];
        all.by_average[1] += t.by_average[1];
    }
    println!(
        "{} states, {} of them no phase, {} called a liquid by the phase identification parameter; other expansion {}, other \
         name {}, other reason {}",
        all.states,
        all.unstable,
        all.asked,
        all.expansion.len(),
        all.name.len(),
        all.reason.len()
    );
    println!(
        "the average critical temperature alone: {} other names, {} of them beyond 1 % from Tc",
        all.by_average[0], all.by_average[1]
    );
    for l in all.name.iter().chain(&all.reason).chain(&all.expansion) {
        println!("  {l}");
    }
    all
}

/// Every seventh state of [`every_state_agrees`].
#[test]
fn agrees_with_the_way_by_volume() {
    let t = agreement(7);
    assert!(t.states > 5000 && t.name.is_empty());
}

/// 30 mixtures with Peng-Robinson and SRK, 35,640 states. Run by hand, release build, 20 s.
#[test]
#[ignore = "long in a debug build"]
fn every_state_agrees() {
    let t = agreement(1);
    assert!(t.states - t.unstable > 20_000 && t.asked > 20_000);
    // D231: 0. The limit was 0.1 %.
    assert!(t.name.is_empty());
}

/// Random mixtures of 2 to 10 of twelve compounds, hydrogen to n-eicosane, each with a random weight over four decades, so that
/// traces of a heavy oil in a lean gas occur: there the limit of stability changes side below no pressure at all, which is
/// no critical point. Every state by both ways; what differs.
fn random_mixtures(mixtures: u64) -> (usize, [usize; 3], Vec<String>) {
    let all = [
        "Hydrogen",
        "Nitrogen",
        "Carbon dioxide",
        "Hydrogen sulfide",
        "Methane",
        "Ethane",
        "Propane",
        "N-butane",
        "N-hexane",
        "N-decane",
        "N-hexadecane",
        "N-eicosane",
    ];
    let run = |k: u64| {
        let mut seed = k;
        // SplitMix64.
        let mut random = || {
            seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            ((z ^ (z >> 31)) >> 11) as f64 / 9_007_199_254_740_992.0
        };
        let mut pool = all.to_vec();
        let n = 2 + (random() * 9.0) as usize;
        let names: Vec<&str> = (0..n)
            .map(|_| pool.remove((random() * pool.len() as f64) as usize))
            .collect();
        let mut z: Vec<f64> = (0..n).map(|_| math::pow(10.0, -4.0 * random())).collect();
        let sum: f64 = z.iter().sum();
        z.iter_mut().for_each(|x| *x /= sum);
        let family = if k.is_multiple_of(2) {
            EosFamily::PengRobinson
        } else {
            EosFamily::Srk
        };
        let m = CubicEos::from_set(&ComponentSet::from_names(Database::builtin(), &names).unwrap(), family).unwrap();
        let average: f64 = (0..n).map(|i| z[i] * m.critical(i).tc).sum();
        let (mut states, mut kinds, mut bad) = (0, [0; 3], Vec::new());
        for _ in 0..40 {
            let (t, p) = (average * (0.4 + 1.6 * random()), 3e6 * math::pow(40.0, random()));
            let Ok(e) = m.eval(t, p, &z, G) else { continue };
            let a = name_phase(&m, t, p, &z, &e).unwrap();
            let b = name_phase(&NoF(&m), t, p, &z, &e).unwrap();
            if b == DenseFluid::Unstable {
                // No phase: the way by volume sees it too.
                assert_eq!(expansion(&m, &z, t, e.v), Ok(Expansion::Unstable), "{k} {t} {p}");
                continue;
            }
            states += 1;
            kinds[match a {
                DenseFluid::Gas => 0,
                DenseFluid::Liquid | DenseFluid::Unstable => 1,
                _ => 2,
            }] += 1;
            if (a == DenseFluid::Gas) != (b == DenseFluid::Gas) {
                bad.push(format!(
                    "{k} {family:?} {names:?} {z:?} {t} K ({:.3} of the average) {p} Pa: {a:?}, new {b:?}",
                    t / average
                ));
            }
        }
        (states, kinds, bad)
    };
    let mut all = (0, [0; 3], Vec::new());
    let next = std::sync::atomic::AtomicU64::new(0);
    std::thread::scope(|s| {
        let threads: Vec<_> = (0..2)
            .map(|_| {
                s.spawn(|| {
                    let mut out = Vec::new();
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        if k >= mixtures {
                            return out;
                        }
                        out.push(run(k));
                    }
                })
            })
            .collect();
        for (states, kinds, bad) in threads.into_iter().flat_map(|t| t.join().unwrap()) {
            all.0 += states;
            (0..3).for_each(|i| all.1[i] += kinds[i]);
            all.2.extend(bad);
        }
    });
    println!(
        "{} states; gas, liquid, no critical point {:?}; other name {}",
        all.0,
        all.1,
        all.2.len()
    );
    for l in &all.2 {
        println!("  R {l}");
    }
    all
}

/// The first 100 of [`many_random_mixtures`].
#[test]
fn some_random_mixtures() {
    let (states, _, bad) = random_mixtures(100);
    assert!(states > 3000 && bad.is_empty());
}

#[test]
#[ignore = "long in a debug build"]
fn many_random_mixtures() {
    let (states, _, bad) = random_mixtures(2000);
    assert!(states > 20_000 && bad.len() * 1000 <= states);
}

fn lkp(names: &[&str]) -> Option<LkpEos> {
    LkpEos::from_set(&ComponentSet::from_names(Database::builtin(), names).unwrap()).ok()
}

/// Every pure compound of Lee-Kesler-Plocker, 0.02 to 9 times Pc, down to 0.05 % from Tc: above it a gas, below it what the
/// root of lower Gibbs energy is.
#[test]
fn lkp_pure_compounds() {
    let (mut compounds, mut states, mut bad) = (0, 0, Vec::new());
    for c in Database::builtin().compounds() {
        let Some(m) = lkp(&[&c.name]) else { continue };
        compounds += 1;
        // The constants of hydrogen and helium move with temperature.
        let mut own = m.critical(0);
        for _ in 0..200 {
            own = m.pseudo_critical(own.tc, &[1.0]);
        }
        for r in [
            0.5, 0.7, 0.9, 0.98, 0.99, 0.995, 0.998, 0.999, 0.9995, 1.0005, 1.001, 1.002, 1.01, 1.1, 1.5,
        ] {
            for k in 0..30 {
                let (t, p) = (r * own.tc, own.pc * 0.02 * math::pow(450.0, f64::from(k) / 29.0));
                let e = m.eval(t, p, &[1.0], G).unwrap();
                let gas = r > 1.0 || m.sides(t, p, &[1.0], G).unwrap().used == Side::Vapour;
                let want = if gas { DenseFluid::Gas } else { DenseFluid::Liquid };
                states += 1;
                let name = name_phase(&m, t, p, &[1.0], &e);
                if name != Ok(want) {
                    bad.push(format!("{} T/Tc {r} P/Pc {}: {name:?}", c.name, p / own.pc));
                }
            }
        }
    }
    println!("{compounds} compounds, {states} states, wrong {bad:?}");
    assert!(compounds > 40 && bad.is_empty());
}

/// Lee-Kesler-Plocker mixtures: the phase that boils on its own bubble curve is a liquid, the one that condenses on its dew
/// curve is a gas. The curve and its critical point (where all K are 1) come from the envelope tracer, which knows
/// nothing of the expansion. Points that split into two liquids are no phase and are left out, by the stability test.
#[test]
fn lkp_mixtures_on_their_own_curves() {
    let (mut mixtures, mut all) = (0, [0usize; 2]);
    // Wrong names if the pseudo-critical temperature alone decided.
    let mut by_pseudo_critical = 0;
    let mut bad = Vec::new();
    for (name, parts) in &MIXTURES {
        let (names, z) = present(parts);
        let Some(m) = lkp(&names) else { continue };
        let Ok(line) = phase_envelope(
            &m,
            &z,
            1.0,
            &EnvelopeOptions {
                max_phases: 2,
                ..EnvelopeOptions::default()
            },
        ) else {
            continue;
        };
        let Some(c) = line.critical.first() else { continue };
        let (mut count, mut left_out, mut closest) = ([0usize; 2], 0, 1.0f64);
        // The points of the tracer, and three between each two of them on the same side of the critical point.
        let mut states: Vec<(f64, f64, bool)> = Vec::new();
        for w in line.points.windows(2) {
            if w[0].past_critical != w[1].past_critical {
                continue;
            }
            states.extend([0.0, 0.25, 0.5, 0.75].map(|u| {
                let t = w[0].t + u * (w[1].t - w[0].t);
                let p = math::exp((1.0 - u) * math::ln(w[0].p) + u * math::ln(w[1].p));
                (t, p, w[0].past_critical)
            }));
        }
        for (t, on, bubble) in states {
            for factor in [0.3, 0.7, 0.95, 0.9999, 1.0001, 1.05, 1.5, 3.0] {
                let p = on * factor;
                // Above the critical temperature a gas on both sides of the split; below it a gas under the dew curve and
                // a liquid over the bubble curve.
                let liquid = bubble && t < c.t;
                if t < c.t && (factor > 1.0) != bubble {
                    continue;
                }
                let e = m.eval(t, p, &z, G).unwrap();
                // A trial phase may meet the gap of the model beside its pseudo-critical point: then the state stays in.
                if stability(&m, t, p, &z, &StabilityOptions::default()).is_ok_and(|s| !s.is_stable()) {
                    left_out += 1;
                    continue;
                }
                count[usize::from(liquid)] += 1;
                closest = closest.min((t / c.t - 1.0).abs());
                by_pseudo_critical += usize::from(liquid == (t > m.pseudo_critical(t, &z).tc));
                let got = name_phase(&m, t, p, &z, &e);
                if got != Ok(if liquid { DenseFluid::Liquid } else { DenseFluid::Gas }) {
                    bad.push(format!("{name} T/Tc {:.4} {p} Pa: {got:?}", t / c.t));
                }
            }
        }
        println!(
            "{name}: Tc {:.2} K, {} gas and {} liquid states, closest {:.2} % from Tc, {left_out} left out",
            c.t,
            count[0],
            count[1],
            100.0 * closest
        );
        mixtures += 1;
        all[0] += count[0];
        all[1] += count[1];
    }
    println!(
        "{mixtures} mixtures, {all:?} states, wrong {bad:#?}; by the pseudo-critical temperature {by_pseudo_critical}"
    );
    assert!(mixtures >= 10 && bad.is_empty());
}

/// Every answer over the range of Lee-Kesler-Plocker (0.4 to 3 times the pseudo-critical temperature, up to 9 times the
/// pressure), counted. What is no name must say so: no phase, no critical point, or the model's own error.
#[test]
fn lkp_whole_range() {
    let mut count = std::collections::BTreeMap::<String, usize>::new();
    for (name, parts) in &MIXTURES {
        let (names, z) = present(parts);
        let Some(m) = lkp(&names) else { continue };
        for i in 0..40 {
            let own = m.pseudo_critical(300.0, &z);
            let t = own.tc * 0.4 * math::pow(7.5, f64::from(i) / 39.0);
            for k in 0..20 {
                let p = own.pc * 0.05 * math::pow(180.0, f64::from(k) / 19.0);
                let Ok(e) = m.eval(t, p, &z, G) else {
                    *count.entry("the model has no volume".into()).or_default() += 1;
                    continue;
                };
                let got = name_phase(&m, t, p, &z, &e);
                // From 1.45 times the pseudo-critical temperature nothing is a liquid (hydrogen may drop one: no phase).
                assert!(i < 25 || got != Ok(DenseFluid::Liquid), "{name} {t} K {p} Pa: {got:?}");
                *count.entry(format!("{got:?}")).or_default() += 1;
            }
        }
    }
    println!("{count:#?}");
    assert!(count.keys().all(|k| !k.starts_with("Err")));
}

#[test]
fn lkp_plain_states() {
    let gas = present(&MIXTURES[1].1);
    let oil = present(&MIXTURES[26].1);
    for ((names, z), t, p, want) in [
        (&gas, 300.0, 3e7, DenseFluid::Gas),
        (&gas, 300.0, 1e5, DenseFluid::Gas),
        (&gas, 130.0, 3e7, DenseFluid::Liquid),
        (&oil, 300.0, 1e6, DenseFluid::Liquid),
        (&oil, 300.0, 3e7, DenseFluid::Liquid),
        (&oil, 800.0, 1e7, DenseFluid::Gas),
    ] {
        let m = lkp(names).unwrap();
        let e = m.eval(t, p, z, G).unwrap();
        assert_eq!(name_phase(&m, t, p, z, &e), Ok(want), "{t} K {p} Pa");
    }
    // A flash that asks for the name: the dew point beside the critical point, where the gas is dense.
    let (names, z) = present(&MIXTURES[6].1);
    let m = lkp(&names).unwrap();
    let line = phase_envelope(
        &m,
        &z,
        1.0,
        &EnvelopeOptions {
            max_phases: 2,
            ..EnvelopeOptions::default()
        },
    )
    .unwrap();
    let c = line.critical[0];
    let q = line
        .points
        .iter()
        .find(|q| q.t > 1.01 * c.t && q.p > 0.8 * c.p)
        .unwrap();
    let r = flash_t_vf(&m, q.t, 1.0, &z, &SaturationOptions::default()).unwrap();
    assert!(
        std::iter::once(&r.primary)
            .chain(&r.others)
            .any(|s| (s.p / q.p - 1.0).abs() < 1e-6),
        "{r:?}"
    );
}

/// CPA has F(T, V, n): the way by volume names its liquids and gases, and the way by pressure agrees.
#[test]
fn cpa_liquids_and_gases() {
    let water: &[&str] = &["Water"];
    let mut n = 0;
    for (names, feeds) in [
        (water, vec![vec![1.0]]),
        (
            &["Methanol", "Water"],
            [0.1, 0.5, 0.9].iter().map(|x| vec![*x, 1.0 - x]).collect(),
        ),
        (
            &["TEG", "Water"],
            [0.1, 0.5, 0.9].iter().map(|x| vec![*x, 1.0 - x]).collect(),
        ),
    ] {
        let m = cpa_sets::model(names);
        for x in &feeds {
            for (t, p, want) in [
                (280.0, 1e5, DenseFluid::Liquid),
                (300.0, 1e5, DenseFluid::Liquid),
                (300.0, 1e7, DenseFluid::Liquid),
                (330.0, 1e6, DenseFluid::Liquid),
                (400.0, 1e7, DenseFluid::Liquid),
                (400.0, 1e8, DenseFluid::Liquid),
                (450.0, 1e7, DenseFluid::Liquid),
                (450.0, 10.0, DenseFluid::Gas),
                (600.0, 1e5, DenseFluid::Gas),
                (900.0, 1e5, DenseFluid::Gas),
                (900.0, 5e7, DenseFluid::Gas),
            ] {
                let e = m.eval(t, p, x, G).unwrap();
                assert_eq!(name_phase(&m, t, p, x, &e), Ok(want), "{names:?} {x:?} {t} K {p} Pa");
                assert_eq!(
                    name_phase(&NoF(&m), t, p, x, &e),
                    Ok(want),
                    "without F: {names:?} {x:?} {t} K {p} Pa"
                );
                n += 1;
            }
        }
    }
    println!("{n} states");
}

/// A model that works down to a pressure and above a molar volume only up to a limit.
struct Fails<'a> {
    good: &'a CubicEos,
    /// Factor on the critical temperatures it reports of its compounds.
    tc: f64,
    from_p: f64,
    to_v: f64,
}

const BROKEN: ThermoError = ThermoError::InvalidInput {
    what: "answer: the broken test model",
    value: 0.0,
};

impl ThermoModel for Fails<'_> {
    fn n_components(&self) -> usize {
        self.good.n_components()
    }
    fn critical(&self, i: usize) -> Critical {
        let c = ThermoModel::critical(self.good, i);
        Critical {
            tc: c.tc * self.tc,
            ..c
        }
    }
    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        if p < self.from_p {
            Err(BROKEN)
        } else {
            self.good.eval(t, p, x, root)
        }
    }
    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        if p < self.from_p {
            Err(BROKEN)
        } else {
            self.good.eval_with_derivs(t, p, x, root)
        }
    }
    fn residual(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<Residual, ThermoError> {
        Err(BROKEN)
    }
    fn pressure(&self, _: f64, _: f64, _: &[f64]) -> Result<PressureEval, ThermoError> {
        Err(BROKEN)
    }
    fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        if v > self.to_v {
            Err(BROKEN)
        } else {
            self.good.helmholtz(t, v, n)
        }
    }
    fn covolume(&self, x: &[f64]) -> f64 {
        ThermoModel::covolume(self.good, x)
    }
    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        if p < self.from_p {
            Err(BROKEN)
        } else {
            ThermoModel::label(self.good, t, p, x, root)
        }
    }
}

/// A model that fails gives an error with the state and its own words, never a name: at the state, and on the way.
#[test]
fn a_failing_model_gives_no_name() {
    let (names, z) = present(&MIXTURES[1].1);
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let good = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    for (t, p) in [(300.0, 3e7), (150.0, 3e7), (120.0, 5e6)] {
        let e = good.eval(t, p, &z, G).unwrap();
        for (from_p, to_v) in [(f64::INFINITY, 0.0), (0.9 * p, 0.0), (0.0, 1.2 * e.v)] {
            let m = Fails {
                good: &good,
                tc: 1.0,
                from_p,
                to_v,
            };
            let got = name_phase(&m, t, p, &z, &e);
            let Err(FlashError::Refused { reason }) = &got else {
                panic!("{t} {p} {from_p} {to_v}: {got:?}")
            };
            assert!(
                reason.contains(&format!("{t} K")) && reason.contains("the broken test model"),
                "{reason}"
            );
        }
        // Asked by volume, a model without F says so too.
        assert!(dense_fluid(&NoF(&good), &z, t, e.v).is_err());
    }
}

/// Fails for every composition but its own, or inside a gap of pressures; no F(T, V, n).
struct Patchy<'a> {
    good: NoF<'a>,
    only: Option<&'a [f64]>,
    gap: (f64, f64),
}

impl ThermoModel for Patchy<'_> {
    fn n_components(&self) -> usize {
        self.good.n_components()
    }
    fn critical(&self, i: usize) -> Critical {
        self.good.critical(i)
    }
    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        Ok(self.eval_with_derivs(t, p, x, root)?.0)
    }
    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        let other = |z: &[f64]| z.iter().zip(x).any(|(z, x)| (z - x).abs() > 1e-12);
        if (p > self.gap.0 && p < self.gap.1) || self.only.is_some_and(other) {
            return Err(BROKEN);
        }
        self.good.eval_with_derivs(t, p, x, root)
    }
    fn residual(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<Residual, ThermoError> {
        Err(BROKEN)
    }
    fn pressure(&self, _: f64, _: f64, _: &[f64]) -> Result<PressureEval, ThermoError> {
        Err(BROKEN)
    }
    fn helmholtz(&self, _: f64, _: f64, _: &[f64]) -> Result<Helmholtz, ThermoError> {
        Err(BROKEN)
    }
    fn covolume(&self, x: &[f64]) -> f64 {
        self.good.covolume(x)
    }
    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        self.good.label(t, p, x, root)
    }
}

/// A gap of 0.5 % in pressure, wider than that of Lee-Kesler-Plocker, changes no name; one of a factor 2.5 on the way is an error, and
/// so is a model that fails only when asked which way the fluid splits.
#[test]
fn a_model_with_gaps() {
    let (names, z) = present(&MIXTURES[6].1);
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let good = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let tc = critical_points(&good, &z).unwrap().last().unwrap().t;
    for (r, want) in [
        (0.95, DenseFluid::Liquid),
        (1.05, DenseFluid::Gas),
        (1.5, DenseFluid::Gas),
    ] {
        let (t, p) = (r * tc, 4e7);
        let e = good.eval(t, p, &z, G).unwrap();
        let name = |only, gap| {
            let m = Patchy {
                good: NoF(&good),
                only,
                gap,
            };
            name_phase(&m, t, p, &z, &e)
        };
        assert_eq!(name(None, (0.0, 0.0)), Ok(want));
        for low in [1.5e7, 2e7, 3e7, 3.9e7] {
            assert_eq!(name(None, (low, 1.005 * low)), Ok(want), "{r} {low}");
        }
        assert!(name(None, (1.4e7, 3.5e7)).is_err());
        // At 1.5 times Tc nothing splits, so no other composition is asked.
        let alone = name(Some(&z), (0.0, 0.0));
        assert_eq!(alone.is_err(), r < 1.2, "{alone:?}");
    }
}

/// A flash and a stream go on where the search fails, with a warning that says why; a cubic model keeps the name it had, a
/// liquid. Cold helium: the search for its critical temperature starts below its covolume there.
#[test]
fn a_stream_warns_where_the_name_is_undecided() {
    let set = ComponentSet::from_names(Database::builtin(), &["Helium"]).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let pkg = CubicPackage::new(set, eos, fs_thermo::ideal::Basis::default());
    let warned = |t: f64| {
        let r = flash_pt(&pkg.eos, t, 3e5, &[1.0], &FlashOptions::default()).unwrap();
        let s = stream_props(&pkg, &r).unwrap();
        let warnings: Vec<String> = s.notes.iter().filter(|n| is_undecided_warning(n)).cloned().collect();
        (s.phases[0].label, warnings)
    };
    let (label, warnings) = warned(5.076);
    assert_eq!((label, warnings.len()), (PhaseLabel::Liquid, 1), "{warnings:?}");
    assert_eq!(
        warnings[0],
        "gas or liquid could not be decided for the phase at 5.08 K, 3 bar: the equation of state gives no answer at a state \
         needed to find its critical temperature. It is counted as a liquid (D231)"
    );
    assert_eq!(warned(4.6), (PhaseLabel::Liquid, Vec::new()));
    assert_eq!(warned(5.3), (PhaseLabel::Vapour, Vec::new()));
}

/// One compound with a critical isotherm flatter than a cubic's, as GERG-2008's: with x = v_c / v,
/// (dP / d rho) / (R T) = 1 - (Tc / T) (1 - (x - 1)^4), so the limit of stability lies at x = 1 +- (1 - T / Tc)^(1/4),
/// 18 % from v_c at 0.1 % below Tc. `named` is the critical temperature it reports of itself.
struct Flat {
    named: f64,
}

const FLAT_TC: f64 = 190.0;
const FLAT_VC: f64 = 1e-4;

impl ThermoModel for Flat {
    fn n_components(&self) -> usize {
        1
    }
    fn critical(&self, _: usize) -> Critical {
        Critical {
            tc: self.named,
            pc: 4.6e6,
            omega: 0.0,
        }
    }
    fn eval(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<PhaseEval, ThermoError> {
        Err(BROKEN)
    }
    fn eval_with_derivs(
        &self,
        _: f64,
        _: f64,
        _: &[f64],
        _: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        Err(BROKEN)
    }
    fn residual(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<Residual, ThermoError> {
        Err(BROKEN)
    }
    fn pressure(&self, t: f64, v: f64, _: &[f64]) -> Result<PressureEval, ThermoError> {
        let x = FLAT_VC / v;
        let p = R * t / FLAT_VC * (x - FLAT_TC / t * (x - ((x - 1.0) * math::pow(x - 1.0, 4.0) + 1.0) / 5.0));
        Ok(PressureEval {
            p,
            dp_dv: f64::NAN,
            dp_dt: f64::NAN,
            dp_dn: vec![f64::NAN],
        })
    }
    /// Only what the limit of stability needs.
    fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        let x = n[0] * FLAT_VC / v;
        let mut f_nn = DenseMatrix::zeros(1);
        f_nn[(0, 0)] = -FLAT_TC / t * (1.0 - math::pow((x - 1.0) * (x - 1.0), 2.0)) / n[0];
        Ok(Helmholtz {
            f: f64::NAN,
            f_t: f64::NAN,
            f_v: f64::NAN,
            f_n: vec![f64::NAN],
            f_tt: f64::NAN,
            f_tv: f64::NAN,
            f_vv: f64::NAN,
            f_nt: vec![f64::NAN],
            f_nv: vec![f64::NAN],
            f_nn,
        })
    }
    fn covolume(&self, _: &[f64]) -> f64 {
        0.4 * FLAT_VC
    }
    fn label(&self, _: f64, _: f64, _: &[f64], _: RootChoice) -> Result<PhaseLabel, ThermoError> {
        Ok(PhaseLabel::Liquid)
    }
}

/// D184 found that the critical temperature of such a model was not found, and a dense gas below the average critical
/// temperature was named a liquid.
#[test]
fn a_flat_critical_isotherm() {
    let m = Flat { named: 1.05 * FLAT_TC };
    let tc = critical_temperature_below(&m, &[1.0], 1.02 * FLAT_TC).unwrap().unwrap();
    assert!((tc / FLAT_TC - 1.0).abs() < 1e-6, "{tc}");
    let dense = 0.6 * FLAT_VC;
    for (r, want) in [
        (0.9, DenseFluid::Liquid),
        (0.999, DenseFluid::Liquid),
        (1.001, DenseFluid::Gas),
        (1.02, DenseFluid::Gas),
        (1.1, DenseFluid::Gas),
    ] {
        assert_eq!(dense_fluid(&m, &[1.0], r * FLAT_TC, dense), Ok(want), "{r}");
    }
}

/// The upper dew point of a rich gas, with a model without F(T, V, n) that has no answer below 60 bar, so that the name of the gas
/// cannot be decided. Above the average critical temperature the solution is reported, with its warning, once. With critical
/// temperatures reported 1.5 times too high the average calls it a liquid: the solution is not reported, and leaves no warning.
#[test]
fn only_a_reported_solution_warns_and_once() {
    let (names, z) = present(&MIXTURES[6].1);
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let good = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let average: f64 = (0..z.len()).map(|i| z[i] * good.constants(i).tc).sum();
    let t = 1.35 * average;
    let o = SaturationOptions {
        range: Some((6.5e6, 2.0e7)),
        ..SaturationOptions::default()
    };
    let upper = flash_t_vf(&good, t, 1.0, &z, &SaturationOptions::default())
        .unwrap()
        .others[0]
        .p;
    let model = |tc: f64| Fails {
        good: &good,
        tc,
        from_p: 6e6,
        to_v: 0.0,
    };
    let r = flash_t_vf(&model(1.0), t, 1.0, &z, &o).unwrap();
    assert!((r.primary.p / upper - 1.0).abs() < 1e-6 && r.others.is_empty());
    assert_eq!(
        r.notes.iter().filter(|n| is_undecided_warning(n)).count(),
        1,
        "{:?}",
        r.notes
    );
    let refused = flash_t_vf(&model(1.5), t, 1.0, &z, &o).unwrap_err().to_string();
    assert!(refused.contains("is not reported"), "{refused}");
    assert!(!refused.contains("could not be decided"), "{refused}");
}

/// Time of a name, by hand in a release build. The limit: 5 times the way by volume, 10 compounds.
#[test]
#[ignore = "a measurement"]
#[allow(clippy::disallowed_methods, reason = "a measurement, no result depends on it")]
fn time_of_a_name() {
    let (names, z) = present(&MIXTURES[3].1);
    let mut names = names;
    let mut z = z;
    names.push("N-octane");
    z.push(0.001);
    let sum: f64 = z.iter().sum();
    z.iter_mut().for_each(|x| *x /= sum);
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let cubic = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    println!("{} compounds", names.len());
    let measure = |m: &dyn ThermoModel, z: &[f64], t: f64, p: f64| {
        let e = m.eval(t, p, z, G).unwrap();
        let clock = Instant::now();
        for _ in 0..200 {
            std::hint::black_box(name_phase(m, t, p, z, &e).unwrap());
        }
        clock.elapsed().as_secs_f64() / 200.0 * 1e6
    };
    let (lk_names, lk_z) = present(&MIXTURES[5].1);
    let lk = lkp(&lk_names).unwrap();
    for (t, p) in [
        (150.0, 1e7),
        (190.0, 1e7),
        (225.0, 2e7),
        (250.0, 3e7),
        (300.0, 3e7),
        (300.0, 6e7),
    ] {
        let (a, b) = (measure(&cubic, &z, t, p), measure(&NoF(&cubic), &z, t, p));
        println!(
            "{t} K {p:.0} Pa: by volume {a:.0} us, by pressure {b:.0} us, {:.1} times",
            b / a
        );
        println!(
            "   Lee-Kesler-Plocker, {} compounds: {:.0} us",
            lk_z.len(),
            measure(&lk, &lk_z, t, p)
        );
    }
}
