//! Task K3 (D184): the density search of GERG-2008 against an independent fine scan. The limits were fixed before the
//! first run.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, reason = "test file")]

mod gerg_set;

use fs_numerics::math;
use fs_thermo::RootChoice;
use fs_thermo::gerg::{GergEos, R_GERG};
use gerg_set::{NAMES, Random, gerg};

/// The 20 mixtures: (index in Table A5, mole fraction).
const MIXTURES: [&[(usize, f64)]; 20] = [
    &[(0, 0.85), (3, 0.07), (4, 0.03), (1, 0.02), (2, 0.03)],
    &[(0, 0.95), (3, 0.04), (4, 0.01)],
    &[(0, 0.6), (3, 0.15), (4, 0.1), (5, 0.05), (9, 0.05), (13, 0.05)],
    &[(4, 0.3), (5, 0.3), (6, 0.2), (7, 0.1), (8, 0.1)],
    &[(9, 0.25), (10, 0.25), (11, 0.25), (12, 0.15), (13, 0.1)],
    &[(0, 0.4), (13, 0.6)],
    &[(0, 0.7), (18, 0.2), (2, 0.1)],
    &[(2, 0.95), (1, 0.03), (15, 0.02)],
    &[(1, 0.78), (15, 0.21), (20, 0.01)],
    &[(14, 0.5), (0, 0.5)],
    &[(14, 0.9), (16, 0.1)],
    &[(19, 0.3), (1, 0.7)],
    &[(0, 0.5), (1, 0.5)],
    &[(3, 0.5), (10, 0.5)],
    &[(0, 0.9), (17, 0.1)],
    &[(2, 0.5), (17, 0.5)],
    &[(18, 0.6), (7, 0.4)],
    &[(0, 1.0)],
    &[(13, 1.0)],
    &[
        (0, 0.4),
        (1, 0.05),
        (2, 0.05),
        (3, 0.05),
        (4, 0.05),
        (5, 0.03),
        (6, 0.03),
        (7, 0.03),
        (8, 0.03),
        (9, 0.03),
        (10, 0.03),
        (11, 0.03),
        (12, 0.03),
        (13, 0.03),
        (14, 0.03),
        (15, 0.02),
        (16, 0.02),
        (17, 0.01),
        (18, 0.02),
        (19, 0.01),
        (20, 0.02),
    ],
];

/// P / (R T) and its slope at a density (mol/m3), from F alone.
fn curve(m: &GergEos, t: f64, rho: f64, x: &[f64]) -> (f64, f64) {
    let e = m.pressure(t, 1.0 / rho, x).unwrap();
    let rt = R_GERG * t;
    (e.p / rt, -e.dp_dv / (rho * rho) / rt)
}

/// The end of the branch from `from` in steps of `ratio` or `width`, whichever is smaller: the densities where dP/drho
/// first changes sign, refined by bisection.
fn scan(m: &GergEos, t: f64, x: &[f64], from: f64, to: f64, width: f64) -> Option<f64> {
    let up = to > from;
    let mut a = from;
    loop {
        let h = width.min(0.02 * a);
        let b = if up { a + h } else { a - h };
        if (up && b > to) || (!up && b < to) {
            return None;
        }
        if !(curve(m, t, b, x).1 > 0.0) {
            let (mut good, mut bad) = (a, b);
            for _ in 0..60 {
                let c = 0.5 * (good + bad);
                if curve(m, t, c, x).1 > 0.0 {
                    good = c;
                } else {
                    bad = c;
                }
            }
            return Some(good);
        }
        a = b;
    }
}

/// Every density (mol/m3) between the branches where P rises through `q` = P / (R T), by equal steps in delta.
fn between(m: &GergEos, t: f64, x: &[f64], q: f64, rho_r: f64, ends: (f64, f64)) -> Vec<f64> {
    let n = ((ends.1 - ends.0) / (0.002 * rho_r)).ceil().max(1.0);
    let mut found = Vec::new();
    let mut a = (ends.0, curve(m, t, ends.0, x).0);
    for k in 1..=n as usize {
        let rho = ends.0 + (ends.1 - ends.0) * k as f64 / n;
        let b = (rho, curve(m, t, rho, x).0);
        if a.1 < q && b.1 >= q {
            let (mut lo, mut hi) = (a.0, b.0);
            for _ in 0..50 {
                let c = 0.5 * (lo + hi);
                if curve(m, t, c, x).0 < q {
                    lo = c;
                } else {
                    hi = c;
                }
            }
            found.push(0.5 * (lo + hi));
        }
        a = b;
    }
    found
}

/// A state where neither outer branch has a root: the answer is the only root between them, else an error; always an error
/// below 0.9 of the reducing temperature (D184). True when there
/// is an answer.
fn check_middle(
    m: &GergEos,
    t: f64,
    p: f64,
    x: &[f64],
    rho_r: f64,
    ends: (Option<f64>, Option<f64>),
) -> Result<bool, String> {
    let answer = m.eval(t, p, x, RootChoice::MinGibbs);
    // A slope that never turns positive at the dense end: no liquid branch, so nothing counts.
    let dense = curve(m, t, 3.52 * rho_r, x).1 > 0.0;
    let found = match ends {
        (Some(a), Some(b)) if dense && t >= 0.9 * m.reducing(x).unwrap().1 => {
            between(m, t, x, p / (R_GERG * t), rho_r, (a, b))
        }
        _ => Vec::new(),
    };
    match (&answer, found.as_slice()) {
        (Ok(e), [rho]) => {
            let same = (1.0 / (e.v * rho) - 1.0).abs() < 1e-8;
            let l = m.eval(t, p, x, RootChoice::Liquid).unwrap().v.to_bits() == e.v.to_bits();
            if same && l && e.n_roots == 1 && m.between_branches(t, p, x).unwrap() {
                Ok(true)
            } else {
                Err(format!("{t} K {p} Pa: {} against {rho}", 1.0 / e.v))
            }
        }
        (Err(_), []) => Ok(false),
        (a, f) => Err(format!("{t} K {p} Pa: {:?}, scan {f:?}", a.is_ok())),
    }
}

/// 500 states of each mixture; the scan in delta is `WIDTH` wide.
const STATES: usize = 500;
const WIDTH: f64 = 0.004;
/// Isotherms near the reducing temperature besides, 20 states each; fewer in a debug build, which is 30 times slower.
const NEAR: usize = if cfg!(debug_assertions) { 5 } else { 25 };

fn mixture(k: usize) {
    let names: Vec<&str> = MIXTURES[k].iter().map(|c| NAMES[c.0]).collect();
    let sum: f64 = MIXTURES[k].iter().map(|c| c.1).sum();
    let x: Vec<f64> = MIXTURES[k].iter().map(|c| c.1 / sum).collect();
    let m = gerg(&names);
    let (rho_r, t_r) = m.reducing(&x).unwrap();
    let mut random = Random(1000 + k as u64);
    let (mut both, mut one, mut middle, mut none, mut skipped, mut wrong) = (0, 0, 0, 0, 0, Vec::new());
    // 25 isotherms with 20 pressures each: the scan of an isotherm is the costly part.
    // Then more near the reducing temperature, with pressures around the ends of the branches.
    for isotherm in 0..STATES / 20 + NEAR {
        let critical = isotherm >= STATES / 20;
        let t = if critical {
            t_r * random.within(0.85, 1.05)
        } else {
            random.within(60.0, 700.0)
        };
        let start = 1e-7 * rho_r;
        let gas_end = scan(&m, t, &x, start, 3.52 * rho_r, WIDTH * rho_r);
        let liquid_end = scan(&m, t, &x, 3.52 * rho_r, start, WIDTH * rho_r);
        let gas_top = gas_end.map(|d| curve(&m, t, d, &x).0);
        let liquid_bottom = liquid_end.map(|d| curve(&m, t, d, &x).0);
        for _ in 0..20 {
            let mut p = math::exp(random.within(math::ln(1e2), math::ln(7e7)));
            if critical && let (Some(a), Some(b)) = (liquid_bottom, gas_top) {
                let (lo, hi) = (a.min(b).max(1e-3 * b), a.max(b));
                p = R_GERG * t * random.within(lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo)).max(1e-6 * b);
            }
            let q = p / (R_GERG * t);
            // Within 1e-9 of a spinodal pressure the answer is rounding.
            let near = |s: Option<f64>| s.is_some_and(|s| (s / q - 1.0).abs() < 1e-9);
            if near(gas_top) || near(liquid_bottom) {
                skipped += 1;
                continue;
            }
            // What must be there: the gas root when P is below the gas branch's end (or it has none), the liquid root above
            // the liquid branch's.
            let gas = gas_top.is_none_or(|s| q < s);
            let liquid = liquid_end.is_some() && liquid_bottom.is_some_and(|s| q > s);
            let text = |what: &str| format!("mixture {k}, {t} K, {p} Pa: {what}");
            if !gas && !liquid {
                match check_middle(&m, t, p, &x, rho_r, (gas_end, liquid_end)) {
                    Ok(true) => middle += 1,
                    Ok(false) => none += 1,
                    Err(e) => wrong.push(text(&e)),
                }
                continue;
            }
            let v = m.eval(t, p, &x, RootChoice::Vapour);
            let l = m.eval(t, p, &x, RootChoice::Liquid);
            let (Ok(v), Ok(l)) = (v, l) else {
                wrong.push(text("no root"));
                continue;
            };
            if (v.n_roots == 3) != (gas && liquid) {
                wrong.push(text(&format!("{} roots, gas {gas}, liquid {liquid}", v.n_roots)));
                continue;
            }
            if v.n_roots == 3 {
                both += 1;
            } else {
                one += 1;
            }
            for (e, is_gas) in [(&v, gas), (&l, gas && !liquid)] {
                let rho = 1.0 / e.v;
                let (at, slope) = curve(&m, t, rho, &x);
                if (at / q - 1.0).abs() > 1e-9 * (1.0 + slope * rho / q) {
                    wrong.push(text("P not met"));
                }
                let outside = if is_gas {
                    gas_end.is_none_or(|d| rho <= d * (1.0 + 1e-9))
                } else {
                    liquid_end.is_none_or(|d| rho >= d * (1.0 - 1e-9))
                };
                if !(outside && slope > 0.0) {
                    wrong.push(text("inside the spinodals"));
                }
            }
        }
    }
    println!(
        "mixture {k}: {both} states with two roots, {one} with one, {middle} with one between the branches, {none} with none, {skipped} skipped, {} wrong",
        wrong.len()
    );
    assert!(wrong.is_empty(), "{:#?}", &wrong[..wrong.len().min(12)]);
}

/// The 710 states without a root on an outer branch among 200,000 of these mixtures (another random sequence): the 513 beside
/// the critical region have the one root the scan finds; the 197 of carbon dioxide + water below 83 K stay an error. A debug
/// build takes every eighth.
#[test]
fn between_the_branches() {
    let (mut answered, mut refused) = (0, 0);
    let mut last: Option<(usize, GergEos, Vec<f64>)> = None;
    let step = if cfg!(debug_assertions) { 8 } else { 1 };
    for line in include_str!("data/gerg-2008-between-branches.csv")
        .lines()
        .skip(1)
        .step_by(step)
    {
        let f: Vec<&str> = line.split(',').collect();
        let k: usize = f[0].parse().unwrap();
        let (t, p): (f64, f64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        if last.as_ref().is_none_or(|l| l.0 != k) {
            let names: Vec<&str> = MIXTURES[k].iter().map(|c| NAMES[c.0]).collect();
            let sum: f64 = MIXTURES[k].iter().map(|c| c.1).sum();
            last = Some((k, gerg(&names), MIXTURES[k].iter().map(|c| c.1 / sum).collect()));
        }
        let (_, m, x) = last.as_ref().unwrap();
        let rho_r = m.reducing(x).unwrap().0;
        let start = 1e-7 * rho_r;
        let ends = (
            scan(m, t, x, start, 3.52 * rho_r, WIDTH * rho_r),
            scan(m, t, x, 3.52 * rho_r, start, WIDTH * rho_r),
        );
        match check_middle(m, t, p, x, rho_r, ends) {
            Ok(true) if k != 15 => answered += 1,
            Ok(false) if k == 15 => refused += 1,
            other => panic!("mixture {k}: {other:?}"),
        }
    }
    println!("{answered} with the root between the branches, {refused} errors");
    assert!(step > 1 || (answered, refused) == (513, 197));
}

macro_rules! mixtures {
    ($($name:ident $k:expr),*) => { $(#[test] fn $name() { mixture($k); })* };
}
mixtures!(
    m00 0, m01 1, m02 2, m03 3, m04 4, m05 5, m06 6, m07 7, m08 8, m09 9, m10 10, m11 11, m12 12, m13 13, m14 14,
    m15 15, m16 16, m17 17, m18 18, m19 19
);
