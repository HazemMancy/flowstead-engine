//! Task K1 (D182): the CPA kernel against the original papers and the coordinator's independent program. Limits were
//! fixed before the first run.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::needless_range_loop,
    clippy::type_complexity,
    reason = "test file"
)]

mod cpa_sets;

use cpa_sets::{binary, compound, model};
use fs_numerics::math;
use fs_thermo::cpa::{CpaCompound, CpaEos, CrossRule, Physical, Scheme};
use fs_thermo::{EosFamily, RootChoice};

/// Vapour pressure (Pa) and liquid volume of a pure compound.
fn saturation(m: &CpaEos, t: f64, guess: f64) -> (f64, f64) {
    let mut p = guess;
    for _ in 0..200 {
        let l = m.eval(t, p, &[1.0], RootChoice::Liquid).unwrap();
        let v = m.eval(t, p, &[1.0], RootChoice::Vapour).unwrap();
        let d = l.ln_phi[0] - v.ln_phi[0];
        p *= math::exp(d);
        if d.abs() < 1e-11 {
            return (p, l.v);
        }
    }
    panic!("saturation of a pure compound at {t} K");
}

/// Derawi et al. 2003, Table 5: average deviation of vapour pressure (limit 0.5 points from the printed one) and of
/// the saturated liquid density (0.3), against the correlations of the paper's own Table 2, over its Tr range.
///
/// **Fault of the print (D185): the vapour pressure of propylene glycol.** Its column contradicts itself: the printed
/// constants over the printed Tr range, 0.44 to 0.77, give 1.89 % (2.3 at most within their rounding), not 4.78, while
/// the printed density follows. Which entry is wrong is not known: over Tr 0.40 to 0.72 both printed deviations would
/// follow (4.75 and 1.54), but ranges enough were tried for that to be chance. The limit is unchanged, the row stays
/// failed.
#[test]
fn derawi_2003_table_5() {
    // A..E of ln P (Pa), then A..D of rho (mol/dm3); Tr range; printed deviations.
    let table: [(&str, [f64; 5], [f64; 4], (f64, f64), (f64, f64)); 4] = [
        (
            "MEG",
            [84.09, -10411.0, -8.1976, 1.6536e-18, 6.0],
            [1.315, 0.25125, 720.0, 0.21868],
            (0.40, 0.90),
            (0.90, 1.58),
        ),
        (
            "PG",
            [212.8, -15420.0, -28.109, 2.1564e-5, 2.0],
            [1.0923, 0.26106, 626.0, 0.20459],
            (0.44, 0.77),
            (4.78, 1.50),
        ),
        (
            "DEG",
            [142.45, -15050.0, -16.318, 5.9506e-18, 6.0],
            [0.83692, 0.26112, 744.6, 0.2422],
            (0.49, 0.86),
            (1.77, 1.58),
        ),
        (
            "TEG",
            [152.48, -16449.0, -17.67, 6.4481e-18, 6.0],
            [0.59672, 0.26217, 769.5, 0.24631],
            (0.49, 0.82),
            (3.04, 1.61),
        ),
    ];
    let deviations = |m: &CpaEos, a: [f64; 5], d: [f64; 4], lo: f64, hi: f64| {
        let n = ((hi - lo) * 100.0_f64).round() as usize;
        let (mut ep, mut er) = (0.0, 0.0);
        for k in 0..=n {
            let t = d[2] * (lo + 0.01 * k as f64);
            let ps = math::exp(a[0] + a[1] / t + a[2] * math::ln(t) + a[3] * math::pow(t, a[4]));
            let rho = 1e3 * d[0] / math::pow(d[1], 1.0 + math::pow(1.0 - t / d[2], d[3]));
            let (p, v) = saturation(m, t, ps);
            ep += 100.0 * (p / ps - 1.0).abs() / (n + 1) as f64;
            // The deviation of the volume, 1 / (rho v) of the density: the same to 0.03 points.
            er += 100.0 * (v * rho - 1.0).abs() / (n + 1) as f64;
        }
        (ep, er)
    };
    let mut failed = Vec::new();
    for (name, a, d, (lo, hi), (dp, dr)) in table {
        let (ep, er) = deviations(&model(&[name]), a, d, lo, hi);
        let ok = ((ep - dp).abs() <= 0.5, (er - dr).abs() <= 0.3);
        println!(
            "Table 5 {name}: dP {ep:.2} (printed {dp}, {}), drho {er:.2} (printed {dr}, {})",
            ok.0, ok.1
        );
        if !ok.0 {
            failed.push(format!("{name} dP"));
        }
        if !ok.1 {
            failed.push(format!("{name} drho"));
        }
    }
    assert_eq!(failed, ["PG dP"], "the fault of the print, and no other");

    // The proof: every corner of the rounding of the printed constants of propylene glycol.
    let (_, a, d, (lo, hi), (dp, _)) = table[1];
    let mut worst = 0.0_f64;
    for corner in 0..32 {
        let half = |k: usize, h: f64| if (corner >> k) & 1 == 1 { h } else { -h };
        let mut c = compound("PG");
        if let Physical::Fitted { a0, b, c1, .. } = &mut c.physical {
            *a0 += half(0, 5e-5);
            *b += half(1, 5e-8);
            *c1 += half(2, 5e-5);
        }
        if let Scheme::FourC(bond) = &mut c.scheme {
            bond.energy += half(3, 0.5);
            bond.beta += half(4, 5e-5);
        }
        worst = worst.max(deviations(&CpaEos::new(&[c], &[]).unwrap(), a, d, lo, hi).0);
    }
    println!("Table 5 PG: at most {worst:.2} % within the rounding of its constants");
    let other = deviations(&model(&["PG"]), a, d, 0.40, 0.72);
    println!(
        "Table 5 PG over Tr 0.40 to 0.72: dP {:.2}, drho {:.2}",
        other.0, other.1
    );
    assert!(worst < 2.3 && worst < 0.5 * dp);
}

/// Derawi et al. 2003, Table 6: heptane at infinite dilution in glycols at 60 C, limit 5 %.
#[test]
fn derawi_2003_table_6() {
    for (glycol, printed) in [("MEG", 922.0), ("DEG", 123.0), ("TEG", 69.0)] {
        let m = model(&["n-heptane, fitted", glycol]);
        let l = |x: [f64; 2]| m.eval(333.15, 1e5, &x, RootChoice::Liquid).unwrap().ln_phi[0];
        let g = math::exp(l([0.0, 1.0]) - l([1.0, 0.0]));
        println!("Table 6 heptane in {glycol}: {g:.1} (printed {printed})");
        assert!((g / printed - 1.0).abs() < 0.05);
    }
}

fn literature(file: &str) -> String {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../validation/literature/water-pairs/");
    std::fs::read_to_string(format!("{dir}{file}")).unwrap()
}

/// Herskowitz and Gottlieb 1984: (T, x_water, a_water), 24 points at 297.60 K and 16 at 332.60 K.
fn herskowitz() -> Vec<(f64, f64, f64)> {
    literature("herskowitz1984_teg_water_isopiestic.csv")
        .lines()
        .filter_map(|l| {
            // The system name is quoted and holds a comma; the numbers follow it.
            let f: Vec<&str> = l.strip_prefix('"')?.split_once("\",")?.1.split(',').collect();
            Some((f[0].parse().ok()?, f[1].parse().ok()?, f[5].parse().ok()?))
        })
        .collect()
}

/// Bubble pressure (Pa) and vapour at T of the liquid `x`.
fn bubble(m: &CpaEos, t: f64, x: [f64; 2], guess: f64) -> (f64, [f64; 2]) {
    let (mut p, mut y) = (guess, x);
    for _ in 0..500 {
        let l = m.eval(t, p, &x, RootChoice::Liquid).unwrap();
        let v = m.eval(t, p, &y, RootChoice::Vapour).unwrap();
        let k = |i: usize| x[i] * math::exp(l.ln_phi[i] - v.ln_phi[i]);
        let s = k(0) + k(1);
        y = [k(0) / s, k(1) / s];
        p *= s;
        if (s - 1.0).abs() < 1e-11 {
            return (p, y);
        }
    }
    panic!("bubble point at {t} K, {x:?}");
}

/// Derawi, Kontogeorgis, Michelsen and Stenby, Ind. Eng. Chem. Res. 42 (2003) 1470, Tables 3 and 4, where the measured
/// points are in the repository: average error of the bubble pressure (limit 0.5 points from the printed one for a
/// fitted k, 5 % of it for k = 0) and of the vapour (0.1 in 100 dy). TEG: the paper made pressures of the measured
/// water activities; here a_w times the saturation pressure of the steam tables.
///
/// **Fault of the print (D185): the rows of TEG at 297.60 K.** The paper's sums lack one measured point, x_water 0.3269
/// with a_w 0.2210 (one of two at that composition), and are still divided by 24. With that one assumption all thirteen
/// rows of the two tables at this temperature (all rules, and SRK) agree within 0.3 points, where they were up to 41
/// off; the thirteen at 332.60 K agree within 0.2 with no assumption. The four rows the kernel can compute are checked here
/// both ways. The limits are unchanged and the three rows over them stay failed.
#[test]
fn derawi_2003_glycol_water() {
    let mut points: Vec<(&str, f64, f64, f64, f64)> = herskowitz()
        .iter()
        .map(|(t, x, a)| ("TEG", *t, *x, a * fs_thermo::if97::psat(*t), f64::NAN))
        .collect();
    for l in literature("kurihara1995_alcohol_water_isothermal.csv").lines() {
        let f: Vec<&str> = l.split(',').collect();
        if f[0] == "methanol / water" {
            let q: Vec<f64> = f[1..5].iter().map(|v| v.parse().unwrap()).collect();
            points.push(("Methanol", q[0], 1.0 - q[2], 1e3 * q[1], 1.0 - q[3]));
        }
    }
    let (cr1, er, no) = (CrossRule::Cr1, CrossRule::Elliott, f64::NAN);
    // The modified Elliott rule of Table 4, with its e.
    let mer = |e: f64| CrossRule::ElliottModified { e };
    // Points, T, rule, k, printed dP (%), printed 100 dy.
    let rows = [
        ("Methanol", 18, 333.15, cr1, -0.055, 0.57, 0.78),
        ("Methanol", 18, 333.15, cr1, 0.0, 7.66, 2.09),
        ("Methanol", 18, 333.15, er, -0.088, 0.72, 0.33),
        ("Methanol", 18, 333.15, er, 0.0, 13.65, 3.01),
        ("TEG", 24, 297.6, cr1, -0.211, 5.62, no),
        ("TEG", 24, 297.6, cr1, 0.0, 70.25, no),
        ("TEG", 16, 332.6, cr1, -0.201, 3.77, no),
        ("TEG", 16, 332.6, cr1, 0.0, 53.56, no),
        ("TEG", 24, 297.6, er, -0.372, 13.64, no),
        ("TEG", 24, 297.6, er, 0.0, 170.03, no),
        ("TEG", 16, 332.6, er, -0.337, 10.35, no),
        ("TEG", 16, 332.6, er, 0.0, 106.39, no),
        ("Methanol", 18, 333.15, mer(-0.043), -0.068, 0.24, 0.57),
        ("TEG", 24, 297.6, mer(-0.420), -0.258, 4.15, no),
        ("TEG", 16, 332.6, mer(-0.443), -0.238, 3.15, no),
    ];
    let mut failed = Vec::new();
    for (name, np, t, rule, k, dp, dy) in rows {
        let m = binary(["Water", name], k, rule);
        let (mut n, mut ep, mut ey, mut lost) = (0, 0.0, 0.0, 0.0);
        for (_, tq, x, p, y) in points.iter().filter(|q| q.0 == name && (q.1 - t).abs() < 0.05) {
            let (pc, yc) = bubble(&m, *tq, [*x, 1.0 - x], *p);
            n += 1;
            ep += 100.0 * (pc / p - 1.0).abs();
            if name == "TEG" && *tq < 300.0 && *x == 0.3269 && (p / fs_thermo::if97::psat(*tq) - 0.2210).abs() < 1e-9 {
                lost += 100.0 * (pc / p - 1.0).abs();
            }
            ey += 100.0 * (yc[0] - y).abs();
        }
        let (ep, ey) = (ep / f64::from(n), ey / f64::from(n));
        let limit = if k == 0.0 { 0.05 * dp } else { 0.5 };
        let ok = (ep - dp).abs() <= limit && (dy.is_nan() || (ey - dy).abs() <= 0.1);
        println!("{name} {t} K {rule:?} k {k}: dP {ep:.2} ({dp}), 100 dy {ey:.2} ({dy}), n {n} ({np}), {ok}");
        if !ok {
            failed.push(format!("{name} {t} {rule:?} {k}"));
        }
        if name == "TEG" && t < 300.0 {
            let without = ep - lost / f64::from(n);
            println!("    with the lost point: dP {without:.2} ({dp})");
            assert!(
                lost > 0.0 && (without - dp).abs() <= 0.3,
                "{rule:?} {k}: {without} against {dp}"
            );
        }
    }
    let recorded = ["TEG 297.6 Cr1 0", "TEG 297.6 Elliott -0.372", "TEG 297.6 Elliott 0"];
    assert_eq!(failed, recorded, "the faults of the print, and no other");
}

/// Kontogeorgis et al., Ind. Eng. Chem. Res. 45 (2006) 4855, Table A1: monomer Tc (K), Pc (bar) and m from a0, b, c1
/// and Tc of Table 4 through Eq. A.3, here the constants the kernel gives its SRK part. Limit: the printed value lies
/// inside what the rounding of the printed inputs, and its own, allow. Water and methanol: the digits of 1999.
///
/// **Fault of the print (D185): pentanol.** Table 4 prints its b cut off, 0.0974 for 0.09745(5), as it does methanol's
/// (0.0309 for 0.030978). Solved backwards, the three values of Table A1 give each b to six digits: the a0 and c1 they
/// give for pentanol are the printed ones, and with that b all three values are met. Table 4 is not cut off throughout:
/// ethanol (0.049081) and octanol (0.148450) are rounded up. The row with the printed b stays failed.
#[test]
fn kontogeorgis_2006_table_a1() {
    const Q: [f64; 3] = [5e-5; 3];
    const W: [f64; 3] = [5e-7, 5e-5, 5e-6];
    // b, a0, c1; half a unit of their last digits; Tc; the printed three.
    let rows: [(&str, [f64; 3], [f64; 3], f64, [f64; 3]); 14] = [
        (
            "water",
            [0.014515, 1.2277, 0.67359],
            W,
            647.29,
            [303.17, 150.459, 0.38016],
        ),
        (
            "methanol",
            [0.030978, 4.0531, 0.43102],
            W,
            512.64,
            [363.75, 84.587, 0.33997],
        ),
        (
            "ethanol",
            [0.0491, 8.6716, 0.7369],
            Q,
            513.92,
            [463.34, 68.005, 0.67459],
        ),
        (
            "propanol",
            [0.0641, 11.9102, 0.9171],
            Q,
            536.78,
            [490.26, 55.070, 0.84223],
        ),
        (
            "2-propanol",
            [0.0641, 10.6019, 0.9468],
            Q,
            508.30,
            [449.76, 50.544, 0.84323],
        ),
        (
            "butanol",
            [0.0797, 15.6949, 0.9784],
            Q,
            563.05,
            [518.61, 46.874, 0.90340],
        ),
        (
            "pentanol",
            [0.0974, 22.7576, 0.9358],
            Q,
            586.15,
            [577.32, 42.674, 0.92220],
        ),
        (
            "octanol",
            [0.1485, 41.5822, 1.1486],
            Q,
            652.50,
            [666.35, 32.335, 1.17497],
        ),
        ("MEG", [0.0514, 10.8190, 0.6744], Q, 720.0, [584.11, 81.862, 0.56931]),
        ("DEG", [0.0921, 26.4080, 0.7991], Q, 744.6, [718.69, 56.213, 0.77422]),
        ("TEG", [0.1321, 39.1260, 1.1692], Q, 769.5, [747.04, 40.737, 1.13254]),
        ("PG", [0.0675, 13.8360, 0.9372], Q, 626.0, [555.47, 59.280, 0.83731]),
        (
            "methylamine",
            [0.0361, 5.4886, 0.6044],
            Q,
            430.05,
            [391.47, 78.116, 0.56108],
        ),
        (
            "ethylamine",
            [0.0531, 9.0567, 0.7382],
            Q,
            456.15,
            [432.23, 58.637, 0.70476],
        ),
    ];
    let monomer = |[b, a0, c1]: [f64; 3], tc: f64| {
        let physical = Physical::Fitted {
            a0: 0.1 * a0,
            b: 1e-3 * b,
            c1,
            tc,
        };
        let c = CpaCompound {
            physical,
            ..compound("Methane")
        };
        assert_eq!(c.scheme, Scheme::Inert);
        let k = CpaEos::new(&[c], &[]).unwrap().srk().constants(0);
        [k.tc, k.pc / 1e5, EosFamily::Srk.m(k.omega)]
    };
    let check = |x: [f64; 3], half: [f64; 3], tc: f64, printed: [f64; 3]| {
        let at = monomer(x, tc);
        let (mut lo, mut hi) = (at, at);
        for corner in 0..8 {
            let mut y = x;
            for k in 0..3 {
                y[k] += if (corner >> k) & 1 == 1 { half[k] } else { -half[k] };
            }
            let v = monomer(y, tc);
            for k in 0..3 {
                lo[k] = lo[k].min(v[k]);
                hi[k] = hi[k].max(v[k]);
            }
        }
        let own = [5e-3, 5e-4, 5e-6];
        // The paper's Omega_a and Omega_b have five digits: 5e-6 relative at most.
        let ok = (0..3)
            .all(|k| printed[k] >= (lo[k] - own[k]) * (1.0 - 5e-6) && printed[k] <= (hi[k] + own[k]) * (1.0 + 5e-6));
        (at, ok)
    };
    let mut failed = Vec::new();
    for (name, x, half, tc, printed) in rows {
        let (at, ok) = check(x, half, tc, printed);
        println!(
            "Table A1 {name}: {:.2} {:.3} {:.5} (printed {printed:?}), {ok}",
            at[0], at[1], at[2]
        );
        if !ok {
            failed.push(name);
        }
    }
    assert_eq!(failed, ["pentanol"], "the fault of the print, and no other");

    // b = 0.08664 R Tc / Pc of Table A1 (L/mol), and how Table 4 prints it.
    let b_of = |name: &str| {
        let p = rows.iter().find(|r| r.0 == name).unwrap().4;
        0.08664 * 0.083_144_6 * p[0] / p[1]
    };
    for (name, print, cut) in [
        ("methanol", 0.0309, true),
        ("pentanol", 0.0974, true),
        ("ethanol", 0.0491, false),
        ("octanol", 0.1485, false),
    ] {
        let b = b_of(name);
        println!("Table 4 {name}: b {b:.6} printed {print}, cut off: {cut}");
        // The rounding of Table A1 moves b by 4e-6 at most.
        let (lo, hi) = if cut { (5e-5, 1e-4) } else { (-5e-5, 0.0) };
        assert!(b - print > lo - 4e-6 && b - print < hi + 4e-6);
        assert!(!cut || b - print > 5e-5 - 4e-6);
    }
    let (_, x, half, tc, printed) = rows[6];
    let (at, ok) = check([b_of("pentanol"), x[1], x[2]], [2e-6, half[1], half[2]], tc, printed);
    println!("Table A1 pentanol with that b: {at:.5?}");
    assert!(ok);
}

/// Water activity in a mixture at 1 atm: fugacity over that of pure liquid water.
fn activity(m: &CpaEos, t: f64, x: f64) -> f64 {
    let l = |x: [f64; 2]| m.eval(t, 101_325.0, &x, RootChoice::Liquid).unwrap().ln_phi[0];
    x * math::exp(l([x, 1.0 - x]) - l([1.0, 0.0]))
}

fn mean(v: impl Iterator<Item = f64>) -> f64 {
    let v: Vec<f64> = v.collect();
    v.iter().sum::<f64>() / v.len() as f64
}

/// The coordinator's independent program (only F coded, numerical derivatives), with its inputs: the thesis's water.
/// Judged to one unit of its last digit. The values with the first-hand water are printed beside, not judged.
const WATERS: [&str; 2] = ["Water, thesis", "Water"];

/// TEG + water, k -0.211, CR-1: average errors of 6.1 and 3.5 % on the water activity of Herskowitz and Gottlieb 1984
/// at 298 and 333 K, and 32.4 and 40.7 % (all low) at infinite dilution.
#[test]
fn coordinator_teg_water() {
    // Activity coefficients of water at infinite dilution, Parrish et al. 1986 and Bestani and Shing 1989, read from a
    // figure of Gironi et al. (D180): T in K, gamma.
    let parrish = [
        (300.0, 0.551),
        (312.3, 0.580),
        (323.9, 0.591),
        (333.7, 0.621),
        (343.8, 0.631),
        (355.9, 0.641),
        (365.0, 0.671),
        (377.8, 0.692),
    ];
    let bestani = [
        (322.9, 0.668),
        (327.9, 0.672),
        (333.0, 0.686),
        (338.0, 0.698),
        (343.1, 0.714),
        (348.1, 0.728),
        (353.2, 0.735),
        (357.9, 0.748),
        (363.0, 0.759),
        (368.0, 0.774),
        (373.1, 0.779),
        (378.1, 0.808),
        (383.1, 0.829),
    ];
    let data = herskowitz();
    for water in WATERS {
        let m = model(&[water, "TEG"]);
        let error = |cold: bool| {
            let q = data.iter().filter(|q| (q.0 < 315.0) == cold);
            100.0 * mean(q.map(|(t, x, a)| (activity(&m, *t, *x) / a - 1.0).abs()))
        };
        let low = |v: &[(f64, f64)]| 100.0 * mean(v.iter().map(|(t, g)| 1.0 - activity(&m, *t, 1e-4) / 1e-4 / g));
        let got = [error(true), error(false), low(&parrish), low(&bestani)];
        println!("{water} + TEG: a_w and infinite dilution {got:.2?} (coordinator 6.1, 3.5, 32.4, 40.7)");
        for (g, c) in got.iter().zip([6.1, 3.5, 32.4, 40.7]) {
            assert!(water == "Water" || (g - c).abs() <= 0.1, "{g} against {c}");
        }
    }
}

/// MEG + water, k -0.1155, Elliott: the mean absolute error of the water activity is 0.0124 at 298.15 K (measured:
/// Marcolli and Peter, Atmos. Chem. Phys. 5 (2005) 1545).
#[test]
fn coordinator_meg_water() {
    let data = [
        (0.0557, 0.048),
        (0.1104, 0.097),
        (0.1789, 0.152),
        (0.2997, 0.258),
        (0.3956, 0.354),
        (0.4680, 0.427),
        (0.5530, 0.511),
        (0.6300, 0.593),
        (0.6991, 0.665),
        (0.7580, 0.737),
        (0.8078, 0.790),
        (0.8600, 0.845),
        (0.9140, 0.915),
        (0.9610, 0.969),
    ];
    for water in WATERS {
        let m = model(&[water, "MEG"]);
        let e = mean(data.iter().map(|(x, a)| (activity(&m, 298.15, *x) - a).abs()));
        println!("{water} + MEG: a_w {e:.5} (coordinator 0.0124)");
        assert!(water == "Water" || (e - 0.0124).abs() <= 1e-4);
    }
}

/// Carbon dioxide in water at 323.15 K and 100 bar: x is 0.0204.
#[test]
fn coordinator_co2_water() {
    let (t, p) = (323.15, 1e7);
    for water in WATERS {
        let m = model(&[water, "Carbon dioxide"]);
        let (mut x, mut y) = (0.01, 0.01);
        for _ in 0..200 {
            let l = m.eval(t, p, &[1.0 - x, x], RootChoice::Liquid).unwrap();
            let v = m.eval(t, p, &[y, 1.0 - y], RootChoice::Vapour).unwrap();
            let kc = math::exp(l.ln_phi[1] - v.ln_phi[1]);
            let kw = math::exp(l.ln_phi[0] - v.ln_phi[0]);
            let new = (1.0 - kw) / (kc - kw);
            y = kw * (1.0 - new);
            let done = (new - x).abs() < 1e-13;
            x = new;
            if done {
                break;
            }
        }
        println!("{water} + CO2: x {x:.5} (coordinator 0.0204), water in the gas {y:.5}");
        assert!(water == "Water" || (x - 0.0204).abs() <= 1e-4);
    }
}
