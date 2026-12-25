//! Task K2 (D183): the Lee-Kesler-Plocker model against the printed tables of Lee and Kesler (1975), its own numerical
//! derivatives, a reference for natural gas and measured bubble points. The limits were fixed before the first run
//! (D181, D183); what fails is listed here by name and stays listed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    reason = "test file"
)]

use fs_components::{ComponentSet, Database};
use fs_numerics::{consts::R, math};
use fs_thermo::lkp::{
    FITTED, LkpConstants, LkpEos, LkpError, LkpPair, PairSource, Side, fitted, pair_k, reduced_terms,
};
use fs_thermo::{CubicEos, EosFamily, HydrocarbonKij, PhaseLabel, QuantumGas, RootChoice, ThermoModel, database_kij};

const V: RootChoice = RootChoice::Vapour;
const L: RootChoice = RootChoice::Liquid;
const G: RootChoice = RootChoice::MinGibbs;

fn set(names: &[&str]) -> ComponentSet {
    ComponentSet::from_names(Database::builtin(), names).unwrap()
}

fn lkp(names: &[&str]) -> LkpEos {
    LkpEos::from_set(&set(names)).unwrap()
}

// ---- L1: the printed tables -------------------------------------------------------------------------------------------

/// Tables 5 to 7 (the 240 values of D181) and rows Tr 0.30, 0.70, 1.30 and 2.00 of Tables 8 to 14 (420 values), typed
/// from the page images. Limit: one unit of the last printed digit.
#[test]
fn l1_printed_tables() {
    let mut count = [[0usize; 3]; 15];
    let mut failed = Vec::new();
    for line in include_str!("data/lee-kesler-1975-tables.csv").lines().skip(1) {
        let v: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
        let (table, tr, pr, printed, unit) = (v[0] as usize, v[1], v[2], v[3], v[4]);
        // The side of the simple fluid: vapour up to its vapour pressure by the paper's own Eq. 17. At Tr 0.7, Pr 0.1 that
        // is 0.100001, and the tables print the vapour.
        let ln_ps = 5.92714 - 6.09648 / tr - 1.28862 * math::ln(tr) + 0.169347 * tr * tr * tr * tr * tr * tr;
        let side = if tr < 1.0 && math::ln(pr) > ln_ps {
            Side::Liquid
        } else {
            Side::Vapour
        };
        let (q0, q1) = reduced_terms(tr, pr, side).unwrap();
        let ln10 = math::ln(10.0);
        let ours = match table {
            5 => q0[0],
            6 => q1[0],
            7 => -q0[1],
            8 => -q1[1],
            9 => -q0[2],
            10 => -q1[2],
            11 => q0[3] / ln10,
            12 => q1[3] / ln10,
            13 => q0[4],
            14 => q1[4],
            _ => panic!("{line}"),
        };
        let units = (ours - printed).abs() / unit;
        count[table][0] += 1;
        count[table][1] += usize::from(units <= 0.51);
        count[table][2] += usize::from(units <= 1.01);
        if units > 1.01 {
            println!("table {table}, Tr {tr}, Pr {pr}: printed {printed}, ours {ours:.5}");
            failed.push((table, tr, pr));
        }
    }
    for (t, c) in count.iter().enumerate().skip(5) {
        println!(
            "table {t}: {} values, {} rounded alike, {} within one unit",
            c[0], c[1], c[2]
        );
    }
    assert_eq!(count.iter().map(|c| c[0]).sum::<usize>(), 660);
    let known: Vec<(usize, f64, f64)> = L1_FAILED
        .iter()
        .flat_map(|(table, tr, prs)| prs.iter().map(move |pr| (*table, *tr, *pr)))
        .collect();
    assert_eq!(failed, known);
}

/// The 69 values that miss the limit: (table, Tr, Pr). Two are the critical point (D181). The other 67 are deviation terms
/// and heat capacities, 55 of them of the cold liquid at Tr 0.30, at most 0.9 % off. The printed tables contradict each
/// other there ([`l1_printed_tables_contradict_each_other`]); no error of one volume explains them (D183). Our
/// values of the other 12, at Tr 0.70 and 1.30, hold at 40 digits ([`l1_the_other_twelve_misses`]).
#[rustfmt::skip]
const L1_FAILED: &[(usize, f64, &[f64])] = &[
    (5, 1.0, &[1.0]),
    (7, 1.0, &[1.0]),
    (8, 0.3, &[0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0]),
    (8, 0.7, &[1.2, 1.5]),
    (10, 0.3, &[0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0]),
    (12, 0.3, &[0.05, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0]),
    (13, 0.3, &[0.01, 0.05, 0.1, 0.2, 1.5, 2.0, 3.0]),
    (13, 0.7, &[0.4]),
    (14, 0.3, &[0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 7.0]),
    (14, 0.7, &[0.4, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 7.0]),
    (14, 1.3, &[3.0]),
];

/// At Tr 0.30, Lee and Kesler's own Table 6 gives Table 12, for d(ln f/P)/d(ln P) = Z - 1 holds for the deviation terms as
/// well: log(f/P)1 = its value at Pr 10 less the integral of Z1 / P over ln 10 (Z1 / P changes by 2 %, so the trapezoid is
/// enough). The printed log(f/P)1 leave that line by 3 to 4 units between Pr 0.4 and 3, where they also miss ours; ours stay
/// within 0.6 units of it everywhere.
#[test]
fn l1_printed_tables_contradict_each_other() {
    let rows: Vec<Vec<f64>> = include_str!("data/lee-kesler-1975-tables.csv")
        .lines()
        .skip(1)
        .map(|l| l.split(',').map(|s| s.parse().unwrap()).collect())
        .collect();
    let of = |table: f64| -> Vec<(f64, f64)> {
        rows.iter()
            .filter(|r| r[0] == table && r[1] == 0.3)
            .map(|r| (r[2], r[3]))
            .collect()
    };
    let (z, f) = (of(6.0), of(12.0));
    let ln10 = math::ln(10.0);
    let mut line = f[14].1;
    for i in (0..14).rev() {
        let ((p, a), (q, b)) = (z[i], z[i + 1]);
        line -= 0.5 * (a / p + b / q) * (q - p) / ln10;
        let ours = reduced_terms(0.3, p, Side::Liquid).unwrap().1[3] / ln10;
        let (printed_off, ours_off) = (1e3 * (f[i].1 - line), 1e3 * (ours - line));
        println!("Pr {p}: printed {printed_off:+.1}, ours {ours_off:+.1} units from the line");
        assert!(ours_off.abs() < 0.6);
        assert_eq!(printed_off > 2.5, (0.4..=3.0).contains(&p), "Pr {p}");
    }
}

/// The 12 misses at Tr 0.70 and 1.30 (D230). First, our values against a second route: the volume by bisection and the
/// properties from the Helmholtz energy by numerical derivatives, in 40-digit arithmetic. Then what the print contradicts by
/// itself at Tr 0.70:
/// - Table 12 against Table 6 (as at Tr 0.30): between Pr 1.5 and 5 the printed log(f/P)1 leaves the integral of the printed
///   Z1 by 1.5 units, where rounding allows 1.03. The two misses of Table 8 carry that fault, for the printed h1, s1 and
///   log(f/P)1 fit each other.
/// - Table 14 has a break at Pr 1.2: its slope by Pr is -30, -85, -40 units, where no smooth curve can go.
///
/// The cause of the other misses of Tables 13 and 14 is unknown. Not the cause: an error of one volume or of both, constants
/// rounded in print, the single precision of the machines of 1975.
#[test]
fn l1_the_other_twelve_misses() {
    let second_route = [
        (8, 0.7, 1.2, 6.3961897050),
        (8, 0.7, 1.5, 6.4083877729),
        (13, 0.7, 0.4, 3.1004700640),
        (14, 0.7, 0.4, 11.5614534433),
        (14, 0.7, 1.0, 11.5544410313),
        (14, 0.7, 1.2, 11.5468597999),
        (14, 0.7, 1.5, 11.5317298547),
        (14, 0.7, 2.0, 11.4985567330),
        (14, 0.7, 3.0, 11.4122622364),
        (14, 0.7, 5.0, 11.2028548301),
        (14, 0.7, 7.0, 10.9817492447),
        (14, 1.3, 3.0, 3.8585410260),
    ];
    for (table, tr, pr, value) in second_route {
        let side = if tr < 1.0 { Side::Liquid } else { Side::Vapour };
        let (q0, q1) = reduced_terms(tr, pr, side).unwrap();
        let ours = match table {
            8 => -q1[1],
            13 => q0[4],
            _ => q1[4],
        };
        assert!(
            (ours - value).abs() < 1e-8,
            "table {table}, Tr {tr}, Pr {pr}: {ours} {value}"
        );
        assert!(
            L1_FAILED
                .iter()
                .any(|(t, r, p)| *t == table && *r == tr && p.contains(&pr))
        );
    }
    let listed = L1_FAILED.iter().filter(|f| f.1 == 0.7 || f.1 == 1.3);
    assert_eq!(listed.map(|f| f.2.len()).sum::<usize>(), second_route.len());
    let rows: Vec<Vec<f64>> = include_str!("data/lee-kesler-1975-tables.csv")
        .lines()
        .skip(1)
        .map(|l| l.split(',').map(|s| s.parse().unwrap()).collect())
        .collect();
    let printed = |table: f64, pr: f64| rows.iter().find(|r| (r[0], r[1], r[2]) == (table, 0.7, pr)).unwrap()[3];
    // Printed less ours, so that the trapezoid only has to carry the differences: log(f/P)1, and Z1 integrated.
    let ln10 = math::ln(10.0);
    let ours = |pr: f64| reduced_terms(0.7, pr, Side::Liquid).unwrap().1;
    let f_off = |pr: f64| printed(12.0, pr) - ours(pr)[3] / ln10;
    let z_off = |pr: f64| printed(6.0, pr) - ours(pr)[0];
    let line: f64 = [1.5, 2.0, 3.0, 5.0]
        .windows(2)
        .map(|w| 0.5 * (z_off(w[0]) + z_off(w[1])) * math::ln(w[1] / w[0]) / ln10)
        .sum();
    let gap = 1e3 * (f_off(1.5) - (f_off(5.0) - line));
    println!("Table 12 against Table 6, Pr 1.5 to 5: {gap:.2} units");
    assert!(gap > 1.4 && gap < 1.6);
    // Slopes of Table 14 in units per Pr; rounding changes one over a step of 0.2 by 5 at most.
    let slope = |a: f64, b: f64| 1e3 * (printed(14.0, b) - printed(14.0, a)) / (b - a);
    let (before, at, after) = (slope(0.8, 1.0), slope(1.0, 1.2), slope(1.2, 1.5));
    println!("Table 14, slopes about Pr 1.2: {before:.0}, {at:.0}, {after:.0}");
    assert!(before - at > 50.0 && after - at > 40.0);
}

// ---- L2: consistency ----------------------------------------------------------------------------------------------------

/// Models and states away from the critical point, on both sides, with and without effective constants.
fn states() -> Vec<(LkpEos, f64, f64, Vec<f64>, RootChoice)> {
    let gas = || lkp(&["Methane", "Ethane", "Propane", "Nitrogen", "Carbon dioxide"]);
    let oil = || lkp(&["Methane", "Propane", "N-hexane", "N-decane", "Benzene"]);
    let h2 = || lkp(&["Hydrogen", "Methane", "Propane", "Nitrogen", "Carbon dioxide"]);
    let (g, o) = (vec![0.85, 0.07, 0.03, 0.02, 0.03], vec![0.2, 0.2, 0.25, 0.25, 0.1]);
    let h = vec![0.4, 0.3, 0.1, 0.1, 0.1];
    vec![
        (gas(), 300.0, 5e6, g.clone(), G),
        (gas(), 350.0, 2.5e7, g.clone(), G),
        (gas(), 230.0, 1e5, g.clone(), V),
        (gas(), 130.0, 3e6, g, L),
        (oil(), 330.0, 5e6, o.clone(), L),
        (oil(), 280.0, 2e7, o.clone(), G),
        (oil(), 520.0, 2e5, o.clone(), V),
        (oil(), 650.0, 1e7, o, G),
        (h2(), 300.0, 1e7, h.clone(), G),
        (h2(), 180.0, 2e6, h.clone(), V),
        (h2(), 130.0, 2e7, h, L),
    ]
}

/// Five-point first derivative.
fn slope(f: impl Fn(f64) -> f64, x: f64, h: f64) -> f64 {
    (f(x - 2.0 * h) - 8.0 * f(x - h) + 8.0 * f(x + h) - f(x + 2.0 * h)) / (12.0 * h)
}

/// n ln phi of the mixture for mole numbers n.
fn total(e: &LkpEos, t: f64, p: f64, n: &[f64], r: RootChoice) -> f64 {
    let s: f64 = n.iter().sum();
    let x: Vec<f64> = n.iter().map(|v| v / s).collect();
    s * e.ln_phi_mixture(t, p, &x, r).unwrap()
}

fn ln_phi(e: &LkpEos, t: f64, p: f64, n: &[f64], r: RootChoice) -> Vec<f64> {
    let s: f64 = n.iter().sum();
    let x: Vec<f64> = n.iter().map(|v| v / s).collect();
    e.eval(t, p, &x, r).unwrap().ln_phi
}

fn bump(n: &[f64], i: usize, d: f64) -> Vec<f64> {
    let mut n = n.to_vec();
    n[i] = d;
    n
}

#[test]
fn l2_numerical_derivatives() {
    let mut worst = [0.0f64; 8];
    let mut max = |i: usize, v: f64| worst[i] = worst[i].max(v.abs());
    for (e, t, p, x, r) in states() {
        let (ev, d) = e.eval_with_derivs(t, p, &x, r).unwrap();
        assert_eq!(ev, e.eval(t, p, &x, r).unwrap());
        let q = e.residual(t, p, &x, r).unwrap();
        let (dt, dp, dn) = (3e-4 * t, 1e-3 * p, 1e-4);
        let f = |t: f64, p: f64| e.ln_phi_mixture(t, p, &x, r).unwrap();
        for i in 0..x.len() {
            max(
                0,
                slope(|n| total(&e, t, p, &bump(&x, i, n), r), x[i], dn) - ev.ln_phi[i],
            );
            max(4, (slope(|t| ln_phi(&e, t, p, &x, r)[i], t, dt) - d.dlnphi_dt[i]) * t);
            max(5, (slope(|p| ln_phi(&e, t, p, &x, r)[i], p, dp) - d.dlnphi_dp[i]) * p);
            for j in 0..x.len() {
                let num = slope(|n| ln_phi(&e, t, p, &bump(&x, j, n), r)[i], x[j], dn);
                max(6, num - d.dlnphi_dn[(i, j)]);
                assert!((d.dlnphi_dn[(i, j)] - d.dlnphi_dn[(j, i)]).abs() < 1e-11);
            }
        }
        // H / RT = -T df/dT; S = (H - G) / T; Cp = dH/dT; all in units of R.
        max(1, -t * slope(|t| f(t, p), t, dt) - q.h / (R * t));
        max(2, slope(|t| -t * f(t, p), t, dt) - q.s / R);
        max(3, (slope(|t| e.residual(t, p, &x, r).unwrap().h, t, dt) - q.cp) / R);
        // Volume: from f by P, and its slopes.
        max(7, p * slope(|p| f(t, p), p, dp) + 1.0 - ev.z);
        let v = |t: f64, p: f64| e.eval(t, p, &x, r).unwrap().v;
        max(7, (slope(|t| v(t, p), t, dt) - d.dv_dt) * t / ev.v);
        max(7, (slope(|p| v(t, p), p, dp) - d.dv_dp) * p / ev.v);
        // Cp - Cv of the residuals from the same volume.
        max(7, (q.cp - q.cv + R - t * d.dv_dt * q.dp_dt_v) / R);
    }
    let what = [
        "ln phi_i",
        "h",
        "s",
        "Cp",
        "dlnphi/dT",
        "dlnphi/dP",
        "dlnphi/dn",
        "volume",
    ];
    for (w, v) in what.iter().zip(worst) {
        println!("{w}: {v:.1e}");
    }
    assert!(worst.iter().all(|v| *v <= 1e-7), "{worst:?}");
}

#[test]
fn l2_identities() {
    let mut worst = [0.0f64; 5];
    for (e, t, p, x, r) in states() {
        let (ev, d) = e.eval_with_derivs(t, p, &x, r).unwrap();
        let sum: f64 = x.iter().zip(&ev.ln_phi).map(|(x, l)| x * l).sum();
        worst[0] = worst[0].max((sum - e.ln_phi_mixture(t, p, &x, r).unwrap()).abs());
        // Gibbs-Duhem: sum_i x_i dlnphi_i/dn_j = 0; with P: Z - 1; with T: -H / (R T^2).
        for j in 0..x.len() {
            let gd: f64 = (0..x.len()).map(|i| x[i] * d.dlnphi_dn[(i, j)]).sum();
            worst[1] = worst[1].max(gd.abs());
        }
        let by_p: f64 = x.iter().zip(&d.dlnphi_dp).map(|(x, l)| x * l * p).sum();
        let by_t: f64 = x.iter().zip(&d.dlnphi_dt).map(|(x, l)| x * l * t).sum();
        let h = e.residual(t, p, &x, r).unwrap().h;
        worst[2] = worst[2]
            .max((by_p - (ev.z - 1.0)).abs())
            .max((by_t + h / (R * t)).abs());
    }
    // Order of the compounds, and one compound as two halves.
    let names = ["Hydrogen", "Methane", "Propane", "Nitrogen", "Carbon dioxide"];
    let back = ["Carbon dioxide", "Nitrogen", "Propane", "Methane", "Hydrogen"];
    let x = [0.1, 0.4, 0.2, 0.1, 0.2];
    let rx: Vec<f64> = x.iter().rev().copied().collect();
    let one = lkp(&["Propane", "N-hexane"]);
    let k = one.pairs()[0].k;
    let c = |n: &str| LkpConstants::of(set(&[n]).get(0).unwrap());
    let pair = |i, j, k| LkpPair {
        i,
        j,
        k,
        source: PairSource::Given,
        error: None,
        hydrogen: false,
    };
    let halves = LkpEos::new(
        vec![c("Propane"), c("Propane"), c("N-hexane")],
        vec![pair(0, 1, 1.0), pair(0, 2, k), pair(1, 2, k)],
    )
    .unwrap();
    for (t, p) in [(300.0, 1e5), (300.0, 5e6), (400.0, 2e7), (220.0, 3e7)] {
        let a = lkp(&names).eval(t, p, &x, G).unwrap();
        let b = lkp(&back).eval(t, p, &rx, G).unwrap();
        for (u, v) in a.ln_phi.iter().zip(b.ln_phi.iter().rev()) {
            worst[3] = worst[3].max((u - v).abs());
        }
        let a = one.eval(t, p, &[0.6, 0.4], G).unwrap();
        let b = halves.eval(t, p, &[0.3, 0.3, 0.4], G).unwrap();
        for (u, v) in [(0, 0), (0, 1), (1, 2)] {
            worst[4] = worst[4].max((a.ln_phi[u] - b.ln_phi[v]).abs());
        }
    }
    for (w, v) in ["sum x ln phi", "Gibbs-Duhem", "with P and T", "order", "two halves"]
        .iter()
        .zip(worst)
    {
        println!("{w}: {v:.1e}");
    }
    for (v, limit) in worst.iter().zip([1e-10, 1e-9, 1e-9, 1e-12, 1e-10]) {
        assert!(*v <= limit, "{worst:?}");
    }
}

/// A pure compound gets back its own constants, and any mixture is an ideal gas at 1 Pa.
#[test]
fn limits_of_the_mixing_rules() {
    for n in ["Methane", "N-decane", "Carbon dioxide", "Hydrogen sulfide"] {
        let e = lkp(&[n]);
        let (c, own) = (e.pseudo_critical(300.0, &[1.0]), e.critical(0));
        assert!((c.tc / own.tc - 1.0).abs() < 1e-14 && (c.pc / own.pc - 1.0).abs() < 1e-14 && c.omega == own.omega);
    }
    for (e, t, _, x, _) in states() {
        let q = e.residual(t, 1.0, &x, V).unwrap();
        assert!(q.h.abs() < 1e-1 && q.s.abs() < 1e-3 && q.cp.abs() < 1e-3);
        assert!((e.eval(t, 1.0, &x, V).unwrap().z - 1.0).abs() < 1e-4);
    }
}

// ---- Mixtures -----------------------------------------------------------------------------------------------------------

/// Z of a natural gas (methane 85, ethane 7, propane 3, nitrogen 2, carbon dioxide 3 mole %) against CoolProp 8.0.0
/// (HEOS, multi-fluid mixture model), run 2026-12-25. D181 found 0.20 % on average and 0.73 % at worst.
#[test]
fn natural_gas_compressibility() {
    let states = [
        (270.0, 2.0e6, 0.935897),
        (270.0, 7.0e6, 0.771818),
        (270.0, 15.0e6, 0.645070),
        (270.0, 30.0e6, 0.849018),
        (300.0, 2.0e6, 0.956075),
        (300.0, 7.0e6, 0.852172),
        (300.0, 15.0e6, 0.758739),
        (300.0, 30.0e6, 0.881460),
        (350.0, 2.0e6, 0.975930),
        (350.0, 7.0e6, 0.923607),
        (350.0, 15.0e6, 0.878995),
        (350.0, 30.0e6, 0.946987),
        (420.0, 2.0e6, 0.990090),
        (420.0, 7.0e6, 0.971281),
        (420.0, 15.0e6, 0.962454),
        (420.0, 30.0e6, 1.017979),
    ];
    let names = ["Methane", "Ethane", "Propane", "Nitrogen", "Carbon dioxide"];
    let x = [0.85, 0.07, 0.03, 0.02, 0.03];
    let e = lkp(&names);
    let pr = peng_robinson(&names);
    let score = |m: &dyn ThermoModel| {
        let d: Vec<f64> = states
            .iter()
            .map(|(t, p, z)| 100.0 * (m.eval(*t, *p, &x, G).unwrap().z / z - 1.0).abs())
            .collect();
        (
            d.iter().sum::<f64>() / d.len() as f64,
            d.iter().copied().fold(0.0, f64::max),
        )
    };
    let (l, r) = (score(&e), score(&pr));
    println!(
        "{} states; LKP {:.3} worst {:.3} %; PR {:.3} worst {:.3} %",
        states.len(),
        l.0,
        l.1,
        r.0,
        r.1
    );
    assert!(l.0 < 0.205 && l.1 < 0.735, "{l:?}");
}

/// The engine's Peng-Robinson with its database k_ij.
fn peng_robinson(names: &[&str]) -> CubicEos {
    let s = set(names);
    let plain = CubicEos::from_set(&s, EosFamily::PengRobinson).unwrap();
    let mut config = plain.config().clone();
    config.kij = database_kij(&s, HydrocarbonKij::default()).unwrap().matrix;
    CubicEos::new((0..plain.len()).map(|i| plain.constants(i)).collect(), config).unwrap()
}

/// The lowest tangent-plane distance of any second phase from the binary phase `x`: (distance, y1, whether y is packed more
/// loosely than x). Every composition is tried, so nothing depends on a start. `None`: the model has no value for `x`.
fn tangent_plane(m: &dyn ThermoModel, t: f64, p: f64, x: &[f64]) -> Option<(f64, f64, bool)> {
    let feed = m.eval(t, p, x, G).ok()?;
    let d = [math::ln(x[0]) + feed.ln_phi[0], math::ln(x[1]) + feed.ln_phi[1]];
    let mut best = (f64::INFINITY, x[0], false);
    let attempt = |y: f64, best: &mut (f64, f64, bool)| {
        if !(1e-6..=1.0 - 1e-6).contains(&y) || (y - x[0]).abs() < 5e-5 {
            return;
        }
        let y2 = [y, 1.0 - y];
        if let Ok(e) = m.eval(t, p, &y2, G) {
            let g: f64 = (0..2).map(|i| y2[i] * (math::ln(y2[i]) + e.ln_phi[i] - d[i])).sum();
            if g < best.0 {
                *best = (g, y, e.v / m.covolume(&y2) > feed.v / m.covolume(x));
            }
        }
    };
    for i in 1..300 {
        attempt(f64::from(i) / 300.0, &mut best);
    }
    for i in 0..60 {
        let h = 1e-4 * math::exp(0.115 * f64::from(i));
        attempt(x[0] + h, &mut best);
        attempt(x[0] - h, &mut best);
    }
    // Nearly pure phases have a narrow minimum.
    for i in 0..60 {
        let h = 3e-3 * math::exp(-0.13 * f64::from(i));
        attempt(h, &mut best);
        attempt(1.0 - h, &mut best);
    }
    let mut h = 1e-1;
    while h > 1e-6 {
        let y = best.1;
        let step = h * y.min(1.0 - y);
        attempt(y + step, &mut best);
        attempt(y - step, &mut best);
        if best.1 == y {
            h *= 0.5;
        }
    }
    Some(best)
}

/// Where the last split of `x` ends as the pressure rises from a quarter to twice `measured`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum End {
    /// A bubble point: the other phase is the looser one.
    Bubble(f64),
    /// A dew point: the model's critical composition lies on the other side of `x`.
    Dew(f64),
    /// One phase at every pressure.
    None,
}

fn end_of_split(m: &dyn ThermoModel, t: f64, x: &[f64], measured: f64) -> End {
    let split = |p: f64| tangent_plane(m, t, p, x).filter(|q| q.0 < -1e-11);
    let mut hi = 2.0 * measured;
    let mut lo = hi;
    while split(lo).is_none() {
        hi = lo;
        lo /= 1.015;
        if lo < 0.25 * measured {
            return End::None;
        }
    }
    for _ in 0..34 {
        let c = 0.5 * (lo + hi);
        if split(c).is_some() {
            lo = c;
        } else {
            hi = c;
        }
    }
    match split(lo) {
        Some((_, _, true)) => End::Bubble(lo),
        _ => End::Dew(lo),
    }
}

/// The bubble pressure: by substitution, and near the critical point, where that drifts to the trivial solution, by
/// [`end_of_split`].
fn bubble(m: &dyn ThermoModel, t: f64, x: &[f64], measured: f64) -> Option<f64> {
    bubble_by_substitution(m, t, x, measured).or_else(|| match end_of_split(m, t, x, measured) {
        End::Bubble(p) => Some(p),
        other => {
            println!(
                "  no bubble point at {t} K, x1 {}, measured {measured} Pa: {other:?}",
                x[0]
            );
            None
        }
    })
}

/// The bubble pressure of a liquid `x` at `t`, by substitution in y and Newton's method in ln P, from `start`. `None`: no
/// solution but the trivial one from any of five starts.
fn bubble_by_substitution(m: &dyn ThermoModel, t: f64, x: &[f64], start: f64) -> Option<f64> {
    'start: for s in [1.0, 0.8, 1.25, 0.6, 1.6] {
        let mut p = start * s;
        let mut y: Vec<f64> = (0..x.len())
            .map(|i| {
                let c = m.critical(i);
                x[i] * c.pc / p * math::exp(5.373 * (1.0 + c.omega) * (1.0 - c.tc / t))
            })
            .collect();
        for _ in 0..500 {
            let n: f64 = y.iter().sum();
            let yn: Vec<f64> = y.iter().map(|v| v / n).collect();
            let (Ok((l, dl)), Ok((v, dv))) = (m.eval_with_derivs(t, p, x, L), m.eval_with_derivs(t, p, &yn, V)) else {
                continue 'start;
            };
            let ln_k: Vec<f64> = l.ln_phi.iter().zip(&v.ln_phi).map(|(l, v)| l - v).collect();
            let new: Vec<f64> = x.iter().zip(&ln_k).map(|(x, k)| x * math::exp(*k)).collect();
            let sum: f64 = new.iter().sum();
            let moved = new
                .iter()
                .zip(&yn)
                .map(|(a, b)| (a / sum - b).abs())
                .fold(0.0, f64::max);
            let slope: f64 = (0..x.len())
                .map(|i| new[i] / sum * p * (dl.dlnphi_dp[i] - dv.dlnphi_dp[i]))
                .sum();
            if moved < 1e-11 && (sum - 1.0).abs() < 1e-11 {
                // Both the same fluid: by composition and by volume, for at an azeotrope only the K-values are 1, and beside
                // a heavy liquid only the volumes may agree.
                if ln_k.iter().all(|k| k.abs() < 1e-2) && (v.v / l.v - 1.0).abs() < 0.02 {
                    continue 'start;
                }
                // The flashes tell the gas by the larger v / covolume: for this model covolume is only a scale.
                assert!(v.v / m.covolume(&yn) > l.v / m.covolume(x), "{t} {p} {x:?}");
                return Some(p);
            }
            // Below the bubble point the sum is above 1; the slope is -1 in an ideal mixture.
            let step = if slope < -0.05 {
                -math::ln(sum) / slope
            } else {
                math::ln(sum)
            };
            p *= math::exp(step.clamp(-0.3, 0.3));
            y = new;
        }
    }
    None
}

/// One pair's errors in P, %: (LKP, PR, LKP's T / Tc of the liquid) per point, `None` where a model finds no solution.
type Row = (Option<f64>, Option<f64>, f64);

/// Every point of `text`, pair by pair, with the K_ij of [`pair_k`], adopted or not.
fn score(text: &str) -> Vec<(String, Vec<Row>)> {
    let mut pairs: Vec<(String, Vec<Row>)> = Vec::new();
    let mut models: Option<(LkpEos, CubicEos)> = None;
    for line in text.lines().skip(1) {
        // From the right: one name has a comma.
        let v: Vec<&str> = line.rsplitn(5, ',').collect();
        let (names, q) = (v[4], [v[3], v[2], v[1]].map(|s| s.parse::<f64>().unwrap()));
        let (a, b) = names.rsplit_once(',').unwrap();
        let name = format!("{a} + {b}");
        if pairs.last().is_none_or(|(n, _)| *n != name) {
            pairs.push((name, Vec::new()));
            let s = set(&[a, b]);
            let k = pair_k(s.get(0).unwrap(), s.get(1).unwrap()).unwrap().0;
            let e = LkpEos::from_set_with(&s, &[(0, 1, k)]).unwrap();
            models = Some((e, peng_robinson(&[a, b])));
        }
        let (e, pr) = models.as_ref().unwrap();
        let x = [q[1], 1.0 - q[1]];
        let error = |m: &dyn ThermoModel| bubble(m, q[0], &x, q[2]).map(|p| 100.0 * (p / q[2] - 1.0));
        let row = (error(e), error(pr), q[0] / e.pseudo_critical(q[0], &x).tc);
        pairs.last_mut().unwrap().1.push(row);
    }
    pairs
}

fn mean(v: &[f64]) -> f64 {
    v.iter().map(|e| e.abs()).sum::<f64>() / v.len().max(1) as f64
}

/// Prints a pair; returns the errors of the points each model solves.
fn report(name: &str, rows: &[Row]) -> [Vec<f64>; 2] {
    let l: Vec<f64> = rows.iter().filter_map(|r| r.0).collect();
    let p: Vec<f64> = rows.iter().filter_map(|r| r.1).collect();
    println!(
        "{name}: {}; {:.1} ({}) {:+.1}; {:.1} ({})",
        rows.len(),
        mean(&l),
        rows.len() - l.len(),
        l.iter().sum::<f64>() / l.len().max(1) as f64,
        mean(&p),
        rows.len() - p.len()
    );
    [l, p]
}

/// Bubble points of 41 binaries of Table I against 491 measured points of 57 papers from 2003 on, so none is among the
/// data of Plocker et al. (`validation/literature/bubble-points`). Limit: 5 % in P on average. **It fails.**
/// The official score is 5.41 % (6.52 with the printed K_ij alone): the single run of D230, its fitted values frozen before. One of
/// them, methane + n-hexane, got worse there and was withdrawn, so the number checked here, 5.38 %, is not a score.
#[test]
fn measured_bubble_points() {
    let text = include_str!("../../../validation/literature/bubble-points/thermoml-binaries.csv");
    let pairs = score(text);
    let mut all: [Vec<f64>; 4] = Default::default();
    let mut lost = [0usize; 2];
    println!("pair: points; LKP, without, bias; PR, without");
    for (name, rows) in &pairs {
        let [l, p] = report(name, rows);
        // The module keeps this error, for its warnings.
        let (a, b) = name.split_once(" + ").unwrap();
        match lkp(&[a, b]).pairs()[0].error {
            Some(kept) => assert!((kept - mean(&l)).abs() < 0.051, "{name}: {kept}"),
            None => panic!("{name}: not scored"),
        }
        lost[0] += rows.len() - l.len();
        lost[1] += rows.len() - p.len();
        for (a, b, tr) in rows {
            if let (Some(a), Some(b)) = (a, b) {
                all[0].push(*a);
                all[1].push(*b);
                if *tr <= 0.96 {
                    all[2].push(*a);
                    all[3].push(*b);
                }
            }
        }
    }
    println!(
        "all, both solved: {} points, LKP {:.2} %, PR {:.2} %; T/Tc to 0.96: {} points, LKP {:.2} %, PR {:.2} %; \
         unsolved LKP {}, PR {}",
        all[0].len(),
        mean(&all[0]),
        mean(&all[1]),
        all[2].len(),
        mean(&all[2]),
        mean(&all[3]),
        lost[0],
        lost[1]
    );
    assert_eq!(pairs.iter().map(|p| p.1.len()).sum::<usize>(), 491);
    // **The limit of 5 % fails.** These hold the result where it is.
    assert!((mean(&all[0]) - 5.38).abs() < 0.01 && (mean(&all[1]) - 5.40).abs() < 0.01);
    assert_eq!((all[0].len(), lost), (485, [3, 6]));
}

/// Pairs beyond Table I, a gas with a hydrocarbon by Figures 11 to 13 or by carbon dioxide's value, on measured points
/// (`added-pairs.csv`, the same rule of selection). The rule fixed before the scores: 10 % adopted, 20 % with a warning,
/// above refused; fewer than 5 solved points count as not tested. The numbers kept in the module are these.
#[test]
fn estimated_pairs_against_measured_bubble_points() {
    let text = include_str!("../../../validation/literature/bubble-points/added-pairs.csv");
    println!("pair: points; LKP, without, bias; PR, without");
    for (name, rows) in score(text) {
        let [l, _] = report(&name, &rows);
        let (a, b) = name.split_once(" + ").unwrap();
        let s = set(&[a, b]);
        let error = mean(&l);
        let (k, source) = pair_k(s.get(0).unwrap(), s.get(1).unwrap()).unwrap();
        println!(
            "  K {k:.3} {source:?}; {} | {} | {error:.1}",
            s.get(0).unwrap().cas,
            s.get(1).unwrap().cas
        );
        match LkpEos::from_set(&s) {
            Ok(e) => match e.pairs()[0].error {
                Some(kept) => assert!((kept - error).abs() < 0.051 && error <= 20.0, "{name}: {kept} {error}"),
                None => assert!(l.len() < 5, "{name}: {error}"),
            },
            Err(LkpError::Poor(p)) => assert!((p[0].2 - error).abs() < 0.051 && error > 20.0, "{name}: {error}"),
            Err(e) => panic!("{e}"),
        }
    }
}

/// The fitted K_ij (D230) on the points they were fitted to, against the value they replace; and hydrogen's pairs whose refit
/// failed the rules, whose error the module keeps. These errors are of the fit; the module quotes those of cross-validation.
/// Of hydrogen only the points of the public archive are in the repository, 131 of 538.
#[test]
fn fitted_pairs() {
    let training = include_str!("../../../validation/literature/bubble-points/training.csv");
    let archive = include_str!("../../../validation/literature/hydrogen-bubble-points/hydrogen-archive.csv");
    type Lines<'a> = Vec<Vec<&'a str>>;
    let mut pairs: Vec<((&str, &str), Lines)> = Vec::new();
    for line in [training, archive].iter().flat_map(|t| t.lines().skip(1)) {
        let v: Vec<&str> = line.split(',').collect();
        match pairs.iter_mut().find(|(n, _)| *n == (v[0], v[1])) {
            Some((_, rows)) => rows.push(v),
            None => pairs.push(((v[0], v[1]), vec![v])),
        }
    }
    println!("pair: K before, after; error before, after; Peng-Robinson, %");
    let mut seen = Vec::new();
    for ((a, b), rows) in &pairs {
        let s = set(&[a, b]);
        let (x, y) = (s.get(0).unwrap(), s.get(1).unwrap());
        let (k, source) = pair_k(x, y).unwrap();
        let error = |m: &dyn ThermoModel| {
            let point = |r: &Vec<&str>| {
                let q: Vec<f64> = r[2..5].iter().map(|s| s.parse().unwrap()).collect();
                Some(100.0 * (bubble(m, q[0], &[q[1], 1.0 - q[1]], q[2])? / q[2] - 1.0))
            };
            let e: Vec<f64> = rows.iter().filter_map(point).collect();
            assert!(
                e.len() * 10 >= rows.len() * 9,
                "{a} + {b}: {} of {}",
                e.len(),
                rows.len()
            );
            mean(&e)
        };
        let with = |k: f64| error(&LkpEos::from_set_with(&s, &[(0, 1, k)]).unwrap());
        let (after, pr) = (with(k), error(&peng_robinson(&[a, b])));
        if let Some(f) = fitted(x.cas, y.cas) {
            seen.push(f.pair);
            assert_eq!((source, k), (PairSource::Fitted, f.k));
            let before = with(f.before);
            println!("{a} + {b}: {:.3} {k:.3}; {before:.1} {after:.1}; {pr:.1}", f.before);
            for (old, new) in [(before, after), f.training_error] {
                assert!(old - new >= 1.0 && new <= 0.8 * old, "{a} + {b}: {old} {new}");
            }
            assert!(rows.iter().all(|r| f.papers.contains(&r[5])), "{a} + {b}");
        } else {
            println!("{a} + {b}: {k:.3} {source:?}; {after:.1}; {pr:.1}");
            let kept = lkp(&[a, b]).pairs()[0].error.unwrap();
            // Cyclohexane's 7.8 % rests on a second paper as well, whose points are not here.
            assert!(
                (kept - after).abs() < 0.06 || *b == "Cyclohexane",
                "{a} + {b}: {kept} {after}"
            );
        }
    }
    // Six pairs of hydrogen rest on papers without a licence to reproduce them: the README beside the data gives the pages.
    let unseen: Vec<&str> = FITTED
        .iter()
        .filter(|f| !seen.contains(&f.pair))
        .map(|f| f.pair.1)
        .collect();
    assert_eq!(
        unseen,
        ["74-84-0", "74-98-6", "106-97-8", "7727-37-9", "630-08-0", "124-38-9"]
    );
}

// ---- Refusals and warnings ----------------------------------------------------------------------------------------------

#[test]
fn refusals_name_the_package() {
    let refused = |names: &[&str]| LkpEos::from_set(&set(names)).unwrap_err();
    for n in [
        "Water",
        "Methanol",
        "Ethanol",
        "Ethylene glycol",
        "Diethylene glycol",
        "Triethylene glycol",
        "Propylene glycol",
        "Methyl diethanolamine",
        "Monoethanolamine",
        "Sulfolane",
        "Ammonia",
    ] {
        let e = refused(&["Methane", n]);
        assert!(matches!(&e, LkpError::Compounds(c) if c.len() == 1), "{n}: {e:?}");
        assert!(e.to_string().starts_with("Lee-Kesler-Plocker does not hold for"), "{e}");
    }
    // No K_ij: past the end of Figures 11, 10 and 13; two gases without a line in Table I.
    for n in [
        ["Nitrogen", "N-heptane"],
        ["Methane", "N-dodecane"],
        ["Hydrogen", "N-octane"],
        ["Hydrogen sulfide", "Hydrogen"],
    ] {
        let e = refused(&n);
        assert!(matches!(&e, LkpError::Pairs(p) if p.len() == 1), "{n:?}: {e:?}");
        assert!(e.to_string().contains("K_ij"), "{e}");
        assert!(LkpEos::from_set_with(&set(&n), &[(1, 0, 1.3)]).unwrap().pairs()[0].source == PairSource::Given);
    }
    let e = lkp(&["Methane", "Propane"]);
    for text in [
        e.helmholtz(300.0, 1e-3, &[0.5, 0.5]).unwrap_err().to_string(),
        e.pressure(300.0, 1e-3, &[0.5, 0.5]).unwrap_err().to_string(),
    ] {
        assert!(text.contains("Lee-Kesler-Plocker"), "{text}");
    }
    assert!(e.eval(300.0, 1e5, &[0.5, 0.6], G).is_err() && e.eval(-1.0, 1e5, &[0.5, 0.5], G).is_err());
}

#[test]
fn range_and_warnings() {
    let e = lkp(&["Methane", "Propane"]);
    assert!(e.state_notes(300.0, 5e6, &[0.9, 0.1]).unwrap().is_empty());
    for (t, p) in [(50.0, 1e5), (1000.0, 1e5), (300.0, 6e7)] {
        // A search may pass through: an evaluation answers, only the final state is refused.
        assert!(e.eval(t, p, &[0.9, 0.1], G).is_ok());
        let text = e.state_notes(t, p, &[0.9, 0.1]).unwrap_err().to_string();
        assert!(text.contains("Lee-Kesler-Plocker"), "{text}");
    }
    let c = e.pseudo_critical(300.0, &[0.9, 0.1]);
    let near = e.state_notes(c.tc * 0.99, c.pc, &[0.9, 0.1]).unwrap();
    assert!(near.len() == 1 && near[0].contains("critical"), "{near:?}");
    let e = lkp(&["Propane", "Toluene"]);
    assert_eq!(e.pairs()[0].source, PairSource::Figure10);
    assert!(e.state_notes(300.0, 5e6, &[0.5, 0.5]).unwrap()[0].contains("Figure 10"));
    assert!(e.state_notes(300.0, 5e6, &[1.0, 0.0]).unwrap().is_empty());
    // The estimates of a gas with a hydrocarbon: good, poor, never tested.
    let note = |names: [&str; 2]| lkp(&names).state_notes(300.0, 1e5, &[0.5, 0.5]).unwrap().join("; ");
    let good = note(["Hydrogen sulfide", "Methane"]);
    assert!(
        good.contains("CO2's value for H2S") && !good.contains("% off") && !good.contains("tested"),
        "{good}"
    );
    assert!(note(["Hydrogen sulfide", "Ethane"]).contains("bubble pressure 17 % off"));
    assert!(note(["Nitrogen", "Benzene"]).contains("from Figure 11, not tested"));
    assert!(note(["Hydrogen", "Isobutane"]).contains("from Figure 13, not tested"));
    assert!(note(["Carbon dioxide", "Methane"]).is_empty());
    // Printed values: above 10 % a warning, above 20 % a stronger one, never a refusal; a given value is not judged.
    assert!(note(["Carbon dioxide", "N-decane"]).contains("16 % off"));
    let strong = note(["Carbon dioxide", "N-octane"]);
    assert!(
        strong.contains("more than 20 % off: use Peng-Robinson for its bubble points"),
        "{strong}"
    );
    // Hydrogen (D230): fitted, printed and refuted, printed and never tested.
    assert!(note(["Hydrogen", "Methane"]).is_empty());
    let hexane = note(["Hydrogen", "N-hexane"]);
    assert!(
        hexane.contains("22 % off") && hexane.contains("do not use its bubble points"),
        "{hexane}"
    );
    assert!(note(["Hydrogen", "N-heptane"]).contains("11 % off"));
    let ethylene = note(["Hydrogen", "Ethylene"]);
    assert!(
        ethylene.contains("not tested") && ethylene.contains("11 to 79 %"),
        "{ethylene}"
    );
    let given = LkpEos::from_set_with(&set(&["Carbon dioxide", "Cyclohexane"]), &[(0, 1, 1.0)]).unwrap();
    assert!(given.pairs()[0].error.is_none() && given.state_notes(300.0, 1e5, &[0.5, 0.5]).unwrap().is_empty());
    let heavy = lkp(&["N-eicosane"]);
    assert!(heavy.state_notes(500.0, 1e5, &[1.0]).unwrap()[0].contains("acentric"));
}

#[test]
fn sides_and_labels() {
    let e = lkp(&["Propane"]);
    // Two sides below the critical temperature, the stable one by the Gibbs energy; one far from saturation.
    let s = e.sides(300.0, 5e5, &[1.0], G).unwrap();
    assert!(s.vapour && s.liquid && !s.incomplete && s.used == Side::Vapour);
    assert_eq!(e.eval(300.0, 5e5, &[1.0], G).unwrap().n_roots, 3);
    assert_eq!(e.label(300.0, 2e6, &[1.0], G).unwrap(), PhaseLabel::Liquid);
    let s = e.sides(300.0, 1e7, &[1.0], V).unwrap();
    assert!(!s.vapour && s.liquid && s.used == Side::Liquid);
    assert_eq!(e.eval(300.0, 1e7, &[1.0], V).unwrap().n_roots, 1);
    assert_eq!(e.label(400.0, 1e7, &[1.0], G).unwrap(), PhaseLabel::Vapour);
    // Between Tr 0.9956 and 1 there is a sliver of pressure, at most 0.16 % wide, where the fluids share no side: an error,
    // not a value.
    let c = e.critical(0);
    assert!(e.eval(0.998 * c.tc, 0.9857 * c.pc, &[1.0], G).is_err());
    assert!(e.eval(0.995 * c.tc, 0.97 * c.pc, &[1.0], G).is_ok());
}

/// Hydrogen with its effective constants against Table 2 of Gunn, Chueh and Prausnitz (1966): measured Z at 125 K, P in
/// atm. Limit 1 %, set before the run; **it fails at 150 atm**, 1.4 %, at Tr 3.1 and Pr 8.7. The acentric factor 0 is the cause:
/// -0.046 brings 80 to 150 K within 0.71 %, but makes hydrogen's bubble points worse even with K_ij refitted to it (D230).
/// For pure or nearly pure hydrogen GERG-2008 (D184) is the better model, once that package exists.
#[test]
fn hydrogen_has_effective_constants() {
    let e = lkp(&["Hydrogen"]);
    let q = QuantumGas::hydrogen(set(&["Hydrogen"]).get(0).unwrap().molar_mass.value * 1e3);
    let c = e.pseudo_critical(125.0, &[1.0]);
    let (tc, pc) = q.effective(125.0);
    assert!((c.tc / tc - 1.0).abs() < 1e-12 && (c.pc / pc - 1.0).abs() < 1e-12 && c.omega == 0.0);
    for (p, z) in [(15.0, 1.0068), (45.0, 1.0222), (80.0, 1.0522), (150.0, 1.1357)] {
        let ours = e.eval(125.0, p * 101_325.0, &[1.0], G).unwrap().z;
        println!("{p} atm: {ours:.4} against {z}");
        assert_eq!((ours / z - 1.0).abs() < 0.01, p < 100.0);
    }
}
