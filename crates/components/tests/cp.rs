//! Ideal-gas heat capacity forms (task M1-6): VALIDATION V002 to V005, and the NASA records against their own
//! closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp, reason = "test file")]

use fs_components::{CpIdealGas, Database, Nasa9Range};
use fs_numerics::math;

/// 64-point Gauss-Legendre nodes and weights on [-1, 1], computed by Newton on the Legendre recurrence.
fn gauss_legendre_64() -> Vec<(f64, f64)> {
    let n = 64usize;
    let mut out = Vec::with_capacity(n);
    for i in 1..=n {
        let mut x = math::cos(std::f64::consts::PI * (i as f64 - 0.25) / (n as f64 + 0.5));
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

/// Quadrature of f over [a, b], split at the given interior points.
fn quad(f: &dyn Fn(f64) -> f64, a: f64, b: f64, splits: &[f64], gl: &[(f64, f64)]) -> f64 {
    let mut pts = vec![a];
    pts.extend(splits.iter().copied().filter(|&s| s > a && s < b));
    pts.push(b);
    pts.windows(2)
        .map(|w| {
            let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
            gl.iter().map(|&(x, wt)| wt * f(m + h * x)).sum::<f64>() * h
        })
        .sum()
}

fn splits(cp: &CpIdealGas) -> Vec<f64> {
    match cp {
        CpIdealGas::Nasa9 { ranges, .. } => ranges.iter().map(|r| r.t_max).collect(),
        _ => Vec::new(),
    }
}

/// The analytic integrals of one form against quadrature, over its range in 20 steps from its lower end.
fn check_integrals(name: &str, cp: &CpIdealGas, gl: &[(f64, f64)]) {
    let (lo, hi) = cp.range();
    let sp = splits(cp);
    for k in 1..=20 {
        let t = lo + (hi - lo) * k as f64 / 20.0;
        let qh = quad(&|x| cp.cp(x), lo, t, &sp, gl);
        let qs = quad(&|x| cp.cp(x) / x, lo, t, &sp, gl);
        let scale_h = quad(&|x| cp.cp(x).abs(), lo, t, &sp, gl);
        let scale_s = quad(&|x| (cp.cp(x) / x).abs(), lo, t, &sp, gl);
        let (ah, as_) = (cp.h_integral(lo, t), cp.s_integral(lo, t));
        assert!(
            (ah - qh).abs() <= 1e-10 * scale_h,
            "{name}: h_integral({lo}, {t}) = {ah}, quadrature {qh}"
        );
        assert!(
            (as_ - qs).abs() <= 1e-10 * scale_s,
            "{name}: s_integral({lo}, {t}) = {as_}, quadrature {qs}"
        );
        // Reversed limits give the negative.
        assert!((cp.h_integral(t, lo) + ah).abs() <= 1e-12 * scale_h.max(1.0));
    }
}

/// VALIDATION V005 for every compound in the database.
#[test]
fn v005_integrals_of_every_database_compound() {
    let gl = gauss_legendre_64();
    let mut n = 0;
    for c in Database::builtin().compounds() {
        if let Some(cp) = &c.cp_ig {
            check_integrals(&c.name, &cp.value, &gl);
            n += 1;
        }
    }
    assert!(n >= 40, "only {n} compounds have an ideal-gas Cp");
}

static PE_TERMS: [(f64, f64); 3] = [(3.0, 600.0), (1.5, 1500.0), (0.4, 4000.0)];

/// V005 for the three forms the database does not use yet, on synthetic coefficients.
#[test]
fn v005_integrals_of_the_other_forms() {
    let gl = gauss_legendre_64();
    let poly = CpIdealGas::Polynomial {
        a: [3.5, 1e-3, 2e-6, -1e-9, 1e-13],
        t_min: 200.0,
        t_max: 1500.0,
    };
    let pe = CpIdealGas::PlanckEinstein {
        c0: 4.0,
        terms: &PE_TERMS,
        t_min: 50.0,
        t_max: 3000.0,
    };
    let aly = CpIdealGas::AlyLee {
        a: 33.3,
        b: 79.9,
        c: 2086.9,
        d: 41.6,
        e: 991.96,
        t_min: 200.0,
        t_max: 1500.0,
    };
    for (name, cp) in [("polynomial", poly), ("planck-einstein", pe), ("aly-lee", aly)] {
        check_integrals(name, &cp, &gl);
    }
    // Extreme characteristic temperatures do not overflow: u/T = 1000 and 1e-6.
    static FAR: [(f64, f64); 1] = [(1.0, 1.0e5)];
    static NEAR: [(f64, f64); 1] = [(1.0, 1.0e-4)];
    let a = CpIdealGas::Sum {
        r: 8.314462618,
        c0: 4.0,
        power: &[],
        planck: &FAR,
        t_min: 100.0,
        t_max: 200.0,
    };
    let b = CpIdealGas::Sum {
        r: 8.314462618,
        c0: 4.0,
        power: &[],
        planck: &NEAR,
        t_min: 100.0,
        t_max: 200.0,
    };
    assert!((a.cp(100.0) - 4.0 * 8.314462618).abs() < 1e-9, "{}", a.cp(100.0));
    assert!((b.cp(100.0) - 5.0 * 8.314462618).abs() < 1e-9, "{}", b.cp(100.0));
    assert!(a.h_integral(100.0, 200.0).is_finite() && b.s_integral(100.0, 200.0).is_finite());
}

/// NASA's own closed form: H/RT = -a1 T^-2 + a2 ln T / T + a3 + a4 T/2 + a5 T^2/3 + a6 T^3/4 + a7 T^4/5 + b1/T,
/// S/R = -a1 T^-2/2 - a2/T + a3 ln T + a4 T + a5 T^2/2 + a6 T^3/3 + a7 T^4/4 + b2 (NASA TP-2002-211556). Our
/// Hf + int cp dT and S(298.15) + int cp/T dT must agree with it at every temperature, across range boundaries.
fn nasa_h_s(r: f64, ranges: &[Nasa9Range], t: f64) -> (f64, f64) {
    let g = ranges.iter().find(|g| t <= g.t_max).unwrap_or(ranges.last().unwrap());
    let a = &g.a;
    let h = -a[0] / t
        + a[1] * math::ln(t)
        + a[2] * t
        + a[3] * t * t / 2.0
        + a[4] * (t * t * t) / 3.0
        + a[5] * (t * t * t * t) / 4.0
        + a[6] * (t * t * t * t * t) / 5.0
        + g.b[0];
    let s = -a[0] / (2.0 * t * t) - a[1] / t
        + a[2] * math::ln(t)
        + a[3] * t
        + a[4] * t * t / 2.0
        + a[5] * (t * t * t) / 3.0
        + a[6] * (t * t * t * t) / 4.0
        + g.b[1];
    (r * h, r * s)
}

#[test]
fn nasa_records_agree_with_their_closed_form() {
    let mut n = 0;
    let mut worst = (0.0_f64, 0.0_f64);
    for c in Database::builtin().compounds() {
        let (Some(cp), Some(hf), Some(s298)) = (&c.cp_ig, c.hf_ig_298, c.s_ig_298) else {
            continue;
        };
        let CpIdealGas::Nasa9 { r, ranges } = cp.value else {
            continue;
        };
        if hf.source != "nasa-glenn-thermo-inp" {
            continue;
        }
        n += 1;
        let (lo, hi) = cp.value.range();
        for k in 0..=40 {
            let t = lo.max(298.15) + (hi - lo.max(298.15)) * k as f64 / 40.0;
            let (h_ref, s_ref) = nasa_h_s(r, ranges, t);
            let dh = hf.value + cp.value.h_integral(298.15, t) - h_ref;
            let ds = s298.value + cp.value.s_integral(298.15, t) - s_ref;
            worst = (worst.0.max(dh.abs()), worst.1.max(ds.abs()));
            assert!(
                dh.abs() < 0.5,
                "{}: H at {t} K differs from NASA's by {dh} J/mol",
                c.name
            );
            assert!(
                ds.abs() < 1e-3,
                "{}: S at {t} K differs from NASA's by {ds} J/(mol K)",
                c.name
            );
        }
    }
    assert!(n >= 30, "only {n} NASA compounds");
    println!(
        "NASA closed form: {n} compounds, worst |dH| = {:.3e} J/mol, |dS| = {:.3e} J/(mol K)",
        worst.0, worst.1
    );
}

/// VALIDATION V002 to V004: ideal-gas Cp of the database against the reference equations of state (values of
/// docs/VALIDATION.md, from CoolProp 8.0.0). The database's Cp for these compounds is a fit (NASA Glenn), so the
/// tolerance is the 1 % VALIDATION gives for fitted forms; the deviations are printed for the report.
#[test]
fn v002_v004_cp_against_reference_equations() {
    let cases: &[(&str, &[(f64, f64)])] = &[
        // Methane's reference equation (Setzmann-Wagner 1991) is valid to 625 K: its 1000 K value is an
        // extrapolation and not a reference (VALIDATION V002 amendment, 2026-11-13); see methane_1000k below.
        ("Methane", &[(200.0, 33.5130), (298.15, 35.7085), (500.0, 46.5068)]),
        (
            "Carbon dioxide",
            &[(220.0, 33.3460), (298.15, 37.1408), (500.0, 44.6321), (1000.0, 54.3126)],
        ),
        (
            "Nitrogen",
            &[(200.0, 29.1075), (298.15, 29.1253), (600.0, 30.1091), (1000.0, 32.7000)],
        ),
        ("Propane", &[(298.15, 73.3362), (500.0, 112.1712)]),
        ("Water", &[(298.15, 33.5873), (500.0, 35.2263), (1000.0, 41.2673)]),
    ];
    let db = Database::builtin();
    for (name, pts) in cases {
        let cp = db.find(name).unwrap().cp_ig.unwrap().value;
        for &(t, reference) in *pts {
            let dev = cp.cp(t) / reference - 1.0;
            println!(
                "{name} at {t} K: {:.4} J/(mol K), reference {reference}, {:+.3} %",
                cp.cp(t),
                100.0 * dev
            );
            assert!(dev.abs() < 0.01, "{name} at {t} K: {} vs {reference}", cp.cp(t));
        }
    }
}

/// Methane at 1000 K, outside the reference equation's range: three independent sources disagree (VALIDATION V002
/// amendment). Recorded, not blocking: NIST-JANAF (Chase 1998, Shomate fit, reviewed 1961) 71.79; Setzmann-Wagner
/// ideal-gas part extrapolated from 625 K 72.80; NASA Glenn (Gurvich 1991, the database) 73.68 J/(mol K).
#[test]
fn methane_1000k_three_sources() {
    let cp = Database::builtin()
        .find("Methane")
        .unwrap()
        .cp_ig
        .unwrap()
        .value
        .cp(1000.0);
    println!("Methane at 1000 K: database {cp:.4}; JANAF 71.79; Setzmann-Wagner (extrapolated) 72.80 J/(mol K)");
    assert!((cp - 73.68).abs() < 0.01, "the database value changed: {cp}");
}
