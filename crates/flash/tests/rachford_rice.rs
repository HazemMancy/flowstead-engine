//! Rachford-Rice (task M3-1), done-when of docs/STATUS.md: property tests: monotonic `f`, root in window,
//! 1e-15 residual, `beta` near 0 and 1 to full precision.
#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp, reason = "test file")]

use fs_flash::{
    FlashError, Formulation, RachfordRice, RachfordRiceOptions, RachfordRiceSolution, rachford_rice, rachford_rice_f,
};
use fs_numerics::math;

const EPS: f64 = f64::EPSILON;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64) / ((1_u64 << 53) as f64)
    }
    /// Log-uniform between lo and hi.
    fn log(&mut self, lo: f64, hi: f64) -> f64 {
        math::exp(math::ln(lo) + self.next() * (math::ln(hi) - math::ln(lo)))
    }
}

// ---- double-double arithmetic for the reference root (Dekker 1971; no FMA) ---------------------------------------

#[derive(Clone, Copy, Debug)]
struct Dd(f64, f64);

fn two_sum(a: f64, b: f64) -> Dd {
    let s = a + b;
    let bb = s - a;
    Dd(s, (a - (s - bb)) + (b - bb))
}
fn split(a: f64) -> (f64, f64) {
    let t = 134_217_729.0 * a;
    let hi = t - (t - a);
    (hi, a - hi)
}
fn two_prod(a: f64, b: f64) -> Dd {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    Dd(p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}
fn add(a: Dd, b: Dd) -> Dd {
    let s = two_sum(a.0, b.0);
    let e = s.1 + a.1 + b.1;
    two_sum(s.0, e)
}
fn neg(a: Dd) -> Dd {
    Dd(-a.0, -a.1)
}
fn mul(a: Dd, b: Dd) -> Dd {
    let p = two_prod(a.0, b.0);
    two_sum(p.0, p.1 + a.0 * b.1 + a.1 * b.0)
}
fn div(a: Dd, b: Dd) -> Dd {
    let q1 = a.0 / b.0;
    let r = add(a, neg(mul(Dd(q1, 0.0), b)));
    let q2 = r.0 / b.0;
    let r = add(r, neg(mul(Dd(q2, 0.0), b)));
    let q3 = r.0 / b.0;
    add(two_sum(q1, q2), Dd(q3, 0.0))
}
fn d(x: f64) -> Dd {
    Dd(x, 0.0)
}

/// f(beta) of the f64 inputs, evaluated in double-double (normalised z).
fn f_dd(z: &[f64], k: &[f64], beta: Dd) -> Dd {
    let mut zs = d(0.0);
    for zi in z {
        zs = add(zs, d(*zi));
    }
    let mut s = d(0.0);
    for (zi, ki) in z.iter().zip(k) {
        if *zi > 0.0 {
            let c = add(d(*ki), d(-1.0));
            let den = add(d(1.0), mul(beta, c));
            s = add(s, div(mul(div(d(*zi), zs), c), den));
        }
    }
    s
}

/// The root of the f64 problem to about 1e-30, by bisection in double-double on the solver's bracket (widened
/// by 1e-12 so that the solver's own bracket is not trusted). Returns beta and 1 - beta.
fn reference(z: &[f64], k: &[f64], bracket: (f64, f64)) -> (Dd, Dd) {
    let w = 1e-12 * (bracket.1 - bracket.0).max(1e-300);
    let (mut a, mut b) = (d(bracket.0 - w), d(bracket.1 + w));
    // Keep inside the asymptotes.
    let kmax = k
        .iter()
        .zip(z)
        .filter(|(_, z)| **z > 0.0)
        .map(|(k, _)| *k)
        .fold(f64::NEG_INFINITY, f64::max);
    let kmin = k
        .iter()
        .zip(z)
        .filter(|(_, z)| **z > 0.0)
        .map(|(k, _)| *k)
        .fold(f64::INFINITY, f64::min);
    let (wlo, whi) = (1.0 / (1.0 - kmax), 1.0 / (1.0 - kmin));
    if a.0 <= wlo {
        a = d(bracket.0);
    }
    if b.0 >= whi {
        b = d(bracket.1);
    }
    for _ in 0..220 {
        let m = mul(add(a, b), d(0.5));
        if f_dd(z, k, m).0 > 0.0 {
            a = m;
        } else {
            b = m;
        }
    }
    let beta = mul(add(a, b), d(0.5));
    (beta, add(d(1.0), neg(beta)))
}

fn two_phase(z: &[f64], k: &[f64]) -> RachfordRiceSolution {
    match rachford_rice(z, k, &RachfordRiceOptions::default()).unwrap() {
        RachfordRice::TwoPhase(s) => s,
        other => panic!("{other:?} for z {z:?} K {k:?}"),
    }
}

/// The forward-error bound of the smaller phase fraction for the formulation that was solved: rounding of the
/// terms of g (each term's error grows with |u c_i| / |1 + u c_i|, the cancellation in its denominator), summed,
/// divided by |g'| at the root (first-order condition number), plus rounding of the result itself.
fn bound(z: &[f64], k: &[f64], s: &RachfordRiceSolution) -> f64 {
    let zs: f64 = z.iter().sum();
    let u = match s.formulation {
        Formulation::VapourFraction => s.beta,
        Formulation::LiquidFraction => s.liquid,
    };
    let (mut terms, mut dg) = (0.0, 0.0);
    for (zi, ki) in z.iter().zip(k) {
        if *zi > 0.0 {
            let c = match s.formulation {
                Formulation::VapourFraction => ki - 1.0,
                Formulation::LiquidFraction => (1.0 - ki) / ki,
            };
            let den = 1.0 + u * c;
            let t = zi / zs * c / den;
            terms += t.abs() * (1.0 + (u * c).abs() / den.abs());
            dg += t * c / den;
        }
    }
    // (n + 8) eps: summation of n terms (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., 4.2)
    // plus the few roundings of each term, including that of 1/K in the liquid form.
    let n = z.iter().filter(|v| **v > 0.0).count() as f64;
    (n + 8.0) * EPS * terms / dg.abs() + 4.0 * EPS * u.abs() + f64::MIN_POSITIVE
}

fn check_solution(z: &[f64], k: &[f64], s: &RachfordRiceSolution, label: &str) {
    let o = RachfordRiceOptions::default();
    // Root in the window and in the bracket; the bracket inside the asymptotes.
    let present = || k.iter().zip(z).filter(|(_, z)| **z > 0.0).map(|(k, _)| *k);
    let kmax = present().fold(f64::NEG_INFINITY, f64::max);
    let kmin = present().fold(f64::INFINITY, f64::min);
    let (wlo, whi) = (1.0 / (1.0 - kmax), 1.0 / (1.0 - kmin));
    assert!(
        wlo < s.bracket.0 && s.bracket.1 < whi,
        "{label}: bracket {:?} window ({wlo}, {whi})",
        s.bracket
    );
    assert!(
        s.bracket.0 <= s.beta && s.beta <= s.bracket.1,
        "{label}: beta {} bracket {:?}",
        s.beta,
        s.bracket
    );
    // Residual (vapour form, relative to the size of its terms) and the two fractions consistent.
    let zs: f64 = z.iter().sum();
    let terms: f64 = z
        .iter()
        .zip(k)
        .filter(|(z, _)| **z > 0.0)
        .map(|(zi, ki)| (zi / zs * (ki - 1.0) / (1.0 + s.beta * (ki - 1.0))).abs())
        .sum();
    // 1e-15, or what f64 allows at the root: the rounding of the terms (cancellation in each denominator
    // included) plus the slope times the spacing of f64 numbers at beta (a root next to a pole of a negative
    // flash has |f'| large).
    let (_, df) = rachford_rice_f(z, k, s.beta);
    let n = z.iter().filter(|v| **v > 0.0).count() as f64;
    let floor = (n + 8.0) * EPS * terms * (1.0 + s.beta.abs()) + 2.0 * df.abs() * EPS * s.beta.abs().max(1.0);
    assert!(
        s.residual.abs() <= o.f_tol.max(floor),
        "{label}: residual {:e} floor {floor:e} beta {}",
        s.residual,
        s.beta
    );
    assert!(
        (s.beta + s.liquid - 1.0).abs() <= 2.0 * EPS * s.beta.abs().max(1.0),
        "{label}"
    );
    // Compositions: positive, normalised, zero where z is zero; material balance.
    let (sx, sy): (f64, f64) = (s.x.iter().sum(), s.y.iter().sum());
    assert!(
        (sx - 1.0).abs() < 1e-14 && (sy - 1.0).abs() < 1e-14,
        "{label}: {sx} {sy}"
    );
    for (i, &zi) in z.iter().enumerate() {
        let (xi, yi) = (s.x[i], s.y[i]);
        if zi == 0.0 {
            assert!(xi == 0.0 && yi == 0.0);
        } else {
            assert!(xi > 0.0 && yi > 0.0, "{label}: x {:?} y {:?}", s.x, s.y);
            let mb = s.liquid * xi + s.beta * yi;
            let scale = (s.liquid * xi).abs() + (s.beta * yi).abs();
            assert!(
                (mb - zi / zs).abs() <= 1e-13 * scale.max(zi / zs),
                "{label}: balance {i}"
            );
        }
    }
    // Precision of the smaller fraction against the double-double root.
    let (b_ref, l_ref) = reference(z, k, s.bracket);
    let lim = bound(z, k, s);
    let (ours, theirs) = match s.formulation {
        Formulation::VapourFraction => (s.beta, b_ref),
        Formulation::LiquidFraction => (s.liquid, l_ref),
    };
    let err = add(d(ours), neg(theirs)).0.abs();
    assert!(
        err <= lim,
        "{label}: {:?}: error {err:e} above the bound {lim:e} (value {ours:e})",
        s.formulation
    );
    assert!(s.iterations <= 100);
}

fn random_case(rng: &mut Rng, n: usize, spread: f64) -> (Vec<f64>, Vec<f64>) {
    loop {
        let z: Vec<f64> = (0..n).map(|_| 1e-3 + rng.next()).collect();
        let k: Vec<f64> = (0..n).map(|_| rng.log(1.0 / spread, spread)).collect();
        if k.iter().any(|k| *k > 1.0) && k.iter().any(|k| *k < 1.0) {
            return (z, k);
        }
    }
}

#[test]
fn f_is_monotonic_between_its_asymptotes() {
    let mut rng = Rng(0xA11CE);
    for case in 0..500 {
        let n = 2 + case % 9;
        let (z, k) = random_case(&mut rng, n, 1e3);
        let kmax = k.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let kmin = k.iter().copied().fold(f64::INFINITY, f64::min);
        let (wlo, whi) = (1.0 / (1.0 - kmax), 1.0 / (1.0 - kmin));
        let mut prev = f64::INFINITY;
        for j in 1..400 {
            let b = wlo + (whi - wlo) * j as f64 / 400.0;
            let (f, df) = rachford_rice_f(&z, &k, b);
            assert!(df < 0.0, "case {case}: f' = {df} at {b}");
            assert!(f < prev, "case {case}: f not decreasing at {b}");
            prev = f;
        }
    }
}

/// More cases: `SEED=<u64> NCASES=<n> cargo test --release -p fs-flash --test rachford_rice random_cases`.
#[test]
fn random_cases_root_in_window_residual_and_precision() {
    let mut rng = Rng(std::env::var("SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0xBEEF));
    let mut forms = [0usize; 2];
    let mut negative = 0;
    for case in 0..std::env::var("NCASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(3000)
    {
        let n = 2 + case % 14;
        let spread = [3.0, 1e2, 1e5][case % 3];
        let (z, k) = random_case(&mut rng, n, spread);
        let s = two_phase(&z, &k);
        forms[usize::from(s.formulation == Formulation::LiquidFraction)] += 1;
        negative += usize::from(!(0.0..=1.0).contains(&s.beta));
        check_solution(&z, &k, &s, &format!("case {case}"));
    }
    println!(
        "vapour form {}, liquid form {}, roots outside [0, 1]: {negative}",
        forms[0], forms[1]
    );
    assert!(
        forms[0] > 300 && forms[1] > 300 && negative > 100,
        "{forms:?} {negative}"
    );
}

/// Feeds built from a chosen root: beta = 1e-k and 1 - 1e-k for k = 2 to 15 (and their negatives outside
/// [0, 1]). The smaller fraction must come out with the full precision its conditioning allows.
#[test]
fn beta_near_zero_and_one_to_full_precision() {
    let mut rng = Rng(0xC0FFEE);
    for e in 2..=15 {
        let tiny = math::pow(10.0, -f64::from(e));
        for target in [tiny, -tiny, 1.0 - tiny, 1.0 + tiny] {
            for trial in 0..20 {
                let n = 3 + trial % 6;
                let mut k: Vec<f64> = (0..n).map(|_| rng.log(1e-3, 1e3)).collect();
                k[0] = 5.0 + rng.next();
                k[1] = 0.05 * (1.0 + rng.next());
                // Phase compositions with sum x = sum y = 1 (y = K x): free x for components 2.., then x0, x1 from
                // the two sums. Retry until both are positive.
                let mut x: Vec<f64> = vec![0.0; n];
                let mut ok = false;
                for _ in 0..100 {
                    let scale = 0.3 * rng.next();
                    for v in x.iter_mut().skip(2) {
                        *v = scale * rng.next() / n as f64;
                    }
                    let a: f64 = 1.0 - x[2..].iter().sum::<f64>();
                    let b: f64 = 1.0 - (2..n).map(|i| k[i] * x[i]).sum::<f64>();
                    x[0] = (b - k[1] * a) / (k[0] - k[1]);
                    x[1] = a - x[0];
                    if x[0] > 0.0 && x[1] > 0.0 {
                        ok = true;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                // z_i = x_i (1 + beta (K_i - 1)) for the target beta, written with the small fraction so that the
                // feed itself carries it: near 1, 1 + beta c = K - L c.
                let small = if target < 0.5 { target } else { 1.0 - target };
                let z: Vec<f64> = (0..n)
                    .map(|i| {
                        let c = k[i] - 1.0;
                        x[i] * if target < 0.5 {
                            1.0 + small * c
                        } else {
                            k[i] - small * c
                        }
                    })
                    .collect();
                if z.iter().any(|v| !(*v > 0.0)) {
                    continue;
                }
                let s = two_phase(&z, &k);
                let label = format!("target {target:e} trial {trial}");
                check_solution(&z, &k, &s, &label);
                let got = if target < 0.5 { s.beta } else { s.liquid };
                // The feed was rounded to f64, which moves the root by up to about the conditioning bound; beyond
                // that the small fraction must be recovered (the solver's own error, against the exact root of the
                // rounded problem, is checked in check_solution).
                let cond = bound(&z, &k, &s);
                assert!(
                    (got - small).abs() <= 1e-9 * small.abs() + 4.0 * cond,
                    "{label}: {got:e} {small:e} bound {cond:e}"
                );
                if target > 0.5 {
                    assert_eq!(s.formulation, Formulation::LiquidFraction, "{label}");
                } else {
                    assert_eq!(s.formulation, Formulation::VapourFraction, "{label}");
                }
            }
        }
    }
}

#[test]
fn no_two_phase_root_when_every_k_is_on_one_side() {
    let o = RachfordRiceOptions::default();
    assert_eq!(
        rachford_rice(&[0.5, 0.5], &[2.0, 1.5], &o).unwrap(),
        RachfordRice::AllAboveOne
    );
    assert_eq!(
        rachford_rice(&[0.5, 0.5], &[0.2, 0.9], &o).unwrap(),
        RachfordRice::AllBelowOne
    );
    assert_eq!(
        rachford_rice(&[0.5, 0.5], &[1.0, 1.5], &o).unwrap(),
        RachfordRice::AllAboveOne
    );
    // Only present components count: K < 1 of an absent component does not make a root.
    assert_eq!(
        rachford_rice(&[0.5, 0.5, 0.0], &[2.0, 1.5, 0.1], &o).unwrap(),
        RachfordRice::AllAboveOne
    );
    // All K = 1: no split.
    assert_eq!(
        rachford_rice(&[0.5, 0.5], &[1.0, 1.0], &o).unwrap(),
        RachfordRice::AllAboveOne
    );
}

#[test]
fn negative_flash_roots_are_returned() {
    // [WM89]: roots outside [0, 1] are kept, with positive x and y.
    for (z, k) in [([0.95, 0.05], [1.02, 0.5]), ([0.05, 0.95], [20.0, 0.99])] {
        let s = two_phase(&z, &k);
        assert!(!(0.0..=1.0).contains(&s.beta), "{s:?}");
        check_solution(&z, &k, &s, "negative flash");
    }
}

#[test]
fn absent_and_k_equal_one_components() {
    let z = [0.3, 0.0, 0.3, 0.4];
    let k = [3.0, 7.0, 1.0, 0.2];
    let s = two_phase(&z, &k);
    check_solution(&z, &k, &s, "absent and K = 1");
    // The K = 1 component has x = y.
    assert!((s.x[2] - s.y[2]).abs() < 1e-15);
    // An absent component's K need not be valid.
    let s2 = two_phase(&[0.3, 0.0, 0.3, 0.4], &[3.0, f64::NAN, 1.0, 0.2]);
    assert_eq!(s2.beta, s.beta);
}

#[test]
fn warm_start_finds_the_same_root_and_is_deterministic() {
    let mut rng = Rng(0xD1CE);
    for _ in 0..200 {
        let (z, k) = random_case(&mut rng, 6, 1e2);
        let cold = two_phase(&z, &k);
        let again = two_phase(&z, &k);
        assert_eq!(cold, again);
        for start in [cold.beta + 1e-3, cold.beta - 0.2, 0.5, -100.0] {
            let o = RachfordRiceOptions {
                beta_start: Some(start),
                ..Default::default()
            };
            let RachfordRice::TwoPhase(w) = rachford_rice(&z, &k, &o).unwrap() else {
                panic!()
            };
            let lim = 2.0 * bound(&z, &k, &cold);
            assert!(
                (w.beta - cold.beta).abs() <= lim.max(4.0 * EPS * cold.beta.abs()),
                "{} {}",
                w.beta,
                cold.beta
            );
        }
        // Newton from the midpoint converges in few iterations.
        assert!(cold.iterations <= 40, "{}", cold.iterations);
    }
}

#[test]
fn bad_input_is_a_typed_error() {
    let o = RachfordRiceOptions::default();
    let bad: [(&[f64], &[f64]); 6] = [
        (&[0.5], &[2.0, 0.5]),
        (&[], &[]),
        (&[0.5, -0.5], &[2.0, 0.5]),
        (&[0.5, f64::NAN], &[2.0, 0.5]),
        (&[0.5, 0.5], &[0.0, 2.0]),
        (&[0.0, 0.0], &[2.0, 0.5]),
    ];
    for (z, k) in bad {
        assert!(
            matches!(rachford_rice(z, k, &o), Err(FlashError::InvalidInput { .. })),
            "{z:?} {k:?}"
        );
    }
    let tight = RachfordRiceOptions {
        max_iterations: 1,
        f_tol: 0.0,
        x_tol: 0.0,
        ..Default::default()
    };
    assert!(matches!(
        rachford_rice(&[0.5, 0.5], &[3.0, 0.2], &tight),
        Err(FlashError::NotConverged { .. })
    ));
}

/// Newton keeps its pace: over 20 000 random cases (in and outside [0, 1]) no root needs more than 12
/// iterations (worst 9 in 200 000 cases on 2026-11-15, after D60's two changes; 56 before).
#[test]
fn iteration_count_stays_small() {
    let mut rng = Rng(7);
    let mut worst = 0;
    for case in 0..20_000 {
        let n = 2 + case % 14;
        let spread = [3.0, 1e2, 1e5][case % 3];
        let (z, k) = random_case(&mut rng, n, spread);
        worst = worst.max(two_phase(&z, &k).iterations);
    }
    assert!(worst <= 12, "{worst}");
}
