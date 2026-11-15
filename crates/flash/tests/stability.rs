//! Stability analysis (task M3-2), done-when of docs/STATUS.md: V023 stability values pass; property tests on
//! random mixtures against a brute-force TPD scan for binaries and ternaries.
#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp, reason = "test file")]

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashError, StabilityOptions, StabilityVerdict, TrialOutcome, TrialStart, stability, tm};
use fs_numerics::math;
use fs_thermo::{CubicEos, EosFamily, RootChoice, ThermoModel};

/// Deterministic generator (PCG-style LCG) for reproducible random cases.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64) / ((1_u64 << 53) as f64)
    }
    fn pick<'a>(&mut self, xs: &[&'a str]) -> &'a str {
        xs[((self.next() * xs.len() as f64) as usize).min(xs.len() - 1)]
    }
}

const POOL: &[&str] = &[
    "Methane",
    "Ethane",
    "Propane",
    "N-butane",
    "Isobutane",
    "N-pentane",
    "N-hexane",
    "N-heptane",
    "N-octane",
    "N-decane",
    "Ethylene",
    "Propylene",
    "Benzene",
    "Toluene",
    "Cyclohexane",
    "Nitrogen",
    "Carbon dioxide",
    "Hydrogen sulfide",
];

fn eos(names: &[&str], family: EosFamily) -> CubicEos {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    CubicEos::from_set(&set, family).unwrap()
}

/// tpd(x) = sum x_i [ln x_i + ln phi_i(x) - d_i] (THERMO-DESIGN 7.1), lower-Gibbs root, x on the simplex.
fn tpd(model: &CubicEos, t: f64, p: f64, d: &[f64], x: &[f64]) -> f64 {
    let ev = model.eval(t, p, x, RootChoice::MinGibbs).unwrap();
    let mut s = 0.0;
    for i in 0..x.len() {
        if x[i] > 0.0 {
            s += x[i] * (math::ln(x[i]) + ev.ln_phi[i] - d[i]);
        }
    }
    s
}

fn d_of(model: &CubicEos, t: f64, p: f64, z: &[f64]) -> Vec<f64> {
    let ev = model.eval(t, p, z, RootChoice::MinGibbs).unwrap();
    (0..z.len()).map(|i| math::ln(z[i]) + ev.ln_phi[i]).collect()
}

/// Points of the composition axis for a binary: uniform plus logarithmic near both ends.
fn binary_axis() -> Vec<f64> {
    let mut xs: Vec<f64> = (1..2000).map(|k| k as f64 / 2000.0).collect();
    for k in 0..60 {
        let v = math::pow(10.0, -8.0 + 5.0 * k as f64 / 60.0);
        xs.push(v);
        xs.push(1.0 - v);
    }
    xs
}

/// Minimum of tpd over a brute-force scan of the simplex.
fn scan_min(model: &CubicEos, t: f64, p: f64, z: &[f64]) -> (f64, Vec<f64>) {
    let d = d_of(model, t, p, z);
    let mut best = (f64::INFINITY, Vec::new());
    let mut consider = |x: Vec<f64>| {
        let v = tpd(model, t, p, &d, &x);
        if v < best.0 {
            best = (v, x);
        }
    };
    match z.len() {
        2 => {
            for a in binary_axis() {
                consider(vec![a, 1.0 - a]);
            }
        }
        3 => {
            let n = 120;
            for i in 0..=n {
                for j in 0..=(n - i) {
                    let k = n - i - j;
                    // Keep every component present: tpd is defined on the open simplex.
                    let e = 1e-9;
                    let (a, b, c) = (i as f64 / n as f64, j as f64 / n as f64, k as f64 / n as f64);
                    let s = a + b + c + 3.0 * e;
                    consider(vec![(a + e) / s, (b + e) / s, (c + e) / s]);
                }
            }
        }
        n => panic!("scan_min handles 2 or 3 components, not {n}"),
    }
    best
}

#[test]
fn v023_stability_values() {
    // VALIDATION V023, PR, k_ij = 0, constants of the case file (via the design check, THERMO-DESIGN 7.5) and,
    // here, of the database: the database constants give the same verdict and a tm within 0.002.
    let e = eos(&["Methane", "Ethane", "Propane"], EosFamily::PengRobinson);
    let z = [0.80, 0.15, 0.05];
    let a = stability(&e, 233.15, 3.0e6, &z, &StabilityOptions::default()).unwrap();
    let StabilityVerdict::Unstable { trials } = &a.verdict else {
        panic!("{a:?}")
    };
    assert!((trials[0].tm + 0.2048).abs() < 2e-3, "{}", trials[0].tm);
    assert!(
        stability(&e, 300.0, 3.0e6, &z, &StabilityOptions::default())
            .unwrap()
            .is_stable()
    );
}

/// More cases: `SEED=<u64> NCASES=<n> cargo test --release -p fs-flash --test stability random_mixtures`
/// (4000 extra cases over four seeds all agreed on 2026-11-15).
/// The property test of the done-when: random binaries and ternaries from the database, PR and SRK, over wide
/// T and P. (a) Every "unstable" verdict is proved: the returned W has tm < 0 by the independent `tm`.
/// (b) Every state where the brute-force scan finds tpd < -1e-6 is reported unstable. (c) A stable verdict means
/// the scan finds nothing below -1e-6. (d) The tm of the most negative trial is not above the scan minimum by
/// more than the scan's resolution allows when the scan minimum is well inside the region.
#[test]
fn random_mixtures_against_a_brute_force_scan() {
    let mut rng = Rng(std::env::var("SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0x5EED_0001));
    let mut counts = [0usize; 4]; // unstable agreed, stable agreed, unstable only by us (narrow region), cases
    for case in 0..std::env::var("NCASES").ok().and_then(|v| v.parse().ok()).unwrap_or(240) {
        let nc = if case % 3 == 0 { 3 } else { 2 };
        let mut names: Vec<&str> = Vec::new();
        while names.len() < nc {
            let n = rng.pick(POOL);
            if !names.contains(&n) {
                names.push(n);
            }
        }
        let family = if case % 2 == 0 {
            EosFamily::PengRobinson
        } else {
            EosFamily::Srk
        };
        let e = eos(&names, family);
        // Feed: random point of the simplex, no component below 0.01.
        let mut z: Vec<f64> = (0..nc).map(|_| 0.01 + rng.next()).collect();
        let s: f64 = z.iter().sum();
        z.iter_mut().for_each(|v| *v /= s);
        // T between 0.5 and 1.3 of the mole-averaged Tc, P between 0.2 and 15 MPa (log-uniform).
        let tpc: f64 = (0..nc).map(|i| z[i] * e.critical(i).tc).sum();
        let t = tpc * (0.5 + 0.8 * rng.next());
        let p = 2e5 * math::exp(rng.next() * math::ln(75.0));
        let a = stability(&e, t, p, &z, &StabilityOptions::default()).unwrap();
        let (smin, sx) = scan_min(&e, t, p, &z);
        let label = format!("case {case}: {names:?} {family:?} T {t:.2} K P {p:.0} Pa z {z:?}");
        counts[3] += 1;
        match &a.verdict {
            StabilityVerdict::Unstable { trials } => {
                for u in trials {
                    let v = tm(&e, t, p, &z, &u.w).unwrap();
                    assert!(v < 0.0, "{label}: returned W has tm {v} by the independent tm");
                    assert!(
                        (v - u.tm).abs() < 1e-9 * u.tm.abs().max(1.0),
                        "{label}: tm {v} against {}",
                        u.tm
                    );
                }
                if smin < -1e-6 {
                    counts[0] += 1;
                    // tpd of the scan's best point is a tangent plane distance of a composition; the stationary
                    // point's tm is the minimum of the unconstrained form, which is below the scan's tpd only
                    // when tpd < 0 there: tm_min <= tpd_min (Michelsen 1982, section 2).
                    assert!(
                        trials[0].tm <= smin + 1e-6,
                        "{label}: tm {} against scan {smin}",
                        trials[0].tm
                    );
                } else {
                    counts[2] += 1;
                }
            }
            StabilityVerdict::Stable => {
                assert!(
                    smin >= -1e-6,
                    "{label}: stable, but the scan finds tpd {smin} at {sx:?}"
                );
                counts[1] += 1;
            }
        }
    }
    println!(
        "{} cases: {} unstable (scan agrees), {} stable (scan agrees), {} unstable with a region the scan misses",
        counts[3], counts[0], counts[1], counts[2]
    );
    // The sample must contain both verdicts in quantity, or it tests nothing.
    assert!(counts[0] >= 30 && counts[1] >= 30, "{counts:?}");
}

#[test]
fn zero_components_are_left_out_and_restored() {
    let e = eos(&["Methane", "Ethane", "N-butane", "Propane"], EosFamily::PengRobinson);
    let z = [0.80, 0.15, 0.0, 0.05];
    let a = stability(&e, 233.15, 3.0e6, &z, &StabilityOptions::default()).unwrap();
    let e3 = eos(&["Methane", "Ethane", "Propane"], EosFamily::PengRobinson);
    let b = stability(&e3, 233.15, 3.0e6, &[0.80, 0.15, 0.05], &StabilityOptions::default()).unwrap();
    let (StabilityVerdict::Unstable { trials: ta }, StabilityVerdict::Unstable { trials: tb }) =
        (&a.verdict, &b.verdict)
    else {
        panic!("{a:?}")
    };
    assert_eq!(ta[0].w[2], 0.0);
    assert_eq!(
        [ta[0].w[0], ta[0].w[1], ta[0].w[3]],
        [tb[0].w[0], tb[0].w[1], tb[0].w[2]]
    );
    assert_eq!(ta[0].tm, tb[0].tm);
    // A feed that is not normalised gives the same result as the normalised one.
    let c = stability(&e3, 233.15, 3.0e6, &[8.0, 1.5, 0.5], &StabilityOptions::default()).unwrap();
    let StabilityVerdict::Unstable { trials: tc } = &c.verdict else {
        panic!()
    };
    for (x, y) in tc[0].w.iter().zip(&tb[0].w) {
        assert!((x - y).abs() < 1e-12);
    }
}

#[test]
fn trials_in_the_documented_order_and_deterministic() {
    let e = eos(&["Methane", "Ethane", "Propane"], EosFamily::PengRobinson);
    let z = [0.80, 0.15, 0.05];
    let o = StabilityOptions {
        extra_trials: vec![vec![0.3, 0.35, 0.35]],
        ..Default::default()
    };
    let a = stability(&e, 233.15, 3.0e6, &z, &o).unwrap();
    let starts: Vec<TrialStart> = a.trials.iter().map(|t| t.start).collect();
    assert_eq!(
        starts,
        [
            TrialStart::VapourLike,
            TrialStart::LiquidLike,
            TrialStart::IdealGas,
            TrialStart::Supplied(0)
        ]
    );
    // The supplied liquid-like start finds the same stationary point as the Wilson liquid-like trial.
    let lq = &a.trials[1];
    let sup = &a.trials[3];
    assert_eq!(sup.outcome, TrialOutcome::Converged);
    for (x, y) in lq.w.iter().zip(&sup.w) {
        assert!((x - y).abs() < 1e-8, "{x} {y}");
    }
    // Same request, same bits (ARCHITECTURE 8).
    let b = stability(&e, 233.15, 3.0e6, &z, &o).unwrap();
    assert_eq!(a, b);
    // Converged trials meet the tolerance, within the iteration limit.
    for r in &a.trials {
        if r.outcome == TrialOutcome::Converged {
            assert!(r.residual < 1e-10, "{r:?}");
            assert!(r.ss_iterations + r.newton_iterations <= 100);
        }
    }
}

#[test]
fn trivial_solution_is_recognised() {
    // A gas far from any phase boundary: every trial collapses to the feed.
    let e = eos(&["Methane", "Ethane"], EosFamily::PengRobinson);
    let a = stability(&e, 400.0, 1.0e5, &[0.9, 0.1], &StabilityOptions::default()).unwrap();
    assert!(a.is_stable());
    assert!(a.trials.iter().any(|t| t.outcome == TrialOutcome::Trivial), "{a:?}");
    for t in &a.trials {
        assert!(t.tm > -1e-9, "{t:?}");
    }
}

#[test]
fn liquid_liquid_instability_is_found() {
    // Methane / n-decane 0.9 / 0.1, PR, 186 K, 6 MPa: the feed is a dense single-root fluid (Z 0.22) that splits
    // into two liquid-like phases (trial Z 0.21, nearly pure methane). Found by a search of 2-component grids on
    // 2026-11-15; the brute-force scan agrees.
    let e = eos(&["Methane", "N-decane"], EosFamily::PengRobinson);
    let z = [0.9, 0.1];
    let (t, p) = (186.0, 6.0e6);
    let a = stability(&e, t, p, &z, &StabilityOptions::default()).unwrap();
    let StabilityVerdict::Unstable { trials } = &a.verdict else {
        panic!("{a:?}")
    };
    assert_eq!(a.feed.n_roots, 1);
    assert!(a.feed.z < 0.25);
    let s: f64 = trials[0].w.iter().sum();
    let x: Vec<f64> = trials[0].w.iter().map(|v| v / s).collect();
    let tr = e.eval(t, p, &x, RootChoice::MinGibbs).unwrap();
    assert!(tr.z < 0.25 && tr.n_roots == 1, "{tr:?}");
    assert!(x[0] > 0.99);
    assert!((trials[0].tm + 0.0106).abs() < 5e-4, "{}", trials[0].tm);
    let (smin, _) = scan_min(&e, t, p, &z);
    assert!(smin < -1e-6 && trials[0].tm <= smin + 1e-6, "scan {smin}");
}

#[test]
fn pure_component_is_stable() {
    let e = eos(&["Propane"], EosFamily::PengRobinson);
    for (t, p) in [(250.0, 1e5), (250.0, 5e6), (300.0, 997_000.0), (400.0, 5e6)] {
        let a = stability(&e, t, p, &[1.0], &StabilityOptions::default()).unwrap();
        assert!(a.is_stable(), "{t} {p}: {a:?}");
    }
}

#[test]
fn bad_input_is_a_typed_error() {
    let e = eos(&["Methane", "Ethane"], EosFamily::PengRobinson);
    let o = StabilityOptions::default();
    for z in [vec![1.0], vec![0.5, f64::NAN], vec![0.5, -0.1], vec![0.0, 0.0]] {
        assert!(
            matches!(stability(&e, 300.0, 1e6, &z, &o), Err(FlashError::InvalidInput { .. })),
            "{z:?}"
        );
    }
    assert!(matches!(
        stability(&e, -1.0, 1e6, &[0.5, 0.5], &o),
        Err(FlashError::Thermo(_))
    ));
    let bad = StabilityOptions {
        extra_trials: vec![vec![1.0]],
        ..Default::default()
    };
    assert!(matches!(
        stability(&e, 300.0, 1e6, &[0.5, 0.5], &bad),
        Err(FlashError::InvalidInput { .. })
    ));
    assert!(tm(&e, 300.0, 1e6, &[0.5, 0.5], &[0.0, 0.0]).is_err());
}
