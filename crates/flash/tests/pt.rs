//! PT flash (task M3-3). Exact values: docs/VALIDATION.md V021 to V025 (validation/reference/cubic_reference.py).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::needless_range_loop,
    reason = "test file; loops index several parallel arrays"
)]

use fs_flash::{FlashError, FlashOptions, PtFlash, Route, StabilityOptions, flash_pt, pure_saturation, stability, tm};
use fs_numerics::math;
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, PhaseLabel, RootChoice, ThermoModel};

fn k(tc: f64, pc: f64, omega: f64) -> CubicConstants {
    CubicConstants {
        tc,
        pc,
        omega,
        water: false,
    }
}
const C1: (f64, f64, f64) = (190.564, 4_599_200.0, 0.011_42);
const C2: (f64, f64, f64) = (305.322, 4_872_200.0, 0.0995);
const C3: (f64, f64, f64) = (369.89, 4_251_200.0, 0.1521);
const NC4: (f64, f64, f64) = (425.125, 3_796_000.0, 0.201);
const CO2: (f64, f64, f64) = (304.1282, 7_377_300.0, 0.223_94);

fn eos(family: EosFamily, c: &[(f64, f64, f64)], kij: &[(usize, usize, f64)]) -> CubicEos {
    let mut cfg = EosConfig::new(family, c.len());
    for &(i, j, v) in kij {
        cfg.kij.set(i, j, v, 0.0, 0.0).unwrap();
    }
    CubicEos::new(c.iter().map(|&(a, b, w)| k(a, b, w)).collect(), cfg).unwrap()
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a} against {b}");
}

/// The identities every two-phase result must satisfy (THERMO-DESIGN 12 item 9).
fn check_two_phase(e: &CubicEos, z: &[f64], r: &PtFlash) {
    assert_eq!(r.phases.len(), 2);
    let (v, l) = (&r.phases[0], &r.phases[1]);
    assert_eq!((v.label, l.label), (PhaseLabel::Vapour, PhaseLabel::Liquid));
    assert!(v.eval.v / e.covolume(&v.x) >= l.eval.v / e.covolume(&l.x)); // D163
    assert!(v.fraction > 0.0 && l.fraction > 0.0);
    close(v.fraction + l.fraction, 1.0, 1e-14, "fractions");
    assert_eq!(r.beta, v.fraction);
    let zs: f64 = z.iter().sum();
    for i in 0..z.len() {
        close(
            v.fraction * v.x[i] + l.fraction * l.x[i],
            z[i] / zs,
            1e-12,
            "material balance",
        );
        if z[i] > 0.0 {
            let f = math::ln(v.x[i]) + v.eval.ln_phi[i] - math::ln(l.x[i]) - l.eval.ln_phi[i];
            assert!(f.abs() < 1e-10, "fugacity of {i}: {f:e}");
        }
    }
    assert!(r.diagnostics.dg < 0.0, "dG {}", r.diagnostics.dg);
    assert!(r.diagnostics.residual < 1e-10);
    // Each phase is itself the lower-Gibbs root at its composition.
    for ph in &r.phases {
        let m = e.eval(r.t, r.p, &ph.x, RootChoice::MinGibbs).unwrap();
        assert_eq!(m.z, ph.eval.z);
    }
}

#[test]
fn v021_v022_pure_saturation() {
    // (family, constants, T, P_sat, Z^L, Z^V)
    let cases = [
        (
            EosFamily::PengRobinson,
            C3,
            300.0,
            997_429.80,
            0.034_665_670_5,
            0.815_248_935_6,
        ),
        (
            EosFamily::Srk,
            C3,
            300.0,
            1_008_665.23,
            0.039_778_935_4,
            0.823_318_033_4,
        ),
        (
            EosFamily::PengRobinson,
            CO2,
            280.0,
            4_159_668.87,
            0.092_335_318_9,
            0.641_226_631_5,
        ),
        (
            EosFamily::Srk,
            CO2,
            280.0,
            4_198_958.08,
            0.105_363_053_8,
            0.657_730_383_4,
        ),
    ];
    for (family, c, t, p, zl, zv) in cases {
        let e = eos(family, &[c], &[]);
        let s = pure_saturation(&e, t, 0).unwrap().unwrap();
        close(s.p, p, 1e-8 * p, "P_sat");
        close(s.liquid.z, zl, 1e-9, "Z^L");
        close(s.vapour.z, zv, 1e-9, "Z^V");
        assert!((s.liquid.ln_phi[0] - s.vapour.ln_phi[0]).abs() < 1e-12);
        assert!(s.iterations < 20, "{}", s.iterations);
        // The flash on either side of the saturation pressure, and on it.
        let o = FlashOptions::default();
        let above = flash_pt(&e, t, s.p * 1.001, &[1.0], &o).unwrap();
        let below = flash_pt(&e, t, s.p * 0.999, &[1.0], &o).unwrap();
        assert_eq!(
            (above.phases.len(), above.phases[0].label, above.beta),
            (1, PhaseLabel::Liquid, 0.0)
        );
        assert_eq!(
            (below.phases.len(), below.phases[0].label, below.beta),
            (1, PhaseLabel::Vapour, 1.0)
        );
        assert_eq!(above.diagnostics.route, Route::Pure);
        let on = flash_pt(&e, t, s.p, &[1.0], &o).unwrap();
        assert_eq!(on.phases.len(), 1);
        assert!(
            on.notes.iter().any(|n| n.contains("saturation pressure")),
            "{:?}",
            on.notes
        );
    }
}

#[test]
fn pure_saturation_over_the_whole_range() {
    // From Tr = 0.3 to within 1e-6 of Tc: equal fugacities, pressure rising with T and below Pc.
    for family in [EosFamily::PengRobinson, EosFamily::Srk] {
        for c in [C1, C3, NC4, CO2] {
            let e = eos(family, &[c], &[]);
            let mut prev = 0.0;
            for tr in [
                0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999, 0.9999, 0.999_99, 0.999_999,
            ] {
                let s = pure_saturation(&e, tr * c.0, 0)
                    .unwrap()
                    .unwrap_or_else(|| panic!("{family:?} Tr {tr}"));
                assert!(s.p > prev && s.p < c.1, "{family:?} Tr {tr}: {}", s.p);
                assert!(s.liquid.z < s.vapour.z);
                assert!(
                    (s.liquid.ln_phi[0] - s.vapour.ln_phi[0]).abs() < 1e-11,
                    "{family:?} Tr {tr}"
                );
                prev = s.p;
            }
            assert!(pure_saturation(&e, c.0, 0).unwrap().is_none());
            assert!(pure_saturation(&e, 1.5 * c.0, 0).unwrap().is_none());
            // Supercritical: one phase, no error.
            let r = flash_pt(&e, 1.2 * c.0, 2.0 * c.1, &[1.0], &FlashOptions::default()).unwrap();
            assert_eq!(r.phases.len(), 1);
        }
    }
}

#[test]
fn v023_c1_c2_c3() {
    let z = [0.80, 0.15, 0.05];
    let cases = [
        (
            EosFamily::PengRobinson,
            0.944_291_384_3,
            [0.290_398_615_4, 0.354_012_311_0, 0.355_589_073_6],
            [0.830_064_012_2, 0.137_964_262_3, 0.031_971_725_5],
            Some((0.095_173_407_3, 0.788_491_312_7)),
        ),
        (
            EosFamily::Srk,
            0.943_029_988_7,
            [0.283_760_889_0, 0.355_907_093_4, 0.360_332_017_6],
            [0.831_186_864_0, 0.137_560_809_8, 0.031_252_326_3],
            None,
        ),
    ];
    for (family, beta, x, y, zz) in cases {
        let e = eos(family, &[C1, C2, C3], &[]);
        let r = flash_pt(&e, 233.15, 3.0e6, &z, &FlashOptions::default()).unwrap();
        check_two_phase(&e, &z, &r);
        close(r.beta, beta, 1e-8, "beta");
        for i in 0..3 {
            close(r.phases[1].x[i], x[i], 1e-8, "x");
            close(r.phases[0].x[i], y[i], 1e-8, "y");
        }
        if let Some((zl, zv)) = zz {
            close(r.phases[1].eval.z, zl, 1e-8, "Z^L");
            close(r.phases[0].eval.z, zv, 1e-8, "Z^V");
        }
        println!("{family:?}: {:?}", r.diagnostics.route);
        // 300 K: stable, one phase, vapour.
        let one = flash_pt(&e, 300.0, 3.0e6, &z, &FlashOptions::default()).unwrap();
        assert_eq!(
            (one.phases.len(), one.phases[0].label, one.beta),
            (1, PhaseLabel::Vapour, 1.0)
        );
        assert_eq!(one.diagnostics.route, Route::SinglePhase);
        assert!(one.diagnostics.stability.as_ref().unwrap().is_stable());
    }
}

#[test]
fn v025_methane_n_butane_near_critical_region() {
    let e = eos(EosFamily::PengRobinson, &[C1, NC4], &[(0, 1, 0.0133)]);
    let z = [0.5, 0.5];
    let r = flash_pt(&e, 310.93, 6.895e6, &z, &FlashOptions::default()).unwrap();
    check_two_phase(&e, &z, &r);
    close(r.beta, 0.313_556_246_2, 1e-8, "beta");
    let (x, y) = ([0.328_105_564_3, 0.671_894_435_7], [0.876_314_817_9, 0.123_685_182_1]);
    let (pl, pv) = (
        [0.877_431_137_7, -2.754_705_696_2],
        [-0.104_958_870_8, -1.062_343_941_2],
    );
    for i in 0..2 {
        close(r.phases[1].x[i], x[i], 1e-8, "x");
        close(r.phases[0].x[i], y[i], 1e-8, "y");
        close(r.phases[1].eval.ln_phi[i], pl[i], 1e-8, "ln phi L");
        close(r.phases[0].eval.ln_phi[i], pv[i], 1e-8, "ln phi V");
    }
}

// ---- random mixtures ---------------------------------------------------------------------------------------------

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64) / ((1_u64 << 53) as f64)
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

fn db_eos(names: &[&str], family: EosFamily) -> CubicEos {
    let set = fs_components::ComponentSet::from_names(fs_components::Database::builtin(), names).unwrap();
    CubicEos::from_set(&set, family).unwrap()
}

fn random_state(rng: &mut Rng, nc: usize, case: usize) -> (Vec<&'static str>, EosFamily, Vec<f64>, f64, f64) {
    let mut names: Vec<&str> = Vec::new();
    while names.len() < nc {
        let n = POOL[((rng.next() * POOL.len() as f64) as usize).min(POOL.len() - 1)];
        if !names.contains(&n) {
            names.push(n);
        }
    }
    let family = if case.is_multiple_of(2) {
        EosFamily::PengRobinson
    } else {
        EosFamily::Srk
    };
    let e = db_eos(&names, family);
    let mut z: Vec<f64> = (0..nc).map(|_| 0.01 + rng.next()).collect();
    let s: f64 = z.iter().sum();
    z.iter_mut().for_each(|v| *v /= s);
    let tpc: f64 = (0..nc).map(|i| z[i] * e.critical(i).tc).sum();
    let mut t = tpc * (0.5 + 0.8 * rng.next());
    // D101 (owner's ruling on D100): CO2-containing states start at CO2's triple point (solid CO2 is not modelled).
    if names.contains(&"Carbon dioxide") {
        let co2 =
            fs_components::ComponentSet::from_names(fs_components::Database::builtin(), &["Carbon dioxide"]).unwrap();
        t = t.max(co2.iter().next().unwrap().tm.as_ref().unwrap().value);
    }
    let p = 2e5 * math::exp(rng.next() * math::ln(75.0));
    (names, family, z, t, p)
}

/// Random mixtures of 2 to 8 database compounds, PR and SRK. Every flash returns a result. Two phases: the
/// identities of `check_two_phase`. One phase: no trial of an independent stability analysis is negative. Then:
/// the same bits on a second run; the same answer from a warm start with the converged K-values and from a
/// deliberately poor one; the same answer with the components in reverse order (THERMO-DESIGN 12 items 8, 9).
/// More cases: `SEED=<u64> NCASES=<n> cargo test --release -p fs-flash --test pt random_mixtures`.
#[test]
fn random_mixtures() {
    let mut rng = Rng(std::env::var("SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0xF1A5_0003));
    let n_cases = std::env::var("NCASES").ok().and_then(|v| v.parse().ok()).unwrap_or(400);
    let (mut two, mut one) = (0, 0);
    let mut routes = std::collections::BTreeMap::new();
    for case in 0..n_cases {
        let nc = 2 + case % 7;
        let (names, family, z, t, p) = random_state(&mut rng, nc, case);
        let e = db_eos(&names, family);
        let label = format!("case {case}: {names:?} {family:?} T {t} P {p} z {z:?}");
        let o = FlashOptions::default();
        let r = flash_pt(&e, t, p, &z, &o).unwrap_or_else(|err| panic!("{label}: {err}"));
        *routes.entry(format!("{:?}", r.diagnostics.route)).or_insert(0) += 1;
        assert_eq!(r, flash_pt(&e, t, p, &z, &o).unwrap(), "{label}: not deterministic");
        if r.phases.len() == 2 {
            two += 1;
            check_two_phase(&e, &z, &r);
            let (v, l) = (&r.phases[0], &r.phases[1]);
            // Warm starts.
            let kv: Vec<f64> = (0..nc).map(|i| v.x[i] / l.x[i]).collect();
            let poor: Vec<f64> = kv.iter().map(|k| k.sqrt()).collect();
            for (what, ks) in [("converged K", kv), ("poor K", poor)] {
                let w = flash_pt(
                    &e,
                    t,
                    p,
                    &z,
                    &FlashOptions {
                        k_start: Some(ks),
                        ..Default::default()
                    },
                )
                .unwrap_or_else(|err| panic!("{label}: warm start ({what}): {err}"));
                assert_eq!(w.phases.len(), 2, "{label}: warm start ({what})");
                // The agreement of two converged states is limited by the conditioning of the equilibrium
                // equations: 1e-10 on the fugacities over the smallest curvature. 1e-7 covers the sample.
                close(w.beta, r.beta, 1e-7, &format!("{label}: beta, warm start ({what})"));
                for i in 0..nc {
                    close(
                        w.phases[0].x[i],
                        v.x[i],
                        1e-7,
                        &format!("{label}: y, warm start ({what})"),
                    );
                }
            }
        } else {
            one += 1;
            let a = stability(&e, t, p, &z, &StabilityOptions::default()).unwrap();
            for tr in &a.trials {
                assert!(
                    tr.tm > -1e-9,
                    "{label}: one phase reported, but a trial has tm {}",
                    tr.tm
                );
            }
            assert!(r.notes.is_empty(), "{label}: {:?}", r.notes);
        }
        // Reverse component order.
        let rn: Vec<&str> = names.iter().rev().copied().collect();
        let rz: Vec<f64> = z.iter().rev().copied().collect();
        let rr = flash_pt(&db_eos(&rn, family), t, p, &rz, &o).unwrap();
        assert_eq!(rr.phases.len(), r.phases.len(), "{label}: reversed order");
        close(rr.beta, r.beta, 1e-7, &format!("{label}: beta, reversed order"));
    }
    println!("{n_cases} cases: {two} two-phase, {one} one-phase; routes {routes:?}");
    assert!(two * 5 >= n_cases && one * 5 >= n_cases, "{two} {one}");
}

/// Binaries against the brute-force tangent-plane scan: one phase exactly where the scan finds nothing negative.
#[test]
fn binaries_against_a_brute_force_scan() {
    let mut rng = Rng(0xB1_0004);
    let mut counts = [0, 0];
    for case in 0..150 {
        let (names, family, z, t, p) = random_state(&mut rng, 2, case);
        let e = db_eos(&names, family);
        let r = flash_pt(&e, t, p, &z, &FlashOptions::default()).unwrap();
        // Smallest tm over a fine scan of trial compositions, each at its best amount: tm = 1 - exp(-tpd).
        let mut smin = f64::INFINITY;
        for j in 1..2000 {
            let a = j as f64 / 2000.0;
            // W = x exp(-tpd) minimises tm along the ray; tm of any W bounds it from above.
            let w1 = tm(&e, t, p, &z, &[a, 1.0 - a]).unwrap();
            smin = smin.min(w1);
        }
        let label = format!("case {case}: {names:?} {family:?} T {t} P {p} z {z:?} scan {smin}");
        if r.phases.len() == 2 {
            counts[0] += 1;
        } else {
            counts[1] += 1;
            assert!(smin > -1e-6, "{label}: one phase, but the scan finds a negative tm");
        }
    }
    assert!(counts[0] >= 20 && counts[1] >= 20, "{counts:?}");
}

#[test]
fn zero_components_and_input_errors() {
    let e = eos(EosFamily::PengRobinson, &[C1, C2, NC4, C3], &[]);
    let o = FlashOptions::default();
    let r = flash_pt(&e, 233.15, 3.0e6, &[0.80, 0.15, 0.0, 0.05], &o).unwrap();
    let e3 = eos(EosFamily::PengRobinson, &[C1, C2, C3], &[]);
    let r3 = flash_pt(&e3, 233.15, 3.0e6, &[0.80, 0.15, 0.05], &o).unwrap();
    assert_eq!(r.beta, r3.beta);
    assert_eq!(r.phases[0].x[2], 0.0);
    assert_eq!(r.phases[1].x[2], 0.0);
    for z in [
        vec![0.5, 0.5],
        vec![0.8, 0.15, 0.0, 0.06],
        vec![0.8, 0.15, f64::NAN, 0.05],
        vec![1.1, -0.1, 0.0, 0.0],
    ] {
        assert!(
            matches!(
                flash_pt(&e, 233.15, 3.0e6, &z, &o),
                Err(FlashError::InvalidInput { .. })
            ),
            "{z:?}"
        );
    }
    assert!(matches!(
        flash_pt(&e3, -5.0, 3.0e6, &[0.8, 0.15, 0.05], &o),
        Err(FlashError::Thermo(_))
    ));
    let bad = FlashOptions {
        k_start: Some(vec![1.0, 2.0]),
        ..Default::default()
    };
    assert!(matches!(
        flash_pt(&e3, 233.15, 3.0e6, &[0.8, 0.15, 0.05], &bad),
        Err(FlashError::InvalidInput { .. })
    ));
}

// ---- V026: near-critical behaviour ---------------------------------------------------------------------------------

/// The highest two-phase pressure at T (to about 0.01 Pa) and the vapour fraction just below it, for a feed that
/// is two-phase at `p_two`.
fn upper_boundary(e: &CubicEos, z: &[f64], t: f64, p_two: f64) -> Option<(f64, f64)> {
    let o = FlashOptions::default();
    let two = |p: f64| flash_pt(e, t, p, z, &o).unwrap_or_else(|err| panic!("T {t:?} P {p:?}: {err}"));
    if two(p_two).phases.len() != 2 {
        return None;
    }
    let (mut lo, mut hi) = (p_two, 4.0e7);
    assert_eq!(two(hi).phases.len(), 1);
    while hi - lo > 0.01 {
        let m = 0.5 * (lo + hi);
        if two(m).phases.len() == 2 {
            lo = m;
        } else {
            hi = m;
        }
    }
    Some((lo, two(lo).beta))
}

/// The critical point of the fixed-composition mixture, located with the flash alone: along the upper boundary of
/// the two-phase region the incipient phase is the less dense one below Tc (bubble point, vapour fraction to 0)
/// and the denser one above it (dew point, vapour fraction to 1). Bisection on T to 1e-4 K.
fn critical_point(e: &CubicEos, z: &[f64], t_bubble: f64, p_two: f64) -> (f64, f64) {
    let side = |t: f64| upper_boundary(e, z, t, p_two).map(|(_, b)| b < 0.5);
    assert_eq!(side(t_bubble), Some(true));
    let mut hi = t_bubble;
    loop {
        hi += 5.0;
        match side(hi) {
            Some(true) => {}
            Some(false) => break,
            None => panic!("no dew branch found above {hi} K at {p_two} Pa"),
        }
    }
    let mut lo = hi - 5.0;
    while hi - lo > 1e-4 {
        let m = 0.5 * (lo + hi);
        if side(m) == Some(true) {
            lo = m;
        } else {
            hi = m;
        }
    }
    let tc = 0.5 * (lo + hi);
    (tc, upper_boundary(e, z, lo, p_two).unwrap().0)
}

/// VALIDATION V026 as far as the flash alone goes (the critical point by the envelope and by Heidemann-Khalil is
/// task M3-5): methane / n-butane 0.5 / 0.5, k_ij 0.0133, PR. A 21 x 21 grid of Tc +- 1 K, Pc +- 50 kPa.
#[test]
fn v026_near_critical_grid() {
    let e = eos(EosFamily::PengRobinson, &[C1, NC4], &[(0, 1, 0.0133)]);
    let z = [0.5, 0.5];
    let (tc, pc) = critical_point(&e, &z, 310.93, 6.895e6);
    println!("critical point by the flash: {tc:.4} K, {pc:.1} Pa");
    assert!(tc > 320.0 && tc < 420.0 && pc > 7e6 && pc < 2e7, "{tc} {pc}");
    let o = FlashOptions::default();
    let (mut two, mut one, mut notes) = (0, 0, 0);
    let mut max_turns = 0;
    let mut routes = std::collections::BTreeMap::new();
    for i in 0..21 {
        let t = tc - 1.0 + 0.1 * i as f64;
        let mut prev: Option<PtFlash> = None;
        let mut betas: Vec<(f64, f64)> = Vec::new();
        for j in 0..21 {
            let p = pc - 5.0e4 + 5.0e3 * j as f64;
            let label = format!("T {t} P {p}");
            // A typed result, never an error.
            let r = flash_pt(&e, t, p, &z, &o).unwrap_or_else(|err| panic!("{label}: {err}"));
            *routes.entry(format!("{:?}", r.diagnostics.route)).or_insert(0) += 1;
            assert_eq!(r, flash_pt(&e, t, p, &z, &o).unwrap(), "{label}: second run differs");
            if r.phases.len() == 2 {
                two += 1;
                check_two_phase(&e, &z, &r);
                let dx: f64 = (0..2).map(|c| (r.phases[0].x[c] - r.phases[1].x[c]).abs()).sum();
                assert!(dx > 1e-6, "{label}: phases not distinct ({dx:e})");
                betas.push((p, r.beta));
            } else {
                one += 1;
                notes += usize::from(!r.notes.is_empty());
                let a = stability(&e, t, p, &z, &StabilityOptions::default()).unwrap();
                for tr in &a.trials {
                    assert!(tr.tm >= -1e-9, "{label}: one phase with tm {}", tr.tm);
                }
            }
            // Warm start from the neighbouring point of the isotherm: the same answer.
            if let Some(n) = &prev
                && n.phases.len() == 2
            {
                let ks: Vec<f64> = (0..2).map(|c| n.phases[0].x[c] / n.phases[1].x[c]).collect();
                let w = flash_pt(
                    &e,
                    t,
                    p,
                    &z,
                    &FlashOptions {
                        k_start: Some(ks),
                        ..Default::default()
                    },
                )
                .unwrap_or_else(|err| panic!("{label}: warm start: {err}"));
                assert_eq!(
                    w.phases.len(),
                    r.phases.len(),
                    "{label}: warm start changes the number of phases"
                );
                if r.phases.len() == 2 {
                    // Near the critical point the curvature of G is small: equal fugacities to 1e-10 fix the
                    // compositions only to about 1e-10 over that curvature.
                    close(w.beta, r.beta, 1e-5, &format!("{label}: beta from a warm start"));
                }
            }
            prev = Some(r);
        }
        // On the two-phase side the vapour fraction varies smoothly along the isotherm: at most one turning
        // point. (V026 first asked for a monotonic variation. That is wrong just above Tc, where the isotherm
        // crosses the retrograde region and the vapour fraction passes through a minimum; amended, D61.)
        let mut turns = 0;
        for w in betas.windows(3) {
            let (d1, d2) = (w[1].1 - w[0].1, w[2].1 - w[1].1);
            turns += usize::from(d1 * d2 < 0.0);
        }
        assert!(
            turns <= 1,
            "T {t}: vapour fraction has {turns} turning points: {betas:?}"
        );
        max_turns = max_turns.max(turns);
    }
    println!(
        "{two} two-phase, {one} one-phase ({notes} with a note); most turning points {max_turns}; routes {routes:?}"
    );
    assert!(two >= 50 && one >= 50, "{two} {one}");
    assert_eq!(notes, 0);
}

/// States within a hair of the bubble-point boundary of the V025 mixture (310.93 K): from 1 kPa to 1e-3 Pa inside
/// it and just outside. Inside: two phases with a vapour fraction falling towards zero in step with the distance
/// (the amount of the incipient phase is resolved down to 1e-9 of the feed), equal fugacities, lower Gibbs
/// energy. Outside: one phase. Never an error. This is where the difference of two Gibbs energies is below
/// their rounding and the decrease is measured from the gradients (D61).
#[test]
fn hair_inside_the_phase_boundary() {
    let e = eos(EosFamily::PengRobinson, &[C1, NC4], &[(0, 1, 0.0133)]);
    let z = [0.5, 0.5];
    let t = 310.93;
    let (pb, _) = upper_boundary(&e, &z, t, 6.895e6).unwrap();
    let o = FlashOptions::default();
    let mut prev = f64::INFINITY;
    let mut routes = std::collections::BTreeMap::new();
    for k in 0..7 {
        let dp = 1e3 * math::pow(10.0, -f64::from(k));
        let r = flash_pt(&e, t, pb - dp, &z, &o).unwrap_or_else(|err| panic!("{dp} Pa inside: {err}"));
        *routes.entry(format!("{:?}", r.diagnostics.route)).or_insert(0) += 1;
        if r.phases.len() == 2 {
            check_two_phase(&e, &z, &r);
            assert!(r.beta < prev, "{dp} Pa inside: beta {} not below {prev}", r.beta);
            prev = r.beta;
        } else {
            // Closer than the boundary was located (0.01 Pa): either answer is right, but it must be clean.
            assert!(dp <= 0.02, "{dp} Pa inside: one phase");
        }
        let out = flash_pt(&e, t, pb + 0.02 + dp, &z, &o).unwrap();
        assert_eq!(out.phases.len(), 1, "{dp} Pa outside");
    }
    println!("smallest vapour fraction resolved {prev:e}; routes {routes:?}");
    assert!(prev < 1e-7, "{prev}");
}

/// The route of last resort on its own: with successive substitution switched off, the flash goes from the
/// stability analysis straight to Newton started from the unstable trial phase. It must reach the same answers.
#[test]
fn newton_from_the_trial_phase_alone() {
    let o = FlashOptions {
        ss_first: 0,
        max_ss: 0,
        ..Default::default()
    };
    let e = eos(EosFamily::PengRobinson, &[C1, C2, C3], &[]);
    let r = flash_pt(&e, 233.15, 3.0e6, &[0.80, 0.15, 0.05], &o).unwrap();
    assert_eq!(r.diagnostics.route, Route::NewtonFromTrial);
    close(r.beta, 0.944_291_384_3, 1e-8, "V023 beta");
    let e = eos(EosFamily::PengRobinson, &[C1, NC4], &[(0, 1, 0.0133)]);
    let r = flash_pt(&e, 310.93, 6.895e6, &[0.5, 0.5], &o).unwrap();
    assert_eq!(r.diagnostics.route, Route::NewtonFromTrial);
    close(r.beta, 0.313_556_246_2, 1e-8, "V025 beta");
    let mut rng = Rng(0x7E57);
    let mut two = 0;
    for case in 0..300 {
        let nc = 2 + case % 7;
        let (names, family, z, t, p) = random_state(&mut rng, nc, case);
        let e = db_eos(&names, family);
        let label = format!("case {case}: {names:?} {family:?} T {t} P {p} z {z:?}");
        let a = flash_pt(&e, t, p, &z, &FlashOptions::default()).unwrap();
        let b = flash_pt(&e, t, p, &z, &o).unwrap_or_else(|err| panic!("{label}: {err}"));
        assert_eq!(a.phases.len(), b.phases.len(), "{label}");
        if b.phases.len() == 2 {
            two += 1;
            assert_eq!(b.diagnostics.route, Route::NewtonFromTrial);
            check_two_phase(&e, &z, &b);
            close(a.beta, b.beta, 1e-7, &label);
        }
    }
    assert!(two >= 60, "{two}");
}
