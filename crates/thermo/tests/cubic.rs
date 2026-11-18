//! Cubic equations of state, task M2-1 (THERMO-DESIGN 1.1 to 1.6): Z of VALIDATION V008, V010 to V018 against
//! the reference script, alpha-function derivatives, the water alpha switch, k_ij(T), root selection.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::excessive_precision,
    reason = "test file; constants as the docs print them"
)]

use fs_numerics::consts::R;
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, KijMatrix, PR78_OMEGA_SWITCH, RootChoice, WaterAlpha};

/// The constants fixed by the exact cases (VALIDATION section 2).
fn k(name: &str) -> CubicConstants {
    let (tc, pc, omega) = match name {
        "methane" => (190.564, 4_599_200.0, 0.01142),
        "ethane" => (305.322, 4_872_200.0, 0.0995),
        "propane" => (369.89, 4_251_200.0, 0.1521),
        "n-butane" => (425.125, 3_796_000.0, 0.201),
        "carbon dioxide" => (304.1282, 7_377_300.0, 0.22394),
        "nitrogen" => (126.192, 3_395_800.0, 0.0372),
        _ => panic!("{name}"),
    };
    CubicConstants {
        tc,
        pc,
        omega,
        water: false,
    }
}

fn pure(family: EosFamily, name: &str) -> CubicEos {
    CubicEos::new(vec![k(name)], EosConfig::new(family, 1)).unwrap()
}

fn rel(a: f64, b: f64) -> f64 {
    (a / b - 1.0).abs()
}

/// V008, V010 to V015 (PR) and V016 (SRK): Z of the seven pure states, 1e-8 relative.
#[test]
fn v008_v016_pure_z() {
    let states = [
        ("methane", 300.0, 5e6, 0.9018278227, 0.9239109106),
        ("methane", 200.0, 5e6, 0.5234362129, 0.5534696886),
        ("methane", 250.0, 10e6, 0.6693885210, 0.7089217426),
        ("ethane", 300.0, 3e6, 0.7065514929, 0.7282920404),
        ("propane", 350.0, 1e6, 0.8883133697, 0.8975829763),
        ("carbon dioxide", 320.0, 10e6, 0.3905871799, 0.4168593252),
        ("nitrogen", 150.0, 5e6, 0.6391034741, 0.6729442306),
    ];
    for (name, t, p, z_pr, z_srk) in states {
        for (family, zr) in [(EosFamily::PengRobinson, z_pr), (EosFamily::Srk, z_srk)] {
            let s = pure(family, name).solve(t, p, &[1.0], RootChoice::MinGibbs).unwrap();
            assert!(rel(s.z, zr) < 1e-8, "{family:?} {name} {t} K {p} Pa: Z {} vs {zr}", s.z);
            assert!(rel(s.v, s.z * R * t / p) < 1e-15);
        }
    }
}

/// V017: methane / n-butane 0.5 / 0.5, k_ij = 0.0133, 400 K, 6.895 MPa (PR). V018: lean gas, k_ij = 0.
#[test]
fn v017_v018_mixture_z() {
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, 2);
    cfg.kij.set(0, 1, 0.0133, 0.0, 0.0).unwrap();
    let eos = CubicEos::new(vec![k("methane"), k("n-butane")], cfg).unwrap();
    let s = eos.solve(400.0, 6.895e6, &[0.5, 0.5], RootChoice::MinGibbs).unwrap();
    assert!(rel(s.z, 0.6872593566) < 1e-8, "V017 Z {}", s.z);

    let names = ["nitrogen", "carbon dioxide", "methane", "ethane", "propane"];
    let x = [0.01, 0.02, 0.88, 0.06, 0.03];
    for (family, zr) in [(EosFamily::PengRobinson, 0.8565191337), (EosFamily::Srk, 0.8857013916)] {
        let eos = CubicEos::new(names.iter().map(|n| k(n)).collect(), EosConfig::new(family, 5)).unwrap();
        let s = eos.solve(313.15, 7.0e6, &x, RootChoice::MinGibbs).unwrap();
        assert!(rel(s.z, zr) < 1e-8, "V018 {family:?} Z {}", s.z);
    }
}

/// Exact Omega values (D7): at Tc, Pc the PR and SRK cubics have a triple root Z_c = 0.307401... and 1/3.
#[test]
fn critical_point_is_a_triple_root() {
    for (family, zc) in [
        (EosFamily::PengRobinson, 0.307_401_308_698_830_8),
        (EosFamily::Srk, 1.0 / 3.0),
    ] {
        let c = k("methane");
        let s = pure(family, "methane")
            .solve(c.tc, c.pc, &[1.0], RootChoice::Vapour)
            .unwrap();
        assert!((s.z - zc).abs() < 1e-5, "{family:?}: Z_c {} vs {zc}", s.z);
    }
}

/// Analytical da/dT and d2a/dT2 against central differences, pure and mixed, with a temperature-dependent k_ij.
#[test]
fn alpha_and_mixture_derivatives() {
    for family in [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk] {
        let mut cfg = EosConfig::new(family, 3);
        cfg.kij.set(0, 1, 0.02, 1e-5, 3.0).unwrap();
        cfg.kij.set(1, 2, -0.01, 0.0, 0.0).unwrap();
        // n-decane-like omega above 0.49 exercises the PR78 branch.
        let heavy = CubicConstants {
            tc: 617.7,
            pc: 2.103e6,
            omega: 0.4884 + 0.1,
            water: false,
        };
        let eos = CubicEos::new(vec![k("methane"), k("carbon dioxide"), heavy], cfg).unwrap();
        let x = [0.6, 0.3, 0.1];
        for t in [150.0, 300.0, 700.0, 2500.0] {
            // Central differences: step 1e-5 T for the first derivative, 1e-3 T for the second.
            let m0 = eos.mixture(t, &x);
            let h1 = 1e-5 * t;
            let da = (eos.mixture(t + h1, &x).a - eos.mixture(t - h1, &x).a) / (2.0 * h1);
            let h = 1e-3 * t;
            let (mp, mm) = (eos.mixture(t + h, &x), eos.mixture(t - h, &x));
            let d2a = (mp.a - 2.0 * m0.a + mm.a) / (h * h);
            assert!(rel(m0.da_dt, da) < 1e-6, "{family:?} {t} K: da/dT {} vs {da}", m0.da_dt);
            assert!(
                rel(m0.d2a_dt2, d2a) < 1e-4,
                "{family:?} {t} K: d2a/dT2 {} vs {d2a}",
                m0.d2a_dt2
            );
            // a = sum x_i a_i (the a_i are sum_j x_j a_ij).
            let a2: f64 = x.iter().zip(&m0.a_i).map(|(xi, ai)| xi * ai).sum();
            assert!(rel(a2, m0.a) < 1e-14);
        }
    }
}

fn water(alpha: WaterAlpha) -> CubicEos {
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, 1);
    cfg.water_alpha = alpha;
    CubicEos::new(
        vec![CubicConstants {
            tc: 647.096,
            pc: 22.064e6,
            omega: 0.344_292_084_3,
            water: true,
        }],
        cfg,
    )
    .unwrap()
}

/// THERMO-DESIGN 1.2 check values: sqrt(alpha) 1.07269 just below Tr = 0.85 and about 1.0686 from it (general m;
/// 1.06857 with HYSYS's m_hi); the jump is kept; derivatives are those of the branch.
#[test]
fn water_alpha_switch() {
    let tc = 647.096;
    let ts = 0.85 * tc;
    let ac = 0.457_235_528_921_382_18 * R * R * tc * tc / 22.064e6;
    let sqrt_alpha = |e: &CubicEos, t: f64| (e.a_pure(0, t).0 / ac).sqrt();
    let w = water(WaterAlpha::PR1980);
    let below = sqrt_alpha(&w, ts * (1.0 - 1e-12));
    let above = sqrt_alpha(&w, ts);
    assert!((below - 1.072_685).abs() < 1e-6, "{below}");
    let m = EosFamily::PengRobinson.m(0.344_292_084_3);
    assert!((above - (1.0 + m * (1.0 - 0.85f64.sqrt()))).abs() < 1e-14, "{above}");
    assert!((above - 1.0686).abs() < 1e-3);
    // HYSYS parity (D104): the switch at sqrt(Tr) = 0.922; at 0.85 Tc the option is still on the A,B branch.
    let hysys = water(WaterAlpha::PR1980_HYSYS);
    assert!((sqrt_alpha(&hysys, ts) - sqrt_alpha(&w, ts * (1.0 - 1e-12))).abs() < 1e-9);
    let th = 0.922 * 0.922 * tc;
    let (hy_lo, hy) = (sqrt_alpha(&hysys, th * (1.0 - 1e-12)), sqrt_alpha(&hysys, th));
    assert!((hy - (1.0 + 0.87865 * (1.0 - 0.922))).abs() < 1e-12, "{hy}");
    assert!(
        (hy_lo - (1.008_567_7 + 0.821_54 * (1.0 - 0.922))).abs() < 1e-9,
        "{hy_lo}"
    );
    // a drops by about 0.8 % at the switch.
    assert!(((above / below) * (above / below) - 1.0 + 0.008).abs() < 0.001);
    // Branch derivatives against one-sided differences away from the switch.
    for t in [400.0, 600.0] {
        let h = 1e-4 * t;
        let (a0, da, d2a) = w.a_pure(0, t);
        let (ap, am) = (w.a_pure(0, t + h).0, w.a_pure(0, t - h).0);
        assert!(rel(da, (ap - am) / (2.0 * h)) < 1e-7);
        assert!(rel(d2a, (ap - 2.0 * a0 + am) / (h * h)) < 1e-4);
    }
    // The paper's switch (sqrt(Tr) = 0.85, Tr = 0.7225): the branches nearly join, 1.13180 against 1.13099 (D53).
    let paper = water(WaterAlpha::PR1980_PAPER);
    let tp = 0.7225 * tc;
    let (lo, hi) = (sqrt_alpha(&paper, tp * (1.0 - 1e-12)), sqrt_alpha(&paper, tp));
    assert!(
        (lo - 1.131_799).abs() < 1e-5 && (hi - 1.0 - m * 0.15).abs() < 1e-12,
        "{lo} {hi}"
    );
    assert!((lo / hi - 1.0).abs() < 1e-3);
    // Between the two switches the option and the default differ; outside they are the same.
    assert!(rel(sqrt_alpha(&paper, 500.0), sqrt_alpha(&w, 500.0)) > 1e-3);
    for t in [400.0, 600.0] {
        assert!(rel(sqrt_alpha(&paper, t), sqrt_alpha(&w, t)) < 1e-15);
    }
    // The Soave option is continuous.
    let s = water(WaterAlpha::Soave);
    assert!((sqrt_alpha(&s, ts * (1.0 - 1e-12)) - sqrt_alpha(&s, ts)).abs() < 1e-9);
    // SRK ignores the water alpha: same as Soave.
    let srk = CubicEos::new(
        vec![CubicConstants {
            tc,
            pc: 22.064e6,
            omega: 0.344_292_084_3,
            water: true,
        }],
        EosConfig::new(EosFamily::Srk, 1),
    )
    .unwrap();
    let m_srk = EosFamily::Srk.m(0.344_292_084_3);
    let s_srk = (srk.a_pure(0, 300.0).0 / (0.427_480_233_540_341_40 * R * R * tc * tc / 22.064e6)).sqrt();
    assert!((s_srk - (1.0 + m_srk * (1.0 - (300.0 / tc).sqrt()))).abs() < 1e-14);
}

/// Three roots below the saturation pressure: Vapour, Liquid and MinGibbs pick the right ones. Propane, PR, 300 K:
/// P_sat = 997429.80 Pa (THERMO-DESIGN 8.6 check value): the liquid root wins above it, the vapour root below.
#[test]
fn root_selection() {
    let eos = pure(EosFamily::PengRobinson, "propane");
    for (p, liquid_wins) in [(1.05e6, true), (0.95e6, false)] {
        let v = eos.solve(300.0, p, &[1.0], RootChoice::Vapour).unwrap();
        let l = eos.solve(300.0, p, &[1.0], RootChoice::Liquid).unwrap();
        let g = eos.solve(300.0, p, &[1.0], RootChoice::MinGibbs).unwrap();
        assert_eq!(v.n_roots, 3, "{p}");
        assert!(l.z < 0.1 && v.z > 0.5, "{} {}", l.z, v.z);
        assert_eq!(g.z, if liquid_wins { l.z } else { v.z }, "{p}");
    }
    // Supercritical: one root, every choice returns it.
    let c = pure(EosFamily::PengRobinson, "methane");
    let a = c.solve(300.0, 5e6, &[1.0], RootChoice::Liquid).unwrap();
    assert_eq!(a.n_roots, 1);
    assert_eq!(a.z, c.solve(300.0, 5e6, &[1.0], RootChoice::Vapour).unwrap().z);
}

/// Liquid-like roots at low pressure (Z ~ 1e-4) are accurate: residual of the cubic in v.
#[test]
fn low_pressure_liquid_root() {
    let eos = pure(EosFamily::PengRobinson, "propane");
    let (t, p) = (200.0, 1e3);
    let s = eos.solve(t, p, &[1.0], RootChoice::Liquid).unwrap();
    assert!(s.z < 1e-3, "{}", s.z);
    let (d1, d2) = eos.d();
    let m = &s.mixture;
    let p_back = R * t / (s.v - m.b) - m.a / ((s.v + d1 * m.b) * (s.v + d2 * m.b));
    // P is the difference of two terms of ~1e8 Pa here; agreement to 1e-8 of those terms.
    assert!((p_back - p).abs() < 1e-8 * R * t / (s.v - m.b), "{p_back}");
}

#[test]
fn bad_input_is_refused() {
    let eos = pure(EosFamily::PengRobinson, "methane");
    assert!(eos.solve(-1.0, 1e5, &[1.0], RootChoice::Vapour).is_err());
    assert!(eos.solve(300.0, 1e5, &[0.9], RootChoice::Vapour).is_err());
    assert!(eos.solve(300.0, 1e5, &[1.0, 0.0], RootChoice::Vapour).is_err());
    let mut kij = KijMatrix::zero(2);
    assert!(kij.set(0, 0, 0.1, 0.0, 0.0).is_err());
    assert!(kij.set(0, 2, 0.1, 0.0, 0.0).is_err());
    assert!(CubicEos::new(vec![k("methane")], EosConfig::new(EosFamily::Srk, 2)).is_err());
}

/// PR78 switch (D54, closed by the owner's ruling): Pedersen, Christensen and Shaikh (3rd ed., 2024), p. 108,
/// print omega > 0.49 for Eq. 4.42, as do Whitson and Brule. At 0.49 the PR76 form (Eq. 4.40); just above, Eq.
/// 4.42; the jump between the two forms at the switch is recorded: +0.004250 in m (0.40 % of m).
#[test]
fn pr78_switch_at_0_49() {
    assert_eq!(PR78_OMEGA_SWITCH, 0.49);
    let pr76 = |w: f64| 0.37464 + 1.54226 * w - 0.26992 * w * w;
    let eq_4_42 = |w: f64| 0.379_642 + 1.485_03 * w - 0.164_423 * w * w + 0.016_666 * w * w * w;
    let w = 0.49;
    assert_eq!(EosFamily::PengRobinson78.m(w), pr76(w));
    let above = f64::from_bits(w.to_bits() + 1);
    assert_eq!(EosFamily::PengRobinson78.m(above), eq_4_42(above));
    assert_eq!(EosFamily::PengRobinson78.m(0.491), eq_4_42(0.491));
    let jump = eq_4_42(w) - pr76(w);
    println!(
        "PR78 m at omega = 0.49: Eq. 4.40 {:.6}, Eq. 4.42 {:.6}, jump {jump:+.6}",
        pr76(w),
        eq_4_42(w)
    );
    assert!((jump - 0.004_250).abs() < 5e-7, "{jump}");
}
