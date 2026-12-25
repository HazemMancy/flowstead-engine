//! Task M2-3: derivatives through the reduced Helmholtz function (THERMO-DESIGN 3.1 to 3.5) reproduce the closed
//! forms of task M2-2 to 1e-12 at the states of VALIDATION V008 to V017; homogeneity; the water alpha switch.
//! The random-state property checks (V019, V020) run in the validation suite (`fs-validation::identities`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp, reason = "test file")]

use fs_numerics::consts::R;
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, RootChoice};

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

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

/// Every closed form of M2-2 against the Helmholtz route, 1e-12 relative.
fn agree(eos: &CubicEos, t: f64, p: f64, x: &[f64], what: &str) {
    let (ev, _) = eos.eval_with_derivs(t, p, x, RootChoice::MinGibbs).unwrap();
    let closed = eos.eval(t, p, x, RootChoice::MinGibbs).unwrap();
    let (rh, rc) = (
        eos.residual_via_helmholtz(t, p, x, RootChoice::MinGibbs).unwrap(),
        eos.residual(t, p, x, RootChoice::MinGibbs).unwrap(),
    );
    for i in 0..x.len() {
        assert!(rel(ev.ln_phi[i], closed.ln_phi[i]) < 1e-12, "{what}: ln phi[{i}]");
    }
    for (label, a, b) in [
        ("H^r", rh.h, rc.h),
        ("S^r", rh.s, rc.s),
        ("G^r", rh.g, rc.g),
        ("Cv^r", rh.cv, rc.cv),
        ("Cp^r", rh.cp, rc.cp),
        ("dP/dT", rh.dp_dt_v, rc.dp_dt_v),
        ("dP/dv", rh.dp_dv_t, rc.dp_dv_t),
    ] {
        assert!(rel(a, b) < 1e-12, "{what}: {label} {a} vs {b}");
    }
    let pe = eos.pressure(t, ev.v, x).unwrap();
    assert!(rel(pe.p, p) < 1e-12, "{what}: P {}", pe.p);
}

#[test]
fn closed_forms_reproduced_at_the_validation_states() {
    let states = [
        ("methane", 300.0, 5e6),
        ("methane", 200.0, 5e6),
        ("methane", 250.0, 10e6),
        ("ethane", 300.0, 3e6),
        ("propane", 350.0, 1e6),
        ("carbon dioxide", 320.0, 10e6),
        ("nitrogen", 150.0, 5e6),
    ];
    for family in [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk] {
        for (name, t, p) in states {
            let eos = CubicEos::new(vec![k(name)], EosConfig::new(family, 1)).unwrap();
            agree(&eos, t, p, &[1.0], &format!("{family:?} {name} {t} K"));
        }
        let mut cfg = EosConfig::new(family, 2);
        cfg.kij.set(0, 1, 0.0133, 0.0, 0.0).unwrap();
        let eos = CubicEos::new(vec![k("methane"), k("n-butane")], cfg).unwrap();
        agree(&eos, 400.0, 6.895e6, &[0.5, 0.5], &format!("{family:?} V017"));
        let names = ["nitrogen", "carbon dioxide", "methane", "ethane", "propane"];
        let eos = CubicEos::new(names.iter().map(|n| k(n)).collect(), EosConfig::new(family, 5)).unwrap();
        agree(
            &eos,
            313.15,
            7.0e6,
            &[0.01, 0.02, 0.88, 0.06, 0.03],
            &format!("{family:?} V018"),
        );
    }
}

/// THERMO-DESIGN 2 check value through F: ln phi of methane at 300 K, 5 MPa.
#[test]
fn v008_ln_phi_through_f() {
    let eos = CubicEos::new(vec![k("methane")], EosConfig::new(EosFamily::PengRobinson, 1)).unwrap();
    let (ev, d) = eos.eval_with_derivs(300.0, 5e6, &[1.0], RootChoice::MinGibbs).unwrap();
    assert!(rel(ev.ln_phi[0], -0.1038378299) < 1e-9);
    // Pure fluid: d ln phi/dP = (Z - 1)/P, n d ln phi/dn = 0, d ln phi/dT = -H^r/(R T^2).
    let r = eos.residual(300.0, 5e6, &[1.0], RootChoice::MinGibbs).unwrap();
    assert!(rel(d.dlnphi_dp[0], (ev.z - 1.0) / 5e6) < 1e-12);
    assert!(d.dlnphi_dn[(0, 0)].abs() < 1e-13);
    assert!(rel(d.dlnphi_dt[0], -r.h / (R * 300.0 * 300.0)) < 1e-12);
}

/// F is homogeneous of degree 1 in (V, n): doubling both doubles F, leaves P unchanged, halves dP/dV.
#[test]
fn homogeneity() {
    let eos = CubicEos::new(
        vec![k("methane"), k("carbon dioxide"), k("propane")],
        EosConfig::new(EosFamily::PengRobinson, 3),
    )
    .unwrap();
    let (t, n) = (280.0, [0.5, 0.3, 0.2]);
    let v = eos.solve(t, 3e6, &n, RootChoice::Vapour).unwrap().v;
    let n2: Vec<f64> = n.iter().map(|x| 2.0 * x).collect();
    let (h1, h2) = (
        eos.helmholtz(t, v, &n).unwrap(),
        eos.helmholtz(t, 2.0 * v, &n2).unwrap(),
    );
    assert!(rel(h2.f, 2.0 * h1.f) < 1e-14);
    for i in 0..3 {
        assert!(rel(h2.f_n[i], h1.f_n[i]) < 1e-13);
    }
    let (p1, p2) = (eos.pressure(t, v, &n).unwrap(), eos.pressure(t, 2.0 * v, &n2).unwrap());
    assert!(rel(p2.p, p1.p) < 1e-13 && rel(p2.dp_dv, 0.5 * p1.dp_dv) < 1e-13 && rel(p2.dp_dt, p1.dp_dt) < 1e-13);
    // Euler: sum n_i dF/dn_i + V dF/dV = F.
    let euler: f64 = n.iter().zip(&h1.f_n).map(|(a, b)| a * b).sum::<f64>() + v * h1.f_v;
    assert!(rel(euler, h1.f) < 1e-12, "{euler} vs {}", h1.f);
}

/// Water with the PR 1980 alpha: the derivatives are those of the branch T is on, on both sides of the switch.
#[test]
fn water_alpha_switch_is_one_sided() {
    let w = CubicConstants {
        tc: 647.096,
        pc: 22.064e6,
        omega: 0.344_292_084_3,
        water: true,
    };
    let eos = CubicEos::new(vec![w, k("methane")], EosConfig::new(EosFamily::PengRobinson, 2)).unwrap();
    let ts = 0.85 * 647.096;
    let x = [0.3, 0.7];
    for t in [ts - 0.5, ts + 0.5] {
        let v = eos.solve(t, 5e6, &x, RootChoice::Vapour).unwrap().v;
        let h = 1e-3;
        let (h0, hp, hm) = (
            eos.helmholtz(t, v, &x).unwrap(),
            eos.helmholtz(t + h, v, &x).unwrap(),
            eos.helmholtz(t - h, v, &x).unwrap(),
        );
        assert!(rel((hp.f - hm.f) / (2.0 * h), h0.f_t) < 1e-7, "{t}");
        assert!(rel((hp.f_t - hm.f_t) / (2.0 * h), h0.f_tt) < 1e-6, "{t}");
    }
    // Across the switch F jumps (the jump of a is kept): no derivative is taken there.
    let v = eos.solve(ts, 5e6, &x, RootChoice::Vapour).unwrap().v;
    let (below, above) = (
        eos.helmholtz(ts * (1.0 - 1e-12), v, &x).unwrap(),
        eos.helmholtz(ts, v, &x).unwrap(),
    );
    assert!(rel(below.f, above.f) > 1e-4);
}

#[test]
fn bad_input_is_refused() {
    let eos = CubicEos::new(vec![k("methane")], EosConfig::new(EosFamily::Srk, 1)).unwrap();
    assert!(eos.helmholtz(300.0, 1e-9, &[1.0]).is_err(), "volume below b accepted");
    assert!(eos.helmholtz(-1.0, 1e-3, &[1.0]).is_err());
    assert!(eos.pressure(300.0, 1e-3, &[1.0, 1.0]).is_err());
}

/// The state of V019 whose difference quotients are rounding noise (D180): isobutene and 1-butene, nearly identical, liquid at 123 K, where ln phi is
/// -15.6 and its composition derivatives are 4e-7 to 3e-5. The references are central differences in 60-digit decimal arithmetic (step 1e-15) of
/// Peng-Robinson with the database's constants written out here, k_ij = 0. The derivatives agree to 1e-13, 3e-9 of the largest.
#[test]
fn composition_derivatives_of_nearly_identical_compounds() {
    let c = |tc, pc, omega| CubicConstants {
        tc,
        pc,
        omega,
        water: false,
    };
    let consts = vec![
        c(418.089_802_153_582_35, 4_015_706.534_784_266_3, 0.192_593_452_162_1),
        c(419.290_179_672_271_05, 4_005_723.731_324_229_4, 0.191_860_647_355),
    ];
    let eos = CubicEos::new(consts, EosConfig::new(EosFamily::PengRobinson, 2)).unwrap();
    let x = [0.097_327_103_486_432_7, 0.902_672_896_513_567_3];
    let (ev, d) = eos
        .eval_with_derivs(
            123.048_407_128_426_08,
            1_047_071.374_006_389_6,
            &x,
            RootChoice::MinGibbs,
        )
        .unwrap();
    for (got, want) in ev.ln_phi.iter().zip([-15.604_850_050_743_545, -15.668_389_107_258_295]) {
        assert!((got - want).abs() < 1e-13, "ln phi {got} {want}");
    }
    let want = [
        [-3.311_787_266_196_585e-5, 3.570_802_482_572_606e-6],
        [3.570_802_482_572_606e-6, -3.850_075_305_165_998e-7],
    ];
    for (i, row) in want.iter().enumerate() {
        for (j, want) in row.iter().enumerate() {
            let got = d.dlnphi_dn[(i, j)];
            assert!((got - want).abs() < 1e-13, "d ln phi_{i} / d n_{j}: {got:e} {want:e}");
        }
    }
}
