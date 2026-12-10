//! M5-2 (D144): implementation checks against the sources' printed values, and the V061 identities for the liquid
//! methods. Printed values are cited by page and table; tolerances per D141 Q8 and D144.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use fs_transport::liquid_viscosity::{
    LiquidComponent, herning_zipperer, jst_residual, lbc, methane, pedersen_cs, stiel_thodos, xi,
};

const ATM: f64 = 101_325.0;

/// Half a unit of the last printed digit of `printed`, given its number of decimals.
fn half_unit(decimals: i32) -> f64 {
    0.5 * fs_numerics::math::pow(10.0, -f64::from(decimals))
}

/// [JST62] p. 61, the table of (mu - mu*) xi x 1e5 from Eq. 8: (rho_r, value, decimals printed). Blocking at one unit
/// of the last printed digit (D144 Q8; rho_r 2.25 gives 251.40 against 252).
#[test]
fn jst62_equation_8_table() {
    let rows: [(f64, f64, i32); 14] = [
        (0.10, 2.24, 2),
        (0.20, 4.12, 2),
        (0.35, 8.13, 2),
        (0.50, 13.7, 1),
        (0.70, 23.8, 1),
        (1.00, 44.5, 1),
        (1.25, 66.2, 1),
        (1.50, 92.0, 1),
        (1.75, 125.0, 0),
        (2.00, 172.0, 0),
        (2.25, 252.0, 0),
        (2.50, 408.0, 0),
        (2.75, 750.0, 0),
        (3.00, 1570.0, -1),
    ];
    for (r, v, d) in rows {
        let y = jst_residual(r) * 1e5;
        assert!((y - v).abs() <= 2.0 * half_unit(d), "rho_r {r}: {y} vs {v}");
    }
}

/// [ST61] p. 612 Table 1: M, Tc K, Pc atm, xi (four decimals). Blocking at 1e-4 absolute; methane report-only: its
/// printed constants give 0.04681 against the printed 0.0464 (D144 Q8).
#[test]
fn st61_table_1_xi() {
    let rows: [(&str, f64, f64, f64, f64); 13] = [
        ("methane", 16.04, 191.1, 45.8, 0.0464),
        ("ethane", 30.07, 305.5, 48.2, 0.0357),
        ("propane", 44.09, 370.0, 42.0, 0.0334),
        ("n-butane", 58.12, 425.2, 37.5, 0.0321),
        ("n-pentane", 72.15, 469.8, 33.3, 0.0317),
        ("n-hexane", 86.17, 507.9, 29.9, 0.0315),
        ("n-heptane", 100.2, 540.2, 27.0, 0.0316),
        ("n-octane", 114.2, 569.4, 24.6, 0.0318),
        ("nitrogen", 28.02, 126.2, 33.5, 0.0407),
        ("carbon dioxide", 44.01, 304.2, 72.85, 0.0224),
        ("ethylene", 28.05, 282.4, 50.0, 0.0356),
        ("benzene", 78.11, 562.2, 48.6, 0.0244),
        ("toluene", 92.13, 594.0, 41.6, 0.0251),
    ];
    for (name, m, tc, pc, v) in rows {
        let y = xi(tc, m, pc);
        if name == "methane" {
            println!("ST61 Table 1 methane (report-only): {y:.5} vs {v}");
            continue;
        }
        assert!((y - v).abs() <= 1e-4, "{name}: {y} vs {v}");
    }
}

/// [JST62] p. 61-62, the ethylene example: xi = 0.0356; at 50 C, Tr = 1.144 and mu* xi = 38.6e-5 by [ST61] Eq. 9.
#[test]
fn jst62_ethylene_example() {
    let (m, tc, pc) = (28.05, 282.4, 50.0);
    assert!((xi(tc, m, pc) - 0.0356).abs() <= half_unit(4));
    let t = 273.2 + 50.0;
    let mu_xi = stiel_thodos(t, tc, m, pc) * xi(tc, m, pc);
    assert!((mu_xi * 1e5 - 38.6).abs() <= half_unit(1), "{}", mu_xi * 1e5);
}

/// Herning-Zipperer of identical components is the pure value; it is order-invariant.
#[test]
fn herning_zipperer_limits() {
    let mu = herning_zipperer(&[0.3, 0.7], &[0.011, 0.011], &[16.0, 44.0]);
    assert!((mu - 0.011).abs() < 1e-17);
    let a = herning_zipperer(&[0.2, 0.5, 0.3], &[0.01, 0.02, 0.03], &[16.0, 30.0, 44.0]);
    let b = herning_zipperer(&[0.3, 0.2, 0.5], &[0.03, 0.01, 0.02], &[44.0, 16.0, 30.0]);
    assert!((a - b).abs() <= 1e-12 * a);
}

/// The BWR of [PCS24] Table 10.2 at methane's critical point ([HMH75] Appendix A: 190.55 K, 10.15 mol/L,
/// 45.387 atm), 1e-3; and its ideal-gas limit.
#[test]
fn bwr_critical_point_and_ideal_gas() {
    let p = methane::pressure(methane::RHO_C_MOL_L, methane::TC);
    assert!((p / methane::PC_ATM - 1.0).abs() < 1e-3, "{p}");
    let r = 1e-6;
    let z = methane::pressure(r, 300.0) / (r * 0.08205616 * 300.0);
    assert!((z - 1.0).abs() < 1e-6);
    // The density solve inverts the pressure.
    for (t, p) in [(110.0, 50.0), (150.0, 20.0), (250.0, 100.0), (300.0, 1.0)] {
        let rho = methane::density(t, p).unwrap();
        assert!((methane::pressure(rho, t) / p - 1.0).abs() < 1e-10);
    }
}

/// [HMH75] p. 415 Table 3, saturated liquid methane, density printed (mol/L), viscosity ug/(cm s). Report-only
/// (D144 Q8): the equations miss the table smoothly, -2.05 % at 95 K to 0.0 % at 190 K; cause not found. The
/// identity part (the PF87 blend equals HMH75 above the freezing point) is blocking.
#[test]
fn hmh75_table_3_saturated_liquid() {
    let rows: [(f64, f64, f64); 20] = [
        (95.0, 27.789, 1792.0),
        (100.0, 27.367, 1563.0),
        (105.0, 26.934, 1377.0),
        (110.0, 26.491, 1223.0),
        (115.0, 26.035, 1094.0),
        (120.0, 25.566, 984.0),
        (125.0, 25.081, 889.0),
        (130.0, 24.578, 807.0),
        (135.0, 24.055, 734.0),
        (140.0, 23.508, 669.0),
        (145.0, 22.932, 611.0),
        (150.0, 22.322, 558.0),
        (155.0, 21.672, 509.0),
        (160.0, 20.971, 464.0),
        (165.0, 20.206, 421.0),
        (170.0, 19.356, 380.0),
        (175.0, 18.386, 340.0),
        (180.0, 17.226, 300.0),
        (185.0, 15.690, 256.0),
        (190.0, 12.485, 187.0),
    ];
    for (t, r, v) in rows {
        let eta = methane::viscosity_hmh75(r * methane::M * 1e-3, t);
        println!(
            "HMH75 Table 3 {t} K: {eta:.1} vs {v} ({:+.4}, report-only)",
            eta / v - 1.0
        );
        // Well above the freezing point (tanh = 1) the PF87 blend equals HMH75.
        if t >= 115.0 {
            assert!((methane::viscosity_pf87(r * methane::M * 1e-3, t) / eta - 1.0).abs() < 1e-12);
        }
    }
}

fn methane_ref() -> LiquidComponent {
    LiquidComponent {
        tc: methane::TC,
        pc: methane::PC_ATM * ATM,
        molar_mass: methane::M * 1e-3,
        vc: Some(1.0 / (methane::RHO_C_MOL_L * 1e3)),
    }
}

/// V061: Pedersen CS on methane (with the reference constants) equals the methane reference correlation.
#[test]
fn v061_pedersen_methane_is_the_reference() {
    for (t, p_atm) in [(120.0, 30.0), (150.0, 100.0), (250.0, 200.0), (300.0, 50.0)] {
        let v = pedersen_cs(t, p_atm * ATM, &[1.0], &[methane_ref()]).unwrap();
        let rho = methane::density(t, p_atm).unwrap() * methane::M * 1e-3;
        let r = methane::viscosity_pf87(rho, t) * 1e-7;
        assert!((v.value / r - 1.0).abs() < 1e-12, "{t} K: {} vs {r}", v.value);
    }
}

fn comps() -> Vec<LiquidComponent> {
    // Illustrative constants (methane, n-butane, n-decane); identities only, not reference values.
    vec![
        LiquidComponent {
            tc: 190.56,
            pc: 4.599e6,
            molar_mass: 0.016043,
            vc: Some(9.86e-5),
        },
        LiquidComponent {
            tc: 425.12,
            pc: 3.796e6,
            molar_mass: 0.058123,
            vc: Some(2.55e-4),
        },
        LiquidComponent {
            tc: 617.7,
            pc: 2.11e6,
            molar_mass: 0.142285,
            vc: Some(6.24e-4),
        },
    ]
}

/// V061: component-order invariance (1e-12), pure-component limit (1e-9), positive and finite, for both methods.
#[test]
fn v061_order_invariance_and_pure_limit() {
    let c = comps();
    let x = [0.3, 0.2, 0.5];
    let (t, p, rho) = (350.0, 10.0e6, 6000.0);
    let perm = [2usize, 0, 1];
    let cp: Vec<_> = perm.iter().map(|&i| c[i]).collect();
    let xp: Vec<_> = perm.iter().map(|&i| x[i]).collect();
    let a = pedersen_cs(t, p, &x, &c).unwrap().value;
    let b = pedersen_cs(t, p, &xp, &cp).unwrap().value;
    assert!(a > 0.0 && a.is_finite() && (a / b - 1.0).abs() < 1e-12);
    let a = lbc(t, p, &x, &c, rho).unwrap().value;
    let b = lbc(t, p, &xp, &cp, rho).unwrap().value;
    assert!(a > 0.0 && a.is_finite() && (a / b - 1.0).abs() < 1e-12);
    // Pure limit: a vanishing second component.
    let d = 1e-10;
    let one = [c[2]];
    let near = [c[2], c[1]];
    let xs = [1.0 - d, d];
    let a = pedersen_cs(t, p, &[1.0], &one).unwrap().value;
    let b = pedersen_cs(t, p, &xs, &near).unwrap().value;
    assert!((a / b - 1.0).abs() < 1e-9, "{a} {b}");
    let a = lbc(t, p, &[1.0], &one, rho).unwrap().value;
    let b = lbc(t, p, &xs, &near, rho).unwrap().value;
    assert!((a / b - 1.0).abs() < 1e-9, "{a} {b}");
}

/// A missing critical volume refuses LBC, naming the component.
#[test]
fn lbc_missing_vc_refused() {
    let mut c = comps();
    c[1].vc = None;
    let e = lbc(300.0, 1e5, &[0.3, 0.2, 0.5], &c, 6000.0).unwrap_err();
    assert!(e.text().contains("component 1"));
}

/// D144 Q9: LBC warns outside [LBC64] Table 4 (73 to 262 F, to 7015 psia) and above rho_r 3; Pedersen CS warns
/// below T0 = 65 K.
#[test]
fn range_warnings() {
    let c = comps();
    let x = [0.3, 0.2, 0.5];
    assert!(lbc(350.0, 10e6, &x, &c, 6000.0).unwrap().warnings.is_empty());
    let w = lbc(250.0, 60e6, &x, &c, 6000.0).unwrap().warnings;
    assert!(w.iter().any(|s| s.contains("7015 psia")));
    let w = lbc(350.0, 10e6, &x, &c, 9000.0).unwrap().warnings;
    assert!(w.iter().any(|s| s.contains("reduced density")));
    let heavy = [LiquidComponent {
        tc: 900.0,
        pc: 1.0e6,
        molar_mass: 0.6,
        vc: None,
    }];
    // D156 Q-H3: T0 below 61.37 K (the lowest validated, V058 (b)) is refused; 61.37 to 65 K warns.
    let e = pedersen_cs(300.0, 1e5, &[1.0], &heavy).unwrap_err();
    assert!(e.text().contains("61.37 K"), "{}", e.text());
    let w = pedersen_cs(545.0, 1e5, &[1.0], &heavy).unwrap().warnings;
    assert!(w.iter().any(|s| s.contains("65 K")), "{w:?}");
}
