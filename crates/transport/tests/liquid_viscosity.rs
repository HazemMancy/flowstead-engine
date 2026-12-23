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

// ---- Heavy-oil correlation (D162) --------------------------------------------------------------------------------

use fs_transport::liquid_viscosity::{
    CharacterisedViscosity, HEAVY_OIL_MN_MAX, HEAVY_OIL_T_MAX, HeavyOilForm, LiquidViscosityError, ViscosityPart,
    heavy_oil, heavy_oil_atmospheric,
};

const P24: HeavyOilForm = HeavyOilForm::Pedersen2024;
const L04: HeavyOilForm = HeavyOilForm::Lindeloff2004;

/// The default form (the tests below hold for both unless they name one).
fn pedersen_characterised(
    t: f64,
    p: f64,
    x: &[f64],
    c: &[LiquidComponent],
) -> Result<CharacterisedViscosity, LiquidViscosityError> {
    fs_transport::liquid_viscosity::pedersen_characterised(HeavyOilForm::default(), t, p, x, c, None)
}

fn pseudo(tc: f64, pc: f64, m: f64) -> LiquidComponent {
    LiquidComponent {
        tc,
        pc,
        molar_mass: m * 1e-3,
        vc: None,
    }
}

/// Hand calculations of [PCS24] Eqs. 10.33 to 10.37 ([L04] Eq. 15).
#[test]
fn heavy_oil_equations_by_hand() {
    // M 300, T 310: -0.07995 - 3.303 + (1864.5 - 371.8)/310 = 1.43221129; 10^1.43221129 = 27.0527 cP.
    let e: f64 = -0.07995 - 3.303 + (1864.5 - 371.8) / 310.0;
    assert!((e - 1.432_211_290_322_580_6).abs() < 1e-12, "{e}");
    let v = heavy_oil_atmospheric(300.0, 310.0);
    assert!((v / 27.052_74 - 1.0).abs() < 1e-5, "{v}");
    // Mn 300, Mw 540, T 310: Visfac3 = 0.2252 x 1.03333 + 0.9738 = 1.206506667; Visfac4 = 0.528963669;
    // M = 300 (1.8 / 1.206506667)^0.528963669 = 300 x 1.23567.
    let m = P24.molar_mass(300.0, 540.0, 310.0);
    assert!((m - 370.70).abs() < 0.02, "{m}");
    // Below Mw / Mn = 1.5 the ratio does not matter, and the rule is continuous there.
    let a = P24.molar_mass(300.0, 330.0, 310.0);
    assert_eq!(a.to_bits(), P24.molar_mass(300.0, 440.0, 310.0).to_bits());
    assert!((P24.molar_mass(300.0, 450.0 * (1.0 + 1e-12), 310.0) / a - 1.0).abs() < 1e-11);
    // 100 atm: 100^0.8226 = 44.1773; exp(0.00384 x 43.1773 / 0.8226) = 1.22328.
    assert!((P24.pressure_factor(1.0) - 1.0).abs() < 1e-15);
    let f = P24.pressure_factor(100.0);
    assert!((f - 1.2233).abs() < 2e-4, "{f}");
    // [L04] Eqs. 16 to 18: M = Mn to Mw / Mn = 1.5, then Mn (1.8 / 1.5)^0.5 = 328.634; 1 + 0.008 x 99 = 1.792.
    assert_eq!(L04.molar_mass(300.0, 440.0, 310.0).to_bits(), 300.0_f64.to_bits());
    assert!((L04.molar_mass(300.0, 540.0, 310.0) - 328.633_535_3).abs() < 1e-6);
    assert!((L04.pressure_factor(100.0) - 1.792).abs() < 1e-14 && (L04.pressure_factor(1.0) - 1.0).abs() < 1e-15);
}

/// The scheme by T0: heavy-oil below 65 K, average to 75 K, corresponding states above; continuous at both ends;
/// finite and positive everywhere; each value labelled.
#[test]
fn heavy_oil_scheme_parts_and_continuity() {
    let c = [pseudo(560.0, 2.9e6, 110.0), pseudo(850.0, 1.4e6, 420.0)];
    let x = [0.55, 0.45];
    let p = 5.0e6;
    let at = |t: f64| pedersen_characterised(t, p, &x, &c).unwrap();
    // Bracket the temperature at which T0 crosses `target`.
    let cross = |target: f64| {
        let (mut a, mut b) = (300.0, 560.0);
        assert!(at(a).t0 < target && at(b).t0 > target);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if at(m).t0 < target { a = m } else { b = m }
        }
        (a, b)
    };
    let (a, b) = cross(65.0);
    assert_eq!(at(a - 1e-6).part, ViscosityPart::HeavyOil);
    assert!(matches!(at(b + 1e-6).part, ViscosityPart::Blend { cs_weight } if cs_weight < 1e-6));
    assert!((at(b + 1e-6).value / at(a - 1e-6).value - 1.0).abs() < 1e-6);
    let direct = heavy_oil(HeavyOilForm::default(), a - 1e-6, p, &x, &c).unwrap();
    assert_eq!(at(a - 1e-6).value.to_bits(), direct.to_bits());
    let (a, b) = cross(75.0);
    assert!(matches!(at(a - 1e-6).part, ViscosityPart::Blend { cs_weight } if cs_weight > 1.0 - 1e-6));
    assert_eq!(at(b + 1e-6).part, ViscosityPart::CorrespondingStates);
    assert!((at(b + 1e-6).value / at(a - 1e-6).value - 1.0).abs() < 1e-6);
    let cs = pedersen_cs(b + 1e-6, p, &x, &c).unwrap();
    assert_eq!(at(b + 1e-6).value.to_bits(), cs.value.to_bits());
    assert_eq!(at(b + 1e-6).warnings, cs.warnings);
    let mut t = 280.0;
    while t < 560.0 {
        let v = at(t);
        assert!(v.value.is_finite() && v.value > 0.0);
        match v.part {
            ViscosityPart::HeavyOil => assert!(v.warnings[0].contains("heavy-oil correlation of "), "{t}"),
            ViscosityPart::Blend { .. } => assert!(v.warnings[0].contains("average of corresponding states"), "{t}"),
            ViscosityPart::CorrespondingStates => assert!(v.warnings.is_empty(), "{t} {:?}", v.warnings),
        }
        t += 5.0;
    }
}

/// Every range warning and both refusals in plain words (D162 Q3 to Q5).
#[test]
fn heavy_oil_warnings_and_refusals() {
    let has = |w: &[String], s: &str| w.iter().any(|x| x.contains(s));
    let c = [pseudo(560.0, 2.9e6, 110.0), pseudo(850.0, 1.4e6, 420.0)];
    let x = [0.3, 0.7];
    let w = |t: f64, p: f64| pedersen_characterised(t, p, &x, &c).unwrap().warnings;
    assert!(has(&w(290.0, 1e5), "290.0 K is outside 313.15 to 353.15 K"));
    assert!(has(&w(320.0, 1e5), "average molar mass 327 is outside 115 to 315"));
    let lighter = pedersen_characterised(320.0, 1e5, &[0.5, 0.5], &c).unwrap().warnings;
    assert_eq!(
        lighter.len(),
        2,
        "inside every range: the estimate and its unsafe side: {lighter:?}"
    );
    assert!(!has(&w(320.0, 1e5), "320.0 K is outside"));
    assert!(has(&w(320.0, 50e6), "50.00 MPa is above 34.58 MPa"));
    assert!(!has(&w(320.0, 30e6), "highest measured pressure"));
    let thick = [pseudo(950.0, 1.1e6, 530.0)];
    let v = pedersen_characterised(290.0, 1e5, &[1.0], &thick).unwrap();
    assert!(v.value > 8.5 && has(&v.warnings, "above 8.5 Pa s"), "{v:?}");
    // Molar mass above the evidence, cold: refused.
    let residue = [pseudo(1000.0, 1.0e6, HEAVY_OIL_MN_MAX + 20.0)];
    let e = pedersen_characterised(350.0, 1e5, &[1.0], &residue).unwrap_err();
    assert!(matches!(e, LiquidViscosityError::HeavyOilOutOfRange { .. }));
    assert!(
        e.text().contains("average molar mass 553 is above 533.3"),
        "{}",
        e.text()
    );
    // Hot, T0 below 61.37 K: refused; between 61.37 and 75 K: corresponding states, unchanged, with a warning.
    let hot = HEAVY_OIL_T_MAX + 5.0;
    let e = pedersen_characterised(hot, 1e5, &[1.0], &residue).unwrap_err();
    assert!(e.text().contains("above 564.49 K"), "{}", e.text());
    let mid = [pseudo(930.0, 1.2e6, 480.0)];
    let v = pedersen_characterised(hot, 1e5, &[1.0], &mid).unwrap();
    assert!((61.37..75.0).contains(&v.t0), "{}", v.t0);
    assert_eq!(v.part, ViscosityPart::CorrespondingStates);
    assert_eq!(
        v.value.to_bits(),
        pedersen_cs(hot, 1e5, &[1.0], &mid).unwrap().value.to_bits()
    );
    assert!(has(&v.warnings, "corresponding states alone, of unknown accuracy here"));
    // The step at the limit: both values there, as the scheme itself gives them.
    let at_limit = pedersen_characterised(HEAVY_OIL_T_MAX, 1e5, &[1.0], &mid)
        .unwrap()
        .value;
    assert!(
        has(
            &v.warnings,
            &format!("the value steps at 564.49 K, from {at_limit:.3e} Pa s")
        ),
        "{:?}",
        v.warnings
    );
    // In the average: the factor of 2 and the wrong temperature slope.
    let mut seen = (false, false);
    let mut t = 400.0;
    while t < 560.0 {
        let v = pedersen_characterised(t, 1e5, &[1.0], &mid).unwrap();
        let up = pedersen_characterised(t + 0.01, 1e5, &[1.0], &mid).unwrap().value > v.value;
        if matches!(v.part, ViscosityPart::Blend { .. }) {
            assert_eq!(up, has(&v.warnings, "rises with temperature"), "{t}");
            seen.0 |= has(&v.warnings, "more than a factor of 2");
            seen.1 |= up;
        }
        t += 2.0;
    }
    assert_eq!(seen, (true, true));
}

/// Defined compounds keep corresponding states and its refusal: the scope is by mass of pseudo-components (D162 Q2).
#[test]
fn heavy_oil_scope_by_pseudo_component_mass() {
    use fs_transport::{PhaseKind, PhaseState, TransportComponent, TransportConfig, viscosity};
    let db = fs_components::Database::builtin();
    let decane = TransportComponent::from_compound(db.find("n-decane").unwrap());
    let cut = TransportComponent {
        name: "cut".into(),
        hypothetical: true,
        sg: Some(0.734),
        ..decane.clone()
    };
    let comps = [decane, cut];
    let run = |share: f64, t: f64| {
        let x = [1.0 - share, share];
        let st = PhaseState {
            t,
            p: 1e5,
            x: &x,
            components: &comps,
            density: 740.0,
            molar_mass: comps[0].molar_mass,
        };
        viscosity(&TransportConfig::default(), PhaseKind::Liquid, &st)
    };
    // Same molar mass: the mass fraction is the mole fraction. Corresponding states to 30 %, the cuts from 50 %, no step (D166).
    let at = |share: f64| run(share, 298.15).unwrap();
    let (none, full) = (at(0.0).value, at(0.5).value);
    assert!((at(0.299).value / none - 1.0).abs() < 1e-12);
    assert!((at(0.301).value / none - 1.0).abs() < 1e-2);
    assert!((full / none - 1.0).abs() > 1e-3);
    assert!((at(0.4).value / (none * full).sqrt() - 1.0).abs() < 2e-2);
    assert!((at(0.499).value / full - 1.0).abs() < 1e-2);
    assert!(
        at(0.4)
            .info
            .iter()
            .any(|w| w.contains("Twu 1985") && w.contains("averaged with corresponding states"))
    );
    assert!(at(0.5).info[0].contains("Twu 1985") && !at(0.5).info[0].contains("averaged"));
    // Colder than the validated range: refused for the defined compound, computed for the cut.
    assert!(run(0.0, 260.0).unwrap_err().text().contains("at least 50 % by mass"));
    assert!(run(1.0, 260.0).unwrap().info[0].contains("Twu 1985"));
}

/// [R93] Eq. 13 with Table V's constants gives the paper's own statistics on its Table I (oil 21 left out, as there):
/// average deviation 11.39 %, largest -36.2 % (Table V, p. 570). Oil 35's printed molar mass 198 is taken as 268, where the
/// paper's Figs. 1 and 3 plot it (with 198 the largest deviation would be -74 %). Table VI's "calcd eq 13" column does
/// not follow from Table V's constants (D162), so it is reported, not asserted.
#[test]
fn ronningsen_1993_statistics() {
    let read = |f: &str| {
        let root = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../validation/literature/ronningsen-1993/"
        );
        std::fs::read_to_string(format!("{root}{f}")).unwrap()
    };
    let (mut sum, mut n, mut low) = (0.0, 0, 0.0_f64);
    for l in read("ronningsen-1993-table-1.csv").lines().skip(1) {
        let c: Vec<&str> = l.split(',').collect();
        if c[0] == "21" {
            continue;
        }
        let m = if c[0] == "35" {
            268.0
        } else {
            c[2].parse::<f64>().unwrap()
        };
        for (k, v) in c[6..].iter().enumerate().filter(|(_, v)| !v.is_empty()) {
            let d = heavy_oil_atmospheric(m, 313.15 + 10.0 * k as f64) / v.parse::<f64>().unwrap() - 1.0;
            sum += d.abs();
            low = low.min(d);
            n += 1;
        }
    }
    let average = sum / f64::from(n);
    assert!((average - 0.1139).abs() < 0.003, "{average}");
    assert!((low + 0.362).abs() < 0.003, "{low}");
    for l in read("ronningsen-1993-table-6.csv").lines().skip(1) {
        let c: Vec<&str> = l.split(',').collect();
        let v = |i: usize| c[i].parse::<f64>().unwrap();
        println!(
            "R93 Table VI oil {} {} C: {:.3} printed {}",
            c[0],
            c[3],
            heavy_oil_atmospheric(v(1), v(3) + 273.15),
            c[5]
        );
    }
}

/// Each form by name: its own value and citation, and the accuracy of the fluid's class (D162).
#[test]
fn heavy_oil_forms_and_classes() {
    use fs_transport::liquid_viscosity::pedersen_characterised as run;
    let c = [pseudo(560.0, 2.9e6, 110.0), pseudo(850.0, 1.4e6, 420.0)];
    // Mn 265, Mw / Mn 1.35; Mn 172, Mw / Mn 1.52; Mn 420; the first with SG 0.95 (API 17.4).
    for (x, sg, class) in [
        ([0.5, 0.5], 0.88, "on 52 measured crudes"),
        ([0.8, 0.2], 0.88, "on 80 measured crudes"),
        ([0.0, 1.0], 0.92, "beyond the data of its base equation"),
        (
            [0.5, 0.5],
            0.95,
            "for an oil this heavy (API below 20) it is not reliable",
        ),
    ] {
        let mut values = Vec::new();
        for (form, cite) in [(P24, "Pedersen et al. 2024"), (L04, "Lindeloff et al. 2004")] {
            let v = run(form, 320.0, 1e5, &x, &c, Some((sg, 11.8))).unwrap();
            assert!(
                v.warnings[0].contains(class) && v.warnings[0].contains(cite),
                "{:?}",
                v.warnings
            );
            values.push(v.value);
        }
        assert!((values[0] / values[1] - 1.0).abs() > 0.05, "{values:?}");
    }
}

/// The default method by API of the petroleum part (D162, final ruling): from 20 up cut by cut (D166); below it, corresponding states
/// bit for bit down to T0 = 61.37 K, then a refusal in plain words. The named forms are not limited.
#[test]
fn heavy_oil_default_by_api_gravity() {
    use fs_transport::{LiquidViscosity, PhaseKind, PhaseState, TransportComponent, TransportConfig, viscosity};
    let decane = TransportComponent::from_compound(fs_components::Database::builtin().find("n-decane").unwrap());
    let cut = |sg: Option<f64>| TransportComponent {
        name: "cut".into(),
        hypothetical: true,
        tb: Some(650.0),
        sg,
        tc: 830.0,
        pc: 1.5e6,
        molar_mass: 0.300,
        ..decane.clone()
    };
    let run = |method, sg, t: f64| {
        let comps = [cut(sg)];
        let st = PhaseState {
            t,
            p: 1e5,
            x: &[1.0],
            components: &comps,
            density: 900.0,
            molar_mass: 0.300,
        };
        let cfg = TransportConfig {
            liquid_viscosity: method,
            ..Default::default()
        };
        viscosity(&cfg, PhaseKind::Liquid, &st)
    };
    let (def, twu, l04, p24) = (
        LiquidViscosity::PedersenCs,
        LiquidViscosity::PedersenCsTwu1985,
        LiquidViscosity::PedersenCsLindeloff2004,
        LiquidViscosity::PedersenCsPedersen2024,
    );
    // 141.5 / (131.5 + 20) = 0.9339934.
    let (light, heavy) = (Some(0.93399), Some(0.93400));
    let one = [pseudo(830.0, 1.5e6, 300.0)];
    let (mut refused, mut computed) = (0, 0);
    for k in 0..60 {
        let t = 290.0 + 5.0 * f64::from(k);
        // Gas-free, API 20 and above: cut by cut (D166).
        assert_eq!(run(def, light, t).unwrap(), run(twu, light, t).unwrap());
        assert!(run(twu, heavy, t).is_ok());
        for named in [l04, p24] {
            assert!(run(named, heavy, t).is_ok());
            assert_eq!(
                run(named, heavy, t).unwrap().value.to_bits(),
                run(named, light, t).unwrap().value.to_bits()
            );
        }
        match (run(def, heavy, t), pedersen_cs(t, 1e5, &[1.0], &one)) {
            (Ok(v), Ok(cs)) => {
                assert_eq!((v.value.to_bits(), v.warnings), (cs.value.to_bits(), cs.warnings));
                computed += 1;
            }
            (Err(e), Err(_)) => {
                let e = e.text();
                for w in [
                    "no viscosity method here is reliable",
                    "API 20.0, below 20",
                    "factor of 8 and too low",
                    "pedersenCsTwu1985",
                    "pedersenCsLindeloff2004",
                    "pedersenCsPedersen2024",
                ] {
                    assert!(e.contains(w), "{w}: {e}");
                }
                refused += 1;
            }
            (a, b) => panic!("{t}: {a:?} {b:?}"),
        }
        // No gravity known: as below API 20.
        assert_eq!(run(def, None, t).is_ok(), run(def, heavy, t).is_ok());
    }
    assert!(refused > 5 && computed > 5, "{refused} {computed}");
}

/// Every heavy-oil or averaged value says that it can be too low, the unsafe side, and what to do; the Watson K only
/// words it and changes no value (D162).
#[test]
fn heavy_oil_low_side_is_always_said() {
    use fs_transport::liquid_viscosity::pedersen_characterised as run;
    let c = [pseudo(560.0, 2.9e6, 110.0), pseudo(850.0, 1.4e6, 420.0)];
    let x = [0.55, 0.45];
    let mut parts = [0, 0];
    for form in [P24, L04] {
        for k in 0..60 {
            let t = 285.0 + 5.0 * f64::from(k);
            let v = [None, Some((0.90, 11.0)), Some((0.90, 12.0))].map(|g| run(form, t, 5.0e6, &x, &c, g).unwrap());
            assert!(
                v.iter()
                    .all(|r| r.value.to_bits() == v[0].value.to_bits() && r.part == v[0].part)
            );
            if v[0].part == ViscosityPart::CorrespondingStates {
                continue;
            }
            parts[usize::from(v[0].part != ViscosityPart::HeavyOil)] += 1;
            for r in &v {
                assert!(
                    r.warnings[1].contains("unsafe side for pumps and lines"),
                    "{t} {:?}",
                    r.warnings
                );
                assert_eq!(r.warnings[1].contains("pedersenCsTwu1985"), form == L04);
            }
            assert!(!v[0].warnings[1].contains("Watson K"));
            assert!(
                v[1].warnings[1].contains("petroleum part is 11.00")
                    && v[1].warnings[1].contains("Take that as likely here")
            );
            assert!(!v[2].warnings[1].contains("likely") && v[2].warnings[1].contains("of 154 measured crudes"));
        }
    }
    assert!(parts[0] > 0 && parts[1] > 0, "{parts:?}");
}
