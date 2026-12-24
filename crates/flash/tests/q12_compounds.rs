//! The Q12 compounds entered from the literature (D76): methyl diethanolamine, sulfolane and carbon disulfide.
//! Each one's PR saturation pressure from the database's Tc, Pc and acentric factor against its paper's own
//! vapour-pressure equation (owner's transcription; the papers cited, not stored).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use fs_components::{ComponentSet, Database};
use fs_flash::pure_saturation;
use fs_numerics::math;
use fs_thermo::{CubicEos, EosFamily};

fn psat(name: &str, t: f64) -> (f64, f64) {
    let s = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
    let e = CubicEos::from_set(&s, EosFamily::PengRobinson).unwrap();
    (
        pure_saturation(&e, t, 0).unwrap().unwrap().p,
        s.get(0).unwrap().tc.value,
    )
}

/// In the database with the papers' constants (D76, D77); the three glycols since D180. Not in it: acetylene and the
/// two thiols (no acentric factor from a citable source yet) and diethanolamine (no measured critical pressure in hand).
#[test]
fn in_the_database() {
    for (name, tc, pc) in [
        ("Methyl diethanolamine", 741.9, 4.16e6),
        ("Sulfolane", 855.0, 7.29e6),
        ("Carbon disulfide", 552.16, 78.0 * 101_325.0),
        ("N-tridecane", 675.0, 1.68e6),
        ("N-tetradecane", 693.0, 1.57e6),
        ("N-hexadecane", 723.0, 1.40e6),
        ("N-eicosane", 768.0, 1.07e6),
        ("1,3-butadiene", 425.0, 4.32e6),
        ("Methylcyclopentane", 532.7, 3.79e6),
        ("Methylcyclohexane", 572.1, 3.48e6),
        ("Monoethanolamine", 671.4, 8.125e6),
        ("Ethylene glycol", 720.0, 8.0e6),
        ("Diethylene glycol", 753.0, 4.83e6),
        ("Triethylene glycol", 788.0, 3.57e6),
    ] {
        let s = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
        let c = s.get(0).unwrap();
        assert!(
            (c.tc.value - tc).abs() < 1e-9 && (c.pc.value / pc - 1.0).abs() < 1e-12,
            "{name}"
        );
    }
    for name in ["Acetylene", "Methyl mercaptan", "Ethyl mercaptan", "Diethanolamine"] {
        assert!(
            ComponentSet::from_names(Database::builtin(), &[name]).is_err(),
            "{name}"
        );
    }
}

fn constants(name: &str) -> (f64, f64, f64) {
    let s = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
    let c = s.get(0).unwrap();
    (c.tc.value, c.pc.value, c.omega.value)
}

/// Build test for each acentric factor of the owner's digest v2 (D77): the paper's equation, coded here
/// independently of `data/tools/q12_omega.py`, gives the stored omega from the stored Tc and Pc by its definition.
/// - n-C13, n-C14, n-C16, n-C20: Ambrose and Walton (1989) Table 1, Wagner (2.5, 5) with that paper's Tc and pc,
///   at 0.7 Tc (IUPAC); within 1e-5 (omega is stored to 6 decimals).
/// - 1,3-butadiene: Scott et al. (1945) Eq. 4; within 1e-5.
/// - Methylcyclopentane, methylcyclohexane: the stored value comes from a Wagner fit through the critical point;
///   the plain Willingham et al. (1945) Antoine equation extrapolated to 0.7 Tc agrees within 0.001 (the owner
///   found 0.0003 and 0.0004).
/// - Monoethanolamine: Herrig (2018) Table 5.6 as one set, Tc 671.4 K, pc 8.125 MPa, Vc 185.5 cm3/mol, omega 0.573.
#[test]
fn acentric_factors_of_digest_v2() {
    let def = |p7: f64, pc: f64| -math::log10(p7 / pc) - 1.0;
    let wagner = |t: f64, tc: f64, pc: f64, k: [f64; 4]| {
        let (tr, x) = (t / tc, 1.0 - t / tc);
        pc * math::exp((k[0] * x + k[1] * math::pow(x, 1.5) + k[2] * math::pow(x, 2.5) + k[3] * math::pow(x, 5.0)) / tr)
    };
    let aw: [(&str, f64, f64, [f64; 4]); 4] = [
        ("N-tridecane", 676.0, 1.71e6, [-9.32959, 2.89925, -5.555, -4.47]),
        ("N-tetradecane", 693.0, 1.61e6, [-9.5447, 3.06637, -6.007, -4.53]),
        ("N-hexadecane", 722.0, 1.435e6, [-10.03664, 3.41426, -6.8627, -4.863]),
        ("N-eicosane", 769.0, 1.16e6, [-10.97958, 4.25588, -8.9573, -5.043]),
    ];
    for (name, tc_aw, pc_aw, k) in aw {
        let (tc, pc, w) = constants(name);
        let ours = def(wagner(0.7 * tc, tc_aw, pc_aw, k), pc);
        println!("{name}: stored omega {w:.6}, from Ambrose and Walton {ours:.6}");
        assert!((ours - w).abs() < 1e-5, "{name}");
    }
    let mmhg = 101_325.0 / 760.0;
    let butadiene = |t: f64| {
        let x = 125_000.0 - t * t;
        mmhg * math::pow(
            10.0,
            7.2363 - (1165.21 + 1.5875e-4 * x * (math::pow(10.0, 0.766e-10 * x * x) - 1.0)) / t,
        )
    };
    let (tc, pc, w) = constants("1,3-butadiene");
    assert!((def(butadiene(0.7 * tc), pc) - w).abs() < 1e-5, "1,3-butadiene");
    for (name, a, b, c) in [
        ("Methylcyclopentane", 6.86283, 1186.059, 226.042),
        ("Methylcyclohexane", 6.82689, 1272.864, 221.630),
    ] {
        let (tc, pc, w) = constants(name);
        let antoine = mmhg * math::pow(10.0, a - b / (c + 0.7 * tc - 273.15));
        let plain = def(antoine, pc);
        println!("{name}: stored omega {w:.6}, plain Antoine extrapolation {plain:.6}");
        assert!((plain - w).abs() < 1e-3, "{name}");
    }
    let s = ComponentSet::from_names(Database::builtin(), &["Monoethanolamine"]).unwrap();
    let c = s.get(0).unwrap();
    assert_eq!((c.tc.value, c.pc.value, c.omega.value), (671.4, 8.125e6, 0.573));
    assert!((c.vc.unwrap().value / 185.5e-6 - 1.0).abs() < 1e-12);
}

/// Two checks at Tr = 0.7, where the acentric factor fixes the vapour pressure:
/// 1. The data: the paper's equation equals Pc 10^-(1 + omega) from the database's Tc, Pc and omega, within 1e-5
///    (omega is stored to 6 decimals). The entered constants belong together.
/// 2. The model: PR's own Psat there differs from the definition by an amount that grows with omega (measured on
///    database compounds: propane -0.24 %, n-heptane -0.23 %, n-decane +0.74 %, ethanol +2.97 %, propylene glycol
///    +4.56 %); printed, and bounded by 5 %.
#[test]
fn saturation_at_tr_0_7_against_the_papers() {
    let mdea = |t: f64| math::exp(82.8943 - 11011.8 / t - 8.03383 * math::ln(t) + 1.68146e-18 * math::pow(t, 6.0));
    let sulfolane = |t: f64| {
        let (tc, pc) = (855.0, 7.29e6);
        let (tr, y) = (t / tc, 1.0 - t / tc);
        pc * math::exp(
            (-12.37702 * y + 9.78168 * math::pow(y, 1.5) - 6.99953 * math::pow(y, 2.5) - 1.91145 * math::pow(y, 5.0))
                / tr,
        )
    };
    let cs2 = |t: f64| {
        101_325.0
            * math::pow(
                10.0,
                4.299296 - 1385.15367 / t - 2.087939e-2 * math::log10(t) + 2.929449e-4 * t,
            )
    };
    let cases: [(&str, &dyn Fn(f64) -> f64); 3] = [
        ("Methyl diethanolamine", &mdea),
        ("Sulfolane", &sulfolane),
        ("Carbon disulfide", &cs2),
    ];
    for (name, paper) in cases {
        let s = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
        let c = s.get(0).unwrap();
        let t = 0.7 * c.tc.value;
        let definition = c.pc.value * math::pow(10.0, -(1.0 + c.omega.value));
        assert!(
            (paper(t) / definition - 1.0).abs() < 1e-5,
            "{name}: data {} against {definition}",
            paper(t)
        );
        let (ours, _) = psat(name, t);
        let rel = ours / paper(t) - 1.0;
        println!(
            "{name}: Psat({t:.2} K) PR {:.3} kPa, paper {:.3} kPa ({:+.2} %)",
            ours / 1e3,
            paper(t) / 1e3,
            100.0 * rel
        );
        assert!(rel.abs() < 0.05, "{name}: {rel}");
    }
}

/// D86 (owner's ruling 2): MEA's ideal-gas Cp from Herrig 2018 Table D.1, stored as cp0/R = 1 + c0 + Planck terms.
/// - Against HYSYS's vapour Cp at 0.01 kPa (batch 2 R8, an ideal gas to < 0.01 %; a test reference, D25), 25 to
///   300 C: within 2.5 %.
/// - The low-T limit is above 4 R, as for any nonlinear molecule (c0 read as cp0/R would give 3 R).
/// - Complete on the default basis (Hf and S from HYSYS, owner exception); refused on the literature basis; Cp, H
///   and S refused outside the source's range, 283.7 to 675 K (D88; the misprinted c0 of Table D.1 corrected).
#[test]
fn monoethanolamine_cp_from_herrig() {
    use fs_thermo::ThermoError;
    use fs_thermo::ideal::{Basis, EnthalpyBasis, ReferenceSet, cp, h, s};
    let set = ComponentSet::from_names(Database::builtin(), &["Monoethanolamine"]).unwrap();
    let hysys = [
        (25.0, 84.15),
        (100.0, 98.76),
        (175.0, 111.9),
        (250.0, 123.7),
        (300.0, 130.9),
    ];
    for (tc, reference) in hysys {
        let c = cp(&set, tc + 273.15, &[1.0]).unwrap().value;
        let dev = c / reference - 1.0;
        println!(
            "MEA Cp at {tc} C: {c:.3} J/(mol K), HYSYS {reference}, {:+.2} %",
            100.0 * dev
        );
        assert!(dev.abs() < 0.025, "{tc} C: {c} against {reference}");
    }
    let r = fs_numerics::consts::R;
    assert!(cp(&set, 283.7, &[1.0]).unwrap().value > 4.0 * r);
    // D88: cp0(298.15 K) = 83.81 J/(mol K) with c0 = 4.0 and Herrig's R = 8.3144598 (Table 5.6).
    let c298 = cp(&set, 298.15, &[1.0]).unwrap().value;
    assert!((c298 - 83.81).abs() < 0.01, "{c298}");
    assert!(h(&set, 400.0, &[1.0], Basis::default()).is_ok());
    assert!(s(&set, 400.0, 1e5, &[1.0], Basis::default()).is_ok());
    let lit = Basis {
        enthalpy: EnthalpyBasis::Formation,
        reference: ReferenceSet::Literature,
    };
    assert!(matches!(
        h(&set, 400.0, &[1.0], lit),
        Err(ThermoError::MissingLiterature { .. })
    ));
    for t in [250.0, 700.0] {
        let e = h(&set, t, &[1.0], Basis::default()).unwrap_err();
        assert!(matches!(e, ThermoError::OutOfRange { .. }), "{e}");
        assert!(
            e.to_string()
                .starts_with("Monoethanolamine: the ideal-gas heat capacity is valid from 283.7 to 675 K only"),
            "{e}"
        );
        assert!(s(&set, t, 1e5, &[1.0], Basis::default()).is_err());
    }
}

/// D86 (owner's ruling 1, replacing D81 ruling 2): propylene glycol keeps the Eisenbach (2021) reference
/// equation's Tc, pc and acentric factor as one set. The IUPAC Part 7 and VonNiederhausern (2000) values are
/// cross-checks in the notes: this pc is 23 % above the measured 5.941 MPa.
#[test]
fn propylene_glycol_keeps_the_reference_equation() {
    let pg = Database::builtin().find("Propylene glycol").unwrap();
    assert_eq!(pg.tc.source, "coolprop");
    assert!((pg.tc.value - 674.0).abs() < 1e-3, "{}", pg.tc.value);
    assert!((pg.pc.value - 7.2918e6).abs() < 1e2, "{}", pg.pc.value);
    assert!((pg.omega.value - 0.71956).abs() < 1e-5, "{}", pg.omega.value);
    let gap = pg.pc.value / 5.941e6 - 1.0;
    assert!((gap - 0.2274).abs() < 1e-3, "{gap}");
    assert!(pg.pc.note.contains("23 % above the measurement"));
    assert!(pg.vc.unwrap().note.contains("from the reference equation"));
}
