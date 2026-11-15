//! The Q12 compounds entered from the literature (D76): methyl diethanolamine, sulfolane and carbon disulfide.
//! Each one's PR saturation pressure from the database's Tc, Pc and acentric factor against its paper's own
//! vapour-pressure equation (owner's transcription; the papers cited, not stored).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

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

/// The three are in the database with the papers' constants; the 13 others with only Tc and Pc are not (no
/// acentric factor yet), nor are monoethanolamine and diethanolamine.
#[test]
fn in_the_database() {
    for (name, tc, pc) in [
        ("Methyl diethanolamine", 741.9, 4.16e6),
        ("Sulfolane", 855.0, 7.29e6),
        ("Carbon disulfide", 552.16, 78.0 * 101_325.0),
    ] {
        let s = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
        let c = s.get(0).unwrap();
        assert!(
            (c.tc.value - tc).abs() < 1e-9 && (c.pc.value / pc - 1.0).abs() < 1e-12,
            "{name}"
        );
    }
    for name in [
        "N-tridecane",
        "Ethylene glycol",
        "Triethylene glycol",
        "Monoethanolamine",
        "Diethanolamine",
    ] {
        assert!(
            ComponentSet::from_names(Database::builtin(), &[name]).is_err(),
            "{name}"
        );
    }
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
