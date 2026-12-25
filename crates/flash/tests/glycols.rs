//! Ethylene, diethylene and triethylene glycol, and propylene glycol with water (task D180; VALIDATION V085 to V092).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::{ComponentSet, Database};
use fs_flash::{EnergyFlashOptions, FlashOptions, flash_ph, flash_ps, flash_pt, is_glycol_warning, stream_props};
use fs_thermo::density::NOTE_WATER_ADDED;
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, PhaseProps, RootChoice, database_kij};

const FAMILIES: [EosFamily; 3] = [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk];
const DEG: &str = "Diethylene glycol";

fn set(names: &[&str]) -> ComponentSet {
    ComponentSet::from_names(Database::builtin(), names).unwrap()
}

/// D180, change 1 of the ruling: alpha of diethylene glycol, its slope and its second derivative have no step at Tc, the
/// derivatives are those of the function, and alpha is positive and falls up to its zero.
#[test]
fn deg_alpha_is_smooth_positive_and_falling() {
    for family in FAMILIES {
        let e = CubicEos::from_set(&set(&[DEG]), family).unwrap();
        let tc = e.constants(0).tc;
        let (lo, hi) = (e.a_pure(0, tc * (1.0 - 1e-11)), e.a_pure(0, tc * (1.0 + 1e-11)));
        for (a, b) in [(lo.0, hi.0), (lo.1, hi.1), (lo.2, hi.2)] {
            assert!((a / b - 1.0).abs() < 1e-8, "{family:?}: {a} {b}");
        }
        let zero = e.alpha_zero(0).unwrap();
        assert!(e.a_pure(0, zero).0 / e.a_pure(0, tc).0 < 1e-20, "{family:?} {zero}");
        let mut last = f64::INFINITY;
        for k in 0..2000 {
            let t = 200.0 + (zero - 200.5) * f64::from(k) / 2000.0;
            let (a, da, d2a) = e.a_pure(0, t);
            assert!(a > 0.0 && a < last && da < 0.0, "{family:?} {t}");
            last = a;
            let h = 1e-3 * t;
            if (t - tc).abs() > 2.0 * h {
                let (m, p) = (e.a_pure(0, t - h), e.a_pure(0, t + h));
                assert!((((p.0 - m.0) / (2.0 * h)) / da - 1.0).abs() < 1e-3, "{family:?} {t}");
                assert!(
                    (((p.1 - m.1) / (2.0 * h)) - d2a).abs() < 2e-3 * d2a.abs().max(da.abs() / t),
                    "{family:?} {t}"
                );
            }
        }
    }
}

/// The k1 term belongs to diethylene glycol alone, and at Tr = 0.7 it is zero, so the acentric factor keeps its meaning.
#[test]
fn only_deg_has_the_extra_constant() {
    for c in Database::builtin().compounds() {
        for family in FAMILIES {
            assert_eq!(fs_thermo::alpha_k1(c.cas, family) != 0.0, c.name == DEG, "{}", c.name);
        }
    }
    let with = CubicEos::from_set(&set(&[DEG]), EosFamily::PengRobinson).unwrap();
    let without = CubicEos::new(vec![with.constants(0)], EosConfig::new(EosFamily::PengRobinson, 1)).unwrap();
    let t = 0.7 * with.constants(0).tc;
    assert!((with.a_pure(0, t).0 / without.a_pure(0, t).0 - 1.0).abs() < 1e-14);
}

/// Blocking test of the ruling: enthalpy, entropy and Cp of diethylene glycol across Tc at 20, 40 and 80 bar have no step (the
/// term as published, stopped at Tc, gives 219 and 560 J/mol at 20 and 40 bar), and PH and PS flashes land on Tc.
#[test]
fn deg_enthalpy_across_tc() {
    for family in FAMILIES {
        let s = set(&[DEG]);
        let tc = s.get(0).unwrap().tc.value;
        let eos = CubicEos::from_set(&s, family).unwrap();
        let pkg = CubicPackage::new(s, eos, Basis::default());
        for p in [20e5, 40e5, 80e5] {
            let at = |t: f64| -> PhaseProps { pkg.phase_props(t, p, &[1.0], RootChoice::MinGibbs).unwrap() };
            let d = 1e-6;
            let (a, b) = (at(tc - d), at(tc + d));
            assert!(
                (b.h - a.h - b.cp * 2.0 * d).abs() < 1e-5,
                "{family:?} {p}: h {} J/mol",
                b.h - a.h
            );
            assert!((b.s - a.s - b.cp * 2.0 * d / tc).abs() < 1e-7, "{family:?} {p}: s");
            assert!((b.cp / a.cp - 1.0).abs() < 1e-6, "{family:?} {p}: cp {} {}", a.cp, b.cp);
            for t in [tc - 0.5, tc - 1e-4, tc, tc + 1e-4, tc + 0.5] {
                let w = at(t);
                let o = EnergyFlashOptions::default();
                let h = flash_ph(&pkg, p, w.h, &[1.0], &o).unwrap();
                let s = flash_ps(&pkg, p, w.s, &[1.0], &o).unwrap();
                assert!(
                    (h.flash.t - t).abs() < 1e-6 && (s.flash.t - t).abs() < 1e-6,
                    "{family:?} {p} {t}: {} {}",
                    h.flash.t,
                    s.flash.t
                );
            }
        }
    }
}

fn package(names: &[&str]) -> CubicPackage {
    let s = set(names);
    let base = CubicEos::from_set(&s, EosFamily::PengRobinson).unwrap();
    let config = EosConfig {
        kij: database_kij(&s, HydrocarbonKij::default()).unwrap().matrix,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..s.len()).map(|i| base.constants(i)).collect(), config).unwrap();
    CubicPackage::new(s, eos, Basis::default())
}

fn stream_notes(names: &[&str], z: &[f64], t: f64, p: f64) -> Vec<String> {
    let pkg = package(names);
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    stream_props(&pkg, &r).unwrap().notes
}

/// The warnings of the glycols alone, as the result of a solve tells them from information.
fn notes(names: &[&str], z: &[f64], t: f64, p: f64) -> Vec<String> {
    let mut n = stream_notes(names, z, t, p);
    n.retain(|n| is_glycol_warning(n));
    n
}

/// One warning per cause, each with its size, and none where nothing is known to be wrong.
#[test]
fn warnings_of_the_glycols() {
    let has = |n: &[String], text: &str| n.iter().filter(|m| m.contains(text)).count();
    let n = notes(
        &[
            "Methane",
            "Water",
            "Triethylene glycol",
            "Benzene",
            "N-butane",
            "Carbon dioxide",
        ],
        &[0.6, 0.05, 0.25, 0.001, 0.05, 0.049],
        310.0,
        7e6,
    );
    assert_eq!(
        has(
            &n,
            "about 10 % off on average. Above 98 mass % glycol about 25 % too dry"
        ),
        1,
        "{n:?}"
    );
    assert_eq!(
        has(
            &n,
            "Glycol in the gas is overestimated: triethylene glycol 1.5 to 7 times"
        ),
        1,
        "{n:?}"
    );
    assert_eq!(
        has(&n, "Solubility of N-butane in triethylene glycol is not calibrated"),
        1,
        "{n:?}"
    );
    assert_eq!(
        has(&n, "Benzene in triethylene glycol: not usable for emissions"),
        1,
        "{n:?}"
    );
    assert_eq!(has(&n, "Liquid heat capacity of triethylene glycol"), 1, "{n:?}");
    assert_eq!(n.len(), 5, "carbon dioxide met its limit and has no warning: {n:?}");
    let n = notes(
        &["Methane", "Carbon dioxide", "Water", "Ethylene glycol"],
        &[0.45, 0.05, 0.3, 0.2],
        310.0,
        7e6,
    );
    assert_eq!(has(&n, "Carbon dioxide in ethylene glycol up to 34 %"), 1, "{n:?}");
    assert_eq!(has(&n, "Methane in ethylene glycol up to 16 %"), 1, "{n:?}");
    assert_eq!(has(&n, "ethylene glycol about 5 times"), 1, "{n:?}");
    assert_eq!(n.len(), 2, "{n:?}");
    let n = notes(&["Water", DEG], &[0.6, 0.4], 380.0, 1e6);
    assert!(n.len() == 1 && n[0].contains("fitted to one paper"), "{n:?}");
    let n = notes(&["Carbon dioxide", DEG], &[0.3, 0.7], 303.15, 5e5);
    assert_eq!(
        has(&n, "carbon dioxide in diethylene glycol is about 2 times too high"),
        1,
        "{n:?}"
    );
    assert_eq!(has(&n, "not calibrated"), 0, "{n:?}");
    for (names, z) in [
        (["Water", "Ethylene glycol"], [0.5, 0.5]),
        (["Water", "Propylene glycol"], [0.5, 0.5]),
        (["Methane", "Triethylene glycol"], [1.0, 0.0]),
    ] {
        assert!(notes(&names, &z, 310.0, 1e6).is_empty(), "{names:?}");
    }
    // The density rule of an aqueous glycol is named once, as information; without water there is nothing to name.
    let density = |names: &[&str], z: &[f64]| has(&stream_notes(names, z, 310.0, 1e6), NOTE_WATER_ADDED);
    assert_eq!(density(&["Water", "Ethylene glycol"], &[0.5, 0.5]), 1);
    assert_eq!(density(&["Water", "Ethylene glycol"], &[0.0, 1.0]), 0);
    assert!(!is_glycol_warning(NOTE_WATER_ADDED));
}

/// The k_ij of the table reach the model, in both orders, and the unadopted pairs stay 0 with their reason.
#[test]
fn glycol_pairs_of_the_table() {
    let k = |a: &str, b: &str, t: f64| {
        let e = database_kij(&set(&[a, b]), HydrocarbonKij::default()).unwrap();
        let (k, r) = (
            e.matrix.at(0, 1, t).0,
            database_kij(&set(&[b, a]), HydrocarbonKij::default()).unwrap(),
        );
        assert_eq!(k, r.matrix.at(0, 1, t).0);
        (k, e.entries[0].source.label())
    };
    assert!((k("Water", "Ethylene glycol", 300.0).0 - (-0.0082 - 22.172 / 300.0)).abs() < 1e-15);
    assert!((k("Water", "Propylene glycol", 300.0).0 - (-0.10762 + 1.4125e-4 * 300.0)).abs() < 1e-15);
    assert_eq!(k("Water", DEG, 300.0).0, -0.1560);
    assert!((k("Water", "Triethylene glycol", 300.0).0 - (-0.1364 - 35.09 / 300.0)).abs() < 1e-15);
    for gas in ["Methane", "Ethane", "Propane"] {
        assert_eq!(k(gas, "Triethylene glycol", 300.0).0, 0.208);
    }
    assert!(
        k("Water", "Triethylene glycol", 300.0)
            .1
            .contains("below the D130 standard")
    );
    assert_eq!(k("Carbon dioxide", "Ethylene glycol", 300.0).0, 0.0966);
    assert_eq!(
        k("Hydrogen sulfide", "Triethylene glycol", 300.0),
        (0.0, "0 tested by the engine on one paper, 9 % off, D180".into())
    );
    // Carbon dioxide in diethylene glycol: one temperature measured, and a fitted value makes two gas-phase papers worse.
    assert!(k("Carbon dioxide", DEG, 300.0).0 == 0.0 && k("Carbon dioxide", DEG, 300.0).1.starts_with("default 0"));
    assert_eq!(k("Benzene", "Triethylene glycol", 300.0).0, 0.0);
}

/// Density of the liquid at T, P as a stream reports it, kg/m3.
fn density(names: &[&str], z: &[f64], t: f64, p: f64) -> f64 {
    let pkg = package(names);
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    assert_eq!(r.phases.len(), 1, "{names:?} {z:?} {t} {p}");
    stream_props(&pkg, &r).unwrap().phases[0].props.density
}

/// D180, Q7: water's volume added joins today's rule without a step where the water, the glycol or the rest goes to nothing, for one glycol, two
/// together, and beside another solvent.
#[test]
fn aqueous_glycol_density_has_no_step() {
    let glycols = ["Ethylene glycol", DEG, "Triethylene glycol", "Propylene glycol"];
    let close = |a: f64, b: f64, what: &str| assert!((a / b - 1.0).abs() < 1e-8, "{what}: {a} {b}");
    for (t, p) in [(290.0, 1e5), (350.0, 1e6), (420.0, 5e6), (320.0, 5e7)] {
        for g in glycols {
            // Water to 1, from the water-rich side; water to 0.
            close(
                density(&["Water", g], &[1.0 - 1e-10, 1e-10], t, p),
                density(&["Water", g], &[1.0, 0.0], t, p),
                g,
            );
            close(
                density(&["Water", g], &[1e-10, 1.0 - 1e-10], t, p),
                density(&["Water", g], &[0.0, 1.0], t, p),
                g,
            );
            // The glycol to 0 beside water and methanol, on both sides of half water.
            for w in [0.3, 0.8] {
                let with = density(&["Water", "Methanol", g], &[w, 1.0 - w - 1e-10, 1e-10], t, p);
                close(with, density(&["Water", "Methanol", g], &[w, 1.0 - w, 0.0], t, p), g);
            }
        }
        // Two new glycols: the second to 0, and one split into itself by the order of the components.
        let two = |a: f64, b: f64| density(&["Water", glycols[0], glycols[2]], &[1.0 - a - b, a, b], t, p);
        close(two(0.4, 1e-10), two(0.4, 0.0), "second glycol to 0");
        let turned = density(&[glycols[2], glycols[0], "Water"], &[0.2, 0.3, 0.5 + 1e-9], t, p);
        close(
            turned,
            density(&["Water", glycols[0], glycols[2]], &[0.5 + 1e-9, 0.3, 0.2], t, p),
            "order",
        );
    }
}

/// Along the composition and the temperature the density moves smoothly: no jump at half water, where the method of the pressure correction changes, nor
/// where the rule fades out near water's critical temperature.
#[test]
fn aqueous_glycol_density_is_smooth() {
    for g in ["Ethylene glycol", "Triethylene glycol", "Propylene glycol"] {
        for (t, p) in [(300.0, 1e5), (300.0, 2e7), (420.0, 2e6)] {
            let (a, b) = (
                density(&["Water", g], &[0.5, 0.5], t, p),
                density(&["Water", g], &[0.5 + 1e-9, 0.5 - 1e-9], t, p),
            );
            assert!((a / b - 1.0).abs() < 1e-3, "{g} {t} {p}: {a} {b}");
        }
    }
    // Fade: 0.90 to 0.95 of water's Tc (582 to 615 K), at a pressure that keeps one liquid.
    let rho = |t: f64| density(&["Water", "Ethylene glycol"], &[0.3, 0.7], t, 3e7);
    let mut last: Option<f64> = None;
    for k in 0..90 {
        let t = 560.0 + f64::from(k);
        let (a, b) = (rho(t), rho(t + 1.0));
        assert!(b < a, "{t}: {a} {b}");
        if let Some(l) = last {
            assert!(((b - a) - l).abs() < 0.5, "{t}: slope {l} {}", b - a);
        }
        last = Some(b - a);
    }
}
