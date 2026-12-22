//! Consistency of characterised fluids with Pedersen et al.'s k_ij (D156, option (a)): H, S, Cp and V agree with the
//! numerical derivatives of H, S and G, and the isotherms of the flash's overall molar volume do not cross.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::PedersenSet;
use fs_components::fluid::{FluidSpec, characterise_fluid};
use fs_components::plus_fraction::{C_MAX_DEFAULT, PlusSpec, ScnMolarMass, ScnSpec, SplitSpec};
use fs_flash::{FlashOptions, flash_pt};
use fs_thermo::characterised::{C7PlusShift, characterised_package};
use fs_thermo::ideal::Basis;
use fs_thermo::kij::HydrocarbonKij;
use fs_thermo::{CubicPackage, EosFamily, PhaseLabel, RootChoice};

/// A black oil: C1-C6 defined, C7-C9 measured, C10+ split and lumped into three groups.
fn fluid_spec() -> FluidSpec {
    let defined = [
        ("nitrogen", 0.5),
        ("carbon dioxide", 2.0),
        ("methane", 40.0),
        ("ethane", 7.0),
        ("propane", 5.0),
        ("isobutane", 1.0),
        ("n-butane", 2.5),
        ("isopentane", 1.0),
        ("n-pentane", 1.5),
        ("n-hexane", 2.0),
    ];
    let scns = [(7, 3.0, 96.0, 738.0), (8, 3.2, 107.0, 765.0), (9, 2.3, 121.0, 781.0)];
    FluidSpec {
        name: "oil".into(),
        defined: defined.iter().map(|&(n, z)| (n.to_owned(), z)).collect(),
        split: SplitSpec {
            scns: scns
                .iter()
                .map(|&(n, z, m, r)| ScnSpec {
                    carbon_number: n,
                    amount: z,
                    molar_mass: m,
                    rho15: Some(r),
                })
                .collect(),
            plus: PlusSpec {
                carbon_number: 10,
                amount: 29.0,
                molar_mass: 300.0,
                rho15: 880.0,
            },
            c_max: C_MAX_DEFAULT,
            molar_mass: ScnMolarMass::Table23ThenEq522,
            generalized_density: None,
        },
    }
}

/// The fluid for SRK and PR, unlumped and in three groups, with the Pedersen et al. 2024 k_ij.
fn packages() -> Vec<(String, CubicPackage, Vec<f64>)> {
    let mut out = Vec::new();
    for (set, family) in [
        (PedersenSet::Srk, EosFamily::Srk),
        (PedersenSet::PengRobinson, EosFamily::PengRobinson),
    ] {
        for groups in [None, Some(3)] {
            let f = characterise_fluid(&fluid_spec(), set, groups).unwrap();
            let pkg = characterised_package(
                &f,
                family,
                C7PlusShift::Constant,
                HydrocarbonKij::Pedersen2024 { family },
                Basis::default(),
            )
            .unwrap();
            out.push((format!("{family:?} {groups:?}"), pkg, f.z.clone()));
        }
    }
    out
}

/// Cp = dH/dT, Cp / T = dS/dT and V = dG/dP at fixed composition, by central differences, for the feed and for
/// each phase of its flash, on both roots.
#[test]
fn h_s_cp_v_match_numerical_derivatives() {
    let rel = |a: f64, b: f64| (a - b).abs() / b.abs().max(1e-300);
    for (name, pkg, z) in packages() {
        for t in [250.0, 350.0, 450.0] {
            for p in [1.0e6, 1.0e7, 3.0e7] {
                let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
                let mut comps = vec![z.clone()];
                comps.extend(r.phases.iter().map(|ph| ph.x.clone()));
                for x in &comps {
                    for root in [RootChoice::Liquid, RootChoice::Vapour] {
                        let at = |t: f64, p: f64| pkg.phase_props(t, p, x, root).unwrap();
                        let c = at(t, p);
                        let dt = 1e-3;
                        let (a, b) = (at(t + dt, p), at(t - dt, p));
                        let (ar, br) = (a.n_roots, b.n_roots);
                        if ar != c.n_roots || br != c.n_roots {
                            continue;
                        }
                        let cp = (a.h - b.h) / (2.0 * dt);
                        assert!(
                            rel(cp, c.cp) < 1e-6,
                            "{name} {t} K {p} Pa {root:?}: Cp {} dH/dT {cp}",
                            c.cp
                        );
                        let ds = (a.s - b.s) / (2.0 * dt);
                        assert!(
                            rel(ds, c.cp / t) < 1e-6,
                            "{name} {t} K {p} Pa {root:?}: dS/dT {ds} Cp/T {}",
                            c.cp / t
                        );
                        let dp = p * 1e-4;
                        let (a, b) = (at(t, p + dp), at(t, p - dp));
                        let v = (a.g - b.g) / (2.0 * dp);
                        assert!(
                            rel(v, c.molar_volume) < 1e-6,
                            "{name} {t} K {p} Pa {root:?}: dG/dP {v} V {}",
                            c.molar_volume
                        );
                    }
                }
            }
        }
    }
}

/// The isotherms of the overall molar volume of the flash do not cross: at each pressure V rises with T.
#[test]
fn isotherms_do_not_cross() {
    for (name, pkg, z) in packages() {
        for p in [0.5e6, 2.0e6, 5.0e6, 1.0e7, 2.0e7, 4.0e7, 6.0e7] {
            let mut last = 0.0_f64;
            for k in 0..17 {
                let t = 200.0 + 25.0 * f64::from(k);
                let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
                let v: f64 = r
                    .phases
                    .iter()
                    .map(|ph| {
                        let root = if ph.label == PhaseLabel::Vapour {
                            RootChoice::Vapour
                        } else {
                            RootChoice::Liquid
                        };
                        ph.fraction * pkg.phase_props(t, p, &ph.x, root).unwrap().molar_volume
                    })
                    .sum();
                assert!(
                    v > last,
                    "{name} {p} Pa: V {v} at {t} K not above {last} at {} K",
                    t - 25.0
                );
                last = v;
            }
        }
    }
}
