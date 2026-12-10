//! A characterised fluid's pseudo-components carry hf = s0 = 0 by convention (D150 Q-A17, D152): a separation's
//! energy balance must not depend on that, so it is the same on the formation basis and the IdealGas298 basis.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::PedersenSet;
use fs_components::fluid::{FluidSpec, characterise_fluid};
use fs_components::plus_fraction::{C_MAX_DEFAULT, PlusSpec, ScnMolarMass, ScnSpec, SplitSpec};
use fs_flash::{EnergySpec, FlashOptions, flash_energy_of, flash_pt};
use fs_thermo::characterised::{C7PlusShift, characterised_package};
use fs_thermo::ideal::{Basis, EnthalpyBasis};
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

fn packages() -> (CubicPackage, CubicPackage, Vec<f64>) {
    let fluid = characterise_fluid(&fluid_spec(), PedersenSet::Srk, Some(3)).unwrap();
    let make = |enthalpy| {
        let basis = Basis {
            enthalpy,
            ..Basis::default()
        };
        characterised_package(
            &fluid,
            EosFamily::Srk,
            C7PlusShift::None,
            HydrocarbonKij::default(),
            basis,
        )
        .unwrap()
    };
    (
        make(EnthalpyBasis::Formation),
        make(EnthalpyBasis::IdealGas298),
        fluid.z.clone(),
    )
}

/// Overall molar enthalpy at (T, P), and the phase fractions and phase enthalpies of the flash.
fn state(pkg: &CubicPackage, t: f64, p: f64, z: &[f64]) -> (f64, Vec<(f64, f64)>) {
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    let (h, _) = flash_energy_of(pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap();
    let phases = r
        .phases
        .iter()
        .map(|ph| {
            let root = if ph.label == PhaseLabel::Vapour {
                RootChoice::Vapour
            } else {
                RootChoice::Liquid
            };
            (ph.fraction, pkg.phase_props(t, p, &ph.x, root).unwrap().h)
        })
        .collect();
    (h, phases)
}

/// A heater (feed at 300 K, 50 bar, to 420 K) and an isothermal separator at 420 K, 20 bar: the duties are the same
/// on both bases, and the separator's products balance its overall enthalpy on each.
#[test]
fn separation_balance_is_basis_independent() {
    let (formation, ig298, z) = packages();
    let duties = |pkg: &CubicPackage| {
        let (h_feed, _) = state(pkg, 300.0, 50e5, &z);
        let (h_heated, _) = state(pkg, 420.0, 50e5, &z);
        let (h_sep, phases) = state(pkg, 420.0, 20e5, &z);
        assert!(phases.len() >= 2, "the separator is two-phase");
        let products: f64 = phases.iter().map(|&(beta, h)| beta * h).sum();
        let closure = (products - h_sep).abs() / h_sep.abs().max(1.0);
        assert!(closure < 1e-9, "products balance the separator: {closure:e}");
        (h_heated - h_feed, h_sep - h_feed)
    };
    let (heater_f, sep_f) = duties(&formation);
    let (heater_i, sep_i) = duties(&ig298);
    assert!(heater_f > 0.0);
    for (a, b, what) in [(heater_f, heater_i, "heater"), (sep_f, sep_i, "separator")] {
        let rel = (a - b).abs() / a.abs().max(1.0);
        assert!(rel < 1e-9, "{what} duty: formation {a}, IdealGas298 {b}");
    }
}
