//! The package of a characterised fluid (task M5A-3, D152): the C7+ shift reproduces each pseudo-component's
//! density at 15 C, the pseudo-components take hydrocarbon k_ij, and the coefficient set must match the family.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::PedersenSet;
use fs_components::fluid::{CharacterisedFluid, FluidSpec, characterise_fluid};
use fs_components::plus_fraction::{C_MAX_DEFAULT, PlusSpec, ScnMolarMass, SplitSpec};
use fs_thermo::characterised::{C7PlusShift, characterised_package};
use fs_thermo::ideal::Basis;
use fs_thermo::kij::{HydrocarbonKij, database_kij};
use fs_thermo::{EosFamily, KijSource, RootChoice};

fn fluid(set: PedersenSet, groups: Option<usize>) -> CharacterisedFluid {
    let spec = FluidSpec {
        name: "oil".into(),
        defined: vec![
            ("carbon dioxide".into(), 2.0),
            ("methane".into(), 45.0),
            ("propane".into(), 8.0),
        ],
        split: SplitSpec {
            scns: vec![],
            plus: PlusSpec {
                carbon_number: 7,
                amount: 45.0,
                molar_mass: 220.0,
                rho15: 850.0,
            },
            c_max: C_MAX_DEFAULT,
            molar_mass: ScnMolarMass::Table23ThenEq522,
            generalized_density: None,
        },
    };
    characterise_fluid(&spec, set, groups).unwrap()
}

/// Eq. 5.6 is defined so the shifted liquid of each pseudo-component, alone at 15 C and 1 atm, has its rho15:
/// for single SCNs and for lumps, with SRK and PR.
#[test]
fn c7plus_shift_gives_rho15() {
    for (set, family) in [
        (PedersenSet::Srk, EosFamily::Srk),
        (PedersenSet::PengRobinson, EosFamily::PengRobinson),
    ] {
        for groups in [None, Some(4)] {
            let f = fluid(set, groups);
            let pkg = characterised_package(
                &f,
                family,
                C7PlusShift::Constant,
                HydrocarbonKij::default(),
                Basis::default(),
            )
            .unwrap();
            let n = f.set.len();
            for (k, p) in f.pseudos.iter().enumerate() {
                let mut x = vec![0.0; n];
                x[f.n_defined + k] = 1.0;
                let props = pkg.phase_props(288.15, 101_325.0, &x, RootChoice::Liquid).unwrap();
                let rel = (props.density - p.rho15).abs() / p.rho15;
                assert!(
                    rel < 1e-9,
                    "{family:?} {}: {} against {}",
                    p.name(),
                    props.density,
                    p.rho15
                );
            }
        }
    }
}

/// Pseudo-components are hydrocarbons of their carbon number: Chueh-Prausnitz with the other hydrocarbons, the
/// Nishiumi alkane group with CO2, labelled extrapolated above C16.
#[test]
fn pseudo_components_take_hydrocarbon_kij() {
    let f = fluid(PedersenSet::Srk, None);
    let table = database_kij(&f.set, HydrocarbonKij::default()).unwrap();
    let src = |i: usize, j: usize| {
        table
            .entries
            .iter()
            .find(|e| (e.i, e.j) == (i.min(j), i.max(j)))
            .map(|e| e.source.clone())
            .unwrap()
    };
    let co2 = 0;
    let names: Vec<String> = f.set.iter().map(|c| c.name.to_string()).collect();
    let index = |name: &str| {
        names
            .iter()
            .position(|c| c == name)
            .unwrap_or_else(|| panic!("{name} not in {names:?}"))
    };
    let (c7, c16, c17, c80) = (index("C7"), index("C16"), index("C17"), index("C80"));
    assert_eq!(src(co2, c7), KijSource::Nishiumi1988 { group: 5 });
    assert_eq!(src(co2, c16), KijSource::Nishiumi1988 { group: 5 });
    assert_eq!(
        src(co2, c17),
        KijSource::Nishiumi1988Extrapolated {
            group: 5,
            carbon_number: 17
        }
    );
    assert_eq!(
        src(co2, c80),
        KijSource::Nishiumi1988Extrapolated {
            group: 5,
            carbon_number: 80
        }
    );
    assert!(matches!(
        src(index("Methane"), c7),
        KijSource::ChuehPrausnitz1967 { .. }
    ));
    assert!(matches!(src(c7, c80), KijSource::ChuehPrausnitz1967 { .. }));
    assert!(table.not_covered().next().is_none());
}

/// A lump's carbon number is its rounded mole-mean.
#[test]
fn lump_carbon_number_is_rounded_mole_mean() {
    let f = fluid(PedersenSet::Srk, Some(3));
    for (k, p) in f.pseudos.iter().enumerate() {
        let c = f.set.iter().nth(f.n_defined + k).unwrap();
        let n = c.carbon_number.as_ref().unwrap().value;
        assert_eq!(n, p.carbon_number.round());
        assert!(n >= f64::from(p.first) && n <= f64::from(p.last), "{}: {n}", p.name());
    }
}

/// The Pedersen properties belong to one family: the other is refused.
#[test]
fn family_mismatch_is_refused() {
    let f = fluid(PedersenSet::Srk, Some(3));
    let r = characterised_package(
        &f,
        EosFamily::PengRobinson,
        C7PlusShift::None,
        HydrocarbonKij::default(),
        Basis::default(),
    );
    assert!(r.is_err());
}
