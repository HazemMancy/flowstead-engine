//! D233: the equation of state of a request to `solve` is configured as [`CubicEos::from_set`] does it, field by field.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::panic)]

use fs_components::{ComponentSet, Database};
use fs_thermo::{CubicEos, EosConfig, EosFamily, HydrocarbonKij, database_kij};
use serde_json::json;

fn configs(names: &[&str], package: &str, family: EosFamily) -> (EosConfig, EosConfig) {
    let fs = json!({ "propertyPackage": package, "compounds": names });
    let solve = fs_api::package(&serde_json::from_value(fs).unwrap()).unwrap();
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    (
        solve.eos.config().clone(),
        CubicEos::from_set(&set, family).unwrap().config().clone(),
    )
}

/// Every compound of the database alone, and all of them together, in the three packages. No `..` below: a new field of
/// `EosConfig` stops this test from compiling until it is compared, or named as an exception, here.
#[test]
fn solve_configures_the_equation_as_from_set() {
    let all: Vec<&str> = Database::builtin().compounds().iter().map(|c| &*c.name).collect();
    let mut sets: Vec<Vec<&str>> = all.iter().map(|n| vec![*n]).collect();
    sets.push(all);
    let (mut with_k1, mut with_trial, mut quantum) = (0, 0, 0);
    for (package, family) in [
        ("Peng-Robinson (PR)", EosFamily::PengRobinson),
        ("PR78", EosFamily::PengRobinson78),
        ("SRK", EosFamily::Srk),
    ] {
        for names in &sets {
            let (solve, from_set) = configs(names, package, family);
            let EosConfig {
                family: solve_family,
                water_alpha,
                kij,
                quantum: solve_quantum,
                alpha_k1,
                multiphase_trial,
            } = solve;
            let at = format!("{package} {names:?}");
            assert_eq!(solve_family, from_set.family, "{at}");
            assert_eq!(water_alpha, from_set.water_alpha, "{at}");
            assert_eq!(alpha_k1, from_set.alpha_k1, "{at}");
            assert_eq!(multiphase_trial, from_set.multiphase_trial, "{at}");
            // `from_set` has no k_ij; a request takes the engine's.
            let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
            assert_eq!(
                kij,
                database_kij(&set, HydrocarbonKij::default()).unwrap().matrix,
                "{at}"
            );
            // The one exception (`without_quantum_gases`, D233), until D232: then this becomes an equality.
            assert!(
                solve_quantum.len() == names.len() && solve_quantum.iter().all(Option::is_none),
                "{at}"
            );
            with_k1 += alpha_k1.iter().filter(|k| **k > 0.0).count();
            with_trial += multiphase_trial.iter().filter(|t| **t).count();
            quantum += from_set.quantum.iter().flatten().count();
        }
    }
    // Each compound twice in each package: diethylene glycol; hydrogen and helium.
    assert_eq!((with_k1, quantum), (6, 12));
    assert!(with_trial >= 6 * 7, "{with_trial}");
}
