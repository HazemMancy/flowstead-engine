//! D234: an oil in a liquid rich in glycol or methanol is found by a trial phase of its own.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(clippy::unwrap_used, reason = "test file")]

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, StabilityOptions, flash_pt, stability};
use fs_numerics::math;
use fs_thermo::{CubicEos, EosConfig, EosFamily, HydrocarbonKij, RootChoice, database_kij};

const PR: EosFamily = EosFamily::PengRobinson;
const SRK: EosFamily = EosFamily::Srk;

/// Mixtures of which the engine missed a phase before D234, at K and Pa, and the phases there are. From the random states of D233, rounded.
#[rustfmt::skip]
#[allow(clippy::type_complexity)]
const STATES: [(EosFamily, &[(&str, f64)], f64, f64, usize); 6] = [
    (PR, &[("Triethylene glycol", 0.978), ("Methane", 0.007), ("N-hexadecane", 0.015)], 291.66, 2.66e6, 2),
    (PR, &[("Methanol", 0.152), ("Diethylene glycol", 0.738), ("N-decane", 0.032), ("Hydrogen sulfide", 0.075), ("Ethane", 0.003)], 308.75, 7.89e5, 2),
    (SRK, &[("Methanol", 0.869), ("N-decane", 0.008), ("Ethylene glycol", 0.104), ("Hydrogen sulfide", 0.004), ("Carbon dioxide", 0.015)], 276.29, 1.71e5, 2),
    (SRK, &[("Ethylene glycol", 0.700), ("Nitrogen", 0.135), ("Propane", 0.165)], 316.19, 6.477e6, 3),
    (PR, &[("Water", 0.810), ("N-butane", 0.019), ("Carbon dioxide", 0.044), ("Ethane", 0.007), ("Methane", 0.007), ("Benzene", 0.113)], 388.29, 6.913e5, 3),
    // A control: a dry mixture whose two phases were found before as well.
    (PR, &[("N-eicosane", 0.05), ("Benzene", 0.15), ("Methane", 0.05), ("Propane", 0.05), ("Toluene", 0.70)], 330.0, 5.0e6, 2),
];

#[test]
fn the_oil_is_found() {
    for (family, feed, t, p, phases) in STATES {
        let names: Vec<&str> = feed.iter().map(|f| f.0).collect();
        let sum: f64 = feed.iter().map(|f| f.1).sum();
        let z: Vec<f64> = feed.iter().map(|f| f.1 / sum).collect();
        let n = z.len();
        let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
        let base = CubicEos::from_set(&set, family).unwrap();
        let mut config = EosConfig::of(&set, family);
        config.kij = database_kij(&set, HydrocarbonKij::default()).unwrap().matrix;
        let eos = CubicEos::new((0..n).map(|i| base.constants(i)).collect(), config).unwrap();
        let f = flash_pt(&eos, t, p, &z, &FlashOptions::default()).unwrap();
        assert_eq!(f.phases.len(), phases, "{names:?}");
        // No further phase from any pure compound, and equal fugacities.
        let extra_trials = (0..n)
            .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 1e-6 }).collect())
            .collect();
        let o = StabilityOptions {
            extra_trials,
            ..StabilityOptions::default()
        };
        let ln_f = |x: &[f64]| -> Vec<f64> {
            let e = eos.eval(t, p, x, RootChoice::MinGibbs).unwrap();
            x.iter().zip(e.ln_phi).map(|(x, l)| math::ln(*x) + l).collect()
        };
        let first = ln_f(&f.phases[0].x);
        for q in &f.phases {
            for (a, b) in ln_f(&q.x).iter().zip(&first) {
                assert!((a - b).abs() < 1e-8, "{names:?}");
            }
        }
        let a = stability(&eos, t, p, &f.phases[0].x, &o).unwrap();
        let lowest = a.trials.iter().map(|r| r.tm).fold(0.0, f64::min);
        assert!(lowest > -1e-7, "{names:?}: {lowest}");
    }
}
