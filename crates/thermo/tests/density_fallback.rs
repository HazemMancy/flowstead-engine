//! A density that cannot be computed never stops a phase, and is never silent (D173): the EOS volume stands, a warning says
//! what failed, and the failure is counted.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use fs_components::{Characterisation, ComponentSet, Compound, Database, HypotheticalSpec, characterise};
use fs_thermo::density::{FALLBACK, LiquidDensityMethod, costald_constants, fallbacks};
use fs_thermo::ideal::Basis;
use fs_thermo::pseudo_density::{DensityConstants, DensityDatum, PseudoDensity, is_warning};
use fs_thermo::{CubicEos, CubicPackage, EosFamily, PhaseProps, RootChoice};

fn failures(q: &PhaseProps) -> Vec<&String> {
    q.notes.iter().filter(|n| n.starts_with(FALLBACK)).collect()
}

fn liquid(pkg: &CubicPackage, x: &[f64]) -> PhaseProps {
    pkg.phase_props_without_energy(300.0, 5e6, x, RootChoice::Liquid, None, None)
        .unwrap()
}

#[test]
fn a_phase_whose_density_fails_takes_the_eos_volume_and_says_so() {
    let set = ComponentSet::from_names(Database::builtin(), &["N-hexane", "N-decane"]).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let good = CubicPackage::new(set, eos, Basis::default());
    let mut k: Vec<_> = good.set.iter().map(costald_constants).collect();
    k[1].as_mut().unwrap().vstar = f64::NAN;
    let mut bad = good.clone();
    bad.liquid_density = LiquidDensityMethod::Costald(k);
    let mut plain = good.clone();
    plain.liquid_density = LiquidDensityMethod::Eos;

    let before = fallbacks();
    let q = liquid(&bad, &[0.4, 0.6]);
    assert_eq!(q.density.to_bits(), liquid(&plain, &[0.4, 0.6]).density.to_bits());
    let n = failures(&q);
    assert_eq!(n.len(), 1, "{:?}", q.notes);
    for part in [
        "300.00 K",
        "NaN",
        "equation of state",
        "density",
        "volume flow",
        "viscosity",
    ] {
        assert!(n[0].contains(part), "{part}: {}", n[0]);
    }
    assert!(is_warning(n[0]));
    assert_eq!(fallbacks() - before, 1);
    // The component with the fault is not there: nothing fails.
    assert!(failures(&liquid(&bad, &[1.0, 0.0])).is_empty() && failures(&liquid(&good, &[0.4, 0.6])).is_empty());
    assert_eq!(fallbacks() - before, 1);
}

fn cut(name: &str, tb: f64, mw: f64, sg: f64) -> Compound {
    let spec = HypotheticalSpec {
        name: name.into(),
        nbp: Some(tb),
        molar_mass: Some(mw),
        sg: Some(sg),
        ..Default::default()
    };
    characterise(&spec, Characterisation::default(), 0).unwrap().compound
}

/// A cut's V* that cannot be solved: acentric factors that make COSTALD's volume negative.
#[test]
fn a_cut_without_a_solvable_volume_is_named() {
    let mut set = ComponentSet::new_empty();
    for c in [cut("light", 400.0, 105.0, 0.75), cut("heavy", 600.0, 230.0, 0.85)] {
        set.push_hypothetical(c).unwrap();
    }
    let datum = |i: usize, omega: Option<f64>| {
        let c = set.get(i).unwrap();
        Some(DensityDatum {
            rho: [750.0, 850.0][i],
            t: 288.15,
            constants: Some(DensityConstants {
                tc: c.tc.value,
                pc: c.pc.value,
                omega: omega.unwrap_or(c.omega.value),
            }),
        })
    };
    let d = PseudoDensity::new(set.iter(), &[datum(0, Some(9.0)), datum(1, None)]).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let mut pkg = CubicPackage::new(set, eos, Basis::default());
    pkg.liquid_density = LiquidDensityMethod::Costald(d.constants(&pkg.set));
    pkg.pseudo_density = Some(d);
    let before = fallbacks();
    let q = liquid(&pkg, &[0.3, 0.7]);
    let n = failures(&q);
    assert_eq!(n.len(), 1, "{:?}", q.notes);
    assert!(n[0].contains("light") && n[0].contains("characteristic volume") && n[0].contains("partial molar volume"));
    assert!(q.density > 700.0 && q.density < 900.0, "{}", q.density);
    assert_eq!(fallbacks() - before, 1);
    assert!(failures(&liquid(&pkg, &[0.0, 1.0])).is_empty());
}
