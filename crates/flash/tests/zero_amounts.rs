//! A compound listed at x = 0 changes no bit of a flash, a saturation point, an envelope, a critical point, a water dew
//! point or a hydrate point (D169). The stream properties and transport are tested in `crates/api/tests/zero_amounts.rs`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use fs_components::{ComponentSet, Database};
use fs_flash::hydrate::{HydrateOptions, hydrate_t};
use fs_flash::tv::{VolumeFlashOptions, flash_tv, flash_uv};
use fs_flash::water_dew::{WaterDewOptions, water_dew_t};
use fs_flash::{
    EnergyFlashOptions, EnergySpec, EnvelopeOptions, FlashOptions, PtFlash, SaturationOptions, WaterHandling,
    critical_points, flash_energy_of, flash_p_vf, flash_ph, flash_ps, flash_pt, flash_t_vf, phase_envelope,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, WaterKij, database_kij_with};

const EXTRA: [&str; 7] = [
    "Hydrogen",
    "Helium",
    "Methanol",
    "Ethane",
    "N-eicosane",
    "Propylene glycol",
    "Hydrogen sulfide",
];

fn package(names: &[&str]) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let base = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let kij = database_kij_with(&set, HydrocarbonKij::default(), WaterKij::Engine)
        .unwrap()
        .matrix;
    let config = EosConfig {
        kij,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

fn numbers(out: &mut Vec<(&'static str, u64)>, what: &'static str, r: &PtFlash) {
    out.push((what, r.t.to_bits()));
    out.push((what, r.p.to_bits()));
    for ph in &r.phases {
        out.push((what, ph.fraction.to_bits()));
        out.push((what, ph.eval.z.to_bits()));
    }
}

/// Every number of the calculations on the feed `z` of `names`.
fn all(names: &[&str], z: &[f64], (t, p): (f64, f64)) -> Vec<(&'static str, u64)> {
    let pkg = package(names);
    let mut out = Vec::new();
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    assert_eq!(r.phases.len(), 2, "a two-phase state is wanted: {names:?}");
    numbers(&mut out, "PT", &r);
    let (h, _) = flash_energy_of(&pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap();
    let (s, _) = flash_energy_of(&pkg, &r, EnergySpec::Entropy(0.0)).unwrap();
    let e = EnergyFlashOptions::default();
    // Off the state itself, so that the solver iterates.
    numbers(&mut out, "PH", &flash_ph(&pkg, 0.5 * p, h, z, &e).unwrap().flash);
    numbers(&mut out, "PS", &flash_ps(&pkg, 0.5 * p, s, z, &e).unwrap().flash);
    let v = fs_flash::tv::flash_volume_of(&pkg, &r);
    let vo = VolumeFlashOptions::default();
    numbers(&mut out, "TV", &flash_tv(&pkg, t, 1.1 * v, z, &vo).unwrap().flash);
    let u = fs_flash::tv::flash_internal_energy_of(&pkg, &r).unwrap();
    numbers(&mut out, "UV", &flash_uv(&pkg, u, 1.1 * v, z, &vo).unwrap().flash);
    let so = SaturationOptions::default();
    for vf in [0.0, 0.3, 1.0] {
        if let Ok(q) = flash_t_vf(&pkg.eos, t, vf, z, &so) {
            out.push(("T-VF", q.primary.p.to_bits()));
        }
        if let Ok(q) = flash_p_vf(&pkg.eos, p, vf, z, &so) {
            out.push(("P-VF", q.primary.t.to_bits()));
        }
    }
    for c in critical_points(&pkg.eos, z).unwrap() {
        out.push(("critical point", c.t.to_bits()));
        out.push(("critical point", c.p.to_bits()));
    }
    if let Ok(env) = phase_envelope(&pkg.eos, z, 1.0, &EnvelopeOptions::default()) {
        for q in &env.points {
            out.push(("envelope", q.t.to_bits()));
            out.push(("envelope", q.p.to_bits()));
        }
        for c in &env.critical {
            out.push(("envelope critical point", c.p.to_bits()));
        }
    }
    if names.contains(&"Water") {
        let w = water_dew_t(&pkg, p, z, WaterHandling::Rigorous, &WaterDewOptions::default()).unwrap();
        out.push(("water dew point", w.dew.t.to_bits()));
        if !names.contains(&"Methanol") {
            let y = hydrate_t(&pkg, p, z, WaterHandling::Rigorous, &HydrateOptions::default()).unwrap();
            out.push(("hydrate", y.t.to_bits()));
        }
    }
    out
}

#[test]
fn a_compound_at_zero_changes_no_bit() {
    type Case = (&'static [&'static str], &'static [f64], (f64, f64));
    let cases: [Case; 3] = [
        (&["Methane", "N-decane"], &[0.6, 0.4], (320.0, 5e6)),
        (&["Propane", "N-pentane"], &[0.5, 0.5], (320.0, 6e5)),
        (&["Methane", "Propane", "Water"], &[0.85, 0.1, 0.05], (300.0, 5e6)),
    ];
    let mut bad = Vec::new();
    for (names, z, state) in cases {
        let base = all(names, z, state);
        for e in EXTRA {
            // First and last in the list: the order of the present components stays.
            for first in [true, false] {
                let (mut n, mut x) = (names.to_vec(), z.to_vec());
                let at = if first { 0 } else { n.len() };
                n.insert(at, e);
                x.insert(at, 0.0);
                let got = all(&n, &x, state);
                let got: Vec<_> = got.into_iter().collect();
                let want: Vec<_> = base
                    .iter()
                    .copied()
                    .filter(|q| q.0 != "hydrate" || e != "Methanol")
                    .collect();
                if got.len() != want.len() {
                    bad.push(format!("{names:?} + {e}: {} numbers, not {}", got.len(), want.len()));
                }
                if let Some((g, w)) = got.iter().zip(&want).find(|(g, w)| g != w) {
                    bad.push(format!(
                        "{names:?} + {e} (first {first}): {} {} against {}",
                        g.0,
                        f64::from_bits(g.1),
                        f64::from_bits(w.1)
                    ));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
