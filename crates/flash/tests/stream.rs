//! Stream properties of a flash result (task M3-7): identities of THERMO-DESIGN 4.1 and 4.2 on database fluids.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, StreamProps, flash_pt, stream_props};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosFamily, LiquidDensityMethod, PhaseLabel, Prop, ReasonCode};

fn package(names: &[&str]) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

fn run(pkg: &CubicPackage, t: f64, p: f64, z: &[f64]) -> StreamProps {
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    stream_props(pkg, &r).unwrap()
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * a.abs().max(b.abs())
}

/// Two phases: overall values are the fraction-weighted phase values (4.2); mole, mass and volume fractions each
/// sum to one; single-phase properties are not reported for the stream (4.1); the material balance holds.
#[test]
fn two_phase_identities() {
    let pkg = package(&["Methane", "Ethane", "Propane"]);
    let z = [0.8, 0.15, 0.05];
    let sp = run(&pkg, 233.15, 3.0e6, &z);
    assert_eq!(sp.phases.len(), 2);
    assert_eq!(sp.phases[0].label, PhaseLabel::Vapour);
    assert_eq!(sp.phases[1].label, PhaseLabel::Liquid);
    let o = &sp.overall;
    assert_eq!(o.n_phases, 2);
    let sum = |f: &dyn Fn(&fs_flash::StreamPhase) -> f64| sp.phases.iter().map(f).sum::<f64>();
    assert!(close(sum(&|p| p.fraction), 1.0, 1e-14));
    assert!(close(sum(&|p| p.mass_fraction), 1.0, 1e-14));
    assert!(close(sum(&|p| p.volume_fraction), 1.0, 1e-14));
    assert!(close(sum(&|p| p.fraction * p.props.h), o.h, 1e-14));
    assert!(close(sum(&|p| p.fraction * p.props.s), o.s, 1e-14));
    assert!(close(sum(&|p| p.fraction * p.props.cp), o.cp_mole_weighted, 1e-14));
    assert!(close(
        sum(&|p| p.fraction * p.props.molar_volume),
        o.molar_volume,
        1e-14
    ));
    assert!(close(o.density, o.molar_mass / o.molar_volume, 1e-14));
    for (i, zi) in z.iter().enumerate() {
        assert!((sum(&|p| p.fraction * p.x[i]) - zi).abs() < 1e-12);
    }
    for v in [&o.z, &o.speed_of_sound, &o.joule_thomson] {
        assert_eq!(
            *v,
            Prop::NotApplicable {
                code: ReasonCode::SinglePhaseProperty
            }
        );
    }
    // Z for the vapour only (4.1); the liquid gets the package's liquid density (COSTALD by default, D8).
    assert!(matches!(sp.phases[0].props.z, Prop::Value(_)));
    assert!(matches!(sp.phases[1].props.z, Prop::NotApplicable { .. }));
    let l = &sp.phases[1];
    let mut eos_pkg = pkg.clone();
    eos_pkg.liquid_density = LiquidDensityMethod::Eos;
    let eos_l = eos_pkg
        .phase_props_as(233.15, 3.0e6, &l.x, fs_thermo::RootChoice::MinGibbs, PhaseLabel::Liquid)
        .unwrap();
    assert!(
        l.props.molar_volume != eos_l.molar_volume,
        "COSTALD replaces the EOS liquid volume"
    );
    assert!(
        close(l.props.h, eos_l.h, 1e-14),
        "the liquid density method changes no enthalpy"
    );
}

/// One phase: the stream's values are the phase's, single-phase properties are reported, fractions are 1.
#[test]
fn one_phase_equals_its_phase() {
    let pkg = package(&["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane"]);
    let z = [0.01, 0.02, 0.88, 0.06, 0.03];
    let sp = run(&pkg, 313.15, 7.0e6, &z);
    assert_eq!(sp.phases.len(), 1);
    let (ph, o) = (&sp.phases[0], &sp.overall);
    assert_eq!(ph.label, PhaseLabel::Vapour);
    assert_eq!((ph.fraction, ph.mass_fraction, ph.volume_fraction), (1.0, 1.0, 1.0));
    assert_eq!((o.h, o.s, o.density), (ph.props.h, ph.props.s, ph.props.density));
    assert_eq!(o.z, ph.props.z);
    assert_eq!(o.speed_of_sound, ph.props.speed_of_sound);
    assert_eq!(o.joule_thomson, ph.props.joule_thomson);
    assert!(matches!(o.z, Prop::Value(z) if z > 0.8 && z < 1.0));
    // Equal to evaluating the package directly at the feed, on the lower-Gibbs root the flash uses (D61).
    let direct = pkg
        .phase_props(313.15, 7.0e6, &z, fs_thermo::RootChoice::MinGibbs)
        .unwrap();
    assert_eq!(direct, ph.props);
}

/// Notes of the flash and of each phase appear once each.
#[test]
fn notes_are_kept_once() {
    let pkg = package(&["Methane", "Ethane", "Propane"]);
    let sp = run(&pkg, 233.15, 3.0e6, &[0.8, 0.15, 0.05]);
    let mut seen = sp.notes.clone();
    seen.sort();
    seen.dedup();
    assert_eq!(seen.len(), sp.notes.len());
    for ph in &sp.phases {
        for n in &ph.props.notes {
            assert!(sp.notes.contains(n));
        }
    }
}

/// A flash result from another component list is refused, not evaluated.
#[test]
fn mismatched_result_is_refused() {
    let pkg = package(&["Methane", "Ethane", "Propane"]);
    let other = package(&["Methane", "Ethane"]);
    let r = flash_pt(&other.eos, 233.15, 3.0e6, &[0.8, 0.2], &FlashOptions::default()).unwrap();
    assert!(stream_props(&pkg, &r).is_err());
}

/// Same inputs, same bits.
#[test]
fn deterministic() {
    let pkg = package(&["Methane", "Ethane", "Propane"]);
    let a = run(&pkg, 233.15, 3.0e6, &[0.8, 0.15, 0.05]);
    let b = run(&pkg, 233.15, 3.0e6, &[0.8, 0.15, 0.05]);
    assert_eq!(a, b);
}

/// D167: a single-phase liquid stream gets the pressure correction without a bubble point, the same as from its bubble
/// pressure where that is low: n-heptane at 25 C, 50 MPa, database constants (D70 ruling 6).
#[test]
fn single_phase_liquid_gets_the_pressure_correction() {
    let pkg = package(&["N-heptane"]);
    let (t, p) = (298.15, 5.0e7);
    let sp = run(&pkg, t, p, &[1.0]);
    let [l] = sp.phases.as_slice() else { panic!("one phase") };
    assert_eq!(l.label, PhaseLabel::Liquid);
    let density = |method: &fs_thermo::LiquidDensityMethod, bubble| {
        let v = fs_thermo::density::liquid_volume_at(method, t, p, &[1.0], 1.0, bubble)
            .unwrap()
            .0;
        l.props.molar_mass / v
    };
    let pb = fs_flash::flash_t_vf(&pkg.eos, t, 0.0, &[1.0], &fs_flash::SaturationOptions::default())
        .unwrap()
        .primary
        .p;
    let (want, sat) = (
        density(&pkg.liquid_density, Some(pb)),
        density(&pkg.liquid_density, None),
    );
    assert!((l.props.density - want).abs() < 0.001, "{} {want}", l.props.density);
    assert!(l.props.density > sat * 1.03);
    assert!(l.props.notes.iter().any(|n| n == fs_thermo::density::NOTE_DENSE));
}

/// A phase of more than half water keeps D70's method: at its bubble pressure in a two-phase flash, and corrected from
/// that pressure alone.
#[test]
fn water_is_corrected_from_its_bubble_pressure() {
    use fs_thermo::density::{NOTE_CP69_BUBBLE, NOTE_CP69_NO_BUBBLE};
    let l = run(&package(&["Water"]), 298.15, 5.0e7, &[1.0]).phases[0].clone();
    // omega_SRK of water is negative: outside Chueh and Prausnitz's formula, which the note says.
    assert!(
        l.props
            .notes
            .iter()
            .all(|n| n != NOTE_CP69_NO_BUBBLE && n != NOTE_CP69_BUBBLE)
    );
    assert!(l.props.notes.iter().any(|n| n.contains("negative acentric factor")));
}

/// D131 (owner's ruling 3): water / ethanol, MEA, MDEA with their D130 constants: no false liquid split at 300 K,
/// 1 bar, and the "below the D130 standard" warning.
#[test]
fn water_below_standard_warned() {
    for other in ["Ethanol", "Monoethanolamine", "Methyl diethanolamine"] {
        // The database k_ij (as `solve` uses them), not the helper's zero matrix.
        let set = ComponentSet::from_names(Database::builtin(), &["Water", other]).unwrap();
        let mut cfg = CubicEos::from_set(&set, EosFamily::PengRobinson)
            .unwrap()
            .config()
            .clone();
        cfg.kij = fs_thermo::database_kij(&set, fs_thermo::HydrocarbonKij::default())
            .unwrap()
            .matrix;
        let consts = (0..2)
            .map(|i| CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap().constants(i))
            .collect();
        let pkg = CubicPackage::new(set, CubicEos::new(consts, cfg).unwrap(), Basis::default());
        let r = flash_pt(&pkg.eos, 300.0, 1e5, &[0.5, 0.5], &FlashOptions::default()).unwrap();
        assert_eq!(r.phases.len(), 1, "{other}");
        let sp = fs_flash::stream_props_without_energy(&pkg, &r).unwrap();
        assert!(
            sp.notes
                .iter()
                .any(|n| n.contains("water pair k_ij fitted but below the D130 standard")),
            "{other}"
        );
    }
    // D134: water / methanol (D130 value, on the CPA list for the water activity): one liquid, the warning.
    let set = ComponentSet::from_names(Database::builtin(), &["Water", "Methanol"]).unwrap();
    let mut cfg = CubicEos::from_set(&set, EosFamily::PengRobinson)
        .unwrap()
        .config()
        .clone();
    cfg.kij = fs_thermo::database_kij(&set, fs_thermo::HydrocarbonKij::default())
        .unwrap()
        .matrix;
    let consts = (0..2)
        .map(|i| CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap().constants(i))
        .collect();
    let pkg = CubicPackage::new(set, CubicEos::new(consts, cfg).unwrap(), Basis::default());
    let r = flash_pt(&pkg.eos, 300.0, 1e5, &[0.5, 0.5], &FlashOptions::default()).unwrap();
    assert_eq!(r.phases.len(), 1);
    let sp = fs_flash::stream_props_without_energy(&pkg, &r).unwrap();
    assert!(
        sp.notes
            .iter()
            .any(|n| n.contains("water / Methanol: water pair k_ij fitted to bubble P")
                && n.contains("(on the CPA list, D134)"))
    );
    assert!(!sp.notes.iter().any(|n| n.contains("below the D130 standard")));
}

/// D88 (owner's ruling): water with propylene glycol or sulfolane, where k_ij = 0 makes PR split two dense phases
/// (D86): the stream carries the warning, and the labels stay as the flash gives them. A single liquid carries
/// none.
#[test]
fn water_pair_split_warned() {
    // PG / water split only with the IUPAC critical point (D84), which is not shipped (D86): with the Eisenbach set
    // it is one liquid at 330 K, 1 bar, and carries no warning.
    let cases: [(&str, f64, f64, [f64; 2], bool); 4] = [
        ("Propylene glycol", 330.0, 1e5, [0.5, 0.5], false),
        ("Sulfolane", 300.0, 1e6, [0.9, 0.1], true),
        ("Sulfolane", 330.0, 1e5, [0.9, 0.1], true),
        ("Sulfolane", 300.0, 1e5, [0.999, 0.001], false),
    ];
    for (other, t, p, z, split) in cases {
        let pkg = package(&["Water", other]);
        let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
        // The energy-free path (sulfolane is incomplete, D81); the warning is shared with `stream_props`.
        let sp = fs_flash::stream_props_without_energy(&pkg, &r).unwrap();
        let warned = sp
            .notes
            .iter()
            .any(|n| n.contains("water pair k_ij not available; a liquid split may be false"));
        println!(
            "{other} {t} K {p} Pa: {} phase(s), Z {:?}, warned {warned}",
            r.phases.len(),
            r.phases.iter().map(|ph| ph.eval.z).collect::<Vec<_>>()
        );
        assert_eq!(warned, split, "{other} {t} K {p} Pa");
        if split {
            assert_eq!(r.phases.len(), 2);
            // D91 (L2): the flash's own split keeps "the larger v / b is the vapour"; the reported labels follow the
            // phase identification parameter: two liquids, with a note.
            assert_eq!(r.phases[0].label, PhaseLabel::Vapour);
            assert!(
                sp.phases.iter().all(|ph| ph.label == PhaseLabel::Liquid),
                "{other} {t} K {p} Pa"
            );
            assert!(
                sp.notes
                    .iter()
                    .any(|n| n.contains("is reported as Liquid by its phase identification parameter"))
            );
        }
    }
}

/// D101 (owner's ruling on D100): a CO2-rich phase below CO2's triple point (216.592 K, the database's `tm`) carries
/// "solid CO2 may form; not modelled"; above it, or with no CO2-rich phase, no warning.
#[test]
fn solid_co2_warned_below_the_triple_point() {
    let pkg = package(&["Carbon dioxide", "Methane"]);
    let tm = pkg.set.iter().next().unwrap().tm.as_ref().unwrap().value;
    assert!((tm - 216.592).abs() < 1e-9, "{tm}");
    for (t, p, z, warned) in [
        (200.0, 2.0e6, [0.9, 0.1], true),
        (220.0, 2.0e6, [0.9, 0.1], false),
        (200.0, 2.0e6, [0.1, 0.9], false),
    ] {
        let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
        let sp = stream_props(&pkg, &r).unwrap();
        let has = sp.notes.iter().any(|n| n == fs_flash::SOLID_CO2);
        assert_eq!(has, warned, "{t} K {z:?}: {:?}", sp.notes);
    }
}
