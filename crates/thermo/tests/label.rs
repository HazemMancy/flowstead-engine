//! Task M2-5: vapour or liquid label (THERMO-DESIGN 4.5) and where a property is reported (4.1, `Prop`); D50.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::excessive_precision,
    reason = "test file; constants as the docs print them"
)]

use fs_components::{ComponentSet, Database};
use fs_numerics::consts::R;
use fs_thermo::ideal::Basis;
use fs_thermo::{
    CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, LabelConvention, LabelRule, PhaseLabel, Prop,
    ReasonCode, RootChoice, overall,
};

fn eos(family: EosFamily, c: &[(f64, f64, f64)]) -> CubicEos {
    let consts = c
        .iter()
        .map(|&(tc, pc, omega)| CubicConstants {
            tc,
            pc,
            omega,
            water: false,
        })
        .collect();
    CubicEos::new(consts, EosConfig::new(family, c.len())).unwrap()
}

fn label(e: &CubicEos, t: f64, p: f64, x: &[f64], root: RootChoice) -> (PhaseLabel, LabelRule, f64) {
    let s = e.solve(t, p, x, root).unwrap();
    e.phase_label(t, p, x, &s).unwrap()
}

const METHANE: (f64, f64, f64) = (190.564, 4_599_200.0, 0.01142);
const ETHANE: (f64, f64, f64) = (305.322, 4_872_200.0, 0.0995);
const PROPANE: (f64, f64, f64) = (369.89, 4_251_200.0, 0.1521);
const CO2: (f64, f64, f64) = (304.1282, 7_377_300.0, 0.22394);
const NITROGEN: (f64, f64, f64) = (126.192, 3_395_800.0, 0.0372);

/// The states of V008 to V015 (one root each) and V021 (three roots), PR; Pi recorded 2026-11-14 (D50).
#[test]
fn labels_of_the_validation_states() {
    let pr = EosFamily::PengRobinson;
    type Case = (&'static str, (f64, f64, f64), f64, f64, PhaseLabel, f64);
    let cases: &[Case] = &[
        (
            "V008 methane 300 K 5 MPa",
            METHANE,
            300.0,
            5e6,
            PhaseLabel::Vapour,
            0.7279,
        ),
        (
            "V010 methane 200 K 5 MPa",
            METHANE,
            200.0,
            5e6,
            PhaseLabel::Vapour,
            -0.9467,
        ),
        (
            "V011 methane 250 K 10 MPa",
            METHANE,
            250.0,
            10e6,
            PhaseLabel::Vapour,
            0.7173,
        ),
        (
            "V012 ethane 300 K 3 MPa",
            ETHANE,
            300.0,
            3e6,
            PhaseLabel::Vapour,
            -0.0872,
        ),
        (
            "V013 propane 350 K 1 MPa",
            PROPANE,
            350.0,
            1e6,
            PhaseLabel::Vapour,
            0.6562,
        ),
        ("V014 CO2 320 K 10 MPa", CO2, 320.0, 10e6, PhaseLabel::Liquid, 1.3544),
        (
            "V015 nitrogen 150 K 5 MPa",
            NITROGEN,
            150.0,
            5e6,
            PhaseLabel::Vapour,
            0.1926,
        ),
    ];
    for &(name, c, t, p, want, pi_want) in cases {
        let e = eos(pr, &[c]);
        let (l, rule, pi) = label(&e, t, p, &[1.0], RootChoice::MinGibbs);
        println!("{name}: {l:?} {rule:?} Pi {pi:.4}");
        assert_eq!(l, want, "{name}");
        assert_eq!(rule, LabelRule::PhaseIdentification, "{name}");
        // Pi as recorded with the case files' constants (D50); these constants differ in the last digits.
        assert!((pi - pi_want).abs() < 0.01 * pi_want.abs().max(1.0), "{name}: Pi {pi}");
        assert!(
            (pi - 1.0).abs() > 0.2,
            "{name}: Pi {pi} too close to 1 for a label test"
        );
    }
    // V021: propane at its PR saturation pressure, three roots: rule 1.
    let e = eos(pr, &[PROPANE]);
    let p_sat = 997_429.80;
    let (l, rule, pi) = label(&e, 300.0, p_sat, &[1.0], RootChoice::Liquid);
    assert_eq!((l, rule), (PhaseLabel::Liquid, LabelRule::Roots));
    assert!(pi > 5.0, "{pi}");
    let (l, rule, pi) = label(&e, 300.0, p_sat, &[1.0], RootChoice::Vapour);
    assert_eq!((l, rule), (PhaseLabel::Vapour, LabelRule::Roots));
    assert!(pi < 0.5, "{pi}");
    // MinGibbs at exactly P_sat picks one of the two; the label follows the root returned.
    let s = e.solve(300.0, p_sat, &[1.0], RootChoice::MinGibbs).unwrap();
    let (l, _, _) = e.phase_label(300.0, p_sat, &[1.0], &s).unwrap();
    assert_eq!(l == PhaseLabel::Vapour, s.z > 0.5);
}

/// Pi of [VO11] Eq. 17 against central differences of the EOS pressure: the Appendix A derivatives are right.
#[test]
fn phase_identification_against_finite_differences() {
    for family in [EosFamily::PengRobinson, EosFamily::Srk] {
        for &(c, t, p) in &[(PROPANE, 300.0, 997_429.80), (CO2, 320.0, 10e6), (METHANE, 300.0, 5e6)] {
            let e = eos(family, &[c]);
            let s = e.solve(t, p, &[1.0], RootChoice::Liquid).unwrap();
            let pres = |t: f64, v: f64| e.pressure(t, v, &[1.0]).unwrap().p;
            let (v, hv, ht) = (s.v, 1e-4 * (s.v - s.mixture.b), 1e-3 * t);
            let dp_dv = (pres(t, v + hv) - pres(t, v - hv)) / (2.0 * hv);
            let d2p_dv2 = (pres(t, v + hv) - 2.0 * pres(t, v) + pres(t, v - hv)) / (hv * hv);
            let dp_dt = (pres(t + ht, v) - pres(t - ht, v)) / (2.0 * ht);
            let d2p_dvdt = (pres(t + ht, v + hv) - pres(t + ht, v - hv) - pres(t - ht, v + hv) + pres(t - ht, v - hv))
                / (4.0 * ht * hv);
            let fd = v * (d2p_dvdt / dp_dt - d2p_dv2 / dp_dv);
            let pi = e.phase_identification(t, &s);
            assert!((pi / fd - 1.0).abs() < 1e-5, "{family:?} {t} {p}: {pi} vs {fd}");
        }
    }
}

/// [VO11] Sec. 4: a hot gas can have Pi > 1 (nitrogen 700 K, 14.5 MPa: Pi 1.031 with PR; 1000 K, 3 MPa: 1.0065).
/// Pi <= 1 lower on the isobar makes it a gas. A compressed liquid (propane 300 K, 10 MPa) stays liquid.
#[test]
fn high_temperature_gas_is_vapour() {
    let e = eos(EosFamily::PengRobinson, &[NITROGEN]);
    for (t, p) in [(700.0, 14.5e6), (1000.0, 3e6)] {
        let (l, rule, pi) = label(&e, t, p, &[1.0], RootChoice::MinGibbs);
        assert!(pi > 1.0, "{t} {p}: Pi {pi}");
        assert_eq!(
            (l, rule),
            (PhaseLabel::Vapour, LabelRule::PhaseIdentificationHighTemperature)
        );
    }
    let e = eos(EosFamily::PengRobinson, &[PROPANE]);
    let (l, rule, pi) = label(&e, 300.0, 10e6, &[1.0], RootChoice::MinGibbs);
    assert!(pi > 1.0);
    assert_eq!((l, rule), (PhaseLabel::Liquid, LabelRule::PhaseIdentification));
}

/// A mixture: a lean gas is vapour, a heavy liquid is liquid.
#[test]
fn mixture_labels() {
    let e = eos(
        EosFamily::PengRobinson,
        &[METHANE, PROPANE, (540.13, 2_736_000.0, 0.349)],
    );
    let (l, _, _) = label(&e, 300.0, 5e6, &[0.9, 0.08, 0.02], RootChoice::MinGibbs);
    assert_eq!(l, PhaseLabel::Vapour);
    let (l, _, _) = label(&e, 300.0, 5e6, &[0.1, 0.2, 0.7], RootChoice::MinGibbs);
    assert_eq!(l, PhaseLabel::Liquid);
}

fn package(names: &[&str]) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

/// THERMO-DESIGN 4.1 for one phase: Z for a vapour only; speed of sound and Joule-Thomson for both. 4.5: the
/// supercritical note for a pure component above Tc and Pc. Rule 3: a flash label is kept.
#[test]
fn where_properties_are_reported() {
    let pkg = package(&["Propane"]);
    let liq = pkg.phase_props(300.0, 2e6, &[1.0], RootChoice::MinGibbs).unwrap();
    assert_eq!(liq.label, PhaseLabel::Liquid);
    assert_eq!(
        liq.z,
        Prop::NotApplicable {
            code: ReasonCode::ZVapourOnly
        }
    );
    assert!(liq.speed_of_sound.value().is_some_and(|w| w > 0.0));
    assert!(liq.joule_thomson.value().is_some());
    let vap = pkg.phase_props(350.0, 1e6, &[1.0], RootChoice::MinGibbs).unwrap();
    assert_eq!(vap.label, PhaseLabel::Vapour);
    assert!(vap.z.value().is_some_and(|z| z > 0.8 && z < 1.0));
    // COSTALD applies to the liquid label only: the vapour keeps the EOS volume.
    assert!((vap.molar_volume / (vap.z.value().unwrap() * R * 350.0 / 1e6) - 1.0).abs() < 1e-12);
    // Above Tc and Pc: the note.
    let sc = pkg.phase_props(400.0, 6e6, &[1.0], RootChoice::MinGibbs).unwrap();
    assert!(sc.notes.iter().any(|n| n.contains("supercritical")));
    assert!(!vap.notes.iter().any(|n| n.contains("supercritical")));
    // Rule 3.
    let forced = pkg
        .phase_props_as(350.0, 1e6, &[1.0], RootChoice::MinGibbs, PhaseLabel::Liquid)
        .unwrap();
    assert_eq!(
        (forced.label, forced.label_rule),
        (PhaseLabel::Liquid, LabelRule::Flash)
    );
    assert!(forced.z.value().is_none());
}

/// THERMO-DESIGN 4.1 and 4.2 for a stream: single-phase properties are not applicable with two phases; the
/// overall Cp is the mole-weighted one under its own name; a single phase passes its values through.
#[test]
fn overall_properties_of_two_phases() {
    let pkg = package(&["Propane"]);
    let p_sat = 997_429.80;
    let l = pkg.phase_props(300.0, p_sat, &[1.0], RootChoice::Liquid).unwrap();
    let v = pkg.phase_props(300.0, p_sat, &[1.0], RootChoice::Vapour).unwrap();
    let o = overall(&[(0.25, &l), (0.75, &v)]).unwrap();
    assert_eq!(o.n_phases, 2);
    for prop in [&o.z, &o.speed_of_sound, &o.joule_thomson] {
        assert_eq!(
            *prop,
            Prop::NotApplicable {
                code: ReasonCode::SinglePhaseProperty
            }
        );
    }
    assert!((o.cp_mole_weighted - (0.25 * l.cp + 0.75 * v.cp)).abs() < 1e-12 * o.cp_mole_weighted);
    let rho = (0.25 * l.molar_mass + 0.75 * v.molar_mass) / (0.25 * l.molar_volume + 0.75 * v.molar_volume);
    assert!((o.density / rho - 1.0).abs() < 1e-14);
    let one = overall(&[(1.0, &v), (0.0, &l)]).unwrap();
    assert_eq!((one.n_phases, one.z.clone()), (1, v.z.clone()));
    assert!(overall(&[(0.5, &v), (0.4, &l)]).is_err());
}

/// D58: the HYSYS-style option, for parity only. V014 (dense CO2) is liquid-like by the default rule and vapour
/// by the HYSYS-style one (Z 0.39); a compressed liquid and a gas get the same label under both; several roots
/// are decided by rule 1 whatever the option.
#[test]
fn hysys_style_label_option() {
    let pr = EosFamily::PengRobinson;
    let co2 = eos(pr, &[CO2]);
    let s = co2.solve(320.0, 10e6, &[1.0], RootChoice::MinGibbs).unwrap();
    let (l, rule, _) = co2
        .phase_label_with(320.0, 10e6, &[1.0], &s, LabelConvention::PhaseIdentification)
        .unwrap();
    assert_eq!((l, rule), (PhaseLabel::Liquid, LabelRule::PhaseIdentification));
    let (l, rule, _) = co2
        .phase_label_with(320.0, 10e6, &[1.0], &s, LabelConvention::HysysStyle)
        .unwrap();
    assert_eq!((l, rule), (PhaseLabel::Vapour, LabelRule::HysysStyle));
    assert!(s.z > 0.3);
    // Compressed liquid propane, 250 K, 5 MPa (one root) and methane gas, 300 K, 5 MPa.
    let c3 = eos(pr, &[PROPANE]);
    let s = c3.solve(250.0, 5e6, &[1.0], RootChoice::MinGibbs).unwrap();
    assert_eq!(s.n_roots, 1);
    for conv in [LabelConvention::PhaseIdentification, LabelConvention::HysysStyle] {
        assert_eq!(
            c3.phase_label_with(250.0, 5e6, &[1.0], &s, conv).unwrap().0,
            PhaseLabel::Liquid
        );
    }
    let c1 = eos(pr, &[(190.564, 4_599_200.0, 0.011_42)]);
    let s = c1.solve(300.0, 5e6, &[1.0], RootChoice::MinGibbs).unwrap();
    for conv in [LabelConvention::PhaseIdentification, LabelConvention::HysysStyle] {
        assert_eq!(
            c1.phase_label_with(300.0, 5e6, &[1.0], &s, conv).unwrap().0,
            PhaseLabel::Vapour
        );
    }
    let p_sat = 997_429.80;
    let s = c3.solve(300.0, p_sat, &[1.0], RootChoice::Liquid).unwrap();
    let (l, rule, _) = c3
        .phase_label_with(300.0, p_sat, &[1.0], &s, LabelConvention::HysysStyle)
        .unwrap();
    assert_eq!((l, rule), (PhaseLabel::Liquid, LabelRule::Roots));
    // The package option reaches phase_props; the default is the physical rule.
    let mut pkg = package(&["Carbon dioxide"]);
    assert_eq!(pkg.label_convention, LabelConvention::PhaseIdentification);
    assert_eq!(
        pkg.phase_props(320.0, 10e6, &[1.0], RootChoice::MinGibbs)
            .unwrap()
            .label,
        PhaseLabel::Liquid
    );
    pkg.label_convention = LabelConvention::HysysStyle;
    let pp = pkg.phase_props(320.0, 10e6, &[1.0], RootChoice::MinGibbs).unwrap();
    assert_eq!((pp.label, pp.label_rule), (PhaseLabel::Vapour, LabelRule::HysysStyle));
}
