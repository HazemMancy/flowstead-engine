use super::*;
use crate::example;
use fs_components::{ComponentSet, Database};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, database_kij};

/// A fluid of database compounds with the engine's k_ij.
fn database(names: &[&str], water: WaterHandling) -> EosFluid {
    let mut set = ComponentSet::new_empty();
    for n in names {
        set.push_database(Database::builtin(), n).unwrap();
    }
    let constants = set
        .iter()
        .map(|c| CubicConstants {
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            water: c.family == fs_components::Family::Water,
        })
        .collect();
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, names.len());
    cfg.kij = database_kij(&set, Default::default()).unwrap().matrix;
    let transport_components = set
        .iter()
        .map(fs_transport::TransportComponent::from_compound)
        .collect();
    let pkg = CubicPackage::new(set, CubicEos::new(constants, cfg).unwrap(), Basis::default());
    EosFluid::new(EosParts {
        name: "PR".into(),
        names: names.iter().map(|n| (*n).to_string()).collect(),
        pkg,
        water,
        content_basis: fs_flash::ContentBasis::WetGas,
        transport: Default::default(),
        transport_components,
    })
}

const WET: [&str; 3] = ["Methane", "N-hexane", "Water"];

fn h_of(s: &FluidState) -> f64 {
    s.h.clone().unwrap()
}

/// Every phase alone and the liquids together: the parent's T, P and phase properties to the last bit, and the amounts add up.
#[test]
fn phase_as_state_is_the_parents_phase() {
    for water in [WaterHandling::Rigorous, WaterHandling::FreeWater] {
        let f = database(&WET, water);
        let s = f
            .flash(StateSpec::Pt { p: 2e6, t: 300.0 }, &[0.4, 0.3, 0.3], None)
            .unwrap();
        assert_eq!(s.phases.len(), 3, "{water:?}");
        let mut h = 0.0;
        for (k, ph) in s.phases.iter().enumerate() {
            let one = f.phase_as_state(&s, &[k]).unwrap();
            assert_eq!(one.phases[0].data, ph.data);
            assert_eq!(one.phases[0].x, ph.x);
            assert_eq!(one.phases[0].key, ph.key);
            assert_eq!(one.phases[0].fraction.to_bits(), 1.0_f64.to_bits());
            assert_eq!((one.t.to_bits(), one.p.to_bits()), (s.t.to_bits(), s.p.to_bits()));
            assert_eq!(h_of(&one).to_bits(), ph.data.h().to_bits());
            assert_eq!(one.free_water.is_some(), s.free_water == Some(k));
            h += ph.fraction * h_of(&one);
        }
        assert!((h / h_of(&s) - 1.0).abs() < 1e-14);
        let liquids: Vec<usize> = (0..3).filter(|&k| s.phases[k].key != PhaseKey::Vapour).collect();
        let both = f.phase_as_state(&s, &liquids).unwrap();
        let part: f64 = liquids.iter().map(|&k| s.phases[k].fraction).sum();
        for i in 0..3 {
            let whole = part * both.z[i] + (1.0 - part) * s.phase(PhaseKey::Vapour).unwrap().x[i];
            assert!((whole - s.z[i]).abs() < 1e-12, "{i}");
        }
        assert_eq!(both.phases.len(), 2);
        assert!(both.vapour_fraction == 0.0 && !both.vapour_fraction.is_sign_negative());
        assert!(f.phase_as_state(&s, &[0, 0]).is_err());
    }
}

/// The denser of two hydrocarbon liquids is `liquid2` beside the other, and `liquid1` as a stream of its own: it is the only liquid there.
#[test]
fn keys_are_those_of_the_new_stream() {
    let f = example::fluid();
    let row = |v: bool, x: &'static [f64], d: f64| (v, x, d);
    let z: &'static [f64] = &[1.0, 0.0, 0.0, 0.0];
    let rows = [row(true, z, 10.0), row(false, z, 500.0), row(false, z, 600.0)];
    let l = f.liquids(&rows, None);
    assert_eq!(keys(&rows, l), [PhaseKey::Vapour, PhaseKey::Liquid1, PhaseKey::Liquid2]);
    assert_eq!(l.aqueous, None);
    assert_eq!(keys(&rows[2..], f.liquids(&rows[2..], None)), [PhaseKey::Liquid1]);
}

/// A property asked for by a unit is the one in the stream's report, and a refusal has its reason.
#[test]
fn single_properties_are_those_of_the_report() {
    let f = database(&WET, WaterHandling::Rigorous);
    let s = f
        .flash(StateSpec::Pt { p: 2e6, t: 300.0 }, &[0.4, 0.3, 0.3], None)
        .unwrap();
    let all = f.transport(&s);
    for (k, t) in all.phases.iter().enumerate() {
        assert_eq!(f.viscosity(&s, k).value(), t.viscosity.as_ref().unwrap().value());
        assert_eq!(f.conductivity(&s, k).value(), t.conductivity.value());
        assert_eq!(f.surface_tension(&s, k).value(), t.surface_tension.value());
    }
    let v = s.phases.iter().position(|p| p.key == PhaseKey::Vapour).unwrap();
    assert!(f.surface_tension(&s, v).value().is_err());
    assert!(f.viscosity(&s, 9).value().is_err());
}

#[test]
fn the_other_methods_against_their_definitions() {
    let f = example::fluid();
    let z = [0.5, 0.5, 0.0, 0.0];
    let r = 8.314_462_618;
    let g = f.ideal_gas_gamma(400.0, &z).unwrap();
    assert!((g - 44.5 / (44.5 - r)).abs() < 1e-15);
    assert_eq!(f.critical_pressure(1), Some(4_872_200.0));
    assert_eq!(f.critical_pressure(4), None);
    assert_eq!(f.reference_enthalpy(&z), Ok(0.0));
    let p = f.bubble_pressure(250.0, &[0.0, 0.0, 1.0, 0.0]).unwrap();
    let s = f
        .flash(StateSpec::TVf { t: 250.0, vf: 0.0 }, &[0.0, 0.0, 1.0, 0.0], None)
        .unwrap();
    assert_eq!(p.to_bits(), s.p.to_bits());
    // On the formation basis the reference is the heat of formation.
    let m = database(&["Methane"], WaterHandling::Rigorous);
    let h = m.reference_enthalpy(&[1.0]).unwrap();
    assert!((h + 74_900.0).abs() < 500.0, "{h}");
    let sulfolane = database(&["Sulfolane"], WaterHandling::Rigorous);
    assert!(sulfolane.reference_enthalpy(&[1.0]).is_err() && sulfolane.ideal_gas_gamma(400.0, &[1.0]).is_err());
}

/// A warm start finds the same state, though not the same bits.
#[test]
fn a_hint_changes_no_state() {
    let f = database(&WET, WaterHandling::Rigorous);
    let z = [0.4, 0.3, 0.3];
    let s = f.flash(StateSpec::Pt { p: 2e6, t: 300.0 }, &z, None).unwrap();
    let hint = Hint {
        t: Some(310.0),
        k: None,
    };
    let spec = StateSpec::Ph { p: 1e6, h: h_of(&s) };
    let (a, b) = (
        f.flash(spec, &z, None).unwrap(),
        f.flash(spec, &z, Some(&hint)).unwrap(),
    );
    assert!((a.t - b.t).abs() < 1e-6 && (a.vapour_fraction - b.vapour_fraction).abs() < 1e-8);
}
