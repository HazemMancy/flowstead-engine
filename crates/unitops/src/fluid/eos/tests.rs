use super::*;
use crate::balance::{self, Energy};
use crate::example;
use crate::registry;
use crate::spec::SpecSet;
use crate::stream::{FlowSpec, StreamState};
use crate::unit::{ObjectKind, Pass, UnitDef, UnitError, UnitHint, UnitInput};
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

/// A valve on the stream, and what the energy balance says of it.
fn valve_energy(
    f: &EosFluid,
    z: &[f64],
    feed: StateSpec,
    p: f64,
    flow: Option<f64>,
) -> (f64, Result<Energy, UnitError>) {
    let state = f.flash(feed, z, None).unwrap();
    let flow = flow.map(|n| FlowSpec::Molar(n).flow(state.molar_mass, f.basis()));
    let feed = StreamState::new(flow, state);
    let def = UnitDef {
        id: "v".into(),
        kind: ObjectKind::Valve,
        specs: SpecSet::new([("outletPressure".to_string(), p)].into()),
        refs: Default::default(),
        curve: None,
        pipe_sections: Vec::new(),
    };
    let inlets = [Some(&feed)];
    let mut i = UnitInput {
        fluid: f,
        inlets: &inlets,
        energy_in: &[],
        hint: &mut UnitHint::default(),
        p_atm: 101_325.0,
        pass: Pass::Final,
    };
    let o = registry::build(def).unwrap().solve(&mut i).unwrap();
    (o.outlets[0].as_ref().unwrap().t(), balance::energy(&i, &o))
}

/// Peng-Robinson's own jump, water's alpha switch at 0.85 Tc: where h(T) jumps upwards there no state has an enthalpy inside the jump, and
/// the flash returns the closer side (D71). It is told by the temperature of the outlet, with a flow and without.
#[test]
fn the_real_alpha_switch_is_no_fault() {
    let f = database(&["Water", "Methane"], WaterHandling::Rigorous);
    let z = [0.9, 0.1];
    let t = f.enthalpy_switches(&z)[0];
    assert!((t - 550.03).abs() < 0.01, "{t}");
    let h = |t: f64| h_of(&f.flash(StateSpec::Pt { p: 8e6, t }, &z, None).unwrap());
    let inside = 0.5 * (h(t - 1e-6) + h(t + 1e-6));
    // A feed of that enthalpy at a higher pressure, where it exists.
    let feed = StateSpec::Ph { p: 1.5e7, h: inside };
    for flow in [None, Some(3.0)] {
        let (out, e) = valve_energy(&f, &z, feed, 8e6, flow);
        let Ok(Energy::AtSwitch(r)) = e else {
            panic!("{out}: {e:?}")
        };
        assert!((out - t).abs() < 2e-6);
        assert!((r.value.abs() / flow.unwrap_or(1.0) - 874.0).abs() < 1.0, "{r:?}");
    }
    // Without water, or with another equation, there is no such temperature.
    assert!(f.enthalpy_switches(&[0.0, 1.0]).is_empty());
    assert!(example::fluid().enthalpy_switches(&[1.0, 0.0, 0.0, 0.0]).is_empty());
}

/// Two jumps that are not the switch, and that the flash takes for it: a fault of the flash (D192), which the balance finds. When task
/// M6-1D has mended the flash, both must close.
#[test]
fn a_jump_elsewhere_is_a_fault() {
    // The boiling point of two liquids: water and n-decane, 442.85 K and 11.5 bar to 6.9 bar.
    let f = database(&["Water", "N-decane"], WaterHandling::Rigorous);
    let feed = StateSpec::Pt { p: 1.15e6, t: 442.85 };
    for flow in [None, Some(2.5)] {
        let (t, e) = valve_energy(&f, &[0.5, 0.5], feed, 6.9e5, flow);
        assert!(
            matches!(e, Err(UnitError::Balance(_))) && (t - 432.8202).abs() < 1e-3,
            "{t} {e:?}"
        );
    }
    // Free water at 143 K, where the pure-water phase has no liquid root.
    let f = database(&["Methane", "Ethane", "Propane", "Water"], WaterHandling::FreeWater);
    let z = [0.8, 0.1, 0.07, 0.03];
    let feed = StateSpec::Ph { p: 1.8e6, h: -97_343.2 };
    let (t, e) = valve_energy(&f, &z, feed, 6e5, None);
    assert!(
        matches!(e, Err(UnitError::Balance(_))) && (t - 143.4569).abs() < 1e-3,
        "{t} {e:?}"
    );
}
