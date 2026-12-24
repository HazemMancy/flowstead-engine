#![allow(clippy::unwrap_used, reason = "test file")]
use super::*;
use crate::{TransportComponent, thermal_conductivity as by_name, viscosity};

const LIQUID: PhaseKind = PhaseKind::Liquid;
const VAPOUR: PhaseKind = PhaseKind::Vapour;

fn comps(names: &[&str]) -> Vec<TransportComponent> {
    let db = fs_components::Database::builtin();
    names
        .iter()
        .map(|n| TransportComponent::from_compound(db.find(n).unwrap()))
        .collect()
}

fn state<'a>(t: f64, p: f64, x: &'a [f64], c: &'a [TransportComponent], density: f64) -> PhaseState<'a> {
    let molar_mass = x.iter().zip(c).map(|(x, c)| x * c.molar_mass).sum();
    PhaseState {
        t,
        p,
        x,
        components: c,
        density,
        molar_mass,
    }
}

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a / b - 1.0).abs() < tol
}

/// The value follows from the weight and not from the name; the ends are the two methods, halfway is their geometric mean.
#[test]
fn the_name_of_the_phase_does_not_matter() {
    let c = comps(&["methane"]);
    let st = state(200.0, 7e6, &[1.0], &c, 200.0);
    let cfg = TransportConfig::default();
    let mu = |kind, w| viscosity_by_density(&cfg, kind, &st, w).unwrap().value;
    let k = |kind, w| thermal_conductivity_by_density(&cfg, kind, &st, w).unwrap().value;
    for w in [0.0, 0.3, 1.0] {
        assert!(near(mu(LIQUID, Some(w)), mu(VAPOUR, Some(w)), 1e-14));
        assert!(near(k(LIQUID, Some(w)), k(VAPOUR, Some(w)), 1e-14));
    }
    let (liquid, gas) = (
        viscosity(&cfg, LIQUID, &st).unwrap().value,
        viscosity(&cfg, VAPOUR, &st).unwrap().value,
    );
    assert!(near(mu(LIQUID, Some(1.0)), liquid, 1e-14) && near(mu(LIQUID, Some(0.0)), gas, 1e-14));
    assert!(near(mu(LIQUID, Some(0.5)), (liquid * gas).sqrt(), 1e-12));
    // No weight: by name, as before.
    assert!(near(mu(LIQUID, None), liquid, 1e-14) && near(mu(VAPOUR, None), gas, 1e-14));
}

/// A method chosen explicitly is not blended.
#[test]
fn an_explicit_method_goes_by_the_name() {
    let c = comps(&["propane"]);
    let st = state(360.0, 6e6, &[1.0], &c, 350.0);
    let cfg = TransportConfig {
        vapour_viscosity: VapourViscosity::LeeGonzalezEakin,
        liquid_thermal_conductivity: LiquidConductivity::PedersenCs,
        ..TransportConfig::default()
    };
    for kind in [LIQUID, VAPOUR] {
        assert_eq!(
            viscosity_by_density(&cfg, kind, &st, Some(0.5)),
            viscosity(&cfg, kind, &st)
        );
        assert_eq!(
            thermal_conductivity_by_density(&cfg, kind, &st, Some(0.5)),
            by_name(&cfg, kind, &st)
        );
    }
}

/// Rice-Teja hands over at 0.90 of its critical temperature and at its highest pressure without a step, for pure
/// components and mixtures; Pedersen as it is would be 17 % away for n-hexane.
#[test]
fn rice_teja_hands_over_without_a_step() {
    let cfg = TransportConfig::default();
    for (names, x) in [
        (vec!["n-hexane"], vec![1.0]),
        (vec!["ethane"], vec![1.0]),
        (vec!["ethane", "propane", "n-butane"], vec![0.4, 0.3, 0.3]),
        (vec!["methane", "n-decane"], vec![0.4, 0.6]),
    ] {
        let c = comps(&names);
        let k = |t, p| {
            thermal_conductivity_by_density(&cfg, LIQUID, &state(t, p, &x, &c, 500.0), Some(1.0))
                .unwrap()
                .value
        };
        let r = rice_teja::range(&state(300.0, 1e6, &x, &c, 500.0)).unwrap();
        for p in [1e7, 4e7] {
            let (a, b) = (k(r.t_max * (1.0 - 1e-7), p), k(r.t_max * (1.0 + 1e-7), p));
            assert!(near(a, b, 1e-5), "{names:?} {p}: {a} {b}");
        }
        let t = 0.8 * r.t_max;
        let (a, b) = (k(t, r.p_max * (1.0 - 1e-7)), k(t, r.p_max * (1.0 + 1e-7)));
        assert!(near(a, b, 1e-5), "{names:?} p_max: {a} {b}");
    }
}

/// Carbon dioxide with nitrogen and methane, which Rice-Teja refuses: a liquid has Pedersen's value and a note with the
/// reason. With any other component: a liquid is refused, with the component named, and a vapour has Chung's value.
#[test]
fn where_rice_teja_refuses_the_composition() {
    let cfg = TransportConfig::default();
    let c = comps(&["carbon dioxide", "methane"]);
    let st = state(270.0, 1e7, &[0.9, 0.1], &c, 950.0);
    assert!(by_name(&cfg, LIQUID, &st).is_err());
    let v = thermal_conductivity_by_density(&cfg, LIQUID, &st, Some(1.0)).unwrap();
    let pedersen = thermal_conductivity::pedersen_phase(&st, Root::Densest).unwrap();
    assert!(near(v.value, pedersen.value, 1e-14));
    // The note names the component that caused it.
    let named = |w: &String| w.contains("in place of Rice-Teja") && w.to_lowercase().contains("carbon dioxide");
    assert!(v.warnings.iter().any(named), "{v:?}");
    let gas = thermal_conductivity_by_density(&cfg, VAPOUR, &st, Some(1.0)).unwrap();
    assert!(near(gas.value, v.value, 1e-14) && !gas.warnings.iter().any(|w| w.contains("Rice-Teja")));

    let cut = TransportComponent {
        name: "cut".into(),
        cas: String::new(),
        family: fs_components::Family::Other,
        hypothetical: true,
        ..comps(&["n-decane"]).remove(0)
    };
    let hexane = comps(&["n-hexane"]).remove(0);
    let ethane = comps(&["ethane"]).remove(0);
    let co2 = comps(&["carbon dioxide"]).remove(0);
    let methanol = comps(&["methanol"]).remove(0);
    // Carbon dioxide is left out up to 20 mol % (D178).
    for (c, named, x) in [
        ([hexane.clone(), methanol], "methanol", 0.1),
        ([hexane.clone(), co2.clone()], "carbon dioxide", 0.21),
        ([ethane, co2], "carbon dioxide", 0.21),
        ([hexane, cut], "cut", 0.1),
    ] {
        let x = [1.0 - x, x];
        let st = state(300.0, 1e7, &x, &c, 660.0);
        for w in [0.0, 0.5, 1.0] {
            let e = thermal_conductivity_by_density(&cfg, LIQUID, &st, Some(w)).unwrap_err();
            assert!(e.text().to_lowercase().contains(named), "{named}: {}", e.text());
            assert_eq!(
                thermal_conductivity_by_density(&cfg, VAPOUR, &st, Some(w)),
                by_name(&cfg, VAPOUR, &st)
            );
        }
    }
}

/// Chung's viscosity refuses helium: a phase named vapour stays refused at every weight between the ends, one named
/// liquid has the liquid method.
#[test]
fn when_one_method_refuses_the_name_decides() {
    let cfg = TransportConfig::default();
    let c = comps(&["helium"]);
    let st = state(20.0, 1e7, &[1.0], &c, 130.0);
    assert!(viscosity(&cfg, VAPOUR, &st).is_err());
    assert!(viscosity_by_density(&cfg, VAPOUR, &st, Some(0.5)).is_err());
    assert_eq!(
        viscosity_by_density(&cfg, LIQUID, &st, Some(0.5)),
        viscosity(&cfg, LIQUID, &st)
    );
}

/// D169: a component listed with an amount of exactly zero changes nothing, not even one Rice-Teja refuses.
#[test]
fn a_component_at_zero_changes_nothing() {
    let cfg = TransportConfig::default();
    let one = comps(&["n-hexane", "propane"]);
    let two = comps(&["nitrogen", "n-hexane", "carbon dioxide", "propane", "methanol"]);
    for (t, p) in [(300.0, 2e7), (470.0, 2e7), (560.0, 6e6)] {
        let a = state(t, p, &[0.7, 0.3], &one, 500.0);
        let b = state(t, p, &[0.0, 0.7, 0.0, 0.3, 0.0], &two, 500.0);
        for kind in [LIQUID, VAPOUR] {
            for w in [0.0, 0.4, 1.0] {
                let k = |st| thermal_conductivity_by_density(&cfg, kind, st, Some(w)).unwrap();
                let mu = |st| viscosity_by_density(&cfg, kind, st, Some(w)).unwrap();
                assert_eq!(k(&a), k(&b));
                assert_eq!(mu(&a), mu(&b));
            }
        }
    }
}

/// The messages say which part of the blend they come from when the name of the phase does not suggest it.
#[test]
fn messages_name_the_part_of_the_blend() {
    let made = |text: &str| {
        let text = text.to_string();
        move || {
            Ok(Transported {
                value: 1.0,
                warnings: vec![text.clone()],
                info: vec![format!("{text} info")],
            })
        }
    };
    let run = |kind, w| blend(kind, w, made("oil"), made("chung")).unwrap();
    let v = run(VAPOUR, 0.5);
    assert_eq!(v.warnings, [format!("{LIQUID_PART}: oil"), "chung".to_string()]);
    assert_eq!(v.info, [format!("{LIQUID_PART}: oil info"), "chung info".to_string()]);
    assert_eq!(run(VAPOUR, 1.0).warnings, [format!("{LIQUID_PART}: oil")]);
    assert_eq!(
        run(LIQUID, 0.5).warnings,
        ["oil".to_string(), format!("{GAS_PART}: chung")]
    );
    assert_eq!(run(LIQUID, 1.0).warnings, ["oil"]);
    assert_eq!(run(VAPOUR, 0.0).warnings, ["chung"]);
}
