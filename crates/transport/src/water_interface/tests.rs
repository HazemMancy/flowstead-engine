#![allow(clippy::unwrap_used, reason = "test file")]
use super::*;
use crate::TransportComponent;

fn components(names: &[&str]) -> Vec<TransportComponent> {
    let set = fs_components::ComponentSet::from_names(fs_components::Database::builtin(), names).unwrap();
    set.iter().map(TransportComponent::from_compound).collect()
}

fn against(
    names: &[&str],
    x: &[f64],
    t: f64,
    p: f64,
    density: f64,
    weight: f64,
) -> Result<Transported, TransportError> {
    let c = components(names);
    let molar_mass = x.iter().zip(&c).map(|(x, c)| x * c.molar_mass).sum();
    let st = PhaseState {
        t,
        p,
        x,
        components: &c,
        density,
        molar_mass,
    };
    tension(&st, "the vapour", Some(weight))
}

/// The three rules by hand (Python): Pedersen's second segment at 0.3 g/cm3 and Tr 0.6; its first at 0.15; Hebach at a gas density of 0.
#[test]
fn rules_by_hand() {
    let near = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-9, "{a} {b}");
    near(oil_rule(0.3, 0.6), 44.845_749_382_619);
    near(oil_rule(0.15, 0.4), 49.872_734_421_717);
    near(gas_rule(72.0, 0.5), 43.5);
    near(petroleum_rule(0.15), 25.4);
    // Pure water's 72 mN/m at 298 K, within 2 %.
    assert!((carbon_dioxide_rule(0.9952) / 72.0 - 1.0).abs() < 0.02);
}

/// The printed table steps by 3.5 % at 0.2 g/cm3 and 23 % at 0.5; the rule nowhere.
#[test]
fn the_oil_rule_has_no_step() {
    let mut last = oil_rule(0.0, 0.7);
    for i in 1..=10_000 {
        let now = oil_rule(f64::from(i) * 1e-4, 0.7);
        assert!(now >= last && now / last - 1.0 < 1.5e-3, "{i}: {last} {now}");
        last = now;
    }
}

/// A trace of gas in steam, and an oil as heavy as water or heavier.
#[test]
fn limits() {
    let sw = water_iapws::surface_tension(400.0).unwrap();
    let steam = against(&["Water", "Nitrogen"], &[1.0 - 1e-9, 1e-9], 400.0, 2.4e5, 1.3, 0.0).unwrap();
    assert!((steam.value / sw - 1.0).abs() < 1e-9 && steam.warnings.is_empty());
    let dense = |d: f64| against(&["Toluene"], &[1.0], 300.0, 1e6, d, 1.0).unwrap();
    assert!((dense(996.0).value / dense(1050.0).value - 1.0).abs() < 1e-12);
    assert!(dense(996.0).value > 0.02 && dense(996.0).warnings[0].contains("held at 0.12"));
}

/// Outside 278 to 400 K and 200 bar a phase of carbon dioxide is refused, a tenth of it is not.
#[test]
fn carbon_dioxide_has_a_range() {
    let at = |x: f64, p: f64| against(&["Carbon dioxide", "Methane"], &[x, 1.0 - x], 320.0, p, 300.0, 0.3);
    assert!(at(1.0, 199e5).is_ok() && at(1.0, 201e5).is_err() && at(0.1, 300e5).is_ok());
}

/// What has no rule is said, and changes nothing.
#[test]
fn untested_gases_are_named() {
    let r = against(&["Hydrogen sulfide"], &[1.0], 320.0, 2e6, 28.0, 0.0).unwrap();
    let sw = water_iapws::surface_tension(320.0).unwrap();
    assert!((r.value / sw - 1.0).abs() < 1e-12 && r.warnings[0].contains("untested: Hydrogen sulfide"));
}
