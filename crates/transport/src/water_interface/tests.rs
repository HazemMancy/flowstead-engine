#![allow(clippy::unwrap_used, reason = "test file")]
use super::*;
use crate::TransportComponent;

fn components(names: &[&str]) -> Vec<TransportComponent> {
    let set = fs_components::ComponentSet::from_names(fs_components::Database::builtin(), names).unwrap();
    set.iter().map(TransportComponent::from_compound).collect()
}

fn against(names: &[&str], x: &[f64], t: f64, p: f64, density: f64) -> Result<Transported, TransportError> {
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
    tension(&st, "the vapour")
}

/// The rules by hand (Python): the oil curve at two of its points, 0.30 g/cm3 at Tr 0.6 and 0.15 at 0.4; Hebach at a gas density of 0.
#[test]
fn rules_by_hand() {
    let near = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-9, "{a} {b}");
    near(oil_rule(0.30, 0.6), 44.449_822_616_906);
    near(oil_rule(0.15, 0.4), 48.256_883_883_281);
    near(gas_rule(72.0, 0.5), 43.5);
    near(petroleum_rule(0.15), 25.4);
    // Pure water's 72 mN/m at 298 K, within 2 %.
    assert!((carbon_dioxide_rule(0.9952) / 72.0 - 1.0).abs() < 0.02);
}

/// The power laws printed for the curve step by 3.5 % at 0.2 g/cm3 and 23 % at 0.5; the curve does not, and rises throughout.
#[test]
fn the_oil_rule_has_no_step() {
    let mut last = oil_rule(0.0, 0.7);
    for i in 1..=10_000 {
        let now = oil_rule(f64::from(i) * 1e-4, 0.7);
        assert!(now >= last && now / last - 1.0 < 4e-3, "{i}: {last} {now}");
        last = now;
    }
}

/// The paper's own reading of its figure, 6.95 at 0.3174 g/cm3 (p. 45), within the error of reading; and its n-heptane, 50.41 mN/m measured.
#[test]
fn the_curve_against_the_paper() {
    let tr = 298.15 / 540.2;
    let y = fs_numerics::math::pow(oil_rule(0.3174, tr), 0.25) * fs_numerics::math::pow(tr, 0.3125) / 0.3174;
    assert!((y / 6.95 - 1.0).abs() < 0.01, "{y}");
    assert!((oil_rule(0.3174, tr) / 50.41 - 1.0).abs() < 0.02);
}

/// Hot liquid propane would have more than pure water's tension by the curve.
#[test]
fn never_above_pure_water() {
    let r = against(&["Propane"], &[1.0], 329.0, 3e6, 437.0).unwrap();
    assert!(r.value <= water_iapws::surface_tension(329.0).unwrap() * (1.0 + 1e-12));
    // Nothing is measured there, so it is a warning although the change is small; a thin vapour is no more than a note.
    assert!(r.warnings[0].contains("probably too high"), "{r:?}");
    let thin = against(&["Propane"], &[1.0], 329.0, 5e5, 9.0).unwrap();
    assert!(thin.warnings.is_empty() && thin.info.len() == 1);
}

/// A trace of gas in steam, and an oil as heavy as water or heavier.
#[test]
fn limits() {
    let sw = water_iapws::surface_tension(400.0).unwrap();
    let steam = against(&["Water", "Nitrogen"], &[1.0 - 1e-9, 1e-9], 400.0, 2.4e5, 1.3).unwrap();
    assert!((steam.value / sw - 1.0).abs() < 1e-9 && steam.warnings.is_empty());
    let dense = |d: f64| against(&["Toluene"], &[1.0], 300.0, 1e6, d).unwrap();
    assert!((dense(996.0).value / dense(1050.0).value - 1.0).abs() < 1e-12);
    assert!(dense(996.0).value > 0.02 && dense(996.0).warnings[0].contains("held at 0.12"));
}

/// Outside 278 to 400 K and 200 bar a phase of carbon dioxide is refused, a tenth of it is not.
#[test]
fn carbon_dioxide_has_a_range() {
    let at = |x: f64, p: f64| against(&["Carbon dioxide", "Methane"], &[x, 1.0 - x], 320.0, p, 300.0);
    assert!(at(1.0, 199e5).is_ok() && at(1.0, 201e5).is_err() && at(0.1, 300e5).is_ok());
}

/// What has no rule is said, and changes nothing.
#[test]
fn untested_gases_are_named() {
    let r = against(&["Hydrogen sulfide"], &[1.0], 320.0, 2e6, 28.0).unwrap();
    let sw = water_iapws::surface_tension(320.0).unwrap();
    assert!((r.value / sw - 1.0).abs() < 1e-12 && r.warnings[0].contains("untested: Hydrogen sulfide"));
}

/// At a fixed temperature the tension only falls as the other phase gets denser, whatever the weight of the two rules: no hump between gas and oil.
#[test]
fn falls_with_the_density_of_the_other_phase() {
    for t in [300.0, 372.0, 430.0, 500.0] {
        let mut last = f64::INFINITY;
        for i in 1..120 {
            let v = against(&["Propane"], &[1.0], t, 5e6, 5.0 * f64::from(i)).unwrap().value;
            assert!(v <= last * (1.0 + 1e-12), "{t} K, {i}: {last} {v}");
            last = v;
        }
    }
}
