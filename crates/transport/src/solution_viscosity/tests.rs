//! Blocking tests of D179. They run on x86_64 and on wasm32.

#![allow(clippy::panic, clippy::expect_used, reason = "test file")]

use super::*;
use fs_components::Database;

const WATER: &str = "Water";
const SOLVENTS: [&str; 7] = [
    "Methanol",
    "Ethanol",
    "Propylene glycol",
    "Ethylene glycol",
    "Diethylene glycol",
    "Monoethanolamine",
    "Methyl diethanolamine",
];

fn component(name: &str) -> TransportComponent {
    TransportComponent::from_compound(
        Database::builtin()
            .find(name)
            .unwrap_or_else(|| panic!("no compound {name}")),
    )
}

/// A phase by mass fractions of its solvents and water, and moles of others per mole of these.
fn state<R>(mass: &[(&str, f64)], other: &[(&str, f64)], t: f64, p: f64, f: impl Fn(&PhaseState) -> R) -> R {
    let mut c: Vec<TransportComponent> = mass.iter().map(|m| component(m.0)).collect();
    let mut n: Vec<f64> = mass.iter().zip(&c).map(|(m, c)| m.1 / c.molar_mass).collect();
    let sum: f64 = n.iter().sum();
    n.iter_mut().for_each(|n| *n /= sum);
    c.extend(other.iter().map(|o| component(o.0)));
    n.extend(other.iter().map(|o| o.1));
    let all: f64 = n.iter().sum();
    let x: Vec<f64> = n.iter().map(|n| n / all).collect();
    f(&PhaseState {
        t,
        p,
        x: &x,
        components: &c,
        density: 1000.0,
        molar_mass: 0.03,
    })
}

fn result(mass: &[(&str, f64)], other: &[(&str, f64)], t: f64, p: f64) -> Result<Transported, TransportError> {
    state(mass, other, t, p, |s| viscosity(s, true).expect("a solution"))
}

fn mu(mass: &[(&str, f64)], other: &[(&str, f64)], t: f64, p: f64) -> f64 {
    result(mass, other, t, p)
        .unwrap_or_else(|e| panic!("{mass:?} {other:?} {t} K: {}", e.text()))
        .value
}

fn refused(mass: &[(&str, f64)], other: &[(&str, f64)], t: f64, says: &str) {
    match result(mass, other, t, 1e6) {
        Ok(v) => panic!("{mass:?} {other:?} {t} K gave {}", v.value),
        Err(e) => assert!(e.text().contains(says), "{}", e.text()),
    }
}

fn near(a: f64, b: f64, rel: f64, what: &str) {
    assert!((a / b - 1.0).abs() <= rel, "{what}: {a:e} {b:e}, {:e}", a / b - 1.0);
}

fn with_water(s: &str, w: f64) -> [(&str, f64); 2] {
    [(s, w), (WATER, 1.0 - w)]
}

/// The committed file is read whole: a row or a number lost would be a silent change.
#[test]
fn the_data_file_is_read_whole() {
    let terms: Vec<usize> = table().iter().map(|s| s.water.as_ref().map_or(0, Vec::len)).collect();
    assert_eq!(terms, [2, 4, 2, 2, 3, 3, 3, 0]);
    for s in table() {
        assert!(
            s.range.is_sorted() && s.pure[2] < s.range[0] && s.error[0] < s.error[1],
            "{}",
            s.cas
        );
        assert!(
            Database::builtin().compounds().iter().any(|c| c.cas == s.cas),
            "{}",
            s.cas
        );
    }
}

type Case = (Vec<(&'static str, f64)>, Vec<(&'static str, f64)>, f64, f64, f64);

/// Mass fractions, moles of others per mole of these, K, Pa, Pa s.
fn reference() -> Vec<Case> {
    let two = |s: &'static str, w: f64| vec![(s, w), (WATER, 1.0 - w)];
    let mea = "Monoethanolamine";
    vec![
        (two(mea, 0.3), vec![], 313.15, 1e6, 1.6218418e-3),
        (two(mea, 0.3), vec![("Carbon dioxide", 0.05)], 313.15, 1e6, 2.3898544e-3),
        // Water held at 999.843 kg/m3; the regression, at 999.8, gives 6.858475e-3.
        (two("Methanol", 0.4), vec![], 258.15, 1e5, 6.8576712e-3),
        (vec![("Ethanol", 1.0)], vec![], 298.15, 1e5, 1.0848692e-3),
        (two("Ethanol", 0.45), vec![], 283.15, 1e6, 4.1187737e-3),
        (two("Propylene glycol", 0.5), vec![], 298.15, 1e6, 5.2823161e-3),
        (
            vec![("Methyl diethanolamine", 0.4), (mea, 0.1), (WATER, 0.5)],
            vec![],
            333.15,
            1e7,
            2.6306584e-3,
        ),
        (two(mea, 0.3), vec![], 388.15, 1e5, 4.6943823e-4),
        (
            vec![("Methanol", 1.0)],
            vec![("N-hexane", 0.05)],
            298.15,
            1e6,
            5.3631039e-4,
        ),
    ]
}

/// Bits of the engine's own values of [`reference`].
const BITS: [u64; 9] = [
    4565122263906457186,
    4567657063122280170,
    4574556351750382648,
    4562645900574252816,
    4571398649214943154,
    4572740117101399356,
    4568212317779093290,
    4557295233675902007,
    4558085812386201000,
];

/// Against the regression's own code (Python, water by CoolProp 8.0.0).
#[test]
fn independent_values() {
    for (mass, other, t, p, expected) in reference() {
        near(mu(&mass, &other, t, p), expected, 5e-5, &format!("{mass:?} {t}"));
    }
}

#[test]
fn both_ends_are_exact() {
    for s in SOLVENTS {
        for (t, p) in [(300.0, 1e5), (340.0, 2e7)] {
            let water = water_iapws::aqueous_liquid_viscosity(t, p).expect("water");
            near(mu(&with_water(s, 1e-13), &[], t, p), water, 1e-11, s);
            let d = table().iter().find(|d| d.cas == component(s).cas).expect("data");
            near(
                mu(&[(s, 1.0)], &[], t, p),
                math::exp(d.ln_pure(t) + PRESSURE * p),
                1e-13,
                s,
            );
            near(
                mu(&with_water(s, 1.0 - 1e-12), &[], t, p),
                mu(&[(s, 1.0)], &[], t, p),
                1e-10,
                s,
            );
        }
    }
}

#[test]
fn order_and_zero_amounts() {
    let a = [("Monoethanolamine", 0.2), ("Methyl diethanolamine", 0.3), (WATER, 0.5)];
    let b = [(WATER, 0.5), ("Methyl diethanolamine", 0.3), ("Monoethanolamine", 0.2)];
    let gas = [("Carbon dioxide", 0.005), ("Methane", 0.002)];
    let v = mu(&a, &gas, 320.0, 1e6);
    near(v, mu(&b, &[gas[1], gas[0]], 320.0, 1e6), 1e-14, "order");
    let zero = [a[0], ("Ethanol", 0.0), a[1], ("Sulfolane", 0.0), a[2]];
    let v0 = mu(&zero, &[gas[0], ("Hydrogen sulfide", 0.0), gas[1]], 320.0, 1e6);
    assert_eq!(v.to_bits(), v0.to_bits());
}

/// A solvent named twice is one solvent, and two that are alike but for the name change nothing (the coordinator's test: with the solvent's own share in the
/// terms this was up to 24 % off).
#[test]
fn a_solvent_split_in_two_changes_nothing() {
    for s in SOLVENTS {
        for w in [0.05, 0.3, 0.5, 0.7, 0.89] {
            let one = mu(&with_water(s, w), &[], 320.0, 1e6);
            let two = [(s, 0.3 * w), (WATER, 1.0 - w), (s, 0.7 * w)];
            near(mu(&two, &[], 320.0, 1e6), one, 1e-13, s);
            // Through the sum itself, as two different solvents with the same constants.
            let d = table().iter().find(|d| d.cas == component(s).cas).expect("data");
            let lw = ln_water(320.0, 1e6).expect("water");
            let sum = 0.3 * w * d.part(320.0, lw, w) + 0.7 * w * d.part(320.0, lw, w);
            near(math::exp(lw + sum + PRESSURE * w * w * 1e6), one, 1e-13, s);
        }
    }
}

/// No step where the water below the solution changes its form, where the phase changes its name, or at a trace limit.
#[test]
fn no_step_at_the_joints() {
    let h = 1e-7;
    for s in ["Methanol", "Propylene glycol"] {
        for w in [0.02, 0.3, 0.8] {
            for t in [273.15, 273.16] {
                let m = with_water(s, w);
                near(mu(&m, &[], t - h, 1e5), mu(&m, &[], t + h, 1e5), 2e-8, "273 K");
            }
        }
    }
    for s in ["Propylene glycol", "Monoethanolamine"] {
        for p in [1e5, 1.5e5] {
            let boil = fs_thermo::if97::tsat(p);
            for w in [0.005, 0.3, 0.8] {
                let m = with_water(s, w);
                near(mu(&m, &[], boil - h, p), mu(&m, &[], boil + h, p), 2e-8, "boiling");
            }
        }
    }
    for s in SOLVENTS {
        let named = |aqueous| {
            state(&with_water(s, 0.8), &[("Methane", 0.01)], 310.0, 1e6, |st| {
                viscosity(st, aqueous)
                    .expect("a solution")
                    .expect("a value")
                    .value
                    .to_bits()
            })
        };
        assert_eq!(named(true), named(false), "{s}");
        let at = |w: f64| mu(&with_water(s, w), &[], 310.0, 1e6);
        near(at(TRACE * (1.0 - 1e-9)), at(TRACE * (1.0 + 1e-9)), 1e-9, s);
    }
}

/// Above 1 mass % a solvent ends with its range; at 1 % and below its ratio to water is held, without a step at the end.
#[test]
fn the_ends_of_the_range() {
    let p = 5e5;
    for s in SOLVENTS {
        let d = table().iter().find(|d| d.cas == component(s).cas).expect("data");
        for (end, out) in [(d.range[0], -1.0), (d.range[3], 1.0)] {
            refused(&with_water(s, 0.3), &[], end + out, "its constants hold from");
            let m = with_water(s, 0.0099);
            near(
                mu(&m, &[], end - out * 1e-7, p),
                mu(&m, &[], end + out * 1e-7, p),
                2e-8,
                s,
            );
            let ratio = |t: f64| math::ln(mu(&m, &[], t, p)) - ln_water(t, p).expect("water");
            assert!((ratio(end) - ratio(end + out * 8.0)).abs() < 1e-13, "{s}");
            assert!(
                result(&m, &[], end + out * 8.0, p)
                    .expect("held")
                    .warnings
                    .iter()
                    .any(|w| w.contains("is held"))
            );
        }
        assert!(mu(&[(s, 0.9), ("Ethanol", 0.0), (WATER, 0.1)], &[], 300.0, p) > 0.0);
    }
    // A trace of ethanol does not end a hot amine.
    let hot = |e: f64| {
        mu(
            &[("Monoethanolamine", 0.3), ("Ethanol", e), (WATER, 0.7 - e)],
            &[],
            380.0,
            p,
        )
    };
    near(hot(1e-9), hot(0.0), 1e-8, "a trace of ethanol");
}

#[test]
fn sulfolane_and_blends() {
    let s = "Sulfolane";
    assert!(mu(&[(s, 0.995), (WATER, 0.005)], &[], 303.15, 1e5) > 0.008);
    // Measured at 303.15 K: about 10.3 mPa s.
    near(mu(&[(s, 1.0)], &[], 303.15, 1e5), 10.3e-3, 0.05, s);
    refused(&with_water(s, 0.9), &[], 320.0, "only one paper");
    refused(&with_water(s, 0.02), &[], 320.0, "only one paper");
    near(
        mu(&with_water(s, 0.0099), &[], 320.0, 1e5),
        math::exp(ln_water(320.0, 1e5).expect("water")),
        1e-6,
        s,
    );
    refused(
        &[("Methanol", 0.5), ("Monoethanolamine", 0.45), (WATER, 0.05)],
        &[],
        300.0,
        "together with only",
    );
    assert!(
        mu(
            &[("Methanol", 0.45), ("Monoethanolamine", 0.45), (WATER, 0.1)],
            &[],
            300.0,
            1e6
        ) > 0.0
    );
    assert!(mu(&[("Methanol", 0.995), ("Monoethanolamine", 0.005)], &[], 300.0, 1e6) > 0.0);
}

/// Loaded amines: never the unloaded value in silence, and no step where the amine vanishes.
#[test]
fn acid_gas() {
    let mea = with_water("Monoethanolamine", 0.3);
    let co2 = |z| [("Carbon dioxide", z)];
    let amine = 0.3 / 61.084 / (0.3 / 61.084 + 0.7 / 18.015);
    let v = result(&mea, &co2(0.5 * amine), 313.15, 1e6).expect("a value");
    near(v.value / mu(&mea, &[], 313.15, 1e6), 1.55, 0.02, "30 %, 0.5 mol/mol");
    assert!(
        v.warnings
            .iter()
            .any(|w| w.contains("no amine chemistry") && w.contains("may be far too low"))
    );
    refused(
        &mea,
        &co2(0.57 * amine),
        313.15,
        "carbon dioxide per mol of Monoethanolamine",
    );
    refused(
        &with_water("Monoethanolamine", 0.52),
        &co2(0.02),
        313.15,
        "carbon dioxide",
    );
    let mdea = with_water("Methyl diethanolamine", 0.45);
    refused(&mdea, &co2(0.0151), 313.15, "carbon dioxide");
    let v = result(&mdea, &co2(0.0149), 313.15, 1e6).expect("a value");
    assert!(v.warnings.iter().any(|w| w.contains("too low: no tested correction")));
    refused(
        &[
            ("Methyl diethanolamine", 0.35),
            ("Monoethanolamine", 0.1),
            (WATER, 0.55),
        ],
        &co2(0.02),
        313.15,
        "carbon dioxide",
    );
    // Traces of the other amine do not matter.
    let trace = [("Methyl diethanolamine", 1e-9), ("Monoethanolamine", 0.3), (WATER, 0.7)];
    near(
        mu(&trace, &co2(0.03), 313.15, 1e6),
        mu(&mea, &co2(0.03), 313.15, 1e6),
        1e-7,
        "trace",
    );
    let h2s = [("Hydrogen sulfide", 0.05)];
    assert!(
        result(&mdea, &h2s, 313.15, 1e6)
            .expect("a value")
            .warnings
            .iter()
            .any(|w| w.contains("at most 4 %"))
    );
    refused(&mea, &h2s, 313.15, "hydrogen sulfide");
    // Water with dissolved carbon dioxide and a vanishing amine is water.
    near(
        mu(&with_water("Monoethanolamine", 1e-10), &co2(0.03), 313.15, 1e6),
        math::exp(ln_water(313.15, 1e6).expect("water")),
        1e-8,
        "vanishing amine",
    );
}

#[test]
fn other_components() {
    let m = [("Methanol", 1.0)];
    assert!(mu(&m, &[("N-hexane", 0.05)], 298.15, 1e6) < mu(&m, &[], 298.15, 1e6));
    let phase = |x: f64| state(&m, &[("N-hexane", x)], 298.15, 1e6, |s| viscosity(s, false).is_some());
    assert!(phase(0.11) && !phase(0.12));
    refused(&m, &[("N-hexane", 0.2)], 298.15, "neither solvent nor water");
    assert!(state(&[(WATER, 1.0)], &[("Methane", 0.01)], 300.0, 1e6, |s| viscosity(
        s, true
    )
    .is_none()));
}

/// The range of each solvent in steps of 1 K and 2 mass %: finite, falling with temperature, rising with pressure where solvent rules, no minimum deeper than 2 %.
#[test]
fn falls_with_temperature_everywhere() {
    for s in SOLVENTS {
        let d = table().iter().find(|d| d.cas == component(s).cas).expect("data");
        let mut last = [f64::INFINITY; 51];
        let mut t = d.range[0];
        while t <= d.range[3] {
            let v: Vec<f64> = (0..=50_u8)
                .map(|i| f64::from(i) * 0.02)
                .map(|w| {
                    if w == 0.0 {
                        math::exp(ln_water(t, 1e5).expect("water"))
                    } else {
                        mu(&with_water(s, w), &[], t, 1e5)
                    }
                })
                .collect();
            for (i, (v, last)) in v.iter().zip(&mut last).enumerate() {
                assert!(v.is_finite() && *v > 0.0 && *v < *last, "{s} {t} K {i}");
                *last = *v;
            }
            for i in 1..50 {
                let top = |r: &[f64]| r.iter().fold(0.0_f64, |a, b| a.max(*b));
                assert!(
                    v[i] > 0.98 * top(&v[..i]).min(top(&v[i..])),
                    "{s} {t} K: a minimum at {i}"
                );
            }
            t += 1.0;
        }
    }
}

/// The same bits on x86_64 and wasm32.
#[test]
fn same_bits_everywhere() {
    let got: Vec<u64> = reference()
        .into_iter()
        .map(|(m, o, t, p, _)| mu(&m, &o, t, p).to_bits())
        .collect();
    assert_eq!(got, BITS, "{got:?}");
}

/// D180: a blend with monoethanolamine and a little carbon dioxide gets one message on the carbon dioxide, not two that contradict each other; the
/// rise stays that of the monoethanolamine.
#[test]
fn a_blend_with_monoethanolamine_has_one_message_on_carbon_dioxide() {
    let about = |m: &[(&str, f64)], co2: f64| -> Vec<String> {
        (result(m, &[("Carbon dioxide", co2)], 313.15, 1e6)
            .expect("a value")
            .warnings
            .into_iter())
        .filter(|w| w.contains("carbon dioxide"))
        .collect()
    };
    let blend = about(
        &[
            ("Monoethanolamine", 0.15),
            ("Methyl diethanolamine", 0.25),
            (WATER, 0.6),
        ],
        0.01,
    );
    assert_eq!(blend.len(), 1, "{blend:?}");
    assert!(
        blend[0].contains("measured on monoethanolamine alone; untested in a blend of amines"),
        "{blend:?}"
    );
    let alone = about(&[("Monoethanolamine", 0.3), (WATER, 0.7)], 0.01);
    assert!(
        alone.len() == 1 && alone[0].contains("330 measured points"),
        "{alone:?}"
    );
    let other = about(&[("Methyl diethanolamine", 0.4), (WATER, 0.6)], 0.01);
    assert!(
        other.len() == 1 && other[0].contains("no tested correction here"),
        "{other:?}"
    );
}
