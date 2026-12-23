//! Prototype of D166: printed checks and consistency, fixed before any oil is scored.

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use fs_transport::cut_viscosity::{Blend, blend, dissolved_gas, kouzel, pure_liquid, twu, twu_at, twu_reference};

/// [T85] p. 1292: Tb 1210.17 R, SG 0.8964: SG0 0.8044, 9.827 cSt; 4.155 cSt at 210 F, 24.26 at 100 F, 9.196 at 150 F. The
/// reference at 210 F is printed 2.94 (2.949).
#[test]
fn twu_worked_example() {
    let (sg, v2, v1) = twu_reference(1210.17);
    assert!((sg - 0.8044).abs() < 5e-5 && (v2 - 2.94).abs() < 1e-2 && (v1 - 9.827).abs() < 5e-4);
    let (v2, v1) = twu(1210.17, 0.8964, false);
    assert!((v2 - 4.155).abs() < 5e-4 && (v1 - 24.26).abs() < 5e-3);
    assert!((twu_at(1210.17 / 1.8, 0.8964, 609.67 / 1.8, false) - 9.196).abs() < 5e-4);
}

/// Over the stated range: finite, positive, falling with T, rising with Tb.
#[test]
fn twu_is_smooth_over_its_range() {
    for i in 0..=48 {
        let sg = 0.63 + 0.01 * f64::from(i);
        for k in 0..=60 {
            let tb = (580.0 + 20.0 * f64::from(k)) / 1.8;
            let mut last = f64::INFINITY;
            for t in [290.0, 311.0, 340.0, 372.0, 420.0, 480.0] {
                let v = twu_at(tb, sg, t, false);
                assert!(v.is_finite() && v > 0.0 && v < last, "Tb {tb} SG {sg} T {t}: {v}");
                last = v;
            }
        }
    }
}

/// [R05] Table 4.3 (p. 157): Brent 350+ C from its own measured cuts at 100 C, 16.80 cSt.
#[test]
fn chevron_rebuilds_brent_residue() {
    let cuts = [(3.8, 4.0, 2.714), (20.7, 22.5, 7.711), (12.2, 14.4, 303.1)];
    let v = blend(Blend::Chevron, &cuts);
    assert!((v / 16.80 - 1.0).abs() < 0.05, "{v}");
    for rule in [Blend::Chevron, Blend::WaltherVolume, Blend::WaltherMass] {
        let one = blend(rule, &[(1.0, 1.0, 12.0), (3.0, 2.0, 12.0)]);
        assert!((one / 12.0 - 1.0).abs() < 1e-3, "{rule:?} {one}");
    }
}

/// A trace of a cut far beyond the range (1e200 cSt and more by the printed equations) leaves the blend finite and all
/// but unchanged.
#[test]
fn trace_of_an_extreme_cut_stays_finite() {
    use fs_components::Database;
    use fs_transport::{
        PhaseState, TransportComponent,
        cut_viscosity::{Gas, cut_by_cut},
    };
    let decane = TransportComponent::from_compound(Database::builtin().find("n-decane").unwrap());
    let cut = |tb: f64, sg: f64| TransportComponent {
        hypothetical: true,
        tb: Some(tb),
        sg: Some(sg),
        ..decane.clone()
    };
    let comps = [cut(480.0, 0.80), cut(1500.0, 1.25)];
    let value = |rule, trace: f64| {
        let st = PhaseState {
            t: 313.15,
            p: 101_325.0,
            x: &[1.0 - trace, trace],
            components: &comps,
            density: 780.0,
            molar_mass: 0.142,
        };
        cut_by_cut(&st, rule, Gas::BelowPropane).unwrap().value
    };
    for rule in [Blend::Chevron, Blend::WaltherVolume, Blend::WaltherMass] {
        let (none, trace) = (value(rule, 0.0), value(rule, 1e-6));
        assert!(
            trace.is_finite() && (trace / none - 1.0).abs() < 1e-4,
            "{rule:?} {none} {trace}"
        );
    }
}

/// Hand values of [R05] Eqs. 8.22, 8.23; no gas and 1 atm leave the viscosity alone.
#[test]
fn pressure_and_gas_by_hand() {
    // 200 bar, 10 mPa s: 10^0.181 = 1.517050; 5.86 x that - 1.48 = 7.409913; x 0.0198987 = 0.1474476.
    assert!((kouzel(10.0, 200e5) - fs_numerics::math::pow(10.0, 0.147_447_6)).abs() < 1e-5);
    assert!((kouzel(10.0, 101_330.0) - 1.0).abs() < 1e-12);
    assert!((dissolved_gas(8.0, 0.0) - 1.0).abs() < 1e-15);
    let q: f64 = 894.95 / 1301.5;
    // mu 8, GLR 50: (82.55 + 274 + 538.4) / (2 (137 + 244.55) + 538.4) = 894.95 / 1301.5.
    assert!((dissolved_gas(8.0, 50.0) - q * q * q).abs() < 1e-12);
}

/// The consistency test of D166 Q8, ruled before any score: Eq. 9 on n-alkanes and alkylbenzenes at 100 F against
/// [R05] Table 8.2, average deviation at most [T85]'s 6.8 % for pure components. Benzene and the naphthenes are printed.
#[test]
fn pure_liquids_at_100_f() {
    let t = 559.67 / 1.8;
    let list = [
        ("n-pentane", "109-66-0", true),
        ("n-hexane", "110-54-3", true),
        ("n-heptane", "142-82-5", true),
        ("n-octane", "111-65-9", true),
        ("n-nonane", "111-84-2", true),
        ("n-decane", "124-18-5", true),
        ("n-undecane", "1120-21-4", true),
        ("n-tridecane", "629-50-5", true),
        ("n-tetradecane", "629-59-4", true),
        ("n-hexadecane", "544-76-3", true),
        ("n-eicosane", "112-95-8", true),
        ("toluene", "108-88-3", true),
        ("ethylbenzene", "100-41-4", true),
        ("o-xylene", "95-47-6", true),
        ("benzene", "71-43-2", false),
        ("cyclopentane", "287-92-3", false),
        ("methylcyclopentane", "96-37-7", false),
        ("cyclohexane", "110-82-7", false),
        ("methylcyclohexane", "108-87-2", false),
    ];
    let (mut sum, mut n) = (0.0, 0);
    for (name, cas, counted) in list {
        let c = fs_components::Database::builtin().find(name).unwrap();
        let sg = fs_components::assay::cut::table_2_1_sg(cas).or_else(|| fs_components::assay::cut::light_end_sg(cas));
        let Some(sg) = sg else {
            println!("{name}: no SG in Table 2.1");
            continue;
        };
        let rho = fs_thermo::density::pedersen_eq_5_7(sg * 1000.0, 288.15, t);
        let measured = pure_liquid(cas, t).unwrap() / rho * 1e3;
        let tb = c.tb.unwrap().value;
        let d = twu_at(tb, sg, t, true) / measured - 1.0;
        println!(
            "{name}: {:+.1} % (as a cut {:+.1} %)",
            d * 100.0,
            (twu_at(tb, sg, t, false) / measured - 1.0) * 100.0
        );
        if counted {
            sum += d.abs();
            n += 1;
        }
    }
    println!("average {:.1} % of {n}", 100.0 * sum / f64::from(n));
    assert!(n >= 12 && sum / f64::from(n) <= 0.068);
}

// ---- The adopted scheme (D166) -----------------------------------------------------------------------------------

use fs_components::Database;
use fs_transport::cut_viscosity::{DISSOLVED_MAX, DISSOLVED_MIN, PSEUDO_MASS_MIN, PetroleumViscosity, petroleum};
use fs_transport::liquid_viscosity::HEAVY_OIL_MIN_MASS_FRACTION;
use fs_transport::liquid_viscosity::LiquidComponent;
use fs_transport::{LiquidViscosity, PhaseKind, PhaseState, TransportComponent, TransportConfig, viscosity};

fn named(name: &str) -> TransportComponent {
    TransportComponent::from_compound(Database::builtin().find(name).unwrap())
}

/// A pseudo-component: M g/mol, Tb K, SG, Tc K, Pc Pa.
fn pseudo(m: f64, tb: f64, sg: f64, tc: f64, pc: f64) -> TransportComponent {
    TransportComponent {
        name: "cut".into(),
        cas: String::new(),
        hypothetical: true,
        molar_mass: m * 1e-3,
        tb: Some(tb),
        sg: Some(sg),
        tc,
        pc,
        ..named("n-decane")
    }
}

/// Methane, propane, n-pentane and the cuts of a medium crude; or, `narrow`, of a residue, where the 2004 form reads higher.
fn oil(narrow: bool) -> Vec<TransportComponent> {
    let mut v = vec![named("methane"), named("propane"), named("n-pentane")];
    if narrow {
        v.push(pseudo(430.0, 760.0, 0.915, 905.0, 1.05e6));
        v.push(pseudo(520.0, 820.0, 0.935, 950.0, 0.95e6));
    } else {
        v.push(pseudo(120.0, 410.0, 0.770, 600.0, 2.7e6));
        v.push(pseudo(230.0, 570.0, 0.850, 750.0, 1.8e6));
        v.push(pseudo(480.0, 790.0, 0.930, 930.0, 1.0e6));
    }
    v
}

/// Mole fractions with `gas` methane, `c3` propane, 1 % pentane, the rest shared equally by the cuts.
fn mix(n: usize, gas: f64, c3: f64) -> Vec<f64> {
    let rest = (1.0 - gas - c3 - 0.01) / (n - 3) as f64;
    let mut x = vec![gas, c3, 0.01];
    x.resize(n, rest);
    x
}

fn run(comps: &[TransportComponent], x: &[f64], t: f64, p: f64) -> PetroleumViscosity {
    let lc: Vec<_> = comps
        .iter()
        .map(|c| LiquidComponent {
            tc: c.tc,
            pc: c.pc,
            molar_mass: c.molar_mass,
            vc: c.vc,
        })
        .collect();
    let st = PhaseState {
        t,
        p,
        x,
        components: comps,
        density: 850.0,
        molar_mass: x.iter().zip(comps).map(|(a, c)| a * c.molar_mass).sum(),
    };
    petroleum(&st, &lc).unwrap()
}

/// Up to the hand-over the viscosity falls with T and with dissolved gas and does not fall with P (D166).
#[test]
fn falls_with_temperature_and_gas() {
    for narrow in [false, true] {
        let c = oil(narrow);
        let at = |gas: f64, t: f64, p: f64| run(&c, &mix(c.len(), gas, 0.02), t, p).value;
        for p in [1.0e5, 1.0e7, 5.0e7] {
            for gas in [0.0, 0.2, 0.5] {
                for k in 0..120 {
                    let t = 280.0 + 2.0 * f64::from(k);
                    let v = at(gas, t, p);
                    assert!(at(gas, t + 2.0, p) < v, "narrow {narrow} gas {gas} T {t} P {p}");
                    assert!(at(gas, t, p + 5.0e6) >= v, "narrow {narrow} gas {gas} T {t} P {p}");
                }
            }
            for t in [280.0, 330.0, 400.0, 500.0] {
                for k in 0..140 {
                    let gas = 0.005 * f64::from(k);
                    assert!(
                        at(gas + 0.005, t, p) <= at(gas, t, p),
                        "narrow {narrow} gas {gas} T {t} P {p}"
                    );
                }
            }
        }
    }
}

/// The hand-over to corresponding states goes by composition, linearly and without a jump: by dissolved content, and by the mass
/// fraction of petroleum.
#[test]
fn hand_over_by_composition() {
    let c = oil(false);
    let gas = |g: f64| run(&c, &mix(c.len(), g, 0.0), 380.0, 3.0e7);
    assert_eq!(gas(DISSOLVED_MIN).cs_weight, 0.0);
    assert!((gas(0.5 * (DISSOLVED_MIN + DISSOLVED_MAX)).cs_weight - 0.5).abs() < 1e-9);
    assert_eq!(gas(DISSOLVED_MAX + 1e-9).cs_weight, 1.0);
    // Pentane and one cut: petroleum by mass.
    let c = [named("n-pentane"), pseudo(230.0, 570.0, 0.850, 750.0, 1.8e6)];
    let part = |w: f64| {
        let n = [(1.0 - w) / c[0].molar_mass, w / c[1].molar_mass];
        run(&c, &[n[0] / (n[0] + n[1]), n[1] / (n[0] + n[1])], 330.0, 1.0e6)
    };
    let (none, full) = (PSEUDO_MASS_MIN, HEAVY_OIL_MIN_MASS_FRACTION);
    assert_eq!(part(none - 1e-9).cs_weight, 1.0);
    assert!((part(0.5 * (none + full)).cs_weight - 0.5).abs() < 1e-9);
    assert!(part(full + 1e-9).cs_weight.abs() < 1e-12);
    for at in [none, full] {
        let (a, b) = (part(at - 1e-6).value, part(at + 1e-6).value);
        assert!((a / b - 1.0).abs() < 1e-4, "{at}: {a} {b}");
    }
}

/// The words of each message and its level: a crude inside every range has information only (D166).
#[test]
fn petroleum_messages() {
    let c = oil(false);
    let warned = |v: &PetroleumViscosity, w: &str| v.warnings.iter().any(|x| x.contains(w));
    let told = |v: &PetroleumViscosity, w: &str| v.info.iter().any(|x| x.contains(w));
    let v = run(&c, &mix(c.len(), 0.06, 0.0), 330.0, 101_325.0);
    assert!(v.warnings.is_empty(), "{:?}", v.warnings);
    for w in [
        "Twu 1985",
        "measured crudes of its class",
        "unsafe side for pumps and lines",
        "6.0 mol % dissolved gas: its effect from Riazi 2005",
    ] {
        assert!(told(&v, w), "{w}: {:?}", v.info);
    }
    let v = run(&c, &mix(c.len(), 0.06, 0.0), 295.0, 40.0e6);
    for w in ["295.0 K is outside", "wax", "above 35 MPa"] {
        assert!(warned(&v, w), "{w}: {:?}", v.warnings);
    }
    assert!(warned(
        &run(&c, &mix(c.len(), 0.0, 0.0), 440.0, 1.0e6),
        "440.0 K is outside"
    ));
    let v = run(&c, &mix(c.len(), 0.8, 0.0), 330.0, 30.0e6);
    assert!(
        told(&v, "averaged with corresponding states (weight 0.50)"),
        "{:?}",
        v.info
    );
    assert!(warned(&v, "with carbon dioxide it can rise"), "{:?}", v.warnings);
    let heavy = [pseudo(600.0, 1030.0, 1.03, 1080.0, 0.8e6)];
    let v = run(&heavy, &[1.0], 340.0, 150.0e6);
    for w in [
        "not reliable",
        "100 % of the liquid volume boils above 1000 K",
        "above 138 MPa",
        "1.5 times steeper",
    ] {
        assert!(warned(&v, w), "{w}: {:?}", v.warnings);
    }
}

/// A component without a specific gravity (dissolved water, methanol) is left out with a warning at any content: no limit, no step, no
/// other method.
#[test]
fn component_without_data() {
    let mut c = oil(false);
    c.push(named("methanol"));
    let of = |m, methanol: f64| {
        let mut x = mix(6, 0.0, 0.0);
        x[5] -= methanol;
        x.push(methanol);
        let cfg = TransportConfig {
            liquid_viscosity: m,
            ..Default::default()
        };
        let st = PhaseState {
            t: 320.0,
            p: 1.0e6,
            x: &x,
            components: &c,
            density: 850.0,
            molar_mass: 0.25,
        };
        viscosity(&cfg, PhaseKind::Liquid, &st)
    };
    let none = of(LiquidViscosity::PedersenCs, 0.0).unwrap().value;
    for m in [LiquidViscosity::PedersenCs, LiquidViscosity::PedersenCsTwu1985] {
        for content in [1e-4, 0.03, 0.3] {
            let v = of(m, content).unwrap();
            // The last cut gives way to the methanol, so the rest changes a little.
            assert!(v.value <= none * 1.000_001 && v.value > 0.0);
            assert!(
                v.info.iter().any(|w| w.contains(&format!(
                    "{:.2} mol % of components with no specific gravity",
                    content * 100.0
                ))),
                "{:?}",
                v.info
            );
        }
    }
}

/// A compound listed with an amount of zero changes no bit (D169), at any place in the list and in the hand-over too.
#[test]
fn compound_at_zero_changes_nothing() {
    for gas in [0.0, 0.3, 0.8] {
        let (c, x) = (oil(false), mix(6, gas, 0.02));
        let base = run(&c, &x, 340.0, 2.0e7);
        for extra in [
            "water",
            "methanol",
            "carbon dioxide",
            "ethane",
            "n-butane",
            "n-eicosane",
        ] {
            for place in [0, 3, 6] {
                let (mut c, mut x) = (c.clone(), x.clone());
                c.insert(place, named(extra));
                x.insert(place, 0.0);
                assert_eq!(run(&c, &x, 340.0, 2.0e7), base, "{extra} at {place}, gas {gas}");
            }
        }
    }
}
