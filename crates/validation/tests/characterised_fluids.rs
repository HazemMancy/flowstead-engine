//! Physics checks on the fluids of V065-V067 (task M5A-3, D152): Tb below Tc for every pseudo-component (Q-B11),
//! and the PR78 acentric factors give the Eq. 5.3 m (Q-B10).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::fluid::CharacterisedFluid;
use fs_thermo::EosFamily;
use fs_validation::characterisation::fluid_of_input;
use serde_json::Value;

/// The input fluids of V065 (Table 5.4) and V067 (the gas of Table 5.11, the oil of Table 3.6), unlumped, C7 (or
/// the first SCN) to C80, with the given coefficient set.
fn fluids(eos: &str) -> Vec<(String, CharacterisedFluid)> {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../validation/cases/m5a/");
    [
        "V065-pedersen-split-table-5.8.json",
        "V067-pedersen-gas-table-5.12.json",
        "V067-pedersen-oil-table-5.12.json",
    ]
    .iter()
    .map(|f| {
        let text = std::fs::read_to_string(format!("{dir}{f}")).unwrap();
        let case: Value = serde_json::from_str(&text).unwrap();
        let mut input = case["input"].clone();
        input["eos"] = eos.into();
        input.as_object_mut().unwrap().remove("groups");
        let fluid = fluid_of_input(&input).unwrap_or_else(|e| panic!("{f} ({eos}): {e}"));
        ((*f).to_string(), fluid)
    })
    .collect()
}

/// Q-B11: with Twu 1984, Tb < Tc for every SCN to C80 on the three fluids, SRK and PR sets (Kesler-Lee failed
/// from C69 on the gas).
#[test]
fn tb_below_tc_every_scn() {
    for eos in ["srk", "pr"] {
        for (case, f) in fluids(eos) {
            assert_eq!(f.pseudos.last().unwrap().last, 80, "{case}");
            for c in f.set.iter().skip(f.n_defined) {
                let tb = c.tb.as_ref().unwrap().value;
                assert!(
                    tb < c.tc.value,
                    "{case} {eos} {}: Tb {tb} K, Tc {} K",
                    c.name,
                    c.tc.value
                );
            }
        }
    }
}

/// Q-B10: the PR78 omega of every pseudo-component gives, through the engine's PR78 m(omega), the m of Eq. 5.3
/// (the PR76 m of the PR set's omega) to round-off.
#[test]
fn pr78_omega_gives_eq_5_3_m() {
    let mut moved = 0;
    for (case, f) in fluids("pr") {
        let g = f.for_pr78().unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(fs_thermo::characterised::family_of(&g), EosFamily::PengRobinson78);
        for (k, (p, q)) in f.pseudos.iter().zip(&g.pseudos).enumerate() {
            let m = EosFamily::PengRobinson.m(p.omega);
            let m78 = EosFamily::PengRobinson78.m(q.omega);
            assert!((m78 - m).abs() <= 1e-13 * m, "{case} {}: {m78} against {m}", p.name());
            let c = g.set.get(g.n_defined + k).unwrap();
            assert_eq!(c.omega.value, q.omega);
            if q.omega != p.omega {
                moved += 1;
                assert_eq!(c.omega.source, fs_components::fluid::PR78_BACKSOLVED);
            }
        }
    }
    assert!(moved > 0);
}

/// Q-B10b (a): a pseudo-component whose PR omega lies in the PR78 jump band (0.490 < omega <= 0.49333, m from
/// 1.06554 to 1.06979; the PR78 m jumps by 0.00425 at 0.49) is refused by name; the edges of the band are not.
#[test]
fn pr78_jump_band_refused() {
    let (case, f) = fluids("pr").remove(0);
    let k = f.pseudos.len() / 2;
    let name = f.set.get(f.n_defined + k).unwrap().name.to_string();
    for (w, refused) in [
        (0.49, false),
        (0.4905, true),
        (0.4915, true),
        (0.4933, true),
        (0.4934, false),
    ] {
        let mut g = f.clone();
        g.pseudos[k].omega = w;
        match g.for_pr78() {
            Err(e) => {
                assert!(refused, "{case} omega {w}: {e}");
                let text = e.to_string();
                assert!(text.contains(&name) && text.contains("jump"), "{text}");
            }
            Ok(_) => assert!(!refused, "{case} omega {w}: not refused"),
        }
    }
}

/// The V065-V067 input fluids lumped in 3 groups (the V066 lumping), with the given coefficient set.
fn lumped(eos: &str) -> Vec<(String, CharacterisedFluid)> {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../validation/cases/m5a/");
    [
        "V065-pedersen-split-table-5.8.json",
        "V067-pedersen-gas-table-5.12.json",
        "V067-pedersen-oil-table-5.12.json",
    ]
    .iter()
    .map(|f| {
        let text = std::fs::read_to_string(format!("{dir}{f}")).unwrap();
        let case: Value = serde_json::from_str(&text).unwrap();
        let mut input = case["input"].clone();
        input["eos"] = eos.into();
        input["groups"] = 3.into();
        ((*f).to_string(), fluid_of_input(&input).unwrap())
    })
    .collect()
}

/// D156 Q-G3, the coordinator's conditions for `volumeShift: "pedersenT"` (Pedersen Eq. 5.9, linear in T), on the
/// V065-V067 fluids lumped in 3 groups, SRK and PR sets, the whole fluid and each pseudo-component alone:
/// (1) S, v and Cp of the shifted package equal -dG/dT, dG/dP and dH/dT by central differences (1e-6 relative) on
/// T 260-580 K, P 0.5-50 MPa, liquid and vapour roots; (2) no isotherm crossing on T 250-600 K (10 K steps),
/// P 0.1-100 MPa: the liquid-root volume rises with T at every pressure. An exploratory scan of the unlumped
/// fluids (C7-C80, every SCN alone) found the smallest rise +2.7e-4 per K (C7, 250 K, 100 MPa).
#[test]
fn pedersen_t_shift_consistent_and_no_isotherm_crossing() {
    use fs_thermo::characterised::{C7PlusShift, characterised_package};
    use fs_thermo::cubic::RootChoice;
    for eos in ["srk", "pr"] {
        for (case, f) in lumped(eos) {
            let fam = fs_thermo::characterised::family_of(&f);
            let pkg = characterised_package(
                &f,
                fam,
                C7PlusShift::TemperatureDependent,
                fs_thermo::HydrocarbonKij::default(),
                fs_thermo::ideal::Basis::default(),
            )
            .unwrap();
            let n = f.set.len();
            let mut comps: Vec<(String, Vec<f64>)> = vec![("fluid".into(), f.z.clone())];
            for i in f.n_defined..n {
                let mut x = vec![0.0; n];
                x[i] = 1.0;
                assert!(pkg.volume_shift.c_i(300.0, i) != pkg.volume_shift.c_i(400.0, i));
                comps.push((f.set.get(i).unwrap().name.to_string(), x));
            }
            for (name, x) in &comps {
                for t in [260.0, 350.0, 450.0, 580.0] {
                    for p in [5e5, 5e6, 5e7] {
                        for root in [RootChoice::Liquid, RootChoice::Vapour] {
                            let at = |t: f64, p: f64| pkg.phase_props(t, p, x, root).unwrap();
                            let a = at(t, p);
                            let (ht, hp) = (1e-3, 10.0);
                            let (tp, tm, pp, pm) = (at(t + ht, p), at(t - ht, p), at(t, p + hp), at(t, p - hp));
                            let rel = |u: f64, v: f64, what: &str| {
                                assert!(
                                    (u - v).abs() <= 1e-6 * v.abs().max(1e-30),
                                    "{case} {eos} {name} {t} K {p} Pa {root:?} {what}: {u} {v}"
                                )
                            };
                            rel(-(tp.g - tm.g) / (2.0 * ht), a.s, "S");
                            rel((pp.g - pm.g) / (2.0 * hp), a.molar_volume, "v");
                            rel((tp.h - tm.h) / (2.0 * ht), a.cp, "Cp");
                        }
                    }
                }
                for p in [1e5, 1e6, 5e6, 2e7, 5e7, 1e8] {
                    let v = |t: f64| pkg.phase_props(t, p, x, RootChoice::Liquid).unwrap().molar_volume;
                    let mut last = v(250.0);
                    for k in 1..=35 {
                        let t = 250.0 + 10.0 * f64::from(k);
                        let next = v(t);
                        assert!(next > last, "{case} {eos} {name}: isotherms cross near {t} K, {p} Pa");
                        last = next;
                    }
                }
            }
        }
    }
}
