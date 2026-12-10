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
