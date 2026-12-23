#![allow(clippy::unwrap_used, reason = "test file")]
use super::*;
use crate::{CubicConstants, EosConfig, EosFamily, RootChoice};
use fs_components::Database;

fn eos(family: EosFamily, names: &[&str]) -> CubicEos {
    let db = Database::builtin();
    let consts = names
        .iter()
        .map(|n| {
            let c = db.find(n).unwrap();
            CubicConstants {
                tc: c.tc.value,
                pc: c.pc.value,
                omega: c.omega.value,
                water: false,
            }
        })
        .collect();
    CubicEos::new(consts, EosConfig::new(family, names.len())).unwrap()
}

/// A pure component: the critical temperature of the one fluid is its own, and at the liquid end the liquid and the
/// vapour of the EOS have equal fugacity.
#[test]
fn a_pure_component_has_its_own_critical_temperature_and_saturated_liquid() {
    for family in [EosFamily::PengRobinson, EosFamily::Srk] {
        for name in ["methane", "carbon dioxide", "n-octane", "nitrogen"] {
            let e = eos(family, &[name]);
            let c = e.constants(0);
            let tc = one_fluid_critical_temperature(&e, &[1.0]).unwrap();
            assert!((tc / c.tc - 1.0).abs() < 1e-9, "{name}: {tc}");
            let ratio = liquid_end_ratio(&e, &[1.0]).unwrap();
            let t = LIQUID_END_TR * tc;
            let (mut lo, mut hi) = (1e-3 * c.pc, c.pc);
            for _ in 0..80 {
                let p = 0.5 * (lo + hi);
                let l = e.solve(t, p, &[1.0], RootChoice::Liquid).unwrap();
                let v = e.solve(t, p, &[1.0], RootChoice::Vapour).unwrap();
                let one_root = (l.v / v.v - 1.0).abs() < 1e-9;
                let below = if one_root {
                    l.v / e.covolume(&[1.0]) > 4.0
                } else {
                    e.ln_phi(&l)[0] > e.ln_phi(&v)[0]
                };
                if below {
                    lo = p;
                } else {
                    hi = p;
                }
            }
            let l = e.solve(t, hi, &[1.0], RootChoice::Liquid).unwrap();
            let expected = l.v / e.covolume(&[1.0]);
            assert!((ratio / expected - 1.0).abs() < 1e-8, "{name}: {ratio} {expected}");
        }
    }
}

/// 0 at the EOS critical volume and looser, 1 at the liquid end and denser, linear in the density between.
#[test]
fn the_weight_runs_from_the_critical_volume_to_the_liquid_end() {
    let e = eos(EosFamily::PengRobinson, &["carbon dioxide", "nitrogen"]);
    let x = [0.95, 0.05];
    let b = e.covolume(&x);
    let (end, critical) = (
        liquid_end_ratio(&e, &x).unwrap(),
        critical_volume_ratio(EosFamily::PengRobinson),
    );
    let w = |ratio: f64| liquid_weight(&e, &x, ratio * b).unwrap();
    assert!(w(critical).abs() < 1e-12 && w(50.0).abs() < 1e-12);
    assert!((w(end) - 1.0).abs() < 1e-12 && (w(1.2) - 1.0).abs() < 1e-12);
    assert!((w(2.0 / (1.0 / end + 1.0 / critical)) - 0.5).abs() < 1e-12);
    assert!(liquid_weight(&e, &x, f64::NAN).is_none());
}

/// A trace changes the liquid end by an amount in proportion: no step in composition.
#[test]
fn a_trace_does_not_move_the_liquid_end() {
    let e = eos(EosFamily::Srk, &["n-hexane", "nitrogen"]);
    let pure = liquid_end_ratio(&e, &[1.0, 0.0]).unwrap();
    let trace = liquid_end_ratio(&e, &[1.0 - 1e-6, 1e-6]).unwrap();
    assert!((trace / pure - 1.0).abs() < 1e-5);
}
