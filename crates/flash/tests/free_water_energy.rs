//! Free-water mode of the PH, PS and vapour-fraction flashes (task M4-10; D108 item 1, D114).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::print_stdout,
    clippy::panic,
    clippy::float_cmp
)]

use fs_components::{ComponentSet, Database};
use fs_flash::{
    DENSE_GAS_NOTE, EnergyFlashOptions, EnergyRoute, EnergySpec, FREE_WATER_NOTE, FREE_WATER_VF_NOTE,
    FREE_WATER_VF_OTHERS_NOTE, FlashError, FlashOptions, NO_WATER_NOTE, PtFlash, SOUR_WARNING, WaterDewOptions,
    WaterHandling, flash_energy_of, flash_p_vf_free_water, flash_ph, flash_ph_water, flash_ps_water, flash_pt,
    flash_pt_water, flash_t_vf_free_water, pure_saturation, water_dew_p, water_dew_t,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosFamily};

const FW: WaterHandling = WaterHandling::FreeWater;

fn package(names: &[&str]) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

fn eo() -> EnergyFlashOptions {
    EnergyFlashOptions::default()
}

fn balance(r: &PtFlash, z: &[f64]) -> f64 {
    z.iter()
        .enumerate()
        .map(|(i, zi)| (r.phases.iter().map(|ph| ph.fraction * ph.x[i]).sum::<f64>() - zi).abs())
        .fold(0.0, f64::max)
}

/// Same phases (labels, free-water index) and amounts within `tol`.
fn same_phases(a: &PtFlash, b: &PtFlash, tol: f64) {
    assert_eq!(a.phases.len(), b.phases.len(), "{a:?}\n{b:?}");
    assert_eq!(a.free_water, b.free_water);
    for (x, y) in a.phases.iter().zip(&b.phases) {
        assert_eq!(x.label, y.label);
        assert!((x.fraction - y.fraction).abs() < tol, "{} {}", x.fraction, y.fraction);
    }
}

/// PT -> PH -> PT and PT -> PS -> PT in free-water mode: T within 1e-6 K, phase amounts within 1e-8, the same
/// phases and the free-water note. Three phases (V030's feed), gas / water, gas / oil / water near the water dew
/// point, and pure water.
#[test]
fn round_trips_ph_ps() {
    let cases: [(&[&str], &[f64], f64, f64); 5] = [
        (
            &["Methane", "Propane", "N-hexane", "Water"],
            &[0.5, 0.1, 0.2, 0.2],
            313.15,
            2.0e6,
        ),
        (
            &["Methane", "Propane", "N-hexane", "Water"],
            &[0.5, 0.1, 0.2, 0.2],
            400.0,
            2.0e6,
        ),
        (&["Methane", "Water"], &[0.9, 0.1], 313.15, 5.0e6),
        (&["Methane", "N-hexane", "Water"], &[0.6, 0.3, 0.1], 250.0, 1.0e6),
        (&["Water"], &[1.0], 300.0, 1.0e5),
    ];
    let mut worst = (0.0_f64, 0.0_f64);
    for (names, z, t, p) in cases {
        let pkg = package(names);
        let r = flash_pt_water(&pkg, t, p, z, &FlashOptions::default(), FW).unwrap();
        for spec in [EnergySpec::Enthalpy(0.0), EnergySpec::Entropy(0.0)] {
            let (v, _) = flash_energy_of(&pkg, &r, spec).unwrap();
            let e = match spec {
                EnergySpec::Enthalpy(_) => flash_ph_water(&pkg, p, v, z, &eo(), FW),
                EnergySpec::Entropy(_) => flash_ps_water(&pkg, p, v, z, &eo(), FW),
            }
            .unwrap();
            assert!((e.flash.t - t).abs() < 1e-6, "{names:?} {t} {spec:?}: {}", e.flash.t);
            same_phases(&e.flash, &r, 1e-8);
            assert!(e.flash.notes.iter().any(|n| n == FREE_WATER_NOTE));
            worst.0 = worst.0.max((e.flash.t - t).abs());
            for (x, y) in e.flash.phases.iter().zip(&r.phases) {
                worst.1 = worst.1.max((x.fraction - y.fraction).abs());
            }
        }
    }
    println!(
        "free-water PH/PS round trips: max |dT| {:.2e} K, max |d amount| {:.2e}",
        worst.0, worst.1
    );
}

/// Above water's saturation temperature at P (D114 ruling 3): the PT flash refuses, the PH flash gives the state
/// with no aqueous phase and the note; its h equals the rigorous single-vapour state's at the same T.
#[test]
fn above_water_saturation_no_aqueous_phase() {
    let pkg = package(&["Methane", "Water"]);
    let z = [0.9, 0.1];
    let (t, p) = (500.0, 1.0e6);
    assert!(matches!(
        flash_pt_water(&pkg, t, p, &z, &FlashOptions::default(), FW),
        Err(FlashError::Refused { .. })
    ));
    let rig = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
    assert_eq!(rig.phases.len(), 1);
    let (h, _) = flash_energy_of(&pkg, &rig, EnergySpec::Enthalpy(0.0)).unwrap();
    let e = flash_ph_water(&pkg, p, h, &z, &eo(), FW).unwrap();
    assert!((e.flash.t - t).abs() < 1e-6, "{}", e.flash.t);
    assert_eq!(e.flash.phases.len(), 1);
    assert_eq!(e.flash.free_water, None);
    assert!(
        e.flash
            .notes
            .iter()
            .any(|n| n.contains("pure liquid water cannot exist"))
    );
    assert!(e.flash.notes.iter().any(|n| n == FREE_WATER_NOTE));
}

/// Propane / water at 1 MPa: h(T) jumps where vapour, propane liquid and free water coexist. A PH target inside
/// it gives the lever rule at the jump (D114 ruling 2): three phases, the specified h, the component balance; the
/// same temperature as the vapour-fraction flashes inside the jump and at VF 0 (the bubble point).
#[test]
fn jump_lever_rule() {
    let pkg = package(&["Propane", "Water"]);
    let z = [0.5, 0.5];
    let p = 1.0e6;
    let h_at = |t: f64| {
        let r = flash_pt_water(&pkg, t, p, &z, &FlashOptions::default(), FW).unwrap();
        flash_energy_of(&pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap().0
    };
    let target = 0.5 * (h_at(285.0) + h_at(310.0));
    let e = flash_ph_water(&pkg, p, target, &z, &eo(), FW).unwrap();
    assert_eq!(e.route, EnergyRoute::VapourFraction);
    let r = &e.flash;
    assert_eq!(r.phases.len(), 3, "{r:?}");
    assert!(r.free_water.is_some());
    assert!(
        (e.value - target).abs() < 1e-7 * target.abs().max(1.0),
        "{} {target}",
        e.value
    );
    assert!(balance(r, &z) < 1e-12, "{}", balance(r, &z));
    assert!(r.notes.iter().any(|n| n.contains("lever rule at the jump")));
    let t_jump = r.t;
    let vf_in = 0.5 * r.beta;
    let v = flash_p_vf_free_water(&pkg, p, vf_in, &z, &FlashOptions::default()).unwrap();
    assert!((v.t - t_jump).abs() < 1e-6, "{} {t_jump}", v.t);
    assert!((v.beta - vf_in).abs() < 1e-12);
    assert_eq!(v.phases.len(), 3);
    let b = flash_p_vf_free_water(&pkg, p, 0.0, &z, &FlashOptions::default()).unwrap();
    assert!((b.t - t_jump).abs() < 1e-6, "{} {t_jump}", b.t);
    assert!(b.phases.iter().all(|ph| ph.label != fs_thermo::PhaseLabel::Vapour));
    // At fixed T the same invariant state has one pressure.
    let tv = flash_t_vf_free_water(&pkg, t_jump, vf_in, &z, &FlashOptions::default()).unwrap();
    assert!((tv.p / p - 1.0).abs() < 1e-6, "{}", tv.p);
    println!(
        "propane / water 1 MPa: jump at {t_jump:.6} K; P-VF {:.6} K; bubble {:.6} K; T-VF {:.3} Pa",
        v.t, b.t, tv.p
    );
}

/// Pure water at 1 atm in free-water mode: a PH target between the liquid and the vapour at the boiling point is
/// the lever rule there; the temperature is the EOS saturation temperature.
#[test]
fn pure_water_boiling() {
    let pkg = package(&["Water"]);
    let z = [1.0];
    let p = 101_325.0;
    let hl = {
        let r = flash_pt_water(&pkg, 360.0, p, &z, &FlashOptions::default(), FW).unwrap();
        flash_energy_of(&pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap().0
    };
    let hv = {
        let r = flash_pt(&pkg.eos, 390.0, p, &z, &FlashOptions::default()).unwrap();
        flash_energy_of(&pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap().0
    };
    let e = flash_ph_water(&pkg, p, 0.5 * (hl + hv), &z, &eo(), FW).unwrap();
    assert_eq!(e.flash.phases.len(), 2);
    assert!(e.flash.free_water.is_some());
    let sat = pure_saturation(&pkg.eos, e.flash.t, 0).unwrap().unwrap();
    assert!((sat.p / p - 1.0).abs() < 1e-5, "{}", sat.p);
    assert!((e.value - 0.5 * (hl + hv)).abs() < 1e-7 * e.value.abs());
}

/// Vapour fraction between 0 and 1 (whole stream, D114 ruling 1): the result's beta is the specification, and the
/// free-water PT flash at the returned state gives it back.
#[test]
fn vapour_fraction_interior() {
    let pkg = package(&["Methane", "Propane", "N-hexane", "Water"]);
    let z = [0.5, 0.1, 0.2, 0.2];
    for vf in [0.3, 0.55, 0.75] {
        let r = flash_p_vf_free_water(&pkg, 2.0e6, vf, &z, &FlashOptions::default()).unwrap();
        assert!((r.beta - vf).abs() < 1e-9, "{vf} {}", r.beta);
        assert!(r.notes.iter().any(|n| n == FREE_WATER_VF_NOTE));
        assert!(r.notes.iter().any(|n| n == FREE_WATER_VF_OTHERS_NOTE));
        let back = flash_pt_water(&pkg, r.t, 2.0e6, &z, &FlashOptions::default(), FW).unwrap();
        assert!((back.beta - vf).abs() < 1e-8);
        let s = flash_t_vf_free_water(&pkg, 313.15, vf, &z, &FlashOptions::default()).unwrap();
        assert!((s.beta - vf).abs() < 1e-9, "{vf} {}", s.beta);
        let back = flash_pt_water(&pkg, 313.15, s.p, &z, &FlashOptions::default(), FW).unwrap();
        assert!((back.beta - vf).abs() < 1e-8);
    }
}

/// VF 1 for a gas whose dew point is its water dew point (methane with 0.1 % water): the free-water dew point of
/// the water dew point module (M4-3), within 1e-6 K at fixed P and 1e-6 relative at fixed T (290 K).
/// D115: at 300 K the saturated water content of methane has a minimum (about 1.10e-3 near 9 MPa) above 0.1 %, so
/// no dew pressure exists: both refuse, and the VF flash names the label-only change it met (no false dew point).
#[test]
fn vapour_fraction_one_is_water_dew_point() {
    let pkg = package(&["Methane", "Water"]);
    let z = [0.999, 0.001];
    let wo = WaterDewOptions::default();
    let r = flash_p_vf_free_water(&pkg, 5.0e6, 1.0, &z, &FlashOptions::default()).unwrap();
    assert_eq!(r.phases.len(), 1);
    let d = water_dew_t(&pkg, 5.0e6, &z, FW, &wo).unwrap();
    assert!((r.t - d.dew.t).abs() < 1e-6, "{} {}", r.t, d.dew.t);
    let r = flash_t_vf_free_water(&pkg, 290.0, 1.0, &z, &FlashOptions::default()).unwrap();
    let d = water_dew_p(&pkg, 290.0, &z, FW, &wo).unwrap();
    assert!((r.p / d.dew.p - 1.0).abs() < 1e-6, "{} {}", r.p, d.dew.p);
    let Err(FlashError::SpecNotReachable { reason, .. }) =
        flash_t_vf_free_water(&pkg, 300.0, 1.0, &z, &FlashOptions::default())
    else {
        panic!("a dew pressure at 300 K")
    };
    assert!(reason.contains("no state with vapour fraction 1"), "{reason}");
    for h in [FW, WaterHandling::Rigorous] {
        let Err(FlashError::SpecNotReachable { reason, .. }) = water_dew_p(&pkg, 300.0, &z, h, &wo) else {
            panic!("a dew pressure at 300 K ({h:?})")
        };
        assert!(
            reason.contains("saturated water content of the dry gas is at least"),
            "{reason}"
        );
    }
}

/// D115: just above the content minimum (0.12 % water, 300 K) two dew pressures exist, free water only between
/// them. Both modes find both; the lower is primary, the other in `others`, with the note; the free-water VF 1
/// flash gives the primary within 1e-6; the flash is wet between them and dry outside.
#[test]
fn two_water_dew_pressures() {
    let pkg = package(&["Methane", "Water"]);
    let z = [0.9988, 0.0012];
    let fo = FlashOptions::default();
    for h in [FW, WaterHandling::Rigorous] {
        let d = water_dew_p(&pkg, 300.0, &z, h, &WaterDewOptions::default()).unwrap();
        assert_eq!(d.others.len(), 1, "{h:?}");
        let (p1, p2) = (d.dew.p, d.others[0].p);
        assert!(p1 < p2);
        assert!(
            d.dew.notes.iter().any(|n| n.contains("another water dew pressure")),
            "{:?}",
            d.dew.notes
        );
        let wet = |p: f64| flash_pt_water(&pkg, 300.0, p, &z, &fo, h).unwrap().phases.len() > 1;
        assert!(
            !wet(0.99 * p1) && wet(1.01 * p1) && wet(0.99 * p2) && !wet(1.01 * p2),
            "{h:?} {p1} {p2}"
        );
        if h == FW {
            let v = flash_t_vf_free_water(&pkg, 300.0, 1.0, &z, &fo).unwrap();
            assert!((v.p / p1 - 1.0).abs() < 1e-6, "{} {p1}", v.p);
        }
        println!("{h:?}: dew pressures {p1:.6e}, {p2:.6e} Pa");
    }
}

/// D115 sweep, methane with 0.01 % to 2 % water, 270 to 350 K (dew pressure) and 0.1 to 30 MPa (dew temperature),
/// free-water mode. Every state the VF 1 flash solves is found by `water_dew_p` / `water_dew_t` (the primary, within
/// 1e-6 relative / 1e-6 K), and every state `water_dew_p` / `water_dew_t` finds is found by the VF 1 flash (M4-12,
/// D117: the six the free-water PT flash's successive substitution failed on are required passes). The dense phase
/// at 30 MPa is the gas at VF 1 (D116) and passes.
#[test]
fn sweep_vf_against_water_dew() {
    let pkg = package(&["Methane", "Water"]);
    let fo = FlashOptions::default();
    let wo = WaterDewOptions::default();
    let (mut agree, mut both_none) = (0, 0);
    for y in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 2e-2] {
        let z = [1.0 - y, y];
        for t in [270.0, 290.0, 310.0, 330.0, 350.0] {
            let a = flash_t_vf_free_water(&pkg, t, 1.0, &z, &fo);
            let b = water_dew_p(&pkg, t, &z, FW, &wo);
            match (a, b) {
                (Ok(v), Ok(d)) => {
                    assert!((v.p / d.dew.p - 1.0).abs() < 1e-6, "y {y} t {t}: {} {}", v.p, d.dew.p);
                    agree += 1;
                }
                (Ok(v), Err(e)) => panic!("y {y} t {t}: VF flash {} Pa, water_dew_p {e}", v.p),
                (Err(_), Err(_)) => both_none += 1,
                (Err(e), Ok(d)) => panic!("y {y} t {t}: water_dew_p {} Pa, VF flash {e:?}", d.dew.p),
            }
        }
        for p in [1e5, 1e6, 1e7, 3e7] {
            let a = flash_p_vf_free_water(&pkg, p, 1.0, &z, &fo);
            let b = water_dew_t(&pkg, p, &z, FW, &wo);
            match (a, b) {
                (Ok(v), Ok(d)) => {
                    assert!((v.t - d.dew.t).abs() < 1e-6, "y {y} p {p}: {} {}", v.t, d.dew.t);
                    agree += 1;
                }
                (Ok(v), Err(e)) => panic!("y {y} p {p}: VF flash {} K, water_dew_t {e}", v.t),
                (Err(_), Err(_)) => both_none += 1,
                (Err(e), Ok(d)) => panic!("y {y} p {p}: water_dew_t {} K, VF flash {e:?}", d.dew.t),
            }
        }
    }
    println!("sweep: {agree} agree, {both_none} with no dew point in either");
    assert_eq!(agree, 40);
}

/// Owner's ruling D116: at VF 1 the single non-aqueous phase is the gas whatever its label. Methane with 0.01 %
/// water at 30 MPa: the dense phase at the water dew point is labelled liquid by the phase identification
/// parameter; the VF 1 flash finds the dew point (the M4-3 free-water dew temperature within 1e-6 K) and reports
/// the phase as vapour, vapour fraction 1, with the note.
#[test]
fn vapour_fraction_one_dense_gas() {
    let pkg = package(&["Methane", "Water"]);
    let z = [0.9999, 0.0001];
    let r = flash_p_vf_free_water(&pkg, 3.0e7, 1.0, &z, &FlashOptions::default()).unwrap();
    let d = water_dew_t(&pkg, 3.0e7, &z, FW, &WaterDewOptions::default()).unwrap();
    assert!((r.t - d.dew.t).abs() < 1e-6, "{} {}", r.t, d.dew.t);
    assert_eq!(r.phases.len(), 1);
    assert_eq!(r.phases[0].label, fs_thermo::PhaseLabel::Vapour);
    assert_eq!(r.beta, 1.0);
    assert!(r.notes.iter().any(|n| n == DENSE_GAS_NOTE), "{:?}", r.notes);
    let raw = flash_pt_water(&pkg, r.t, 3.0e7, &z, &FlashOptions::default(), FW).unwrap();
    assert_eq!(raw.phases[0].label, fs_thermo::PhaseLabel::Liquid);
}

/// The refusals carry through; the sour warning carries through; a feed without water is the rigorous result with
/// the no-water note; the rigorous mode is `flash_ph`.
#[test]
fn refusals_notes_and_modes() {
    let fo = FlashOptions::default();
    for other in ["Methanol", "Sulfur dioxide"] {
        let pkg = package(&["Methane", other, "Water"]);
        let z = [0.8, 0.1, 0.1];
        let refused = |e: Result<PtFlash, FlashError>| matches!(e, Err(FlashError::Refused { .. }));
        assert!(refused(flash_ph_water(&pkg, 2e6, -7e4, &z, &eo(), FW).map(|e| e.flash)));
        assert!(refused(
            flash_ps_water(&pkg, 2e6, -100.0, &z, &eo(), FW).map(|e| e.flash)
        ));
        assert!(refused(flash_p_vf_free_water(&pkg, 2e6, 0.5, &z, &fo)));
        assert!(refused(flash_t_vf_free_water(&pkg, 300.0, 0.5, &z, &fo)));
    }
    let pkg = package(&["Methane", "Carbon dioxide", "Hydrogen sulfide", "Water"]);
    let z = [0.7, 0.1, 0.05, 0.15];
    let r = flash_pt_water(&pkg, 313.15, 2e6, &z, &fo, FW).unwrap();
    let (h, _) = flash_energy_of(&pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap();
    let e = flash_ph_water(&pkg, 2e6, h, &z, &eo(), FW).unwrap();
    assert!(e.flash.notes.iter().any(|n| n == SOUR_WARNING));
    let v = flash_p_vf_free_water(&pkg, 2e6, 0.6, &z, &fo).unwrap();
    assert!(v.notes.iter().any(|n| n == SOUR_WARNING));

    let pkg = package(&["Methane", "Propane"]);
    let z = [0.7, 0.3];
    let rig = flash_ph(&pkg, 2e6, -8e4, &z, &eo()).unwrap();
    let fw = flash_ph_water(&pkg, 2e6, -8e4, &z, &eo(), FW).unwrap();
    assert_eq!(fw.flash.notes[0], NO_WATER_NOTE);
    assert_eq!(fw.flash.t, rig.flash.t);
    let v = flash_p_vf_free_water(&pkg, 2e6, 0.5, &z, &fo).unwrap();
    assert_eq!(v.notes[0], NO_WATER_NOTE);

    let pkg = package(&["Methane", "Water"]);
    let z = [0.9, 0.1];
    let a = flash_ph(&pkg, 2e6, -7e4, &z, &eo()).unwrap();
    let b = flash_ph_water(&pkg, 2e6, -7e4, &z, &eo(), WaterHandling::Rigorous).unwrap();
    assert_eq!(a, b);
}

/// Task M4-12 (D117): just inside the water dew point (methane, 1 % water, 290 K; the free-water dew pressure is
/// 192576.19 Pa) plain successive substitution stopped in a two-cycle of 1.8e-9 in ln x_w, above its tolerance (Q's
/// minimisation ends where its decrease is below the rounding of Q). The state the vapour-fraction flash met and the
/// rounded one converge, with the aqueous phase, the balance, pure liquid water's fugacity in the gas, and the
/// fugacity residual below the solver's tolerance.
#[test]
fn m4_12_just_inside_water_dew_point() {
    let pkg = package(&["Methane", "Water"]);
    let z = [0.99, 0.01];
    let o = FlashOptions::default();
    for p in [192_585.411_086_043_34, 192_585.41] {
        let r = flash_pt_water(&pkg, 290.0, p, &z, &o, FW).unwrap();
        let d = &r.diagnostics;
        println!(
            "{p} Pa: ss {} dem {} newton {}, residual {:.1e}",
            d.ss_iterations, d.dem_extrapolations, d.newton_iterations, d.residual
        );
        assert_eq!(r.phases.len(), 2);
        let aq = r.free_water.expect("aqueous phase");
        assert!(
            r.phases[aq].fraction > 4e-7 && r.phases[aq].fraction < 5e-7,
            "{}",
            r.phases[aq].fraction
        );
        assert!(balance(&r, &z) < 1e-12, "balance {:e}", balance(&r, &z));
        let pure =
            fs_thermo::ThermoModel::eval(&pkg.eos, 290.0, p, &[0.0, 1.0], fs_thermo::RootChoice::Liquid).unwrap();
        let gas = &r.phases[1 - aq];
        let gap = (fs_numerics::math::ln(gas.x[1]) + gas.eval.ln_phi[1] - pure.ln_phi[1]).abs();
        assert!(gap < 1e-11, "ln f_w gap {gap:e}");
        assert!(d.residual < 0.1 * o.tol, "{:e}", d.residual);
    }
}
