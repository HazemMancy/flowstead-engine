//! PH and PS flashes (task M3-6, THERMO-DESIGN 8.5): the round trips of VALIDATION V027.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::{ComponentSet, Database};
use fs_flash::{
    EnergyFlashOptions, EnergyRoute, EnergySpec, FlashError, FlashOptions, PtFlash, flash_energy_of, flash_ph,
    flash_ps, flash_pt, pure_saturation,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, PhaseLabel, RootChoice};

fn package(names: &[&str], kij: &[(usize, usize, f64)]) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let consts = set
        .iter()
        .map(|c| CubicConstants {
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            water: false,
        })
        .collect();
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, names.len());
    for &(i, j, k) in kij {
        cfg.kij.set(i, j, k, 0.0, 0.0).unwrap();
    }
    let eos = CubicEos::new(consts, cfg).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

fn vapour_fraction(r: &PtFlash) -> f64 {
    r.phases
        .iter()
        .filter(|ph| ph.label == PhaseLabel::Vapour)
        .map(|ph| ph.fraction)
        .sum()
}

/// Round trip at one state; returns (dT, d vapour fraction) of the worse of PH and PS.
fn round_trip(pkg: &CubicPackage, t: f64, p: f64, z: &[f64]) -> (f64, f64) {
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    let beta = vapour_fraction(&r);
    let (h, _) = flash_energy_of(pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap();
    let (s, _) = flash_energy_of(pkg, &r, EnergySpec::Entropy(0.0)).unwrap();
    let o = EnergyFlashOptions::default();
    let mut worst = (0.0_f64, 0.0_f64);
    for e in [flash_ph(pkg, p, h, z, &o), flash_ps(pkg, p, s, z, &o)] {
        let e = e.unwrap_or_else(|err| panic!("{t} K, {p} Pa: {err}"));
        worst.0 = worst.0.max((e.flash.t - t).abs());
        worst.1 = worst.1.max((vapour_fraction(&e.flash) - beta).abs());
    }
    worst
}

/// V027: the fluids of V023, V025 and the lean gas of V018, on grids over vapour, liquid and two-phase states:
/// the temperature back within 1e-6 K, the vapour fraction within 1e-8.
#[test]
fn v027_round_trips() {
    let cases: [(&str, CubicPackage, Vec<f64>); 3] = [
        (
            "V023 C1/C2/C3",
            package(&["Methane", "Ethane", "Propane"], &[]),
            vec![0.8, 0.15, 0.05],
        ),
        (
            "V025 C1/nC4",
            package(&["Methane", "N-butane"], &[(0, 1, 0.0133)]),
            vec![0.5, 0.5],
        ),
        (
            "V018 lean gas",
            package(&["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane"], &[]),
            vec![0.01, 0.02, 0.88, 0.06, 0.03],
        ),
    ];
    for (name, pkg, z) in &cases {
        let (mut worst_t, mut worst_b, mut two, mut n) = (0.0_f64, 0.0_f64, 0, 0);
        for t in [120.0, 160.0, 200.0, 233.15, 260.0, 300.0, 350.0, 420.0, 500.0] {
            for p in [1e5, 1e6, 3e6, 7e6, 1.2e7] {
                let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
                two += usize::from(r.phases.len() == 2);
                let (dt, db) = round_trip(pkg, t, p, z);
                assert!(dt < 1e-6 && db < 1e-8, "{name} {t} K {p} Pa: dT {dt:e}, d beta {db:e}");
                (worst_t, worst_b) = (worst_t.max(dt), worst_b.max(db));
                n += 1;
            }
        }
        println!("{name}: {n} states ({two} two-phase), worst dT {worst_t:.2e} K, d beta {worst_b:.2e}");
        assert!(two > 0, "{name}: the grid has no two-phase state");
    }
}

/// V027, the pure-fluid jump: propane at P_sat(300 K) with h (and s) at vapour fractions 0, 0.25, 0.5, 0.75, 1:
/// 300 K and the vapour fraction back within 1e-8.
#[test]
fn v027_pure_propane_jump() {
    let pkg = package(&["Propane"], &[]);
    let psat = pure_saturation(&pkg.eos, 300.0, 0).unwrap().unwrap().p;
    let side = |root, label| pkg.phase_props_as(300.0, psat, &[1.0], root, label).unwrap();
    let (l, v) = (
        side(RootChoice::Liquid, PhaseLabel::Liquid),
        side(RootChoice::Vapour, PhaseLabel::Vapour),
    );
    let o = EnergyFlashOptions::default();
    for beta in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let h = l.h + beta * (v.h - l.h);
        let s = l.s + beta * (v.s - l.s);
        for (what, e) in [
            ("PH", flash_ph(&pkg, psat, h, &[1.0], &o)),
            ("PS", flash_ps(&pkg, psat, s, &[1.0], &o)),
        ] {
            let e = e.unwrap();
            let b = vapour_fraction(&e.flash);
            println!(
                "{what} beta {beta}: T {:.9} K, beta {b:.10}, route {:?}",
                e.flash.t, e.route
            );
            assert!((e.flash.t - 300.0).abs() < 1e-6, "{what} {beta}: {}", e.flash.t);
            assert!((b - beta).abs() < 1e-8, "{what} {beta}: {b}");
            if beta > 0.0 && beta < 1.0 {
                assert_eq!(e.route, EnergyRoute::VapourFraction);
            }
        }
    }
}

/// An enthalpy no state between 20 K and 3000 K has: a typed error with the reason.
#[test]
fn unreachable_enthalpy() {
    let pkg = package(&["Methane"], &[]);
    let o = EnergyFlashOptions::default();
    match flash_ph(&pkg, 1e6, 1e9, &[1.0], &o) {
        Err(FlashError::SpecNotReachable { reason, .. }) => assert!(reason.contains("3000"), "{reason}"),
        r => panic!("{r:?}"),
    }
    assert!(matches!(
        flash_ph(&pkg, -1.0, 0.0, &[1.0], &o),
        Err(FlashError::InvalidInput { .. })
    ));
}

/// The same request gives the same result (determinism, D3).
#[test]
fn deterministic() {
    let pkg = package(&["Methane", "Ethane", "Propane"], &[]);
    let z = [0.8, 0.15, 0.05];
    let r = flash_pt(&pkg.eos, 233.15, 3e6, &z, &FlashOptions::default()).unwrap();
    let (h, _) = flash_energy_of(&pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap();
    let o = EnergyFlashOptions::default();
    assert_eq!(
        flash_ph(&pkg, 3e6, h, &z, &o).unwrap(),
        flash_ph(&pkg, 3e6, h, &z, &o).unwrap()
    );
}

/// THERMO-DESIGN 1.2 and the owner's ruling on D71: with the default water alpha (switch at Tr = 0.85, 550.03 K)
/// a water phase's enthalpy and entropy jump down at the switch, so a value inside the jump has two states. Liquid
/// at 20 MPa and vapour at 1 MPa, PH and PS: the primary state is below the switch, the alternative above, both
/// have the specified value, the note names the switch and both temperatures, and the result repeats bit for bit.
#[test]
fn water_alpha_jump() {
    let set = ComponentSet::from_names(Database::builtin(), &["Water"]).unwrap();
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, 1);
    cfg.water_alpha = fs_thermo::WaterAlpha::PR1980;
    let w = set.get(0).unwrap();
    let eos = CubicEos::new(
        vec![CubicConstants {
            tc: w.tc.value,
            pc: w.pc.value,
            omega: w.omega.value,
            water: true,
        }],
        cfg,
    )
    .unwrap();
    let tsw = 0.85 * w.tc.value;
    let pkg = CubicPackage::new(set, eos, Basis::default());
    let o = EnergyFlashOptions::default();
    for (p, root) in [(2.0e7, RootChoice::Liquid), (1.0e6, RootChoice::Vapour)] {
        let at = |t: f64| pkg.phase_props(t, p, &[1.0], root).unwrap();
        let (b, a) = (at(tsw * (1.0 - 1e-12)), at(tsw * (1.0 + 1e-12)));
        for entropy in [false, true] {
            let (vb, va) = if entropy { (b.s, a.s) } else { (b.h, a.h) };
            assert!(va < vb, "the jump is downward");
            let spec = va + 0.5 * (vb - va);
            let run = || {
                if entropy {
                    flash_ps(&pkg, p, spec, &[1.0], &o).unwrap()
                } else {
                    flash_ph(&pkg, p, spec, &[1.0], &o).unwrap()
                }
            };
            let e = run();
            let alt = e.alternative.as_ref().expect("the other state is kept");
            println!(
                "{p:e} Pa {}: gap {:.6e}; primary {:.6} K, alternative {:.6} K",
                if entropy { "S" } else { "H" },
                vb - va,
                e.flash.t,
                alt.t
            );
            assert!(e.flash.t < tsw && alt.t > tsw, "{} {}", e.flash.t, alt.t);
            let tol = 1e-7 * spec.abs().max(1.0);
            assert!((e.value - spec).abs() < tol && (alt.value - spec).abs() < tol);
            // Each state is a solution: the property at it, recomputed, is the specification.
            let back = flash_energy_of(
                &pkg,
                &alt.flash,
                if entropy {
                    EnergySpec::Entropy(0.0)
                } else {
                    EnergySpec::Enthalpy(0.0)
                },
            )
            .unwrap()
            .0;
            assert!((back - spec).abs() < tol);
            let expected_vf = if root == RootChoice::Vapour { 1.0 } else { 0.0 };
            assert_eq!(vapour_fraction(&e.flash), expected_vf);
            assert_eq!(alt.vapour_fraction, expected_vf);
            let note = e
                .flash
                .notes
                .iter()
                .find(|n| n.contains("water alpha switch"))
                .expect("note");
            assert!(
                note.contains("550.03") && note.contains(&format!("{:.6} K", alt.t)),
                "{note}"
            );
            assert_eq!(run(), e, "bit for bit");
        }
    }
    // Away from the jump: no alternative, no note, the round trip exact.
    let h = |t: f64| pkg.phase_props(t, 2.0e7, &[1.0], RootChoice::Liquid).unwrap().h;
    let e = flash_ph(&pkg, 2.0e7, h(500.0), &[1.0], &o).unwrap();
    assert!((e.flash.t - 500.0).abs() < 1e-6 && e.alternative.is_none());
    assert!(!e.flash.notes.iter().any(|n| n.contains("water alpha")));
}

/// D81: a PH or PS flash with an incomplete compound (sulfolane, no ideal-gas Cp) is refused before any iteration, with
/// a message naming the compound and the missing property. Its TP flash is still allowed.
#[test]
fn incomplete_compound_refused_by_ph_and_ps() {
    let pkg = package(&["Water", "Sulfolane"], &[]);
    let z = [0.9, 0.1];
    let o = EnergyFlashOptions::default();
    for r in [
        flash_ph(&pkg, 1.0e5, -2.5e5, &z, &o),
        flash_ps(&pkg, 1.0e5, -50.0, &z, &o),
    ] {
        let e = r.unwrap_err();
        assert_eq!(
            e,
            FlashError::IncompleteCompound {
                compound: "Sulfolane".into(),
                property: "ideal-gas heat capacity"
            }
        );
        let text = e.to_string();
        assert!(
            text.starts_with("Sulfolane has no ideal-gas heat capacity in the database (incomplete compound"),
            "{text}"
        );
    }
    assert!(flash_pt(&pkg.eos, 350.0, 1.0e5, &z, &FlashOptions::default()).is_ok());
    // A zero fraction of the incomplete compound is not refused by the tier check.
    let r = flash_ph(&pkg, 1.0e5, -2.5e5, &[1.0, 0.0], &o);
    assert!(!matches!(r, Err(FlashError::IncompleteCompound { .. })), "{r:?}");
}
