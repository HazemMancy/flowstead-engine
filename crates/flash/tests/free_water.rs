//! Free-water mode of the PT flash (task M4-2; THERMO-DESIGN 9 "Free-water mode"; D93, D99 ruling 1).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::print_stdout)]

use fs_components::{ComponentSet, Database};
use fs_flash::{
    FREE_WATER_NOTE, FlashError, FlashOptions, PtFlash, Route, SOUR_WARNING, WaterHandling, flash_pt, flash_pt_water,
};
use fs_numerics::math;
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, WaterKij, database_kij_with};

/// PR for the named compounds with the database constants and the default k_ij (D90); with `kw`, every
/// water-hydrocarbon pair's k_ij replaced by that constant (water-non-hydrocarbon pairs keep theirs).
fn package(names: &[&str], kw: Option<f64>) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let base = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let mut kij = database_kij_with(&set, HydrocarbonKij::default(), WaterKij::Engine)
        .unwrap()
        .matrix;
    if let Some(k) = kw {
        let w = (0..set.len()).find(|&i| base.constants(i).water).unwrap();
        for (j, c) in set.iter().enumerate() {
            let hydrocarbon = c
                .formula
                .chars()
                .all(|ch| ch == 'C' || ch == 'H' || ch.is_ascii_digit());
            if j != w && hydrocarbon {
                kij.set(w, j, k, 0.0, 0.0).unwrap();
            }
        }
    }
    let config = EosConfig {
        kij,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

fn opts() -> FlashOptions {
    FlashOptions::default()
}

/// Phases of a result split into (non-aqueous by decreasing v / b, aqueous), the aqueous one by water above 0.5.
fn split(r: &PtFlash, w: usize) -> (Vec<usize>, Option<usize>) {
    let mut eos: Vec<usize> = (0..r.phases.len()).filter(|&k| r.phases[k].x[w] <= 0.5).collect();
    eos.sort_by(|&a, &b| r.phases[b].eval.z.total_cmp(&r.phases[a].eval.z));
    let aq = (0..r.phases.len()).find(|&k| r.phases[k].x[w] > 0.5);
    (eos, aq)
}

/// Component balance of a result, largest absolute error.
fn balance(r: &PtFlash, z: &[f64]) -> f64 {
    z.iter()
        .enumerate()
        .map(|(i, zi)| (r.phases.iter().map(|ph| ph.fraction * ph.x[i]).sum::<f64>() - zi).abs())
        .fold(0.0, f64::max)
}

/// Largest |ln f_w(phase) - ln f_w*| over the non-aqueous phases, with f_w* of pure liquid water.
fn water_identity(pkg: &CubicPackage, r: &PtFlash, w: usize) -> f64 {
    let mut xw = vec![0.0; pkg.set.len()];
    xw[w] = 1.0;
    let pure = fs_thermo::ThermoModel::eval(&pkg.eos, r.t, r.p, &xw, fs_thermo::RootChoice::Liquid).unwrap();
    let (eos, _) = split(r, w);
    eos.iter()
        .map(|&k| (math::ln(r.phases[k].x[w]) + r.phases[k].eval.ln_phi[w] - pure.ln_phi[w]).abs())
        .fold(0.0, f64::max)
}

/// THERMO-DESIGN 9: the limit of zero hydrocarbon solubility in water. Along the k_ij sequence, every gap between the
/// modes (water contents of the non-aqueous phases relative, phase amounts absolute) is below 10 s, s the rigorous
/// aqueous phase's non-water fraction, and below 1e-8 once s < 1e-9. At every state the free-water water fugacity of
/// the non-aqueous phases equals pure liquid water's within 1e-10 in ln f.
#[test]
fn limit_of_zero_solubility() {
    let systems: [(&[&str], &[f64], f64, f64); 4] = [
        (&["Methane", "Water"], &[0.9, 0.1], 313.15, 5.0e6),
        (&["Methane", "Water"], &[0.5, 0.5], 288.15, 0.2e6),
        (&["Methane", "Water"], &[0.7, 0.3], 373.15, 10.0e6),
        (&["Methane", "N-hexane", "Water"], &[0.6, 0.2, 0.2], 313.15, 2.0e6),
    ];
    let mut s_min = f64::INFINITY;
    for (names, z, t, p) in systems {
        let w = names.iter().position(|n| *n == "Water").unwrap();
        for kw in [None, Some(0.7), Some(0.8), Some(0.9), Some(0.95), Some(0.99)] {
            let pkg = package(names, kw);
            let rig = flash_pt(&pkg.eos, t, p, z, &opts()).unwrap();
            let fw = flash_pt_water(&pkg, t, p, z, &opts(), WaterHandling::FreeWater).unwrap();
            assert_eq!(fw.diagnostics.route, Route::FreeWater);
            assert!(fw.notes.iter().any(|n| n == FREE_WATER_NOTE), "{:?}", fw.notes);
            assert!(balance(&fw, z) < 1e-10, "balance {}", balance(&fw, z));
            let ident = water_identity(&pkg, &fw, w);
            assert!(ident < 1e-10, "{names:?} k {kw:?}: ln f_w gap {ident:e}");

            let (re, ra) = split(&rig, w);
            let (fe, fa) = split(&fw, w);
            let ra = ra.expect("rigorous aqueous phase");
            let fa = fa.expect("free-water aqueous phase");
            assert_eq!(fw.free_water, Some(fa));
            assert_eq!(re.len(), fe.len(), "{names:?} k {kw:?}: phase counts\n{rig:?}\n{fw:?}");
            let s = 1.0 - rig.phases[ra].x[w];
            s_min = s_min.min(s);
            let mut gap = (rig.phases[ra].fraction - fw.phases[fa].fraction).abs();
            for (&a, &b) in re.iter().zip(&fe) {
                gap = gap.max((rig.phases[a].fraction - fw.phases[b].fraction).abs());
                gap = gap.max((fw.phases[b].x[w] / rig.phases[a].x[w] - 1.0).abs());
            }
            let d = &fw.diagnostics;
            println!(
                "{names:?} {t} K {p} Pa k {kw:?}: s {s:.3e}, largest gap {gap:.3e}, ln f_w {ident:.1e}, ss {} dem {} newton {}",
                d.ss_iterations, d.dem_extrapolations, d.newton_iterations
            );
            assert!(
                gap < 10.0 * s,
                "{names:?} k {kw:?}: gap {gap:e} against 10 s = {:e}",
                10.0 * s
            );
            if s < 1e-9 {
                assert!(gap < 1e-8, "{names:?} k {kw:?}: gap {gap:e} with s {s:e}");
            }
        }
    }
    println!("smallest s {s_min:.3e}");
    assert!(s_min < 1e-9, "the 1e-8 clause was not reached: smallest s {s_min:e}");
}

/// D93: refused with a hydrophilic compound, with the reason and the pointer to the rigorous flash.
#[test]
fn hydrophilic_refused() {
    for other in ["Methanol", "Ethanol", "Ammonia", "Propylene glycol"] {
        let pkg = package(&["Methane", other, "Water"], None);
        let e = flash_pt_water(
            &pkg,
            313.15,
            2.0e6,
            &[0.8, 0.05, 0.15],
            &opts(),
            WaterHandling::FreeWater,
        )
        .unwrap_err();
        let FlashError::Refused { reason } = e else {
            panic!("{other}: {e:?}");
        };
        assert!(reason.contains(other) && reason.contains("hydrophilic"), "{reason}");
        assert!(reason.contains("rigorous flash"), "{reason}");
    }
    // Absent from the feed: not refused.
    let pkg = package(&["Methane", "Methanol", "Water"], None);
    flash_pt_water(
        &pkg,
        313.15,
        2.0e6,
        &[0.85, 0.0, 0.15],
        &opts(),
        WaterHandling::FreeWater,
    )
    .unwrap();
}

/// D99 ruling 1: SO2 refused, with its reason.
#[test]
fn sulfur_dioxide_refused() {
    let pkg = package(&["Methane", "Sulfur dioxide", "Water"], None);
    let e = flash_pt_water(
        &pkg,
        313.15,
        2.0e6,
        &[0.8, 0.05, 0.15],
        &opts(),
        WaterHandling::FreeWater,
    )
    .unwrap_err();
    let FlashError::Refused { reason } = e else {
        panic!("{e:?}");
    };
    assert!(reason.contains("SO2 dissolves in and reacts with water"), "{reason}");
}

/// D93: no liquid water at (T, P) is a refusal, never a fallback: above water's Tc, and below its saturation pressure.
#[test]
fn no_liquid_water_refused() {
    let pkg = package(&["Methane", "Water"], None);
    for (t, p) in [(700.0, 30.0e6), (373.15, 50.0e3)] {
        let e = flash_pt_water(&pkg, t, p, &[0.5, 0.5], &opts(), WaterHandling::FreeWater).unwrap_err();
        let FlashError::Refused { reason } = e else {
            panic!("{t} K {p} Pa: {e:?}");
        };
        assert!(reason.contains("liquid water does not exist"), "{reason}");
    }
}

/// D93: CO2 / H2S warned, not refused; water undersaturated gives no aqueous phase; pure water gives one.
#[test]
fn sour_warning_undersaturated_and_pure_water() {
    let pkg = package(&["Methane", "Carbon dioxide", "Hydrogen sulfide", "Water"], None);
    let r = flash_pt_water(
        &pkg,
        313.15,
        2.0e6,
        &[0.75, 0.1, 0.05, 0.1],
        &opts(),
        WaterHandling::FreeWater,
    )
    .unwrap();
    assert!(r.notes.iter().any(|n| n == SOUR_WARNING), "{:?}", r.notes);
    assert!(r.free_water.is_some());

    let pkg = package(&["Methane", "Water"], None);
    let z = [0.9995, 0.0005];
    let fw = flash_pt_water(&pkg, 313.15, 5.0e6, &z, &opts(), WaterHandling::FreeWater).unwrap();
    assert_eq!(fw.free_water, None, "{fw:?}");
    assert_eq!(fw.phases.len(), 1);
    assert!(fw.notes.iter().any(|n| n == FREE_WATER_NOTE));
    let rig = flash_pt(&pkg.eos, 313.15, 5.0e6, &z, &opts()).unwrap();
    assert_eq!(rig.phases.len(), 1, "{rig:?}");

    let pure = flash_pt_water(&pkg, 313.15, 5.0e6, &[0.0, 1.0], &opts(), WaterHandling::FreeWater).unwrap();
    assert_eq!(pure.free_water, Some(0));
    assert_eq!(pure.phases.len(), 1);

    let rig2 = flash_pt_water(&pkg, 313.15, 5.0e6, &z, &opts(), WaterHandling::Rigorous).unwrap();
    assert_eq!(rig2, rig);
}

/// THERMO-DESIGN 9, reported, not judged: the size of the shortcut with the shipped k_ij for V030's sweet gas and the
/// same with 10 % CO2 and 5 % H2S, at 313.15 K, 2.0 MPa.
#[test]
fn shortcut_size_reported() {
    let cases: [(&str, &[&str], &[f64]); 2] = [
        (
            "sweet (V030)",
            &["Methane", "Propane", "N-hexane", "Water"],
            &[0.5, 0.1, 0.2, 0.2],
        ),
        (
            "sour",
            &[
                "Methane",
                "Propane",
                "N-hexane",
                "Carbon dioxide",
                "Hydrogen sulfide",
                "Water",
            ],
            &[0.35, 0.1, 0.2, 0.1, 0.05, 0.2],
        ),
    ];
    for (name, names, z) in cases {
        let pkg = package(names, None);
        let w = names.len() - 1;
        let rig = flash_pt(&pkg.eos, 313.15, 2.0e6, z, &opts()).unwrap();
        let fw = flash_pt_water(&pkg, 313.15, 2.0e6, z, &opts(), WaterHandling::FreeWater).unwrap();
        let (re, ra) = split(&rig, w);
        let (fe, fa) = split(&fw, w);
        assert_eq!(re.len(), fe.len());
        println!(
            "{name}: rigorous aqueous non-water fraction {:.4e}",
            1.0 - rig.phases[ra.unwrap()].x[w]
        );
        for (&a, &b) in re.iter().zip(&fe) {
            let (xr, xf) = (rig.phases[a].x[w], fw.phases[b].x[w]);
            println!(
                "  phase Z {:.4}: water {xr:.6e} rigorous, {xf:.6e} free water ({:+.3} %); amount {:.6} / {:.6}",
                rig.phases[a].eval.z,
                100.0 * (xf / xr - 1.0),
                rig.phases[a].fraction,
                fw.phases[b].fraction
            );
        }
        println!(
            "  aqueous amount {:.6} rigorous, {:.6} free water",
            rig.phases[ra.unwrap()].fraction,
            fw.phases[fa.unwrap()].fraction
        );
    }
}

/// D118: every converged free-water result has its fugacity residual below the free-water solver's tolerance
/// (0.1 tol). The PT random test's full pool (V041's generator, seed 20261117, 1000 states) with 1 % to 40 % water
/// added, T mapped onto 273.16 to 600 K; refusals (no liquid water) are skipped. Before D118 two states (748 and 814)
/// were reported at 9.07e-11 and 1.72e-11: Q's minimisation stopped at rounding with the same error at every step.
#[test]
fn free_water_residual_random_pool() {
    const POOL: [&str; 18] = [
        "Methane",
        "Ethane",
        "Propane",
        "N-butane",
        "Isobutane",
        "N-pentane",
        "N-hexane",
        "N-heptane",
        "N-octane",
        "N-decane",
        "Ethylene",
        "Propylene",
        "Benzene",
        "Toluene",
        "Cyclohexane",
        "Nitrogen",
        "Carbon dioxide",
        "Hydrogen sulfide",
    ];
    let mut s: u64 = 20_261_117;
    let mut next = || {
        s = s.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = s;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((x ^ (x >> 31)) >> 11) as f64 / 9_007_199_254_740_992.0
    };
    let db = Database::builtin();
    let tm = 216.592;
    let (mut solved, mut worst) = (0, 0.0_f64);
    for case in 0..1000_usize {
        let nc = 2 + (next() * 5.0) as usize;
        let mut names: Vec<&str> = Vec::new();
        while names.len() < nc {
            let c = POOL[((next() * POOL.len() as f64) as usize).min(POOL.len() - 1)];
            if !names.contains(&c) {
                names.push(c);
            }
        }
        let mut z: Vec<f64> = (0..nc).map(|_| 0.02 + next()).collect();
        let sum: f64 = z.iter().sum();
        z.iter_mut().for_each(|x| *x /= sum);
        let t = tm + (600.0 - tm) * next();
        let p = math::pow(10.0, 4.0 + 3.3 * next());
        let yw = 0.01 + 0.39 * ((case * 37 % 100) as f64 / 100.0);
        names.push("Water");
        let set = ComponentSet::from_names(db, &names).unwrap();
        let base = CubicEos::from_set_with(&set, EosFamily::PengRobinson, false).unwrap();
        let kij = fs_thermo::database_kij(&set, HydrocarbonKij::default()).unwrap();
        let config = EosConfig {
            kij: kij.matrix,
            ..base.config().clone()
        };
        let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).unwrap();
        let pkg = CubicPackage::new(set, eos, Basis::default());
        let mut zw: Vec<f64> = z.iter().map(|v| v * (1.0 - yw)).collect();
        zw.push(yw);
        let tw = 273.16 + (t - tm) / (600.0 - tm) * (600.0 - 273.16);
        match flash_pt_water(&pkg, tw, p, &zw, &opts(), WaterHandling::FreeWater) {
            Ok(r) => {
                solved += 1;
                worst = worst.max(r.diagnostics.residual);
                assert!(
                    r.diagnostics.residual < 0.1 * opts().tol,
                    "case {case} {names:?} {tw} K {p} Pa: residual {:e}",
                    r.diagnostics.residual
                );
            }
            Err(FlashError::Refused { .. }) => {}
            Err(e) => panic!("case {case} {names:?} {tw} K {p} Pa: {e}"),
        }
    }
    println!("free-water pool: {solved} solved, worst residual {worst:.2e}");
    assert!(solved > 400, "{solved}");
}
