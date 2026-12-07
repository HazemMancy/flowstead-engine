//! TV and UV flashes (task M3-10, THERMO-DESIGN 8.7): the round trips PT -> TV -> PT and PT -> UV -> PT of
//! VALIDATION V041.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::{ComponentSet, Database};
use fs_flash::{
    FlashError, FlashOptions, PtFlash, VolumeFlashOptions, VolumeRoute, flash_internal_energy_of, flash_pt, flash_tv,
    flash_uv, flash_volume_of, pure_saturation,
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

/// Worst relative T, relative P and absolute vapour-fraction differences of TV and UV back from a PT state.
fn round_trip(pkg: &CubicPackage, t: f64, p: f64, z: &[f64]) -> [f64; 3] {
    let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
    let beta = vapour_fraction(&r);
    let v = flash_volume_of(pkg, &r);
    let u = flash_internal_energy_of(pkg, &r).unwrap();
    let o = VolumeFlashOptions::default();
    let mut worst = [0.0_f64; 3];
    for (what, e) in [("TV", flash_tv(pkg, t, v, z, &o)), ("UV", flash_uv(pkg, u, v, z, &o))] {
        let e = e.unwrap_or_else(|err| panic!("{what} {t} K, {p} Pa: {err}"));
        assert_eq!(e.flash.phases.len(), r.phases.len(), "{what} {t} K {p} Pa: phase count");
        worst[0] = worst[0].max((e.flash.t / t - 1.0).abs());
        worst[1] = worst[1].max((e.flash.p / p - 1.0).abs());
        worst[2] = worst[2].max((vapour_fraction(&e.flash) - beta).abs());
        assert!((e.v / v - 1.0).abs() < 1e-10, "{what}: v {} against {v}", e.v);
        if what == "UV" {
            assert!((e.u.unwrap() - u).abs() < 1e-7 * u.abs().max(1.0), "UV: u");
        }
    }
    worst
}

/// V041: the fluids of V027 (V023, V025, the lean gas of V018) on the same grid of vapour, liquid and two-phase
/// states: T, P back within 1e-8 relative and the vapour fraction within 1e-8.
#[test]
fn v041_round_trips() {
    let cases: [(&str, CubicPackage, Vec<f64>); 4] = [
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
        ("propane", package(&["Propane"], &[]), vec![1.0]),
    ];
    for (name, pkg, z) in &cases {
        let (mut worst, mut two, mut n) = ([0.0_f64; 3], 0, 0);
        for t in [120.0, 160.0, 200.0, 233.15, 260.0, 300.0, 350.0, 420.0, 500.0] {
            for p in [1e5, 1e6, 3e6, 7e6, 1.2e7] {
                let r = flash_pt(&pkg.eos, t, p, z, &FlashOptions::default()).unwrap();
                two += usize::from(r.phases.len() == 2);
                let w = round_trip(pkg, t, p, z);
                assert!(
                    w.iter().all(|d| *d < 1e-8),
                    "{name} {t} K {p} Pa: dT/T {:e}, dP/P {:e}, d beta {:e}",
                    w[0],
                    w[1],
                    w[2]
                );
                for k in 0..3 {
                    worst[k] = worst[k].max(w[k]);
                }
                n += 1;
            }
        }
        println!(
            "{name}: {n} states ({two} two-phase), worst dT/T {:.2e}, dP/P {:.2e}, d beta {:.2e}",
            worst[0], worst[1], worst[2]
        );
        if z.len() > 1 {
            assert!(two > 0, "{name}: the grid has no two-phase state");
        }
    }
}

/// A pure fluid inside its two-phase region: propane at 300 K with V between the saturated volumes. TV returns
/// P_sat(300 K) and the lever-rule vapour fraction; UV returns 300 K and the same state.
#[test]
fn v041_pure_propane_two_phase() {
    let pkg = package(&["Propane"], &[]);
    let sat = pure_saturation(&pkg.eos, 300.0, 0).unwrap().unwrap();
    let side = |root, label| pkg.phase_props_as(300.0, sat.p, &[1.0], root, label).unwrap();
    let (l, g) = (
        side(RootChoice::Liquid, PhaseLabel::Liquid),
        side(RootChoice::Vapour, PhaseLabel::Vapour),
    );
    let o = VolumeFlashOptions::default();
    for beta in [0.0, 0.1, 0.5, 0.9, 1.0] {
        let v = sat.liquid.v + beta * (sat.vapour.v - sat.liquid.v);
        let u = l.u + beta * (g.u - l.u);
        let tv = flash_tv(&pkg, 300.0, v, &[1.0], &o).unwrap();
        assert_eq!(tv.route, VolumeRoute::VapourFraction);
        assert!((tv.flash.p / sat.p - 1.0).abs() < 1e-12, "{beta}: {}", tv.flash.p);
        assert!((vapour_fraction(&tv.flash) - beta).abs() < 1e-12, "{beta}");
        let uv = flash_uv(&pkg, u, v, &[1.0], &o).unwrap();
        println!(
            "beta {beta}: UV T {:.10} K, P {:.4} Pa, beta {:.12}",
            uv.flash.t,
            uv.flash.p,
            vapour_fraction(&uv.flash)
        );
        assert!((uv.flash.t / 300.0 - 1.0).abs() < 1e-8, "{beta}: {}", uv.flash.t);
        assert!((uv.flash.p / sat.p - 1.0).abs() < 1e-8, "{beta}: {}", uv.flash.p);
        assert!((vapour_fraction(&uv.flash) - beta).abs() < 1e-8, "{beta}");
    }
}

/// Ideal-gas limit, an independent reference: methane at 600 K and V = R T / 1 kPa returns P within the second
/// virial correction, |P / P_ig - 1| < 1e-4.
#[test]
fn ideal_gas_limit() {
    let pkg = package(&["Methane"], &[]);
    let r = fs_numerics::consts::R;
    let v = r * 600.0 / 1000.0;
    let e = flash_tv(&pkg, 600.0, v, &[1.0], &VolumeFlashOptions::default()).unwrap();
    assert!((e.flash.p / 1000.0 - 1.0).abs() < 1e-4, "{}", e.flash.p);
}

/// Refusals with the reason: a volume no pressure up to 1e10 Pa reaches, invalid inputs, an incomplete compound
/// (sulfolane) in UV (D81); TV with the incomplete compound is allowed (no energy needed).
#[test]
fn refusals() {
    let pkg = package(&["Propane"], &[]);
    let o = VolumeFlashOptions::default();
    let b = pkg.eos.solve(300.0, 1e10, &[1.0], RootChoice::Liquid).unwrap().v;
    assert!(matches!(
        flash_tv(&pkg, 300.0, 0.5 * b, &[1.0], &o),
        Err(FlashError::SpecNotReachable { .. })
    ));
    assert!(matches!(
        flash_tv(&pkg, -1.0, 1e-3, &[1.0], &o),
        Err(FlashError::InvalidInput { .. })
    ));
    assert!(matches!(
        flash_uv(&pkg, f64::NAN, 1e-3, &[1.0], &o),
        Err(FlashError::InvalidInput { .. })
    ));
    let mea = package(&["Water", "Sulfolane"], &[]);
    let z = [0.9, 0.1];
    assert!(matches!(
        flash_uv(&mea, -2.5e5, 2e-5, &z, &o),
        Err(FlashError::IncompleteCompound { .. })
    ));
    // TV needs no energy data: allowed for sulfolane alone (water / sulfolane at k_ij 0 splits into two liquids,
    // where TV is limited until M4-1, D85).
    let pure = package(&["Sulfolane"], &[]);
    assert!(flash_tv(&pure, 330.0, 1e-3, &[1.0], &o).is_ok());
}

/// V041, random states: the PT random test's pool without CO2 and H2S, from 200 K (D85).
#[test]
fn v041_random_mixtures() {
    random_round_trips(&POOL[..16], 200.0, 20_261_116, 100);
}

/// V041 on the full pool of the PT random test, CO2 and H2S included (D85: vapour-liquid-liquid regions, where the
/// two-phase flash was not single-valued, until the three-phase flash of M4-1). From CO2's triple point (the
/// database's `tm`, 216.592 K; owner's ruling on D100, D101): below it a CO2-rich phase would be solid, which the
/// engine does not model. More states: `NCASES=<n>`.
#[test]
fn v041_random_mixtures_full_pool() {
    let n = std::env::var("NCASES").ok().and_then(|v| v.parse().ok()).unwrap_or(100);
    let co2 = ComponentSet::from_names(Database::builtin(), &["Carbon dioxide"]).unwrap();
    let tm = co2.iter().next().unwrap().tm.as_ref().unwrap().value;
    random_round_trips(&POOL, tm, 20_261_117, n);
}

/// The PT random test's pool (crates/flash/tests/pt.rs); the first 16 leave out CO2 and H2S.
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

/// Random states (SplitMix64 from `seed`): 2 to 6 compounds of `pool`, T from `t_lo` to 600 K, P log-uniform 1e4
/// to 2e7 Pa, PR with the database k_ij; every PT state's TV and UV round trips within 1e-8.
fn random_round_trips(pool: &[&str], t_lo: f64, seed: u64, n: usize) {
    let mut s: u64 = seed;
    let mut next = || {
        s = s.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = s;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((x ^ (x >> 31)) >> 11) as f64 / 9_007_199_254_740_992.0
    };
    let db = Database::builtin();
    let (mut worst, mut two, mut three) = ([0.0_f64; 3], 0, 0);
    for case in 0..n {
        let nc = 2 + (next() * 5.0) as usize;
        let mut names: Vec<&str> = Vec::new();
        while names.len() < nc {
            let c = pool[((next() * pool.len() as f64) as usize).min(pool.len() - 1)];
            if !names.contains(&c) {
                names.push(c);
            }
        }
        let set = ComponentSet::from_names(db, &names).unwrap();
        let mut eos = CubicEos::from_set_with(&set, EosFamily::PengRobinson, false).unwrap();
        let kij = fs_thermo::database_kij(&set, fs_thermo::HydrocarbonKij::default()).unwrap();
        eos = CubicEos::new(
            (0..set.len()).map(|i| eos.constants(i)).collect(),
            EosConfig {
                kij: kij.matrix,
                ..eos.config().clone()
            },
        )
        .unwrap();
        let pkg = CubicPackage::new(set, eos, Basis::default());
        let mut z: Vec<f64> = (0..nc).map(|_| 0.02 + next()).collect();
        let sum: f64 = z.iter().sum();
        z.iter_mut().for_each(|x| *x /= sum);
        let t = t_lo + (600.0 - t_lo) * next();
        let p = fs_numerics::math::pow(10.0, 4.0 + 3.3 * next());
        let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
        two += usize::from(r.phases.len() == 2);
        three += usize::from(r.phases.len() == 3);
        if std::env::var("FS_DBGTV").is_ok() {
            println!("case {case} {names:?} z {z:?} {t} {p} phases {}", r.phases.len());
        }
        let w = round_trip(&pkg, t, p, &z);
        assert!(
            w.iter().all(|d| *d < 1e-8),
            "case {case} {names:?} {t} K {p} Pa: dT/T {:e}, dP/P {:e}, d beta {:e}",
            w[0],
            w[1],
            w[2]
        );
        for k in 0..3 {
            worst[k] = worst[k].max(w[k]);
        }
    }
    println!(
        "random: {n} states ({two} two-phase, {three} three-phase), worst dT/T {:.2e}, dP/P {:.2e}, d beta {:.2e}",
        worst[0], worst[1], worst[2]
    );
    assert!(two > 5, "{two}");
}

/// The same inputs give the same bits (ARCHITECTURE section 8).
#[test]
fn deterministic() {
    let pkg = package(&["Methane", "N-butane"], &[(0, 1, 0.0133)]);
    let z = [0.5, 0.5];
    let r = flash_pt(&pkg.eos, 300.0, 5e6, &z, &FlashOptions::default()).unwrap();
    let (v, u) = (flash_volume_of(&pkg, &r), flash_internal_energy_of(&pkg, &r).unwrap());
    let o = VolumeFlashOptions::default();
    let a = flash_uv(&pkg, u, v, &z, &o).unwrap();
    let b = flash_uv(&pkg, u, v, &z, &o).unwrap();
    assert_eq!(a, b);
    assert_eq!(
        flash_tv(&pkg, 300.0, v, &z, &o).unwrap(),
        flash_tv(&pkg, 300.0, v, &z, &o).unwrap()
    );
}

/// M4-9 (D109): cyclohexane / benzene 0.183 / 0.817, near-azeotropic, from case 729 of the full pool (1000 states,
/// 541.5 K, 19.94 MPa). The UV bracket passes 307.95 K, where this volume is two-phase 2.7e-3 Pa below the bubble
/// point (vapour fraction 2.7e-4). The stability test called the ideal-gas trial trivial on its way to the vapour
/// stationary point (within 0.009 in mole fraction of the feed, tm near 0), so the PT flash returned one liquid
/// there and the vapour-fraction route found its own solution "metastable".
#[test]
fn m4_9_near_azeotrope_uv() {
    let names = ["Cyclohexane", "Benzene"];
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let base = CubicEos::from_set_with(&set, EosFamily::PengRobinson, false).unwrap();
    let kij = fs_thermo::database_kij(&set, fs_thermo::HydrocarbonKij::default()).unwrap();
    let eos = CubicEos::new(
        (0..set.len()).map(|i| base.constants(i)).collect(),
        EosConfig {
            kij: kij.matrix,
            ..base.config().clone()
        },
    )
    .unwrap();
    let pkg = CubicPackage::new(set, eos, Basis::default());
    let z = [0.182_927_815_745_615_65, 0.817_072_184_254_384_4];
    // Just below the bubble point at 307.95 K (20 928.43 Pa): two phases, vapour fraction of order 1e-4.
    let t = 307.952_010_878_396_15;
    let bubble = fs_flash::flash_t_vf(&pkg.eos, t, 0.0, &z, &fs_flash::SaturationOptions::default())
        .unwrap()
        .primary
        .p;
    for d in [1e-8, 1e-7, 1e-6] {
        let r = flash_pt(&pkg.eos, t, bubble * (1.0 - d), &z, &FlashOptions::default()).unwrap();
        assert_eq!(r.phases.len(), 2, "1 - P/Pb = {d:e}");
        assert!(r.beta > 0.0 && r.beta < 1e-2, "beta {}", r.beta);
    }
    let q = fs_flash::flash_t_vf(
        &pkg.eos,
        t,
        2.687_593_992_587_794e-4,
        &z,
        &fs_flash::SaturationOptions::default(),
    )
    .unwrap();
    assert!(
        (q.primary.p / bubble - 1.0) < 0.0 && (q.primary.p / bubble - 1.0) > -1e-6,
        "P {}",
        q.primary.p
    );
    let w = round_trip(&pkg, 541.536_856_567_137_5, 19_941_135.829_017_23, &z);
    assert!(w.iter().all(|d| *d < 1e-8), "{w:?}");
}
