//! The three-phase PT flash (task M4-1; THERMO-DESIGN 9; VALIDATION V030).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::print_stdout)]

use fs_components::{ComponentSet, Database};
use fs_flash::{
    EnergyFlashOptions, EnergySpec, FlashOptions, PtFlash, Route, VolumeFlashOptions, flash_energy_of,
    flash_internal_energy_of, flash_ph, flash_ps, flash_pt, flash_tv, flash_uv, flash_volume_of, tm,
};
use fs_numerics::math;
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, WaterKij, database_kij_with};

/// PR for the named compounds with the database constants and the default k_ij (D90).
fn package(names: &[&str]) -> CubicPackage {
    let set = ComponentSet::from_names(Database::builtin(), names).unwrap();
    let base = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let table = database_kij_with(&set, HydrocarbonKij::default(), WaterKij::Engine).unwrap();
    let config = EosConfig {
        kij: table.matrix,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).unwrap();
    CubicPackage::new(set, eos, Basis::default())
}

/// Component balance (largest absolute error against the feed) and fugacity residual (largest |ln f_i^k - ln
/// f_i^0| over the phases) of a result.
fn identities(r: &PtFlash, z: &[f64]) -> (f64, f64) {
    let mut bal = 0.0_f64;
    for (i, zi) in z.iter().enumerate() {
        let s: f64 = r.phases.iter().map(|ph| ph.fraction * ph.x[i]).sum();
        bal = bal.max((s - zi).abs());
    }
    let mut res = 0.0_f64;
    let f = |k: usize, i: usize| math::ln(r.phases[k].x[i]) + r.phases[k].eval.ln_phi[i];
    for k in 1..r.phases.len() {
        for (i, zi) in z.iter().enumerate() {
            if *zi > 0.0 {
                res = res.max((f(k, i) - f(0, i)).abs());
            }
        }
    }
    (bal, res)
}

/// V030 (benchmark 04): methane 0.5, propane 0.1, n-hexane 0.2, water 0.2 at 313.15 K, 2.0 MPa.
#[test]
fn v030_three_phase_separator() {
    let pkg = package(&["Methane", "Propane", "N-hexane", "Water"]);
    let z = [0.5, 0.1, 0.2, 0.2];
    let r = flash_pt(&pkg.eos, 313.15, 2.0e6, &z, &FlashOptions::default()).unwrap();
    for ph in &r.phases {
        println!("{:?} beta {:.6} Z {:.5} x {:?}", ph.label, ph.fraction, ph.eval.z, ph.x);
    }
    assert_eq!(r.phases.len(), 3, "{r:?}");
    assert_eq!(r.diagnostics.route, Route::Multiphase);
    let (bal, res) = identities(&r, &z);
    assert!(bal < 1e-10, "balance {bal}");
    assert!(res < 1e-9, "fugacity {res}");
    let aqueous = r.phases.iter().map(|ph| ph.x[3]).fold(0.0_f64, f64::max);
    assert!(aqueous >= 0.995, "aqueous water {aqueous}");
    let y_w = r.phases[0].x[3];
    assert!((y_w / 0.00369 - 1.0).abs() < 0.10, "gas water {y_w}");
    println!("vapour fraction {:.5} (DWSIM 0.55824), y_w {y_w:.6}", r.beta);
}

/// SplitMix64 in [0, 1), fixed seed.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((x ^ (x >> 31)) >> 11) as f64 / 9_007_199_254_740_992.0
    }
}

/// The smallest tangent plane distance against phase 0 of `r` over a grid of the ternary composition simplex:
/// a linear grid at steps of 0.01, and near each corner the other two fractions on a log grid 1e-14 to 0.5.
fn min_tpd_on_grid(pkg: &CubicPackage, r: &PtFlash) -> f64 {
    let mut pts: Vec<[f64; 3]> = Vec::new();
    for a in 1..100 {
        for b in 1..(100 - a) {
            let (x0, x1) = (f64::from(a) / 100.0, f64::from(b) / 100.0);
            pts.push([x0, x1, 1.0 - x0 - x1]);
        }
    }
    let logs: Vec<f64> = (0..=40)
        .map(|k| math::pow(10.0, -14.0 + 13.7 * f64::from(k) / 40.0))
        .collect();
    for corner in 0..3 {
        for &u in &logs {
            for &v in &logs {
                if u + v >= 1.0 {
                    continue;
                }
                let mut x = [0.0; 3];
                x[corner] = 1.0 - u - v;
                x[(corner + 1) % 3] = u;
                x[(corner + 2) % 3] = v;
                pts.push(x);
            }
        }
    }
    let reference = &r.phases[0].x;
    pts.iter()
        .map(|w| tm(&pkg.eos, r.t, r.p, reference, w).unwrap())
        .fold(f64::INFINITY, f64::min)
}

/// Brute force on water / methane / n-hexane (THERMO-DESIGN 9, M4-1): no composition of a fine grid of the simplex
/// lies below the tangent plane of the three-phase result, so its Gibbs energy is the global minimum to the grid's
/// resolution. The two-phase flash alone (`max_phases = 2`) leaves points below its tangent plane (the grid sees a
/// missed phase) and has the higher Gibbs energy.
#[test]
fn brute_force_gibbs_water_methane_hexane() {
    let pkg = package(&["Water", "Methane", "N-hexane"]);
    for (t, p, z) in [
        (313.15, 2.0e6, [0.3, 0.4, 0.3]),
        (300.0, 5.0e6, [0.4, 0.3, 0.3]),
        (350.0, 1.0e6, [0.2, 0.5, 0.3]),
    ] {
        let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
        assert_eq!(r.phases.len(), 3, "{t} K {p} Pa: {r:?}");
        let (bal, res) = identities(&r, &z);
        assert!(bal < 1e-10 && res < 1e-9, "{bal} {res}");
        let three = min_tpd_on_grid(&pkg, &r);
        let o2 = FlashOptions {
            max_phases: 2,
            ..FlashOptions::default()
        };
        let r2 = flash_pt(&pkg.eos, t, p, &z, &o2).unwrap();
        let two = min_tpd_on_grid(&pkg, &r2);
        println!(
            "{t} K {p} Pa: three phases dg {:.6e}, min TPD {three:.3e}; two-phase flash alone dg {:.6e}, min TPD \
             {two:.3e}",
            r.diagnostics.dg, r2.diagnostics.dg
        );
        assert!(three > -1e-9, "{t} K {p} Pa: min TPD {three}");
        assert!(
            two < -1e-6,
            "{t} K {p} Pa: the grid must see the two-phase flash's missed phase ({two})"
        );
        assert!(r.diagnostics.dg < r2.diagnostics.dg - 1e-6);
    }
}

/// Random water / hydrocarbon (and N2, CO2, H2S) mixtures, PR with the database k_ij (D90 water pairs): every
/// flash returns a result with the identities (balance 1e-10, equal fugacities 1e-9), a Gibbs energy no higher
/// than the two-phase flash's, and the same bits on a second run. More cases: `NCASES=<n>`.
#[test]
fn random_water_hydrocarbon_mixtures() {
    let pool = [
        "Methane",
        "Ethane",
        "Propane",
        "N-butane",
        "N-pentane",
        "N-hexane",
        "N-heptane",
        "N-decane",
        "Benzene",
        "Toluene",
        "Nitrogen",
        "Carbon dioxide",
        "Hydrogen sulfide",
    ];
    let n: usize = std::env::var("NCASES").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut rng = Rng(20_261_117);
    let mut counts = [0_usize; 4];
    let o2 = FlashOptions {
        max_phases: 2,
        ..FlashOptions::default()
    };
    for case in 0..n {
        let nh = 1 + (rng.next() * 4.0) as usize;
        let mut names: Vec<&str> = vec!["Water"];
        while names.len() < nh + 1 {
            let c = pool[((rng.next() * pool.len() as f64) as usize).min(pool.len() - 1)];
            if !names.contains(&c) {
                names.push(c);
            }
        }
        let pkg = package(&names);
        let water = 0.05 + 0.55 * rng.next();
        let mut z: Vec<f64> = (0..names.len())
            .map(|i| if i == 0 { 0.0 } else { 0.05 + rng.next() })
            .collect();
        let s: f64 = z.iter().sum();
        z.iter_mut().for_each(|v| *v *= (1.0 - water) / s);
        z[0] = water;
        let t = 275.0 + 175.0 * rng.next();
        let p = 1e5 * math::pow(200.0, rng.next());
        let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default())
            .unwrap_or_else(|e| panic!("case {case} {names:?} {t} K {p} Pa: {e}"));
        counts[r.phases.len()] += 1;
        let (bal, res) = identities(&r, &z);
        assert!(bal < 1e-10, "case {case} {names:?} {t} K {p} Pa: balance {bal}");
        assert!(res < 1e-9, "case {case} {names:?} {t} K {p} Pa: fugacity {res}");
        let r2 = flash_pt(&pkg.eos, t, p, &z, &o2).unwrap();
        assert!(
            r.diagnostics.dg <= r2.diagnostics.dg + 1e-12,
            "case {case} {names:?} {t} K {p} Pa: dg {} against the two-phase flash's {}",
            r.diagnostics.dg,
            r2.diagnostics.dg
        );
        assert_eq!(r, flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap());
    }
    println!(
        "random: {n} states: {} one-phase, {} two-phase, {} three-phase",
        counts[1], counts[2], counts[3]
    );
    assert!(counts[3] >= n / 10, "{counts:?}");
}

/// PH, PS, TV and UV on three-phase states of the V030 fluid: the PT state's enthalpy, entropy, volume and
/// internal energy give back T (and P) within 1e-8 relative, with three phases (THERMO-DESIGN 8.5, 8.7).
#[test]
fn energy_and_volume_flashes_on_three_phase_states() {
    let pkg = package(&["Methane", "Propane", "N-hexane", "Water"]);
    let z = [0.5, 0.1, 0.2, 0.2];
    let (eo, vo) = (EnergyFlashOptions::default(), VolumeFlashOptions::default());
    for (t, p) in [(313.15, 2.0e6), (290.0, 1.0e6), (330.0, 5.0e6), (300.0, 0.5e6)] {
        let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).unwrap();
        assert_eq!(r.phases.len(), 3, "{t} K {p} Pa");
        let (h, _) = flash_energy_of(&pkg, &r, EnergySpec::Enthalpy(0.0)).unwrap();
        let (s, _) = flash_energy_of(&pkg, &r, EnergySpec::Entropy(0.0)).unwrap();
        let v = flash_volume_of(&pkg, &r);
        let u = flash_internal_energy_of(&pkg, &r).unwrap();
        let ph = flash_ph(&pkg, p, h, &z, &eo).unwrap();
        let ps = flash_ps(&pkg, p, s, &z, &eo).unwrap();
        let tv = flash_tv(&pkg, t, v, &z, &vo).unwrap();
        let uv = flash_uv(&pkg, u, v, &z, &vo).unwrap();
        let worst = [
            (ph.flash.t / t - 1.0).abs(),
            (ps.flash.t / t - 1.0).abs(),
            (tv.flash.p / p - 1.0).abs(),
            (uv.flash.t / t - 1.0).abs(),
            (uv.flash.p / p - 1.0).abs(),
        ];
        println!(
            "{t} K {p} Pa: PH dT/T {:.1e}, PS {:.1e}, TV dP/P {:.1e}, UV {:.1e} {:.1e}",
            worst[0], worst[1], worst[2], worst[3], worst[4]
        );
        assert!(worst.iter().all(|w| *w < 1e-8), "{t} K {p} Pa: {worst:?}");
        for f in [&ph.flash, &ps.flash, &tv.flash, &uv.flash] {
            assert_eq!(f.phases.len(), 3, "{t} K {p} Pa");
        }
    }
}

/// M4-9 (D109): water / methane / n-eicosane 0.2 / 0.5 / 0.3 at 280 K, 8 MPa. The two-phase Newton's first step put
/// phase II on its liquid root (the aqueous phase), where n-eicosane belongs at about 1e-103; the bound cut on that
/// trace limited every step to about 2 % and the Newton stopped at 50 iterations. Two-phase and three-phase flashes
/// now converge.
#[test]
fn m4_9_water_methane_eicosane() {
    let pkg = package(&["Water", "Methane", "N-eicosane"]);
    let z = [0.2, 0.5, 0.3];
    let two = FlashOptions {
        max_phases: 2,
        ..FlashOptions::default()
    };
    let r2 = flash_pt(&pkg.eos, 280.0, 8e6, &z, &two).unwrap();
    assert_eq!(r2.phases.len(), 2);
    let (bal, res) = identities(&r2, &z);
    assert!(bal < 1e-10 && res < 1e-9, "two-phase: balance {bal}, fugacity {res}");
    let r = flash_pt(&pkg.eos, 280.0, 8e6, &z, &FlashOptions::default()).unwrap();
    assert_eq!(r.phases.len(), 3, "{r:?}");
    let (bal, res) = identities(&r, &z);
    assert!(bal < 1e-10 && res < 1e-9, "three-phase: balance {bal}, fugacity {res}");
    assert!(
        r.diagnostics.dg < r2.diagnostics.dg,
        "{} {}",
        r.diagnostics.dg,
        r2.diagnostics.dg
    );
    let aqueous = r.phases.iter().map(|ph| ph.x[0]).fold(0.0_f64, f64::max);
    assert!(aqueous > 0.9999, "aqueous water {aqueous}");
}
