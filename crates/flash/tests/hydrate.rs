//! Hydrate formation, sI and sII (task M4-4; THERMO-DESIGN 9 "Hydrate design"; D97, D98, D99).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::print_stdout)]

use fs_components::{ComponentSet, Database};
use fs_flash::{
    FREE_WATER_NOTE, FREE_WATER_PRESENT_NOTE, FlashError, HydrateOptions, MSR88_RANGE_NOTE, MSR88_SI, MSR88_SII,
    QUADRUPLE_NOTE, SH_WARNING, SOUR_WARNING, Structure, StructureProps, WaterHandling, WaterReference, hydrate_p,
    hydrate_t,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, WaterKij, database_kij_with};

const RIG: WaterHandling = WaterHandling::Rigorous;
const FW: WaterHandling = WaterHandling::FreeWater;
const T0: f64 = 273.15;
const R: f64 = 8.314_462_618;

const GAS_A: &[(&str, f64)] = &[
    ("Nitrogen", 0.01),
    ("Carbon dioxide", 0.02),
    ("Methane", 0.88),
    ("Ethane", 0.06),
    ("Propane", 0.03),
];

/// PR with the database constants and k_ij (D90 water pairs); water last. Returns the dry composition too.
fn package(gas: &[(&str, f64)]) -> (CubicPackage, Vec<f64>) {
    let mut names: Vec<&str> = gas.iter().map(|g| g.0).collect();
    names.push("Water");
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let base = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let kij = database_kij_with(&set, HydrocarbonKij::default(), WaterKij::Engine)
        .unwrap()
        .matrix;
    let config = EosConfig {
        kij,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).unwrap();
    let mut dry: Vec<f64> = gas.iter().map(|g| g.1).collect();
    dry.push(0.0);
    (CubicPackage::new(set, eos, Basis::default()), dry)
}

/// D98: at 0 C the liquid and ice references differ by the volume term alone; with the footnote's dmu0(ice) = 0
/// they differ by dmu0 / (R T0) as well, so the same test fails.
#[test]
fn branches_meet_at_0c() {
    for props in [MSR88_SI, MSR88_SII] {
        let misprint = StructureProps { dmu0_ice: 0.0, ..props };
        for p in [0.0, 1e6, 1e7] {
            let dv = (props.dv_liq - props.dv_ice) * p / (R * T0);
            let step = |x: &StructureProps| {
                x.delta_mu_rt(WaterReference::Liquid, T0, p) - x.delta_mu_rt(WaterReference::Ice, T0, p) - dv
            };
            assert!(step(&props).abs() < 1e-12);
            assert!(step(&misprint).abs() > 0.3, "the misprinted set must fail");
        }
    }
}

/// Formation T at P and P at T are inverse; the result is on the line (1e-9 in RT); methane forms sI.
#[test]
fn methane_round_trip_and_identity() {
    let o = HydrateOptions::default();
    let (pkg, dry) = package(&[("Methane", 1.0)]);
    for h in [FW, RIG] {
        for t in [265.0, 275.0, 285.0] {
            let r = hydrate_p(&pkg, t, &dry, h, &o).unwrap();
            assert_eq!(r.structure, Structure::SI);
            assert_eq!(r.water_reference, WaterReference::at(t));
            assert!(r.residual.abs() < 1e-9);
            assert_eq!(r.notes[0], FREE_WATER_PRESENT_NOTE);
            let back = hydrate_t(&pkg, r.p, &dry, h, &o).unwrap();
            assert!((back.t - t).abs() < 1e-7, "{} {t}", back.t);
            let occ = &r.occupancies[0];
            assert!(occ.small > 0.0 && occ.large > occ.small && occ.large < 1.0);
        }
    }
}

/// Free-water mode: a_w = 1 and the free-water note; rigorous: ln a_w < 0 above 0 C, 0 against ice.
#[test]
fn water_side() {
    let o = HydrateOptions::default();
    let (pkg, dry) = package(GAS_A);
    let f = hydrate_p(&pkg, 280.0, &dry, FW, &o).unwrap();
    assert!(f.ln_a_w == 0.0);
    assert!(f.notes.iter().any(|n| n == FREE_WATER_NOTE));
    assert!(f.notes.iter().any(|n| n == SOUR_WARNING), "CO2 in gas a: {:?}", f.notes);
    let r = hydrate_p(&pkg, 280.0, &dry, RIG, &o).unwrap();
    assert!(r.ln_a_w < 0.0);
    assert!(r.p >= f.p);
    let i = hydrate_p(&pkg, 265.0, &dry, RIG, &o).unwrap();
    assert_eq!(i.water_reference, WaterReference::Ice);
    assert!(i.ln_a_w == 0.0);
    // Propane makes gas a an sII former (as HYSYS R13 reports).
    assert_eq!(r.structure, Structure::SII);
    assert_eq!(r.other.unwrap().0, Structure::SI);
    assert!(r.other.unwrap().1 > r.p);
}

/// Inhibitors refused (I1, D97); no former refused; sH former warned (D99).
#[test]
fn refusals_and_warnings() {
    let o = HydrateOptions::default();
    let (pkg, dry) = package(&[("Methane", 0.9), ("Methanol", 0.1)]);
    let e = hydrate_t(&pkg, 5e6, &dry, RIG, &o).unwrap_err();
    assert!(matches!(&e, FlashError::Refused { reason } if reason.contains("Methanol") && reason.contains("M4-7")));
    let (pkg, dry) = package(&[("N-hexane", 1.0)]);
    assert!(matches!(
        hydrate_t(&pkg, 5e6, &dry, FW, &o),
        Err(FlashError::Refused { .. })
    ));
    let (pkg, dry) = package(&[("Methane", 0.95), ("Isopentane", 0.05)]);
    let r = hydrate_t(&pkg, 5e6, &dry, FW, &o).unwrap();
    assert!(r.notes.iter().any(|n| n == SH_WARNING));
    assert_eq!(r.occupancies.len(), 1, "isopentane is a non-former");
    // Neopentane forms sH with methane (Sloan and Koh p. 423, Tohidi et al. 1997a; owner's ruling, D130).
    let (pkg, dry) = package(&[("Methane", 0.95), ("Neopentane", 0.05)]);
    let r = hydrate_t(&pkg, 5e6, &dry, FW, &o).unwrap();
    assert!(r.notes.iter().any(|n| n == SH_WARNING));
}

/// The formation T at the quadruple point carries its note; otherwise not.
#[test]
fn quadruple_note_only_at_0c() {
    let o = HydrateOptions::default();
    let (pkg, dry) = package(&[("Methane", 1.0)]);
    // Between the ice branch's and the liquid branch's formation pressures at 0 C the hydrate is stable against ice
    // just below 0 C but not against liquid water at 0 C.
    let p_ice = hydrate_p(&pkg, T0.next_down(), &dry, FW, &o).unwrap().p;
    let p_liq = hydrate_p(&pkg, T0, &dry, FW, &o).unwrap().p;
    assert!(p_ice < p_liq);
    let r = hydrate_t(&pkg, 0.5 * (p_ice + p_liq), &dry, FW, &o).unwrap();
    assert!(r.t == T0 && r.notes.iter().any(|n| n == QUADRUPLE_NOTE));
    for p in [0.9 * p_ice, 1.1 * p_liq] {
        let r = hydrate_t(&pkg, p, &dry, FW, &o).unwrap();
        assert!(r.t != T0 && !r.notes.iter().any(|n| n == QUADRUPLE_NOTE));
    }
}

/// D128: a result outside [MSR88]'s fitted range (250 to 305 K, 0 to 500 atm) carries the range note; inside, not.
#[test]
fn msr88_range_note() {
    let o = HydrateOptions::default();
    let (pkg, dry) = package(&[("Methane", 1.0)]);
    let inside = hydrate_p(&pkg, 280.0, &dry, FW, &o).unwrap();
    assert!(!inside.notes.iter().any(|n| n == MSR88_RANGE_NOTE));
    let cold = hydrate_p(&pkg, 240.0, &dry, FW, &o).unwrap();
    assert!(cold.notes.iter().any(|n| n == MSR88_RANGE_NOTE));
}
