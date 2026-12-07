//! Water dew point, frost point, water content and the envelope's three-phase check (task M4-3; THERMO-DESIGN 9
//! "Water dew point" and 10; D95, D111).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::print_stdout)]

use fs_components::{ComponentSet, Database};
use fs_flash::{
    ContentBasis, EOS_BASIS_NOTE, EnvelopeOptions, FREE_WATER_NOTE, FROST_NOTE, FlashError, HC_LIQUID_NOTE, ISO_13443,
    NORMAL_DIN_1343, SOUR_WARNING, STD_60F, SUBCOOLED_NOTE, WaterDewOptions, WaterHandling, ice_specific_volume,
    lb_per_mmscf, mg_per_nm3, mg_per_sm3, phase_envelope, sublimation_pressure, water_content, water_dew_p,
    water_dew_t,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, WaterKij, database_kij_with};

/// HYSYS R13 gases (HYSYS_REQUESTS R13), dry.
const GAS_A: &[(&str, f64)] = &[
    ("Nitrogen", 0.01),
    ("Carbon dioxide", 0.02),
    ("Methane", 0.88),
    ("Ethane", 0.06),
    ("Propane", 0.03),
];
const GAS_S: &[(&str, f64)] = &[
    ("Nitrogen", 0.01),
    ("Carbon dioxide", 0.10),
    ("Hydrogen sulfide", 0.05),
    ("Methane", 0.762062),
    ("Ethane", 0.051959),
    ("Propane", 0.025979),
];
const GAS_V: &[(&str, f64)] = &[("Methane", 0.625), ("Propane", 0.125), ("N-hexane", 0.25)];

const RIG: WaterHandling = WaterHandling::Rigorous;
const FW: WaterHandling = WaterHandling::FreeWater;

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

fn wet(dry: &[f64], y: f64) -> Vec<f64> {
    let s: f64 = dry.iter().sum();
    let mut z: Vec<f64> = dry.iter().map(|v| v / s * (1.0 - y)).collect();
    *z.last_mut().unwrap() = y;
    z
}

fn opts() -> WaterDewOptions {
    WaterDewOptions::default()
}

/// IAPWS R14-08(2011) Table 3 and R10-06(2009) Table 6 (ICE-NOTES.md), to every printed digit.
#[test]
fn ice_release_values() {
    // p_subl(230 K) = 8.94735e-6 MPa.
    let p = sublimation_pressure(230.0) / 1e6;
    assert!((p - 8.94735e-6).abs() <= 0.5e-11, "p_subl(230 K) {p:e} MPa");
    // v (m3/kg) at (Tt, pt), (273.152519 K, 101325 Pa), (100 K, 100 MPa).
    for (t, pr, v) in [
        (273.16, 611.657, 0.109_085_812_737e-2),
        (273.152_519, 101_325.0, 0.109_084_388_214e-2),
        (100.0, 100e6, 0.106_193_389_260e-2),
    ] {
        let ours = ice_specific_volume(t, pr);
        assert!(
            (ours / v - 1.0).abs() < 5e-12,
            "v_ice({t} K, {pr} Pa) = {ours:e}, release {v:e}"
        );
    }
}

/// The three specifications are inverses of one another: the saturated water content at (T, P) has its dew T at P
/// equal to T and its dew P at T equal to P; below 0 C the same for the content against ice and the frost point.
#[test]
fn specifications_are_consistent() {
    let o = opts();
    for gas in [GAS_A, GAS_S, GAS_V] {
        let (pkg, dry) = package(gas);
        for h in [RIG, FW] {
            for (t, p) in [
                (283.15, 1e6),
                (298.15, 7e6),
                (313.15, 1e7),
                (263.15, 3e6),
                (253.15, 1e6),
            ] {
                let c = water_content(&pkg, t, p, &dry, h, &o).unwrap();
                let z = wet(&dry, c.liquid.y);
                let td = water_dew_t(&pkg, p, &z, h, &o).unwrap();
                assert!((td.dew.t - t).abs() < 1e-6, "{h:?} {t} K {p} Pa: dew T {}", td.dew.t);
                let pd = water_dew_p(&pkg, t, &z, h, &o).unwrap();
                assert!(
                    (pd.dew.p / p - 1.0).abs() < 1e-8,
                    "{h:?} {t} K {p} Pa: dew P {}",
                    pd.dew.p
                );
                if t < 273.15 {
                    let ice = c.ice.as_ref().expect("content against ice below 0 C");
                    assert!(ice.y < c.liquid.y, "ice is less volatile than subcooled liquid");
                    let zi = wet(&dry, ice.y);
                    let f = water_dew_t(&pkg, p, &zi, h, &o).unwrap().frost.expect("frost point");
                    assert!((f.t - t).abs() < 1e-6, "{h:?} {t} K {p} Pa: frost T {}", f.t);
                    let fp = water_dew_p(&pkg, t, &zi, h, &o).unwrap().frost.expect("frost pressure");
                    assert!((fp.p / p - 1.0).abs() < 1e-8, "{h:?} {t} K {p} Pa: frost P {}", fp.p);
                } else {
                    assert!(c.ice.is_none() && td.frost.is_none() && pd.frost.is_none());
                }
            }
        }
    }
}

/// D95 B1 + B2: below 0 C the dew point carries the subcooled note and the frost point lies between it and 0 C.
#[test]
fn below_zero_b1_and_b2() {
    let (pkg, dry) = package(GAS_A);
    let r = water_dew_t(&pkg, 1e6, &wet(&dry, 1e-4), RIG, &opts()).unwrap();
    assert!(r.dew.t < 273.15 && r.dew.notes.iter().any(|n| n == SUBCOOLED_NOTE));
    let f = r.frost.unwrap();
    assert!(r.dew.t < f.t && f.t < 273.15, "dew {} K, frost {} K", r.dew.t, f.t);
    assert!(f.notes.iter().any(|n| n == FROST_NOTE));
    let above = water_dew_t(&pkg, 1e7, &wet(&dry, 1e-3), RIG, &opts()).unwrap();
    assert!(above.frost.is_none() && !above.dew.notes.iter().any(|n| n == SUBCOOLED_NOTE));
}

/// Free water inherits the free-water flash's note, sour warning and refusals (D93, D95). Sweet gas: the two modes
/// agree within 1 mK; sour gas: the rigorous dew point is higher (dissolved CO2 and H2S lower the water activity).
/// A first liquid that is not aqueous is refused in rigorous mode.
#[test]
fn free_water_mode() {
    let o = opts();
    let (pkg, dry) = package(GAS_S);
    let z = wet(&dry, 1e-3);
    let fw = water_dew_t(&pkg, 1e7, &z, FW, &o).unwrap();
    assert!(fw.dew.notes.iter().any(|n| n == FREE_WATER_NOTE));
    assert!(fw.dew.notes.iter().any(|n| n == SOUR_WARNING));
    let rig = water_dew_t(&pkg, 1e7, &z, RIG, &o).unwrap();
    assert!(
        rig.dew.t > fw.dew.t,
        "sour: rigorous {} K, free water {} K",
        rig.dew.t,
        fw.dew.t
    );
    println!(
        "sour gas, 1000 ppm, 10 MPa: rigorous - free water = {:.4} K",
        rig.dew.t - fw.dew.t
    );

    let (pkg, dry) = package(GAS_A);
    for p in [1e6, 3e6, 7e6, 1e7] {
        let z = wet(&dry, 1e-3);
        let a = water_dew_t(&pkg, p, &z, RIG, &o).unwrap().dew.t;
        let b = water_dew_t(&pkg, p, &z, FW, &o).unwrap().dew.t;
        assert!(
            (a - b).abs() < 1e-3,
            "sweet gas {p} Pa: rigorous {a} K, free water {b} K"
        );
    }

    let (pkg, dry) = package(&[("Methane", 0.9), ("Methanol", 0.1)]);
    let z = wet(&dry, 1e-3);
    assert!(matches!(
        water_dew_t(&pkg, 5e6, &z, FW, &o),
        Err(FlashError::Refused { .. })
    ));
    // Rigorous: 10 % methanol condenses first as a methanol-rich liquid, so no aqueous dew point: refused, named.
    let r = water_dew_t(&pkg, 5e6, &z, RIG, &o);
    assert!(
        matches!(&r, Err(FlashError::Refused { reason }) if reason.contains("non-aqueous")),
        "{r:?}"
    );
}

/// Gas v (V030's gas): the water dew point with a hydrocarbon liquid present (HYSYS read its hydrocarbon dew point
/// there, D102, so no HYSYS value).
#[test]
fn hydrocarbon_liquid_present() {
    let (pkg, dry) = package(GAS_V);
    let r = water_dew_t(&pkg, 7e6, &wet(&dry, 1e-3), RIG, &opts()).unwrap();
    assert!(r.dew.notes.iter().any(|n| n == HC_LIQUID_NOTE));
    println!("gas v, 1000 ppm, 7 MPa: water dew {:.4} C", r.dew.t - 273.15);
}

#[test]
fn refusals() {
    let (pkg, dry) = package(GAS_A);
    assert!(matches!(
        water_dew_t(&pkg, 1e6, &dry, RIG, &opts()),
        Err(FlashError::Refused { .. })
    ));
    let set = ComponentSet::from_names(Database::builtin(), &["Methane", "Ethane"]).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let dry_pkg = CubicPackage::new(set, eos, Basis::default());
    assert!(matches!(
        water_dew_t(&dry_pkg, 1e6, &[0.9, 0.1], RIG, &opts()),
        Err(FlashError::Refused { .. })
    ));
}

/// Units: 1 lb/MMscf = 0.45359237e6 mg / 0.028316846592e6 m3 at the same reference; V_std = R T_ref / P_ref.
#[test]
fn content_units() {
    let mw = 18.015_28;
    let ft3 = 0.3048 * 0.3048 * 0.3048;
    for r in [ISO_13443, STD_60F] {
        let a = mg_per_sm3(1e-3, mw, r);
        let b = lb_per_mmscf(1e-3, mw, r);
        assert!((a / (b * 0.453_592_37e6 / (ft3 * 1e6)) - 1.0).abs() < 1e-13);
        let v_std = fs_numerics::consts::R * r.t / r.p;
        assert!((a - 1e-3 * mw * 1e3 / v_std).abs() < 1e-12 * a);
    }
    // mg/Nm3: DIN 1343 (0 C), the same conversion.
    let n = mg_per_nm3(1e-3, mw);
    let v_n = fs_numerics::consts::R * 273.15 / 101_325.0;
    assert!((n - 1e-3 * mw * 1e3 / v_n).abs() < 1e-12 * n);
    assert_eq!(
        NORMAL_DIN_1343.name,
        "normal conditions, 0 C and 101.325 kPa (DIN 1343)"
    );
    assert!((STD_60F.t - 288.705_555_555_555_6).abs() < 1e-9);
    assert!((STD_60F.p - 101_325.353_08).abs() < 1e-2);
}

/// THERMO-DESIGN 10 three-phase check: on the dew lines of gas v with 100 ppm and 1 % water, a point is flagged
/// exactly where its T is below the water dew T at its P (two independent routes to the same boundary). A dry
/// hydrocarbon envelope is never flagged; with `max_phases = 2` the check is not run.
#[test]
fn envelope_three_phase_check() {
    let o = opts();
    let (pkg, dry) = package(GAS_V);
    for y in [1e-4, 1e-2] {
        let z = wet(&dry, y);
        let env = phase_envelope(&pkg.eos, &z, 1.0, &EnvelopeOptions::default()).unwrap();
        assert!(!env.three_phase.is_empty() && env.three_phase.len() < env.points.len());
        assert!(env.three_phase.iter().all(|f| f.tm < -fs_flash::BOUNDARY_TM));
        assert!(env.notes.iter().any(|n| n.starts_with("three-phase check")));
        for (k, pt) in env.points.iter().enumerate() {
            let flagged = env.three_phase.iter().any(|f| f.index == k);
            let wd = water_dew_t(&pkg, pt.p, &z, RIG, &o).unwrap().dew.t;
            assert_eq!(
                flagged,
                pt.t < wd,
                "y {y}, point {k}: {} K, {} Pa, water dew {wd} K",
                pt.t,
                pt.p
            );
        }
        let two = EnvelopeOptions {
            max_phases: 2,
            ..EnvelopeOptions::default()
        };
        assert!(phase_envelope(&pkg.eos, &z, 1.0, &two).unwrap().three_phase.is_empty());
    }
    let set = ComponentSet::from_names(Database::builtin(), &["Methane", "N-butane"]).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let env = phase_envelope(&eos, &[0.7, 0.3], 1.0, &EnvelopeOptions::default()).unwrap();
    assert!(env.three_phase.is_empty(), "{:?}", env.three_phase);
}

/// Owner's ruling D112: ice on the EOS liquid's basis, anchored at the triple point. Below it the ice / EOS-liquid
/// fugacity ratio follows the enthalpy of fusion: at 272.0 K and 0.1 MPa, `-ln(y_ice / y_liq) R T^2 / (Tt - T)` is
/// within 5 % of 6.0 kJ/mol (water's, about 6.01 at 0 C). The dew points below 0 C carry the EOS-basis note with the
/// EOS's P_sat error at 273.16 K.
#[test]
fn ice_on_eos_basis() {
    let o = opts();
    let (pkg, dry) = package(GAS_A);
    let t = 272.0;
    let c = water_content(&pkg, t, 1e5, &dry, RIG, &o).unwrap();
    let ice = c.ice.unwrap();
    let h_fus = -fs_numerics::math::ln(ice.y / c.liquid.y) * fs_numerics::consts::R * t * t / (273.16 - t);
    assert!(
        (h_fus / 6000.0 - 1.0).abs() < 0.05,
        "implied enthalpy of fusion {h_fus} J/mol"
    );
    let r = water_dew_t(&pkg, 1e6, &wet(&dry, 1e-4), RIG, &o).unwrap();
    let has = |n: &[String]| n.iter().any(|s| s.starts_with(EOS_BASIS_NOTE) && s.contains("-2.98 %"));
    assert!(has(&r.dew.notes) && has(&r.frost.unwrap().notes), "{:?}", r.dew.notes);
}

/// Owner's ruling D112: the content basis is labelled; dry gas = wet gas / (1 - y).
#[test]
fn content_basis_labelled() {
    let (pkg, dry) = package(GAS_A);
    let wetb = water_content(&pkg, 298.15, 3e6, &dry, RIG, &opts()).unwrap().liquid;
    let o = WaterDewOptions {
        content_basis: ContentBasis::DryGas,
        ..opts()
    };
    let dryb = water_content(&pkg, 298.15, 3e6, &dry, RIG, &o).unwrap().liquid;
    assert_eq!(wetb.content_basis, ContentBasis::WetGas);
    assert!(wetb.notes.iter().any(|n| n.ends_with(ContentBasis::WetGas.label())));
    assert!(dryb.notes.iter().any(|n| n.ends_with(ContentBasis::DryGas.label())));
    assert!((dryb.mg_per_sm3 * (1.0 - wetb.y) / wetb.mg_per_sm3 - 1.0).abs() < 1e-12);
    assert!((dryb.lb_per_mmscf * (1.0 - wetb.y) / wetb.lb_per_mmscf - 1.0).abs() < 1e-12);
}
