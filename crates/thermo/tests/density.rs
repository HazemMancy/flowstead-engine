//! Task M2-4: COSTALD, Rackett, volume translation (THERMO-DESIGN 4.3, 4.4; D9, D49, D51).
//!
//! Reference densities: `validation/reference/liquid_density_reference.py` (NIST WebBook fluid.cgi, and the
//! reference equations of state through CoolProp 8.0.0; mixtures by CoolProp's multi-fluid model), run 2026-11-14.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::excessive_precision,
    reason = "test file; constants as the papers print them"
)]

use fs_components::{ComponentSet, Database};
use fs_numerics::consts::R;
use fs_thermo::density::{
    self, COSTALD_BLEND_START, COSTALD_TR_MAX, costald_constants, costald_mixture, costald_saturated, costald_volume,
    jhaveri_youngren_s, peneloux_c_srk, rackett_constants, rackett_pure, rackett_volume, riedel_reduced_vp,
    z_ra_yamada_gunn,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{
    CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, LiquidDensityMethod, RootChoice, VolumeShift,
};

fn set(names: &[&str]) -> ComponentSet {
    ComponentSet::from_names(Database::builtin(), names).expect("database compounds")
}

fn package(names: &[&str], family: EosFamily) -> CubicPackage {
    let s = set(names);
    let eos = CubicEos::from_set(&s, family).expect("eos");
    CubicPackage::new(s, eos, Basis::default())
}

fn costald_of(names: &[&str]) -> (ComponentSet, Vec<density::CostaldConstants>) {
    let s = set(names);
    let k = s
        .iter()
        .map(|c| costald_constants(c).expect("COSTALD constants"))
        .collect();
    (s, k)
}

fn molar_mass(s: &ComponentSet, x: &[f64]) -> f64 {
    s.iter().zip(x).map(|(c, x)| c.molar_mass.value * x).sum()
}

/// V021: propane, saturated liquid at 300 K. COSTALD against Lemmon et al. (2009) 489.447 kg/m3, tolerance 0.5 %
/// (VALIDATION V021); EOS liquid density 508.654 kg/m3 (exact, PR, V021 constants).
#[test]
fn v021_propane_saturated_liquid_density() {
    let p_sat = 997_429.80; // PR P_sat of V021
    let pkg = package(&["Propane"], EosFamily::PengRobinson);
    let pp = pkg
        .phase_props(300.0, p_sat, &[1.0], RootChoice::Liquid)
        .expect("liquid");
    let dev = pp.density / 489.447 - 1.0;
    println!(
        "V021 COSTALD propane 300 K: {:.3} kg/m3, {:+.3} %",
        pp.density,
        100.0 * dev
    );
    assert!(dev.abs() < 0.005, "COSTALD {:+.3} %", 100.0 * dev);
    // Table 6 constants: nothing estimated, nothing polar. The only COSTALD note names the method (D167).
    assert!(
        !pp.notes
            .iter()
            .any(|n| n.contains("COSTALD") && n != fs_thermo::density::NOTE_DENSE),
        "{:?}",
        pp.notes
    );
    assert!(pp.notes.iter().any(|n| n == fs_thermo::density::NOTE_DENSE));

    let c = CubicConstants {
        tc: 369.89,
        pc: 4_251_200.0,
        omega: 0.1521,
        water: false,
    };
    let eos = CubicEos::new(vec![c], EosConfig::new(EosFamily::PengRobinson, 1)).expect("eos");
    let mut exact = CubicPackage::new(set(&["Propane"]), eos, Basis::default());
    exact.liquid_density = LiquidDensityMethod::Eos;
    let pp = exact
        .phase_props(300.0, p_sat, &[1.0], RootChoice::Liquid)
        .expect("liquid");
    let rho = pp.density * 44.0956e-3 / pp.molar_mass;
    assert!((rho / 508.654 - 1.0).abs() < 1e-6, "EOS {rho}");
}

/// Saturated liquid at 298.15 K against the NIST Chemistry WebBook (fluid.cgi, 12 digits, read 2026-11-14):
/// the transcription check of the owner's notes (propane 492.4, n-butane 572.9, n-hexane 656.8, benzene 869.9
/// kg/m3 from Table 6) repeated by the engine. Band 0.5 %, the paper's level for pure liquids.
#[test]
fn nist_webbook_saturated_liquids_at_25_c() {
    let cases = [
        ("Propane", 492.3628, 492.4),
        ("N-butane", 572.8348, 572.9),
        ("N-hexane", 654.7635, 656.8),
        ("Benzene", 873.5859, 869.9),
    ];
    for (name, nist, owner) in cases {
        let (s, k) = costald_of(&[name]);
        let rho = molar_mass(&s, &[1.0]) / costald_saturated(298.15 / k[0].tc, k[0].vstar, k[0].omega_srk);
        println!(
            "{name}: {rho:.2} kg/m3, NIST {nist} ({:+.3} %)",
            100.0 * (rho / nist - 1.0)
        );
        assert!((rho / nist - 1.0).abs() < 0.005, "{name}: {rho}");
        assert!(
            (rho / owner - 1.0).abs() < 0.002,
            "{name}: {rho} against the owner's check {owner}"
        );
    }
}

/// (name, T K, saturated liquid density kg/m3) at Tr 0.6 and 0.8, reference equations of state.
const SATURATED: &[(&str, f64, f64)] = &[
    ("Nitrogen", 75.72, 813.457),
    ("Nitrogen", 100.95, 683.559),
    ("Oxygen", 92.76, 1128.303),
    ("Oxygen", 123.68, 948.998),
    ("Carbon monoxide", 79.72, 801.529),
    ("Carbon monoxide", 106.29, 670.174),
    ("Carbon dioxide", 243.3, 1075.098),
    ("Hydrogen sulfide", 223.86, 929.613),
    ("Hydrogen sulfide", 298.48, 774.370),
    ("Sulfur dioxide", 258.38, 1473.988),
    ("Sulfur dioxide", 344.51, 1223.324),
    ("Carbonyl sulfide", 227.26, 1165.083),
    ("Carbonyl sulfide", 303.02, 975.861),
    ("Ammonia", 243.34, 677.305),
    ("Ammonia", 324.45, 560.754),
    ("Water", 388.26, 946.995),
    ("Water", 517.68, 806.903),
    ("Methane", 114.34, 418.427),
    ("Methane", 152.45, 352.895),
    ("Ethane", 183.19, 545.551),
    ("Ethane", 244.26, 458.132),
    ("Propane", 221.93, 591.275),
    ("Propane", 295.91, 495.842),
    ("Isobutane", 244.69, 611.974),
    ("Isobutane", 326.25, 512.925),
    ("N-butane", 255.08, 619.745),
    ("N-butane", 340.1, 519.554),
    ("Isopentane", 276.21, 636.762),
    ("Isopentane", 368.28, 534.509),
    ("N-pentane", 281.82, 637.215),
    ("N-pentane", 375.76, 533.681),
    ("Neopentane", 260.24, 624.189),
    ("Neopentane", 346.99, 524.343),
    ("N-hexane", 304.69, 648.785),
    ("N-hexane", 406.26, 542.561),
    ("N-heptane", 324.74, 656.696),
    ("N-heptane", 432.98, 549.727),
    ("N-octane", 341.24, 662.801),
    ("N-octane", 454.99, 552.699),
    ("N-nonane", 356.73, 667.040),
    ("N-nonane", 475.64, 557.507),
    ("N-decane", 370.62, 669.396),
    ("N-decane", 494.16, 557.572),
    ("N-undecane", 383.28, 671.071),
    ("N-undecane", 511.04, 558.474),
    ("N-dodecane", 394.86, 673.281),
    ("N-dodecane", 526.48, 557.384),
    ("Ethylene", 169.41, 567.610),
    ("Ethylene", 225.88, 475.530),
    ("Propylene", 218.53, 618.653),
    ("Propylene", 291.37, 517.727),
    ("1-butene", 251.57, 642.859),
    ("1-butene", 335.43, 537.552),
    ("Isobutene", 250.85, 643.565),
    ("Isobutene", 334.47, 539.060),
    ("Cyclopentane", 307.03, 731.546),
    ("Cyclopentane", 409.38, 613.199),
    ("Cyclohexane", 332.16, 741.145),
    ("Cyclohexane", 442.88, 619.291),
    ("Benzene", 337.21, 831.222),
    ("Benzene", 449.62, 693.255),
    ("Toluene", 355.05, 807.930),
    ("Toluene", 473.4, 675.950),
    ("Ethylbenzene", 370.27, 797.769),
    ("Ethylbenzene", 493.7, 667.276),
    ("o-Xylene", 378.16, 806.379),
    ("o-Xylene", 504.21, 675.040),
    ("m-Xylene", 370.13, 795.728),
    ("m-Xylene", 493.51, 665.136),
    ("p-Xylene", 369.7, 792.979),
    ("p-Xylene", 492.93, 662.747),
    ("Nitrous oxide", 185.71, 1227.424),
    ("Nitrous oxide", 247.62, 1020.383),
];

/// Every database compound with [HT79] Table 6 constants, saturated at Tr 0.6 and 0.8, COSTALD and Rackett
/// against the reference equations of state. Printed per compound; bands below.
#[test]
fn table_6_saturated_liquids_against_reference_equations() {
    let (mut worst_c, mut worst_r, mut sum_c, mut sum_r, mut n) = (0.0_f64, 0.0_f64, 0.0, 0.0, 0.0);
    let (mut worst_polar, mut worst_name) = (0.0_f64, "");
    for &(name, t, want) in SATURATED {
        let s = set(&[name]);
        let c = s.get(0).expect("compound");
        assert!(c.costald_vstar.is_some(), "{name} has no Table 6 V*");
        let k = costald_constants(c).expect("constants");
        assert!(!k.estimated);
        let m = c.molar_mass.value;
        let dc = m / costald_saturated(t / k.tc, k.vstar, k.omega_srk) / want - 1.0;
        let z = c.z_ra.expect("Z_RA").value;
        let dr = m / rackett_pure(t, c.tc.value, c.pc.value, z) / want - 1.0;
        println!(
            "{name:18} {t:7.2} K  COSTALD {:+6.2} %  Rackett {:+6.2} %",
            100.0 * dc,
            100.0 * dr
        );
        if k.polar {
            if dc.abs() > worst_polar {
                (worst_polar, worst_name) = (dc.abs(), name);
            }
            continue;
        }
        worst_c = worst_c.max(dc.abs());
        worst_r = worst_r.max(dr.abs());
        sum_c += dc.abs();
        sum_r += dr.abs();
        n += 1.0;
    }
    println!(
        "nonpolar: COSTALD mean {:.2} % worst {:.2} %; Rackett mean {:.2} % worst {:.2} %; polar worst {:.2} % ({worst_name})",
        100.0 * sum_c / n,
        100.0 * worst_c,
        100.0 * sum_r / n,
        100.0 * worst_r,
        100.0 * worst_polar
    );
    assert!(sum_c / n < COSTALD_MEAN_BAND && worst_c < COSTALD_WORST_BAND);
    assert!(sum_r / n < RACKETT_MEAN_BAND && worst_r < RACKETT_WORST_BAND);
    assert!(worst_polar < POLAR_WORST_BAND);
}
// Recorded 2026-11-14 (D51): COSTALD nonpolar mean 0.36 % ([HT79]: 0.37 %), worst -2.95 % (carbonyl sulfide;
// next hydrogen sulfide -2.09 %, carbon monoxide -1.00 %, all others within 0.8 %); Rackett mean 0.65 %, worst
// +5.18 % (carbonyl sulfide; next hydrogen sulfide -2.25 %); polar worst -1.40 % (nitrous oxide; water -1.27 %).
const COSTALD_MEAN_BAND: f64 = 0.005;
const COSTALD_WORST_BAND: f64 = 0.035;
const RACKETT_MEAN_BAND: f64 = 0.01;
const RACKETT_WORST_BAND: f64 = 0.055;
const POLAR_WORST_BAND: f64 = 0.02;

/// Compressed liquids against the reference equations of state, with Table 6 constants and the generalized
/// saturation pressure of [T82]. Thomson et al. report 0.45 % average for nonpolar liquids.
#[test]
fn compressed_liquids_against_reference_equations() {
    let cases: &[(&str, f64, f64, f64)] = &[
        ("Propane", 260.0, 20e6, 571.9552),
        ("Propane", 300.0, 30e6, 544.6718),
        ("Propane", 320.0, 5e6, 470.0368),
        ("N-heptane", 300.0, 1e5, 678.0317),
        ("N-heptane", 400.0, 20e6, 621.1601),
        ("N-heptane", 450.0, 50e6, 624.3396),
        ("Toluene", 350.0, 10e6, 823.2662),
        ("Cyclohexane", 330.0, 30e6, 770.9065),
        ("N-decane", 400.0, 30e6, 681.6423),
        ("Benzene", 350.0, 40e6, 856.3872),
    ];
    let mut worst = 0.0_f64;
    for &(name, t, p, want) in cases {
        let (s, k) = costald_of(&[name]);
        let v = costald_volume(t, p, &k, &[1.0]).expect("costald");
        let dev = molar_mass(&s, &[1.0]) / v.v / want - 1.0;
        println!("{name} {t} K {p} Pa: {:+.3} %", 100.0 * dev);
        worst = worst.max(dev.abs());
    }
    println!("worst {:.3} %", 100.0 * worst);
    assert!(worst < COMPRESSED_BAND, "worst {:.3} %", 100.0 * worst);
}
// Recorded 2026-11-14: worst +0.99 % (cyclohexane 330 K, 30 MPa), n-heptane 450 K 50 MPa -0.63 %, others within 0.6 %.
const COMPRESSED_BAND: f64 = 0.012;

/// Liquid mixtures at T, P: COSTALD ([HT79] rules Aa, [T82]) and Rackett ([SD73] with the Chueh-Prausnitz
/// critical temperature). [T82]: 0.37 % for LNG / LPG mixtures, 1.6 % for all mixtures; [SD73]: 1.76 % average.
/// References: the first two from CoolProp's multi-fluid model (GERG-2008 pairs with fitted parameters); the
/// next two are near-ideal liquid pairs, taken as ideal mixing of the pure reference volumes (excess volumes of
/// such pairs are a few tenths of a percent). The last two are printed only: CoolProp's model for these
/// asymmetric pairs is not a reference (for n-pentane / n-octane it is 2.6 % below ideal mixing), and the two
/// correlations differ by up to 8 % on methane / n-decane, so no reference of known quality exists here (D51).
#[test]
fn mixtures_against_references() {
    type Case = (&'static [&'static str], &'static [f64], f64, f64, f64, bool);
    let cases: &[Case] = &[
        (
            &["Methane", "Ethane", "Propane"],
            &[0.90, 0.07, 0.03],
            115.0,
            1e6,
            453.551,
            true,
        ),
        (&["Propane", "N-butane"], &[0.5, 0.5], 300.0, 2e6, 538.786, true),
        (&["N-pentane", "N-octane"], &[0.4, 0.6], 330.0, 1e6, 646.155, true),
        (&["Benzene", "Toluene"], &[0.5, 0.5], 320.0, 1e6, 846.384, true),
        (&["Ethane", "N-heptane"], &[0.3, 0.7], 320.0, 5e6, 623.333, false),
        (&["Methane", "N-decane"], &[0.3, 0.7], 340.0, 15e6, 661.620, false),
    ];
    let (mut worst_c, mut worst_r) = (0.0_f64, 0.0_f64);
    for &(names, x, t, p, want, counted) in cases {
        let (s, k) = costald_of(names);
        let m = molar_mass(&s, x);
        let dc = m / costald_volume(t, p, &k, x).expect("costald").v / want - 1.0;
        let r: Vec<_> = s.iter().map(|c| rackett_constants(c).expect("rackett")).collect();
        let (v, tr) = rackett_volume(t, &r, x);
        let dr = m / v / want - 1.0;
        println!(
            "{names:?} {t} K: COSTALD {:+.2} %, Rackett {:+.2} % (Tr_m {tr:.3}){}",
            100.0 * dc,
            100.0 * dr,
            if counted { "" } else { " [not a reference]" }
        );
        if counted {
            worst_c = worst_c.max(dc.abs());
            worst_r = worst_r.max(dr.abs());
        }
    }
    assert!(worst_c < 0.01, "COSTALD worst {:.2} %", 100.0 * worst_c);
    assert!(worst_r < 0.0176, "Rackett worst {:.2} %", 100.0 * worst_r);
}

/// The Tait correction vanishes at the generalized saturation pressure and the volume falls with pressure.
#[test]
fn tait_reduces_to_saturated_volume() {
    let (_, k) = costald_of(&["N-heptane"]);
    let v = costald_volume(400.0, 1e6, &k, &[1.0]).expect("costald");
    let at_ps = costald_volume(400.0, v.p_sat, &k, &[1.0]).expect("costald");
    assert!((at_ps.v / at_ps.v_sat - 1.0).abs() < 1e-14);
    let hi = costald_volume(400.0, 5e7, &k, &[1.0]).expect("costald");
    assert!(hi.v < v.v);
}

/// [T82] Eqs. 19 to 23 reproduce the definition of the acentric factor: log10 Pr(0.7) = -1 - w, Pr(1) = 1. This
/// also settles the owner's note that "log" there is base 10.
#[test]
fn riedel_generalized_vapour_pressure() {
    for w in [0.0, 0.15, 0.35] {
        let l = fs_numerics::math::log10(riedel_reduced_vp(0.7, w));
        assert!((l + 1.0 + w).abs() < 0.002 * (1.0 + w), "w {w}: {l}");
        assert!((riedel_reduced_vp(1.0, w) - 1.0).abs() < 1e-12);
    }
}

/// [HT79] Table 1: the exponent 1 + (1 - Tr)^(2/7) of the Rackett equation at Tr 0.2, 0.4, 0.6, 0.8.
#[test]
fn rackett_exponent_of_hankinson_thomson_table_1() {
    let (tc, pc, z) = (400.0, 4e6, 0.27);
    for (tr, e) in [(0.2, 1.938), (0.4, 1.8642), (0.6, 1.7697), (0.8, 1.6314)] {
        let v = rackett_pure(tr * tc, tc, pc, z);
        let got = fs_numerics::math::ln(v / (R * tc / pc)) / fs_numerics::math::ln(z);
        assert!((got - e).abs() < 6e-4, "Tr {tr}: {got}");
    }
}

/// The mixing rules give the pure component back (THERMO-DESIGN 12 item 7), for COSTALD and for Rackett.
#[test]
fn mixing_rules_have_the_pure_limit() {
    let (s, k) = costald_of(&["Propane", "N-heptane"]);
    let m = costald_mixture(&k[..1], &[1.0]);
    assert!((m.tcm / k[0].tc - 1.0).abs() < 1e-14 && (m.vstar_m / k[0].vstar - 1.0).abs() < 1e-14);
    let v = |x: [f64; 2]| costald_volume(300.0, 2e6, &k, &x).expect("costald").v;
    let (a, b, mid) = (v([1.0, 0.0]), v([0.0, 1.0]), v([0.5, 0.5]));
    assert!(a < mid && mid < b, "{a} {mid} {b}");
    assert!((v([1.0 - 1e-13, 1e-13]) / a - 1.0).abs() < 1e-9);
    let r: Vec<_> = s.iter().map(|c| rackett_constants(c).expect("rackett")).collect();
    let (vm, tr) = rackett_volume(300.0, &r, &[1.0, 0.0]);
    assert!((vm / rackett_pure(300.0, r[0].tc, r[0].pc, r[0].z_ra) - 1.0).abs() < 1e-13);
    assert!((tr - 300.0 / r[0].tc).abs() < 1e-13);
    let (near, _) = rackett_volume(300.0, &r, &[1.0 - 1e-13, 1e-13]);
    assert!((near / vm - 1.0).abs() < 1e-9);
}

/// D9: the reported liquid density is continuous in T across Tr_m = 0.90 and 0.95 for Rackett and for COSTALD with
/// Thomson's pressure effect, and the notes say which method was used.
#[test]
fn blend_is_continuous_and_noted() {
    let mut pkg = package(&["Propane"], EosFamily::PengRobinson);
    let tc = pkg.set.get(0).expect("propane").tc.value;
    let rackett = LiquidDensityMethod::Rackett(pkg.set.iter().map(rackett_constants).collect());
    let costald = LiquidDensityMethod::CostaldThomson1982(pkg.set.iter().map(costald_constants).collect());
    for (method, name) in [(costald, "COSTALD"), (rackett, "Rackett")] {
        pkg.liquid_density = method;
        let rho = |tr: f64| {
            // 6 MPa is above P_sat up to Tc: one liquid root.
            let pp = pkg
                .phase_props_as(tr * tc, 6e6, &[1.0], RootChoice::Liquid, fs_thermo::PhaseLabel::Liquid)
                .expect("liquid");
            (pp.density, pp.notes)
        };
        for edge in [COSTALD_BLEND_START, COSTALD_TR_MAX] {
            let (lo, _) = rho(edge - 1e-9);
            let (hi, _) = rho(edge + 1e-9);
            assert!((hi / lo - 1.0).abs() < 1e-6, "{name} Tr {edge}: {lo} {hi}");
        }
        assert!(rho(0.93).1.iter().any(|n| n.contains("blended") && n.contains(name)));
        assert!(rho(0.97).1.iter().any(|n| n.contains("from the EOS")));
        assert!(
            !rho(0.8)
                .1
                .iter()
                .any(|n| n.contains("blended") || n.contains("from the EOS"))
        );
    }
}

/// Polar liquids: a warning in the notes. Hydrogen, helium, methanol and ethanol take their constants from Hankinson and
/// Thomson's Table 6, amines, propylene glycol and R134a V* from one measured density, which comes back (D169).
#[test]
fn polar_warning_and_missing_constants() {
    for name in ["Water", "Ammonia", "Sulfur dioxide", "Nitrous oxide"] {
        let s = set(&[name]);
        assert!(
            costald_constants(s.get(0).expect("compound")).expect("constants").polar,
            "{name}"
        );
    }
    let pkg = package(&["Water"], EosFamily::PengRobinson);
    let pp = pkg.phase_props(350.0, 1e6, &[1.0], RootChoice::Liquid).expect("liquid");
    assert!(
        pp.notes.iter().any(|n| n.contains("polar component present")),
        "{:?}",
        pp.notes
    );
    let dev = pp.density / 973.70 - 1.0; // IAPWS-95 at 350 K, 1 MPa: 974.13; saturated 973.70
    assert!(dev.abs() < 0.03, "water {:+.2} %", 100.0 * dev);
    // At another temperature, against densities that did not set V*: 10.1021/je2010038, 10.1021/je800416y, 10.1021/je060496l
    // (ThermoML) and Tillner-Roth and Baehr 1994.
    for (name, p, at_25_c, tol) in [
        ("Monoethanolamine", 101_325.0, 1011.9, 2e-4),
        ("Methyl diethanolamine", 101_325.0, 1038.224, 2e-4),
        ("Propylene glycol", 101_325.0, 1032.5, 2e-4),
        ("R134a", 665_381.0, 1206.71, 1e-3),
    ] {
        let pkg = package(&[name], EosFamily::PengRobinson);
        let q = pkg
            .phase_props_without_energy(298.15, p, &[1.0], RootChoice::Liquid, None, None)
            .expect("liquid");
        assert!((q.density / at_25_c - 1.0).abs() < tol, "{name}: {}", q.density);
    }
    for name in ["Hydrogen", "Helium", "Methanol", "Ethanol"] {
        let s = set(&[name]);
        assert!(costald_constants(s.get(0).expect("compound")).is_some(), "{name}");
    }
}

/// [P82] p. 11: the RKSc3 shift equals Eq. 8 with the Yamada-Gunn Z_RA.
#[test]
fn peneloux_with_yamada_gunn() {
    let (tc, pc, w) = (369.89, 4_251_200.0, 0.1521);
    let c = peneloux_c_srk(tc, pc, z_ra_yamada_gunn(w));
    let rksc3 = 0.40768 * R * tc / pc * (0.00385 + 0.08775 * w);
    assert!((c / rksc3 - 1.0).abs() < 1e-12);
}

/// The two Peng-Robinson shifts (D51). The owner's notes: s = c / b is -0.192, -0.113, -0.029 for methane,
/// propane, n-hexane by Pedersen Eq. 4.49 and -0.154, -0.085, -0.015 by Jhaveri-Youngren. Then the saturated
/// liquid density of propane at Tr 0.6 and 0.8 with each (recorded: none +7.05, +4.32 %; Peneloux -1.89,
/// -2.90 %; Jhaveri-Youngren +0.17, -1.22 %).
#[test]
fn peng_robinson_shifts() {
    let names = ["Methane", "Propane", "N-hexane"];
    let s = set(&names);
    let consts: Vec<_> = s.iter().map(|c| (c.tc.value, c.pc.value, c.omega.value)).collect();
    let pen = VolumeShift::peneloux(true, &consts);
    let jy = VolumeShift::jhaveri_youngren(s.iter()).expect("hydrocarbons");
    for (i, (want_pen, want_jy)) in [(-0.192, -0.154), (-0.113, -0.085), (-0.029, -0.015)]
        .into_iter()
        .enumerate()
    {
        let b = 0.07780 * R * consts[i].0 / consts[i].1;
        assert!(
            (pen.c_i(0.0, i) / b - want_pen).abs() < 2e-3,
            "{}: {}",
            names[i],
            pen.c_i(0.0, i) / b
        );
        assert!(
            (jy.c_i(0.0, i) / b - want_jy).abs() < 1e-3,
            "{}: {}",
            names[i],
            jy.c_i(0.0, i) / b
        );
    }
    // Heavier than hexane: Eq. 18 with Table 2 (n-heptane 100.2 g/mol: s = 1 - 2.258 / M^0.1823 = +0.025).
    let c7 = set(&["N-heptane"]);
    let s7 = jhaveri_youngren_s(c7.get(0).expect("heptane")).expect("s");
    assert!((s7 - 0.0252).abs() < 5e-4, "{s7}");
    // Not covered: nonhydrocarbons and light hydrocarbons outside Table 1.
    for name in ["Nitrogen", "Carbon dioxide", "Ethylene"] {
        let one = set(&[name]);
        assert!(VolumeShift::jhaveri_youngren(one.iter()).is_err(), "{name}");
    }
    // Propane, saturated liquid at Tr 0.6 and 0.8 (PR liquid root at the reference saturation pressure).
    for (t, p_sat, want) in [(221.93, 67_370.0, 591.275), (295.91, 897_900.0, 495.842)] {
        let mut pkg = package(&["Propane"], EosFamily::PengRobinson);
        pkg.liquid_density = LiquidDensityMethod::Eos;
        let c = [(
            pkg.set.get(0).expect("propane").tc.value,
            pkg.set.get(0).expect("propane").pc.value,
            0.1521,
        )];
        let mut out = Vec::new();
        for shift in [
            VolumeShift::None,
            VolumeShift::peneloux(true, &c),
            VolumeShift::jhaveri_youngren(pkg.set.iter()).expect("propane"),
        ] {
            pkg.volume_shift = shift;
            let pp = pkg
                .phase_props_as(t, p_sat, &[1.0], RootChoice::Liquid, fs_thermo::PhaseLabel::Liquid)
                .expect("liquid");
            assert_eq!(
                pp.notes.iter().any(|n| n.starts_with("volume shift: ")),
                pkg.volume_shift != VolumeShift::None
            );
            out.push(100.0 * (pp.density / want - 1.0));
        }
        println!(
            "propane {t} K: none {:+.2} %, Peneloux {:+.2} %, Jhaveri-Youngren {:+.2} %",
            out[0], out[1], out[2]
        );
        assert!(out[0] > 4.0 && out[1].abs() < 3.5 && out[2].abs() < 1.5, "{out:?}");
    }
}

/// (name, T K, saturation pressure Pa, saturated liquid density kg/m3) at Tr 0.5, 0.6, 0.7, 0.8 (points within
/// 1 K of the triple point left out). Source: the reference equation of state of each fluid, evaluated with
/// CoolProp 8.0.0 by `validation/reference/liquid_density_reference.py` (section 6). The equations, by the
/// keys CoolProp cites them under: methane Setzmann-JPCRD-1991; ethane Buecker-JPCRD-2006; propane
/// Lemmon-JCED-2009; isobutane and n-butane Buecker-JPCRD-2006B; isopentane and hydrogen sulfide
/// Lemmon-JCED-2006; n-pentane Thol-FPE-2019-alkanes-pentane; n-hexane Thol-FPE-2019-alkanes-hexane; nitrogen
/// Span-JPCRD-2000; carbon dioxide Span-JPCRD-1996.
const SHIFT_REFERENCE: &[(&str, f64, f64, f64)] = &[
    ("Methane", 95.28, 20469.5, 445.328),
    ("Methane", 114.34, 125590.8, 418.427),
    ("Methane", 133.39, 447863.0, 388.382),
    ("Methane", 152.45, 1159918.5, 352.895),
    ("Ethane", 152.66, 12054.6, 582.100),
    ("Ethane", 183.19, 94002.2, 545.551),
    ("Ethane", 213.73, 387518.8, 505.245),
    ("Ethane", 244.26, 1100311.5, 458.132),
    ("Propane", 184.95, 7367.4, 631.431),
    ("Propane", 221.93, 66554.5, 591.275),
    ("Propane", 258.92, 299446.3, 547.212),
    ("Propane", 295.91, 898920.2, 495.842),
    ("Isobutane", 203.91, 5035.5, 653.828),
    ("Isobutane", 244.69, 50035.2, 611.974),
    ("Isobutane", 285.47, 237842.6, 566.163),
    ("Isobutane", 326.25, 738588.4, 512.925),
    ("N-butane", 212.56, 4816.9, 661.973),
    ("N-butane", 255.08, 49280.4, 619.745),
    ("N-butane", 297.59, 239083.7, 573.484),
    ("N-butane", 340.1, 753771.6, 519.554),
    ("Isopentane", 230.17, 3557.4, 679.942),
    ("Isopentane", 276.21, 39365.0, 636.762),
    ("Isopentane", 322.24, 200064.0, 589.609),
    ("Isopentane", 368.28, 649287.7, 534.509),
    ("N-pentane", 234.85, 3041.5, 681.114),
    ("N-pentane", 281.82, 35782.5, 637.215),
    ("N-pentane", 328.79, 188920.1, 589.341),
    ("N-pentane", 375.76, 628579.5, 533.681),
    ("N-hexane", 253.91, 1963.0, 693.859),
    ("N-hexane", 304.69, 26590.9, 648.785),
    ("N-hexane", 355.47, 152437.7, 599.630),
    ("N-hexane", 406.26, 533928.0, 542.561),
    ("Nitrogen", 75.72, 83188.1, 813.457),
    ("Nitrogen", 88.33, 311560.6, 753.574),
    ("Nitrogen", 100.95, 830753.3, 683.559),
    ("Carbon dioxide", 243.3, 1434968.6, 1075.098),
    ("Hydrogen sulfide", 223.86, 171688.1, 929.613),
    ("Hydrogen sulfide", 261.17, 714100.8, 858.252),
    ("Hydrogen sulfide", 298.48, 2033675.6, 774.370),
];

/// The comparison behind the choice of the default Peng-Robinson shift (D51, confirmed by the owner in D52):
/// mean absolute deviation of the PR saturated liquid density from `SHIFT_REFERENCE`.
/// All 11 fluids: no shift 5.9 %, Pedersen Eq. 4.49 1.9 %. Methane to n-hexane (the eight of Jhaveri and
/// Youngren's Table 1): Pedersen 2.0 %, Jhaveri-Youngren 0.7 %.
/// Not a like-for-like contest: Jhaveri and Youngren fitted s to the saturated liquid volume at Tr = 0.7, which
/// is inside this test range (their deviation at Tr 0.7 alone is 0.5 %), while Pedersen's constants were fitted
/// to liquid densities at atmospheric pressure. The numbers describe this range, not the methods in general.
#[test]
fn peng_robinson_shift_comparison_against_reference_equations() {
    let mut sums = [(0.0, 0.0); 5]; // none, Pedersen (all), Pedersen (C1-C6), JY (C1-C6), JY at Tr 0.7
    for &(name, t, p_sat, want) in SHIFT_REFERENCE {
        let mut pkg = package(&[name], EosFamily::PengRobinson);
        pkg.liquid_density = LiquidDensityMethod::Eos;
        let c = pkg.set.get(0).expect("compound");
        let consts = [(c.tc.value, c.pc.value, c.omega.value)];
        let tr = t / c.tc.value;
        let jy = VolumeShift::jhaveri_youngren(pkg.set.iter()).ok();
        let mut dev = |shift: VolumeShift| {
            pkg.volume_shift = shift;
            let pp = pkg
                .phase_props_as(t, p_sat, &[1.0], RootChoice::Liquid, fs_thermo::PhaseLabel::Liquid)
                .expect("liquid");
            (pp.density / want - 1.0).abs()
        };
        let (none, pen) = (dev(VolumeShift::None), dev(VolumeShift::peneloux(true, &consts)));
        let mut add = |i: usize, d: f64| sums[i] = (sums[i].0 + d, sums[i].1 + 1.0);
        add(0, none);
        add(1, pen);
        if let Some(jy) = jy {
            let d = dev(jy);
            add(2, pen);
            add(3, d);
            if (tr - 0.7).abs() < 0.01 {
                add(4, d);
            }
        }
    }
    let m: Vec<f64> = sums.iter().map(|(s, n)| 100.0 * s / n).collect();
    println!(
        "PR shift, mean abs deviation %: none {:.2}, Pedersen {:.2} (C1-C6: {:.2}), Jhaveri-Youngren C1-C6 {:.2} (at Tr 0.7: {:.2})",
        m[0], m[1], m[2], m[3], m[4]
    );
    assert!((m[0] - 5.9).abs() < 0.15 && (m[1] - 1.9).abs() < 0.15, "{m:?}");
    assert!((m[2] - 2.0).abs() < 0.15 && (m[3] - 0.7).abs() < 0.15, "{m:?}");
}

/// THERMO-DESIGN 12 item 11 (V020): a volume shift leaves K-values, S, U, Cp and Cv unchanged, shifts v by
/// exactly c, H and G by -c P, ln phi_i by -c_i P / (R T). Both equations of state with the default shift.
#[test]
fn volume_translation_identity_11() {
    let names = ["Methane", "Propane", "N-heptane"];
    let x = [0.2, 0.3, 0.5];
    let y = [0.8, 0.15, 0.05];
    let (t, p) = (320.0, 3e6);
    for family in [EosFamily::Srk, EosFamily::PengRobinson] {
        let base = {
            let mut k = package(&names, family);
            k.liquid_density = LiquidDensityMethod::Eos;
            k
        };
        let consts: Vec<_> = base
            .set
            .iter()
            .map(|c| (c.tc.value, c.pc.value, c.omega.value))
            .collect();
        let mut shifted = base.clone();
        shifted.volume_shift = VolumeShift::peneloux(family != EosFamily::Srk, &consts);
        let ci: Vec<f64> = (0..3).map(|i| shifted.volume_shift.c_i(t, i)).collect();
        assert!(ci.iter().all(|c| c.is_finite() && *c != 0.0));
        for (comp, root) in [(x, RootChoice::Liquid), (y, RootChoice::Vapour)] {
            let a = base.phase_props(t, p, &comp, root).expect("base");
            let b = shifted.phase_props(t, p, &comp, root).expect("shifted");
            let c: f64 = ci.iter().zip(&comp).map(|(c, x)| c * x).sum();
            assert!((a.molar_volume - b.molar_volume - c).abs() <= 1e-15 * a.molar_volume.max(c.abs()));
            let close = |u: f64, v: f64, scale: f64| (u - v).abs() <= 1e-12 * scale;
            assert!(close(a.s, b.s, a.s.abs()) && close(a.cp, b.cp, a.cp) && close(a.cv, b.cv, a.cv));
            assert!(close(a.u, b.u, a.u.abs().max(1.0)), "{} {}", a.u, b.u);
            assert!(close(a.h - c * p, b.h, a.h.abs().max(1.0)));
            assert!(close(a.g - c * p, b.g, a.g.abs().max(1.0)));
            for ((la, lb), c) in a.ln_phi.iter().zip(&b.ln_phi).zip(&ci) {
                assert!(close(la - c * p / (R * t), *lb, 1.0));
            }
        }
        let k = |pkg: &CubicPackage| {
            let l = pkg.phase_props(t, p, &x, RootChoice::Liquid).expect("l").ln_phi;
            let v = pkg.phase_props(t, p, &y, RootChoice::Vapour).expect("v").ln_phi;
            l.iter().zip(&v).map(|(l, v)| l - v).collect::<Vec<_>>()
        };
        for (a, b) in k(&base).iter().zip(k(&shifted)) {
            assert!((a - b).abs() < 1e-12, "{a} {b}");
        }
    }
}

/// Rackett notes: outside the tested range of the mixing rule; a component without a critical volume.
#[test]
fn rackett_notes() {
    let s = set(&["Carbon dioxide", "Propane"]);
    let m = LiquidDensityMethod::Rackett(s.iter().map(rackett_constants).collect());
    let (_, notes) = density::liquid_volume(&m, 250.0, 3e6, &[0.7, 0.3], 1e-4).expect("volume");
    assert!(
        notes.iter().any(|n| n.contains("outside the tested range")),
        "{notes:?}"
    );
    let (_, notes) = density::liquid_volume(&m, 250.0, 3e6, &[0.2, 0.8], 1e-4).expect("volume");
    assert!(
        !notes.iter().any(|n| n.contains("outside the tested range")),
        "{notes:?}"
    );
    let m = LiquidDensityMethod::Rackett(vec![None]);
    let (v, notes) = density::liquid_volume(&m, 250.0, 3e6, &[1.0], 1e-4).expect("volume");
    assert!(v == 1e-4 && notes.iter().any(|n| n.contains("no critical volume")));
}
