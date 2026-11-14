//! Task M2-4: COSTALD, Rackett, volume translation (THERMO-DESIGN 4.3, 4.4; D9, D49).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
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
    self, COSTALD_BLEND_START, COSTALD_TR_MAX, costald_estimate, costald_mixture, costald_saturated, costald_volume,
    peneloux_c_srk, rackett_pure, riedel_reduced_vp, z_ra_yamada_gunn,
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
    assert!(pp.notes.iter().any(|n| n.contains("estimated")));

    // The same with the EOS method and V021's exact constants.
    let c = CubicConstants {
        tc: 369.89,
        pc: 4_251_200.0,
        omega: 0.1521,
        water: false,
    };
    let eos = CubicEos::new(vec![c], EosConfig::new(EosFamily::PengRobinson, 1)).expect("eos");
    let mut exact = CubicPackage::new(set(&["Propane"]), eos, Basis::default());
    exact.liquid_density = LiquidDensityMethod::Eos;
    let mw = 44.0956e-3;
    let pp = exact
        .phase_props(300.0, p_sat, &[1.0], RootChoice::Liquid)
        .expect("liquid");
    let rho = pp.density * mw / pp.molar_mass;
    assert!((rho / 508.654 - 1.0).abs() < 1e-6, "EOS {rho}");
}

/// Compressed liquids against the reference equations of state (CoolProp 8.0.0), with the generalized V* of
/// [HT79] Eq. 26. Thomson et al. report 0.45 % average for nonpolar liquids with fitted V*; the generalized V*
/// ("All hydrocarbons" of [HT79] Table 8) carries 1.89 % on average by itself, so the band is 2.5 %. Recorded
/// 2026-11-14: propane +0.79, +0.85, +0.32 %; n-heptane +0.09, -0.20, -0.39 %; toluene -1.77 %; cyclohexane
/// +1.46 % (D49). Table 6 characteristic volumes, once entered, are expected to bring these to the 0.5 % level.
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
    ];
    let mut worst = 0.0_f64;
    for &(name, t, p, want) in cases {
        let s = set(&[name]);
        let c = s.get(0).expect("compound");
        let k = costald_estimate(c).expect("hydrocarbon");
        let v = costald_volume(t, p, &[k], &[1.0]).expect("costald");
        let dev = c.molar_mass.value / v.v / want - 1.0;
        println!("{name} {t} K {p} Pa: {:+.3} %", 100.0 * dev);
        worst = worst.max(dev.abs());
    }
    println!("worst {:.3} %", 100.0 * worst);
    assert!(worst < 0.025, "worst {:.3} %", 100.0 * worst);
}

/// The Tait correction vanishes at the generalized saturation pressure and the volume falls with pressure.
#[test]
fn tait_reduces_to_saturated_volume() {
    let s = set(&["N-heptane"]);
    let k = costald_estimate(s.get(0).expect("heptane")).expect("constants");
    let v = costald_volume(400.0, 1e6, &[k], &[1.0]).expect("costald");
    let at_ps = costald_volume(400.0, v.p_sat, &[k], &[1.0]).expect("costald");
    assert!((at_ps.v / at_ps.v_sat - 1.0).abs() < 1e-14);
    let hi = costald_volume(400.0, 5e7, &[k], &[1.0]).expect("costald");
    assert!(hi.v < v.v);
}

/// [T82] Eqs. 19 to 23 reproduce the definition of the acentric factor: log10 Pr(0.7) = -1 - w, Pr(1) = 1.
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

/// [P82] p. 11: the RKSc3 shift equals Eq. 8 with the Yamada-Gunn Z_RA.
#[test]
fn peneloux_with_yamada_gunn() {
    let (tc, pc, w) = (369.89, 4_251_200.0, 0.1521);
    let c = peneloux_c_srk(tc, pc, z_ra_yamada_gunn(w));
    let rksc3 = 0.40768 * R * tc / pc * (0.00385 + 0.08775 * w);
    assert!((c / rksc3 - 1.0).abs() < 1e-12);
}

/// The mixing rules give the pure component back, and the mixture volume is between the pure ones.
#[test]
fn costald_mixing_rules() {
    let s = set(&["Propane", "N-heptane"]);
    let k: Vec<_> = s.iter().map(|c| costald_estimate(c).expect("hc")).collect();
    let m = costald_mixture(&k[..1], &[1.0]);
    assert!((m.tcm / k[0].tc - 1.0).abs() < 1e-14 && (m.vstar_m / k[0].vstar - 1.0).abs() < 1e-14);
    let v = |x: [f64; 2]| costald_volume(300.0, 2e6, &k, &x).expect("costald").v;
    let (a, b, mid) = (v([1.0, 0.0]), v([0.0, 1.0]), v([0.5, 0.5]));
    assert!(a < mid && mid < b, "{a} {mid} {b}");
    // Pure-fluid limit (THERMO-DESIGN 12 item 7).
    assert!((v([1.0 - 1e-13, 1e-13]) / a - 1.0).abs() < 1e-9);
}

/// D9: the reported liquid density is continuous in T across Tr_m = 0.90 and 0.95, and the notes say which
/// method was used.
#[test]
fn blend_is_continuous_and_noted() {
    let pkg = package(&["Propane"], EosFamily::PengRobinson);
    let tc = pkg.set.get(0).expect("propane").tc.value;
    let p = 6e6; // above P_sat up to Tc: one liquid root
    let rho = |tr: f64| {
        let pp = pkg.phase_props(tr * tc, p, &[1.0], RootChoice::Liquid).expect("liquid");
        (pp.density, pp.notes)
    };
    for edge in [COSTALD_BLEND_START, COSTALD_TR_MAX] {
        let (lo, _) = rho(edge - 1e-9);
        let (hi, _) = rho(edge + 1e-9);
        assert!((hi / lo - 1.0).abs() < 1e-6, "Tr {edge}: {lo} {hi}");
    }
    assert!(rho(0.93).1.iter().any(|n| n.contains("blended")));
    assert!(rho(0.97).1.iter().any(|n| n.contains("from the EOS")));
    assert!(
        !rho(0.8)
            .1
            .iter()
            .any(|n| n.contains("blended") || n.contains("from the EOS"))
    );
}

/// Water uses [HT79]'s own V* and omega_SRK; saturated liquid at 300 K against IAPWS-95 (CoolProp) 996.513 kg/m3.
/// [HT79] reports that water could not be fitted well by Eqs. 16 to 18; the deviation is recorded, band 2 %.
#[test]
fn water_costald() {
    let s = set(&["Water"]);
    let c = s.get(0).expect("water");
    let k = costald_estimate(c).expect("water");
    assert!(!k.estimated);
    let v = costald_saturated(300.0 / k.tc, k.vstar, k.omega_srk);
    let dev = c.molar_mass.value / v / 996.513 - 1.0;
    println!("water 300 K saturated COSTALD {:+.3} %", 100.0 * dev);
    assert!(dev.abs() < 0.02);
}

/// THERMO-DESIGN 12 item 11 (V020): a volume shift leaves K-values, S, U, Cp and Cv unchanged, shifts v by
/// exactly c, H and G by -c P, ln phi_i by -c_i P / (R T).
#[test]
fn volume_translation_identity_11() {
    let names = ["Methane", "Propane", "N-heptane"];
    let x = [0.2, 0.3, 0.5];
    let y = [0.8, 0.15, 0.05];
    let (t, p) = (320.0, 3e6);
    let base = {
        let mut k = package(&names, EosFamily::Srk);
        k.liquid_density = LiquidDensityMethod::Eos;
        k
    };
    let consts: Vec<_> = base
        .set
        .iter()
        .map(|c| (c.tc.value, c.pc.value, c.omega.value))
        .collect();
    let mut shifted = base.clone();
    shifted.volume_shift = VolumeShift::peneloux_srk_estimated(&consts);
    let ci: Vec<f64> = (0..3).map(|i| shifted.volume_shift.c_i(i)).collect();
    assert!(ci.iter().all(|&c| c > 0.0 && c.is_finite()));
    for (comp, root) in [(x, RootChoice::Liquid), (y, RootChoice::Vapour)] {
        let a = base.phase_props(t, p, &comp, root).expect("base");
        let b = shifted.phase_props(t, p, &comp, root).expect("shifted");
        let c: f64 = ci.iter().zip(&comp).map(|(c, x)| c * x).sum();
        assert!((a.molar_volume - b.molar_volume - c).abs() <= 1e-15 * a.molar_volume.max(c));
        let close = |u: f64, v: f64, scale: f64| (u - v).abs() <= 1e-12 * scale;
        assert!(close(a.s, b.s, a.s.abs()) && close(a.cp, b.cp, a.cp) && close(a.cv, b.cv, a.cv));
        assert!(close(a.u, b.u, a.u.abs().max(1.0)), "{} {}", a.u, b.u);
        assert!(close(a.h - c * p, b.h, a.h.abs().max(1.0)));
        assert!(close(a.g - c * p, b.g, a.g.abs().max(1.0)));
        for ((la, lb), c) in a.ln_phi.iter().zip(&b.ln_phi).zip(&ci) {
            assert!(close(la - c * p / (R * t), *lb, 1.0));
        }
    }
    // K-values: ln K_i = ln phi_i^L - ln phi_i^V, unchanged by the shift.
    let k = |pkg: &CubicPackage| {
        let l = pkg.phase_props(t, p, &x, RootChoice::Liquid).expect("l").ln_phi;
        let v = pkg.phase_props(t, p, &y, RootChoice::Vapour).expect("v").ln_phi;
        l.iter().zip(&v).map(|(l, v)| l - v).collect::<Vec<_>>()
    };
    for (a, b) in k(&base).iter().zip(k(&shifted)) {
        assert!((a - b).abs() < 1e-12, "{a} {b}");
    }
}

/// Rackett is for one component only.
#[test]
fn rackett_refuses_mixtures() {
    let m = LiquidDensityMethod::Rackett {
        tc: 369.89,
        pc: 4.2512e6,
        z_ra: 0.2766,
    };
    assert!(density::liquid_volume(&m, 300.0, 1e6, &[0.5, 0.5], 1e-4).is_err());
    let (v, _) = density::liquid_volume(&m, 300.0, 1e6, &[1.0], 1e-4).expect("pure");
    // Propane, Z_RA 0.2766 of [P82] Table 1: about 489 kg/m3 at 300 K.
    let rho = 44.0956e-3 / v;
    assert!((rho / 489.447 - 1.0).abs() < 0.01, "{rho}");
}
