//! Pedersen C7+ correlations and the C7+ volume shift (D69): Pedersen, Christensen and Shaikh, Phase Behavior of
//! Petroleum Reservoir Fluids, 3rd ed., CRC Press, 2024, section 5.1.2 (Eqs. 5.1 to 5.9, Table 5.3) and the test
//! fluid of Table 5.4 (`validation/fluids/pedersen-2024-table-5.4.csv`). The book is cited, not stored.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

use fs_components::{ComponentSet, Database, PedersenSet, pedersen_c7plus};
use fs_thermo::density::{PEDERSEN_P, PEDERSEN_T0, PEDERSEN_T1, pedersen_c0, pedersen_c1, pedersen_eq_5_7};
use fs_thermo::ideal::Basis;
use fs_thermo::{
    CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, LiquidDensityMethod, RootChoice, VolumeShift,
};
use std::path::PathBuf;

/// (name, mol %, M g/mol, rho g/cm3) of Table 5.4.
fn table_5_4() -> Vec<(String, f64, Option<f64>, Option<f64>)> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/fluids/pedersen-2024-table-5.4.csv");
    let text = std::fs::read_to_string(path).unwrap();
    text.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let num = |s: &str| (!s.is_empty()).then(|| s.parse::<f64>().unwrap());
            (f[0].to_string(), f[1].parse().unwrap(), num(f[2]), num(f[3]))
        })
        .collect()
}

/// C7+ rows as (name, M kg/kmol, rho kg/m3).
fn c7plus() -> Vec<(String, f64, f64)> {
    table_5_4()
        .into_iter()
        .filter_map(|(n, _, m, r)| Some((n, m?, r? * 1000.0)))
        .collect()
}

#[test]
fn table_5_4_is_complete() {
    let t = table_5_4();
    assert_eq!(t.len(), 24);
    let sum: f64 = t.iter().map(|r| r.1).sum();
    assert!((sum - 100.0).abs() < 1e-9, "{sum}");
    assert_eq!(c7plus().len(), 14);
}

/// Eqs. 5.1 to 5.5 on every C7+ fraction of Table 5.4, both sets: Tc and omega rise and Pc falls with M (a
/// plausibility check, no published values); printed for the record.
#[test]
fn correlations_on_table_5_4() {
    for set in [PedersenSet::PengRobinson, PedersenSet::Srk] {
        let mut last: Option<(f64, f64, f64)> = None;
        for (name, mw, rho) in c7plus() {
            let p = pedersen_c7plus(set, mw, rho).unwrap();
            println!(
                "{set:?} {name}: Tc {:.1} K, Pc {:.2} atm, m {:.4}, omega {:.4}",
                p.tc,
                p.pc / 101_325.0,
                p.m,
                p.omega
            );
            if let Some((tc, pc, w)) = last {
                assert!(p.tc > tc && p.pc < pc && p.omega > w, "{name}");
            }
            last = Some((p.tc, p.pc, p.omega));
        }
    }
}

fn pseudo_eos(set: PedersenSet) -> (CubicEos, Vec<(String, f64, f64)>) {
    let rows = c7plus();
    let family = match set {
        PedersenSet::PengRobinson => EosFamily::PengRobinson,
        PedersenSet::Srk => EosFamily::Srk,
    };
    let consts = rows
        .iter()
        .map(|(_, mw, rho)| {
            let p = pedersen_c7plus(set, *mw, *rho).unwrap();
            CubicConstants {
                tc: p.tc,
                pc: p.pc,
                omega: p.omega,
                water: false,
            }
        })
        .collect();
    (CubicEos::new(consts, EosConfig::new(family, rows.len())).unwrap(), rows)
}

fn pure_v(eos: &CubicEos, i: usize, t: f64) -> f64 {
    let mut x = vec![0.0; eos.len()];
    x[i] = 1.0;
    eos.solve(t, PEDERSEN_P, &x, RootChoice::Liquid).unwrap().v
}

/// Eq. 5.6: the shifted EOS reproduces each fraction's density at 15 C; Eq. 5.9: with c1, also the density Eq.
/// 5.7 gives at 353.15 K. Both sets, all 14 C7+ fractions of Table 5.4.
#[test]
fn shift_identities_at_15_and_80_c() {
    for set in [PedersenSet::PengRobinson, PedersenSet::Srk] {
        let (eos, rows) = pseudo_eos(set);
        for (i, (name, mw, rho)) in rows.iter().enumerate() {
            let m = mw / 1000.0;
            let c0 = pedersen_c0(&eos, i, m, *rho).unwrap();
            let rho0 = m / (pure_v(&eos, i, PEDERSEN_T0) - c0);
            assert!((rho0 / rho - 1.0).abs() < 1e-13, "{set:?} {name}: {rho0} {rho}");
            let c1 = pedersen_c1(&eos, i, m, *rho).unwrap();
            let c_t1 = c0 + c1 * (PEDERSEN_T1 - PEDERSEN_T0);
            let rho1 = m / (pure_v(&eos, i, PEDERSEN_T1) - c_t1);
            let want = pedersen_eq_5_7(*rho, PEDERSEN_T0, PEDERSEN_T1);
            assert!((rho1 / want - 1.0).abs() < 1e-13, "{set:?} {name}: {rho1} {want}");
            println!(
                "{set:?} {name}: c0 {:.3} cm3/mol, c1 {:.5} cm3/(mol K), rho at 80 C {want:.2} kg/m3",
                c0 * 1e6,
                c1 * 1e6
            );
        }
        // The builder gives the same c_i, Eq. 5.6 alone without the temperature dependence.
        let consts: Vec<_> = (0..eos.len()).map(|_| (0.0, 0.0, 0.0)).collect();
        let mws: Vec<f64> = rows.iter().map(|r| r.1 / 1000.0).collect();
        let rhos: Vec<Option<f64>> = rows.iter().map(|r| Some(r.2)).collect();
        let pr = set == PedersenSet::PengRobinson;
        let constant = VolumeShift::pedersen_c7plus(&eos, pr, &consts, &mws, &rhos, false).unwrap();
        let linear = VolumeShift::pedersen_c7plus(&eos, pr, &consts, &mws, &rhos, true).unwrap();
        for i in 0..eos.len() {
            let c0 = pedersen_c0(&eos, i, mws[i], rows[i].2).unwrap();
            assert_eq!(constant.c_i(400.0, i), c0);
            assert_eq!(linear.c_i(PEDERSEN_T0, i), c0);
        }
        assert!(constant.note().unwrap().contains("Eq. 5.6"));
        assert!(linear.note().unwrap().contains("Eq. 5.9"));
    }
}

/// Default unchanged (D8): no shift. A density outside the liquid region is refused: methane at 15 C, 1 atm.
#[test]
fn default_and_refusal() {
    let s = ComponentSet::from_names(Database::builtin(), &["Methane"]).unwrap();
    let eos = CubicEos::from_set(&s, EosFamily::PengRobinson).unwrap();
    assert_eq!(
        CubicPackage::new(s, eos.clone(), Basis::default()).volume_shift,
        VolumeShift::None
    );
    assert!(pedersen_c0(&eos, 0, 0.016, 300.0).is_err());
}

/// A temperature-dependent shift keeps the properties one thermodynamic potential: S = -dG/dT, v = dG/dP, Cp =
/// dH/dT, Cp - Cv = -T (dv/dT)^2 / (dv/dP), the Joule-Thomson coefficient = -(dH/dP) / Cp and the speed of
/// sound, all by central differences; K-values are unchanged. Methane, propane by Eq. 4.49 (constant); n-heptane
/// and n-decane with test densities at 15 C (687 and 734 kg/m3, test inputs, not data) by Eq. 5.9.
#[test]
fn temperature_dependent_shift_is_consistent() {
    let names = ["Methane", "Propane", "N-heptane", "N-decane"];
    let s = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    for family in [EosFamily::PengRobinson, EosFamily::Srk] {
        let eos = CubicEos::from_set(&s, family).unwrap();
        let mut base = CubicPackage::new(s.clone(), eos.clone(), Basis::default());
        base.liquid_density = LiquidDensityMethod::Eos;
        let consts: Vec<_> = s.iter().map(|c| (c.tc.value, c.pc.value, c.omega.value)).collect();
        let mws: Vec<f64> = s.iter().map(|c| c.molar_mass.value).collect();
        let rho = [None, None, Some(687.0), Some(734.0)];
        let mut pkg = base.clone();
        pkg.volume_shift =
            VolumeShift::pedersen_c7plus(&eos, family != EosFamily::Srk, &consts, &mws, &rho, true).unwrap();
        assert!(pkg.volume_shift.dc_dt(&[0.0, 0.0, 0.5, 0.5]) != 0.0);
        let x = [0.1, 0.2, 0.3, 0.4];
        let y = [0.85, 0.1, 0.04, 0.01];
        let (t, p) = (330.0, 3e6);
        for (comp, root) in [(x, RootChoice::Liquid), (y, RootChoice::Vapour)] {
            let at = |t: f64, p: f64| pkg.phase_props(t, p, &comp, root).unwrap();
            let a = at(t, p);
            let (ht, hp) = (1e-3, 10.0);
            let (tp, tm, pp, pm) = (at(t + ht, p), at(t - ht, p), at(t, p + hp), at(t, p - hp));
            let rel = |u: f64, v: f64, tol: f64, what: &str| {
                assert!(
                    (u - v).abs() <= tol * v.abs().max(1e-30),
                    "{family:?} {root:?} {what}: {u} {v}"
                )
            };
            rel(-(tp.g - tm.g) / (2.0 * ht), a.s, 1e-7, "S");
            rel((pp.g - pm.g) / (2.0 * hp), a.molar_volume, 1e-7, "v");
            rel((tp.h - tm.h) / (2.0 * ht), a.cp, 1e-6, "Cp");
            let dv_dt = (tp.molar_volume - tm.molar_volume) / (2.0 * ht);
            let dv_dp = (pp.molar_volume - pm.molar_volume) / (2.0 * hp);
            rel(a.cp + t * dv_dt * dv_dt / dv_dp, a.cv, 1e-5, "Cv");
            let jt = -((pp.h - pm.h) / (2.0 * hp)) / a.cp;
            rel(jt, a.joule_thomson.value().unwrap(), 1e-5, "Joule-Thomson");
            let w = (-(a.molar_volume * a.molar_volume / a.molar_mass) * (a.cp / a.cv) / dv_dp).sqrt();
            rel(w, a.speed_of_sound.value().unwrap(), 1e-5, "speed of sound");
            // Cp is unchanged by a shift linear in T.
            let b = base.phase_props(t, p, &comp, root).unwrap();
            assert!((a.cp - b.cp).abs() < 1e-9 * b.cp);
        }
        let k = |q: &CubicPackage| {
            let l = q.phase_props(t, p, &x, RootChoice::Liquid).unwrap().ln_phi;
            let v = q.phase_props(t, p, &y, RootChoice::Vapour).unwrap().ln_phi;
            l.iter().zip(&v).map(|(l, v)| l - v).collect::<Vec<_>>()
        };
        for (a, b) in k(&base).iter().zip(k(&pkg)) {
            assert!((a - b).abs() < 1e-12, "{a} {b}");
        }
    }
}

/// Regression (owner's ruling on D69): the sign of Eq. 5.6 as printed, c = M / rho - V_EOS, contradicts the book's
/// Eq. 4.44 (V_Pen = V_EOS - c) and fails the identity of p. 130: C7 of Table 5.4 comes out at 670.4 kg/m3, not
/// 726, and no C7+ fraction is reproduced. The engine's c = V_EOS - M / rho must not be "corrected" back.
#[test]
fn printed_sign_fails_identity() {
    for set in [PedersenSet::PengRobinson, PedersenSet::Srk] {
        let (eos, rows) = pseudo_eos(set);
        for (i, (name, mw, rho)) in rows.iter().enumerate() {
            let m = mw / 1000.0;
            let v = pure_v(&eos, i, PEDERSEN_T0);
            let printed = m / rho - v;
            let rho_printed = m / (v - printed);
            assert!((rho_printed / rho - 1.0).abs() > 1e-3, "{set:?} {name}: {rho_printed}");
            assert_eq!(pedersen_c0(&eos, i, m, *rho).unwrap(), -printed);
            if set == PedersenSet::PengRobinson && name == "C7" {
                assert!((rho_printed - 670.4).abs() < 0.05, "{rho_printed}");
            }
        }
    }
}
