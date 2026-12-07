//! Quantum-gas effective critical constants for hydrogen and helium (D75): Gunn, Chueh and Prausnitz, AIChE J. 12
//! (1966) 937-941, Eqs. 2 to 5 and Table 1 (cited, not stored); HYSYS's "Modify Tc, Pc for H2, He".
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use fs_components::{ComponentSet, Database};
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, QuantumGas, RootChoice};

/// HYSYS's constants for hydrogen (R7, as in the V038 case) with and without the effective constants.
fn h2(quantum: bool) -> CubicEos {
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, 1);
    if quantum {
        cfg.quantum[0] = Some(QuantumGas::hydrogen(2.016));
    }
    let c = CubicConstants {
        tc: 33.4397,
        pc: 1_315_500.0,
        omega: -0.12009,
        water: false,
    };
    CubicEos::new(vec![c], cfg).unwrap()
}

/// Eqs. 2, 3: the classical constants at high temperature, and the effective ones below them, falling with T.
#[test]
fn effective_constants() {
    let q = QuantumGas::hydrogen(2.016);
    let (tc, pc) = q.effective(1e9);
    assert!((tc / 43.6 - 1.0).abs() < 1e-7 && (pc / (20.2 * 101_325.0) - 1.0).abs() < 1e-7);
    let (t1, p1) = q.effective(298.15);
    assert_eq!(t1, 43.6 / (1.0 + 21.8 / (2.016 * 298.15)));
    assert_eq!(p1, 20.2 * 101_325.0 / (1.0 + 44.2 / (2.016 * 298.15)));
    let (t2, _) = q.effective(100.0);
    assert!(t2 < t1 && t1 < 43.6);
}

/// The residual enthalpy of hydrogen at 25 C, 104 kPa (HYSYS's constants and acentric factor), against HYSYS's
/// -0.11 J/mol (owner's R8 analysis, test reference, D25): with the effective constants the sign and size match;
/// plain Peng-Robinson gives +0.42 J/mol, the wrong sign.
#[test]
fn hydrogen_residual_enthalpy_sign() {
    let hr = |e: &CubicEos| {
        let s = e.solve(298.15, 104_000.0, &[1.0], RootChoice::Vapour).unwrap();
        e.residual_of(298.15, 104_000.0, &s).h
    };
    let (on, off) = (hr(&h2(true)), hr(&h2(false)));
    println!("hydrogen h_res at 25 C, 104 kPa: with the effective constants {on:.4}, plain PR {off:.4} J/mol");
    assert!((on + 0.11).abs() < 0.01, "{on}");
    assert!((off - 0.42).abs() < 0.01, "{off}");
}

/// Default on for hydrogen and helium in a database set, in mixtures too; off on request; nothing for others.
#[test]
fn default_on_for_h2_and_he_only() {
    let s = ComponentSet::from_names(Database::builtin(), &["Hydrogen", "Methane", "Helium"]).unwrap();
    let on = CubicEos::from_set(&s, EosFamily::PengRobinson).unwrap();
    let q = &on.config().quantum;
    assert!(q[0].is_some() && q[1].is_none() && q[2].is_some());
    let off = CubicEos::from_set_with(&s, EosFamily::PengRobinson, false).unwrap();
    assert!(off.config().quantum.iter().all(Option::is_none));
    // In the mixture the hydrogen b is the effective one.
    let (m_on, m_off) = (
        on.mixture(300.0, &[0.3, 0.4, 0.3]),
        off.mixture(300.0, &[0.3, 0.4, 0.3]),
    );
    assert!(m_on.b_i[0] != m_off.b_i[0] && m_on.b_i[1] == m_off.b_i[1]);
}
