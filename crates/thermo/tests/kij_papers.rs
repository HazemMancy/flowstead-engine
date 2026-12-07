//! The k_ij correlations against the papers' own tables (D63 test data; owner's transcriptions of 2026-11-15 in
//! `validation/literature/kij/`, the papers cited, not stored).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! - Gao, Daridon, Saint-Guirons, Xans, Montel, Fluid Phase Equilib. 74 (1992) 85-93, Table 1: Eq. 8,
//!   1 - k_ij = [2 sqrt(Tci Tcj) / (Tci + Tcj)]^Zcij, against its "eq.8 kij" column, with the engine's own critical
//!   constants. The paper used Reid, Prausnitz and Sherwood (1977). The "fitted" columns (k_ij from VLE data) are
//!   not asserted.
//! - Nishiumi, Arai, Takeuchi, Fluid Phase Equilib. 42 (1988) 43-62, Tables 1 to 8: Eq. 17, m_ij = C + D r +
//!   E r^2 with Table 10 for the Table 9 group, against the printed m_ij, from the paper's own r and |dw|.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::{ComponentSet, Database};
use fs_numerics::consts::R;
use fs_thermo::kij::{gao, nishiumi_m};

fn csv(name: &str) -> Vec<Vec<String>> {
    let path = format!("{}/../../validation/literature/kij/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).unwrap();
    let mut rows = Vec::new();
    for line in text.lines().skip(1) {
        // Fields may be quoted (names with commas).
        let (mut f, mut cur, mut q) = (Vec::new(), String::new(), false);
        for ch in line.chars() {
            match ch {
                '"' => q = !q,
                ',' if !q => f.push(std::mem::take(&mut cur)),
                c => cur.push(c),
            }
        }
        f.push(cur);
        rows.push(f);
    }
    rows
}

/// The paper's names to the database's: its slips "n-ethane", "n-propane" (after propylene) and "n-isopentane",
/// marked (sic) in the transcription, are ethane, propane and isopentane.
fn db_name(s: &str) -> String {
    let s = s.replace(" (sic)", "");
    let s = match s.as_str() {
        "n-ethane" => "ethane".to_string(),
        "n-propane" => "propane".to_string(),
        "n-isopentane" => "isopentane".to_string(),
        _ => s,
    };
    let mut c = s.chars();
    c.next().unwrap().to_uppercase().collect::<String>() + c.as_str()
}

/// Gao Eq. 8, all 35 systems of Table 1, with the engine's critical constants (Zc = Pc Vc / (R Tc)), within 0.001.
/// Tolerance: the paper rounds to 4 decimals (5e-5), and its constants are those of Reid, Prausnitz and Sherwood
/// (1977). Near these values k changes by about k / Zc per unit of Zc, so a Zc difference of 0.005 moves it by
/// 0.0007. With HYSYS's R9 constants the owner found all 24 pairs in R9 within 0.0005. The worst gap with the
/// engine's constants is reported.
#[test]
fn gao_1992_table_1() {
    let (mut worst, mut at, mut n) = (0.0_f64, String::new(), 0);
    for f in csv("gao1992-table1.csv") {
        let (a, b) = (db_name(&f[0]), db_name(&f[1]));
        let s = ComponentSet::from_names(Database::builtin(), &[a.as_str(), b.as_str()]).unwrap();
        let zc = |i: usize| {
            let c = s.get(i).unwrap();
            c.pc.value * c.vc.unwrap().value / (R * c.tc.value)
        };
        let k = gao(s.get(0).unwrap().tc.value, s.get(1).unwrap().tc.value, zc(0), zc(1));
        let paper: f64 = f[8].parse().unwrap();
        let d = k - paper;
        assert!(d.abs() < 1e-3, "{a}-{b}: {k} against {paper}");
        if d.abs() > worst.abs() {
            (worst, at) = (d, format!("{a}-{b}"));
        }
        n += 1;
    }
    assert_eq!(n, 35);
    println!("Gao 1992 Table 1: {n} systems, worst engine minus paper {worst:+.5} ({at})");
}

/// Nishiumi Eq. 17, all 150 systems of Tables 1 to 8, from the paper's r and |dw| (Tables 4 to 8 print no |dw|:
/// their groups have c2 = d2 = 0).
/// - Methane-ethane: printed 0.944, a misprint; Eq. 17 gives 0.9944, and 0.994 is asserted.
/// - Groups other than 4: within 0.002; the owner found the worst at 0.0013 (CO2 / n-decane).
/// - Group 4 (C18 to C20): within 0.01. Eq. 17 lies above the printed values there by up to 0.009, so group 4 is
///   less exact than the others.
#[test]
fn nishiumi_1988_tables_1_to_8() {
    let (mut worst, mut worst4, mut n) = (0.0_f64, 0.0_f64, 0);
    for f in csv("nishiumi1988-tables1-8.csv") {
        let (a, b) = (&f[2], &f[3]);
        let r: f64 = f[6].parse().unwrap();
        let dw: f64 = f[7].parse().unwrap_or(0.0);
        let g: u8 = f[10].parse().unwrap();
        let m = nishiumi_m(g, r, dw).unwrap_or_else(|| panic!("{a}-{b}: group {g}"));
        let printed: f64 = f[8].parse().unwrap();
        let want = if a == "Methane" && b == "Ethane" {
            assert_eq!(printed, 0.944, "the misprint as printed");
            0.994
        } else {
            printed
        };
        let d = m - want;
        if g == 4 {
            assert!(d.abs() <= 0.01 && d > -0.002, "{a}-{b} (group 4): {m} against {want}");
            worst4 = worst4.max(d.abs());
        } else {
            assert!(d.abs() <= 0.002, "{a}-{b} (group {g}): {m} against {want}");
            worst = worst.max(d.abs());
        }
        n += 1;
    }
    assert_eq!(n, 150);
    println!(
        "Nishiumi 1988 Tables 1 to 8: {n} systems; worst |Eq. 17 - paper| {worst:.4} (groups other than 4), {worst4:.4} (group 4)"
    );
}
