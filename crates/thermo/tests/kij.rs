//! The engine's k_ij (DECISIONS D63): the owner's ruled tests where the data for them are in hand.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::{ComponentSet, Database};
use fs_thermo::kij::{NishiumiFamily, chueh_prausnitz, gao, nishiumi_group, nishiumi_m};
use fs_thermo::{HydrocarbonKij, KijSource, database_kij};
use std::collections::BTreeMap;
use std::path::PathBuf;

fn r9_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/hysys/2026-11-15-batch2/raw")
}

/// R9's k_ij matrix and the critical volumes of its export (m3/kmol), by HYSYS name.
type Pairs = BTreeMap<(String, String), f64>;

fn r9() -> (Pairs, BTreeMap<String, f64>, Vec<String>) {
    let m = std::fs::read_to_string(r9_dir().join("R9-kij-matrix.csv")).unwrap();
    let mut lines = m.lines();
    let names: Vec<String> = lines.next().unwrap().split(',').skip(1).map(str::to_string).collect();
    let mut k = BTreeMap::new();
    for l in lines {
        let f: Vec<&str> = l.split(',').collect();
        for (n, v) in names.iter().zip(&f[1..]) {
            if !v.is_empty() {
                k.insert((f[0].to_string(), n.clone()), v.parse().unwrap());
            }
        }
    }
    let e = std::fs::read_to_string(r9_dir().join("R9-hysys-export.txt")).unwrap();
    let rows: Vec<&str> = e.lines().collect();
    let vc = rows[27..43]
        .iter()
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            (f[0].to_string(), f[2].parse::<f64>().unwrap())
        })
        .collect();
    (k, vc, names)
}

/// Ruled test (D63 Q1): every R9 hydrocarbon pair from the Vc of the R9 export with n = 1, within 0.1 % relative
/// with an absolute floor of 1e-6. The R9 set has 12 hydrocarbons, so 66 pairs (the 11 with methane included).
#[test]
fn chueh_prausnitz_n1_reproduces_every_r9_hydrocarbon_pair() {
    let (k, vc, names) = r9();
    let hc = &names[4..];
    assert_eq!(hc.len(), 12);
    let mut n = 0;
    for (a, x) in hc.iter().enumerate() {
        for y in &hc[a + 1..] {
            let ours = chueh_prausnitz(vc[x], vc[y], 1.0);
            let theirs = k[&(x.clone(), y.clone())];
            assert!(
                (ours - theirs).abs() <= (1e-3 * theirs.abs()).max(1e-6),
                "{x}-{y}: {ours} against {theirs}"
            );
            n += 1;
        }
    }
    assert_eq!(n, 66);
}

/// Eq. 12 is symmetric, zero for equal volumes, and n = 3 (the paper's) is about three times n = 1 for small k.
#[test]
fn chueh_prausnitz_form() {
    assert_eq!(chueh_prausnitz(0.1, 0.1, 1.0), 0.0);
    assert_eq!(chueh_prausnitz(0.1, 0.6, 3.0), chueh_prausnitz(0.6, 0.1, 3.0));
    let (k1, k3) = (chueh_prausnitz(0.099, 0.148, 1.0), chueh_prausnitz(0.099, 0.148, 3.0));
    assert!((k3 / k1 - 3.0).abs() < 0.01, "{k1} {k3}");
}

/// [N88] constant groups exactly; CO2-CH4 with the paper's own r = 1.053 within the ruled 0.002 of the table's
/// m = 0.886 (group 5 does not depend on |dw|).
#[test]
fn nishiumi_constant_groups_and_co2_methane() {
    for (g, m) in [(10, 0.855), (11, 0.965), (12, 1.016), (13, 0.894), (14, 0.848)] {
        assert_eq!(nishiumi_m(g, 1.7, 0.3), Some(m));
    }
    assert!((nishiumi_m(5, 1.053, 0.0).unwrap() - 0.886).abs() <= 0.002);
    assert_eq!(nishiumi_m(15, 1.0, 0.0), None);
    use NishiumiFamily::*;
    assert_eq!(nishiumi_group(Co2, N2), Some(12));
    assert_eq!(nishiumi_group(H2s, Co2), Some(13));
    assert_eq!(nishiumi_group(H2s, N2), Some(14));
    assert_eq!(nishiumi_group(Alkene, Alkene), Some(2), "D63 error (b)");
    assert_eq!(nishiumi_group(Cycloalkane, N2), None);
}

/// Gao Eqs. 8, 9: zero for equal Tc, symmetric, positive otherwise.
#[test]
fn gao_form() {
    assert_eq!(gao(300.0, 300.0, 0.28, 0.29), 0.0);
    assert_eq!(gao(190.0, 617.0, 0.286, 0.25), gao(617.0, 190.0, 0.25, 0.286));
    assert!(gao(190.0, 617.0, 0.286, 0.25) > 0.0);
}

/// Every pair of a database set gets a value and a source: hydrocarbon pairs Chueh-Prausnitz (n = 1),
/// pairs with N2, CO2, H2S Nishiumi where Table 9 covers them, water pairs by D90, uncovered pairs 0 with a reason.
#[test]
fn database_table_sources() {
    let names = [
        "Nitrogen",
        "Carbon dioxide",
        "Hydrogen sulfide",
        "Water",
        "Methane",
        "Ethane",
        "Cyclohexane",
        "Benzene",
    ];
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let t = database_kij(&set, HydrocarbonKij::default()).unwrap();
    assert_eq!(t.entries.len(), 28);
    let src = |a: usize, b: usize| t.entries.iter().find(|e| e.i == a && e.j == b).unwrap().source.clone();
    assert_eq!(src(0, 1), KijSource::Nishiumi1988 { group: 12 });
    assert_eq!(src(1, 2), KijSource::Nishiumi1988 { group: 13 });
    assert_eq!(src(0, 2), KijSource::Nishiumi1988 { group: 14 });
    assert_eq!(src(0, 4), KijSource::Nishiumi1988 { group: 7 });
    assert_eq!(src(1, 4), KijSource::Nishiumi1988 { group: 5 });
    assert_eq!(src(2, 4), KijSource::Nishiumi1988 { group: 8 });
    assert_eq!(src(1, 7), KijSource::Nishiumi1988 { group: 6 });
    assert_eq!(src(2, 7), KijSource::Nishiumi1988 { group: 12 });
    assert_eq!(src(4, 5), KijSource::ChuehPrausnitz1967 { n: 1.0 });
    // Water pairs: methane fitted by the engine (D90); N2, H2S, cyclohexane (k0 + k2 / T) and benzene fitted and
    // tested by the engine (D130).
    assert!(matches!(src(0, 3), KijSource::WaterTested { .. }));
    assert!(matches!(src(2, 3), KijSource::WaterTested { .. }));
    assert!(matches!(src(3, 4), KijSource::WaterFitted { .. }));
    assert_eq!(t.matrix.at(3, 4, 300.0).0, 0.4977);
    assert_eq!(t.matrix.at(0, 3, 300.0).0, 0.4659);
    assert_eq!(t.matrix.at(2, 3, 373.2).0, 0.1647);
    assert!((t.matrix.at(3, 6, 300.0).0 - (0.53295 - 9.53479 / 300.0)).abs() < 1e-15);
    assert_eq!(t.matrix.at(3, 7, 300.0).0, 0.2856);
    assert!(
        src(3, 6)
            .label()
            .contains("k = 0.53295 - 9.53479 / T (T in K): one constant failed the test")
    );
    assert!(
        src(3, 7)
            .label()
            .starts_with("fitted to SDS-81 Part 2 Table 4 (R, T, up to 373 K) by the engine, tested on the same table")
    );
    assert!(
        src(3, 4)
            .label()
            .starts_with("fitted to Olds, Sage and Lacey 1942, Table II by the engine")
    );
    assert!(
        matches!(src(0, 6), KijSource::NotCovered { .. }),
        "cyclohexane-N2 is not in Table 9"
    );
    for e in t.entries.iter().filter(|e| t.matrix.at(e.i, e.j, 300.0).1 == 0.0) {
        assert_eq!(t.matrix.at(e.i, e.j, 300.0).0, e.k);
        assert_eq!(t.matrix.at(e.j, e.i, 300.0).0, e.k);
    }
    // N2-CO2: 1 - 1.016 = -0.016 (HYSYS shows -0.020; information only, D63).
    assert!((t.entries[0].k + 0.016).abs() < 1e-12);
    // The options.
    let z = database_kij(&set, HydrocarbonKij::Zero).unwrap();
    assert!(matches!(
        z.entries.iter().find(|e| e.i == 4 && e.j == 5).unwrap().source,
        KijSource::NotCovered { .. }
    ));
    let g = database_kij(&set, HydrocarbonKij::Gao).unwrap();
    assert_eq!(
        g.entries.iter().find(|e| e.i == 4 && e.j == 5).unwrap().source,
        KijSource::Gao1992
    );
}

/// Information (not asserted beyond a sanity range): the database table against R9, printed for D63.
#[test]
fn database_table_against_r9_information() {
    let (k, _, names) = r9();
    let ours = [
        "Nitrogen",
        "Carbon dioxide",
        "Hydrogen sulfide",
        "Water",
        "Methane",
        "Ethane",
        "Propane",
        "Isobutane",
        "N-butane",
        "Isopentane",
        "N-pentane",
        "N-hexane",
        "N-heptane",
        "N-octane",
        "N-nonane",
        "N-decane",
    ];
    let set = ComponentSet::from_names(Database::builtin(), &ours).unwrap();
    let t = database_kij(&set, HydrocarbonKij::default()).unwrap();
    let mut worst_hc: (f64, String) = (0.0, String::new());
    for e in &t.entries {
        let r = k[&(names[e.i].clone(), names[e.j].clone())];
        assert!((-0.5..0.6).contains(&e.k), "{} {}", names[e.i], names[e.j]);
        if matches!(e.source, KijSource::ChuehPrausnitz1967 { .. }) && (e.k - r).abs() > worst_hc.0 {
            worst_hc = ((e.k - r).abs(), format!("{}-{}", names[e.i], names[e.j]));
        }
        if matches!(e.source, KijSource::Nishiumi1988 { .. }) {
            println!(
                "{}-{}: {:+.4} ({}) R9 {:+.4}",
                names[e.i],
                names[e.j],
                e.k,
                e.source.label(),
                r
            );
        }
    }
    println!(
        "hydrocarbon pairs, database Vc: worst |dk| {:.5} ({})",
        worst_hc.0, worst_hc.1
    );
}

/// D63 wording (owner, 2026-11-15): with n = 1, every R9 hydrocarbon pair is within 0.05 % except two near-identical
/// pairs whose k_ij is tiny (i-butane / n-butane, i-pentane / n-pentane), and those differ by less than 1e-7
/// absolute. Counted on the 66 pairs of the 12 hydrocarbons (methane included).
#[test]
fn chueh_prausnitz_n1_within_0_05_percent() {
    let (k, vc, names) = r9();
    let hc = &names[4..];
    let (mut within, mut outside) = (0, Vec::new());
    for (a, x) in hc.iter().enumerate() {
        for y in &hc[a + 1..] {
            let ours = chueh_prausnitz(vc[x], vc[y], 1.0);
            let theirs = k[&(x.clone(), y.clone())];
            if (ours - theirs).abs() <= 5e-4 * theirs.abs() {
                within += 1;
            } else {
                assert!((ours - theirs).abs() < 1e-7, "{x}-{y}: {ours} against {theirs}");
                outside.push(format!("{x}-{y}"));
            }
        }
    }
    assert_eq!((within, outside.len()), (64, 2), "{outside:?}");
    assert_eq!(outside, ["i-Butane-n-Butane", "i-Pentane-n-Pentane"]);
}

/// D130 (owner's ruling Q4) and D131: the hydrocarbons without accepted water-side data and the failed fits keep the
/// 0.5 placeholder with their reason; ethanol, MEA, MDEA, CO2, n-decane and m-xylene are shipped below the D130
/// standard (D131); sulfolane keeps 0; the SW92 option is unchanged.
#[test]
fn water_placeholders_d130() {
    let names = [
        "Water",
        "Neopentane",
        "N-octane",
        "Ethanol",
        "Carbon dioxide",
        "N-hexadecane",
        "Sulfolane",
        "m-Xylene",
    ];
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let t = database_kij(&set, HydrocarbonKij::default()).unwrap();
    let e = |j: usize| t.entries.iter().find(|e| e.i == 0 && e.j == j).unwrap();
    for j in [1, 2, 5] {
        assert_eq!(e(j).k, 0.5);
        assert!(matches!(e(j).source, KijSource::WaterPlaceholder { .. }));
    }
    assert!(e(1).source.label().contains("no accepted water-side data"));
    assert!(e(2).source.label().contains("failed the out-of-sample or trend test"));
    assert_eq!(e(3).k, -0.1041);
    assert!(
        e(3).source
            .label()
            .starts_with("fitted; below the D130 standard; on the CPA list: fitted to Kurihara")
    );
    assert!((t.matrix.at(0, 4, 300.0).0 - (0.11942 + 0.000245014 * 300.0)).abs() < 1e-15);
    assert!(
        e(4).source
            .label()
            .starts_with("tested; below the 2x standard (D130): fitted to Wiebe")
    );
    assert!((t.matrix.at(0, 7, 400.0).0 - (0.40734 - 36.5317 / 400.0)).abs() < 1e-15);
    assert_eq!(e(6).k, 0.0);
    assert!(e(6).source.label().contains("failed the out-of-sample test (D130)"));
    let set_vec: Vec<_> = set.iter().cloned().collect();
    assert_eq!(
        fs_thermo::water_below_standard_reason(&set_vec[3]),
        Some("fitted; below the D130 standard; on the CPA list")
    );
    assert_eq!(fs_thermo::water_below_standard_reason(&set_vec[4]), None);
    // D134: methanol keeps its D130 fit with the owner's CPA-list label; D149 refitted it on the new constants.
    let m = ComponentSet::from_names(Database::builtin(), &["Water", "Methanol"]).unwrap();
    let tm = database_kij(&m, HydrocarbonKij::default()).unwrap();
    let em = tm.entries.iter().find(|e| e.i == 0 && e.j == 1).unwrap();
    assert_eq!(em.k, -0.0780);
    assert_eq!(
        em.source.label(),
        "fitted to bubble P, tested on bubble T and y (D130); water activity coefficient 4-7 % high (D134); on the \
         CPA list"
    );
    let mv: Vec<_> = m.iter().cloned().collect();
    assert_eq!(fs_thermo::water_below_standard_reason(&mv[1]), None);
    assert!(fs_thermo::water_cpa_listed_reason(&mv[1]).is_some());
    assert_eq!(
        fs_thermo::water_placeholder_reason(&set.iter().nth(1).unwrap().clone()),
        Some("no accepted water-side data")
    );
    let sw =
        fs_thermo::database_kij_with(&set, HydrocarbonKij::default(), fs_thermo::WaterKij::SoreideWhitson1992).unwrap();
    assert_eq!(sw.matrix.at(0, 4, 300.0).0, 0.1896);
    assert_eq!(sw.matrix.at(0, 2, 300.0).0, 0.5);
}

/// D156: Pedersen et al. 2024 for characterised fluids. Every pair with N2, CO2 or H2S read back from the engine
/// against the transcription of Table 4.2 (p. 107), with the two ruled misprint corrections applied here; every
/// hydrocarbon pair zero (p. 138); the water pairs the engine's (D90, D130).
#[test]
fn pedersen_2024_table_4_2() {
    use fs_thermo::EosFamily;
    let csv = std::fs::read_to_string(
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../validation/literature/kij/pedersen-2024-table-4.2.csv"),
    )
    .unwrap();
    // Table rows by the database names that take them; n-heptane and n-decane take the C7+ row.
    let rows: [(&str, &[&str]); 12] = [
        ("n2", &["Nitrogen"]),
        ("co2", &["Carbon dioxide"]),
        ("h2s", &["Hydrogen sulfide"]),
        ("c1", &["Methane"]),
        ("c2", &["Ethane"]),
        ("c3", &["Propane"]),
        ("ic4", &["Isobutane"]),
        ("nc4", &["N-butane"]),
        ("ic5", &["Isopentane"]),
        ("nc5", &["N-pentane"]),
        ("c6", &["N-hexane"]),
        ("c7+", &["N-heptane", "N-decane"]),
    ];
    let mut names: Vec<&str> = rows.iter().flat_map(|r| r.1.iter().copied()).collect();
    names.push("Water");
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let index = |n: &str| names.iter().position(|m| *m == n).unwrap();
    let engine = database_kij(&set, HydrocarbonKij::default()).unwrap();
    for (eos, family) in [
        ("srk", EosFamily::Srk),
        ("pr", EosFamily::PengRobinson),
        ("pr", EosFamily::PengRobinson78),
    ] {
        let t = database_kij(&set, HydrocarbonKij::Pedersen2024 { family }).unwrap();
        let k = |i: usize, j: usize| t.matrix.at(i, j, 300.0).0;
        let mut n = 0;
        for line in csv.lines().filter(|l| !l.starts_with('#') && !l.starts_with("eos,")) {
            let f: Vec<&str> = line.split(',').collect();
            if f[0] != eos {
                continue;
            }
            let row = rows.iter().find(|r| r.0 == f[1]).unwrap();
            for (g, col) in ["n2", "co2", "h2s"].iter().enumerate() {
                let mut want: f64 = f[2 + g].parse().unwrap();
                // D156 misprint rulings.
                if *col == "co2" && f[1] == "c7+" {
                    assert_eq!(want, 0.0100);
                    want = 0.1000;
                }
                if eos == "pr" && ((*col == "co2" && f[1] == "n2") || (*col == "n2" && f[1] == "co2")) {
                    assert_eq!(want, 0.0170);
                    want = -0.0170;
                }
                let gas = rows[g].1[0];
                for name in row.1 {
                    if *name == gas {
                        continue;
                    }
                    assert_eq!(k(index(name), index(gas)), want, "{eos} {name} / {gas}");
                    n += 1;
                }
            }
        }
        assert_eq!(n, 13 * 3 - 3, "{eos}: every off-diagonal pair with a gas read");
        // Hydrocarbon pairs zero; water pairs the engine's.
        for a in 3..names.len() - 1 {
            for b in a + 1..names.len() - 1 {
                assert_eq!(k(a, b), 0.0, "{} / {}", names[a], names[b]);
            }
        }
        let w = index("Water");
        for (i, name) in names.iter().enumerate().take(w) {
            for t_k in [300.0, 350.0] {
                assert_eq!(t.matrix.at(i, w, t_k), engine.matrix.at(i, w, t_k), "{name} / water");
            }
        }
    }
}
