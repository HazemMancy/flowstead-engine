//! Chueh and Prausnitz (1969) Tables 3 and 4 (D65 test 2): the compressed-liquid volume ratio of Eqs. 5 and 6
//! against the paper's experimental data, as transcribed by the owner from the paper (cited, not stored).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The ratio, not the absolute volume, is tested (the saturated volume is a separate method). Critical constants:
//! the paper's are not available to us, so the engine database's (Tc, Vc, acentric factor) are used.
//!
//! Two checks per row (D65): (1) asserted: the ratio's deviation from the data equals the deviation the paper's
//! own % columns imply for the same ratio, (1 + d_P) / (1 + d_ref) - 1, within 0.3 % (the paper rounds each % to
//! 0.1 and each volume to 4 figures): Eqs. 5, 6 as implemented reproduce the paper. Table 4: within 0.4 %, the
//! larger bound because its Ps is the engine's PR saturation pressure and the constants are the database's, not
//! the paper's (a systematic -0.2 to -0.35 % at the lower temperatures). (2) reported: the owner's
//! criterion, the ratio within 1 % of the data. Rows where the paper's own deviations differ by more than 1 %
//! between the row and its reference cannot meet it; they are listed, not hidden.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::float_cmp,
    clippy::type_complexity,
    clippy::too_many_arguments
)]

use fs_components::{ComponentSet, Database};
use fs_flash::pure_saturation;
use fs_thermo::density::{cp69_beta_s, cp69_density};
use fs_thermo::{CubicEos, EosFamily};

fn constants(name: &str) -> (f64, f64, f64) {
    let set = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
    let c = set.get(0).unwrap();
    (c.tc.value, c.vc.as_ref().unwrap().value, c.omega.value)
}

/// v(P) / v(Pref) from Eq. 5: v ~ 1 / rho, rho = rho_s [1 + 9 beta (P - Ps)]^(1/9).
fn ratio(beta: f64, ps: f64, p: f64, pref: f64) -> f64 {
    cp69_density(1.0, beta, pref, ps) / cp69_density(1.0, beta, p, ps)
}

const PSIA: f64 = 6_894.757_293_168;

/// Table 3, n-butane (Sage and Lacey): T in F; rows (P psia, V ft3/lbmol); the first row of each temperature is at
/// saturation and is the reference. Within 1 % on the ratio (owner's ruling).
#[test]
fn table_3_n_butane() {
    let (tc, vc, w) = constants("N-butane");
    // (P psia, V ft3/lbmol, the paper's % deviation)
    let data: [(f64, [(f64, f64, f64); 4]); 4] = [
        (
            130.0,
            [
                (80.6, 1.734, -0.1),
                (1000.0, 1.688, -0.1),
                (5000.0, 1.574, -0.4),
                (10000.0, 1.497, -0.6),
            ],
        ),
        (
            190.0,
            [
                (173.3, 1.908, 0.3),
                (1000.0, 1.824, 0.3),
                (5000.0, 1.652, -0.5),
                (10000.0, 1.550, -0.5),
            ],
        ),
        (
            250.0,
            [
                (327.7, 2.202, -0.2),
                (1000.0, 2.021, -0.5),
                (5000.0, 1.736, -1.4),
                (10000.0, 1.606, -1.1),
            ],
        ),
        (
            280.0,
            [
                (436.0, 2.501, -1.3),
                (1000.0, 2.162, 0.3),
                (5000.0, 1.782, -0.1),
                (10000.0, 1.636, 0.6),
            ],
        ),
    ];
    let over = check(
        &data.map(|(tf, rows)| ((tf - 32.0) / 1.8 + 273.15, rows.to_vec())),
        tc,
        vc,
        w,
        PSIA,
        None,
        "n-butane",
        0.003,
    );
    assert_eq!(
        over, 4,
        "rows outside the owner's 1 % criterion (all where the paper's own deviations differ by > 1 %)"
    );
}

/// Both checks of the module doc for one compound; returns the number of rows outside 1 %.
fn check(
    data: &[(f64, Vec<(f64, f64, f64)>)],
    tc: f64,
    vc: f64,
    w: f64,
    unit: f64,
    ps_of: Option<&dyn Fn(f64) -> f64>,
    name: &str,
    bound: f64,
) -> usize {
    let mut over = 0;
    let mut worst_vs_paper: f64 = 0.0;
    for (t, rows) in data {
        let beta = cp69_beta_s(*t, tc, vc, w).expect("inside 0.4 <= Tr <= 0.98");
        let (pref, vref, dref) = rows[0];
        // Table 3: the first row is the saturation state; Table 4: Ps from the engine.
        let ps = ps_of.map_or(pref * unit, |f| f(*t));
        for (p, v, d) in &rows[1..] {
            let ours = ratio(beta, ps, p * unit, pref * unit);
            let dev = ours / (v / vref) - 1.0;
            let paper = (1.0 + d / 100.0) / (1.0 + dref / 100.0) - 1.0;
            worst_vs_paper = worst_vs_paper.max((dev - paper).abs());
            let flag = if dev.abs() > 0.01 {
                over += 1;
                "  outside 1 %"
            } else {
                ""
            };
            println!(
                "{name} {t:.2} K, {p}: ratio deviation {:+.2} %, the paper's own {:+.2} %{flag}",
                100.0 * dev,
                100.0 * paper
            );
        }
    }
    println!(
        "{name}: largest difference from the paper's own deviation {:.2} %",
        100.0 * worst_vs_paper
    );
    assert!(worst_vs_paper <= bound, "{name}: {worst_vs_paper}");
    over
}

/// Table 4, n-heptane (Doolittle): T in K; rows (P bar, V cm3/g). 50 bar is not saturation: v(P) / v(50 bar)
/// with Ps the engine's PR saturation pressure. 523.16 K is excluded (near Tc; the paper itself reports up to
/// 6.9 % there). Within 1 % on the ratio.
#[test]
fn table_4_n_heptane() {
    let (tc, vc, w) = constants("N-heptane");
    let set = ComponentSet::from_names(Database::builtin(), &["N-heptane"]).unwrap();
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).unwrap();
    let data: [(f64, [(f64, f64, f64); 5]); 5] = [
        (
            303.16,
            [
                (50.0, 1.470, 0.3),
                (500.0, 1.400, 0.1),
                (1000.0, 1.351, -0.1),
                (2000.0, 1.285, -0.2),
                (5000.0, 1.180, 0.0),
            ],
        ),
        (
            323.16,
            [
                (50.0, 1.506, -0.2),
                (500.0, 1.425, -0.5),
                (1000.0, 1.370, -0.7),
                (2000.0, 1.300, -0.8),
                (5000.0, 1.189, -0.5),
            ],
        ),
        (
            373.16,
            [
                (50.0, 1.610, -0.6),
                (500.0, 1.491, -1.0),
                (1000.0, 1.420, -1.2),
                (2000.0, 1.336, -1.2),
                (5000.0, 1.211, -0.5),
            ],
        ),
        (
            423.16,
            [
                (50.0, 1.747, -0.4),
                (500.0, 1.562, -0.8),
                (1000.0, 1.471, -0.8),
                (2000.0, 1.371, -0.5),
                (5000.0, 1.230, 0.8),
            ],
        ),
        (
            473.16,
            [
                (50.0, 1.944, -0.5),
                (500.0, 1.639, -0.9),
                (1000.0, 1.524, -0.6),
                (2000.0, 1.405, 0.2),
                (5000.0, 1.248, 2.1),
            ],
        ),
    ];
    let ps = |t: f64| pure_saturation(&eos, t, 0).unwrap().unwrap().p;
    let over = check(
        &data.map(|(t, rows)| (t, rows.to_vec())),
        tc,
        vc,
        w,
        1e5,
        Some(&ps),
        "n-heptane",
        0.004,
    );
    // D149: with the IUPAC n-heptane constants (Ambrose and Tsonopoulos 1995) the engine follows the paper's own
    // deviations within 0.11 % (0.35 % with the old CoolProp computed critical point); 423.16 K, 5000 bar now gives
    // +1.17 % against the paper's own +1.20 %, so the paper's two rows above 1 % are both outside.
    assert_eq!(
        over, 2,
        "rows outside the owner's 1 % criterion (423.16 and 473.16 K, 5000 bar: the paper's own +1.2 and +2.6 %)"
    );
}
