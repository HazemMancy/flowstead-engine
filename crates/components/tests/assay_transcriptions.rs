//! The interconversion constants in `fs_components::assay::interconvert` are the page-image transcriptions in
//! `data/petroleum/riazi-2005-table-3.*.csv` (task M5A-1, D151), number for number.

#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    reason = "test file; constants are compared with their transcriptions exactly"
)]

use fs_components::assay::interconvert as ic;

fn rows(name: &str) -> Vec<Vec<String>> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../data/petroleum")
        .join(name);
    let text = std::fs::read_to_string(&path).unwrap();
    text.lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split(',').map(|s| s.trim().to_string()).collect())
        .collect()
}

fn num(s: &str) -> f64 {
    s.parse().unwrap()
}

fn opt(s: &str) -> Option<f64> {
    if s.is_empty() { None } else { Some(num(s)) }
}

#[test]
fn constants_match_the_transcriptions() {
    let t = rows("riazi-2005-table-3.2-d86-tbp.csv");
    assert_eq!(t.len(), ic::RD86_TBP.len());
    for (r, c) in t.iter().zip(ic::RD86_TBP) {
        assert_eq!((num(&r[0]), num(&r[1]), num(&r[2]), num(&r[3]), num(&r[4])), c);
    }
    let t = rows("riazi-2005-table-3.5-sd-d86.csv");
    assert_eq!(t.len(), ic::RDSD_D86.len());
    for (r, c) in t.iter().zip(ic::RDSD_D86) {
        // Column 2 is the value used (the 50 % misprint corrected, D151 Q-B1); column 1 as printed.
        assert_eq!(
            (num(&r[0]), num(&r[2]), num(&r[3]), num(&r[4]), num(&r[5]), num(&r[6])),
            c
        );
        if num(&r[0]) != 50.0 {
            assert_eq!(num(&r[1]), num(&r[2]));
        }
    }
    let seg = |name: &str, consts: &[ic::Segment]| {
        let t = rows(name);
        for c in consts {
            let r = t.iter().find(|r| num(&r[1]) == c.0 && num(&r[2]) == c.1).unwrap();
            assert_eq!(
                (num(&r[1]), num(&r[2]), num(&r[3]), num(&r[4]), opt(&r[5])),
                *c,
                "{name}"
            );
        }
        t.len()
    };
    // Table 3.7: column 4 is the value used (the 100-90 % misprint corrected, D177), column 3 as printed.
    let t = rows("riazi-2005-table-3.7-daubert-d86-tbp.csv");
    assert_eq!(t.len(), ic::DAUBERT_D86_TBP.len());
    for (r, c) in t.iter().zip(ic::DAUBERT_D86_TBP) {
        assert_eq!((num(&r[1]), num(&r[2]), num(&r[4]), num(&r[5]), opt(&r[6])), c);
        if num(&r[1]) != 100.0 {
            assert_eq!(num(&r[3]), num(&r[4]));
        }
    }
    assert_eq!(
        seg(
            "riazi-2005-table-3.9-daubert-sd-tbp.csv",
            &[&ic::DAUBERT_SD_TBP[..], &[ic::DAUBERT_SD_TBP_SEGMENT_7_UNUSED]].concat()
        ),
        7
    );
    assert_eq!(seg("riazi-2005-table-3.11-daubert-sd-d86.csv", &ic::DAUBERT_SD_D86), 6);
}

/// Table 3.7 against the second witness (D177): API Technical Data Book, Procedure 3A1.1 (TDB-3 ballot draft, p. 11), constants for
/// degrees F. `Y = A X^B` in F is `A x 1.8^(B - 1)` in K. The printed 0.1403 fails it by 24 %.
#[test]
fn table_3_7_agrees_with_the_api_data_book() {
    let api = [
        (0.11798, 1.6606),
        (3.0419, 0.75497),
        (2.5282, 0.82002),
        (3.0305, 0.80076),
        (4.9004, 0.71644),
        (7.4012, 0.60244),
    ];
    for ((a, b), c) in api.into_iter().zip(ic::DAUBERT_D86_TBP) {
        let k = a * fs_numerics::math::pow(1.8, b - 1.0);
        assert!((k - c.2).abs() <= 0.51e-4 && (b - c.3).abs() <= 0.51e-4, "{c:?}: {k}");
    }
}

/// The worked example of Procedure 3A1.1 (same draft, p. 14), degrees F, printed to 0.1. The 100 % end is not in it: 520 F of D86 is
/// this test's, its TBP by the printed equation.
#[test]
fn api_d86_example() {
    let k = |f: f64| (f - 32.0) / 1.8 + 273.15;
    let d86 = [
        (10.0, 350.0),
        (30.0, 380.0),
        (50.0, 404.0),
        (70.0, 433.0),
        (90.0, 469.0),
        (100.0, 520.0),
    ]
    .map(|(p, t)| (p, k(t)));
    let tbp = ic::daubert_d86_to_tbp(&d86, &mut Vec::new()).unwrap();
    let end = 496.7 + 0.11798 * fs_numerics::math::pow(51.0, 1.6606);
    let want = [316.5, 372.6, 411.2, 451.2, 496.7, end];
    for ((p, t), w) in tbp.iter().zip(want) {
        let f = (t - 273.15) * 1.8 + 32.0;
        assert!((f - w).abs() < 0.15, "{p} %: {f:.2} against {w:.2}");
    }
}

/// Eq. 3.34's 0-10 % difference against the API's Figure 3A2.1 (same draft, p. 16), read to about 2 F.
#[test]
fn d1160_start_follows_the_api_chart() {
    for (x, y) in [
        (20.0, 40.0),
        (40.0, 70.0),
        (60.0, 92.0),
        (80.0, 108.0),
        (100.0, 122.0),
        (120.0, 132.0),
    ] {
        let d = [(0.0, 500.0 - x / 1.8), (10.0, 500.0), (30.0, 540.0), (50.0, 570.0)];
        let t = ic::edmister_okamoto_d1160_to_tbp_10mmhg(&d).unwrap();
        assert!(((t[1].1 - t[0].1) * 1.8 - y).abs() < 2.0, "{x} F: {t:?}");
    }
    // Beyond the chart the 0 % point is left out.
    let d = [(0.0, 430.0), (10.0, 500.0), (30.0, 540.0), (50.0, 570.0)];
    assert_eq!(ic::edmister_okamoto_d1160_to_tbp_10mmhg(&d).unwrap()[0].0, 10.0);
}
