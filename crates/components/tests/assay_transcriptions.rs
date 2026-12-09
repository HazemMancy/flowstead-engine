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
    assert_eq!(seg("riazi-2005-table-3.7-daubert-d86-tbp.csv", &ic::DAUBERT_D86_TBP), 6);
    assert_eq!(
        seg(
            "riazi-2005-table-3.9-daubert-sd-tbp.csv",
            &[&ic::DAUBERT_SD_TBP[..], &[ic::DAUBERT_SD_TBP_SEGMENT_7_UNUSED]].concat()
        ),
        7
    );
    assert_eq!(seg("riazi-2005-table-3.11-daubert-sd-d86.csv", &ic::DAUBERT_SD_D86), 6);
}
