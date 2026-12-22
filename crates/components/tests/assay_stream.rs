//! A stream's TBP from its components and the inverse conversions (task M5A-5, D157).

#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    reason = "test file; plateaus and transcriptions are exact"
)]

use fs_components::Database;
use fs_components::assay::cut::{HYDROCARBON_SG, light_end_sg, table_2_1_sg};
use fs_components::assay::interconvert as ic;
use fs_components::assay::stream::{Cell, CurveEnd, CurvePoint, END_SPAN_MAX_K, PartKind, StreamPart, StreamTbp};
use fs_components::assay::{AssayError, Basis};

fn cut(tb: f64, volume: f64) -> StreamPart {
    StreamPart {
        tb,
        molar_mass: 100.0,
        sg: 0.8,
        moles: volume * 0.8 / 100.0,
        kind: PartKind::Cut,
    }
}

fn pure(tb: f64, volume: f64, light_end: bool) -> StreamPart {
    StreamPart {
        kind: PartKind::Compound { light_end },
        ..cut(tb, volume)
    }
}

fn t(s: &StreamTbp, p: f64) -> f64 {
    s.at(Basis::Volume, p).unwrap().temperature().unwrap()
}

#[test]
fn hydrocarbon_sg_matches_the_transcription() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../data/petroleum/riazi-2005-table-2.1-hydrocarbon-sg.csv");
    let text = std::fs::read_to_string(path).unwrap();
    let rows: Vec<Vec<&str>> = text.lines().skip(1).map(|l| l.split(',').collect()).collect();
    assert_eq!(rows.len(), HYDROCARBON_SG.len());
    for (r, c) in rows.iter().zip(HYDROCARBON_SG) {
        assert_eq!((r[0], r[3].parse::<f64>().unwrap()), c);
        assert!(light_end_sg(c.0).is_none(), "{} is in both tables", c.0);
        assert_eq!(table_2_1_sg(c.0), Some(c.1));
        // The row is the right compound: the printed Tb is the database's.
        let tb = Database::builtin().find(c.0).unwrap().tb.as_ref().unwrap().value;
        assert!(
            (r[2].parse::<f64>().unwrap() + 273.15 - tb).abs() < 0.6,
            "{} {tb}",
            r[1]
        );
    }
}

/// Both branches of a cell: ends, mean (midpoint rule) and rise.
#[test]
fn cells_keep_their_ends_and_mean() {
    for (tl, tr, tb) in [
        (400.0, 440.0, 420.0),
        (400.0, 440.0, 414.0),
        (400.0, 440.0, 407.0),
        (400.0, 440.0, 434.0),
    ] {
        let c = Cell { tl, tr, tb };
        assert!((c.temperature(0.0) - tl).abs() < 1e-12 && (c.temperature(1.0) - tr).abs() < 1e-12);
        let n = 200_000;
        let v: Vec<f64> = (0..n)
            .map(|i| c.temperature((f64::from(i) + 0.5) / f64::from(n)))
            .collect();
        assert!(v.windows(2).all(|w| w[1] >= w[0]));
        let mean = fs_numerics::sum(&v) / f64::from(n);
        assert!((mean - tb).abs() < 2e-3, "{tb} {mean}");
    }
}

/// Equal cuts on a straight line give the line back, ends included.
#[test]
fn a_straight_line_is_exact() {
    let parts: Vec<_> = (0..8).map(|i| cut(405.0 + 10.0 * f64::from(i), 1.0)).collect();
    let s = StreamTbp::build(&parts, END_SPAN_MAX_K).unwrap();
    for i in 0..=100 {
        let p = f64::from(i);
        assert!((t(&s, p) - (400.0 + 0.8 * p)).abs() < 1e-9, "{p}");
    }
}

/// A trace compound inside a cut's range leaves the cuts' curve as it was (D157 Q-I2, Q-I3).
#[test]
fn a_trace_compound_does_not_move_the_cuts() {
    let mut parts: Vec<_> = (0..6).map(|i| cut(410.0 + 20.0 * f64::from(i), 1.0)).collect();
    let plain = StreamTbp::build(&parts, END_SPAN_MAX_K).unwrap();
    parts.push(pure(447.0, 6e-6, false));
    let with = StreamTbp::build(&parts, END_SPAN_MAX_K).unwrap();
    assert_eq!(plain.cells, with.cells);
    for i in 0..=100 {
        assert!((t(&plain, f64::from(i)) - t(&with, f64::from(i))).abs() < 1e-3);
    }
    // A large plateau there is flat at its Tb, and the curve still never falls.
    parts.push(pure(447.0, 6.0, false));
    let s = StreamTbp::build(&parts, END_SPAN_MAX_K).unwrap();
    assert_eq!(t(&s, 50.0), 447.0);
    let v: Vec<f64> = (0..=200).map(|i| t(&s, 0.5 * f64::from(i))).collect();
    assert!(v.windows(2).all(|w| w[1] >= w[0]));
}

/// Two assays blended: equal and interleaved Tb. Equal ones are one cut; order and splitting change no bit.
#[test]
fn equal_and_interleaved_boiling_points() {
    let a = [cut(400.0, 1.0), cut(430.0, 2.0), cut(460.0, 1.0)];
    let b = [cut(400.0, 0.5), cut(431.0, 0.2), cut(480.0, 1.0)];
    let mut p: Vec<_> = a.iter().chain(&b).copied().collect();
    let s = StreamTbp::build(&p, END_SPAN_MAX_K).unwrap();
    assert_eq!(s.cells.len(), 5);
    let v: Vec<f64> = (0..=200).map(|i| t(&s, 0.5 * f64::from(i))).collect();
    assert!(v.windows(2).all(|w| w[1] >= w[0]));
    p.reverse();
    assert_eq!(StreamTbp::build(&p, END_SPAN_MAX_K).unwrap(), s);
}

/// D157 Q-I4: the reported bounds hold the curve, the inner boundary is not an estimate, and above the span limit
/// the points inside the end cut are left out while the boundary stays.
#[test]
fn end_cuts() {
    let parts = [cut(400.0, 1.0), cut(430.0, 1.0), cut(460.0, 1.0), cut(500.0, 1.0)];
    let s = StreamTbp::build(&parts, END_SPAN_MAX_K).unwrap();
    for i in 0..=100 {
        let p = f64::from(i);
        match s.at(Basis::Volume, p).unwrap() {
            CurvePoint::End { t, end, low, high, gap } => {
                assert!(
                    low.is_none_or(|l| l <= t + 1e-9) && high.is_none_or(|h| h >= t - 1e-9),
                    "{p}"
                );
                assert!(gap.is_none());
                assert_eq!(end, if p < 50.0 { CurveEnd::Light } else { CurveEnd::Heavy });
                assert_eq!((low.is_none(), high.is_none()), (p == 0.0, p == 100.0));
            }
            CurvePoint::Inside { .. } => assert!((25.0..=75.0).contains(&p), "{p}"),
            CurvePoint::LeftOut { .. } => panic!("{p}"),
        }
    }
    // The bound at the heavy end: T0 + (M - T0) / (1 - f), at f = 0.4 of the last cut.
    let c = *s.cells.last().unwrap();
    let CurvePoint::End { high, .. } = s.at(Basis::Volume, 85.0).unwrap() else {
        panic!()
    };
    assert!((high.unwrap() - (c.tl + (500.0 - c.tl) / 0.6)).abs() < 1e-9);

    let residue = [cut(400.0, 1.0), cut(430.0, 1.0), cut(460.0, 1.0), cut(700.0, 1.0)];
    let s = StreamTbp::build(&residue, END_SPAN_MAX_K).unwrap();
    assert!(s.at(Basis::Volume, 75.0).unwrap().temperature().is_some());
    for p in [76.0, 90.0, 100.0] {
        let q = s.at(Basis::Volume, p).unwrap();
        assert_eq!(q, CurvePoint::LeftOut { end: CurveEnd::Heavy });
    }
    let one = StreamTbp::build(&[cut(500.0, 1.0)], END_SPAN_MAX_K).unwrap();
    assert_eq!(
        one.at(Basis::Volume, 50.0).unwrap(),
        CurvePoint::LeftOut { end: CurveEnd::Only }
    );
}

/// Points between cuts whose Tb differ by more than the span limit, or in an interior cut wider than it, are marked
/// with the two neighbours; plateaus and close cuts are not (D157, gap ruling).
#[test]
fn far_apart_cuts_are_marked() {
    let near = [cut(400.0, 1.0), cut(430.0, 1.0), cut(460.0, 1.0), cut(500.0, 1.0)];
    let marks = |parts: &[StreamPart]| -> Vec<(f64, f64, f64)> {
        let s = StreamTbp::build(parts, END_SPAN_MAX_K).unwrap();
        (0..=100)
            .filter_map(|i| {
                let p = f64::from(i);
                s.at(Basis::Volume, p).unwrap().gap().map(|g| (p, g.below, g.above))
            })
            .collect()
    };
    assert!(marks(&near).is_empty());
    let far = [cut(400.0, 1.0), cut(420.0, 1.0), cut(600.0, 1.0), cut(620.0, 1.0)];
    let m = marks(&far);
    assert!(m.iter().any(|q| q.0 == 50.0 && (q.1, q.2) == (420.0, 600.0)), "{m:?}");
    assert!(m.iter().all(|q| q.0 > 25.0 && q.0 < 75.0), "{m:?}");
    // Compounds have no range to be uncertain about.
    assert!(marks(&[pure(400.0, 1.0, false), pure(600.0, 1.0, false)]).is_empty());
}

#[test]
fn invalid_parts_and_percents_are_refused() {
    let bad = |f: fn(&mut StreamPart)| {
        let mut p = cut(400.0, 1.0);
        f(&mut p);
        StreamTbp::build(&[p], END_SPAN_MAX_K).unwrap_err()
    };
    assert!(matches!(bad(|p| p.tb = 0.0), AssayError::Invalid { .. }));
    assert!(matches!(bad(|p| p.sg = f64::NAN), AssayError::Invalid { .. }));
    assert!(matches!(bad(|p| p.molar_mass = -1.0), AssayError::Invalid { .. }));
    assert!(matches!(bad(|p| p.moles = -1.0), AssayError::Invalid { .. }));
    assert!(matches!(bad(|p| p.moles = 0.0), AssayError::Missing { .. }));
    let s = StreamTbp::build(&[pure(400.0, 1.0, false)], END_SPAN_MAX_K).unwrap();
    assert!(s.at(Basis::Volume, 101.0).is_err() && s.at(Basis::Volume, f64::NAN).is_err());
}

fn rising(t0: f64, step: f64, pcts: &[f64]) -> Vec<(f64, f64)> {
    pcts.iter().map(|&p| (p, t0 + step * p)).collect()
}

/// Every limit of the inverted methods leaves out what is beyond it, with the reason.
#[test]
fn inverse_limits() {
    let mut w = Vec::new();
    // D86: 50 % point above 315 C, below the equation's origin, and missing.
    assert!(ic::daubert_tbp_to_d86(&rising(600.0, 1.0, &ic::DAUBERT_D86_PCTS), &mut w).is_err());
    assert!(ic::daubert_tbp_to_d86(&rising(200.0, 0.5, &ic::DAUBERT_D86_PCTS), &mut w).is_err());
    assert!(ic::daubert_tbp_to_d86(&[(0.0, 400.0)], &mut w).is_err());
    assert!(w.is_empty());
    // Between 250 and 315 C: given, with the extrapolation warning.
    let r = ic::daubert_tbp_to_d86(&rising(520.0, 1.0, &ic::DAUBERT_D86_PCTS), &mut w).unwrap();
    assert_eq!(
        (r.points.len(), r.left_out.len(), w[0].code),
        (7, 0, "daubert-extrapolated")
    );
    // A 10-0 % difference above the method's 55 C: the 0 % point goes, the rest stays.
    let mut p = rising(400.0, 1.0, &ic::DAUBERT_D86_PCTS);
    p[0].1 = 250.0;
    let r = ic::daubert_tbp_to_d86(&p, &mut w).unwrap();
    assert_eq!((r.points[0].0, r.points.len()), (10.0, 6));
    assert!(
        r.left_out[0].contains("0 % and below") && r.left_out[0].contains("maximum 55 C"),
        "{r:?}"
    );
    // A missing 100 % point stops the chain there.
    let r = ic::daubert_tbp_to_d86(&rising(400.0, 1.0, &ic::DAUBERT_D86_PCTS[..6]), &mut w).unwrap();
    assert_eq!(r.points.last().unwrap().0, 90.0);
    assert!(r.left_out[0].contains("no point"), "{r:?}");
    // Riazi-Daubert, point by point (Table 3.2: D86 at 0 % between 20 and 320 C).
    let r = ic::riazi_daubert_tbp_to_d86(&[(0.0, 270.0), (50.0, 450.0)]);
    assert_eq!(r.points.len(), 1);
    assert!(r.left_out[0].contains("outside 20 to 320 C"), "{r:?}");
    // D2887: TBP 50 % between 120 and 370 C.
    assert!(ic::daubert_tbp_to_sd(&rising(300.0, 1.0, &ic::DAUBERT_SD_PCTS)).is_err());
    assert!(ic::daubert_tbp_to_sd(&[(10.0, 400.0)]).is_err());
    // D1160: 50 % point at or below 478 K (D151 Q-C2), points below it, and a difference under 0.3 K.
    assert!(ic::tbp_to_d1160_10mmhg(&rising(400.0, 1.0, &ic::D1160_PCTS), 0.9).is_err());
    let r = ic::tbp_to_d1160_10mmhg(&rising(460.0, 1.0, &ic::D1160_PCTS), 0.9).unwrap();
    assert_eq!(r.points[0].0, 30.0);
    assert!(r.left_out[0].contains("478 K"), "{r:?}");
    let r = ic::tbp_to_d1160_10mmhg(&rising(600.0, 0.001, &ic::D1160_PCTS), 0.9).unwrap();
    assert_eq!(r.points[0].0, 50.0);
    assert!(r.left_out[0].contains("0.3 K"), "{r:?}");
}
