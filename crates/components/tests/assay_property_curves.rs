//! SG and MW curves in cutting (task M5A-2, D154 Q-E7, coordinator's rulings Q-E10 to Q-E13, all (a)): percents on
//! the curve's basis; cut averages consistent in mass and moles on every basis; the Watson K solved over the cuts no
//! SG curve covers, with its guard; no extrapolation.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::panic, reason = "test file")]

use fs_components::assay::Basis;
use fs_components::assay::curve::{Ends, WorkingCurve};
use fs_components::assay::cut::{CutBy, CutRequest, CutResult, M_MW_CURVE, M_SG_CURVE, M_SG_ONE_KW, cut_curve};
use fs_numerics::math;

fn curve() -> WorkingCurve {
    let pts = [
        (0.0, 300.0),
        (10.0, 360.0),
        (30.0, 450.0),
        (50.0, 540.0),
        (70.0, 640.0),
        (90.0, 760.0),
        (100.0, 850.0),
    ];
    WorkingCurve::build(&pts, Ends::AsGiven, false).unwrap()
}

/// Linear SG 0.70 to 1.00 and MW 100 to 500 over 0-100 % (s = a + b x, m = c + d x).
const S: (f64, f64) = (0.70, 0.003);
const M: (f64, f64) = (100.0, 4.0);

fn req(sg: Vec<(f64, f64)>, mw: Vec<(f64, f64)>, bulk: Option<f64>) -> CutRequest {
    CutRequest {
        name: "p".into(),
        cuts: CutBy::Count(10),
        bulk_sg: bulk,
        sg_curve: sg,
        mw_curve: mw,
        ..Default::default()
    }
}

type Curve = Vec<(f64, f64)>;

fn full() -> (Curve, Curve) {
    (
        vec![(0.0, S.0), (100.0, S.0 + 100.0 * S.1)],
        vec![(0.0, M.0), (100.0, M.0 + 100.0 * M.1)],
    )
}

fn has(r: &CutResult, code: &str) -> bool {
    r.warnings.iter().any(|w| w.code == code)
}

/// Integrals over 0-100 % of the linear curves, per unit curve amount (/100).
fn int_s() -> f64 {
    (S.0 * 100.0 + S.1 * 5000.0) / 100.0
}
fn int_m() -> f64 {
    (M.0 * 100.0 + M.1 * 5000.0) / 100.0
}
fn int_inv(a: f64, b: f64) -> f64 {
    math::ln((a + 100.0 * b) / a) / b / 100.0
}
/// int (a + b x) / (c + d x) dx over 0-100, /100.
fn int_ratio(a: f64, b: f64, c: f64, d: f64) -> f64 {
    ((b / d) * 100.0 + (a - b * c / d) / d * math::ln((c + 100.0 * d) / c)) / 100.0
}

/// Q-E11 (a): the cuts' volume, mass and moles add up exactly to the curve's, on each basis.
#[test]
fn cut_averages_conserve_mass_volume_and_moles() {
    let (sg, mw) = full();
    for basis in [Basis::Volume, Basis::Mass, Basis::Mole] {
        let r = cut_curve(&curve(), basis, &req(sg.clone(), mw.clone(), None)).unwrap();
        assert!(r.cut_watson_k.is_none());
        let x: Vec<f64> = r
            .cuts
            .iter()
            .map(|c| (c.end_percent - c.start_percent) / 100.0)
            .collect();
        let sum = |f: &dyn Fn(usize) -> f64| (0..x.len()).map(f).sum::<f64>();
        let (got, want) = match basis {
            // Mass per volume, moles per volume.
            Basis::Volume => (
                [
                    sum(&|i| x[i] * r.cuts[i].sg),
                    sum(&|i| x[i] * r.cuts[i].sg / r.cuts[i].molar_mass),
                ],
                [int_s(), int_ratio(S.0, S.1, M.0, M.1)],
            ),
            // Volume per mass, moles per mass.
            Basis::Mass => (
                [sum(&|i| x[i] / r.cuts[i].sg), sum(&|i| x[i] / r.cuts[i].molar_mass)],
                [int_inv(S.0, S.1), int_inv(M.0, M.1)],
            ),
            // Mass per mole, volume per mole.
            Basis::Mole => (
                [
                    sum(&|i| x[i] * r.cuts[i].molar_mass),
                    sum(&|i| x[i] * r.cuts[i].molar_mass / r.cuts[i].sg),
                ],
                [int_m(), int_ratio(M.0, M.1, S.0, S.1)],
            ),
        };
        for (g, w) in got.iter().zip(want) {
            assert!((g / w - 1.0).abs() < 1e-12, "{basis:?}: {g} against {w}");
        }
        for c in &r.cuts {
            assert!(c.methods.contains(&("specificGravity", M_SG_CURVE)));
            assert!(c.methods.contains(&("molecularWeight", M_MW_CURVE)));
        }
    }
}

/// Q-E12 (a): the SG curve covers every cut, so the bulk SG is compared only; without a bulk SG it is not needed.
#[test]
fn full_coverage_compares_bulk_sg() {
    let (sg, _) = full();
    let r = cut_curve(&curve(), Basis::Volume, &req(sg.clone(), vec![], Some(0.80))).unwrap();
    assert!(r.cut_watson_k.is_none() && has(&r, "bulk-sg-compared"));
    assert!((r.sg_curve_material - int_s()).abs() < 1e-13, "{}", r.sg_curve_material);
    assert!(r.bulk_watson_k.is_finite());
    let r = cut_curve(&curve(), Basis::Volume, &req(sg, vec![], None)).unwrap();
    assert!(!has(&r, "bulk-sg-compared"));
}

/// Q-E12, Q-E13 (a): an SG curve over 0-50 % fixes the cuts it covers entirely; the rest (including the one
/// straddling 50 %) take one Watson K solved so that the bulk SG is reproduced; a warning names them.
#[test]
fn partial_coverage_solves_kw_over_the_rest() {
    let sg = vec![(0.0, 0.70), (50.0, 0.85)];
    let r = cut_curve(&curve(), Basis::Volume, &req(sg.clone(), vec![], Some(0.86))).unwrap();
    assert!(r.cut_watson_k.is_some() && has(&r, "sg-curve-not-covering"));
    assert!((r.sg_curve_material - 0.86).abs() < 1e-12);
    let mut seen = (false, false);
    for c in &r.cuts {
        if c.end_percent <= 50.0 + 1e-9 {
            assert!(c.methods.contains(&("specificGravity", M_SG_CURVE)), "{}", c.name);
            let want = 0.70 + 0.003 * 0.5 * (c.start_percent + c.end_percent);
            assert!((c.sg - want).abs() < 1e-13);
            seen.0 = true;
        } else {
            assert!(c.methods.contains(&("specificGravity", M_SG_ONE_KW)), "{}", c.name);
            seen.1 = true;
        }
    }
    assert!(seen.0 && seen.1);
    // Without a bulk SG the uncovered cuts have no Kw: refused.
    assert!(cut_curve(&curve(), Basis::Volume, &req(sg, vec![], None)).is_err());
}

/// Q-E12 guard: a bulk SG the SG curve cannot be reconciled with needs an unphysical Kw: refused, naming the cause.
#[test]
fn inconsistent_bulk_sg_is_refused() {
    let sg = vec![(0.0, 0.70), (50.0, 0.85)];
    for bulk in [0.70, 1.05] {
        let e = cut_curve(&curve(), Basis::Volume, &req(sg.clone(), vec![], Some(bulk))).unwrap_err();
        let msg = e.to_string();
        assert!(msg.contains("inconsistent with the SG curve"), "{bulk}: {msg}");
    }
}

/// An open curve whose SG curve covers every cut has no Kw for a Kw-equal residue: refused unless its MW is given.
#[test]
fn residue_without_kw_needs_its_mw() {
    let w = WorkingCurve::build(&[(0.0, 300.0), (40.0, 450.0), (80.0, 640.0)], Ends::AsGiven, false).unwrap();
    let mut q = req(vec![(0.0, 0.72), (80.0, 0.90)], vec![], None);
    q.residue_sg = Some(0.98);
    assert!(
        cut_curve(&w, Basis::Volume, &q)
            .unwrap_err()
            .to_string()
            .contains("residue MW")
    );
    q.residue_mw = Some(600.0);
    let r = cut_curve(&w, Basis::Volume, &q).unwrap();
    assert!(r.cuts.last().unwrap().residue);
}

/// Malformed curves are refused.
#[test]
fn bad_property_curves_are_refused() {
    for sg in [
        vec![(10.0, 0.8)],
        vec![(10.0, 0.8), (5.0, 0.9)],
        vec![(0.0, 0.8), (50.0, -1.0)],
    ] {
        assert!(cut_curve(&curve(), Basis::Volume, &req(sg, vec![], Some(0.85))).is_err());
    }
}
