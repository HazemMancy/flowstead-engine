//! The residue lump of an open-ended curve (D154 Q-E1 (a)) and the start at the heaviest light end (D154 Q-E2 (a)).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::panic)]

use fs_components::assay::curve::{Ends, WorkingCurve};
use fs_components::assay::cut::{
    CutBy, CutRequest, LightEndsInput, M_RES_KW_EQUAL, M_RES_TB_FROM_MW, M_USER, cut_curve, start_at_light_ends,
};
use fs_components::assay::{AssayError, Basis};
use fs_components::{Database, riazi_daubert_api_mw};

/// A crude TBP (percent, K) ending at 90 %: the residue is the last 10 %.
const OPEN: [(f64, f64); 6] = [
    (0.0, 300.0),
    (10.0, 360.0),
    (30.0, 450.0),
    (50.0, 540.0),
    (70.0, 640.0),
    (90.0, 760.0),
];

fn open() -> WorkingCurve {
    WorkingCurve::build(&OPEN, Ends::AsGiven, false).unwrap()
}

fn req(residue_sg: Option<f64>, residue_mw: Option<f64>) -> CutRequest {
    CutRequest {
        name: "c".into(),
        cuts: CutBy::Count(6),
        bulk_sg: Some(0.86),
        residue_sg,
        residue_mw,
        ..Default::default()
    }
}

fn sum(v: impl Iterator<Item = f64>) -> f64 {
    fs_numerics::sum(&v.collect::<Vec<_>>())
}

#[test]
fn residue_takes_the_cuts_watson_k_without_its_mw() {
    // On a mole curve the 10 % residue is a smaller volume share: a heavier bulk keeps one solution.
    for (basis, bulk) in [(Basis::Volume, 0.86), (Basis::Mass, 0.86), (Basis::Mole, 0.9)] {
        let mut q = req(Some(0.98), None);
        q.bulk_sg = Some(bulk);
        let r = cut_curve(&open(), basis, &q).unwrap();
        assert_eq!(r.cuts.len(), 7);
        let res = r.cuts.last().unwrap();
        assert!(res.residue && res.end_temperature.is_none() && res.name.starts_with("RES[c]"));
        assert!(r.cuts[..6].iter().all(|c| !c.residue && c.end_temperature.is_some()));
        // Tb = (Kw SG)^3 / 1.8 with the cuts' Kw; SG as given; M by Eq. 2.51.
        let kw_sg = r.cut_watson_k.unwrap() * 0.98;
        assert!((kw_sg * kw_sg * kw_sg / 1.8 / res.tb - 1.0).abs() < 1e-13);
        assert_eq!(res.sg, 0.98);
        assert!((res.molar_mass / riazi_daubert_api_mw(res.tb, 0.98) - 1.0).abs() < 1e-13);
        assert!(res.tb > 760.0 && res.start_temperature == 760.0 && res.start_percent == 90.0);
        assert!(res.methods.contains(&("normalBoilingPoint", M_RES_KW_EQUAL)));
        assert!(res.methods.contains(&("specificGravity", M_USER)));
        // The residue is 10 % on the curve basis; fractions close; bulk SG reproduced with the residue in it.
        let on_basis = match basis {
            Basis::Volume => res.volume_fraction,
            Basis::Mass => res.mass_fraction,
            Basis::Mole => res.mole_fraction,
        };
        assert!((on_basis - 0.1).abs() < 1e-13, "{basis:?} {on_basis}");
        for f in [
            sum(r.cuts.iter().map(|c| c.volume_fraction)),
            sum(r.cuts.iter().map(|c| c.mass_fraction)),
            sum(r.cuts.iter().map(|c| c.mole_fraction)),
        ] {
            assert!((f - 1.0).abs() < 1e-13);
        }
        assert!((r.sg_curve_material - bulk).abs() < 1e-13);
        assert!(r.warnings.iter().any(|w| w.code == "residue-tb-kw-equal"));
    }
}

#[test]
fn residue_tb_follows_from_its_mw() {
    let r = cut_curve(&open(), Basis::Volume, &req(Some(0.98), Some(600.0))).unwrap();
    let res = r.cuts.last().unwrap();
    assert!(res.residue);
    assert!((res.molar_mass - 600.0).abs() < 1e-12);
    assert!((riazi_daubert_api_mw(res.tb, 0.98) / 600.0 - 1.0).abs() < 1e-12);
    assert!(res.methods.contains(&("normalBoilingPoint", M_RES_TB_FROM_MW)));
    assert!(res.methods.contains(&("molecularWeight", M_USER)));
    assert!(!r.warnings.iter().any(|w| w.code == "residue-tb-kw-equal"));
    assert!((r.sg_curve_material - 0.86).abs() < 1e-13);
    // The residue lump lies outside Table 2.16's ranges: warned (D154 Q-E3).
    assert!(
        r.warnings
            .iter()
            .any(|w| w.code == "pseudo-outside-correlation-range" && w.message.contains("RES["))
    );
}

#[test]
fn residue_refusals() {
    let refused = |q: &CutRequest, w: &WorkingCurve| {
        let e = cut_curve(w, Basis::Volume, q).unwrap_err();
        assert!(
            matches!(e, AssayError::Refused { .. } | AssayError::Cutting { .. }),
            "{e:?}"
        );
    };
    // Open without residue SG; residue given for a closed curve; residue lighter than the curve's end.
    refused(&req(None, None), &open());
    refused(&req(None, Some(600.0)), &open());
    let mut closed = OPEN.to_vec();
    closed.push((100.0, 850.0));
    let closed = WorkingCurve::build(&closed, Ends::AsGiven, false).unwrap();
    refused(&req(Some(0.98), None), &closed);
    refused(&req(Some(0.98), Some(150.0)), &open());
    // A residue taking the cuts' Kw on a mole curve: the balance can fold back (two Kw values here) or have no
    // solution with the residue boiling between the curve's end and 1500 K; both refused, never a pick.
    for (bulk, what) in [(0.86, "ambiguous"), (0.83, "no Watson K")] {
        let mut q = req(Some(0.98), None);
        q.bulk_sg = Some(bulk);
        let e = cut_curve(&open(), Basis::Mole, &q).unwrap_err().to_string();
        assert!(e.contains(what), "{e}");
    }
    assert!(matches!(
        cut_curve(&open(), Basis::Volume, &req(Some(-1.0), None)),
        Err(AssayError::Invalid { .. })
    ));
}

#[test]
fn start_at_the_heaviest_light_end() {
    let headless: Vec<(f64, f64)> = OPEN[1..].to_vec();
    let le = LightEndsInput {
        items: vec![
            ("propane".into(), 0.01),
            ("n-pentane".into(), 0.02),
            ("n-butane".into(), 0.015),
        ],
        basis: Basis::Volume,
        in_curve: false,
    };
    let ((p, t), w) = start_at_light_ends(&headless, &le).unwrap();
    let pentane = Database::builtin().find("n-pentane").unwrap().tb.unwrap().value;
    assert_eq!((p, t), (0.0, pentane));
    assert_eq!(w.code, "start-at-heaviest-light-end");
    // Refused: light ends in the curve; a curve with its 0 % point; first point below the heaviest light end.
    let mut inside = le.clone();
    inside.in_curve = true;
    assert!(start_at_light_ends(&headless, &inside).is_err());
    assert!(start_at_light_ends(&OPEN, &le).is_err());
    assert!(start_at_light_ends(&[(5.0, 300.0), (50.0, 500.0), (100.0, 800.0)], &le).is_err());
    assert!(start_at_light_ends(&headless, &LightEndsInput::default()).is_err());
}
