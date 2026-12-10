//! Cutting the working curve (task M5A-2, D154): transcriptions, the book's worked PNA example, the Tb-equivalent
//! carbon number, the cutting identities and the refusals.

#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    reason = "test file; transcribed constants are compared exactly"
)]

use fs_components::assay::curve::{Ends, WorkingCurve};
use fs_components::assay::cut::{
    CutBy, CutRequest, LIGHT_END_SG, LightEndsInput, M_CARBON_NUMBER, M_CARBON_NUMBER_CAPPED, cut_carbon_number,
    cut_curve, pna, tb_equivalent_carbon_number, tb_of_n_c40,
};
use fs_components::assay::{AssayError, Basis};
use fs_components::{Database, Grade};

fn csv(name: &str) -> Vec<Vec<String>> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../data/petroleum")
        .join(name);
    std::fs::read_to_string(&path)
        .unwrap()
        .lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split(',').map(|s| s.trim().to_string()).collect())
        .collect()
}

#[test]
fn light_end_sg_matches_the_transcription() {
    let t = csv("riazi-2005-table-2.1-light-ends-sg.csv");
    assert_eq!(t.len(), LIGHT_END_SG.len());
    for (r, c) in t.iter().zip(LIGHT_END_SG) {
        assert_eq!((r[0].as_str(), r[2].parse::<f64>().unwrap()), c);
        // Every light end is a database compound.
        assert!(Database::builtin().find(c.0).is_some(), "{}", c.0);
    }
}

/// [R05] Example 3.16 (p. 126): Tb 50.5 C, SG 0.646, M 84.3 (the example's value; it is Eq. 2.50's, not Eq. 2.51's
/// 76.6 as the text says, D154): I 0.2216, xP 0.96, xN 0.083, xA negative, so 92 / 8 / 0 after normalising.
#[test]
fn pna_reproduces_example_3_16() {
    let p = pna(273.15 + 50.5, 0.646, 84.3).unwrap();
    assert!(p.clipped);
    assert_eq!(p.aromatics, 0.0);
    // Book: xP = 0.96 / (0.96 + 0.083) = 0.92 to the printed two digits.
    assert!((p.paraffins - 0.92).abs() < 0.005, "{p:?}");
    assert!((p.naphthenes - 0.08).abs() < 0.005, "{p:?}");
    assert!((p.paraffins + p.naphthenes + p.aromatics - 1.0).abs() < 1e-15);
}

/// [R05] Eq. 2.49 against the n-alkane Tb of Table 2.1 (p. 38, C): n-C5 36.1, n-C10 174.2, n-C15 270.7, n-C20
/// 343.8, n-C22 368.6; and n-C36 770.1 K (Table 2.13, p. 67). The carbon numbers agree within 0.1. Table 2.13's n-C25
/// (683.2 K) and n-C30 (729.3 K) are 8 K and 6 K above Eq. 2.42 and above Table 2.1's trend; not used (D154).
#[test]
fn tb_equivalent_carbon_number_of_n_alkanes() {
    for (n, tb) in [
        (5.0, 273.15 + 36.1),
        (10.0, 273.15 + 174.2),
        (15.0, 273.15 + 270.7),
        (20.0, 273.15 + 343.8),
        (22.0, 273.15 + 368.6),
        (36.0, 770.1),
    ] {
        let c = tb_equivalent_carbon_number(tb).unwrap();
        assert!((c - n).abs() < 0.1, "C{n}: {c}");
    }
    assert!(tb_equivalent_carbon_number(1070.0).is_none());
}

/// D154 Q-E8 (a): Eq. 2.49 up to n-C40's Tb, then 40 with its own method id, never `None` up to and past 1070 K.
#[test]
fn carbon_number_capped_at_c40() {
    let t40 = tb_of_n_c40();
    assert!((tb_equivalent_carbon_number(t40).unwrap() - 40.0).abs() < 1e-9);
    let (n, id) = cut_carbon_number(t40 - 1.0).unwrap();
    assert!(n < 40.0 && id == M_CARBON_NUMBER);
    for tb in [t40 + 1e-6, 900.0, 1069.0, 1070.0, 1400.0] {
        assert_eq!(cut_carbon_number(tb), Some((40.0, M_CARBON_NUMBER_CAPPED)), "{tb}");
    }
    // The divergence the cap removes (D154 Q-E8): N 62.5 at 900 K, 113 at 1000 K.
    assert!((tb_equivalent_carbon_number(900.0).unwrap() - 62.5).abs() < 0.5);
    assert!((tb_equivalent_carbon_number(1000.0).unwrap() - 113.0).abs() < 1.0);
}

/// A synthetic whole-crude TBP (volume %, K) with 0 % and 100 % points.
fn crude() -> Vec<(f64, f64)> {
    vec![
        (0.0, 300.0),
        (10.0, 360.0),
        (30.0, 450.0),
        (50.0, 540.0),
        (70.0, 640.0),
        (90.0, 760.0),
        (100.0, 850.0),
    ]
}

fn curve() -> WorkingCurve {
    WorkingCurve::build(&crude(), Ends::AsGiven, false).unwrap()
}

fn req(cuts: CutBy) -> CutRequest {
    CutRequest {
        name: "t".into(),
        cuts,
        bulk_sg: Some(0.85),
        ..Default::default()
    }
}

#[test]
fn identities_volume_basis() {
    let w = curve();
    for n in [2, 5, 10, 23, 50] {
        let r = cut_curve(&w, Basis::Volume, &req(CutBy::Count(n))).unwrap();
        assert_eq!(r.cuts.len(), n);
        let sum: f64 = r.cuts.iter().map(|c| c.volume_fraction).sum();
        assert!((sum - 1.0).abs() < 1e-13);
        let sm: f64 = r.cuts.iter().map(|c| c.mass_fraction).sum();
        let sn: f64 = r.cuts.iter().map(|c| c.mole_fraction).sum();
        assert!((sm - 1.0).abs() < 1e-13 && (sn - 1.0).abs() < 1e-13);
        // Bulk SG exact; equal temperature widths; Tb inside each cut.
        assert!((r.sg_curve_material - 0.85).abs() < 1e-13, "{}", r.sg_curve_material);
        let width = (850.0 - 300.0) / n as f64;
        for c in &r.cuts {
            let end = c.end_temperature.unwrap();
            assert!(!c.residue && (end - c.start_temperature - width).abs() < 1e-8);
            assert!(c.tb > c.start_temperature && c.tb < end);
            assert_eq!(c.compound.tb.unwrap().grade, Grade::Estimated);
            assert_eq!(c.compound.hf_ig_298.unwrap().value, 0.0);
        }
        // VABP is the curve's mean temperature for every N (the cut Tb are volume averages).
        let r2 = cut_curve(&w, Basis::Volume, &req(CutBy::Count(2))).unwrap();
        assert!((r.boiling_points.vabp - r2.boiling_points.vabp).abs() < 1e-9);
    }
}

#[test]
fn identities_mass_and_mole_basis_and_light_ends() {
    let w = curve();
    for basis in [Basis::Mass, Basis::Mole] {
        let r = cut_curve(&w, basis, &req(CutBy::Count(8))).unwrap();
        assert!((r.sg_curve_material - 0.85).abs() < 1e-13);
        let s: f64 = r.cuts.iter().map(|c| c.volume_fraction).sum();
        assert!((s - 1.0).abs() < 1e-13);
    }
    // Light ends in the curve, on another basis than the curve's: the fixed point puts the first cut at their share.
    for le_basis in [Basis::Volume, Basis::Mass, Basis::Mole] {
        let mut q = req(CutBy::Count(6));
        q.light_ends = LightEndsInput {
            items: vec![
                ("propane".into(), 0.01),
                ("n-butane".into(), 0.02),
                ("n-pentane".into(), 0.03),
            ],
            basis: le_basis,
            in_curve: true,
        };
        let r = cut_curve(&w, Basis::Volume, &q).unwrap();
        let le_vol: f64 = r.light_ends.iter().map(|l| l.volume_fraction).sum();
        assert!((r.cuts[0].start_percent / 100.0 - le_vol).abs() < 1e-11, "{le_basis:?}");
        let given: f64 = match le_basis {
            Basis::Volume => r.light_ends.iter().map(|l| l.volume_fraction).sum(),
            Basis::Mass => r.light_ends.iter().map(|l| l.mass_fraction).sum(),
            Basis::Mole => r.light_ends.iter().map(|l| l.mole_fraction).sum(),
        };
        assert!((given - 0.06).abs() < 1e-12, "{le_basis:?}: {given}");
        assert!((r.sg_curve_material - 0.85).abs() < 1e-12);
        let all: f64 = r.light_ends.iter().map(|l| l.mole_fraction).sum::<f64>()
            + r.cuts.iter().map(|c| c.mole_fraction).sum::<f64>();
        assert!((all - 1.0).abs() < 1e-13);
    }
    // Beside the curve: the cuts alone reproduce the bulk SG.
    let mut q = req(CutBy::Count(6));
    q.light_ends = LightEndsInput {
        items: vec![("methane".into(), 0.05)],
        basis: Basis::Mole,
        in_curve: false,
    };
    let r = cut_curve(&w, Basis::Volume, &q).unwrap();
    assert!((r.sg_cuts - 0.85).abs() < 1e-13);
    assert!((r.light_ends[0].mole_fraction - 0.05).abs() < 1e-13);
}

#[test]
fn cut_temperatures_are_honoured() {
    let w = curve();
    let r = cut_curve(&w, Basis::Volume, &req(CutBy::Temperatures(vec![400.0, 500.0, 700.0]))).unwrap();
    assert_eq!(r.cuts.len(), 4);
    assert_eq!(r.cuts[1].start_temperature, 400.0);
    assert!((w.temperature(r.cuts[1].start_percent).unwrap() - 400.0).abs() < 1e-9);
    assert!(cut_curve(&w, Basis::Volume, &req(CutBy::Temperatures(vec![500.0, 400.0]))).is_err());
    assert!(cut_curve(&w, Basis::Volume, &req(CutBy::Temperatures(vec![900.0]))).is_err());
}

#[test]
fn refusals() {
    let w = curve();
    let mut q = req(CutBy::Count(5));
    q.bulk_sg = None;
    assert!(matches!(
        cut_curve(&w, Basis::Volume, &q),
        Err(AssayError::Missing { .. })
    ));
    // Open-ended and headless curves (D151 Q-C11).
    let open = WorkingCurve::build(&crude()[..6], Ends::AsGiven, false).unwrap();
    assert!(matches!(
        cut_curve(&open, Basis::Volume, &req(CutBy::Count(5))),
        Err(AssayError::Refused { .. })
    ));
    let headless = WorkingCurve::build(&crude()[1..], Ends::AsGiven, false).unwrap();
    assert!(matches!(
        cut_curve(&headless, Basis::Volume, &req(CutBy::Count(5))),
        Err(AssayError::Refused { .. })
    ));
    // Light ends in the curve cover the missing foot when their share reaches the first point.
    let mut q = req(CutBy::Count(5));
    q.light_ends = LightEndsInput {
        items: vec![("n-pentane".into(), 0.12)],
        basis: Basis::Volume,
        in_curve: true,
    };
    assert!(cut_curve(&headless, Basis::Volume, &q).is_ok());
    assert!(cut_curve(&w, Basis::Volume, &req(CutBy::Count(1))).is_err());
    assert!(cut_curve(&w, Basis::Volume, &req(CutBy::Count(51))).is_err());
}
