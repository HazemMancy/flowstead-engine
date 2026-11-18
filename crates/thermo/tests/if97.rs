//! IAPWS-IF97 against every verification table of the release for the regions built (task M4-6, D125):
//! IAPWS R7-97(2012), Tables 5, 7, 9, 15, 18, 24 and 29, the B23 and B2bc verification points, and the triple-point
//! conditions of Eqs. (8) and (10). Region 4 (Tables 35, 36) is V007 (`crates/components/tests/vp.rs`).
//!
//! Every value is checked to the printed digits: the release prints m x 10^e with nine significant digits, so the
//! engine's value rounded to nine digits must be the printed one (|x - printed| <= 0.5e-9 x 10^e, plus rounding).

use fs_thermo::if97::{
    self, Props, Region, b2bc_h, b2bc_p, b23_p, b23_t, region1, region1_t_ph, region1_t_ps, region2,
    region2_metastable, region2_t_ph, region2_t_ps,
};

/// `x` (SI) against the printed value `m` x 10^`e` in the release's unit times `unit`.
fn printed(what: &str, x: f64, m: f64, e: i32, unit: f64) {
    let mut scale = unit;
    for _ in 0..e.unsigned_abs() {
        scale = if e > 0 { scale * 10.0 } else { scale / 10.0 };
    }
    let reference = m * scale;
    let tol = 0.5e-9 * scale * (1.0 + 1e-6);
    assert!(
        (x - reference).abs() <= tol,
        "{what}: {x:e} against the printed {reference:e} (difference {:e}, half a unit of the last printed digit {tol:e})",
        x - reference
    );
}

/// The six properties of Tables 5, 15 and 18: (mantissa, exponent) each, in m3/kg, kJ/kg, kJ/(kg K), m/s.
type Row = [(f64, i32); 6];

fn check_props(table: &str, p: &Props, r: &Row) {
    let at = |q: &str| format!("Table {table}, {} K, {} MPa, {q}", p.t, p.p * 1e-6);
    printed(&at("v"), p.v, r[0].0, r[0].1, 1.0);
    printed(&at("h"), p.h, r[1].0, r[1].1, 1e3);
    printed(&at("u"), p.u, r[2].0, r[2].1, 1e3);
    printed(&at("s"), p.s, r[3].0, r[3].1, 1e3);
    printed(&at("cp"), p.cp, r[4].0, r[4].1, 1e3);
    printed(&at("w"), p.w, r[5].0, r[5].1, 1.0);
}

/// Table 5: Region 1, Eq. (7).
#[test]
fn table_5_region_1() {
    let cases: [(f64, f64, Row); 3] = [
        (
            300.0,
            3.0,
            [
                (0.100_215_168, -2),
                (0.115_331_273, 3),
                (0.112_324_818, 3),
                (0.392_294_792, 0),
                (0.417_301_218, 1),
                (0.150_773_921, 4),
            ],
        ),
        (
            300.0,
            80.0,
            [
                (0.971_180_894, -3),
                (0.184_142_828, 3),
                (0.106_448_356, 3),
                (0.368_563_852, 0),
                (0.401_008_987, 1),
                (0.163_469_054, 4),
            ],
        ),
        (
            500.0,
            3.0,
            [
                (0.120_241_800, -2),
                (0.975_542_239, 3),
                (0.971_934_985, 3),
                (0.258_041_912, 1),
                (0.465_580_682, 1),
                (0.124_071_337, 4),
            ],
        ),
    ];
    for (t, p, row) in &cases {
        let r = region1(*t, p * 1e6);
        check_props("5", &r, row);
        assert_eq!(if97::region_of(*t, p * 1e6), Ok(Region::One));
    }
}

/// Table 7: Region 1, backward T(p,h), Eq. (11).
#[test]
fn table_7_region_1_t_ph() {
    for (p, h, t) in [
        (3.0, 500.0, 0.391_798_509),
        (80.0, 500.0, 0.378_108_626),
        (80.0, 1500.0, 0.611_041_229),
    ] {
        printed(
            &format!("Table 7, {p} MPa, {h} kJ/kg"),
            region1_t_ph(p * 1e6, h * 1e3),
            t,
            3,
            1.0,
        );
    }
}

/// Table 9: Region 1, backward T(p,s), Eq. (13).
#[test]
fn table_9_region_1_t_ps() {
    for (p, s, t) in [
        (3.0, 0.5, 0.307_842_258),
        (80.0, 0.5, 0.309_979_785),
        (80.0, 3.0, 0.565_899_909),
    ] {
        printed(
            &format!("Table 9, {p} MPa, {s} kJ/(kg K)"),
            region1_t_ps(p * 1e6, s * 1e3),
            t,
            3,
            1.0,
        );
    }
}

/// Table 15: Region 2, Eq. (15).
#[test]
fn table_15_region_2() {
    let cases: [(f64, f64, Row); 3] = [
        (
            300.0,
            0.0035,
            [
                (0.394_913_866, 2),
                (0.254_991_145, 4),
                (0.241_169_160, 4),
                (0.852_238_967, 1),
                (0.191_300_162, 1),
                (0.427_920_172, 3),
            ],
        ),
        (
            700.0,
            0.0035,
            [
                (0.923_015_898, 2),
                (0.333_568_375, 4),
                (0.301_262_819, 4),
                (0.101_749_996, 2),
                (0.208_141_274, 1),
                (0.644_289_068, 3),
            ],
        ),
        (
            700.0,
            30.0,
            [
                (0.542_946_619, -2),
                (0.263_149_474, 4),
                (0.246_861_076, 4),
                (0.517_540_298, 1),
                (0.103_505_092, 2),
                (0.480_386_523, 3),
            ],
        ),
    ];
    for (t, p, row) in &cases {
        check_props("15", &region2(*t, p * 1e6), row);
        assert_eq!(if97::region_of(*t, p * 1e6), Ok(Region::Two));
    }
}

/// Table 18: the metastable vapour, Eq. (18).
#[test]
fn table_18_metastable_vapour() {
    let cases: [(f64, f64, Row); 3] = [
        (
            450.0,
            1.0,
            [
                (0.192_516_540, 0),
                (0.276_881_115, 4),
                (0.257_629_461, 4),
                (0.656_660_377, 1),
                (0.276_349_265, 1),
                (0.498_408_101, 3),
            ],
        ),
        (
            440.0,
            1.0,
            [
                (0.186_212_297, 0),
                (0.274_015_123, 4),
                (0.255_393_894, 4),
                (0.650_218_759, 1),
                (0.298_166_443, 1),
                (0.489_363_295, 3),
            ],
        ),
        (
            450.0,
            1.5,
            [
                (0.121_685_206, 0),
                (0.272_134_539, 4),
                (0.253_881_758, 4),
                (0.629_170_440, 1),
                (0.362_795_578, 1),
                (0.481_941_819, 3),
            ],
        ),
    ];
    for (t, p, row) in &cases {
        check_props("18", &region2_metastable(*t, p * 1e6), row);
    }
}

/// Table 24: Region 2, backward T(p,h), Eqs. (22) to (24), three points per subregion.
#[test]
fn table_24_region_2_t_ph() {
    for (p, h, m, e) in [
        (0.001, 3000.0, 0.534_433_241, 3),
        (3.0, 3000.0, 0.575_373_370, 3),
        (3.0, 4000.0, 0.101_077_577, 4),
        (5.0, 3500.0, 0.801_299_102, 3),
        (5.0, 4000.0, 0.101_531_583, 4),
        (25.0, 3500.0, 0.875_279_054, 3),
        (40.0, 2700.0, 0.743_056_411, 3),
        (60.0, 2700.0, 0.791_137_067, 3),
        (60.0, 3200.0, 0.882_756_860, 3),
    ] {
        printed(
            &format!("Table 24, {p} MPa, {h} kJ/kg"),
            region2_t_ph(p * 1e6, h * 1e3),
            m,
            e,
            1.0,
        );
    }
}

/// Table 29: Region 2, backward T(p,s), Eqs. (25) to (27), three points per subregion.
#[test]
fn table_29_region_2_t_ps() {
    for (p, s, m, e) in [
        (0.1, 7.5, 0.399_517_097, 3),
        (0.1, 8.0, 0.514_127_081, 3),
        (2.5, 8.0, 0.103_984_917, 4),
        (8.0, 6.0, 0.600_484_040, 3),
        (8.0, 7.5, 0.106_495_556, 4),
        (90.0, 6.0, 0.103_801_126, 4),
        (20.0, 5.75, 0.697_992_849, 3),
        (80.0, 5.25, 0.854_011_484, 3),
        (80.0, 5.75, 0.949_017_998, 3),
    ] {
        printed(
            &format!("Table 29, {p} MPa, {s} kJ/(kg K)"),
            region2_t_ps(p * 1e6, s * 1e3),
            m,
            e,
            1.0,
        );
    }
}

/// Section 4: the B23 equations meet T = 0.623 150 000e3 K, p = 0.165 291 643e2 MPa.
#[test]
fn b23_verification_point() {
    printed("B23 p(T)", b23_p(623.15), 0.165_291_643, 2, 1e6);
    printed("B23 T(p)", b23_t(16.529_164_3e6), 0.623_150_000, 3, 1.0);
}

/// Section 6.3: the B2bc equations meet p = 0.100 000 000e3 MPa, h = 0.351 600 432 3e4 kJ/kg (ten digits printed).
#[test]
fn b2bc_verification_point() {
    let h = 0.351_600_432_3e4 * 1e3;
    printed("B2bc p(h)", b2bc_p(h), 0.100_000_000, 3, 1e6);
    let x = b2bc_h(100e6);
    assert!(
        (x - h).abs() <= 0.5e-10 * 1e7 * (1.0 + 1e-6),
        "B2bc h(p): {x} against {h}"
    );
}

/// Eqs. (8) to (10): at the triple point (273.16 K, 611.657 Pa) the saturated liquid has u = 0 and s = 0, and
/// h = 0.611 783 J/kg. h is met to the printed digits; the release's coefficients give u = -1.3e-7 J/kg and
/// s = -6.2e-5 J/(kg K), not exactly 0 (an independent Python evaluation of Table 2 gives the same, D125).
#[test]
fn triple_point_reference_state() {
    let r = region1(273.16, 611.657);
    assert!(
        r.u.abs() < 1e-6 && r.s.abs() < 1e-4,
        "u {} J/kg, s {} J/(kg K)",
        r.u,
        r.s
    );
    // Six digits printed: 0.611 783.
    assert!((r.h - 0.611_783).abs() <= 0.5e-6, "h {} J/kg", r.h);
}

/// The regions of Fig. 1, and refusals for Regions 3 and 5 and outside IF97.
#[test]
fn regions_and_refusals() {
    use if97::If97Error;
    assert_eq!(if97::region_of(380.0, 101_325.0), Ok(Region::Two));
    assert_eq!(if97::region_of(373.0, 101_325.0), Ok(Region::One));
    assert_eq!(
        if97::region_of(700.0, 50e6),
        Err(If97Error::Region3 { t: 700.0, p: 50e6 })
    );
    assert_eq!(if97::region_of(700.0, 10e6), Ok(Region::Two));
    assert_eq!(if97::region_of(900.0, 90e6), Ok(Region::Two));
    assert_eq!(
        if97::region_of(1100.0, 1e6),
        Err(If97Error::Region5 { t: 1100.0, p: 1e6 })
    );
    assert_eq!(
        if97::region_of(270.0, 1e5),
        Err(If97Error::OutOfRange { t: 270.0, p: 1e5 })
    );
    assert_eq!(
        if97::region_of(300.0, 101e6),
        Err(If97Error::OutOfRange { t: 300.0, p: 101e6 })
    );
    assert!(if97::region_of(300.0, 0.0).is_err() && if97::region_of(f64::NAN, 1e5).is_err());
}
