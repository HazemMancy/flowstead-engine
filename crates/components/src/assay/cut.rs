//! Petroleum assay route, part 2 (task M5A-2, D154): cutting the working TBP curve into pseudo-components, their
//! properties, PNA, light ends and the bulk checks (docs/M5A-DESIGN.md sections 3.4-3.7; D150, D151, D154).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Source [R05]: Riazi, Characterization and Properties of Petroleum Fractions, ASTM MNL50 (2005), read from page
//! images (never the text layer):
//! - Cut Tb: the volume-average temperature of the cut on the working curve (D150 Q-A8), integrated exactly piece
//!   by piece (Gauss-Legendre, exact for the cubic pieces) rather than on the 0.1 % grid of M5A-DESIGN 3.3.
//! - SG: from the SG curve where it covers the cut (D154 Q-E7); otherwise one Watson K, `Kw = (1.8 Tb)^(1/3) / SG`,
//!   solved over those cuts so the sample reproduces the bulk SG with ideal volumes (D150 Q-A9, D154 Q-E12).
//! - MW: from the MW curve where it covers the cut (D154 Q-E7); otherwise Riazi-Daubert API form, [R05] Eq. 2.51,
//!   p. 55 (D150 Q-A10). A given bulk MW is compared, never matched.
//! - Residue of an open curve: one lump at its given SG, Tb from its MW or the cuts' Watson K (D154 Q-E1).
//! - Tc, Pc, omega, Vc, cp_ig, parachor: [`crate::characterise`] with the request's methods, default D48 (Q-A11).
//! - PNA (reported only, D150 Q-A16 (c)): [R05] Eqs. 3.77-3.78 (p. 125) with I by Eq. 2.115 (p. 66), n by Eq. 2.114,
//!   m by Eq. 3.50 (p. 122); xA by Eq. 3.72; negatives clipped and renormalised (p. 125); only for M <= 200, none
//!   above (D154 Q-E5, Q-E9).
//! - Carbon number for k_ij (D150 Q-A18): the n-paraffin with the same Tb, [R05] Eq. 2.49 (p. 55; Table 2.6
//!   n-alkane constants, p. 51, C5-C40), labelled an extrapolation; 40 above n-C40's Tb (D154 Q-E6, Q-E8).
//! - Light ends: database compounds; their SG at 60 F from [R05] Table 2.1 (pp. 38, 40), transcribed in
//!   `data/petroleum/riazi-2005-table-2.1-light-ends-sg.csv` (D150 Q-A12).
//! - Bulk checks (M5A-DESIGN 3.7): VABP, WABP, MABP, CABP, MeABP ([R05] Eqs. 3.3-3.5, pp. 100-101), the bulk
//!   Watson K by MeABP (`assay::bulk`, shared with the Pedersen route), bulk SG (exact by construction), bulk MW
//!   against the user's.
//!
//! All SI at the edges: K, kg/kmol; SG 60 F / 60 F; fractions 0-1, percents 0-100 on the curve.

use super::bulk::watson_k;
use super::curve::{OPEN_END_FRACTION, WorkingCurve};
use super::{AssayError, Basis, Warning};
use crate::hypo::{ATM, RD_MW_API, TC_NOT_ABOVE_TB, riazi_daubert_api_mw};
use crate::{
    Characterisation, Characterised, Compound, Database, Grade, HypotheticalError, HypotheticalSpec, OMEGA_TB_MAX,
    OmegaMethod, PseudoMethod, Sourced, TWU_TB_MAX, characterise,
};
use fs_numerics::{RootTol, brent, math};

/// Default number of cuts (Flowstead `AssayRequest.Cuts`) and its range.
pub const CUT_COUNT_DEFAULT: usize = 10;
pub const CUT_COUNT_MIN: usize = 2;
pub const CUT_COUNT_MAX: usize = 50;
/// K to degrees Rankine.
const RANKINE: f64 = 1.8;
/// Tolerance on curve percents (a light-end foot equal to the first point within this is "at" it).
const PCT_TOL: f64 = 1e-9;
/// Watson K search bracket for the bulk-SG solve (petroleum fractions lie between about 10 and 13).
const KW_LO: f64 = 5.0;
const KW_HI: f64 = 25.0;
/// Grid steps for bracketing the Watson K roots (0.01 apart).
const KW_GRID: usize = 2000;
/// Fixed-point limit and tolerance for light ends given on another basis than the curve's (M5A-DESIGN 3.2).
const LE_ITERATIONS: usize = 200;
const LE_TOL: f64 = 1e-13;
/// Relative difference between a given bulk MW and the computed one above which a warning is issued (Q-A10).
pub const BULK_MW_WARN: f64 = 0.05;

/// Method ids and sources.
pub const M_CUT_TB: &str = "cut-volume-average-tb-m5a-design-3.4";
pub const M_SG_ONE_KW: &str = "one-watson-k-matched-to-bulk-sg-d150-q-a9";
pub const M_CARBON_NUMBER: &str = "tb-equivalent-carbon-number-extrapolated";
pub const M_PNA_LIGHT: &str = "riazi-2005-eqs-3.77-3.78-i-eq-2.115";
/// Carbon number above n-C40's Tb: capped at 40 (D154 Q-E8 (a)).
pub const M_CARBON_NUMBER_CAPPED: &str = "tb-equivalent-carbon-number-capped-c40";
/// No PNA above M 200 (D154 Q-E9 (a)).
pub const M_PNA_NONE: &str = "none-above-m-200-d154-q-e9";
pub const M_LIGHT_END_SG: &str = "riazi-2005-table-2.1";
/// Source id of the zero heat of formation and entropy of pseudo-components (D150 Q-A17; the same id M5A-3 uses).
pub const CONVENTION_PSEUDO_ZERO: &str = "convention-pseudo-zero";
/// Residue Tb from the given residue MW and SG: [R05] Eq. 2.51 inverted (D154 Q-E1 (a)).
pub const M_RES_TB_FROM_MW: &str = "residue-tb-from-mw-riazi-2005-eq-2.51-inverted-d154-q-e1";
/// Residue Tb without a residue MW: the cuts' Watson K, `Tb = (Kw SG)^3 / 1.8` (D154 Q-E1 (a)).
pub const M_RES_KW_EQUAL: &str = "residue-watson-k-equal-to-cuts-d154-q-e1";
/// A value the user gave.
pub const M_USER: &str = "user";
/// The curve's 0 % point at the heaviest light end's normal boiling point (D154 Q-E2 (a), on request).
pub const M_START_AT_LE: &str = "start-at-heaviest-light-end-d154-q-e2";
/// The out-of-sample band of [`M_RES_KW_EQUAL`]: the residue Tb it gives minus the curve's own, for the eight residues
/// of Arabian Light and Hondo closed at 1500 F in [R05] Table 4.3 (pp. 157-159), K (D154 finding 3).
pub const RES_KW_EQUAL_BAND: (f64, f64) = (-14.0, 54.0);
/// Highest residue Tb the Watson-K solve accepts, K (the engine's Tb search limit, `hypo` TB_MAX).
pub const RES_TB_MAX: f64 = 1500.0;

/// Highest molar mass with a PNA (D154 Q-E9 (a)): Eqs. 3.77-3.78 pass Riazi and Daubert (1980) Table II (42
/// fractions, M 102-227; AAD xP 0.076, xN 0.131, xA 0.094 by this route); above M 200 no route in hand passes Table
/// III (12 fractions, M 233-523: Eqs. 3.81-3.82 xP AAD 0.34 against the 0.06 claimed; Eqs. 3.77-3.78 xA AAD 0.45).
pub const PNA_M_MAX: f64 = 200.0;
/// Eq. 2.42 n-alkane Tb constants ([R05] Table 2.6, p. 51): Tb_inf, a, b, c; C5-C40.
const NALK_TB: (f64, f64, f64, f64) = (1070.0, 6.98291, 0.02013, 2.0 / 3.0);
/// Carbon-number range of those constants.
pub const NALK_TB_RANGE: (f64, f64) = (5.0, 40.0);
/// CnH2n+2: M = 14.027 n + 2.016 (CIAAW standard atomic weights, C 12.011, H 1.008).
const CH2: f64 = 14.027;
const H2: f64 = 2.016;

/// Light-end SG at 60 F, [R05] Table 2.1 (p. 38 hydrocarbons; p. 40 CO2, H2S, N2: "SG of light gases are at low
/// temperatures where the gas is in liquid form"). CAS, SG. Checked number for number against
/// `data/petroleum/riazi-2005-table-2.1-light-ends-sg.csv` (test `light_end_sg_matches_the_transcription`).
pub const LIGHT_END_SG: [(&str, f64); 10] = [
    ("74-82-8", 0.2999),
    ("74-84-0", 0.3554),
    ("74-98-6", 0.5063),
    ("75-28-5", 0.5644),
    ("106-97-8", 0.5849),
    ("78-78-4", 0.6265),
    ("109-66-0", 0.6317),
    ("124-38-9", 0.8172),
    ("7783-06-4", 0.8012),
    ("7727-37-9", 0.8094),
];

/// SG at 60 F of a light end by CAS number.
pub fn light_end_sg(cas: &str) -> Option<f64> {
    LIGHT_END_SG.iter().find(|r| r.0 == cas).map(|r| r.1)
}

/// SG at 60 F of the other database hydrocarbons [R05] Table 2.1 prints (pp. 38-40; D157 Q-I6): CAS, SG. Checked
/// against `data/petroleum/riazi-2005-table-2.1-hydrocarbon-sg.csv`. Not here: ethylene, whose printed 0.1388 is not
/// a liquid value, and neopentane, isobutene and 1,3-butadiene, for which the table has no SG.
pub const HYDROCARBON_SG: [(&str, f64); 23] = [
    ("110-54-3", 0.6651),
    ("142-82-5", 0.6902),
    ("111-65-9", 0.7073),
    ("111-84-2", 0.7220),
    ("124-18-5", 0.7342),
    ("1120-21-4", 0.7439),
    ("112-40-3", 0.7524),
    ("629-50-5", 0.7611),
    ("629-59-4", 0.7665),
    ("544-76-3", 0.7730),
    ("112-95-8", 0.7890),
    ("115-07-1", 0.5192),
    ("106-98-9", 0.6001),
    ("287-92-3", 0.7502),
    ("96-37-7", 0.7540),
    ("110-82-7", 0.7823),
    ("108-87-2", 0.7748),
    ("71-43-2", 0.8832),
    ("108-88-3", 0.8741),
    ("100-41-4", 0.8737),
    ("95-47-6", 0.8849),
    ("108-38-3", 0.8691),
    ("106-42-3", 0.8654),
];

/// SG at 60 F of a database compound from [R05] Table 2.1: the light ends and the heavier hydrocarbons.
pub fn table_2_1_sg(cas: &str) -> Option<f64> {
    light_end_sg(cas).or_else(|| HYDROCARBON_SG.iter().find(|r| r.0 == cas).map(|r| r.1))
}

/// Temperature of carbon dioxide at 1 atm, K: -78.5 C, printed in the Tb column of [R05] Table 2.1 (p. 40). It
/// sublimes there (triple point 518 kPa), so it is not a database boiling point; it places CO2 on a stream's TBP
/// curve (D157 Q-I5).
pub const CO2_ONE_ATM_K: f64 = 273.15 - 78.5;

/// How to cut the curve.
#[derive(Debug, Clone, PartialEq)]
pub enum CutBy {
    /// N cuts of equal TBP temperature width.
    Count(usize),
    /// Boundaries between cuts, K, rising, strictly inside the cut range.
    Temperatures(Vec<f64>),
}

impl Default for CutBy {
    fn default() -> Self {
        Self::Count(CUT_COUNT_DEFAULT)
    }
}

/// Light ends (Flowstead `LightEnds`, `LightEndsBasis`, `LightEndsInCurve`): database compounds as fractions of the
/// whole sample on `basis`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct LightEndsInput {
    /// (name, alias or CAS; fraction of the whole sample, 0-1).
    pub items: Vec<(String, f64)>,
    pub basis: Basis,
    /// The curve was run on the whole sample: the light ends are its foot and the cuts start above them.
    pub in_curve: bool,
}

/// What to cut and how.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CutRequest {
    /// Assay name, used in the pseudo-component names `NBP[name]<Tb in C>*`.
    pub name: String,
    pub cuts: CutBy,
    pub light_ends: LightEndsInput,
    /// Bulk SG 60 F / 60 F of what the curve covers (whole sample when the light ends are in the curve).
    pub bulk_sg: Option<f64>,
    /// Bulk MW of what the curve covers, kg/kmol: compared and warned, never matched (Q-A10).
    pub bulk_mw: Option<f64>,
    /// Tc, Pc, omega, Vc methods (default D48, Q-A11).
    pub methods: Characterisation,
    /// SG of the residue above the curve's last point (an open-ended curve, D154 Q-E1 (a)): required then, refused
    /// when the curve reaches 100 %.
    pub residue_sg: Option<f64>,
    /// MW of that residue, kg/kmol: its Tb follows from it and its SG. Without it the residue takes the cuts' Watson K.
    pub residue_mw: Option<f64>,
    /// SG curve: (percent on the curve's basis, SG 60 F / 60 F), rising percents (D154 Q-E7, Q-E10). Empty = none.
    pub sg_curve: Vec<(f64, f64)>,
    /// MW curve: (percent on the curve's basis, kg/kmol), rising percents (D154 Q-E7, Q-E10). Empty = none.
    pub mw_curve: Vec<(f64, f64)>,
}

/// PNA composition of a cut, volume fractions ([R05] p. 126: the correlations' data were volume fractions).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pna {
    pub paraffins: f64,
    pub naphthenes: f64,
    pub aromatics: f64,
    pub method: &'static str,
    /// A negative fraction was set to zero and the rest renormalised ([R05] p. 125).
    pub clipped: bool,
    /// Outside the correlation's stated molar-mass range.
    pub out_of_range: bool,
}

/// One pseudo-component cut from the curve.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    pub name: String,
    /// Boiling range on the TBP, K, and the curve percents at its ends.
    pub start_temperature: f64,
    /// `None` for the residue (open above).
    pub end_temperature: Option<f64>,
    pub start_percent: f64,
    pub end_percent: f64,
    /// Volume-average Tb (Q-A8), K.
    pub tb: f64,
    pub sg: f64,
    /// kg/kmol.
    pub molar_mass: f64,
    /// Fractions of the whole sample (light ends included).
    pub volume_fraction: f64,
    pub mass_fraction: f64,
    pub mole_fraction: f64,
    pub pna: Option<Pna>,
    /// Tb-equivalent n-paraffin carbon number (Q-A18); `None` at Tb >= 1070 K.
    pub carbon_number: Option<f64>,
    pub compound: Compound,
    /// Property name to method id.
    pub methods: Vec<(&'static str, &'static str)>,
    /// The residue lump above an open-ended curve's last point (D154 Q-E1 (a)); always the last cut.
    pub residue: bool,
}

/// One light end in the result.
#[derive(Debug, Clone, PartialEq)]
pub struct LightEnd {
    pub compound: &'static Compound,
    pub sg: f64,
    pub volume_fraction: f64,
    pub mass_fraction: f64,
    pub mole_fraction: f64,
}

/// Average boiling points of the cuts, K: VABP, WABP, MABP by [R05] Eq. 3.3, CABP by Eq. 3.4, MeABP by Eq. 3.5
/// (p. 101), over the cuts (light ends not included).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AverageBoilingPoints {
    pub vabp: f64,
    pub wabp: f64,
    pub mabp: f64,
    pub cabp: f64,
    pub meabp: f64,
}

/// The cut assay.
#[derive(Debug, Clone, PartialEq)]
pub struct CutResult {
    pub cuts: Vec<Cut>,
    pub light_ends: Vec<LightEnd>,
    /// The one Watson K solved for the cuts that take their SG from it (Q-A9), internal; `None` when an SG curve
    /// covers every cut. The bulk Watson K reported is [`CutResult::bulk_watson_k`].
    pub cut_watson_k: Option<f64>,
    /// Bulk Watson K of the cuts, (1.8 MeABP)^(1/3) / SG ([R05] Eqs. 2.13, 3.5; `assay::bulk::bulk_watson_k`, the
    /// definition shared with the Pedersen route, D152 Q-B13).
    pub bulk_watson_k: f64,
    /// SG and MW of the pseudo-components together (light ends not included; Flowstead `AssayResult`).
    pub sg_cuts: f64,
    pub molar_mass_cuts: f64,
    /// SG of what the curve covers, recomputed (equals the given bulk SG by construction).
    pub sg_curve_material: f64,
    pub molar_mass_curve_material: f64,
    pub boiling_points: AverageBoilingPoints,
    pub warnings: Vec<Warning>,
}

fn cut_err(reason: String) -> AssayError {
    AssayError::Cutting { reason }
}

// ---- Integration on the working curve -----------------------------------------------------------------------

/// 5-point Gauss-Legendre nodes and weights on [-1, 1] (exact for polynomials up to degree 9).
const GL5: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];
/// Sub-intervals per curve piece (exact for the cubic pieces; for the Eq. 3.35 ends a refinement).
const GL_SPLIT: usize = 8;

/// Integral of g(T(x)) dx over [a, b] (percent), split at the curve's knots.
fn integrate(curve: &WorkingCurve, a: f64, b: f64, g: impl Fn(f64) -> f64) -> Result<f64, AssayError> {
    let mut edges = vec![a];
    edges.extend(curve.knots().into_iter().filter(|&k| k > a && k < b));
    edges.push(b);
    let mut terms = Vec::new();
    for w in edges.windows(2) {
        let h = (w[1] - w[0]) / GL_SPLIT as f64;
        for s in 0..GL_SPLIT {
            let lo = w[0] + h * s as f64;
            for &(z, wt) in &GL5 {
                let x = lo + 0.5 * h * (1.0 + z);
                let t = curve
                    .temperature(x)
                    .ok_or_else(|| cut_err(format!("no curve point at {x} %")))?;
                terms.push(0.5 * h * wt * g(t));
            }
        }
    }
    Ok(fs_numerics::sum(&terms))
}

/// A property curve's value at percent `x`, linear between its points (D154 Q-E7: interpolated, never extrapolated).
fn lin(pts: &[(f64, f64)], x: f64) -> f64 {
    let k = pts.partition_point(|p| p.0 <= x).clamp(1, pts.len() - 1);
    let ((x0, y0), (x1, y1)) = (pts[k - 1], pts[k]);
    y0 + (y1 - y0) * (x - x0) / (x1 - x0)
}

/// Integral of g(x) over [a, b] (percent), 5-point Gauss-Legendre on 8 sub-intervals between the property curves'
/// points (exact for the linear pieces; for 1/SG and the like a refinement).
fn integrate_pct(a: f64, b: f64, knots: &[f64], g: impl Fn(f64) -> f64) -> f64 {
    let mut edges = vec![a];
    edges.extend(knots.iter().copied().filter(|&k| k > a && k < b));
    edges.push(b);
    let mut terms = Vec::new();
    for w in edges.windows(2) {
        let h = (w[1] - w[0]) / GL_SPLIT as f64;
        for s in 0..GL_SPLIT {
            let lo = w[0] + h * s as f64;
            for &(z, wt) in &GL5 {
                terms.push(0.5 * h * wt * g(lo + 0.5 * h * (1.0 + z)));
            }
        }
    }
    fs_numerics::sum(&terms)
}

/// Checks a property curve: at least two points, percents rising inside 0-100, values positive and finite.
fn check_property_curve(what: &'static str, pts: &[(f64, f64)]) -> Result<(), AssayError> {
    if pts.is_empty() {
        return Ok(());
    }
    if pts.len() < 2 {
        return Err(cut_err(format!("the {what} curve needs at least two points")));
    }
    for (i, &(x, v)) in pts.iter().enumerate() {
        if !(x.is_finite() && (0.0..=100.0).contains(&x)) || (i > 0 && !(x > pts[i - 1].0)) {
            return Err(cut_err(format!(
                "the {what} curve's percents must rise inside 0-100 (point {x})"
            )));
        }
        if !(v.is_finite() && v > 0.0) {
            return Err(AssayError::Invalid { what, value: v });
        }
    }
    Ok(())
}

/// SG and M (kg/kmol) of the cut [p0, p1] (percent on `basis`) from the property curves that cover it entirely
/// (D154 Q-E7, Q-E13 (a)), averaged so that the cut's mass, volume and moles are the curve's (Q-E11 (a)):
/// volume basis SG = int s / dx, M = int s / int s/m; mass basis SG = dx / int 1/s, M = dx / int 1/m; mole basis
/// M = int m / dx, SG = int m / int m/s. A property without a covering curve is the cut's own constant, which
/// cancels from the other's average.
fn curve_props(sgc: &[(f64, f64)], mwc: &[(f64, f64)], basis: Basis, p0: f64, p1: f64) -> (Option<f64>, Option<f64>) {
    let covers = |c: &[(f64, f64)]| !c.is_empty() && c[0].0 <= p0 + PCT_TOL && p1 <= c[c.len() - 1].0 + PCT_TOL;
    let (cs, cm) = (covers(sgc), covers(mwc));
    let knots: Vec<f64> = sgc.iter().chain(mwc.iter()).map(|p| p.0).collect();
    let dx = p1 - p0;
    let int = |g: &dyn Fn(f64) -> f64| integrate_pct(p0, p1, &knots, g);
    let s = |x: f64| {
        lin(
            sgc,
            x.clamp(sgc.first().map_or(0.0, |p| p.0), sgc.last().map_or(100.0, |p| p.0)),
        )
    };
    let m = |x: f64| {
        lin(
            mwc,
            x.clamp(mwc.first().map_or(0.0, |p| p.0), mwc.last().map_or(100.0, |p| p.0)),
        )
    };
    let sg = cs.then(|| match (basis, cm) {
        (Basis::Volume, _) => int(&s) / dx,
        (Basis::Mole, true) => int(&m) / int(&|x| m(x) / s(x)),
        _ => dx / int(&|x| 1.0 / s(x)),
    });
    let mw = cm.then(|| match (basis, cs) {
        (Basis::Mole, _) => int(&m) / dx,
        (Basis::Volume, true) => int(&s) / int(&|x| s(x) / m(x)),
        _ => dx / int(&|x| 1.0 / m(x)),
    });
    (sg, mw)
}

/// Percent at which the curve reaches `t` (inside [lo, hi]).
fn percent_at(curve: &WorkingCurve, t: f64, lo: f64, hi: f64) -> Result<f64, AssayError> {
    let f = |x: f64| curve.temperature(x).map(|v| v - t).ok_or(());
    brent(f, lo, hi, RootTol::x(0.0, 1e-12), 200)
        .map(|r| r.x)
        .map_err(|_| cut_err(format!("the curve does not reach {t} K between {lo} and {hi} %")))
}

// ---- Correlations -------------------------------------------------------------------------------------------

/// SG of a cut from Tb (K) and one Watson K.
fn sg_of(tb: f64, kw: f64) -> f64 {
    math::cbrt(RANKINE * tb) / kw
}

/// Method ids of the property-curve cut averages (D154 Q-E7).
pub const M_SG_CURVE: &str = "sg-curve-cut-average-d154-q-e7";
pub const M_MW_CURVE: &str = "mw-curve-cut-average-d154-q-e7";
/// [R05] Eq. 2.51's stated API gravity range (p. 55: API 14.4-93) as SG 60 F / 60 F.
const EQ_2_51_SG: (f64, f64) = (141.5 / (93.0 + 131.5), 141.5 / (14.4 + 131.5));
/// Watson K span of the hydrocarbons in [R05] Table 2.1 from C5 up (pp. 38-40): naphthalene (Tb 218.0 C, SG 1.0281),
/// the lowest, to n-docosane (368.6 C, 0.7981), the highest. A Watson K solved outside it, with an SG curve fixing
/// the other cuts, is refused as unphysical (D154 Q-E12 guard).
fn kw_hydrocarbon_span() -> (f64, f64) {
    (sg_of(273.15 + 218.0, 1.0) / 1.0281, sg_of(273.15 + 368.6, 1.0) / 0.7981)
}

/// [R05] Eq. 2.51's stated range (p. 55): M 70-700 kg/kmol, Tb 300-850 K.
const EQ_2_51_M: (f64, f64) = (70.0, 700.0);
const EQ_2_51_TB: (f64, f64) = (300.0, 850.0);

/// The ranges of molar mass [R05] Table 2.16 (p. 83) states for the correlations a characterisation uses (D154
/// Q-E3: warn outside them). Table 2.16 states its ranges in M, not Tb. Edmister omega is not in the table.
fn table_2_16_ranges(how: Characterisation) -> Vec<(&'static str, f64, f64)> {
    let mut out = match how.critical {
        PseudoMethod::LeeKesler => vec![
            ("Kesler-Lee Tc, Pc (Eqs. 2.69-2.70)", 70.0, 700.0),
            ("Riazi-Daubert Vc (Eq. 2.98)", 70.0, 350.0),
        ],
        // Table 2.16 lists Twu for Pc (with Kesler-Lee) and M only; its Tc and Vc have no stated range there.
        PseudoMethod::Twu => vec![("Twu Pc", 70.0, 700.0)],
        PseudoMethod::RiaziDaubert => vec![
            ("Riazi-Daubert Tc, Pc (Eqs. 2.65-2.66)", 70.0, 300.0),
            ("Riazi-Daubert Vc (Eq. 2.98)", 70.0, 350.0),
        ],
    };
    if how.omega == OmegaMethod::LeeKesler {
        out.push(("Lee-Kesler omega (Eq. 2.105)", 70.0, 300.0));
    }
    out
}

/// Tb (K) at which [R05] Eq. 2.51 gives molar mass `m` (kg/kmol) at specific gravity `sg`: the first rise
/// through `m` on a 10 K grid from 200 K, refined by Brent. `None` if there is none below 1500 K.
pub fn tb_from_api_mw(m: f64, sg: f64) -> Option<f64> {
    let f = |tb: f64| -> Result<f64, ()> { Ok(riazi_daubert_api_mw(tb, sg) - m) };
    let mut lo = 200.0;
    while lo < 1500.0 {
        let hi = lo + 10.0;
        if let (Ok(a), Ok(b)) = (f(lo), f(hi))
            && a < 0.0
            && b >= 0.0
        {
            return brent(f, lo, hi, RootTol::x(1e-13, 0.0), 200).ok().map(|r| r.x);
        }
        lo = hi;
    }
    None
}

/// Tb-equivalent n-paraffin carbon number, [R05] Eq. 2.49 (p. 55): M_P = [(a - ln(Tb_inf - Tb)) / b]^(1/c), then
/// N = (M_P - 2.016) / 14.027. `None` at Tb >= Tb_inf (1070 K) or below C1.
pub fn tb_equivalent_carbon_number(tb: f64) -> Option<f64> {
    let (tinf, a, b, c) = NALK_TB;
    if !(tb < tinf) {
        return None;
    }
    let u = (a - math::ln(tinf - tb)) / b;
    if !(u > 0.0) {
        return None;
    }
    let n = (math::pow(u, 1.0 / c) - H2) / CH2;
    (n >= 1.0).then_some(n)
}

/// Tb of n-C40 by [R05] Eq. 2.42 (Table 2.6 constants), K: the top of the carbon-number range (D154 Q-E8).
pub fn tb_of_n_c40() -> f64 {
    let (tinf, a, b, c) = NALK_TB;
    let m = CH2 * NALK_TB_RANGE.1 + H2;
    tinf - math::exp(a - b * math::pow(m, c))
}

/// The carbon number a cut carries (Q-A18): Eq. 2.49 up to n-C40's Tb, 40 above it (D154 Q-E8 (a): Eq. 2.49 is
/// meaningless there, N 62.5 at 900 K, 113 at 1000 K, 460 at 1069 K, none at 1070 K). The k_ij of a pseudo-component
/// with CO2, N2, H2S rests on its Vc and omega; the carbon number only labels it, so the cap changes no value.
pub fn cut_carbon_number(tb: f64) -> Option<(f64, &'static str)> {
    if tb > tb_of_n_c40() {
        return Some((NALK_TB_RANGE.1, M_CARBON_NUMBER_CAPPED));
    }
    tb_equivalent_carbon_number(tb).map(|n| (n, M_CARBON_NUMBER))
}

/// The refractivity parameter I ([R05] Eq. 2.115, M 70-300), the refractive index n (Eq. 2.114) and the parameter
/// m = M (n - 1.475) (Eq. 3.50) of a fraction from Tb (K), SG and M (kg/kmol): the inputs of [`pna_light`].
pub fn pna_m_parameter(tb: f64, sg: f64, m: f64) -> (f64, f64, f64) {
    // Eq. 2.115: I = 0.3773 Tb^-0.02269 SG^0.9182 (M 70-300).
    let i = 0.3773 * math::pow(tb, -0.02269) * math::pow(sg, 0.9182);
    let n = math::pow((1.0 + 2.0 * i) / (1.0 - i), 0.5);
    (i, n, m * (n - 1.475))
}

/// Paraffin and naphthene fractions of a light fraction (M <= 200) from SG and m: [R05] Eqs. 3.77-3.78, Riazi and
/// Daubert (1986) Eqs. 15-16 as fractions. Not normalised or clipped; the aromatics are 1 - xP - xN (Eq. 3.72).
pub fn pna_light(sg: f64, m: f64) -> (f64, f64) {
    (
        3.7387 - 4.0829 * sg + 0.014772 * m,
        -1.5027 + 2.10152 * sg - 0.02388 * m,
    )
}

/// PNA of a fraction from Tb (K), SG and M (kg/kmol): [R05] Eqs. 3.77-3.78 with I by Eq. 2.115, n by Eq. 2.114, m
/// by Eq. 3.50 (the route of Example 3.16; D154 Q-E5 (a)). `None` above [`PNA_M_MAX`] (D154 Q-E9 (a)).
pub fn pna(tb: f64, sg: f64, m: f64) -> Option<Pna> {
    if !(m <= PNA_M_MAX) {
        return None;
    }
    let (_, _, mm) = pna_m_parameter(tb, sg, m);
    let (xp, xn) = pna_light(sg, mm);
    let (method, out_of_range) = (M_PNA_LIGHT, m < 70.0);
    let (mut p, mut nn, mut a) = (xp, xn, 1.0 - xp - xn);
    let mut clipped = false;
    // [R05] p. 125: a negative fraction is set to zero and the others normalised to sum to 1.
    for _ in 0..3 {
        for v in [&mut p, &mut nn, &mut a] {
            if *v < 0.0 {
                *v = 0.0;
                clipped = true;
            }
        }
        let s = p + nn + a;
        if s > 0.0 {
            p /= s;
            nn /= s;
            a /= s;
        }
    }
    Some(Pna {
        paraffins: p,
        naphthenes: nn,
        aromatics: a,
        method,
        clipped,
        out_of_range,
    })
}

// ---- Cutting ------------------------------------------------------------------------------------------------

/// One cut's place on the curve.
#[derive(Debug, Clone, Copy)]
struct Slice {
    t0: f64,
    t1: f64,
    p0: f64,
    p1: f64,
    tb: f64,
}

/// A species in the amount bookkeeping: SG and M (kg/kmol).
#[derive(Debug, Clone, Copy)]
struct Species {
    sg: f64,
    m: f64,
}

/// Converts amounts on `from` to fractions on `to` (ideal volumes; SG relative to the same water density).
fn convert(amounts: &[f64], sp: &[Species], from: Basis, to: Basis) -> Vec<f64> {
    let mass: Vec<f64> = amounts
        .iter()
        .zip(sp)
        .map(|(&a, s)| match from {
            Basis::Volume => a * s.sg,
            Basis::Mass => a,
            Basis::Mole => a * s.m,
        })
        .collect();
    let out: Vec<f64> = mass
        .iter()
        .zip(sp)
        .map(|(&w, s)| match to {
            Basis::Volume => w / s.sg,
            Basis::Mass => w,
            Basis::Mole => w / s.m,
        })
        .collect();
    let total = fs_numerics::sum(&out);
    out.iter().map(|v| v / total).collect()
}

/// The slices between percents `p_start` and `p_end`.
fn slices(curve: &WorkingCurve, by: &CutBy, p_start: f64, p_end: f64) -> Result<Vec<Slice>, AssayError> {
    let t_start = curve
        .temperature(p_start)
        .ok_or_else(|| cut_err(format!("no curve point at {p_start} %")))?;
    let t_end = curve
        .temperature(p_end)
        .ok_or_else(|| cut_err(format!("no curve point at {p_end} %")))?;
    let inner: Vec<f64> = match by {
        CutBy::Count(n) => {
            if !(CUT_COUNT_MIN..=CUT_COUNT_MAX).contains(n) {
                return Err(cut_err(format!(
                    "cut count {n} is outside {CUT_COUNT_MIN} to {CUT_COUNT_MAX}"
                )));
            }
            (1..*n)
                .map(|k| t_start + (t_end - t_start) * k as f64 / *n as f64)
                .collect()
        }
        CutBy::Temperatures(ts) => {
            if ts.is_empty() || ts.len() + 1 > CUT_COUNT_MAX {
                return Err(cut_err(format!(
                    "give 1 to {} cut temperatures, got {}",
                    CUT_COUNT_MAX - 1,
                    ts.len()
                )));
            }
            for (i, &t) in ts.iter().enumerate() {
                if !(t.is_finite() && t > t_start && t < t_end) {
                    return Err(cut_err(format!(
                        "cut temperature {t} K is not inside the cut range {t_start:.2} to {t_end:.2} K"
                    )));
                }
                if i > 0 && !(t > ts[i - 1]) {
                    return Err(cut_err(format!("cut temperature {t} K does not rise")));
                }
            }
            ts.clone()
        }
    };
    let mut bounds = vec![(t_start, p_start)];
    for &t in &inner {
        bounds.push((t, percent_at(curve, t, p_start, p_end)?));
    }
    bounds.push((t_end, p_end));
    bounds
        .windows(2)
        .map(|w| {
            let (t0, p0) = w[0];
            let (t1, p1) = w[1];
            let tb = integrate(curve, p0, p1, |t| t)? / (p1 - p0);
            Ok(Slice { t0, t1, p0, p1, tb })
        })
        .collect()
}

/// Resolved light ends: compound, SG, and the given fraction of the whole sample.
fn resolve_light_ends(le: &LightEndsInput) -> Result<Vec<(&'static Compound, f64, f64)>, AssayError> {
    let db = Database::builtin();
    let mut out = Vec::new();
    for (name, f) in &le.items {
        if !(f.is_finite() && *f >= 0.0 && *f < 1.0) {
            return Err(cut_err(format!("light end '{name}': fraction {f} is not in 0 to 1")));
        }
        let c = db
            .find(name)
            .ok_or_else(|| cut_err(format!("light end '{name}' is not a database compound")))?;
        let sg = light_end_sg(c.cas).ok_or_else(|| {
            cut_err(format!(
                "light end '{name}': no standard liquid SG in Riazi Table 2.1 as transcribed (C1-C5, CO2, H2S, N2)"
            ))
        })?;
        if out.iter().any(|o: &(&Compound, f64, f64)| o.0.id == c.id) {
            return Err(cut_err(format!("light end '{name}' is given twice")));
        }
        out.push((c, sg, *f));
    }
    let total: f64 = fs_numerics::sum(&out.iter().map(|o| o.2).collect::<Vec<_>>());
    if !(total < 1.0) {
        return Err(cut_err(format!("light ends total {total}: no curve material left")));
    }
    Ok(out)
}

/// D154 Q-E2 (a), on request only: a TBP curve without its 0 % point, with light ends given beside it (not in the
/// curve), starts at the normal boiling point of the heaviest light end given (Table 4.3's "C5-200 F", "IBP-95 C").
/// Returns the point (0 %, Tb) to put first and its warning; the curve's ends are then graded estimated.
pub fn start_at_light_ends(points: &[(f64, f64)], le: &LightEndsInput) -> Result<((f64, f64), Warning), AssayError> {
    let refuse = |reason: &'static str| AssayError::Refused {
        what: "starting the curve at the light ends",
        reason,
    };
    if le.in_curve {
        return Err(refuse(
            "the light ends are in the curve; the option is for light ends given beside it (D154 Q-E2)",
        ));
    }
    let first = points.first().copied().ok_or(refuse("the curve has no points"))?;
    if first.0 <= 0.0 {
        return Err(refuse("the curve already has its 0 % point"));
    }
    let resolved = resolve_light_ends(le)?;
    let (c, tb) = resolved
        .iter()
        .filter_map(|(c, _, _)| c.tb.map(|t| (*c, t.value)))
        .fold(None, |a: Option<(&Compound, f64)>, x| match a {
            Some(b) if b.1 >= x.1 => Some(b),
            _ => Some(x),
        })
        .ok_or(refuse("no light end with a normal boiling point is given"))?;
    if !(tb < first.1) {
        return Err(refuse(
            "the heaviest light end boils at or above the curve's first point: the curve cannot start there",
        ));
    }
    Ok((
        (0.0, tb),
        Warning {
            code: "start-at-heaviest-light-end",
            message: format!(
                "the curve's 0 % point is taken at the normal boiling point of {} ({tb:.2} K), the heaviest light end \
                 given (requested option, D154 Q-E2); the start of the curve is an estimate",
                c.name
            ),
        },
    ))
}

/// The state for one Watson K: cut SG and M, and whole-sample amounts.
struct Balance {
    cut_sp: Vec<Species>,
    /// Whole-sample fractions on each basis: light ends first, then cuts.
    vol: Vec<f64>,
    mass: Vec<f64>,
    mole: Vec<f64>,
}

/// Cuts the working curve (M5A-DESIGN 3.4-3.7). `basis` is the curve's percent basis.
pub fn cut_curve(curve: &WorkingCurve, basis: Basis, req: &CutRequest) -> Result<CutResult, AssayError> {
    let mut warnings = Vec::new();
    if let Some(v) = req.bulk_sg
        && !(v.is_finite() && v > 0.0)
    {
        return Err(AssayError::Invalid {
            what: "bulk specific gravity",
            value: v,
        });
    }
    check_property_curve("specific gravity", &req.sg_curve)?;
    check_property_curve("molecular weight, kg/kmol", &req.mw_curve)?;
    if let Some(m) = req.bulk_mw
        && !(m.is_finite() && m > 0.0)
    {
        return Err(AssayError::Invalid {
            what: "bulk molecular weight, kg/kmol",
            value: m,
        });
    }
    let le = resolve_light_ends(&req.light_ends)?;
    let le_sp: Vec<Species> = le
        .iter()
        .map(|(c, sg, _)| Species {
            sg: *sg,
            m: c.molar_mass.value * 1e3,
        })
        .collect();
    let le_given: Vec<f64> = le.iter().map(|o| o.2).collect();
    let le_total = fs_numerics::sum(&le_given);
    let in_curve = req.light_ends.in_curve && !le.is_empty();

    // The end of the cut range: the curve's 100 % point, or its last point with the residue lump above it (D151
    // Q-C11; D154 Q-E1 (a)).
    let p_end = curve.end();
    let open = p_end < 100.0 && !curve.end_extrapolated;
    for (what, v) in [
        ("residue specific gravity", req.residue_sg),
        ("residue molecular weight, kg/kmol", req.residue_mw),
    ] {
        if let Some(v) = v
            && !(v.is_finite() && v > 0.0)
        {
            return Err(AssayError::Invalid { what, value: v });
        }
    }
    let residue_sg = match (open, req.residue_sg) {
        (true, Some(sg)) => Some(sg),
        (true, None) if p_end >= OPEN_END_FRACTION * 100.0 => {
            return Err(AssayError::Refused {
                what: "cutting",
                reason: "the curve has no end point (100 %). It ends at 99 % or above, where the Eq. 3.35 ends option \
                         does not extend it (D151 Q-C11): give a 100 % point, or the residue's SG (the residue above \
                         the last point becomes one pseudo-component, D154 Q-E1)",
            });
        }
        (true, None) => {
            return Err(AssayError::Refused {
                what: "cutting",
                reason: "the curve has no end point (100 %): give the residue's SG (the residue above the last point \
                         becomes one pseudo-component, D154 Q-E1), or turn on the Eq. 3.35 ends option (D151 Q-C11)",
            });
        }
        (false, _) if req.residue_sg.is_some() || req.residue_mw.is_some() => {
            return Err(AssayError::Refused {
                what: "cutting",
                reason: "residue properties were given but the curve reaches 100 %: there is no residue above it",
            });
        }
        (false, _) => None,
    };
    let res_amt = if open { (100.0 - p_end) / 100.0 } else { 0.0 };
    let res_tb_given = match (residue_sg, req.residue_mw) {
        (Some(sg), Some(m)) => Some(tb_from_api_mw(m, sg).ok_or_else(|| {
            cut_err(format!(
                "no Tb below 1500 K gives the residue molecular weight {m} at SG {sg} by Riazi Eq. 2.51"
            ))
        })?),
        _ => None,
    };
    let t_last = curve
        .temperature(p_end)
        .ok_or_else(|| cut_err(format!("no curve point at {p_end} %")))?;
    // The residue's Tb and species for a Watson K of the cuts: from its MW when given, else the cuts' Kw.
    let residue_at = |kw: f64| -> Option<(f64, Species)> {
        let sg = residue_sg?;
        let tb = res_tb_given.unwrap_or_else(|| math::pow(kw * sg, 3.0) / RANKINE);
        let m = req.residue_mw.unwrap_or_else(|| riazi_daubert_api_mw(tb, sg));
        Some((tb, Species { sg, m }))
    };

    // For a given light-end share on the curve basis (in the curve) the slices are fixed; solve Kw, then update the
    // share if the light ends are on another basis (fixed point, M5A-DESIGN 3.2).
    let mut f_le = if in_curve { le_total } else { 0.0 };
    let mut converged = !in_curve || req.light_ends.basis == basis;
    let mut iteration = 0;
    let (sl, kw, bal, fixed) = loop {
        let p_start = 100.0 * f_le;
        if p_start + PCT_TOL < curve.start() {
            return Err(AssayError::Refused {
                what: "cutting",
                reason: "the curve has no point at the start of the cut range (its 0 % point, or the light ends' \
                         share when they are in the curve); refused unless the Eq. 3.35 ends option is on \
                         (D151 Q-C11)",
            });
        }
        let p_start = p_start.max(curve.start());
        let sl = slices(curve, &req.cuts, p_start, p_end)?;
        let fixed: Vec<(Option<f64>, Option<f64>)> = sl
            .iter()
            .map(|s| curve_props(&req.sg_curve, &req.mw_curve, basis, s.p0, s.p1))
            .collect();
        let free = fixed.iter().filter(|f| f.0.is_none()).count();
        let mut cut_amt: Vec<f64> = sl.iter().map(|s| (s.p1 - s.p0) / 100.0).collect();
        if open {
            cut_amt.push(res_amt);
        }
        let balance = |kw: f64| -> Balance {
            let mut cut_sp: Vec<Species> = sl
                .iter()
                .zip(&fixed)
                .map(|(s, f)| {
                    let sg = f.0.unwrap_or_else(|| sg_of(s.tb, kw));
                    Species {
                        sg,
                        m: f.1.unwrap_or_else(|| riazi_daubert_api_mw(s.tb, sg)),
                    }
                })
                .collect();
            cut_sp.extend(residue_at(kw).map(|r| r.1));
            // Whole-sample amounts on the light ends' basis.
            let cuts_on_le = convert(&cut_amt, &cut_sp, basis, req.light_ends.basis);
            let mut amt: Vec<f64> = le_given.clone();
            amt.extend(cuts_on_le.iter().map(|c| c * (1.0 - le_total)));
            let sp: Vec<Species> = le_sp.iter().chain(cut_sp.iter()).copied().collect();
            Balance {
                vol: convert(&amt, &sp, req.light_ends.basis, Basis::Volume),
                mass: convert(&amt, &sp, req.light_ends.basis, Basis::Mass),
                mole: convert(&amt, &sp, req.light_ends.basis, Basis::Mole),
                cut_sp,
            }
        };
        // Bulk SG of what the curve covers: the whole sample in the curve, the cuts alone beside it.
        let sg_of_cover = |b: &Balance| -> f64 {
            let nle = le.len();
            let start = if in_curve { 0 } else { nle };
            let (mut num, mut den) = (Vec::new(), Vec::new());
            let sgs = le_sp.iter().chain(b.cut_sp.iter()).map(|s| s.sg);
            for (v, sg) in b.vol.iter().zip(sgs).skip(start) {
                num.push(v * sg);
                den.push(*v);
            }
            fs_numerics::sum(&num) / fs_numerics::sum(&den)
        };
        // Kw only for the cuts no SG curve covers (D154 Q-E12 (a)); none needed when the curve covers every cut.
        let kw: Option<f64> = if free == 0 {
            if open && res_tb_given.is_none() {
                return Err(cut_err(
                    "the SG curve covers every cut, so there is no Watson K for the residue to take: give the \
                     residue MW (D154 Q-E1, Q-E12)"
                        .into(),
                ));
            }
            None
        } else {
            let Some(bulk_sg) = req.bulk_sg else {
                return Err(AssayError::Missing {
                    what: "bulk SG or API gravity (one Watson K is solved to match it; D150 Q-A9)",
                });
            };
            let f = |kw: f64| -> Result<f64, ()> {
                // A residue that takes the cuts' Kw must boil above the curve's last point and below RES_TB_MAX: outside
                // that the Kw is not a solution (on a mole curve the balance folds back as the residue's M explodes).
                if res_tb_given.is_none()
                    && let Some((tb, _)) = residue_at(kw)
                    && !(tb > t_last && tb <= RES_TB_MAX)
                {
                    return Err(());
                }
                let d = sg_of_cover(&balance(kw)) - bulk_sg;
                if d.is_finite() { Ok(d) } else { Err(()) }
            };
            // Every root on a grid of Kw (the residue's M depends on Kw when it takes the cuts' Kw, so on a mass or mole
            // curve the balance need not be monotonic): one root is solved, none or several are refused.
            let mut roots = Vec::new();
            let mut prev: Option<(f64, f64)> = None;
            for i in 0..=KW_GRID {
                let kw = KW_LO + (KW_HI - KW_LO) * i as f64 / KW_GRID as f64;
                let Ok(d) = f(kw) else {
                    prev = None;
                    continue;
                };
                if d == 0.0 {
                    roots.push((kw, kw, true));
                } else if let Some((k0, d0)) = prev
                    && d0 != 0.0
                    && (d0 < 0.0) != (d < 0.0)
                {
                    roots.push((k0, kw, false));
                }
                prev = Some((kw, d));
            }
            let kw = match roots.as_slice() {
                [(a, _, true)] => *a,
                [(a, b, false)] => {
                    brent(f, *a, *b, RootTol::x(1e-15, 0.0), 300)
                        .map_err(|_| cut_err(format!("the Watson K solve failed between {a} and {b}")))?
                        .x
                }
                [] if open && res_tb_given.is_none() => {
                    return Err(cut_err(format!(
                        "no Watson K reproduces bulk SG {bulk_sg} with the residue taking the cuts' Watson K and boiling \
                         between the curve's last temperature ({t_last:.1} K) and {RES_TB_MAX} K: check the bulk and \
                         residue SG, or give the residue MW (D154 Q-E1)"
                    )));
                }
                [] => {
                    return Err(cut_err(format!(
                        "no Watson K between {KW_LO} and {KW_HI} reproduces bulk SG {bulk_sg} (D150 Q-A9){}",
                        if req.sg_curve.is_empty() {
                            ": the curve and the bulk SG contradict each other. Check the unit of both (degrees F entered as \
                             degrees C make the curve too hot), and the curve's end: give a 100 % point if it is \
                             extrapolated"
                        } else {
                            ": with the SG curve's cuts fixed, the bulk SG is inconsistent with the SG curve (D154 Q-E12)"
                        }
                    )));
                }
                many => {
                    return Err(cut_err(format!(
                        "{} Watson K values reproduce bulk SG {bulk_sg} (near {}): ambiguous; give the residue MW \
                         (D154 Q-E1)",
                        many.len(),
                        many.iter()
                            .map(|r| format!("{:.2}", r.0))
                            .collect::<Vec<_>>()
                            .join(", ")
                    )));
                }
            };
            Some(kw)
        };
        let bal = balance(kw.unwrap_or(f64::NAN));
        if converged {
            break (sl, kw, bal, fixed);
        }
        let le_share: f64 = fs_numerics::sum(
            &match basis {
                Basis::Volume => &bal.vol,
                Basis::Mass => &bal.mass,
                Basis::Mole => &bal.mole,
            }[..le.len()],
        );
        iteration += 1;
        if (le_share - f_le).abs() <= LE_TOL {
            converged = true;
        } else if iteration >= LE_ITERATIONS {
            return Err(cut_err(
                "the light ends' share on the curve basis did not converge".into(),
            ));
        }
        f_le = le_share;
    };
    let _ = converged;

    // Property curves (D154 Q-E7): cuts they do not cover entirely take the Watson-K route (Q-E13 (a)); the Kw those
    // cuts get is guarded (Q-E12 (a)).
    for (what, c, j) in [("SG", &req.sg_curve, 0), ("MW", &req.mw_curve, 1)] {
        if c.is_empty() {
            continue;
        }
        let out: Vec<String> = sl
            .iter()
            .zip(&fixed)
            .filter(|(_, f)| if j == 0 { f.0.is_none() } else { f.1.is_none() })
            .map(|(s, _)| format!("{:.1}-{:.1} %", s.p0, s.p1))
            .collect();
        if !out.is_empty() {
            warnings.push(Warning {
                code: if j == 0 {
                    "sg-curve-not-covering"
                } else {
                    "mw-curve-not-covering"
                },
                message: format!(
                    "the {what} curve ({:.1}-{:.1} %) does not cover the cuts at {}: never extrapolated, they take \
                     the Watson-K route (D154 Q-E13)",
                    c[0].0,
                    c[c.len() - 1].0,
                    out.join(", ")
                ),
            });
        }
    }
    if let Some(k) = kw
        && !req.sg_curve.is_empty()
    {
        let (lo, hi) = kw_hydrocarbon_span();
        if !(lo..=hi).contains(&k) {
            return Err(cut_err(format!(
                "the cuts the SG curve does not cover need Watson K {k:.3} to reproduce bulk SG, outside \
                 {lo:.2}-{hi:.2} (naphthalene to n-docosane, Riazi Table 2.1): the bulk SG is inconsistent with the SG curve (D154 Q-E12)"
            )));
        }
        let off: Vec<String> = sl
            .iter()
            .zip(&fixed)
            .filter(|(_, f)| f.0.is_none())
            .map(|(s, _)| sg_of(s.tb, k))
            .filter(|sg| !(EQ_2_51_SG.0..=EQ_2_51_SG.1).contains(sg))
            .map(|sg| format!("{sg:.4}"))
            .collect();
        if !off.is_empty() {
            warnings.push(Warning {
                code: "kw-cut-sg-outside-range",
                message: format!(
                    "Watson K {k:.3}, solved with the SG curve's cuts fixed, gives cut SG {} outside Riazi Eq. 2.51's \
                     API 14.4-93 (SG {:.4}-{:.4}, p. 55): the bulk SG may be inconsistent with the SG curve (D154 Q-E12)",
                    off.join(", "),
                    EQ_2_51_SG.0,
                    EQ_2_51_SG.1
                ),
            });
        }
    }

    // The pieces: the cuts, then the residue (its Tb above the curve's last temperature).
    struct Piece {
        t0: f64,
        t1: Option<f64>,
        p0: f64,
        p1: f64,
        tb: f64,
        residue: bool,
    }
    let mut pieces: Vec<Piece> = sl
        .iter()
        .map(|s| Piece {
            t0: s.t0,
            t1: Some(s.t1),
            p0: s.p0,
            p1: s.p1,
            tb: s.tb,
            residue: false,
        })
        .collect();
    if let Some((tb, _)) = residue_at(kw.unwrap_or(f64::NAN)) {
        if !(tb > t_last) {
            return Err(cut_err(format!(
                "the residue's Tb ({tb:.1} K, {}) is not above the curve's last temperature ({t_last:.1} K): check \
                 the residue SG and MW (D154 Q-E1)",
                if res_tb_given.is_some() {
                    "from its MW and SG"
                } else {
                    "from the cuts' Watson K and its SG"
                }
            )));
        }
        pieces.push(Piece {
            t0: t_last,
            t1: None,
            p0: p_end,
            p1: 100.0,
            tb,
            residue: true,
        });
    }

    // Characterise each piece.
    let nle = le.len();
    let mut cuts = Vec::with_capacity(pieces.len());
    let mut names: Vec<String> = Vec::new();
    for (k, s) in pieces.iter().enumerate() {
        let sp = bal.cut_sp[k];
        let tb_c = s.tb - 273.15;
        let tag = if s.residue { "RES" } else { "NBP" };
        let mut name = format!("{tag}[{}]{:.0}*", req.name, tb_c);
        if names.contains(&name) {
            name = format!("{tag}[{}]{:.1}*", req.name, tb_c);
        }
        if names.contains(&name) {
            return Err(cut_err(format!(
                "two cuts share the name {name}: use fewer or wider cuts"
            )));
        }
        names.push(name.clone());
        let spec = HypotheticalSpec {
            name: name.clone(),
            nbp: Some(s.tb),
            molar_mass: Some(sp.m),
            sg: Some(sp.sg),
            ..Default::default()
        };
        let (last_p, last_t) = curve.last_given();
        let place = if s.residue {
            CutPlace::Residue
        } else if curve.end_extrapolated && s.p1 > last_p + PCT_TOL {
            CutPlace::Beyond { last_p, last_t }
        } else {
            CutPlace::Inside
        };
        let ch = characterise_cut(&spec, (s.tb, sp.sg), req.methods, k as u32, place).map_err(cut_err)?;
        let mut c = ch.compound;
        let (tb_id, tb_note) = match (s.residue, res_tb_given.is_some()) {
            (false, _) => (
                M_CUT_TB,
                "volume-average temperature of the cut on the working TBP curve (D150 Q-A8)",
            ),
            (true, true) => (
                M_RES_TB_FROM_MW,
                "residue Tb from its given MW and SG, Riazi (2005) Eq. 2.51 inverted (D154 Q-E1)",
            ),
            (true, false) => (
                M_RES_KW_EQUAL,
                "residue Tb from the cuts' Watson K and its SG (D154 Q-E1): out of sample about -14 to +54 K",
            ),
        };
        c.tb = Some(Sourced {
            value: s.tb,
            source: tb_id,
            note: tb_note,
            grade: Grade::Estimated,
        });
        let mw_given = s.residue && req.residue_mw.is_some();
        let (sg_curve, mw_curve) = if s.residue {
            (false, false)
        } else {
            (fixed[k].0.is_some(), fixed[k].1.is_some())
        };
        c.molar_mass = if mw_curve {
            Sourced {
                value: sp.m * 1e-3,
                source: M_MW_CURVE,
                note: "average of the given MW curve over the cut, consistent in mass and moles (D154 Q-E7, Q-E11)",
                grade: Grade::SingleSource,
            }
        } else if mw_given {
            Sourced {
                value: sp.m * 1e-3,
                source: M_USER,
                note: "residue molecular weight as given",
                grade: Grade::SingleSource,
            }
        } else {
            Sourced {
                value: sp.m * 1e-3,
                source: RD_MW_API,
                note: "Riazi (2005) Eq. 2.51 from the cut's Tb and SG (D150 Q-A10)",
                grade: Grade::Estimated,
            }
        };
        let cn = cut_carbon_number(s.tb);
        let Some(cn_sourced) = cn else {
            return Err(cut_err(format!(
                "{name}: Tb {:.1} K is below the n-paraffin range of Riazi Eq. 2.49 (no carbon number)",
                s.tb
            )));
        };
        assay_pseudo_conventions(&mut c, cn_sourced);
        let p = pna(s.tb, sp.sg, sp.m);
        let mut methods = vec![
            ("normalBoilingPoint", tb_id),
            (
                "specificGravity",
                if s.residue {
                    M_USER
                } else if sg_curve {
                    M_SG_CURVE
                } else {
                    M_SG_ONE_KW
                },
            ),
            (
                "molecularWeight",
                if mw_curve {
                    M_MW_CURVE
                } else if mw_given {
                    M_USER
                } else {
                    RD_MW_API
                },
            ),
            ("pna", p.map_or(M_PNA_NONE, |x| x.method)),
            ("enthalpyOfFormation", CONVENTION_PSEUDO_ZERO),
        ];
        for e in &ch.estimated {
            let key = match e.property {
                "critical temperature" => "criticalTemperature",
                "critical pressure" => "criticalPressure",
                "acentric factor" => "acentricFactor",
                "critical volume" => "criticalVolume",
                "ideal-gas heat capacity" => "idealGasHeatCapacity",
                _ => continue,
            };
            methods.push((key, e.method));
        }
        if let Some((_, id)) = cn {
            methods.push(("carbonNumber", id));
        }
        cuts.push(Cut {
            name,
            start_temperature: s.t0,
            end_temperature: s.t1,
            start_percent: s.p0,
            end_percent: s.p1,
            tb: s.tb,
            sg: sp.sg,
            molar_mass: sp.m,
            volume_fraction: bal.vol[nle + k],
            mass_fraction: bal.mass[nle + k],
            mole_fraction: bal.mole[nle + k],
            pna: p,
            carbon_number: cn.map(|x| x.0),
            compound: c,
            methods,
            residue: s.residue,
        });
    }
    let light_ends: Vec<LightEnd> = le
        .iter()
        .enumerate()
        .map(|(j, (c, sg, _))| LightEnd {
            compound: c,
            sg: *sg,
            volume_fraction: bal.vol[j],
            mass_fraction: bal.mass[j],
            mole_fraction: bal.mole[j],
        })
        .collect();

    // Bulk checks (M5A-DESIGN 3.7).
    let sum = |v: Vec<f64>| fs_numerics::sum(&v);
    let CutBulk {
        sg_cuts,
        mw_cuts,
        boiling_points,
        bulk_watson_k,
    } = cut_bulk(&cuts)?;
    let (sg_cover, mw_cover) = if in_curve {
        let v = sum(bal.vol.clone());
        let sgs: Vec<f64> = light_ends
            .iter()
            .map(|l| l.sg)
            .chain(cuts.iter().map(|c| c.sg))
            .collect();
        let ms: Vec<f64> = le_sp
            .iter()
            .map(|s| s.m)
            .chain(cuts.iter().map(|c| c.molar_mass))
            .collect();
        let sgv = sum(bal.vol.iter().zip(&sgs).map(|(a, b)| a * b).collect()) / v;
        let mw = sum(bal.mass.clone()) / sum(bal.mass.iter().zip(&ms).map(|(w, m)| w / m).collect());
        (sgv, mw)
    } else {
        (sg_cuts, mw_cuts)
    };
    if kw.is_none()
        && let Some(b) = req.bulk_sg
    {
        warnings.push(Warning {
            code: "bulk-sg-compared",
            message: format!(
                "the SG curve covers every cut: bulk SG {b} is compared, not matched; the cuts give \
                 {sg_cover:.4} ({:+.2} %) (D154 Q-E12)",
                (sg_cover / b - 1.0) * 100.0
            ),
        });
    }
    if let Some(m) = req.bulk_mw
        && ((mw_cover - m) / m).abs() > BULK_MW_WARN
    {
        warnings.push(Warning {
            code: "bulk-mw-mismatch",
            message: format!(
                "the cuts give a bulk molecular weight of {mw_cover:.1} against the {m:.1} given ({:+.1} %); compared \
                 only, never matched (D150 Q-A10)",
                (mw_cover / m - 1.0) * 100.0
            ),
        });
    }
    if in_curve
        && let Some(heaviest) = le
            .iter()
            .filter_map(|o| o.0.tb.map(|t| t.value))
            .fold(None, |a: Option<f64>, t| Some(a.map_or(t, |x| x.max(t))))
        && let Some(first) = cuts.first()
        && first.start_temperature < heaviest
    {
        warnings.push(Warning {
            code: "light-ends-foot-below-tb",
            message: format!(
                "the curve at the light ends' share ({:.2} K) is below the heaviest light end's boiling point \
                 ({heaviest:.2} K) (M5A-DESIGN 3.6)",
                first.start_temperature
            ),
        });
    }
    if let Some(r) = cuts.last().filter(|c| c.residue)
        && res_tb_given.is_none()
    {
        warnings.push(Warning {
            code: "residue-tb-kw-equal",
            message: format!(
                "{}: residue Tb {:.1} K from the cuts' Watson K, uncertain by about {:+.0} to {:+.0} K (out of sample, \
                 Riazi Table 4.3 Arabian Light and Hondo, D154 Q-E1); supply the residue MW",
                r.name, r.tb, RES_KW_EQUAL_BAND.0, RES_KW_EQUAL_BAND.1
            ),
        });
    }
    cut_warnings(&cuts, req.methods, &mut warnings);
    watson_k_warning(bulk_watson_k, &mut warnings);
    Ok(CutResult {
        cuts,
        light_ends,
        cut_watson_k: kw,
        bulk_watson_k,
        sg_cuts,
        molar_mass_cuts: mw_cuts,
        sg_curve_material: sg_cover,
        molar_mass_curve_material: mw_cover,
        boiling_points,
        warnings,
    })
}

/// SG and MW of the cuts together, their average boiling points and bulk Watson K (M5A-DESIGN 3.7; shared by
/// the assay route and the blend, D156 Q-G7).
pub(crate) struct CutBulk {
    pub sg_cuts: f64,
    pub mw_cuts: f64,
    pub boiling_points: AverageBoilingPoints,
    pub bulk_watson_k: f64,
}

pub(crate) fn cut_bulk(cuts: &[Cut]) -> Result<CutBulk, AssayError> {
    let sum = |v: Vec<f64>| fs_numerics::sum(&v);
    let v_c = sum(cuts.iter().map(|c| c.volume_fraction).collect());
    let w_c = sum(cuts.iter().map(|c| c.mass_fraction).collect());
    let n_c = sum(cuts.iter().map(|c| c.mole_fraction).collect());
    let sg_cuts = sum(cuts.iter().map(|c| c.volume_fraction * c.sg).collect()) / v_c;
    let mw_cuts = w_c / sum(cuts.iter().map(|c| c.mass_fraction / c.molar_mass).collect());
    let vabp = sum(cuts.iter().map(|c| c.volume_fraction * c.tb).collect()) / v_c;
    let wabp = sum(cuts.iter().map(|c| c.mass_fraction * c.tb).collect()) / w_c;
    let mabp = sum(cuts.iter().map(|c| c.mole_fraction * c.tb).collect()) / n_c;
    // [R05] Eq. 3.4 (p. 101): CABP = (1/1.8) [sum x_vi (1.8 Tb_i - 459.67)^(1/3)]^3 + 255.37, the cube root of
    // degrees Fahrenheit (the original definition); 255.37 printed is 459.67 / 1.8, used exactly (as M5A-3's
    // `assay::bulk`).
    let cabp = math::pow(
        sum(cuts
            .iter()
            .map(|c| c.volume_fraction * math::cbrt(RANKINE * c.tb - 459.67))
            .collect())
            / v_c,
        3.0,
    ) / RANKINE
        + 459.67 / RANKINE;
    let parts: Vec<crate::assay::bulk::BulkPart> = cuts
        .iter()
        .map(|c| crate::assay::bulk::BulkPart {
            tb: c.tb,
            moles: c.mole_fraction,
            volume: c.volume_fraction,
        })
        .collect();
    let meabp = crate::assay::bulk::meabp(&parts).ok_or_else(|| cut_err("no MeABP of the cuts".into()))?;
    let bulk_watson_k = crate::assay::bulk::bulk_watson_k(&parts, sg_cuts)
        .ok_or_else(|| cut_err("no bulk Watson K of the cuts".into()))?;
    Ok(CutBulk {
        sg_cuts,
        mw_cuts,
        boiling_points: AverageBoilingPoints {
            vabp,
            wabp,
            mabp,
            cabp,
            meabp,
        },
        bulk_watson_k,
    })
}

/// The range of the Watson K of petroleum: Whitson and Brule, SPE Monograph 20 (2000), ch. 5 p. 10, at Eq. 5.34 ("varies
/// roughly from 8.5 to 13.5"; read on the page image, D174).
const KW_PETROLEUM: (f64, f64) = (8.5, 13.5);

/// Where a cut lies on its curve, for the advice in a refusal (D174).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum CutPlace {
    Inside,
    /// Beyond the last given point (percent, K).
    Beyond {
        last_p: f64,
        last_t: f64,
    },
    Residue,
    Blend,
}

/// Why a cut has no valid critical constants, if so: a normal boiling point needs a critical pressure of at least 1 atm
/// (D174).
fn no_boiling_point(pc: f64) -> Option<String> {
    (pc < ATM).then(|| {
        format!(
            "its critical pressure, {:.3} atm, is below 1 atm, so it has no normal boiling point",
            pc / ATM
        )
    })
}

/// Characterises a cut of (Tb, SG), or refuses it with its data, the reason and what to check (D174).
pub(crate) fn characterise_cut(
    spec: &HypotheticalSpec,
    (tb, sg): (f64, f64),
    methods: Characterisation,
    index: u32,
    place: CutPlace,
) -> Result<Characterised, String> {
    let why = match characterise(spec, methods, index) {
        Ok(ch) => match no_boiling_point(ch.compound.pc.value) {
            None => return Ok(ch),
            Some(why) => why,
        },
        Err(HypotheticalError::Unphysical {
            what: TC_NOT_ABOVE_TB,
            value,
            ..
        }) => format!("its critical temperature, {value:.1} K, is not above its boiling point"),
        Err(HypotheticalError::Unphysical { what, value, .. }) => {
            format!("the correlations give no valid constants for it: {what} {value:.1}")
        }
        Err(e) => return Err(e.to_string()),
    };
    let units =
        "check the unit of the temperatures (degrees F entered as degrees C make a curve too hot) and the bulk SG";
    let advice = match place {
        CutPlace::Inside => format!("The cut lies inside the given curve: {units}"),
        CutPlace::Beyond { last_p, last_t } => format!(
            "The cut lies beyond the last given point ({last_p:.1} %, {last_t:.1} K), where the Eq. 3.35 end is an \
             extrapolation: give a 100 % point; or set the ends option to asGiven and give a 0 % point and the \
             residue's SG"
        ),
        CutPlace::Residue => "This is the residue above the last point: check its SG and molecular weight".into(),
        CutPlace::Blend => format!("The cut is part of a blend: for each of its assays, {units}"),
    };
    Err(format!(
        "'{}' boils at {tb:.1} K ({:.0} C) with SG {sg:.4}, Watson K {:.2} (petroleum: roughly {} to {}), and {why}. \
         {advice} (D174)",
        spec.name,
        tb - 273.15,
        watson_k(tb, sg),
        KW_PETROLEUM.0,
        KW_PETROLEUM.1
    ))
}

/// Warns when the Watson K of the whole oil is outside the range published for petroleum (D174).
pub(crate) fn watson_k_warning(kw: f64, warnings: &mut Vec<Warning>) {
    if !(KW_PETROLEUM.0..=KW_PETROLEUM.1).contains(&kw) {
        warnings.push(Warning {
            code: "watson-k-outside-range",
            message: format!(
                "the bulk Watson K, {kw:.2}, is outside the rough range of petroleum, {} to {} (Whitson and Brule 2000, \
                 at Eq. 5.34): the curve and the bulk SG may contradict each other; check the unit of the \
                 temperatures (degrees F entered as degrees C make a curve too hot) and the SG (D174)",
                KW_PETROLEUM.0, KW_PETROLEUM.1
            ),
        });
    }
}

/// The per-cut range warnings of a cut result (shared by the assay route and the blend, D156 Q-G7).
pub(crate) fn cut_warnings(cuts: &[Cut], methods: Characterisation, warnings: &mut Vec<Warning>) {
    for c in cuts {
        if !(EQ_2_51_TB.0..=EQ_2_51_TB.1).contains(&c.tb) || !(EQ_2_51_M.0..=EQ_2_51_M.1).contains(&c.molar_mass) {
            warnings.push(Warning {
                code: "cut-outside-mw-range",
                message: format!(
                    "{}: Tb {:.1} K, M {:.0} is outside Riazi Eq. 2.51's stated range (M 70-700, Tb 300-850 K)",
                    c.name, c.tb, c.molar_mass
                ),
            });
        }
        let outside: Vec<String> = table_2_16_ranges(methods)
            .iter()
            .filter(|r| !(r.1..=r.2).contains(&c.molar_mass))
            .map(|r| format!("{} (M {:.0}-{:.0})", r.0, r.1, r.2))
            .collect();
        if !outside.is_empty() {
            warnings.push(Warning {
                code: "pseudo-outside-correlation-range",
                message: format!(
                    "{}: M {:.0} is outside Riazi (2005) Table 2.16's stated range (p. 83) of {} (D154 Q-E3)",
                    c.name,
                    c.molar_mass,
                    outside.join(", ")
                ),
            });
        }
        if methods.critical == PseudoMethod::Twu && c.tb > TWU_TB_MAX {
            warnings.push(Warning {
                code: "critical-constants-continued",
                message: format!(
                    "{}: Tb {:.1} K is above {TWU_TB_MAX:.0} K, near the end of Twu's (1984) n-alkane reference: Tc and Pc \
                     follow Kesler-Lee from there, scaled to Twu at {TWU_TB_MAX:.0} K; no measured constants support \
                     any method here (D165)",
                    c.name, c.tb
                ),
            });
        }
        if methods.omega == OmegaMethod::LeeKesler && c.tb > OMEGA_TB_MAX {
            warnings.push(Warning {
                code: "acentric-factor-held",
                message: format!(
                    "{}: Tb {:.1} K is above {OMEGA_TB_MAX:.0} K, where the Lee-Kesler acentric factor is no longer \
                     sound (it falls with Tb): the value at {OMEGA_TB_MAX:.0} K and the \
                     same Watson K is used (D165)",
                    c.name, c.tb
                ),
            });
        }
        if let Some(p) = c.pna
            && p.out_of_range
        {
            warnings.push(Warning {
                code: "pna-outside-range",
                message: format!("{}: PNA correlation used outside its stated molar-mass range", c.name),
            });
        }
        if let Some(n) = c.carbon_number
            && n < NALK_TB_RANGE.0
        {
            warnings.push(Warning {
                code: "carbon-number-outside-table-2.6",
                message: format!(
                    "{}: Tb-equivalent carbon number {n:.1} is below Riazi Table 2.6's C5-C40",
                    c.name
                ),
            });
        }
        if c.tb > tb_of_n_c40() {
            warnings.push(Warning {
                code: "carbon-number-capped-c40",
                message: format!(
                    "{}: Tb {:.1} K is above n-C40's ({:.1} K): carbon number capped at 40, a label only (Riazi \
                     Eq. 2.49 diverges at 1070 K); k_ij with CO2, N2, H2S follows Vc and omega",
                    c.name,
                    c.tb,
                    tb_of_n_c40()
                ),
            });
        }
        if c.pna.is_none() {
            warnings.push(Warning {
                code: "pna-not-reported",
                message: format!(
                    "{}: no PNA above M 200 (M {:.0}): the heavy-fraction set of Riazi and Daubert (1986) is not \
                     built, and no route in hand passes Riazi and Daubert (1980) Table III (D154 Q-E9, D156)",
                    c.name, c.molar_mass
                ),
            });
        }
    }
}

/// The pseudo-component conventions (D150 Q-A17, Q-A18) by the rule shared with the Pedersen route
/// (`fluid::pseudo_conventions`, D152), with the cut's Tb-equivalent carbon number and its source.
pub(crate) fn assay_pseudo_conventions(c: &mut Compound, carbon_number: (f64, &'static str)) {
    let (value, source) = carbon_number;
    crate::fluid::pseudo_conventions(
        c,
        Sourced {
            value,
            source,
            note: if source == M_CARBON_NUMBER_CAPPED {
                "above n-C40's Tb: capped at 40, a label only (D154 Q-E8; Riazi (2005) Eq. 2.49 diverges at 1070 K)"
            } else {
                "carbon number of the n-paraffin with the cut's Tb, Riazi (2005) Eq. 2.49: an extrapolation of the                  k_ij tables (D150 Q-A18)"
            },
            grade: Grade::Estimated,
        },
    );
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use crate::assay::curve::Ends;

    /// The limit is 1 atm itself: at it the boiling point is the critical point, below it there is none (D174).
    #[test]
    fn a_critical_pressure_of_one_atmosphere_is_the_limit() {
        assert!(no_boiling_point(ATM).is_none());
        assert!(no_boiling_point(ATM.next_up()).is_none());
        assert!(no_boiling_point(ATM.next_down()).is_some());
    }

    /// D154 round 3, item 9: the cut integrals (5-point Gauss-Legendre, exact to degree 9, on 8 sub-intervals of each
    /// piece between the curve's knots) against analytic integrals. A straight curve through three knots stays
    /// straight under the monotone cubic, so T(x) = 300 + 5 x, and g(T) = T^3 is a cubic in x: exact. The cube root
    /// (the Watson-K SG of the cuts) is not a polynomial: within 1e-14 relative.
    #[test]
    fn integrals_match_analytic_ones() {
        let w = WorkingCurve::build(&[(0.0, 300.0), (40.0, 500.0), (100.0, 800.0)], Ends::AsGiven, false).unwrap();
        let (a, b) = (3.0, 97.0);
        let (ta, tb) = (300.0 + 5.0 * a, 300.0 + 5.0 * b);
        let cube = integrate(&w, a, b, |t| t * t * t).unwrap();
        let exact = (math::pow(tb, 4.0) - math::pow(ta, 4.0)) / 4.0 / 5.0;
        assert!((cube / exact - 1.0).abs() < 1e-14, "{cube} {exact}");
        let root = integrate(&w, a, b, math::cbrt).unwrap();
        let exact = 0.75 * (math::pow(tb, 4.0 / 3.0) - math::pow(ta, 4.0 / 3.0)) / 5.0;
        assert!((root / exact - 1.0).abs() < 1e-14, "{root} {exact}");
    }
}
