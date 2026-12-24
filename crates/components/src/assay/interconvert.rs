//! Distillation-curve interconversion (M5A-DESIGN 3.2; D150 Q-A3 to Q-A6; D151).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Source [R05]: Riazi, Characterization and Properties of Petroleum Fractions, ASTM MNL50 (2005), section 3.2.2,
//! pp. 101-110, read from page images; the tables are transcribed in `data/petroleum/riazi-2005-table-3.*.csv`
//! (test `constants_match_the_transcriptions`). [R05] is the only witness of every constant here except
//! Maxwell-Bonnell (D150 Q-A2): those are graded single source and flagged until the API Technical Data Book 6th
//! edition or the originals arrive (Riazi and Daubert, Oil Gas J. 84 (1986) 50; Daubert, Hydrocarbon Process.
//! 73(9) (1994) 75; Edmister and Okamoto, Pet. Refiner 38 (1959)).
//!
//! Maxwell-Bonnell (Eqs. 3.29-3.31, pp. 106-107): second witness API Technical Data Book, 1966 edition, Procedure
//! 5A1.13, p. 5-17 (Eqs. 5A1.13-2 to -4, degR), which agrees term for term with Eq. 3.29 and its K-correction
//! after conversion, and gives f = 1 above 400 F (478 K): [R05] p. 107 prints the 367-478 K form again for
//! > 478 K, a misprint (D151 Q-B2). [R05]'s Q(P) forms agree with the 1966 log p* polynomial within 2 % in P.
//!
//! Misprints found and how they are handled (D151):
//! - Table 3.5, 50 % row, a printed 1.8445: 18.445 reproduces Example 3.4 (166.3 C) and Table 3.12 (96.0 C).
//! - Table 3.7, 100-90 %: a printed 0.1403 is a misprint for 0.1740 (D177): the API Technical Data Book, Procedure
//!   3A1.1 (TDB-3 ballot draft, p. 11), gives 0.11798 for degrees F, which is 0.11798 x 1.8^0.6606 = 0.1740 in K; its
//!   other five constants convert to the table's to every printed digit.
//! - Eq. 3.34 prints TBP(10) = D1160(30) - F2; Table 3.13 (142.5 C) needs TBP(30) - F2. The 0 % form, in the same
//!   cascade, is used since D177: F3 follows the API's Figure 3A2.1 (same draft, p. 16) within 1 F from 20 to 120 F.
//! - Table 3.9 segment 7 printed 10-0 while Eq. 3.25 uses it for TBP(5 %): not used (Q-B5).
//!
//! All temperatures in K. Percents are those of the methods; the caller samples its data at them.

#![allow(
    clippy::float_cmp,
    reason = "method percents are exact constants compared with themselves"
)]

use super::{AssayError, Warning};
use fs_numerics::math;

/// K offset of the Celsius scale.
const C0: f64 = 273.15;
/// mmHg per atmosphere.
pub const MMHG_ATM: f64 = 760.0;

// ---- Tables (K unless noted; ranges in C as printed, "approximated to nearest 5") ----------------------------

/// [R05] Table 3.2 (p. 102), Eq. 3.14 `TBP = a D86^b`: (vol %, a, b, D86 min C, D86 max C).
pub const RD86_TBP: [(f64, f64, f64, f64, f64); 7] = [
    (0.0, 0.9177, 1.0019, 20.0, 320.0),
    (10.0, 0.5564, 1.0900, 35.0, 305.0),
    (30.0, 0.7617, 1.0425, 50.0, 315.0),
    (50.0, 0.9013, 1.0176, 55.0, 320.0),
    (70.0, 0.8821, 1.0226, 65.0, 330.0),
    (90.0, 0.9552, 1.0110, 75.0, 345.0),
    (95.0, 0.8177, 1.0355, 75.0, 400.0),
];

/// [R05] Table 3.5 (p. 103), Eq. 3.18 `D86 = a SD^b F^c`: (%, a, b, c, SD min C, SD max C). The 50 % a is the
/// corrected 18.445 (printed 1.8445; D151 Q-B1).
pub const RDSD_D86: [(f64, f64, f64, f64, f64, f64); 7] = [
    (0.0, 5.1764, 0.7445, 0.2879, -20.0, 200.0),
    (10.0, 3.7452, 0.7944, 0.2671, 25.0, 230.0),
    (30.0, 4.2749, 0.7719, 0.3450, 35.0, 255.0),
    (50.0, 18.445, 0.5425, 0.7132, 55.0, 285.0),
    (70.0, 1.0751, 0.9867, 0.0486, 65.0, 305.0),
    (90.0, 1.0849, 0.9834, 0.0354, 80.0, 345.0),
    (100.0, 1.7991, 0.9007, 0.0625, 95.0, 405.0),
];

/// One segment of a Daubert difference correlation `Y = A X^B`: (upper %, lower %, A, B, max X in C or None).
pub type Segment = (f64, f64, f64, f64, Option<f64>);

/// [R05] Table 3.7 (p. 104), Eq. 3.21, D86 to TBP differences. The 100-90 % A is the corrected 0.1740 (printed 0.1403;
/// D177).
pub const DAUBERT_D86_TBP: [Segment; 6] = [
    (100.0, 90.0, 0.1740, 1.6606, None),
    (90.0, 70.0, 2.6339, 0.7550, Some(55.0)),
    (70.0, 50.0, 2.2744, 0.8200, Some(85.0)),
    (50.0, 30.0, 2.6956, 0.8008, Some(140.0)),
    (30.0, 10.0, 4.1481, 0.7164, Some(140.0)),
    (10.0, 0.0, 5.8589, 0.6024, Some(55.0)),
];

/// [R05] Table 3.9 (p. 105), Eq. 3.24, SD to TBP differences (segment 7, printed 10-0, is not used: Q-B5).
pub const DAUBERT_SD_TBP: [Segment; 6] = [
    (100.0, 95.0, 0.03849, 1.9733, Some(15.0)),
    (95.0, 90.0, 0.90427, 0.8723, Some(20.0)),
    (90.0, 70.0, 0.37475, 1.2938, Some(40.0)),
    (70.0, 50.0, 0.25088, 1.3975, Some(40.0)),
    (50.0, 30.0, 0.08055, 1.6988, Some(40.0)),
    (30.0, 10.0, 0.02175, 2.0253, Some(40.0)),
];

/// [R05] Table 3.9 segment 7 as printed (kept for the transcription test only).
pub const DAUBERT_SD_TBP_SEGMENT_7_UNUSED: Segment = (10.0, 0.0, 0.20312, 1.4296, Some(20.0));

/// [R05] Table 3.11 (p. 106), Eq. 3.27, SD to D86 differences.
pub const DAUBERT_SD_D86: [Segment; 6] = [
    (100.0, 90.0, 2.13092, 0.6596, Some(55.0)),
    (90.0, 70.0, 0.35326, 1.2341, Some(55.0)),
    (70.0, 50.0, 0.19121, 1.4287, Some(55.0)),
    (50.0, 30.0, 0.10949, 1.5386, Some(55.0)),
    (30.0, 10.0, 0.08227, 1.5176, Some(85.0)),
    (10.0, 0.0, 0.32810, 1.1259, Some(85.0)),
];

/// Percents of Daubert's D86 method (Eq. 3.22).
pub const DAUBERT_D86_PCTS: [f64; 7] = [0.0, 10.0, 30.0, 50.0, 70.0, 90.0, 100.0];
/// Percents of Daubert's SD-to-TBP method kept (Eq. 3.25 without 5 %; Q-B5).
pub const DAUBERT_SD_PCTS: [f64; 7] = [10.0, 30.0, 50.0, 70.0, 90.0, 95.0, 100.0];
/// Percents of Eq. 3.34 (0 % since D177).
pub const D1160_PCTS: [f64; 7] = [0.0, 10.0, 30.0, 50.0, 70.0, 90.0, 100.0];

/// End of the 0-10 % line of the API's Figure 3A2.1, the witness of F3: 120 F, in K (D177).
pub const D1160_F3_MAX: f64 = 120.0 / 1.8 + 1e-9;

/// D86(50) limit of Daubert's D86 method, C: developed below 250 C, recommended up to 315 C ([R05] p. 104).
pub const DAUBERT_D86_T50_DEV_C: f64 = 250.0;
pub const DAUBERT_D86_T50_MAX_C: f64 = 315.0;
/// TBP(50) range of Daubert's SD-to-TBP method, C ([R05] p. 104).
pub const DAUBERT_SD_T50_C: (f64, f64) = (120.0, 370.0);
/// D86(50) range of Daubert's SD-to-D86 method, C ([R05] p. 106).
pub const DAUBERT_SD_D86_T50_C: (f64, f64) = (65.0, 315.0);

/// A curve as (percent, K) pairs at the method's percents, rising.
pub type Points = Vec<(f64, f64)>;

fn at(p: &[(f64, f64)], pct: f64) -> Option<f64> {
    p.iter().find(|(q, _)| *q == pct).map(|(_, t)| *t)
}

fn check_range(method: &'static str, what: String, value_c: f64, lo: f64, hi: f64) -> Result<(), AssayError> {
    if value_c >= lo && value_c <= hi {
        Ok(())
    } else {
        Err(AssayError::OutOfRange {
            method,
            what,
            value: value_c,
            min: lo,
            max: hi,
        })
    }
}

/// Applies a Daubert difference chain: `t50` at 50 %, then outward by the segments, as far as the input
/// curve `src` has both ends of a segment. Differences checked against the segment's maximum.
fn daubert_chain(method: &'static str, src: &[(f64, f64)], t50: f64, segs: &[Segment]) -> Result<Points, AssayError> {
    let mut out = vec![(50.0, t50)];
    // Downward: segments whose upper end is <= 50, from 50 down.
    let mut down: Vec<&Segment> = segs.iter().filter(|s| s.0 <= 50.0).collect();
    down.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut t = t50;
    for s in down {
        let (Some(hi), Some(lo)) = (at(src, s.0), at(src, s.1)) else {
            break;
        };
        let x = hi - lo;
        if let Some(mx) = s.4 {
            check_range(method, format!("difference {}-{} %, C", s.0, s.1), x, 0.0, mx)?;
        }
        t -= s.2 * math::pow(x, s.3);
        out.push((s.1, t));
    }
    let mut up: Vec<&Segment> = segs.iter().filter(|s| s.1 >= 50.0).collect();
    up.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut t = t50;
    for s in up {
        let (Some(hi), Some(lo)) = (at(src, s.0), at(src, s.1)) else {
            break;
        };
        let x = hi - lo;
        if let Some(mx) = s.4 {
            check_range(method, format!("difference {}-{} %, C", s.0, s.1), x, 0.0, mx)?;
        }
        t += s.2 * math::pow(x, s.3);
        out.push((s.0, t));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}

/// Daubert 1994 D86 to TBP ([R05] Eqs. 3.20-3.22). `d86` at the percents of [`DAUBERT_D86_PCTS`] it covers,
/// including 50 %.
pub fn daubert_d86_to_tbp(d86: &[(f64, f64)], warnings: &mut Vec<Warning>) -> Result<Points, AssayError> {
    const M: &str = "Daubert 1994 D86 to TBP (Riazi 2005 Eqs. 3.20-3.22)";
    let Some(d50) = at(d86, 50.0) else {
        return Err(AssayError::Missing {
            what: "the D86 50 % point (Daubert's method starts there)",
        });
    };
    let d50c = d50 - C0;
    check_range(
        M,
        "D86 50 % temperature, C".into(),
        d50c,
        f64::NEG_INFINITY,
        DAUBERT_D86_T50_MAX_C,
    )?;
    if d50c > DAUBERT_D86_T50_DEV_C {
        warnings.push(Warning {
            code: "daubert-extrapolated",
            message: format!(
                "D86 50 % point {d50c:.1} C is above 250 C, the range Daubert's method was developed on; Riazi and the \
                 API recommend it up to 315 C"
            ),
        });
    }
    let t50 = 255.4 + 0.8851 * math::pow(d50 - 255.4, 1.0258); // Eq. 3.20
    daubert_chain(M, d86, t50, &DAUBERT_D86_TBP)
}

/// Riazi-Daubert 1986 D86 to TBP point by point ([R05] Eq. 3.14, Table 3.2).
pub fn riazi_daubert_d86_to_tbp(d86: &[(f64, f64)]) -> Result<Points, AssayError> {
    const M: &str = "Riazi-Daubert 1986 D86 to TBP (Riazi 2005 Eq. 3.14)";
    let mut out = Vec::new();
    for &(p, t) in d86 {
        let Some(row) = RD86_TBP.iter().find(|r| r.0 == p) else {
            continue;
        };
        check_range(M, format!("D86 {p} % temperature, C"), t - C0, row.3, row.4)?;
        out.push((p, row.1 * math::pow(t, row.2)));
    }
    Ok(out)
}

/// Daubert 1994 SD (D2887, mass %) to TBP (volume %) ([R05] Eqs. 3.23-3.25). TBP(50 vol) = SD(50 wt).
pub fn daubert_sd_to_tbp(sd: &[(f64, f64)]) -> Result<Points, AssayError> {
    const M: &str = "Daubert 1994 SD to TBP (Riazi 2005 Eqs. 3.23-3.25)";
    let Some(s50) = at(sd, 50.0) else {
        return Err(AssayError::Missing {
            what: "the D2887 50 % point (Daubert's method starts there)",
        });
    };
    check_range(
        M,
        "TBP 50 % temperature, C".into(),
        s50 - C0,
        DAUBERT_SD_T50_C.0,
        DAUBERT_SD_T50_C.1,
    )?;
    daubert_chain(M, sd, s50, &DAUBERT_SD_TBP)
}

/// Daubert 1994 SD to D86 ([R05] Eqs. 3.26-3.28).
pub fn daubert_sd_to_d86(sd: &[(f64, f64)]) -> Result<Points, AssayError> {
    const M: &str = "Daubert 1994 SD to D86 (Riazi 2005 Eqs. 3.26-3.28)";
    let Some(s50) = at(sd, 50.0) else {
        return Err(AssayError::Missing {
            what: "the D2887 50 % point (Daubert's method starts there)",
        });
    };
    let d50 = 255.4 + 0.79424 * math::pow(s50 - 255.4, 1.0395); // Eq. 3.26
    check_range(
        M,
        "D86 50 % temperature, C".into(),
        d50 - C0,
        DAUBERT_SD_D86_T50_C.0,
        DAUBERT_SD_D86_T50_C.1,
    )?;
    daubert_chain(M, sd, d50, &DAUBERT_SD_D86)
}

/// Riazi-Daubert 1986 SD to D86 ([R05] Eqs. 3.18, 3.19, Table 3.5). Needs SD at 10 and 50 %.
pub fn riazi_daubert_sd_to_d86(sd: &[(f64, f64)]) -> Result<Points, AssayError> {
    const M: &str = "Riazi-Daubert 1986 SD to D86 (Riazi 2005 Eqs. 3.18, 3.19)";
    let (Some(s10), Some(s50)) = (at(sd, 10.0), at(sd, 50.0)) else {
        return Err(AssayError::Missing {
            what: "the D2887 10 % and 50 % points (Riazi Eq. 3.19)",
        });
    };
    let f = 0.01411 * math::pow(s10, 0.05434) * math::pow(s50, 0.6147); // Eq. 3.19
    let mut out = Vec::new();
    for &(p, t) in sd {
        let Some(row) = RDSD_D86.iter().find(|r| r.0 == p) else {
            continue;
        };
        check_range(M, format!("D2887 {p} % temperature, C"), t - C0, row.4, row.5)?;
        out.push((p, row.1 * math::pow(t, row.2) * math::pow(f, row.3)));
    }
    Ok(out)
}

/// Edmister-Okamoto D1160 to TBP, both at 10 mmHg ([R05] Eq. 3.34, cascade form verified by Table 3.13).
pub fn edmister_okamoto_d1160_to_tbp_10mmhg(d: &[(f64, f64)]) -> Result<Points, AssayError> {
    let Some(d50) = at(d, 50.0) else {
        return Err(AssayError::Missing {
            what: "the D1160 50 % point (Eq. 3.34 starts there)",
        });
    };
    let mut out = vec![(50.0, d50)];
    for p in [70.0, 90.0, 100.0] {
        if let Some(t) = at(d, p) {
            out.push((p, t));
        }
    }
    if let Some(d30) = at(d, 30.0) {
        let t30 = d50 - f12(d50 - d30);
        out.push((30.0, t30));
        if let Some(d10) = at(d, 10.0) {
            let t10 = t30 - f12(d30 - d10);
            out.push((10.0, t10));
            if let Some(d0) = at(d, 0.0)
                && d10 - d0 <= D1160_F3_MAX
            {
                out.push((0.0, t10 - f3(d10 - d0)));
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}

/// Maxwell-Bonnell Q(P), P in mmHg ([R05] Eq. 3.29, p. 107).
pub fn maxwell_bonnell_q(p_mmhg: f64) -> f64 {
    let l = math::log10(p_mmhg);
    if p_mmhg < 2.0 {
        (6.761560 - 0.987672 * l) / (3000.538 - 43.0 * l)
    } else if p_mmhg <= MMHG_ATM {
        (5.994296 - 0.972546 * l) / (2663.129 - 95.76 * l)
    } else {
        (6.412631 - 0.989679 * l) / (2770.085 - 36.0 * l)
    }
}

/// Maxwell-Bonnell K-correction factor F at normal boiling point `tb` (K) and pressure `p_mmhg` (D151 Q-B2):
/// 0 below 367 K, `-3.2985 + 0.009 Tb` from 367 to 478 K, 1 above 478 K (TDB 1966 p. 5-17; [R05] p. 107).
/// Below 760 mmHg with Tb <= 478 K the two witnesses disagree (TDB 1966: f = 1 at every subatmospheric
/// pressure): refused.
pub fn maxwell_bonnell_f(tb: f64, p_mmhg: f64) -> Result<f64, AssayError> {
    if tb > 478.0 {
        return Ok(1.0);
    }
    if p_mmhg < MMHG_ATM {
        return Err(AssayError::Refused {
            what: "Maxwell-Bonnell Watson-K correction below 760 mmHg for a boiling point at or below 478 K",
            reason: "Riazi 2005 p. 107 and the 1966 API Data Book p. 5-17 disagree there (D151 Q-B2); give no \
                     specific gravity to use F = 0",
        });
    }
    Ok(if tb < 367.0 { 0.0 } else { -3.2985 + 0.009 * tb })
}

/// Normal boiling point (K) from a boiling point `t` (K) at `p_mmhg` ([R05] Eq. 3.29). `kw` = None: F = 0.
pub fn maxwell_bonnell_to_normal(t: f64, p_mmhg: f64, kw: Option<f64>) -> Result<f64, AssayError> {
    let q = maxwell_bonnell_q(p_mmhg);
    let tbp = 748.1 * q * t / (1.0 + t * (0.3861 * q - 0.00051606));
    let Some(kw) = kw else {
        return Ok(tbp);
    };
    // F depends on Tb: one evaluation at the corrected value with F = 1 (the only accepted branch below 760 mmHg).
    let corr = 1.3889 * (kw - 12.0) * math::log10(p_mmhg / MMHG_ATM);
    let tb = tbp + corr;
    let f = maxwell_bonnell_f(tb, p_mmhg)?;
    Ok(tbp + f * corr)
}

/// Boiling point (K) at `p_mmhg` from the normal boiling point `tb` (K) ([R05] Eq. 3.30).
pub fn maxwell_bonnell_from_normal(tb: f64, p_mmhg: f64, kw: Option<f64>) -> Result<f64, AssayError> {
    let q = maxwell_bonnell_q(p_mmhg);
    let tbp = match kw {
        None => tb,
        Some(kw) => tb - 1.3889 * maxwell_bonnell_f(tb, p_mmhg)? * (kw - 12.0) * math::log10(p_mmhg / MMHG_ATM),
    };
    Ok(tbp / (748.1 * q - tbp * (0.3861 * q - 0.00051606)))
}

// ---- Inverses (D157 Q-I8, Q-I9): the same equations solved for the other curve; no constant of their own. ---------

/// A curve obtained by inverting a method. Points outside the method's stated range are left out, each with its
/// reason.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Inverted {
    pub points: Points,
    pub left_out: Vec<String>,
}

/// Inverse of [`daubert_chain`]: `X = (Y / A)^(1/B)` outward from `t50`. The chain stops at a difference above the
/// segment's maximum, or where the TBP has no point.
fn inverse_daubert_chain(method: &str, tbp: &[(f64, f64)], t50: f64, segs: &[Segment]) -> Inverted {
    let mut out = Inverted {
        points: vec![(50.0, t50)],
        left_out: Vec::new(),
    };
    for down in [true, false] {
        let mut side: Vec<&Segment> = segs
            .iter()
            .filter(|s| if down { s.0 <= 50.0 } else { s.1 >= 50.0 })
            .collect();
        side.sort_by(|a, b| if down { b.0.total_cmp(&a.0) } else { a.0.total_cmp(&b.0) });
        let mut t = t50;
        for s in side {
            let p = if down { s.1 } else { s.0 };
            let beyond = if down { "and below" } else { "and above" };
            let (Some(hi), Some(lo)) = (at(tbp, s.0), at(tbp, s.1)) else {
                out.left_out
                    .push(format!("{method}: {p} % {beyond}: the TBP has no point there"));
                break;
            };
            let x = math::pow(((hi - lo) / s.2).max(0.0), 1.0 / s.3);
            if let Some(mx) = s.4
                && x > mx
            {
                out.left_out.push(format!(
                    "{method}: {p} % {beyond}: the difference {}-{} % would be {x:.1} C, above the method's maximum {mx} C",
                    s.0, s.1
                ));
                break;
            }
            t += if down { -x } else { x };
            out.points.push((p, t));
        }
    }
    out.points.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

const NO_T50: AssayError = AssayError::Missing {
    what: "the TBP 50 % point (the method starts there)",
};

/// D86 from TBP by Daubert 1994 inverted ([R05] Eqs. 3.20-3.22, Table 3.7). `tbp` at [`DAUBERT_D86_PCTS`], volume %.
pub fn daubert_tbp_to_d86(tbp: &[(f64, f64)], warnings: &mut Vec<Warning>) -> Result<Inverted, AssayError> {
    const M: &str = "Daubert 1994 D86 (Riazi 2005 Eqs. 3.20-3.22, Table 3.7, inverted)";
    let t50 = at(tbp, 50.0).ok_or(NO_T50)?;
    if !(t50 > 255.4) {
        return Err(AssayError::OutOfRange {
            method: M,
            what: "TBP 50 % temperature, C".into(),
            value: t50 - C0,
            min: 255.4 - C0,
            max: DAUBERT_D86_T50_MAX_C,
        });
    }
    let d50 = 255.4 + math::pow((t50 - 255.4) / 0.8851, 1.0 / 1.0258); // Eq. 3.20
    let d50c = d50 - C0;
    check_range(
        M,
        "D86 50 % temperature, C".into(),
        d50c,
        f64::NEG_INFINITY,
        DAUBERT_D86_T50_MAX_C,
    )?;
    if d50c > DAUBERT_D86_T50_DEV_C {
        warnings.push(Warning {
            code: "daubert-extrapolated",
            message: format!(
                "D86 50 % point {d50c:.1} C is above 250 C, the range Daubert's method was developed on; Riazi and the \
                 API recommend it up to 315 C"
            ),
        });
    }
    Ok(inverse_daubert_chain(M, tbp, d50, &DAUBERT_D86_TBP))
}

/// D86 from TBP by Riazi-Daubert 1986, the inverse [R05] prints: `D86 = (1/a)^(1/b) TBP^(1/b)` (Eq. 3.15, p. 102).
pub fn riazi_daubert_tbp_to_d86(tbp: &[(f64, f64)]) -> Inverted {
    const M: &str = "Riazi-Daubert 1986 D86 (Riazi 2005 Eq. 3.15, Table 3.2)";
    let mut out = Inverted::default();
    for &(p, a, b, lo, hi) in &RD86_TBP {
        let Some(t) = at(tbp, p) else {
            out.left_out.push(format!("{M}: {p} %: the TBP has no point there"));
            continue;
        };
        let d = math::pow(t / a, 1.0 / b);
        if d - C0 >= lo && d - C0 <= hi {
            out.points.push((p, d));
        } else {
            out.left_out
                .push(format!("{M}: {p} %: D86 {:.1} C is outside {lo} to {hi} C", d - C0));
        }
    }
    out
}

/// D2887 (mass %) from TBP (volume %) by Daubert 1994 inverted ([R05] Eqs. 3.23-3.25, Table 3.9). `tbp` at
/// [`DAUBERT_SD_PCTS`].
pub fn daubert_tbp_to_sd(tbp: &[(f64, f64)]) -> Result<Inverted, AssayError> {
    const M: &str = "Daubert 1994 D2887 (Riazi 2005 Eqs. 3.23-3.25, Table 3.9, inverted)";
    let t50 = at(tbp, 50.0).ok_or(NO_T50)?;
    check_range(
        M,
        "TBP 50 % temperature, C".into(),
        t50 - C0,
        DAUBERT_SD_T50_C.0,
        DAUBERT_SD_T50_C.1,
    )?;
    Ok(inverse_daubert_chain(M, tbp, t50, &DAUBERT_SD_TBP))
}

/// Eq. 3.34's difference polynomial, D1160 to TBP at 10 mmHg; it rises everywhere (its slope has no real root).
fn f12(x: f64) -> f64 {
    0.3 + 1.2775 * x - 5.539e-3 * x * x + 2.7486e-5 * x * x * x
}

/// Eq. 3.34's F3, the 0-10 % difference; it rises everywhere (its slope has no real root).
fn f3(x: f64) -> f64 {
    2.2566 * x - 266.2e-4 * x * x + 1.4093e-4 * x * x * x
}

/// `x >= 0` with `f(x) = y` for a rising `f`; `None` below `f(0)` (0.3 K for `f12`, 0 for `f3`).
fn rising_inverse(f: fn(f64) -> f64, y: f64) -> Option<f64> {
    if !(y >= f(0.0) && y.is_finite()) {
        return None;
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    while f(hi) < y {
        hi *= 2.0;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < y {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// D1160 at 10 mmHg from the atmospheric TBP: Maxwell-Bonnell ([R05] Eq. 3.30) to 10 mmHg, then Eq. 3.34 inverted
/// (Riazi's equations as D151 Q-C2 to Q-C4 use them). `tbp` at [`D1160_PCTS`]. The Watson K is the one the forward
/// conversion would find: from the 50 % point its first round (F = 0) gives.
pub fn tbp_to_d1160_10mmhg(tbp: &[(f64, f64)], sg: f64) -> Result<Inverted, AssayError> {
    const M: &str = "D1160 at 10 mmHg (Riazi 2005 Eqs. 3.30, 3.34, inverted)";
    const P: f64 = 10.0;
    let t50 = at(tbp, 50.0).ok_or(NO_T50)?;
    if maxwell_bonnell_f(t50, P).is_err() {
        return Err(AssayError::Refused {
            what: "D1160 of this stream",
            reason: "its TBP 50 % point is at or below 478 K, where the two sources of the Maxwell-Bonnell Watson-K \
                     correction disagree (D151 Q-C2); D1160 is for heavier fractions",
        });
    }
    let mut kw = math::cbrt(1.8 * t50) / sg;
    for _ in 0..50 {
        let first = maxwell_bonnell_to_normal(maxwell_bonnell_from_normal(t50, P, Some(kw))?, P, None)?;
        let new = math::cbrt(1.8 * first) / sg;
        let done = (new - kw).abs() <= 1e-15 * kw;
        kw = new;
        if done {
            break;
        }
    }
    let mut out = Inverted::default();
    let mut low = Vec::new();
    for &p in &D1160_PCTS {
        let Some(t) = at(tbp, p) else {
            out.left_out.push(format!("{M}: {p} %: the TBP has no point there"));
            continue;
        };
        match maxwell_bonnell_from_normal(t, P, Some(kw)) {
            Ok(t10) => low.push((p, t10)),
            Err(_) => out.left_out.push(format!(
                "{M}: {p} %: the boiling point is at or below 478 K, where the two sources of the Maxwell-Bonnell \
                 Watson-K correction disagree (D151 Q-C2)"
            )),
        }
    }
    let d50 = at(&low, 50.0).ok_or(NO_T50)?;
    out.points = low.iter().copied().filter(|q| q.0 >= 50.0).collect();
    let mut d = d50;
    for (hi, lo) in [(50.0, 30.0), (30.0, 10.0)] {
        let (Some(a), Some(b)) = (at(&low, hi), at(&low, lo)) else {
            break;
        };
        let Some(x) = rising_inverse(f12, a - b) else {
            out.left_out.push(format!(
                "{M}: {lo} % and below: the TBP difference {hi}-{lo} % is below 0.3 K, the least Eq. 3.34 gives"
            ));
            break;
        };
        d -= x;
        out.points.push((lo, d));
    }
    // The 0 % point (D177), inside the range of its line.
    if at(&out.points, 10.0).is_some()
        && let (Some(a), Some(b)) = (at(&low, 10.0), at(&low, 0.0))
    {
        match rising_inverse(f3, a - b).filter(|x| *x <= D1160_F3_MAX) {
            Some(x) => out.points.push((0.0, d - x)),
            None => out.left_out.push(format!(
                "{M}: 0 %: the TBP difference 10-0 % is beyond the end of the API's 0-10 % line, 120 F of D1160"
            )),
        }
    }
    out.points.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maxwell_bonnell_round_trip_and_identity() {
        for t in [400.0, 500.0, 650.0] {
            for p in [1.0, 10.0, 50.0] {
                let tb = maxwell_bonnell_to_normal(t, p, None).unwrap();
                let back = maxwell_bonnell_from_normal(tb, p, None).unwrap();
                assert!((back - t).abs() < 1e-9, "{t} {p}");
                let tbk = maxwell_bonnell_to_normal(t, p, Some(11.5)).unwrap();
                let backk = maxwell_bonnell_from_normal(tbk, p, Some(11.5)).unwrap();
                assert!((backk - t).abs() < 1e-9, "{t} {p} kw");
            }
        }
        // At 760 mmHg Eq. 3.29 is the identity to within the fit of Q (0.15 K at 500 K).
        assert!((maxwell_bonnell_to_normal(500.0, 760.0, None).unwrap() - 500.0).abs() < 0.2);
    }

    #[test]
    fn maxwell_bonnell_f_ranges() {
        assert_eq!(maxwell_bonnell_f(500.0, 10.0), Ok(1.0));
        assert_eq!(maxwell_bonnell_f(350.0, 1000.0), Ok(0.0));
        assert!((maxwell_bonnell_f(400.0, 1000.0).unwrap() - 0.3015).abs() < 1e-12);
        assert!(maxwell_bonnell_f(450.0, 10.0).is_err());
        // Continuity at 478 K within the printed digits.
        assert!((-3.2985 + 0.009 * 478.0 - 1.0_f64).abs() < 0.004);
    }
}
