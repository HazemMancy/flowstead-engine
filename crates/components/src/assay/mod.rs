//! Petroleum assay route, part 1 (task M5A-1, D151): input normalisation, conversion of D86, D2887 and D1160
//! curves to TBP, and the working TBP curve with its ends (docs/M5A-DESIGN.md sections 3.1-3.3; D150).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Units: K, Pa, percent 0-100. Cutting and property assignment are M5A-2.

pub mod blend;
pub mod bulk;
pub mod curve;
pub mod cut;
pub mod interconvert;
pub mod stream;

use crate::Grade;
use core::fmt;
use curve::{Ends, MonotoneCubic, WorkingCurve};
use interconvert as ic;

/// Pa per mmHg (101325 / 760).
pub const PA_PER_MMHG: f64 = 101_325.0 / 760.0;
/// Default D1160 pressure, mmHg (M5A-DESIGN 3.1).
pub const D1160_DEFAULT_MMHG: f64 = 10.0;
/// 475 F in K: above it a D86 point may be affected by thermal cracking (1966 TDB Table 3-0.2 note 2; Q-A6).
pub const D86_CRACKING_K: f64 = (475.0 - 32.0) / 1.8 + 273.15;

/// Distillation curve type (Flowstead `DistillationCurveKinds`; EFV is not an assay input in M5A).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CurveKind {
    Tbp,
    D86,
    D2887,
    D1160,
}

/// Percent basis (Flowstead `AssayBases`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Basis {
    #[default]
    Volume,
    Mass,
    Mole,
}

/// D86 to TBP method (D150 Q-A3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum D86Method {
    /// Daubert 1994, [R05] Eqs. 3.20-3.22 (default).
    #[default]
    Daubert1994,
    /// Riazi-Daubert 1986, [R05] Eq. 3.14 (option).
    RiaziDaubert1986,
}

/// D2887 to TBP method (D150 Q-A4, D177).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum D2887Method {
    /// The curve is taken as the TBP, on its own mass basis (default since D177): the API's Procedure 3A3.4 (TDB-3 ballot
    /// draft, pp. 31-33), which retires the Daubert conversion (3A3.1) as the less accurate. No constants, every point kept.
    #[default]
    AsTbp,
    /// Daubert 1994 direct, [R05] Eqs. 3.23-3.25: no point below 10 %.
    DaubertDirect,
    /// Daubert 1994 via D86: Eqs. 3.26-3.28, then 3.20-3.22.
    ViaD86Daubert,
    /// Riazi-Daubert 1986 via D86: Eqs. 3.18-3.19, then 3.14 ([R05] Example 3.4).
    ViaD86RiaziDaubert,
}

/// A distillation curve as the user gives it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CurveInput {
    pub kind: Option<CurveKind>,
    /// Basis of a TBP curve (default volume); D86 and D1160 are volume, D2887 mass, by definition.
    pub basis: Option<Basis>,
    /// (percent distilled, T in K).
    pub points: Vec<(f64, f64)>,
    /// Bulk specific gravity 60 F / 60 F.
    pub sg: Option<f64>,
    /// Bulk API gravity (alternative to `sg`).
    pub api: Option<f64>,
    /// D1160 pressure, Pa (default 10 mmHg).
    pub pressure: Option<f64>,
    /// D86: whether the lab corrected the temperatures for thermal cracking (D150 Q-A6). Echoed only.
    pub cracking_corrected: Option<bool>,
    /// The sample is an open-ended residue: B = 1.5 in the end fit ([R05] p. 110; D151 Q-C7). Used only with
    /// `ends = Ends::Riazi`.
    pub residue: bool,
    /// Extend the curve beyond the given points (default: no, D151 Q-C11).
    pub ends: Ends,
}

/// Method choices (null means the engine default, D16).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ConvertOptions {
    pub d86: D86Method,
    pub d2887: D2887Method,
}

/// The input after checks.
#[derive(Debug, Clone, PartialEq)]
pub struct Normalised {
    pub kind: CurveKind,
    pub basis: Basis,
    pub points: Vec<(f64, f64)>,
    pub sg: Option<f64>,
    /// D1160 pressure, mmHg.
    pub pressure_mmhg: f64,
    pub cracking_corrected: Option<bool>,
    pub residue: bool,
    pub ends: Ends,
}

/// A warning for `AssayResult.Warnings`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Warning {
    pub code: &'static str,
    pub message: String,
}

/// Why an assay curve was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum AssayError {
    TooFewPoints {
        what: &'static str,
        need: usize,
        got: usize,
    },
    Invalid {
        what: &'static str,
        value: f64,
    },
    /// Percent or temperature does not rise at this point (index into the given points).
    NotRising {
        index: usize,
        percent: f64,
        temperature: f64,
    },
    Missing {
        what: &'static str,
    },
    Inconsistent {
        what: &'static str,
    },
    /// Outside the range a method was developed on (D151 Q-B6). `value`, `min`, `max` in C.
    OutOfRange {
        method: &'static str,
        what: String,
        value: f64,
        min: f64,
        max: f64,
    },
    Refused {
        what: &'static str,
        reason: &'static str,
    },
    EndFit {
        reason: &'static str,
    },
    /// Cutting or cut characterisation failed (M5A-2), with the reason.
    Cutting {
        reason: String,
    },
}

impl fmt::Display for AssayError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFewPoints { what, need, got } => write!(f, "need at least {need} {what}, got {got}"),
            Self::Invalid { what, value } => write!(f, "invalid {what}: {value}"),
            Self::NotRising {
                index,
                percent,
                temperature,
            } => write!(
                f,
                "point {index} ({percent} %, {temperature} K) does not rise above the one before it"
            ),
            Self::Missing { what } => write!(f, "missing {what}"),
            Self::Inconsistent { what } => write!(f, "inconsistent input: {what}"),
            Self::OutOfRange {
                method,
                what,
                value,
                min,
                max,
            } => write!(f, "{method}: {what} = {value:.1} is outside {min} to {max}"),
            Self::Refused { what, reason } => write!(f, "{what} refused: {reason}"),
            Self::EndFit { reason } => write!(f, "end extrapolation (Riazi Eq. 3.35): {reason}"),
            Self::Cutting { reason } => write!(f, "cutting: {reason}"),
        }
    }
}

impl std::error::Error for AssayError {}

/// API gravity to SG 60 F / 60 F (definition).
pub fn sg_from_api(api: f64) -> f64 {
    141.5 / (api + 131.5)
}

/// Checks and completes the input (M5A-DESIGN 3.1).
pub fn normalise(input: &CurveInput) -> Result<Normalised, AssayError> {
    let kind = input.kind.unwrap_or(CurveKind::Tbp);
    let basis = match kind {
        CurveKind::Tbp => input.basis.unwrap_or_default(),
        CurveKind::D86 | CurveKind::D1160 => fixed_basis(input.basis, Basis::Volume)?,
        CurveKind::D2887 => fixed_basis(input.basis, Basis::Mass)?,
    };
    if input.points.len() < 3 {
        return Err(AssayError::TooFewPoints {
            what: "distillation points",
            need: 3,
            got: input.points.len(),
        });
    }
    for (i, &(p, t)) in input.points.iter().enumerate() {
        if !(p.is_finite() && (0.0..=100.0).contains(&p)) {
            return Err(AssayError::Invalid {
                what: "percent distilled (0 to 100)",
                value: p,
            });
        }
        if !(t.is_finite() && t > 0.0) {
            return Err(AssayError::Invalid {
                what: "temperature, K",
                value: t,
            });
        }
        if i > 0 {
            let (p0, t0) = input.points[i - 1];
            if !(p > p0) || !(t > t0) {
                return Err(AssayError::NotRising {
                    index: i,
                    percent: p,
                    temperature: t,
                });
            }
        }
    }
    let sg = match (input.sg, input.api) {
        (Some(s), None) => Some(s),
        (None, Some(a)) => Some(sg_from_api(a)),
        (None, None) => None,
        (Some(s), Some(a)) => {
            if (s - sg_from_api(a)).abs() > 5e-5 {
                return Err(AssayError::Inconsistent {
                    what: "bulk SG and API gravity disagree (give one)",
                });
            }
            Some(s)
        }
    };
    if let Some(s) = sg
        && !(s.is_finite() && s > 0.0)
    {
        return Err(AssayError::Invalid {
            what: "specific gravity",
            value: s,
        });
    }
    let pressure_mmhg = match (kind, input.pressure) {
        (CurveKind::D1160, Some(p)) => {
            let mm = p / PA_PER_MMHG;
            if !(mm.is_finite() && mm > 0.0 && mm < ic::MMHG_ATM) {
                return Err(AssayError::Invalid {
                    what: "D1160 pressure, Pa (above 0, below 1 atm)",
                    value: p,
                });
            }
            mm
        }
        (CurveKind::D1160, None) => D1160_DEFAULT_MMHG,
        (_, Some(p)) => {
            return Err(AssayError::Invalid {
                what: "pressure (only a D1160 curve takes one), Pa",
                value: p,
            });
        }
        (_, None) => ic::MMHG_ATM,
    };
    if input.cracking_corrected.is_some() && kind != CurveKind::D86 {
        return Err(AssayError::Inconsistent {
            what: "the cracking-corrected flag applies to a D86 curve only",
        });
    }
    Ok(Normalised {
        kind,
        basis,
        points: input.points.clone(),
        sg,
        pressure_mmhg,
        cracking_corrected: input.cracking_corrected,
        residue: input.residue,
        ends: input.ends,
    })
}

fn fixed_basis(given: Option<Basis>, by_definition: Basis) -> Result<Basis, AssayError> {
    match given {
        Some(b) if b != by_definition => Err(AssayError::Inconsistent {
            what: "D86 and D1160 are volume percent, D2887 mass percent, by definition",
        }),
        _ => Ok(by_definition),
    }
}

/// The TBP points a conversion produced, with how they were obtained.
#[derive(Debug, Clone, PartialEq)]
pub struct TbpPoints {
    /// (percent, K) at atmospheric pressure.
    pub points: Vec<(f64, f64)>,
    pub basis: Basis,
    /// Method id (the `source` of the converted values).
    pub method: &'static str,
    pub grade: Grade,
    /// D48 flags (single-source constants, corrected misprints).
    pub flags: Vec<&'static str>,
    pub warnings: Vec<Warning>,
    /// Watson K used for the Maxwell-Bonnell correction (D1160 only).
    pub watson_k: Option<f64>,
}

/// Flag: every constant rests on Riazi 2005 alone (D150 Q-A2).
pub const FLAG_RIAZI_ONLY: &str =
    "single source: constants from Riazi 2005 alone until the API TDB 6th+ or the originals arrive (D150 Q-A2)";
/// Flag: Table 3.7 100-90 % misprint corrected (D177).
pub const FLAG_TABLE_3_7: &str =
    "Riazi Table 3.7 100-90 % A printed 0.1403, used 0.1740 (API TDB Procedure 3A1.1: 0.11798 for degrees F; D177)";
/// Flag: Table 3.5 50 % misprint corrected (D151 Q-B1).
pub const FLAG_TABLE_3_5: &str = "Riazi Table 3.5 50 % a printed 1.8445, used 18.445 (D151 Q-B1)";
/// Flag: Eq. 3.34 printed form corrected by Table 3.13 (D151 Q-B4).
pub const FLAG_EQ_3_34: &str = "Riazi Eq. 3.34 used in the cascade form Table 3.13 verifies; its 0 % point follows the API's Figure 3A2.1 (D151 Q-B4, D177)";
/// Flag: Maxwell-Bonnell F above 478 K from the 1966 TDB (D151 Q-B2).
pub const FLAG_MAXWELL_BONNELL: &str =
    "Maxwell-Bonnell F = 1 above 478 K from the 1966 API TDB p. 5-17 (Riazi p. 107 misprint; D151 Q-B2)";

/// Method ids.
pub const M_TBP: &str = "tbp-as-given";
pub const M_D86_DAUBERT: &str = "daubert-1994-riazi-2005-eqs-3.20-3.22";
pub const M_D86_RD: &str = "riazi-daubert-1986-riazi-2005-eq-3.14";
pub const M_SD_AS_TBP: &str = "d2887-as-tbp-api-procedure-3a3.4-draft-d177";
pub const M_SD_DAUBERT: &str = "daubert-1994-riazi-2005-eqs-3.23-3.25";
pub const M_SD_VIA_D86_DAUBERT: &str = "daubert-1994-riazi-2005-eqs-3.26-3.28-then-3.20-3.22";
pub const M_SD_VIA_D86_RD: &str = "riazi-daubert-1986-riazi-2005-eqs-3.18-3.19-then-3.14";
pub const M_D1160: &str = "edmister-okamoto-riazi-2005-eq-3.34-maxwell-bonnell-eqs-3.29-3.30";

/// Samples the given points at the method's percents inside the data range by the monotone cubic (no
/// extrapolation: M5A-DESIGN 3.2).
fn sample(points: &[(f64, f64)], pcts: &[f64]) -> Result<Vec<(f64, f64)>, AssayError> {
    let x: Vec<f64> = points.iter().map(|p| p.0).collect();
    let y: Vec<f64> = points.iter().map(|p| p.1).collect();
    let c = MonotoneCubic::new(&x, &y)?;
    Ok(pcts.iter().filter_map(|&p| c.eval(p).map(|t| (p, t))).collect())
}

/// Converts a normalised curve to TBP points at atmospheric pressure (M5A-DESIGN 3.2).
#[allow(
    clippy::float_cmp,
    reason = "method percents and the default pressure are exact constants"
)]
pub fn to_tbp(n: &Normalised, opt: ConvertOptions) -> Result<TbpPoints, AssayError> {
    let mut warnings = Vec::new();
    let single = vec![FLAG_RIAZI_ONLY];
    let (points, method, flags, watson_k) = match n.kind {
        CurveKind::Tbp => (n.points.clone(), M_TBP, Vec::new(), None),
        CurveKind::D86 => {
            if n.cracking_corrected == Some(false) && n.points.iter().any(|p| p.1 > D86_CRACKING_K) {
                warnings.push(Warning {
                    code: "d86-cracking-uncorrected",
                    message: "D86 points above 475 F are declared not corrected for thermal cracking; no correction \
                              is applied (D150 Q-A6)"
                        .into(),
                });
            }
            match opt.d86 {
                D86Method::Daubert1994 => {
                    let s = sample(&n.points, &ic::DAUBERT_D86_PCTS)?;
                    let mut f = single;
                    f.push(FLAG_TABLE_3_7);
                    (ic::daubert_d86_to_tbp(&s, &mut warnings)?, M_D86_DAUBERT, f, None)
                }
                D86Method::RiaziDaubert1986 => {
                    let pcts: Vec<f64> = ic::RD86_TBP.iter().map(|r| r.0).collect();
                    let s = sample(&n.points, &pcts)?;
                    (ic::riazi_daubert_d86_to_tbp(&s)?, M_D86_RD, single, None)
                }
            }
        }
        CurveKind::D2887 => match opt.d2887 {
            D2887Method::AsTbp => (n.points.clone(), M_SD_AS_TBP, Vec::new(), None),
            D2887Method::DaubertDirect => {
                let s = sample(&n.points, &ic::DAUBERT_SD_PCTS)?;
                (ic::daubert_sd_to_tbp(&s)?, M_SD_DAUBERT, single, None)
            }
            D2887Method::ViaD86Daubert => {
                let s = sample(&n.points, &ic::DAUBERT_D86_PCTS)?;
                let d86 = ic::daubert_sd_to_d86(&s)?;
                let mut f = single;
                f.push(FLAG_TABLE_3_7);
                (
                    ic::daubert_d86_to_tbp(&d86, &mut warnings)?,
                    M_SD_VIA_D86_DAUBERT,
                    f,
                    None,
                )
            }
            D2887Method::ViaD86RiaziDaubert => {
                let pcts: Vec<f64> = ic::RDSD_D86.iter().map(|r| r.0).collect();
                let s = sample(&n.points, &pcts)?;
                let d86 = ic::riazi_daubert_sd_to_d86(&s)?;
                let mut f = single;
                f.push(FLAG_TABLE_3_5);
                (ic::riazi_daubert_d86_to_tbp(&d86)?, M_SD_VIA_D86_RD, f, None)
            }
        },
        CurveKind::D1160 => {
            let s = sample(&n.points, &ic::D1160_PCTS)?;
            // Every point by `f`. The 0 % point alone may be lost, to the Watson-K correction at or below 478 K (D151 Q-C2): the
            // curve then starts at 10 %, as every one did before D177.
            let each = |points: &[(f64, f64)], f: &dyn Fn(f64) -> Result<f64, AssayError>| {
                points
                    .iter()
                    .map(|&(p, t)| (p, f(t)))
                    .filter(|(p, t)| *p > 0.0 || t.is_ok())
                    .map(|(p, t)| t.map(|t| (p, t)))
                    .collect::<Result<Vec<(f64, f64)>, AssayError>>()
            };
            let round = |kw: Option<f64>| -> Result<Vec<(f64, f64)>, AssayError> {
                let at10 = if n.pressure_mmhg == D1160_DEFAULT_MMHG {
                    s.clone()
                } else {
                    each(&s, &|t| {
                        let tb = ic::maxwell_bonnell_to_normal(t, n.pressure_mmhg, kw)?;
                        ic::maxwell_bonnell_from_normal(tb, D1160_DEFAULT_MMHG, kw)
                    })?
                };
                each(&ic::edmister_okamoto_d1160_to_tbp_10mmhg(&at10)?, &|t| {
                    ic::maxwell_bonnell_to_normal(t, D1160_DEFAULT_MMHG, kw)
                })
            };
            let first = round(None)?;
            let mut flags = vec![FLAG_RIAZI_ONLY, FLAG_EQ_3_34];
            match n.sg {
                None => (first, M_D1160, flags, None),
                Some(sg) => {
                    // One Watson K for the curve from the first round's 50 % point, one more round (Q-A5, Q-B3).
                    let t50 = first
                        .iter()
                        .find(|p| p.0 == 50.0)
                        .map(|p| p.1)
                        .ok_or(AssayError::Missing {
                            what: "the D1160 50 % point",
                        })?;
                    let kw = fs_numerics::math::cbrt(1.8 * t50) / sg;
                    flags.push(FLAG_MAXWELL_BONNELL);
                    (round(Some(kw))?, M_D1160, flags, Some(kw))
                }
            }
        }
    };
    // The converted points must still rise (Riazi-Daubert is point by point and not monotone by construction).
    for i in 1..points.len() {
        if !(points[i].1 > points[i - 1].1) {
            return Err(AssayError::NotRising {
                index: i,
                percent: points[i].0,
                temperature: points[i].1,
            });
        }
    }
    if n.kind == CurveKind::D1160 && n.points[0].0 == 0.0 && points[0].0 > 0.0 {
        warnings.push(Warning {
            code: "d1160-start-not-converted",
            message: "the D1160 0 % point is not converted: it is more than 120 F below the 10 % point, the end of the API's \
                      chart, or its boiling point is at or below 478 K, where the two sources of the Maxwell-Bonnell \
                      Watson-K correction disagree (D151 Q-C2, D177)"
                .into(),
        });
    }
    let basis = if n.kind == CurveKind::Tbp || method == M_SD_AS_TBP {
        n.basis
    } else {
        Basis::Volume
    };
    let grade = if n.kind == CurveKind::Tbp {
        Grade::SingleSource
    } else {
        Grade::Estimated
    };
    Ok(TbpPoints {
        points,
        basis,
        method,
        grade,
        flags,
        warnings,
        watson_k,
    })
}

/// The working TBP curve of a normalised input (M5A-DESIGN 3.3).
pub fn working_tbp(n: &Normalised, opt: ConvertOptions) -> Result<(TbpPoints, WorkingCurve), AssayError> {
    let mut t = to_tbp(n, opt)?;
    let w = WorkingCurve::build(&t.points, n.ends, n.residue)?;
    if w.start_extrapolated || w.end_extrapolated {
        t.warnings.push(Warning {
            code: "riazi-ends-extrapolated",
            message: curve::RIAZI_ENDS_WARNING.into(),
        });
    }
    Ok((t, w))
}
