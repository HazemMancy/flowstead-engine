//! Petroleum assay targets (task M5A-1, D151): V062 interconversion against Riazi 2005's own calculated columns,
//! V063 end extrapolation out of sample, the working curve's consistency, and the D86 method comparison.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::assay::curve::{Ends, RiaziFit, WorkingCurve, riazi_fit, riazi_fit_at};
use fs_components::assay::interconvert as ic;
use fs_components::assay::{ConvertOptions, CurveInput, CurveKind, D86Method, D2887Method, normalise, to_tbp};
use serde::Deserialize;
use serde_json::Value;

const C0: f64 = 273.15;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

fn key(prop: &str, pct: f64) -> String {
    format!("{prop}({pct} %)")
}

fn kind(s: &str) -> Result<CurveKind, String> {
    Ok(match s {
        "tbp" => CurveKind::Tbp,
        "d86" => CurveKind::D86,
        "d2887" => CurveKind::D2887,
        "d1160" => CurveKind::D1160,
        k => return Err(format!("unknown curve kind '{k}'")),
    })
}

fn ends(s: Option<&str>) -> Result<Ends, String> {
    Ok(match s {
        None | Some("asGiven") => Ends::AsGiven,
        Some("riazi") => Ends::Riazi,
        Some(x) => return Err(format!("unknown ends '{x}'")),
    })
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct InterconvertInput {
    kind: String,
    /// (percent, C)
    points_c: Vec<(f64, f64)>,
    sg: Option<f64>,
    pressure_mmhg: Option<f64>,
    d86_method: Option<String>,
    d2887_method: Option<String>,
    /// "tbp" (default, the full conversion), "d86" (D2887 to D86 only), "tbp10mmhg" (Eq. 3.34 only).
    stage: Option<String>,
}

/// V062: converted temperatures, C, by percent.
pub fn interconvert(input: &Value) -> Result<Outputs, String> {
    let inp: InterconvertInput = parse(input)?;
    let pts: Vec<(f64, f64)> = inp.points_c.iter().map(|&(p, t)| (p, t + C0)).collect();
    let d86 = match inp.d86_method.as_deref() {
        None | Some("daubert1994") => D86Method::Daubert1994,
        Some("riaziDaubert1986") => D86Method::RiaziDaubert1986,
        Some(m) => return Err(format!("unknown d86Method '{m}'")),
    };
    let d2887 = match inp.d2887_method.as_deref() {
        Some("asTbp") => D2887Method::AsTbp,
        None | Some("daubertDirect") => D2887Method::DaubertDirect,
        Some("viaD86Daubert") => D2887Method::ViaD86Daubert,
        Some("viaD86RiaziDaubert") => D2887Method::ViaD86RiaziDaubert,
        Some(m) => return Err(format!("unknown d2887Method '{m}'")),
    };
    let out_pts = match inp.stage.as_deref() {
        None | Some("tbp") => {
            let n = normalise(&CurveInput {
                kind: Some(kind(&inp.kind)?),
                points: pts,
                sg: inp.sg,
                pressure: inp.pressure_mmhg.map(|p| p * fs_components::assay::PA_PER_MMHG),
                ..CurveInput::default()
            })
            .map_err(|e| e.to_string())?;
            to_tbp(&n, ConvertOptions { d86, d2887 })
                .map_err(|e| e.to_string())?
                .points
        }
        Some("d86") => match d2887 {
            D2887Method::ViaD86RiaziDaubert => ic::riazi_daubert_sd_to_d86(&pts),
            _ => ic::daubert_sd_to_d86(&pts),
        }
        .map_err(|e| e.to_string())?,
        Some("tbp10mmhg") => ic::edmister_okamoto_d1160_to_tbp_10mmhg(&pts).map_err(|e| e.to_string())?,
        Some(s) => return Err(format!("unknown stage '{s}'")),
    };
    Ok(out_pts.iter().map(|&(p, t)| (key("t_c", p), t - C0)).collect())
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct RiaziCurveInput {
    to_k: f64,
    a: f64,
    b: f64,
    percents: Vec<f64>,
}

/// V062: [R05] Eq. 3.35 at the printed To, A, B (100 % is evaluated at x = 0.99, as Table 3.14 does).
pub fn riazi_curve(input: &Value) -> Result<Outputs, String> {
    let inp: RiaziCurveInput = parse(input)?;
    let f = RiaziFit {
        to: inp.to_k,
        a: inp.a,
        b: inp.b,
        r2: 1.0,
        n: 0,
    };
    Ok(inp
        .percents
        .iter()
        .map(|&p| (key("t_k", p), f.temperature((p / 100.0).min(0.99))))
        .collect())
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct RegressionInput {
    points_k: Vec<(f64, f64)>,
    to_k: Option<f64>,
}

/// V062 (report-only): Eq. 3.36 regression at the printed To, or with To optimised (`toK` absent).
pub fn riazi_regression(input: &Value) -> Result<Outputs, String> {
    let inp: RegressionInput = parse(input)?;
    let f = match inp.to_k {
        Some(to) => riazi_fit_at(&inp.points_k, to, None),
        None => riazi_fit(&inp.points_k, None),
    }
    .map_err(|e| e.to_string())?;
    Ok(Outputs::from([
        ("to_k".into(), f.to),
        ("a".into(), f.a),
        ("b".into(), f.b),
        ("r2".into(), f.r2),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Curve {
    name: String,
    points_k: Vec<(f64, f64)>,
    #[serde(default)]
    residue: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CurvesInput {
    curves: Vec<Curve>,
    ends: Option<String>,
}

/// V063 consistency: the working curve reproduces every given point exactly and never falls (0.01 % grid).
pub fn working_curve_identity(input: &Value) -> Result<Outputs, String> {
    let inp: CurvesInput = parse(input)?;
    let sh = ends(inp.ends.as_deref())?;
    let mut max_dev = 0.0_f64;
    let mut falls = 0.0;
    for c in &inp.curves {
        let w = WorkingCurve::build(&c.points_k, sh, c.residue).map_err(|e| format!("{}: {e}", c.name))?;
        for &(p, t) in &c.points_k {
            let v = w
                .temperature(p)
                .ok_or_else(|| format!("{}: no value at {p} %", c.name))?;
            max_dev = max_dev.max((v - t).abs());
        }
        let grid = w.tabulate(0.01);
        falls += grid.windows(2).filter(|q| !(q[1].1 > q[0].1)).count() as f64;
    }
    Ok(Outputs::from([
        ("max_abs_dev_at_points_k".into(), max_dev),
        ("non_rising_steps".into(), falls),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct EndInput {
    /// The points the curve is built from (the fit set).
    points_k: Vec<(f64, f64)>,
    predict: Vec<f64>,
    #[serde(default)]
    residue: bool,
}

/// V063 (report-only): the working curve with Eq. 3.35 ends (the option) built from a subset predicts held-out
/// percents (100 % is predicted by the 99 % end of
/// an open-ended curve, Q-A7).
pub fn end_extrapolation(input: &Value) -> Result<Outputs, String> {
    let inp: EndInput = parse(input)?;
    let w = WorkingCurve::build(&inp.points_k, Ends::Riazi, inp.residue).map_err(|e| e.to_string())?;
    inp.predict
        .iter()
        .map(|&p| {
            let q = p.min(w.end());
            w.temperature(q)
                .map(|t| (key("t_k", p), t))
                .ok_or_else(|| format!("no working-curve value at {p} %"))
        })
        .collect()
}

/// V063 leave-one-out on full curves with the Eq. 3.35 ends (the option): hold out the lowest and the highest
/// given point of each curve in turn, build from the rest, predict the held-out point. Outputs each prediction's
/// deviation (K) or, where the fit degenerates and is refused, a refusal count; the worst and mean absolute
/// deviations at each end.
pub fn end_leave_one_out(input: &Value) -> Result<Outputs, String> {
    let inp: CurvesInput = parse(input)?;
    let mut out = Outputs::new();
    let (mut lo, mut hi, mut refused) = (Vec::new(), Vec::new(), 0.0);
    for c in &inp.curves {
        let n = c.points_k.len();
        for (end, idx) in [("low", 0), ("high", n - 1)] {
            let held = c.points_k[idx];
            let rest: Vec<(f64, f64)> = c
                .points_k
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != idx)
                .map(|(_, p)| *p)
                .collect();
            let label = format!("{}, {end} {} %", c.name, held.0);
            match WorkingCurve::build(&rest, Ends::Riazi, c.residue) {
                Err(_) => {
                    refused += 1.0;
                    out.insert(format!("refused({label})"), 1.0);
                }
                Ok(w) => {
                    let t = w
                        .temperature(held.0.min(w.end()))
                        .ok_or_else(|| format!("{label}: no value"))?;
                    let d = t - held.1;
                    out.insert(format!("dev_k({label})"), d);
                    if end == "low" {
                        lo.push(d.abs());
                    } else {
                        hi.push(d.abs());
                    }
                }
            }
        }
    }
    let mean = |v: &[f64]| fs_numerics::sum(v) / v.len().max(1) as f64;
    let max = |v: &[f64]| v.iter().copied().fold(0.0_f64, f64::max);
    out.insert("max_abs_dev_low_k".into(), max(&lo));
    out.insert("max_abs_dev_high_k".into(), max(&hi));
    out.insert("mean_abs_dev_low_k".into(), mean(&lo));
    out.insert("mean_abs_dev_high_k".into(), mean(&hi));
    out.insert("refused".into(), refused);
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct ComparisonInput {
    /// Each sample: D86 and TBP at the same volume percents, C.
    samples: Vec<Sample>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Sample {
    name: String,
    d86_c: Vec<(f64, f64)>,
    tbp_c: Vec<(f64, f64)>,
}

#[allow(clippy::float_cmp, reason = "method percents are exact constants")]
/// V063 (report-only, D150 Q-A3): Daubert 1994 and Riazi-Daubert 1986 D86 to TBP against measured TBP: AAD, C,
/// over the percents both methods give, per sample and overall.
pub fn d86_method_comparison(input: &Value) -> Result<Outputs, String> {
    let inp: ComparisonInput = parse(input)?;
    let mut out = Outputs::new();
    let (mut all_d, mut all_r) = (Vec::new(), Vec::new());
    for s in &inp.samples {
        let n = normalise(&CurveInput {
            kind: Some(CurveKind::D86),
            points: s.d86_c.iter().map(|&(p, t)| (p, t + C0)).collect(),
            ..CurveInput::default()
        })
        .map_err(|e| e.to_string())?;
        let run = |m| {
            to_tbp(
                &n,
                ConvertOptions {
                    d86: m,
                    ..ConvertOptions::default()
                },
            )
            .map(|t| t.points)
            .map_err(|e| format!("{}: {e}", s.name))
        };
        let d = run(D86Method::Daubert1994)?;
        let r = run(D86Method::RiaziDaubert1986)?;
        let (mut dd, mut rr) = (Vec::new(), Vec::new());
        for &(p, t) in &s.tbp_c {
            let (Some(a), Some(b)) = (
                d.iter().find(|q| q.0 == p).map(|q| q.1 - C0),
                r.iter().find(|q| q.0 == p).map(|q| q.1 - C0),
            ) else {
                continue;
            };
            dd.push((a - t).abs());
            rr.push((b - t).abs());
        }
        let m = |v: &[f64]| fs_numerics::sum(v) / v.len().max(1) as f64;
        out.insert(format!("aad_c({}, Daubert 1994)", s.name), m(&dd));
        out.insert(format!("aad_c({}, Riazi-Daubert 1986)", s.name), m(&rr));
        out.insert(format!("points({})", s.name), dd.len() as f64);
        all_d.extend(dd);
        all_r.extend(rr);
    }
    let m = |v: &[f64]| fs_numerics::sum(v) / v.len().max(1) as f64;
    out.insert("aad_c(all, Daubert 1994)".into(), m(&all_d));
    out.insert("aad_c(all, Riazi-Daubert 1986)".into(), m(&all_r));
    Ok(out)
}
