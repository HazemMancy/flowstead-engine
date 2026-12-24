//! Petroleum assay targets, part 3 (task M5A-5, D157): V071, a stream's distillation curves from its composition.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::assay::curve::{Ends, WorkingCurve};
use fs_components::assay::cut::{CutBy, CutRequest, CutResult, LightEndsInput, cut_curve, start_at_light_ends};
use fs_components::assay::interconvert as ic;
use fs_components::assay::stream::{Cell, CurvePoint, END_SPAN_MAX_K, PartKind, StreamPart, StreamTbp, TBP_PCTS};
use fs_components::assay::{Basis, ConvertOptions, CurveInput, CurveKind, D86Method, D2887Method, normalise, to_tbp};
use fs_numerics::math;
use serde::Deserialize;
use serde_json::Value;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

fn kind(s: &str) -> Result<CurveKind, String> {
    Ok(match s {
        "tbp" => CurveKind::Tbp,
        "d86" => CurveKind::D86,
        "d2887" => CurveKind::D2887,
        "d1160" => CurveKind::D1160,
        _ => return Err(format!("unknown curve kind '{s}'")),
    })
}

/// The light ends and cuts of an assay as a stream's components (D155: the assay's own composition).
fn parts(r: &CutResult) -> Vec<StreamPart> {
    let mut out: Vec<StreamPart> = r
        .light_ends
        .iter()
        .map(|l| StreamPart {
            tb: l
                .compound
                .tb
                .as_ref()
                .map_or(fs_components::assay::cut::CO2_ONE_ATM_K, |t| t.value),
            molar_mass: l.compound.molar_mass.value * 1e3,
            sg: l.sg,
            moles: l.mole_fraction,
            kind: PartKind::Compound { light_end: true },
        })
        .collect();
    out.extend(r.cuts.iter().map(|c| StreamPart {
        tb: c.tb,
        molar_mass: c.molar_mass,
        sg: c.sg,
        moles: c.mole_fraction,
        kind: PartKind::Cut,
    }));
    out
}

/// Mean of T over a cell by quadrature, independent of the cell's own formula for it: Simpson on `s = u^12`, which
/// makes the power-law branch smooth at its singular end.
fn cell_mean(c: &Cell) -> f64 {
    const N: usize = 20_000;
    let f = |u: f64| {
        let (u2, u4) = (u * u, u * u * (u * u));
        let u11 = u4 * u4 * u2 * u;
        (c.temperature(u11 * u) - c.tl) * 12.0 * u11
    };
    let h = 1.0 / N as f64;
    let v: Vec<f64> = (0..=N)
        .map(|i| {
            let w = if i == 0 || i == N {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(i as f64 * h)
        })
        .collect();
    c.tl + fs_numerics::sum(&v) * h / 3.0
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct RoundTripInput {
    /// Curve kind (tbp, or d86 converted by the engine's default method) and its points (percent, K), closed.
    kind: String,
    points_k: Vec<(f64, f64)>,
    basis: Option<String>,
    bulk_sg: f64,
    light_ends_in_curve: Option<Vec<(String, f64)>>,
    counts: Vec<usize>,
}

fn basis(s: Option<&str>) -> Result<Basis, String> {
    Ok(match s {
        None | Some("volume") => Basis::Volume,
        Some("mass") => Basis::Mass,
        Some("mole") => Basis::Mole,
        Some(x) => return Err(format!("unknown basis '{x}'")),
    })
}

fn working(k: CurveKind, b: Option<&str>, points: &[(f64, f64)]) -> Result<(WorkingCurve, Basis), String> {
    let e = |e: fs_components::assay::AssayError| e.to_string();
    let n = normalise(&CurveInput {
        kind: Some(k),
        basis: (k == CurveKind::Tbp).then_some(basis(b)?),
        points: points.to_vec(),
        ..Default::default()
    })
    .map_err(e)?;
    let t = to_tbp(&n, ConvertOptions::default()).map_err(e)?;
    Ok((
        WorkingCurve::build(&t.points, Ends::AsGiven, false).map_err(e)?,
        t.basis,
    ))
}

/// D86 band from TBP bands (`band` at each method percent), through the inverse chain (D157 Q-I11).
fn d86_band(tbp: &[(f64, f64)], band: &dyn Fn(f64) -> f64) -> Vec<(f64, f64)> {
    let t = |p: f64| tbp.iter().find(|q| (q.0 - p).abs() < 1e-9).map(|q| q.1);
    let d50 = |t: f64| 255.4 + math::pow((t - 255.4).max(0.0) / 0.8851, 1.0 / 1.0258);
    let Some(t50) = t(50.0) else {
        return Vec::new();
    };
    let b50 = band(50.0);
    let b = (d50(t50 + b50) - d50(t50)).abs().max((d50(t50 - b50) - d50(t50)).abs());
    let mut out = vec![(50.0, b)];
    for down in [true, false] {
        let mut segs: Vec<_> = ic::DAUBERT_D86_TBP
            .iter()
            .filter(|s| if down { s.0 <= 50.0 } else { s.1 >= 50.0 })
            .collect();
        segs.sort_by(|a, b| if down { b.0.total_cmp(&a.0) } else { a.0.total_cmp(&b.0) });
        let mut acc = b;
        for s in segs {
            let (Some(hi), Some(lo)) = (t(s.0), t(s.1)) else {
                break;
            };
            let x = |y: f64| math::pow(y.max(0.0) / s.2, 1.0 / s.3);
            let (y, d) = (hi - lo, band(s.0) + band(s.1));
            acc += (x(y + d) - x(y)).abs().max((x(y - d) - x(y)).abs());
            out.push((if down { s.1 } else { s.0 }, acc));
        }
    }
    out
}

/// V071, round trip: a closed curve cut into N pseudo-components, their composition turned back into curves, against
/// the curve that was cut. W is the TBP width of the cut a percent falls in.
/// - `max_interior_err_per_w`, `max_end_err_per_w`: largest |T - T(input)| / W, inside interior and end cuts, over
///   every N and every 0.5 %.
/// - `interior_err_k_n(N)`, `end_err_k_n(N)`: the same in K at each N; `convergence_violations`: steps of N at which
///   the interior error did not fall.
/// - `max_cut_mean_dev_k`: |mean of T over a cut - its Tb|, by quadrature.
/// - `falling_steps`: steps of the 0.5 % scan at which the curve falls, on any basis.
/// - `max_basis_dev_k`: volume, mass and mole curves at the same point of the same cut.
/// - `order_changed_bits`: outputs that differ in any bit when the components are reversed or rotated.
/// - `d86_max_err_per_band`, `d86_max_err_k`: D86 of the rebuilt TBP against D86 of the input TBP, by the propagated
///   band and in K; `d86_points` compared.
/// - `gap_points_n(N)`: points of the reported grid flagged as lying between cuts far apart (D157, gap ruling).
/// - `left_out_points_at(L)`: points of the reported grid left out, over all N, with an end-span limit of L K.
pub fn stream_round_trip(input: &Value) -> Result<Outputs, String> {
    let inp: RoundTripInput = parse(input)?;
    let e = |e: fs_components::assay::AssayError| e.to_string();
    let (curve, b) = working(kind(&inp.kind)?, inp.basis.as_deref(), &inp.points_k)?;
    let light_ends = LightEndsInput {
        items: inp.light_ends_in_curve.clone().unwrap_or_default(),
        basis: b,
        in_curve: inp.light_ends_in_curve.is_some(),
    };
    let mut o = Outputs::new();
    let (mut int_w, mut end_w, mut mean_dev, mut falls, mut basis_dev, mut bits) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0, 0.0_f64, 0.0);
    let (mut d86_ratio, mut d86_k, mut d86_n, mut violations) = (0.0_f64, 0.0_f64, 0.0, 0.0);
    let mut left = [(50.0, 0.0), (END_SPAN_MAX_K, 0.0), (150.0, 0.0)];
    let mut previous: Option<f64> = None;
    for &n in &inp.counts {
        let r = cut_curve(
            &curve,
            b,
            &CutRequest {
                name: "v071".into(),
                cuts: CutBy::Count(n),
                light_ends: light_ends.clone(),
                bulk_sg: Some(inp.bulk_sg),
                ..Default::default()
            },
        )
        .map_err(e)?;
        let p = parts(&r);
        // The round trip judges every point, so no reporting limit here.
        let s = StreamTbp::build(&p, f64::INFINITY).map_err(e)?;
        for c in &s.cells {
            mean_dev = mean_dev.max((cell_mean(c) - c.tb).abs());
        }
        let last = r.cuts.len() - 1;
        let place = |pct: f64| {
            r.cuts
                .iter()
                .position(|c| pct >= c.start_percent && pct <= c.end_percent)
        };
        let width = |k: usize| {
            r.cuts[k]
                .end_temperature
                .map_or(f64::NAN, |t| t - r.cuts[k].start_temperature)
        };
        let (mut int_k, mut end_k) = (0.0_f64, 0.0_f64);
        for i in 0..=200 {
            let pct = 0.5 * f64::from(i);
            let Some(k) = place(pct) else {
                continue; // the light ends' foot
            };
            let t = s.at(b, pct).map_err(e)?.temperature().ok_or("point left out")?;
            let want = curve.temperature(pct).ok_or("no input point")?;
            let err = (t - want).abs();
            if k == 0 || k == last {
                end_k = end_k.max(err);
                end_w = end_w.max(err / width(k));
            } else {
                int_k = int_k.max(err);
                int_w = int_w.max(err / width(k));
            }
        }
        o.insert(format!("interior_err_k_n({n})"), int_k);
        o.insert(format!("end_err_k_n({n})"), end_k);
        if previous.is_some_and(|q| int_k >= q) {
            violations += 1.0;
        }
        previous = Some(int_k);

        for basis in [Basis::Volume, Basis::Mass, Basis::Mole] {
            let mut prev = f64::NEG_INFINITY;
            for i in 0..=200 {
                let t = s
                    .at(basis, 0.5 * f64::from(i))
                    .map_err(e)?
                    .temperature()
                    .ok_or("point left out")?;
                if t < prev {
                    falls += 1.0;
                }
                prev = t;
            }
        }
        // The same places on the three axes: the cut boundaries and three points inside each interior cut.
        let axes = [Basis::Volume, Basis::Mass, Basis::Mole].map(|x| (x, s.boundaries(x)));
        for k in 0..axes[0].1.len().saturating_sub(1) {
            for f in [0.0, 0.25, 0.5, 0.75] {
                let ts = axes
                    .iter()
                    .map(|(x, bd)| {
                        let pct = bd[k].0 + f * (bd[k + 1].0 - bd[k].0);
                        s.at(*x, pct).map_err(e)?.temperature().ok_or("point left out".into())
                    })
                    .collect::<Result<Vec<f64>, String>>()?;
                basis_dev = basis_dev.max((ts[1] - ts[0]).abs()).max((ts[2] - ts[0]).abs());
            }
        }
        // Component order.
        let bits_of = |s: &StreamTbp| -> Result<Vec<u64>, String> {
            let mut v = vec![s.molar_mass.to_bits(), s.sg.to_bits(), s.meabp.to_bits()];
            for basis in [Basis::Volume, Basis::Mass, Basis::Mole] {
                for i in 0..=200 {
                    let t = s.at(basis, 0.5 * f64::from(i)).map_err(e)?.temperature();
                    v.push(t.ok_or("point left out")?.to_bits());
                }
            }
            Ok(v)
        };
        let reference = bits_of(&s)?;
        let mut q = p.clone();
        q.reverse();
        let mut variants = vec![q.clone()];
        q.rotate_left(n / 2 + 1);
        variants.push(q);
        for v in variants {
            let other = bits_of(&StreamTbp::build(&v, f64::INFINITY).map_err(e)?)?;
            bits += reference.iter().zip(&other).filter(|(a, b)| a != b).count() as f64;
        }
        // D86 from the volume TBP: the rebuilt curve against the one that was cut (volume curves without light ends).
        if b == Basis::Volume && inp.light_ends_in_curve.is_none() {
            let sample = |f: &dyn Fn(f64) -> Option<f64>| -> Vec<(f64, f64)> {
                ic::DAUBERT_D86_PCTS
                    .iter()
                    .filter_map(|&x| f(x).map(|t| (x, t)))
                    .collect()
            };
            let truth = sample(&|x| curve.temperature(x));
            let rebuilt = sample(&|x| s.at(Basis::Volume, x).ok().and_then(|q| q.temperature()));
            let mut w = Vec::new();
            if let (Ok(a), Ok(c)) = (
                ic::daubert_tbp_to_d86(&truth, &mut w),
                ic::daubert_tbp_to_d86(&rebuilt, &mut w),
            ) {
                let band = d86_band(&truth, &|x| {
                    place(x).map_or(
                        f64::NAN,
                        |k| if k == 0 || k == last { width(k) } else { 0.5 * width(k) },
                    )
                });
                for (x, d) in &c.points {
                    let (Some(d0), Some(bd)) = (
                        a.points.iter().find(|q| (q.0 - x).abs() < 1e-9),
                        band.iter().find(|q| (q.0 - x).abs() < 1e-9),
                    ) else {
                        continue;
                    };
                    d86_n += 1.0;
                    d86_k = d86_k.max((d - d0.1).abs());
                    d86_ratio = d86_ratio.max((d - d0.1).abs() / bd.1);
                }
            }
        }
        let reported = StreamTbp::build(&p, END_SPAN_MAX_K).map_err(e)?;
        let mut gaps = 0.0;
        for x in TBP_PCTS {
            if reported.at(b, x).map_err(e)?.gap().is_some() {
                gaps += 1.0;
            }
        }
        o.insert(format!("gap_points_n({n})"), gaps);
        for (limit, count) in &mut left {
            *count += left_out(&p, *limit)?;
        }
    }
    o.insert("max_interior_err_per_w".into(), int_w);
    o.insert("max_end_err_per_w".into(), end_w);
    o.insert("convergence_violations".into(), violations);
    o.insert("max_cut_mean_dev_k".into(), mean_dev);
    o.insert("falling_steps".into(), falls);
    o.insert("max_basis_dev_k".into(), basis_dev);
    o.insert("order_changed_bits".into(), bits);
    if d86_n > 0.0 {
        o.insert("d86_points".into(), d86_n);
        o.insert("d86_max_err_per_band".into(), d86_ratio);
        o.insert("d86_max_err_k".into(), d86_k);
    }
    for (limit, count) in left {
        o.insert(format!("left_out_points_at({limit})"), count);
    }
    Ok(o)
}

fn left_out(p: &[StreamPart], limit: f64) -> Result<f64, String> {
    let s = StreamTbp::build(p, limit).map_err(|e| e.to_string())?;
    let mut n = 0.0;
    for x in TBP_PCTS {
        if matches!(
            s.at(Basis::Volume, x).map_err(|e| e.to_string())?,
            CurvePoint::LeftOut { .. }
        ) {
            n += 1.0;
        }
    }
    Ok(n)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct InverseCurve {
    name: String,
    kind: String,
    /// "daubert1994" (default) or "riaziDaubert1986" (D86 only).
    method: Option<String>,
    sg: Option<f64>,
    points_k: Vec<(f64, f64)>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct InverseInput {
    curves: Vec<InverseCurve>,
}

/// V071, inversion: curve to TBP by the engine's method, then back by the inverse. `dev_k(name)`: the largest
/// difference at the method's percents; `points(name)`: how many are compared.
pub fn stream_inverse_identity(input: &Value) -> Result<Outputs, String> {
    let inp: InverseInput = parse(input)?;
    let mut o = Outputs::new();
    for c in &inp.curves {
        let e = |e: fs_components::assay::AssayError| format!("{}: {e}", c.name);
        let k = kind(&c.kind)?;
        let rd = c.method.as_deref() == Some("riaziDaubert1986");
        let n = normalise(&CurveInput {
            kind: Some(k),
            points: c.points_k.clone(),
            sg: c.sg,
            ..Default::default()
        })
        .map_err(e)?;
        let opt = ConvertOptions {
            d86: if rd {
                D86Method::RiaziDaubert1986
            } else {
                D86Method::Daubert1994
            },
            // The method whose inverse is tested here; the default takes the curve as it is (D177).
            d2887: D2887Method::DaubertDirect,
        };
        let tbp = to_tbp(&n, opt).map_err(e)?.points;
        let mut w = Vec::new();
        let back = match (k, rd) {
            (CurveKind::D86, false) => ic::daubert_tbp_to_d86(&tbp, &mut w).map_err(e)?,
            (CurveKind::D86, true) => ic::riazi_daubert_tbp_to_d86(&tbp),
            (CurveKind::D2887, _) => ic::daubert_tbp_to_sd(&tbp).map_err(e)?,
            (CurveKind::D1160, _) => {
                ic::tbp_to_d1160_10mmhg(&tbp, c.sg.ok_or("a D1160 curve needs its SG")?).map_err(e)?
            }
            (CurveKind::Tbp, _) => return Err(format!("{}: nothing to invert", c.name)),
        };
        let (mut dev, mut count) = (0.0_f64, 0.0);
        for (p, t) in &back.points {
            if let Some(q) = c.points_k.iter().find(|q| (q.0 - p).abs() < 1e-9) {
                dev = dev.max((q.1 - t).abs());
                count += 1.0;
            }
        }
        o.insert(format!("dev_k({})", c.name), dev);
        o.insert(format!("points({})", c.name), count);
    }
    Ok(o)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct MeasuredPair {
    name: String,
    /// "d86" or "d2887": the measured curve the measured TBP is converted to.
    kind: String,
    tbp_k: Vec<(f64, f64)>,
    measured_k: Vec<(f64, f64)>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct WithheldCrude {
    name: String,
    /// The whole printed curve (percent, K), closed.
    points_k: Vec<(f64, f64)>,
    bulk_sg: f64,
    /// Interior cut temperatures used, K; the curve's other interior points are withheld.
    cuts_k: Vec<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct OpenCrude {
    name: String,
    start_light_end: Option<String>,
    points_k: Vec<(f64, f64)>,
    bulk_sg: f64,
    residue_sg: f64,
    cuts_k: Vec<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct PublishedInput {
    pairs: Vec<MeasuredPair>,
    withheld: Vec<WithheldCrude>,
    open: Vec<OpenCrude>,
}

/// V071, published data (report-only, D157 Q-I11).
/// - `aad_k(pair)`, `max_k(pair)`: the measured TBP converted to D86 or D2887 against the measured curve.
/// - `withheld_k(crude, T)`: a crude cut at some of its printed boundaries; the rebuilt TBP at the yield of a
///   printed boundary that was not a cut, minus its printed temperature; `withheld_max_per_w(crude)`: by the width of
///   the cut it falls in.
/// - `left_out_points_at(crude, L)`: open crudes with a residue lump, grid points left out at a span limit of L K;
///   `residue_implied_span_k(crude)`.
pub fn stream_published(input: &Value) -> Result<Outputs, String> {
    let inp: PublishedInput = parse(input)?;
    let mut o = Outputs::new();
    for p in &inp.pairs {
        let e = |e: fs_components::assay::AssayError| format!("{}: {e}", p.name);
        let mut w = Vec::new();
        let r = match kind(&p.kind)? {
            CurveKind::D86 => ic::daubert_tbp_to_d86(&p.tbp_k, &mut w),
            CurveKind::D2887 => ic::daubert_tbp_to_sd(&p.tbp_k),
            _ => return Err(format!("{}: d86 or d2887", p.name)),
        }
        .map_err(e)?;
        let dev: Vec<f64> = r
            .points
            .iter()
            .filter_map(|(x, t)| {
                p.measured_k
                    .iter()
                    .find(|q| (q.0 - x).abs() < 1e-9)
                    .map(|q| (t - q.1).abs())
            })
            .collect();
        o.insert(format!("points({})", p.name), dev.len() as f64);
        o.insert(format!("aad_k({})", p.name), dev.iter().sum::<f64>() / dev.len() as f64);
        o.insert(format!("max_k({})", p.name), dev.iter().fold(0.0, |a, &b| a.max(b)));
    }
    let cut = |points: &[(f64, f64)], cuts: &[f64], sg: f64, residue: Option<f64>| -> Result<CutResult, String> {
        let w = WorkingCurve::build(points, Ends::AsGiven, false).map_err(|e| e.to_string())?;
        let req = CutRequest {
            name: "v071".into(),
            cuts: CutBy::Temperatures(cuts.to_vec()),
            bulk_sg: Some(sg),
            residue_sg: residue,
            ..Default::default()
        };
        cut_curve(&w, Basis::Volume, &req).map_err(|e| e.to_string())
    };
    for c in &inp.withheld {
        let r = cut(&c.points_k, &c.cuts_k, c.bulk_sg, None)?;
        let s = StreamTbp::build(&parts(&r), f64::INFINITY).map_err(|e| e.to_string())?;
        let mut worst = 0.0_f64;
        for &(p, t) in &c.points_k[1..c.points_k.len() - 1] {
            if c.cuts_k.iter().any(|x| (x - t).abs() < 1e-6) {
                continue;
            }
            let got = s
                .at(Basis::Volume, p)
                .map_err(|e| e.to_string())?
                .temperature()
                .ok_or("point left out")?;
            o.insert(format!("withheld_k({}, {t:.1})", c.name), got - t);
            let k = r
                .cuts
                .iter()
                .find(|k| p >= k.start_percent && p <= k.end_percent)
                .ok_or("no cut there")?;
            let w = k.end_temperature.ok_or("an open cut")? - k.start_temperature;
            worst = worst.max((got - t).abs() / w);
        }
        o.insert(format!("withheld_max_per_w({})", c.name), worst);
    }
    for c in &inp.open {
        let mut points = c.points_k.clone();
        if let Some(le) = &c.start_light_end {
            let li = LightEndsInput {
                items: vec![(le.clone(), 0.01)],
                basis: Basis::Volume,
                in_curve: false,
            };
            points.insert(0, start_at_light_ends(&points, &li).map_err(|e| e.to_string())?.0);
        }
        let r = cut(&points, &c.cuts_k, c.bulk_sg, Some(c.residue_sg))?;
        let p = parts(&r);
        open_round_trip(&c.name, &points, &r, &p, &mut o)?;
        for limit in [50.0, END_SPAN_MAX_K, 150.0] {
            o.insert(format!("left_out_points_at({}, {limit})", c.name), left_out(&p, limit)?);
        }
        let s = StreamTbp::build(&p, END_SPAN_MAX_K).map_err(|e| e.to_string())?;
        let mut gaps = 0.0;
        for x in TBP_PCTS {
            if s.at(Basis::Volume, x).map_err(|e| e.to_string())?.gap().is_some() {
                gaps += 1.0;
            }
        }
        o.insert(format!("gap_points({})", c.name), gaps);
        let last = s.cells.last().ok_or("no cuts")?;
        o.insert(format!("residue_implied_span_k({})", c.name), last.tr - last.tl);
    }
    Ok(o)
}

/// An open crude's rebuilt TBP against the curve that was cut, below the residue: largest error by the width of the
/// cut a point falls in (`open_interior_err_per_w`, `open_end_err_per_w`: the first cut, and the last below the
/// residue) and in K. Every point is judged, reported or not.
fn open_round_trip(
    name: &str,
    points: &[(f64, f64)],
    r: &CutResult,
    p: &[StreamPart],
    o: &mut Outputs,
) -> Result<(), String> {
    let curve = WorkingCurve::build(points, Ends::AsGiven, false).map_err(|e| e.to_string())?;
    let s = StreamTbp::build(p, f64::INFINITY).map_err(|e| e.to_string())?;
    let last = r.cuts.len() - 2;
    let (mut iw, mut ew, mut ik, mut ek) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for i in 0..=1000 {
        let pct = 0.1 * f64::from(i);
        let Some(k) = r.cuts[..=last]
            .iter()
            .position(|c| pct >= c.start_percent && pct <= c.end_percent)
        else {
            continue;
        };
        let c = &r.cuts[k];
        let w = c.end_temperature.ok_or("an open cut")? - c.start_temperature;
        let got = s
            .at(Basis::Volume, pct)
            .map_err(|e| e.to_string())?
            .temperature()
            .ok_or("point left out")?;
        let err = (got - curve.temperature(pct).ok_or("no input point")?).abs();
        if k == 0 || k == last {
            (ew, ek) = (ew.max(err / w), ek.max(err));
        } else {
            (iw, ik) = (iw.max(err / w), ik.max(err));
        }
    }
    o.insert(format!("open_interior_err_per_w({name})"), iw);
    o.insert(format!("open_end_err_per_w({name})"), ew);
    o.insert(format!("open_interior_err_k({name})"), ik);
    o.insert(format!("open_end_err_k({name})"), ek);
    Ok(())
}

/// V071, plateaus: one compound, then two (n-hexane and toluene, volumes 1:1). Exact answers.
/// - `one_max_dev_k`: |T - Tb| over the whole curve, three bases.
/// - `two_max_dev_k`: |T - the plateau's Tb| below and above the jump; `two_jump_dev_k`: |T(50 %) - the mean|.
pub fn stream_plateaus(input: &Value) -> Result<Outputs, String> {
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields, rename_all = "camelCase")]
    struct In {
        /// (Tb K, M kg/kmol, SG).
        light: (f64, f64, f64),
        heavy: (f64, f64, f64),
    }
    let inp: In = parse(input)?;
    let e = |e: fs_components::assay::AssayError| e.to_string();
    let part = |c: (f64, f64, f64)| StreamPart {
        tb: c.0,
        molar_mass: c.1,
        sg: c.2,
        moles: c.2 / c.1, // one volume
        kind: PartKind::Compound { light_end: false },
    };
    let mut o = Outputs::new();
    let one = StreamTbp::build(&[part(inp.light)], END_SPAN_MAX_K).map_err(e)?;
    let two = StreamTbp::build(&[part(inp.heavy), part(inp.light)], END_SPAN_MAX_K).map_err(e)?;
    let (mut d1, mut d2) = (0.0_f64, 0.0_f64);
    for i in 0..=100 {
        let p = f64::from(i);
        for b in [Basis::Volume, Basis::Mass, Basis::Mole] {
            let t = one.at(b, p).map_err(e)?.temperature().ok_or("left out")?;
            d1 = d1.max((t - inp.light.0).abs());
        }
        let t = two.at(Basis::Volume, p).map_err(e)?.temperature().ok_or("left out")?;
        if i < 50 {
            d2 = d2.max((t - inp.light.0).abs());
        } else if i > 50 {
            d2 = d2.max((t - inp.heavy.0).abs());
        } else {
            o.insert("two_jump_dev_k".into(), (t - 0.5 * (inp.light.0 + inp.heavy.0)).abs());
        }
    }
    o.insert("one_max_dev_k".into(), d1);
    o.insert("two_max_dev_k".into(), d2);
    Ok(o)
}

/// V071, gap: a stream through the API's `petroleumProperties`. `tbp_gap_warned`, `d86_gap_warned`,
/// `d2887_gap_warned`: 1 when the warning is there; `names_both`: 1 when the TBP warning names both neighbours;
/// `tbp_points`, `d86_points`: points reported.
pub fn stream_gap(input: &Value) -> Result<Outputs, String> {
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields, rename_all = "camelCase")]
    struct In {
        /// (name, Tb K, M kg/kmol, SG, mole fraction).
        cuts: Vec<(String, f64, f64, f64, f64)>,
        neighbours: Option<(String, String)>,
    }
    let inp: In = parse(input)?;
    let hypo: Vec<Value> = inp
        .cuts
        .iter()
        .map(|c| {
            serde_json::json!({"name": c.0, "normalBoilingPoint": c.1, "molecularWeight": c.2, "specificGravity": c.3})
        })
        .collect();
    let req = serde_json::json!({
        "flowsheet": {"compounds": inp.cuts.iter().map(|c| c.0.clone()).collect::<Vec<_>>(), "hypotheticals": hypo},
        "composition": inp.cuts.iter().map(|c| (c.0.clone(), Value::from(c.4))).collect::<serde_json::Map<_, _>>(),
    });
    let out: Value =
        serde_json::from_str(&fs_api::handle("petroleumProperties", &req.to_string())).map_err(|e| e.to_string())?;
    if let Some(e) = out.get("error") {
        return Err(format!("refused: {e}"));
    }
    let r: fs_api::contract::PetroleumPropertiesResult =
        serde_json::from_value(out["result"].clone()).map_err(|e| e.to_string())?;
    let find = |code: &str| r.warnings.iter().find(|w| w.starts_with(code));
    let flag = |b: bool| if b { 1.0 } else { 0.0 };
    let mut o = Outputs::new();
    for k in ["tbp", "d86", "d2887"] {
        o.insert(format!("{k}_gap_warned"), flag(find(&format!("{k}-gap:")).is_some()));
        let n = r.curves.iter().find(|c| c.kind == k).map_or(0, |c| c.points.len());
        o.insert(format!("{k}_points"), n as f64);
    }
    if let Some((a, b)) = &inp.neighbours {
        let both = find("tbp-gap:").is_some_and(|w| w.contains(a.as_str()) && w.contains(b.as_str()));
        o.insert("names_both".into(), flag(both));
    }
    Ok(o)
}
