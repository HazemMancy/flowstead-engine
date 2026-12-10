//! V070 (task M5A-4, D156 Q-G10): PNA by Riazi and Daubert (1986), Ind. Eng. Chem. Process Des. Dev. 25, 1009-1015
//! ([RD86]), against the paper's own bank and statistics (consistency, not out-of-sample validation), the [R05]
//! section 3.5.1 worked example, and report-only checks of the engine's pipeline and of the corrected heavy-fraction
//! Eqs. 19-20.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::assay::cut::{pna, pna_light, pna_m_parameter};
use fs_numerics::math;
use serde::Deserialize;
use serde_json::Value;

const RANKINE: f64 = 459.67;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

fn f_to_k(f: f64) -> f64 {
    (f + RANKINE) / 1.8
}

/// One fraction of [RD86] Table I (light, pp. 1010-1011): M, Tb (F), S (SG 60/60 F), m, measured P, N, A (vol %).
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Light {
    no: u32,
    m: f64,
    tb_f: f64,
    s: f64,
    m_param: f64,
    p: f64,
    n: f64,
    a: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LightInput {
    rows: Vec<Light>,
}

/// Average and largest absolute deviation, percent.
fn av_max(d: &[f64]) -> (f64, f64) {
    let n = d.len().max(1) as f64;
    (fs_numerics::sum(d) / n, d.iter().copied().fold(0.0, f64::max))
}

/// V070 (a): [RD86] Eqs. 15, 16, 10 (the engine's [`pna_light`], [R05] Eqs. 3.77-3.78) on Table I with S and m as
/// printed, not clipped or normalised (the paper's statistic): `eq15.{p,n,a}.{av,max}`, absolute deviation in vol %,
/// against the paper's Table III row "eq 15, 16, 10". `n_rows`. Report-only: the engine's own pipeline
/// ([`pna`]: m from Tb and SG through [R05] Eq. 2.115, clipped and normalised; refused above M 200), as
/// `pipeline.{p,n,a}.{av,max}` over `pipeline.n` fractions; and the worst rows `eq15.a.worst_no`.
pub fn table_iii(input: &Value) -> Result<Outputs, String> {
    let inp: LightInput = parse(input)?;
    let mut out = Outputs::new();
    let (mut dp, mut dn, mut da) = (Vec::new(), Vec::new(), Vec::new());
    let (mut qp, mut qn, mut qa) = (Vec::new(), Vec::new(), Vec::new());
    let mut worst = (0.0_f64, 0u32);
    for r in &inp.rows {
        let (xp, xn) = pna_light(r.s, r.m_param);
        let (p, n) = (100.0 * xp, 100.0 * xn);
        let a = 100.0 - p - n;
        dp.push((p - r.p).abs());
        dn.push((n - r.n).abs());
        da.push((a - r.a).abs());
        if (a - r.a).abs() > worst.0 {
            worst = ((a - r.a).abs(), r.no);
        }
        if let Some(e) = pna(f_to_k(r.tb_f), r.s, r.m) {
            qp.push((100.0 * e.paraffins - r.p).abs());
            qn.push((100.0 * e.naphthenes - r.n).abs());
            qa.push((100.0 * e.aromatics - r.a).abs());
        }
    }
    for (k, d) in [
        ("eq15.p", &dp),
        ("eq15.n", &dn),
        ("eq15.a", &da),
        ("pipeline.p", &qp),
        ("pipeline.n", &qn),
    ] {
        let (av, mx) = av_max(d);
        out.insert(format!("{k}.av"), av);
        out.insert(format!("{k}.max"), mx);
    }
    let (av, mx) = av_max(&qa);
    out.insert("pipeline.a.av".into(), av);
    out.insert("pipeline.a.max".into(), mx);
    out.insert("pipeline.count".into(), qa.len() as f64);
    out.insert("eq15.a.worst_no".into(), f64::from(worst.1));
    out.insert("n_rows".into(), inp.rows.len() as f64);
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct ExampleInput {
    /// K.
    tb: f64,
    sg: f64,
    /// kg/kmol.
    m: f64,
}

/// V070 (a): [R05] Example 3.16 (p. 126) through the engine: `i` (Eq. 2.115), `n` (Eq. 2.114), `m` (Eq. 3.50),
/// `xp_raw`, `xn_raw`, `xa_raw` (Eqs. 3.77, 3.78, 3.72), and the clipped, normalised `xp`, `xn`, `xa` of [`pna`].
pub fn example_3_16(input: &Value) -> Result<Outputs, String> {
    let inp: ExampleInput = parse(input)?;
    let (i, n, m) = pna_m_parameter(inp.tb, inp.sg, inp.m);
    let (xp, xn) = pna_light(inp.sg, m);
    let e = pna(inp.tb, inp.sg, inp.m).ok_or("PNA refused")?;
    let mut out = Outputs::new();
    for (k, v) in [
        ("i", i),
        ("n", n),
        ("m", m),
        ("xp_raw", xp),
        ("xn_raw", xn),
        ("xa_raw", 1.0 - xp - xn),
        ("xp", e.paraffins),
        ("xn", e.naphthenes),
        ("xa", e.aromatics),
    ] {
        out.insert(k.into(), v);
    }
    Ok(out)
}

/// One fraction of Riazi and Daubert (1980) Table II or III (the D154 transcription): M, Tb (F), n20, SG, measured
/// mole fractions.
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Rd80 {
    m: f64,
    tb_f: f64,
    n20: f64,
    sg: f64,
    xp: f64,
    xn: f64,
    xa: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Rd80Input {
    rows: Vec<Rd80>,
}

/// CH weight ratio: [RD86] Eq. 25 (M 70-300, Tb 80-650 F) or Eq. 30 with I by Eq. 31 (M 300-600, Tb 650-1000 F);
/// Tb in R.
fn ch(tb_r: f64, s: f64) -> f64 {
    if tb_r <= 650.0 + RANKINE {
        17.220
            * math::exp(8.25e-3 * tb_r + 16.94 * s - 6.94e-3 * tb_r * s)
            * math::pow(tb_r, -2.725)
            * math::pow(s, -6.798)
    } else {
        let i = 2.341e-2
            * math::exp(6.464e-4 * tb_r + 5.144 * s - 3.289e-4 * tb_r * s)
            * math::pow(tb_r, -0.407)
            * math::pow(s, -3.333);
        3.408e-22
            * math::exp(4.684e-3 * tb_r + 103.12 * i - 0.0152 * tb_r * i)
            * math::pow(tb_r, -0.786)
            * math::pow(i, -21.567)
    }
}

/// Report-only (D156 Q-G10): on Riazi and Daubert (1980) Tables II (light) and III (heavy) as transcribed for D154,
/// average absolute deviation in fractions of
/// - `engine.{p,n,a}`: the engine's [`pna`] (light fractions only; `engine.count`);
/// - `eq19_rd86.{p,n,a}`: [RD86] Eqs. 19-20 as the paper prints them (m's coefficient 0.74855 with P in percent,
///   0.0074855 as a fraction) and `eq19_r05.{p,n,a}` with [R05] Eq. 3.81's 0.074855 (ten times too large, D156):
///   heavy fractions (M > 200), CH by Eq. 25 or 30.
///   These fractions are rows 57-68 of [RD86] Table II, the paper's own bank: consistency, not validation.
pub fn rd80(input: &Value) -> Result<Outputs, String> {
    let inp: Rd80Input = parse(input)?;
    let mut out = Outputs::new();
    let mut eng = [Vec::new(), Vec::new(), Vec::new()];
    let mut r05 = [Vec::new(), Vec::new(), Vec::new()];
    let mut rd86 = [Vec::new(), Vec::new(), Vec::new()];
    for r in &inp.rows {
        let meas = [r.xp, r.xn, r.xa];
        if let Some(e) = pna(f_to_k(r.tb_f), r.sg, r.m) {
            for (k, v) in [e.paraffins, e.naphthenes, e.aromatics].iter().enumerate() {
                eng[k].push((v - meas[k]).abs());
            }
        }
        if r.m > 200.0 {
            let m = r.m * (r.n20 - 1.475);
            let c = ch(r.tb_f + RANKINE, r.sg);
            for (coef, sink) in [(0.074855, &mut r05), (0.0074855, &mut rd86)] {
                let p = 1.9382 + coef * m - 0.19966 * c;
                let n = -0.4226 - 0.00777 * m + 0.107625 * c;
                for (k, v) in [p, n, 1.0 - p - n].iter().enumerate() {
                    sink[k].push((v - meas[k]).abs());
                }
            }
        }
    }
    for (name, d) in [("engine", &eng), ("eq19_r05", &r05), ("eq19_rd86", &rd86)] {
        for (k, x) in ["p", "n", "a"].iter().zip(d.iter()) {
            out.insert(format!("{name}.{k}"), av_max(x).0);
        }
    }
    out.insert("engine.count".into(), eng[0].len() as f64);
    out.insert("heavy.count".into(), rd86[0].len() as f64);
    Ok(out)
}
