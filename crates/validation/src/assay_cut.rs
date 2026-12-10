//! Petroleum assay targets, part 2 (task M5A-2, D154): V064 cutting identities, V069 published crude assays.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::assay::Basis;
use fs_components::assay::curve::{Ends, WorkingCurve};
use fs_components::assay::cut::{CutBy, CutRequest, CutResult, LightEndsInput, cut_curve, start_at_light_ends};
use serde::Deserialize;
use serde_json::Value;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

fn basis(s: Option<&str>) -> Result<Basis, String> {
    Ok(match s {
        None | Some("volume") => Basis::Volume,
        Some("mass") => Basis::Mass,
        Some("mole") => Basis::Mole,
        Some(x) => return Err(format!("unknown basis '{x}'")),
    })
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct LightEnds {
    items: Vec<(String, f64)>,
    basis: Option<String>,
    in_curve: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct IdCurve {
    name: String,
    points_k: Vec<(f64, f64)>,
    basis: Option<String>,
    bulk_sg: f64,
    light_ends: Option<LightEnds>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct IdentityInput {
    curves: Vec<IdCurve>,
    counts: Vec<usize>,
}

/// V064: for every curve and cut count, the identities of cutting (M5A-DESIGN 3.4-3.7).
/// - `max_fraction_sum_dev`: |sum of cut and light-end fractions - 1| on the volume, mass and mole bases.
/// - `max_bulk_sg_dev`: |recomputed SG of what the curve covers - the given bulk SG| (Q-A9 makes it exact).
/// - `max_width_dev_k`: |cut temperature width - (end - start) / N| (equal TBP widths, 3.4).
/// - `tb_outside_cut`: cuts whose Tb is not inside their boiling range (Q-A8).
/// - `max_cut_count_dev`: |number of cuts - N|.
/// - `max_light_end_foot_dev`: |first cut's start percent / 100 - light ends' share on the curve basis| (3.6).
/// - `max_vabp_spread_k`: VABP's spread over N on volume-basis curves without light ends (the cut Tb are volume
///   averages, so VABP is the curve's mean for every N: the N-to-infinity limit is reached at every N).
/// - `meabp_change_k` (report-only): MeABP at the largest N minus MeABP at the smallest, the worst curve.
pub fn cutting_identity(input: &Value) -> Result<Outputs, String> {
    let inp: IdentityInput = parse(input)?;
    let mut o = Outputs::new();
    let (mut fsum, mut sgd, mut wd, mut outside, mut nd, mut foot, mut vabp_spread, mut meabp_change) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for c in &inp.curves {
        let b = basis(c.basis.as_deref())?;
        let w = WorkingCurve::build(&c.points_k, Ends::AsGiven, false).map_err(|e| format!("{}: {e}", c.name))?;
        let le = match &c.light_ends {
            None => LightEndsInput::default(),
            Some(l) => LightEndsInput {
                items: l.items.clone(),
                basis: basis(l.basis.as_deref())?,
                in_curve: l.in_curve,
            },
        };
        let mut vabps = Vec::new();
        let mut meabps = Vec::new();
        for &n in &inp.counts {
            let req = CutRequest {
                name: c.name.clone(),
                cuts: CutBy::Count(n),
                light_ends: le.clone(),
                bulk_sg: Some(c.bulk_sg),
                ..Default::default()
            };
            let r: CutResult = cut_curve(&w, b, &req).map_err(|e| format!("{} N={n}: {e}", c.name))?;
            let le_sum = |f: fn(&fs_components::assay::cut::LightEnd) -> f64| r.light_ends.iter().map(f).sum::<f64>();
            for (lf, cf) in [
                (
                    le_sum(|l| l.volume_fraction),
                    r.cuts.iter().map(|x| x.volume_fraction).sum::<f64>(),
                ),
                (
                    le_sum(|l| l.mass_fraction),
                    r.cuts.iter().map(|x| x.mass_fraction).sum::<f64>(),
                ),
                (
                    le_sum(|l| l.mole_fraction),
                    r.cuts.iter().map(|x| x.mole_fraction).sum::<f64>(),
                ),
            ] {
                fsum = fsum.max((lf + cf - 1.0).abs());
            }
            sgd = sgd.max((r.sg_curve_material - c.bulk_sg).abs());
            nd = nd.max((r.cuts.len() as f64 - n as f64).abs());
            // V064's curves are closed: every cut has an end temperature (no residue).
            let end_of = |x: &fs_components::assay::cut::Cut| {
                x.end_temperature
                    .ok_or_else(|| format!("{} N={n}: {} has no end temperature", c.name, x.name))
            };
            let (t0, t1) = (
                r.cuts.first().map_or(0.0, |x| x.start_temperature),
                r.cuts.last().map_or(Ok(0.0), end_of)?,
            );
            for x in &r.cuts {
                let e = end_of(x)?;
                wd = wd.max((e - x.start_temperature - (t1 - t0) / n as f64).abs());
                if !(x.tb > x.start_temperature && x.tb < e) {
                    outside += 1.0;
                }
            }
            if le.in_curve && !r.light_ends.is_empty() {
                let share = match b {
                    Basis::Volume => le_sum(|l| l.volume_fraction),
                    Basis::Mass => le_sum(|l| l.mass_fraction),
                    Basis::Mole => le_sum(|l| l.mole_fraction),
                };
                foot = foot.max((r.cuts[0].start_percent / 100.0 - share).abs());
            }
            vabps.push(r.boiling_points.vabp);
            meabps.push(r.boiling_points.meabp);
        }
        if b == Basis::Volume && le.items.is_empty() {
            let (lo, hi) = vabps
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, z), &v| (a.min(v), z.max(v)));
            vabp_spread = vabp_spread.max(hi - lo);
        }
        if let (Some(a), Some(z)) = (meabps.first(), meabps.last()) {
            meabp_change = meabp_change.max((z - a).abs());
        }
    }
    o.insert("max_fraction_sum_dev".into(), fsum);
    o.insert("max_bulk_sg_dev".into(), sgd);
    o.insert("max_width_dev_k".into(), wd);
    o.insert("tb_outside_cut".into(), outside);
    o.insert("max_cut_count_dev".into(), nd);
    o.insert("max_light_end_foot_dev".into(), foot);
    o.insert("max_vabp_spread_k".into(), vabp_spread);
    o.insert("meabp_change_k".into(), meabp_change);
    Ok(o)
}

// ---- V069: published crude assays, Riazi (2005) Table 4.3 -------------------------------------------------------

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CrudeRange {
    label: String,
    /// Start of the range, K; `None` = the start of the curve.
    t0_k: Option<f64>,
    /// End of the range, K; `None` = open (the residue).
    t1_k: Option<f64>,
    sg: Option<f64>,
    /// Watson K printed for the range.
    watson_k: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct SumCheck {
    label: String,
    parts: Vec<f64>,
    total: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Crude {
    name: String,
    /// The curve's 0 % point, K, when the table prints the first range's start.
    start_k: Option<f64>,
    /// Otherwise the heaviest light end, by name (D154 Q-E2 (a)).
    start_light_end: Option<String>,
    /// Ends of the non-overlapping ranges, K, rising; the last is the curve's last point.
    ends_k: Vec<f64>,
    /// Their volume yields, percent of the crude.
    yields: Vec<f64>,
    /// The open residue above the last point: (volume yield percent, SG).
    residue: Option<(f64, f64)>,
    /// SG of what the curve covers (cuts and residue).
    bulk_sg: f64,
    /// The whole crude's printed SG (from its API), light ends included, when the bulk SG is not it.
    whole_sg: Option<f64>,
    /// Interior cut temperatures, K (the table's boundaries).
    cuts_k: Vec<f64>,
    ranges: Vec<CrudeRange>,
    sum_checks: Vec<SumCheck>,
    /// Printed yields of the whole crude (ranges of the scheme, residue, light ends) summed, percent.
    printed_total: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct CrudeInput {
    crudes: Vec<Crude>,
}

/// V069: the published crude assays of Riazi (2005) Table 4.3, cut at the table's own boundaries (D154 Q-E4 (a)).
/// Per crude:
/// - `fraction_sum_dev(c)`, `bulk_sg_dev(c)` (identities): |sum of the cut fractions - 1| on all three bases, and
///   |recomputed bulk SG - bulk SG|.
/// - `sum_dev(c, label)` (data): |sum of the parts - the printed total| for the table's overlapping ranges.
/// - `closure_gap_pct(c)` (report): printed total minus 100.
/// - `cut_watson_k(c)`, `bulk_watson_k(c)`, `residue_tb_k(c)` (report): the one Watson K solved for the cuts (Q-A9),
///   the bulk Kw by MeABP (the shared definition, D154), the residue's Tb (Q-E1, Kw-equal).
/// - `sg_dev_pct(c, label)` (report): one-Kw SG of the range (volume average over its cuts) against the printed.
/// - `kw_equal_tb_minus_curve_k(c, label)` (report): for a range ending at a closed curve's last point, the Tb the
///   range would have with the cuts' Kw at its printed SG, minus its volume-average Tb on the curve (D154 finding 3).
/// - `kw_dev(c, label)` (report): the one Kw minus the Kw printed for the range.
/// - `whole_sg_dev_pct(c)` (report): the curve's bulk SG (from the printed cut SGs) against the whole crude's printed
///   SG; the light ends are in the second and not the first, and no light-end composition is printed to add them.
pub fn crude_table_4_3(input: &Value) -> Result<Outputs, String> {
    let inp: CrudeInput = parse(input)?;
    let mut o = Outputs::new();
    for c in &inp.crudes {
        let n = &c.name;
        if c.ends_k.len() != c.yields.len() || c.ends_k.is_empty() {
            return Err(format!("{n}: ends and yields differ in length"));
        }
        let total = c.yields.iter().sum::<f64>() + c.residue.map_or(0.0, |r| r.0);
        let mut points = Vec::with_capacity(c.ends_k.len() + 1);
        let mut cum = 0.0;
        for (t, y) in c.ends_k.iter().zip(&c.yields) {
            cum += y;
            points.push((100.0 * cum / total, *t));
        }
        match (c.start_k, &c.start_light_end) {
            (Some(t), None) => points.insert(0, (0.0, t)),
            (None, Some(le)) => {
                let input = LightEndsInput {
                    items: vec![(le.clone(), 0.01)],
                    basis: Basis::Volume,
                    in_curve: false,
                };
                let (p0, _) = start_at_light_ends(&points, &input).map_err(|e| format!("{n}: {e}"))?;
                points.insert(0, p0);
            }
            _ => return Err(format!("{n}: give startK or startLightEnd")),
        }
        let w = WorkingCurve::build(&points, Ends::AsGiven, false).map_err(|e| format!("{n}: {e}"))?;
        let req = CutRequest {
            name: n.clone(),
            cuts: CutBy::Temperatures(c.cuts_k.clone()),
            bulk_sg: Some(c.bulk_sg),
            residue_sg: c.residue.map(|r| r.1),
            ..Default::default()
        };
        let r: CutResult = cut_curve(&w, Basis::Volume, &req).map_err(|e| format!("{n}: {e}"))?;
        let kw = r.cut_watson_k.ok_or_else(|| format!("{n}: no Watson K"))?;
        let mut fsum = 0.0_f64;
        for f in [
            r.cuts.iter().map(|x| x.volume_fraction).sum::<f64>(),
            r.cuts.iter().map(|x| x.mass_fraction).sum::<f64>(),
            r.cuts.iter().map(|x| x.mole_fraction).sum::<f64>(),
        ] {
            fsum = fsum.max((f - 1.0).abs());
        }
        o.insert(format!("fraction_sum_dev({n})"), fsum);
        o.insert(format!("bulk_sg_dev({n})"), (r.sg_curve_material - c.bulk_sg).abs());
        o.insert(format!("cut_watson_k({n})"), kw);
        o.insert(format!("bulk_watson_k({n})"), r.bulk_watson_k);
        o.insert(format!("closure_gap_pct({n})"), c.printed_total - 100.0);
        if let Some(w) = c.whole_sg {
            o.insert(format!("whole_sg_dev_pct({n})"), (c.bulk_sg / w - 1.0) * 100.0);
        }
        if let Some(res) = r.cuts.last().filter(|x| x.residue) {
            o.insert(format!("residue_tb_k({n})"), res.tb);
        }
        for s in &c.sum_checks {
            o.insert(
                format!("sum_dev({n}, {})", s.label),
                (s.parts.iter().sum::<f64>() - s.total).abs(),
            );
        }
        let t_last = *c.ends_k.last().ok_or("no ends")?;
        let tol = 1e-6;
        for g in &c.ranges {
            let inside: Vec<_> = r
                .cuts
                .iter()
                .filter(|x| g.t0_k.is_none_or(|t0| x.start_temperature >= t0 - tol))
                .filter(|x| match (g.t1_k, x.end_temperature) {
                    (None, _) => true,
                    (Some(t1), Some(e)) => e <= t1 + tol,
                    (Some(_), None) => false,
                })
                .collect();
            if inside.is_empty() {
                return Err(format!("{n}: no cut inside range {}", g.label));
            }
            let v: f64 = inside.iter().map(|x| x.volume_fraction).sum();
            let sg = inside.iter().map(|x| x.volume_fraction * x.sg).sum::<f64>() / v;
            let tb = inside.iter().map(|x| x.volume_fraction * x.tb).sum::<f64>() / v;
            if let Some(p) = g.sg {
                o.insert(format!("sg_dev_pct({n}, {})", g.label), (sg / p - 1.0) * 100.0);
                if c.residue.is_none() && g.t1_k.is_some_and(|t1| (t1 - t_last).abs() < tol) {
                    let ks = kw * p;
                    o.insert(
                        format!("kw_equal_tb_minus_curve_k({n}, {})", g.label),
                        ks * ks * ks / 1.8 - tb,
                    );
                }
            }
            if let Some(k) = g.watson_k {
                o.insert(format!("kw_dev({n}, {})", g.label), kw - k);
            }
        }
    }
    Ok(o)
}
