//! `petroleumProperties` (task M5A-5, D157; D150 Q-A20): a stream's TBP, D86, D2887 and D1160 curves and the bulk
//! petroleum properties that follow from its composition.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::contract::{AssayPoint, DistillationCurveResult, PetroleumPropertiesRequest, PetroleumPropertiesResult};
use fs_components::assay::bulk::{WATSON_K_MEABP, watson_k};
use fs_components::assay::cut::{CO2_ONE_ATM_K, M_LIGHT_END_SG, table_2_1_sg};
use fs_components::assay::interconvert as ic;
use fs_components::assay::stream::{
    CurveEnd, CurvePoint, END_SPAN_MAX_K, Gap, M_STREAM_TBP, PartKind, StreamPart, StreamTbp, TBP_PCTS,
};
use fs_components::assay::{Basis, D86Method, PA_PER_MMHG, Warning};
use fs_components::{Compound, Database, Family};
use fs_thermo::density::{RHO_WATER_60F, T_60F};
use fs_thermo::density::{costald_constants, costald_saturated};
use std::collections::BTreeMap;

/// The composition may miss 1 by this much (rounded inputs); it is then normalised.
const SUM_TOL: f64 = 1e-6;
const ATM: f64 = 101_325.0;

const CO2: &str = "124-38-9";
const H2S: &str = "7783-06-4";
const N2: &str = "7727-37-9";
const ETHYLENE: &str = "74-85-1";
const N_PENTANE: &str = "109-66-0";

/// Properties of the contract (`PetroleumKeys`) no method of this engine gives from a composition.
const NOT_REPORTED: &str = "density15C, kinematicViscosity40C, kinematicViscosity100C, flashPointClosedCup, \
     flashPointOpenCup, pourPoint, cloudPoint, freezingPoint, anilinePoint, smokePoint, refractiveIndex, cetaneIndex, \
     cetaneIndexD4737, trueVapourPressure, reidVapourPressure, sulfurWeightPercent";

/// SG 60 F / 60 F of a database hydrocarbon, N2, CO2 or H2S, and where it comes from (D157 Q-I6).
fn database_sg(c: &Compound) -> Result<(f64, &'static str), String> {
    if let Some(sg) = table_2_1_sg(c.cas) {
        return Ok((sg, M_LIGHT_END_SG));
    }
    if c.cas == ETHYLENE
        && let Some(r) = &c.std_liquid_density
    {
        return Ok((r.value / RHO_WATER_60F, "database standard liquid density"));
    }
    let k = costald_constants(c).ok_or_else(|| format!("{}: no liquid specific gravity at 60 F", c.name))?;
    let tr = T_60F / k.tc;
    if !(tr < 1.0) {
        return Err(format!(
            "{}: no liquid at 60 F (above its critical temperature)",
            c.name
        ));
    }
    let v = costald_saturated(tr, k.vstar, k.omega_srk);
    Ok((
        c.molar_mass.value / v / RHO_WATER_60F,
        "COSTALD saturated liquid at 60 F",
    ))
}

fn is_hydrocarbon(c: &Compound) -> bool {
    matches!(
        c.family,
        Family::Paraffin | Family::Naphthene | Family::Aromatic | Family::Olefin
    )
}

fn curve(kind: &str, basis: &str, pressure: f64, points: &[(f64, f64)]) -> DistillationCurveResult {
    DistillationCurveResult {
        kind: kind.into(),
        basis: basis.into(),
        pressure,
        points: points
            .iter()
            .map(|&(percent, value)| AssayPoint { percent, value })
            .collect(),
    }
}

/// What the request's composition is made of.
struct Stream {
    parts: Vec<StreamPart>,
    /// (name, mole fraction, molar mass kg/kmol) of the components left off the curve.
    left_out: Vec<(String, f64, f64)>,
    /// (Tb K, name) of the pseudo-components.
    cuts: Vec<(f64, String)>,
    warnings: Vec<String>,
}

fn read_stream(req: &PetroleumPropertiesRequest) -> Result<Stream, String> {
    let key = |s: &str| s.trim().to_ascii_lowercase();
    let db = Database::builtin();
    let total = fs_numerics::sum(&req.composition.values().copied().collect::<Vec<_>>());
    if req.composition.is_empty() {
        return Err("composition is empty".into());
    }
    for (name, x) in &req.composition {
        if !(x.is_finite() && *x >= 0.0) {
            return Err(format!("composition: '{name}' has mole fraction {x}"));
        }
    }
    if !((total - 1.0).abs() <= SUM_TOL) {
        return Err(format!("composition: the mole fractions sum to {total}, not 1"));
    }
    let n_c5 = db.find(N_PENTANE).and_then(|c| c.tb.as_ref()).map_or(0.0, |t| t.value);
    let mut out = Stream {
        parts: Vec::new(),
        left_out: Vec::new(),
        cuts: Vec::new(),
        warnings: Vec::new(),
    };
    let mut other_sg: Vec<String> = Vec::new();
    let mut hydrocarbon = false;
    for (name, &x) in &req.composition {
        if !req.flowsheet.compounds.iter().any(|c| key(c) == key(name)) {
            return Err(format!("composition: '{name}' is not one of the flowsheet's compounds"));
        }
        if x == 0.0 {
            continue;
        }
        let mut same = req.flowsheet.hypotheticals.iter().filter(|h| key(&h.name) == key(name));
        if let Some(h) = same.next() {
            if same.next().is_some() {
                return Err(format!("hypothetical '{}' is given twice", h.name));
            }
            let need = |v: Option<f64>, what: &str| match v {
                Some(v) if v.is_finite() && v > 0.0 => Ok(v),
                Some(v) => Err(format!("hypothetical '{}': {what} {v} is not valid", h.name)),
                None => Err(format!("hypothetical '{}': {what} is not given", h.name)),
            };
            out.parts.push(StreamPart {
                tb: need(h.normal_boiling_point, "normalBoilingPoint")?,
                molar_mass: need(h.molecular_weight, "molecularWeight")?,
                sg: need(h.specific_gravity, "specificGravity")?,
                moles: x,
                kind: PartKind::Cut,
            });
            if let Some(p) = out.parts.last() {
                out.cuts.push((p.tb, name.clone()));
            }
            hydrocarbon = true;
            continue;
        }
        let c = db
            .find(name.trim())
            .ok_or_else(|| format!("'{name}' is neither a database compound nor a hypothetical of the flowsheet"))?;
        let m = c.molar_mass.value * 1e3;
        let hc = is_hydrocarbon(c);
        if !hc && ![CO2, H2S, N2].contains(&c.cas) {
            out.left_out.push((name.clone(), x, m));
            continue;
        }
        let tb = match &c.tb {
            Some(t) => t.value,
            None if c.cas == CO2 => CO2_ONE_ATM_K,
            None => return Err(format!("'{name}' has no normal boiling point in the database")),
        };
        let (sg, source) = database_sg(c)?;
        if source != M_LIGHT_END_SG {
            other_sg.push(format!("{} {sg:.4} ({source})", c.name));
        }
        hydrocarbon |= hc;
        out.parts.push(StreamPart {
            tb,
            molar_mass: m,
            sg,
            moles: x,
            kind: PartKind::Compound {
                light_end: !hc || tb <= n_c5,
            },
        });
    }
    if !hydrocarbon {
        return Err("the stream has no hydrocarbon: there is no petroleum material to distil".into());
    }
    if !other_sg.is_empty() {
        out.warnings.push(format!(
            "specific-gravity-source: Riazi Table 2.1 has no liquid value for {}",
            other_sg.join(", ")
        ));
    }
    Ok(out)
}

/// The warning naming what was left off the curve, with mass fractions of the stream (D157 Q-I5).
fn left_out_warning(s: &Stream) -> Option<String> {
    if s.left_out.is_empty() {
        return None;
    }
    let mut mass: Vec<f64> = s.parts.iter().map(|p| p.moles * p.molar_mass).collect();
    mass.extend(s.left_out.iter().map(|l| l.1 * l.2));
    let total = fs_numerics::sum(&mass);
    let names: Vec<String> = s
        .left_out
        .iter()
        .map(|(n, x, m)| format!("{n} ({:.4} mass %)", 100.0 * x * m / total))
        .collect();
    Some(format!(
        "left-out: {} left out: not petroleum. The curves and the bulk properties are of the remaining petroleum \
         material (dry basis)",
        names.join(", ")
    ))
}

/// Warnings about the ends of the reported TBP (D157 Q-I4).
fn end_warnings(tbp: &StreamTbp, points: &[(f64, CurvePoint)], out: &mut Vec<String>) {
    let mut kept = Vec::new();
    let mut gone = Vec::new();
    let mut only = false;
    for (p, q) in points {
        match q {
            CurvePoint::End { t, low, high, .. } => {
                let b = match (low, high) {
                    (Some(l), Some(h)) => format!("between {l:.1} and {h:.1} K"),
                    (Some(l), None) => format!("above {l:.1} K, no upper bound"),
                    (None, Some(h)) => format!("below {h:.1} K, no lower bound"),
                    (None, None) => "no bound".into(),
                };
                kept.push(format!("{p} % {t:.1} K ({b})"));
            }
            CurvePoint::LeftOut { end } => {
                only |= *end == CurveEnd::Only;
                gone.push(format!("{p} %"));
            }
            CurvePoint::Inside { .. } => {}
        }
    }
    if !kept.is_empty() {
        out.push(format!(
            "tbp-ends-estimated: the composition gives only the mean boiling point of the first and last \
             pseudo-component; inside them the curve is an estimate: {}. The ranges are what a rising curve with that \
             mean allows, from an inner boundary temperature that is itself reconstructed",
            kept.join("; ")
        ));
    }
    if only {
        out.push(format!(
            "tbp-points-left-out: {}: they fall in the stream's only pseudo-component, whose boiling range the \
             composition does not give",
            gone.join(", ")
        ));
    } else if !gone.is_empty() {
        let widest = [tbp.cells.first(), tbp.cells.last()]
            .iter()
            .flatten()
            .map(|c| c.tr - c.tl)
            .fold(0.0, f64::max);
        out.push(format!(
            "tbp-points-left-out: {}: they fall in an end pseudo-component (a residue, say) whose implied boiling span, \
             up to {widest:.0} K, is above the reporting limit of {END_SPAN_MAX_K} K",
            gone.join(", ")
        ));
    }
}

/// Points between pseudo-components far apart in boiling point: kept, estimated and named (D157, gap ruling).
fn gap_text(s: &Stream, points: &[(f64, Gap)]) -> String {
    let name = |tb: f64| {
        let names: Vec<&str> = s
            .cuts
            .iter()
            .filter(|c| c.0.total_cmp(&tb).is_eq())
            .map(|c| c.1.as_str())
            .collect();
        format!("{} (Tb {tb:.1} K)", names.join(" and "))
    };
    points
        .iter()
        .map(|(p, g)| format!("{p} % between {} and {}", name(g.below), name(g.above)))
        .collect::<Vec<_>>()
        .join("; ")
}

const GAP_REASON: &str = "estimated, because the neighbouring pseudo-components are wide apart in boiling point. If there \
     is a real gap in the boiling range between them, the true curve has a step there";

/// The percents of the volume TBP a converted point at `p` is built from, among `q`.
fn built_from(kind: &str, method: D86Method, p: f64, q: f64) -> bool {
    let same = p.total_cmp(&q).is_eq();
    let between = (q >= p.min(50.0)) && (q <= p.max(50.0));
    match kind {
        // Point by point.
        "d86" if method == D86Method::RiaziDaubert1986 => same,
        // Above 50 % point by point, with the 50 % point's Watson K; below, a chain from 50 %.
        "d1160" if p > 50.0 => same || q.total_cmp(&50.0).is_eq(),
        // A chain of differences from 50 % outward.
        _ => between,
    }
}

fn push(out: &mut Vec<String>, w: &[Warning]) {
    out.extend(w.iter().map(|w| format!("{}: {}", w.code, w.message)));
}

fn run(req: &PetroleumPropertiesRequest) -> Result<PetroleumPropertiesResult, String> {
    let (basis, basis_name) = match req.tbp_basis.as_deref() {
        None | Some("volume") => (Basis::Volume, "volume"),
        Some("mass") => (Basis::Mass, "mass"),
        Some("mole") => (Basis::Mole, "mole"),
        Some(o) => return Err(format!("tbpBasis '{o}' (volume, mass, mole)")),
    };
    let d86 = match req.methods.as_ref().and_then(|m| m.d86.as_deref()) {
        None | Some("daubert1994") => D86Method::Daubert1994,
        Some("riaziDaubert1986") => D86Method::RiaziDaubert1986,
        Some(o) => return Err(format!("methods.d86 '{o}' (daubert1994, riaziDaubert1986)")),
    };
    let sd_as_tbp = match req.methods.as_ref().and_then(|m| m.d2887.as_deref()) {
        None | Some("asTbp") => true,
        Some("daubertDirect") => false,
        Some(o) => return Err(format!("methods.d2887 '{o}' (asTbp, daubertDirect)")),
    };
    let s = read_stream(req)?;
    let tbp = StreamTbp::build(&s.parts, END_SPAN_MAX_K).map_err(|e| e.to_string())?;
    let mut warnings: Vec<String> = left_out_warning(&s).into_iter().collect();
    warnings.extend(s.warnings.iter().cloned());

    let points: Vec<(f64, CurvePoint)> = TBP_PCTS
        .iter()
        .map(|&p| Ok((p, tbp.at(basis, p)?)))
        .collect::<Result<_, fs_components::assay::AssayError>>()
        .map_err(|e| e.to_string())?;
    end_warnings(&tbp, &points, &mut warnings);
    let gaps = |v: &[(f64, CurvePoint)]| -> Vec<(f64, Gap)> {
        v.iter().filter_map(|(p, q)| q.gap().map(|g| (*p, g))).collect()
    };
    let tbp_gaps = gaps(&points);
    if !tbp_gaps.is_empty() {
        warnings.push(format!("tbp-gap: {}: {GAP_REASON}", gap_text(&s, &tbp_gaps)));
    }
    let reported: Vec<(f64, f64)> = points
        .iter()
        .filter_map(|(p, q)| q.temperature().map(|t| (*p, t)))
        .collect();
    let lowest = points.iter().find(|(p, q)| *p > 0.0 && q.temperature().is_some());
    if let Some((p, CurvePoint::Inside { light_end: true, .. })) = lowest {
        warnings.push(format!(
            "light-ends: the stream is not stabilised: light ends (n-pentane and lighter, N2, CO2, H2S) are {:.2} \
             volume % of the curve's material and reach its {p} % point. ASTM D86 does not apply to an unstabilised \
             stream",
            tbp.light_ends_percent(Basis::Volume)
        ));
    }
    let mut curves = vec![curve("tbp", basis_name, ATM, &reported)];
    let mut methods = vec![format!("tbp: {M_STREAM_TBP}")];

    // The other curves start from the volume TBP, whatever tbpBasis is (Q-I8); D2887 as a TBP from the mass one (D177).
    let sample_on = |basis: Basis, pcts: &[f64]| -> Vec<(f64, f64)> {
        pcts.iter()
            .filter_map(|&p| tbp.at(basis, p).ok().and_then(|q| q.temperature()).map(|t| (p, t)))
            .collect()
    };
    let sample = |pcts: &[f64]| sample_on(Basis::Volume, pcts);
    let mut fw = Vec::new();
    let d86_pcts: Vec<f64> = match d86 {
        D86Method::Daubert1994 => ic::DAUBERT_D86_PCTS.to_vec(),
        D86Method::RiaziDaubert1986 => ic::RD86_TBP.iter().map(|r| r.0).collect(),
    };
    let d86_result = match d86 {
        D86Method::Daubert1994 => ic::daubert_tbp_to_d86(&sample(&d86_pcts), &mut fw),
        D86Method::RiaziDaubert1986 => Ok(ic::riazi_daubert_tbp_to_d86(&sample(&d86_pcts))),
    };
    push(&mut warnings, &fw);
    let d86_id = match d86 {
        D86Method::Daubert1994 => "daubert-1994-riazi-2005-eqs-3.20-3.22-inverted",
        D86Method::RiaziDaubert1986 => "riazi-daubert-1986-riazi-2005-eq-3.15",
    };
    for (kind, basis, pressure, id, pcts, r) in [
        ("d86", "volume", ATM, d86_id, d86_pcts, d86_result),
        (
            "d2887",
            "mass",
            ATM,
            if sd_as_tbp {
                fs_components::assay::M_SD_AS_TBP
            } else {
                "daubert-1994-riazi-2005-eqs-3.23-3.25-inverted"
            },
            if sd_as_tbp {
                TBP_PCTS.to_vec()
            } else {
                ic::DAUBERT_SD_PCTS.to_vec()
            },
            if sd_as_tbp {
                Ok(ic::Inverted {
                    points: sample_on(Basis::Mass, &TBP_PCTS),
                    left_out: Vec::new(),
                })
            } else {
                ic::daubert_tbp_to_sd(&sample(&ic::DAUBERT_SD_PCTS))
            },
        ),
        (
            "d1160",
            "volume",
            10.0 * PA_PER_MMHG,
            "maxwell-bonnell-riazi-2005-eq-3.30-then-eq-3.34-inverted",
            ic::D1160_PCTS.to_vec(),
            ic::tbp_to_d1160_10mmhg(&sample(&ic::D1160_PCTS), tbp.sg),
        ),
    ] {
        let r = match r {
            Ok(r) => r,
            Err(e) => {
                warnings.push(format!("{kind}-left-out: the {kind} curve is not given: {e}"));
                continue;
            }
        };
        // The Riazi-Daubert inverse works point by point: a falling curve is not a distillation curve.
        if r.points.windows(2).any(|w| w[1].1 < w[0].1) {
            warnings.push(format!(
                "{kind}-left-out: the {kind} curve is not given: the converted points do not rise"
            ));
            continue;
        }
        if !r.left_out.is_empty() {
            warnings.push(format!("{kind}-points-left-out: {}", r.left_out.join("; ")));
        }
        let point_by_point = kind == "d2887" && sd_as_tbp;
        let from = if point_by_point { Basis::Mass } else { Basis::Volume };
        let sampled: Vec<(f64, CurvePoint)> = pcts
            .iter()
            .filter_map(|&p| tbp.at(from, p).ok().map(|q| (p, q)))
            .collect();
        let source = gaps(&sampled);
        let affected: Vec<String> = r
            .points
            .iter()
            .filter(|(p, _)| {
                (source.iter()).any(|(q, _)| {
                    if point_by_point {
                        p.total_cmp(q).is_eq()
                    } else {
                        built_from(kind, d86, *p, *q)
                    }
                })
            })
            .map(|(p, _)| format!("{p} %"))
            .collect();
        if !affected.is_empty() {
            warnings.push(format!(
                "{kind}-gap: {} built from TBP points at {}: {GAP_REASON}",
                affected.join(", "),
                gap_text(&s, &source)
            ));
        }
        if !r.points.is_empty() {
            curves.push(curve(kind, basis, pressure, &r.points));
            methods.push(format!("{kind}: {id}"));
        }
    }
    warnings.push(format!(
        "not-reported: the engine has no method giving these from a composition: {NOT_REPORTED}; no EFV curve"
    ));
    methods.push(format!("watsonK: {WATSON_K_MEABP}"));
    let properties = BTreeMap::from([
        ("molecularWeight".to_string(), tbp.molar_mass),
        ("specificGravity".to_string(), tbp.sg),
        ("apiGravity".to_string(), 141.5 / tbp.sg - 131.5),
        ("watsonK".to_string(), watson_k(tbp.meabp, tbp.sg)),
        ("meanAverageBoilingPoint".to_string(), tbp.meabp),
    ]);
    Ok(PetroleumPropertiesResult {
        curves,
        properties,
        warnings,
        methods,
    })
}

/// The `petroleumProperties` method: JSON in, `PetroleumPropertiesResult` out.
pub(crate) fn petroleum_properties(params_json: &str) -> Result<PetroleumPropertiesResult, (&'static str, String)> {
    let req: PetroleumPropertiesRequest = serde_json::from_str(params_json).map_err(|e| {
        (
            "invalid_request",
            format!("petroleumProperties: the request could not be read: {e}"),
        )
    })?;
    let mut r = run(&req).map_err(|e| ("invalid_request", format!("petroleumProperties: {e}")))?;
    // A field of the flowsheet nobody knows is said here too (D191).
    r.warnings.extend(
        crate::contract::unread::messages(&req.flowsheet)
            .into_iter()
            .filter(|m| m.level == crate::contract::MessageLevel::Warning)
            .map(|m| format!("flowsheet: {}", m.text)),
    );
    Ok(r)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// The COSTALD fallback of Q-I6 against [R05] Table 2.1 where both exist (C3 and heavier hydrocarbons).
    #[test]
    fn costald_sg_agrees_with_table_2_1() {
        let mut n = 0;
        for c in Database::builtin().compounds().iter().filter(|c| is_hydrocarbon(c)) {
            let (Some(sg), Some(k)) = (table_2_1_sg(c.cas), costald_constants(c)) else {
                continue;
            };
            let tr = T_60F / k.tc;
            if tr > 0.95 {
                continue; // methane, ethane: no liquid, or too near the critical point
            }
            let got = c.molar_mass.value / costald_saturated(tr, k.vstar, k.omega_srk) / RHO_WATER_60F;
            assert!((got / sg - 1.0).abs() < 0.01, "{}: {got:.4} {sg}", c.name);
            n += 1;
        }
        assert!(n >= 25, "{n}");
    }
}
