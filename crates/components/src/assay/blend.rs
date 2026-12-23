//! Blending of assays (task M5A-4, D156 Q-G7, Q-G8; docs/M5A-DESIGN.md section 5; D150 Q-A15 (a)).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! **Mixed** (the default): every assay is cut at the same TBP temperatures, the blend's, by the assay route itself
//! (its own working TBP, light ends, SG and MW curves, one Watson K or residue), and the pieces that fall in one
//! slice of the blend are added on mass. The blend's mass distribution on the common TBP axis is therefore the
//! fraction-weighted sum of the assays', and the slice's SG (volume-additive, ideal volumes as in the assay route),
//! MW (mole-additive) and Tb (volume average, D150 Q-A8) follow exactly; the blend's bulk SG and MW are exact by
//! construction. Cut boundaries by count are equal in TBP temperature between the lowest start of the assays' cut
//! ranges and the highest end, the formula of the assay route.
//!
//! With an **open-ended** assay (a residue lump, D154 Q-E1) the blend's cut range ends at the lowest open end; every
//! piece above it, the residues included, goes to one residue lump: SG volume-additive, MW mole-additive, Tb from
//! its SG at the volume-mean Watson K of its pieces (the D154 Kw-equal rule, warned).
//!
//! **Weave** (an option, default off): each assay is cut alone by the request's cuts and keeps its own
//! pseudo-components.
//!
//! The blend fractions are on the volume (default), mass or mole basis of the whole samples (light ends included),
//! with ideal volumes from each species' SG as in the assay route.

use super::bulk::watson_k;
use super::curve::WorkingCurve;
use super::cut::{
    CUT_COUNT_MAX, CUT_COUNT_MIN, Cut, CutBy, CutPlace, CutRequest, CutResult, LightEnd, M_PNA_NONE,
    assay_pseudo_conventions, characterise_cut, cut_bulk, cut_carbon_number, cut_curve, cut_warnings, pna,
    watson_k_warning,
};
use super::{AssayError, Basis, Warning};
use crate::{Characterisation, Grade, HypotheticalSpec, Sourced};
use fs_numerics::{math, sum};

/// Method ids of a blend's pseudo-components.
pub const M_BLEND_TB: &str = "blend-volume-average-tb-d156-q-g7";
pub const M_BLEND_SG: &str = "blend-volume-additive-sg-d156-q-g7";
pub const M_BLEND_MW: &str = "blend-mole-additive-mw-d156-q-g7";
pub const M_BLEND_RES_TB: &str = "blend-residue-watson-k-mean-d156-q-g7";

/// Sum of the blend fractions: 1 within this.
pub const FRACTION_SUM_TOL: f64 = 1e-9;

/// How the assays are blended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BlendMode {
    #[default]
    Mixed,
    Weave,
}

/// One assay of a blend: its fraction, working TBP on its basis, and cutting request (its own light ends, bulk SG
/// and MW, SG / MW curves, residue properties; `cuts` is ignored, the blend's are used).
#[derive(Debug, Clone)]
pub struct BlendPart {
    pub fraction: f64,
    pub curve: WorkingCurve,
    pub basis: Basis,
    pub req: CutRequest,
}

/// The blend: its pieces and light ends as one `CutResult`, and the composite TBP (volume percent of the whole
/// blend, K) at the slice boundaries.
#[derive(Debug, Clone)]
pub struct BlendResult {
    pub result: CutResult,
    pub tbp: Vec<(f64, f64)>,
    /// Mass of each assay's whole sample in the blend (relative), in the order given.
    pub part_masses: Vec<f64>,
    /// Each assay as it was cut for the blend.
    pub parts: Vec<CutResult>,
    /// What each cut of `result` is made of (D176).
    pub pieces: Vec<Vec<BlendPiece>>,
}

/// A cut of one assay in a cut of the blend: the indices in [`BlendResult::parts`] and its ideal volume (relative).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlendPiece {
    pub part: usize,
    pub cut: usize,
    pub volume: f64,
}

fn err(reason: String) -> AssayError {
    AssayError::Cutting { reason }
}

/// One species of a part, its mass in the blend (any consistent scale).
#[derive(Debug, Clone)]
struct Piece<'a> {
    cut: &'a Cut,
    mass: f64,
    /// The assay's index, and the cut's in it.
    at: (usize, usize),
}

fn made_of(pieces: &[Piece]) -> Vec<BlendPiece> {
    pieces
        .iter()
        .map(|p| BlendPiece {
            part: p.at.0,
            cut: p.at.1,
            volume: p.mass / p.cut.sg,
        })
        .collect()
}

/// Masses of each part's light ends and cuts in the blend.
fn part_masses(parts: &[BlendPart], results: &[CutResult], basis: Basis) -> Vec<f64> {
    parts
        .iter()
        .zip(results)
        .map(|(p, r)| {
            // Mass per unit volume and per mole of the part's whole sample (ideal volumes, the assay route's).
            let per_volume = sum(&r
                .light_ends
                .iter()
                .map(|l| l.volume_fraction * l.sg)
                .chain(r.cuts.iter().map(|c| c.volume_fraction * c.sg))
                .collect::<Vec<_>>());
            let per_mole = sum(&r
                .light_ends
                .iter()
                .map(|l| l.mole_fraction * l.compound.molar_mass.value * 1e3)
                .chain(r.cuts.iter().map(|c| c.mole_fraction * c.molar_mass))
                .collect::<Vec<_>>());
            match basis {
                Basis::Volume => p.fraction * per_volume,
                Basis::Mass => p.fraction,
                Basis::Mole => p.fraction * per_mole,
            }
        })
        .collect()
}

fn check_parts(parts: &[BlendPart]) -> Result<(), AssayError> {
    if parts.is_empty() {
        return Err(err("a blend needs one or more assays".into()));
    }
    for p in parts {
        if !(p.fraction.is_finite() && p.fraction > 0.0) {
            return Err(err(format!(
                "assay '{}': blend fraction {} is not positive",
                p.req.name, p.fraction
            )));
        }
    }
    let total = sum(&parts.iter().map(|p| p.fraction).collect::<Vec<_>>());
    if (total - 1.0).abs() > FRACTION_SUM_TOL {
        return Err(err(format!("the blend fractions sum to {total}, not 1")));
    }
    for (k, p) in parts.iter().enumerate() {
        if parts[..k].iter().any(|o| o.req.name == p.req.name) {
            return Err(err(format!("two assays of the blend are named '{}'", p.req.name)));
        }
    }
    Ok(())
}

/// The light ends of all parts, by compound, with their masses; then the whole-blend fractions.
fn merge_light_ends(results: &[CutResult], masses: &[f64]) -> Vec<(LightEnd, f64)> {
    let mut out: Vec<(LightEnd, f64)> = Vec::new();
    for (r, m) in results.iter().zip(masses) {
        for l in &r.light_ends {
            let mass = m * l.mass_fraction;
            match out.iter_mut().find(|(o, _)| o.compound.id == l.compound.id) {
                Some((_, x)) => *x += mass,
                None => out.push((l.clone(), mass)),
            }
        }
    }
    out
}

/// Blends assays (D156 Q-G7). `cuts` and `methods` are the blend's; `name` names its pseudo-components.
pub fn blend(
    name: &str,
    parts: &[BlendPart],
    basis: Basis,
    cuts: &CutBy,
    methods: Characterisation,
    mode: BlendMode,
) -> Result<BlendResult, AssayError> {
    check_parts(parts)?;
    if name.trim().is_empty() {
        return Err(err("the blend's name is empty".into()));
    }
    match mode {
        BlendMode::Weave if parts.len() > 1 => weave(parts, basis, cuts, methods),
        _ => mixed(name.trim(), parts, basis, cuts, methods),
    }
}

/// The cut range of one part: start and end temperature of its cut pieces (residue excluded), and whether it is
/// open-ended.
fn range_of(p: &BlendPart) -> Result<(f64, f64, bool), AssayError> {
    let req = CutRequest {
        cuts: CutBy::Count(CUT_COUNT_MIN),
        ..p.req.clone()
    };
    let r = cut_curve(&p.curve, p.basis, &req).map_err(|e| err(format!("assay '{}': {e}", p.req.name)))?;
    let first = r
        .cuts
        .first()
        .ok_or_else(|| err(format!("assay '{}': no cut", p.req.name)))?;
    let open = r.cuts.iter().any(|c| c.residue);
    let last = r
        .cuts
        .iter()
        .rev()
        .find(|c| !c.residue)
        .and_then(|c| c.end_temperature)
        .ok_or_else(|| err(format!("assay '{}': no cut end", p.req.name)))?;
    Ok((first.start_temperature, last, open))
}

/// Whole-blend amounts of a set of (mass, SG, M) species: volume, mass and mole fractions.
fn fractions(species: &[(f64, f64, f64)]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let mass: Vec<f64> = species.iter().map(|s| s.0).collect();
    let vol: Vec<f64> = species.iter().map(|s| s.0 / s.1).collect();
    let mol: Vec<f64> = species.iter().map(|s| s.0 / s.2).collect();
    let (tm, tv, tn) = (sum(&mass), sum(&vol), sum(&mol));
    (
        vol.iter().map(|v| v / tv).collect(),
        mass.iter().map(|v| v / tm).collect(),
        mol.iter().map(|v| v / tn).collect(),
    )
}

/// A blended pseudo-component from its pieces.
fn blended_cut(
    label: String,
    pieces: &[Piece],
    t0: f64,
    t1: Option<f64>,
    residue: bool,
    methods: Characterisation,
    index: u32,
) -> Result<Cut, AssayError> {
    let mass = sum(&pieces.iter().map(|p| p.mass).collect::<Vec<_>>());
    let vol: Vec<f64> = pieces.iter().map(|p| p.mass / p.cut.sg).collect();
    let v = sum(&vol);
    let moles = sum(&pieces.iter().map(|p| p.mass / p.cut.molar_mass).collect::<Vec<_>>());
    let sg = mass / v;
    let m = mass / moles;
    let tb = if residue {
        // The D154 Kw-equal rule: the lump's SG at the volume-mean Watson K of its pieces.
        let kw = sum(&pieces
            .iter()
            .zip(&vol)
            .map(|(p, v)| v * watson_k(p.cut.tb, p.cut.sg))
            .collect::<Vec<_>>())
            / v;
        math::pow(kw * sg, 3.0) / 1.8
    } else {
        sum(&pieces.iter().zip(&vol).map(|(p, v)| v * p.cut.tb).collect::<Vec<_>>()) / v
    };
    if let (true, Some(t)) = (!residue, t1)
        && !(tb >= t0 && tb <= t)
    {
        return Err(err(format!(
            "{label}: blended Tb {tb:.2} K outside its slice {t0:.2} to {t:.2} K"
        )));
    }
    if residue && !(tb > t0) {
        return Err(err(format!(
            "{label}: the residue lump's Tb ({tb:.1} K, from the volume-mean Watson K of its pieces) is not above \
             the blend's cut range ({t0:.1} K) (D156 Q-G7)"
        )));
    }
    let spec = HypotheticalSpec {
        name: label.clone(),
        nbp: Some(tb),
        molar_mass: Some(m),
        sg: Some(sg),
        ..Default::default()
    };
    let ch = characterise_cut(&spec, (tb, sg), methods, index, CutPlace::Blend).map_err(err)?;
    let mut c = ch.compound;
    let (tb_id, tb_note) = if residue {
        (
            M_BLEND_RES_TB,
            "blend residue lump: Tb from its SG at the volume-mean Watson K of its pieces (D154 Q-E1 rule, D156 Q-G7)",
        )
    } else {
        (
            M_BLEND_TB,
            "volume average of the blended pieces' Tb (D150 Q-A8, D156 Q-G7)",
        )
    };
    c.tb = Some(Sourced {
        value: tb,
        source: tb_id,
        note: tb_note,
        grade: Grade::Estimated,
    });
    c.molar_mass = Sourced {
        value: m * 1e-3,
        source: M_BLEND_MW,
        note: "mass over moles of the blended pieces (D156 Q-G7)",
        grade: Grade::Estimated,
    };
    let cn = cut_carbon_number(tb).ok_or_else(|| {
        err(format!(
            "{label}: Tb {tb:.1} K is below the n-paraffin range of Riazi Eq. 2.49 (no carbon number)"
        ))
    })?;
    assay_pseudo_conventions(&mut c, cn);
    let p = pna(tb, sg, m);
    let mut ms = vec![
        ("normalBoilingPoint", tb_id),
        ("specificGravity", M_BLEND_SG),
        ("molecularWeight", M_BLEND_MW),
        ("pna", p.map_or(M_PNA_NONE, |x| x.method)),
        ("enthalpyOfFormation", super::cut::CONVENTION_PSEUDO_ZERO),
        ("carbonNumber", cn.1),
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
        ms.push((key, e.method));
    }
    Ok(Cut {
        name: label,
        start_temperature: t0,
        end_temperature: t1,
        start_percent: 0.0,
        end_percent: 0.0,
        tb,
        sg,
        molar_mass: m,
        volume_fraction: 0.0,
        mass_fraction: 0.0,
        mole_fraction: 0.0,
        pna: p,
        carbon_number: Some(cn.0),
        compound: c,
        methods: ms,
        residue,
    })
}

/// Assay-level warnings of each part (the per-cut ones are recomputed on the blend's pieces), named by assay.
fn part_warnings(parts: &[BlendPart], results: &[CutResult], out: &mut Vec<Warning>) {
    const ASSAY_LEVEL: [&str; 7] = [
        "bulk-sg-compared",
        "bulk-mw-mismatch",
        "light-ends-foot-below-tb",
        "sg-curve-not-covering",
        "mw-curve-not-covering",
        "kw-cut-sg-outside-range",
        "residue-tb-kw-equal",
    ];
    for (p, r) in parts.iter().zip(results) {
        for w in r.warnings.iter().filter(|w| ASSAY_LEVEL.contains(&w.code)) {
            out.push(Warning {
                code: w.code,
                message: format!("assay '{}': {}", p.req.name, w.message),
            });
        }
    }
}

/// Fills fractions and percents and the bulk results.
fn finish(
    mut cuts: Vec<Cut>,
    cut_mass: &[f64],
    light: Vec<(LightEnd, f64)>,
    mut warnings: Vec<Warning>,
    methods: Characterisation,
) -> Result<CutResult, AssayError> {
    let species: Vec<(f64, f64, f64)> = light
        .iter()
        .map(|(l, m)| (*m, l.sg, l.compound.molar_mass.value * 1e3))
        .chain(cuts.iter().zip(cut_mass).map(|(c, m)| (*m, c.sg, c.molar_mass)))
        .collect();
    let (vol, mass, mol) = fractions(&species);
    let nle = light.len();
    let light_ends: Vec<LightEnd> = light
        .into_iter()
        .enumerate()
        .map(|(j, (l, _))| LightEnd {
            volume_fraction: vol[j],
            mass_fraction: mass[j],
            mole_fraction: mol[j],
            ..l
        })
        .collect();
    let mut pct = 100.0 * sum(&vol[..nle]);
    for (k, c) in cuts.iter_mut().enumerate() {
        c.volume_fraction = vol[nle + k];
        c.mass_fraction = mass[nle + k];
        c.mole_fraction = mol[nle + k];
        c.start_percent = pct;
        pct += 100.0 * c.volume_fraction;
        c.end_percent = pct;
    }
    if let Some(c) = cuts.last_mut() {
        c.end_percent = 100.0;
    }
    let b = cut_bulk(&cuts)?;
    let all_sg = sum(&species.iter().zip(&vol).map(|(s, v)| v * s.1).collect::<Vec<_>>());
    let all_mw = 1.0 / sum(&species.iter().zip(&mass).map(|(s, w)| w / s.2).collect::<Vec<_>>());
    cut_warnings(&cuts, methods, &mut warnings);
    watson_k_warning(b.bulk_watson_k, &mut warnings);
    Ok(CutResult {
        cuts,
        light_ends,
        cut_watson_k: None,
        bulk_watson_k: b.bulk_watson_k,
        sg_cuts: b.sg_cuts,
        molar_mass_cuts: b.mw_cuts,
        sg_curve_material: all_sg,
        molar_mass_curve_material: all_mw,
        boiling_points: b.boiling_points,
        warnings,
    })
}

fn mixed(
    name: &str,
    parts: &[BlendPart],
    basis: Basis,
    cuts: &CutBy,
    methods: Characterisation,
) -> Result<BlendResult, AssayError> {
    if let [only] = parts {
        // A blend of one assay is that assay, cut by the blend's cuts (the identity of D156 Q-G7).
        let req = CutRequest {
            cuts: cuts.clone(),
            ..only.req.clone()
        };
        let r = cut_curve(&only.curve, only.basis, &req).map_err(|e| err(format!("assay '{}': {e}", only.req.name)))?;
        let masses = part_masses(parts, std::slice::from_ref(&r), basis);
        let mut result = r.clone();
        rename(&mut result.cuts, name)?;
        let alone = |cut| BlendPiece {
            part: 0,
            cut,
            volume: 1.0,
        };
        let pieces = (0..r.cuts.len()).map(|k| vec![alone(k)]).collect();
        let t0 = result.cuts.first().map_or(0.0, |c| c.start_temperature);
        let tbp = tbp_of(&result.cuts, t0);
        return Ok(BlendResult {
            result,
            tbp,
            part_masses: masses,
            parts: vec![r],
            pieces,
        });
    }
    let ranges: Vec<(f64, f64, bool)> = parts.iter().map(range_of).collect::<Result<_, _>>()?;
    let t_lo = ranges.iter().map(|r| r.0).fold(f64::INFINITY, f64::min);
    let open = ranges.iter().any(|r| r.2);
    let t_hi = if open {
        ranges.iter().filter(|r| r.2).map(|r| r.1).fold(f64::INFINITY, f64::min)
    } else {
        ranges.iter().map(|r| r.1).fold(f64::NEG_INFINITY, f64::max)
    };
    let inner: Vec<f64> = match cuts {
        CutBy::Count(n) => {
            if !(CUT_COUNT_MIN..=CUT_COUNT_MAX).contains(n) {
                return Err(err(format!(
                    "cut count {n} is outside {CUT_COUNT_MIN} to {CUT_COUNT_MAX}"
                )));
            }
            // The assay route's formula (`cut::slices`).
            (1..*n).map(|k| t_lo + (t_hi - t_lo) * k as f64 / *n as f64).collect()
        }
        CutBy::Temperatures(ts) => {
            if ts.is_empty() || ts.len() + 1 > CUT_COUNT_MAX {
                return Err(err(format!(
                    "give 1 to {} cut temperatures, got {}",
                    CUT_COUNT_MAX - 1,
                    ts.len()
                )));
            }
            for (i, &t) in ts.iter().enumerate() {
                if !(t.is_finite() && t > t_lo && t < t_hi) {
                    return Err(err(format!(
                        "cut temperature {t} K is not inside the blend's cut range {t_lo:.2} to {t_hi:.2} K"
                    )));
                }
                if i > 0 && !(t > ts[i - 1]) {
                    return Err(err(format!("cut temperature {t} K does not rise")));
                }
            }
            ts.clone()
        }
    };
    let mut bounds = vec![t_lo];
    bounds.extend(&inner);
    bounds.push(t_hi);

    // Each part cut at the blend's boundaries inside its own range (and at the open end, above which its material
    // goes to the residue lump).
    let results: Vec<CutResult> = parts
        .iter()
        .zip(&ranges)
        .map(|(p, &(s, e, _))| {
            let mut ts: Vec<f64> = inner.iter().copied().filter(|&t| t > s && t < e).collect();
            if open && t_hi > s && t_hi < e {
                ts.push(t_hi);
            }
            let by = if ts.is_empty() {
                CutBy::Count(CUT_COUNT_MIN)
            } else {
                CutBy::Temperatures(ts)
            };
            let req = CutRequest {
                cuts: by,
                ..p.req.clone()
            };
            cut_curve(&p.curve, p.basis, &req).map_err(|e| err(format!("assay '{}': {e}", p.req.name)))
        })
        .collect::<Result<_, _>>()?;
    let masses = part_masses(parts, &results, basis);

    let n_slices = bounds.len() - 1;
    let mut slices: Vec<Vec<Piece>> = vec![Vec::new(); n_slices];
    let mut lump: Vec<Piece> = Vec::new();
    let tol = 1e-12 * t_hi;
    for (i, (r, m)) in results.iter().zip(&masses).enumerate() {
        for (k, c) in r.cuts.iter().enumerate() {
            let piece = Piece {
                cut: c,
                mass: m * c.mass_fraction,
                at: (i, k),
            };
            if c.residue || (open && c.start_temperature >= t_hi - tol) {
                lump.push(piece);
                continue;
            }
            let mid = 0.5 * (c.start_temperature + c.end_temperature.unwrap_or(c.start_temperature));
            let j = bounds[1..n_slices].iter().filter(|&&b| b <= mid).count();
            slices[j].push(piece);
        }
    }
    let mut warnings = Vec::new();
    part_warnings(parts, &results, &mut warnings);
    let mut out = Vec::new();
    let mut out_mass = Vec::new();
    let mut out_pieces = Vec::new();
    for (j, pieces) in slices.iter().enumerate() {
        if pieces.is_empty() {
            warnings.push(Warning {
                code: "blend-empty-slice",
                message: format!(
                    "no assay of the blend boils between {:.2} and {:.2} K: no pseudo-component there",
                    bounds[j],
                    bounds[j + 1]
                ),
            });
            continue;
        }
        let c = blended_cut(
            format!("slice {j}"),
            pieces,
            bounds[j],
            Some(bounds[j + 1]),
            false,
            methods,
            out.len() as u32,
        )?;
        out_mass.push(sum(&pieces.iter().map(|p| p.mass).collect::<Vec<_>>()));
        out_pieces.push(made_of(pieces));
        out.push(c);
    }
    if !lump.is_empty() {
        let c = blended_cut(
            "residue".to_string(),
            &lump,
            t_hi,
            None,
            true,
            methods,
            out.len() as u32,
        )?;
        warnings.push(Warning {
            code: "blend-residue-tb-kw-equal",
            message: format!(
                "the blend's residue lump (above {t_hi:.1} K, the lowest open end of its assays) takes Tb {:.1} K \
                 from its SG at the volume-mean Watson K of its pieces (D154 Q-E1 rule, D156 Q-G7)",
                c.tb
            ),
        });
        out_mass.push(sum(&lump.iter().map(|p| p.mass).collect::<Vec<_>>()));
        out_pieces.push(made_of(&lump));
        out.push(c);
    }
    rename(&mut out, name)?;
    let light = merge_light_ends(&results, &masses);
    let result = finish(out, &out_mass, light, warnings, methods)?;
    let tbp = tbp_of(&result.cuts, t_lo);
    Ok(BlendResult {
        result,
        tbp,
        part_masses: masses,
        parts: results,
        pieces: out_pieces,
    })
}

/// Names the blend's pseudo-components `NBP[blend]<Tb in C>*` / `RES[...]` (the assay route's convention).
fn rename(cuts: &mut [Cut], name: &str) -> Result<(), AssayError> {
    let mut names: Vec<String> = Vec::new();
    for c in cuts.iter_mut() {
        let tag = if c.residue { "RES" } else { "NBP" };
        let tb_c = c.tb - 273.15;
        let mut n = format!("{tag}[{name}]{tb_c:.0}*");
        if names.contains(&n) {
            n = format!("{tag}[{name}]{tb_c:.1}*");
        }
        if names.contains(&n) {
            return Err(err(format!(
                "two blend cuts share the name {n}: use fewer or wider cuts"
            )));
        }
        names.push(n.clone());
        c.compound.name = n.clone().into();
        c.name = n;
    }
    Ok(())
}

/// The composite TBP at the cut boundaries: (volume percent of the whole blend, K).
fn tbp_of(cuts: &[Cut], t_lo: f64) -> Vec<(f64, f64)> {
    let mut tbp = vec![(
        cuts.first().map_or(0.0, |c| c.start_percent),
        cuts.first().map_or(t_lo, |c| c.start_temperature),
    )];
    for c in cuts.iter().filter(|c| !c.residue) {
        if let Some(t) = c.end_temperature {
            tbp.push((c.end_percent, t));
        }
    }
    tbp
}

fn weave(
    parts: &[BlendPart],
    basis: Basis,
    cuts: &CutBy,
    methods: Characterisation,
) -> Result<BlendResult, AssayError> {
    let results: Vec<CutResult> = parts
        .iter()
        .map(|p| {
            let req = CutRequest {
                cuts: cuts.clone(),
                ..p.req.clone()
            };
            cut_curve(&p.curve, p.basis, &req).map_err(|e| err(format!("assay '{}': {e}", p.req.name)))
        })
        .collect::<Result<_, _>>()?;
    let masses = part_masses(parts, &results, basis);
    let mut out = Vec::new();
    let mut out_mass = Vec::new();
    let mut pieces = Vec::new();
    for (part, (r, m)) in results.iter().zip(&masses).enumerate() {
        for (cut, c) in r.cuts.iter().enumerate() {
            pieces.push(vec![BlendPiece { part, cut, volume: 1.0 }]);
            if out.iter().any(|o: &Cut| o.name == c.name) {
                return Err(err(format!("two woven pseudo-components share the name {}", c.name)));
            }
            out_mass.push(m * c.mass_fraction);
            out.push(c.clone());
        }
    }
    // Sort by Tb so percents run up the blend's TBP.
    let mut order: Vec<usize> = (0..out.len()).collect();
    order.sort_by(|&a, &b| out[a].tb.total_cmp(&out[b].tb));
    let out_sorted: Vec<Cut> = order.iter().map(|&k| out[k].clone()).collect();
    let mass_sorted: Vec<f64> = order.iter().map(|&k| out_mass[k]).collect();
    let mut warnings = Vec::new();
    part_warnings(parts, &results, &mut warnings);
    let light = merge_light_ends(&results, &masses);
    let result = finish(out_sorted, &mass_sorted, light, warnings, methods)?;
    Ok(BlendResult {
        result,
        tbp: Vec::new(),
        part_masses: masses,
        parts: results,
        pieces: order.iter().map(|&k| pieces[k].clone()).collect(),
    })
}
