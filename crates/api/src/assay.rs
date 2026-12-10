//! `assay` (task M5A-2, D154; D150 Q-A1 (a)): a distillation curve cut into pseudo-components, returning the shared
//! `AssayResult` (D152 Q-B9).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::contract::{AssayCut, AssayPoint, AssayRequest, AssayResult, Hypothetical, PseudoComponentInfo};
use fs_components::assay::bulk::WATSON_K_MEABP;
use fs_components::assay::curve::Ends;
use fs_components::assay::cut::{
    CUT_COUNT_DEFAULT, CutBy, CutRequest, CutResult, LightEndsInput, M_MW_CURVE, M_SG_CURVE, M_SG_ONE_KW,
    M_START_AT_LE, cut_curve, start_at_light_ends,
};
use fs_components::assay::{
    Basis, ConvertOptions, CurveInput, CurveKind, D86Method, D2887Method, TbpPoints, normalise, working_tbp,
};
use fs_components::{Characterisation, OmegaMethod, PseudoMethod};
use std::collections::BTreeMap;

fn basis(s: Option<&str>, what: &str) -> Result<Option<Basis>, String> {
    Ok(match s {
        None => None,
        Some("volume") => Some(Basis::Volume),
        Some("mass") => Some(Basis::Mass),
        Some("mole") => Some(Basis::Mole),
        Some(o) => return Err(format!("assay: {what} '{o}' (volume, mass, mole)")),
    })
}

fn basis_name(b: Basis) -> &'static str {
    match b {
        Basis::Volume => "volume",
        Basis::Mass => "mass",
        Basis::Mole => "mole",
    }
}

fn options(req: &AssayRequest) -> Result<(ConvertOptions, Ends, Characterisation), String> {
    let m = req.methods.clone().unwrap_or_default();
    let d86 = match m.d86.as_deref() {
        None | Some("daubert1994") => D86Method::Daubert1994,
        Some("riaziDaubert1986") => D86Method::RiaziDaubert1986,
        Some(o) => return Err(format!("assay: methods.d86 '{o}' (daubert1994, riaziDaubert1986)")),
    };
    let d2887 = match m.d2887.as_deref() {
        None | Some("daubertDirect") => D2887Method::DaubertDirect,
        Some("viaD86Daubert") => D2887Method::ViaD86Daubert,
        Some("viaD86RiaziDaubert") => D2887Method::ViaD86RiaziDaubert,
        Some(o) => {
            return Err(format!(
                "assay: methods.d2887 '{o}' (daubertDirect, viaD86Daubert, viaD86RiaziDaubert)"
            ));
        }
    };
    let ends = match m.ends.as_deref() {
        None | Some("asGiven") => Ends::AsGiven,
        Some("riazi") => Ends::Riazi,
        Some(o) => return Err(format!("assay: methods.ends '{o}' (asGiven, riazi)")),
    };
    let critical = match m.critical.as_deref() {
        None | Some("leeKesler") => PseudoMethod::LeeKesler,
        Some("riaziDaubert") => PseudoMethod::RiaziDaubert,
        Some("twu") => PseudoMethod::Twu,
        Some(o) => return Err(format!("assay: methods.critical '{o}' (leeKesler, riaziDaubert, twu)")),
    };
    let omega = match m.acentric.as_deref() {
        None | Some("leeKesler") => OmegaMethod::LeeKesler,
        Some("edmister") => OmegaMethod::Edmister,
        Some(o) => return Err(format!("assay: methods.acentric '{o}' (leeKesler, edmister)")),
    };
    Ok((
        ConvertOptions { d86, d2887 },
        ends,
        Characterisation { critical, omega },
    ))
}

/// Runs an `assay` request.
pub(crate) fn run(req: &AssayRequest) -> Result<AssayResult, String> {
    if req.points.is_empty() {
        return Err(
            "assay: a bulk plus fraction without a curve (Riazi's distribution model) is not built: it is \
                    a fit of the Eq. 3.35 family, which failed out of sample (D151 Q-C11); give a distillation curve"
                .into(),
        );
    }
    if req.bulk_boiling_point.is_some() {
        return Err("assay: bulkBoilingPoint applies to a bulk plus fraction only, which is not built".into());
    }
    let kind = match req.curve_type.as_deref() {
        None | Some("tbp") => CurveKind::Tbp,
        Some("d86") => CurveKind::D86,
        Some("d2887") => CurveKind::D2887,
        Some("d1160") => CurveKind::D1160,
        Some(o) => return Err(format!("assay: curveType '{o}' (tbp, d86, d2887, d1160)")),
    };
    let (convert, ends, methods) = options(req)?;
    let le_basis = basis(req.light_ends_basis.as_deref(), "lightEndsBasis")?.unwrap_or_default();
    let light_ends = LightEndsInput {
        items: req.light_ends.iter().map(|(k, v)| (k.clone(), *v)).collect(),
        basis: le_basis,
        in_curve: req.light_ends_in_curve,
    };
    let mut points: Vec<(f64, f64)> = req.points.iter().map(|p| (p.percent, p.value)).collect();
    let mut start_warning = None;
    if req.start_at_light_ends == Some(true) {
        if kind != CurveKind::Tbp {
            return Err(
                "assay: startAtLightEnds applies to a TBP curve only (the light ends' boiling points are true \
                        boiling points)"
                    .into(),
            );
        }
        let (p0, w) = start_at_light_ends(&points, &light_ends).map_err(|e| format!("assay: {e}"))?;
        points.insert(0, p0);
        start_warning = Some(w);
    }
    let residue_sg = match (req.residue_specific_gravity, req.residue_api_gravity) {
        (Some(_), Some(_)) => {
            return Err("assay: give residueSpecificGravity or residueApiGravity, not both".into());
        }
        (Some(sg), None) => Some(sg),
        (None, Some(api)) if api.is_finite() && api > -131.5 => Some(141.5 / (api + 131.5)),
        (None, Some(api)) => return Err(format!("assay: residueApiGravity {api} is not valid")),
        (None, None) => None,
    };
    // Flowstead's contract default "volume" counts for TBP only: ignored for the other curves (D155 Q-F2).
    let mut given_basis = basis(req.basis.as_deref(), "basis")?;
    if kind != CurveKind::Tbp && given_basis == Some(Basis::Volume) {
        given_basis = None;
    }
    let input = CurveInput {
        kind: Some(kind),
        basis: given_basis,
        points,
        sg: req.bulk_specific_gravity,
        api: req.bulk_api_gravity,
        pressure: req.d1160_pressure,
        cracking_corrected: req.cracking_corrected,
        residue: false,
        ends,
    };
    let n = normalise(&input).map_err(|e| format!("assay: {e}"))?;
    let (mut tbp, curve): (TbpPoints, _) = working_tbp(&n, convert).map_err(|e| format!("assay: {e}"))?;
    if let Some(w) = start_warning {
        tbp.warnings.insert(0, w);
        tbp.flags.push(M_START_AT_LE);
    }
    let mut cuts_ignored = false;
    let cuts = match (req.cuts, req.cut_temperatures.is_empty()) {
        // Flowstead's contract default, sent with every request (D155 Q-F1).
        (Some(CUT_COUNT_DEFAULT), false) => {
            cuts_ignored = true;
            CutBy::Temperatures(req.cut_temperatures.clone())
        }
        (Some(_), false) => return Err("assay: give cuts or cutTemperatures, not both".into()),
        (Some(k), true) => CutBy::Count(k),
        (None, true) => CutBy::default(),
        (None, false) => CutBy::Temperatures(req.cut_temperatures.clone()),
    };
    let cut_req = CutRequest {
        name: req.name.trim().to_string(),
        cuts,
        light_ends,
        bulk_sg: n.sg,
        bulk_mw: req.bulk_molecular_weight,
        methods,
        residue_sg,
        residue_mw: req.residue_molecular_weight,
        // Percents on the curve's own basis (D154 Q-E10 (a)).
        sg_curve: req.gravity.iter().map(|p| (p.percent, p.value)).collect(),
        mw_curve: req.molecular_weights.iter().map(|p| (p.percent, p.value)).collect(),
    };
    if cut_req.name.is_empty() {
        return Err("assay: name is empty".into());
    }
    let r = cut_curve(&curve, tbp.basis, &cut_req).map_err(|e| format!("assay: {e}"))?;
    let mut out = result(&tbp, &r, req.light_ends.keys());
    if cuts_ignored {
        out.warnings.push("cuts ignored: cutTemperatures given".into());
    }
    if kind != CurveKind::Tbp {
        // The basis the curve was read on and the converted TBP's (D2887 mass percent gives a volume TBP).
        out.methods.push(format!(
            "percent basis: curve {}, TBP and cuts {}",
            basis_name(n.basis),
            basis_name(tbp.basis)
        ));
    }
    Ok(out)
}

/// `light_end_names`: the request's names, in the order the light ends were resolved (D155 Q-F6).
fn result<'a>(tbp: &TbpPoints, r: &CutResult, light_end_names: impl Iterator<Item = &'a String>) -> AssayResult {
    let mut composition = BTreeMap::new();
    for (name, l) in light_end_names.zip(&r.light_ends) {
        composition.insert(name.clone(), l.mole_fraction);
    }
    let mut hypotheticals = Vec::new();
    let mut cuts = Vec::new();
    let mut pseudo = Vec::new();
    for c in &r.cuts {
        composition.insert(c.name.clone(), c.mole_fraction);
        hypotheticals.push(Hypothetical {
            name: c.name.clone(),
            normal_boiling_point: Some(c.tb),
            molecular_weight: Some(c.molar_mass),
            specific_gravity: Some(c.sg),
            critical_temperature: Some(c.compound.tc.value),
            critical_pressure: Some(c.compound.pc.value),
            acentric_factor: Some(c.compound.omega.value),
        });
        let fraction = match tbp.basis {
            Basis::Volume => c.volume_fraction,
            Basis::Mass => c.mass_fraction,
            Basis::Mole => c.mole_fraction,
        };
        cuts.push(AssayCut {
            name: c.name.clone(),
            start_temperature: Some(c.start_temperature),
            end_temperature: c.end_temperature,
            normal_boiling_point: c.tb,
            specific_gravity: c.sg,
            molecular_weight: c.molar_mass,
            fraction,
            mole_fraction: c.mole_fraction,
        });
        let methods: BTreeMap<String, String> = c
            .methods
            .iter()
            .map(|(k, v)| ((*k).to_string(), (*v).to_string()))
            .collect();
        pseudo.push(PseudoComponentInfo {
            name: c.name.clone(),
            carbon_number: c.carbon_number,
            methods,
            paraffins_volume_fraction: c.pna.map(|p| p.paraffins),
            naphthenes_volume_fraction: c.pna.map(|p| p.naphthenes),
            aromatics_volume_fraction: c.pna.map(|p| p.aromatics),
            ..Default::default()
        });
    }
    let mut methods = vec![tbp.method.to_string()];
    if r.cut_watson_k.is_some() {
        methods.push(M_SG_ONE_KW.to_string());
    }
    for id in [M_SG_CURVE, M_MW_CURVE] {
        if r.cuts.iter().any(|c| c.methods.iter().any(|m| m.1 == id)) {
            methods.push(id.to_string());
        }
    }
    methods.push(format!(
        "bulk Watson K ({WATSON_K_MEABP}): Riazi 2005 Eq. 2.13 on the cuts' MeABP (Eqs. 3.3-3.5, pp. 100-101) and SG"
    ));
    methods.extend(tbp.flags.iter().map(|f| (*f).to_string()));
    let warnings = tbp
        .warnings
        .iter()
        .chain(r.warnings.iter())
        .map(|w| format!("{}: {}", w.code, w.message))
        .collect();
    AssayResult {
        hypotheticals,
        composition,
        cuts,
        tbp: tbp
            .points
            .iter()
            .map(|&(p, t)| AssayPoint { percent: p, value: t })
            .collect(),
        specific_gravity: r.sg_cuts,
        molecular_weight: r.molar_mass_cuts,
        // Bulk Kw by MeABP, the definition shared with the compositional route (D154).
        watson_k: r.bulk_watson_k,
        warnings,
        pseudo_components: pseudo,
        methods,
    }
}

/// The `assay` method: JSON in, `AssayResult` out.
pub(crate) fn assay(params_json: &str) -> Result<AssayResult, (&'static str, String)> {
    let req: AssayRequest = serde_json::from_str(params_json)
        .map_err(|e| ("invalid_request", format!("assay: the request could not be read: {e}")))?;
    run(&req).map_err(|e| ("invalid_request", e))
}
