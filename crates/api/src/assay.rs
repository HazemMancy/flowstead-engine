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
    Basis, ConvertOptions, CurveInput, CurveKind, D86Method, D2887Method, TbpPoints, Warning, normalise, working_tbp,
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
    run_full(req).map(|(out, _)| out)
}

/// One assay read and converted, ready to cut.
struct Prepared {
    curve: fs_components::assay::curve::WorkingCurve,
    tbp: TbpPoints,
    cut_req: CutRequest,
    cuts_ignored: bool,
    kind: CurveKind,
    curve_basis: Basis,
}

fn prepare(req: &AssayRequest) -> Result<Prepared, String> {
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
    Ok(Prepared {
        curve,
        tbp,
        cut_req,
        cuts_ignored,
        kind,
        curve_basis: n.basis,
    })
}

/// Runs an `assay` request; also the pseudo-components' compounds (the flowsheet round-trip test, D156 Q-G1).
pub(crate) fn run_full(req: &AssayRequest) -> Result<(AssayResult, Vec<fs_components::Compound>), String> {
    if !req.blend.is_empty() {
        return blend::run(req);
    }
    check_blend_fields_absent(req)?;
    let pr = prepare(req)?;
    let r = cut_curve(&pr.curve, pr.tbp.basis, &pr.cut_req).map_err(|e| format!("assay: {e}"))?;
    let mut out = result(
        &pr.tbp.points,
        tbp_methods(&pr.tbp),
        &pr.tbp.warnings,
        pr.tbp.basis,
        &r,
        req.light_ends.keys(),
    );
    if pr.cuts_ignored {
        out.warnings.push("cuts ignored: cutTemperatures given".into());
    }
    if pr.kind != CurveKind::Tbp {
        // The basis the curve was read on and the converted TBP's (D2887 mass percent gives a volume TBP).
        out.methods.push(format!(
            "percent basis: curve {}, TBP and cuts {}",
            basis_name(pr.curve_basis),
            basis_name(pr.tbp.basis)
        ));
    }
    bulk_inputs(req, &mut out)?;
    Ok((out, r.cuts.iter().map(|c| c.compound.clone()).collect()))
}

/// The TBP's method id and flags, as `methods` lists them.
fn tbp_methods(tbp: &TbpPoints) -> (String, Vec<String>) {
    (
        tbp.method.to_string(),
        tbp.flags.iter().map(|f| (*f).to_string()).collect(),
    )
}

fn check_blend_fields_absent(req: &AssayRequest) -> Result<(), String> {
    if req.blend_basis.is_some() || req.blend_mode.is_some() {
        return Err("assay: blendBasis and blendMode apply to a blend only (give blend)".into());
    }
    Ok(())
}

/// `light_end_names`: the request's names, in the order the light ends were resolved (D155 Q-F6).
fn result<'a>(
    tbp_points: &[(f64, f64)],
    (tbp_method, flags): (String, Vec<String>),
    tbp_warnings: &[Warning],
    fraction_basis: Basis,
    r: &CutResult,
    light_end_names: impl Iterator<Item = &'a String>,
) -> AssayResult {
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
            critical_volume: c.compound.vc.as_ref().map(|v| v.value),
            carbon_number: c.compound.carbon_number.as_ref().map(|v| v.value),
            density_15c: None,
            eos_set: None,
        });
        let fraction = match fraction_basis {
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
    let mut methods = vec![tbp_method];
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
    methods.extend(flags);
    let warnings = tbp_warnings
        .iter()
        .chain(r.warnings.iter())
        .map(|w| format!("{}: {}", w.code, w.message))
        .collect();
    AssayResult {
        hypotheticals,
        composition,
        cuts,
        tbp: tbp_points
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
        ..Default::default()
    }
}

/// The `assay` method: JSON in, `AssayResult` out.
pub(crate) fn assay(params_json: &str) -> Result<AssayResult, (&'static str, String)> {
    let req: AssayRequest = serde_json::from_str(params_json)
        .map_err(|e| ("invalid_request", format!("assay: the request could not be read: {e}")))?;
    run(&req).map_err(|e| ("invalid_request", e))
}

// ---- Blends (D156 Q-G7, Q-G8) -------------------------------------------------------------------------------------

mod blend {
    use super::{AssayRequest, AssayResult, basis, bulk_inputs, options, prepare, result};
    use crate::contract::AssayBlendPart;
    use fs_components::Database;
    use fs_components::assay::Basis;
    use fs_components::assay::blend::{BlendMode, BlendPart, blend};
    use fs_components::assay::cut::{CUT_COUNT_DEFAULT, CutBy};

    /// The outer request of a blend carries only its name, cuts, methods and the blend itself.
    fn check_outer(req: &AssayRequest) -> Result<(), String> {
        let given: Vec<&str> = [
            ("points", !req.points.is_empty()),
            ("gravity", !req.gravity.is_empty()),
            ("molecularWeights", !req.molecular_weights.is_empty()),
            ("bulkSpecificGravity", req.bulk_specific_gravity.is_some()),
            ("bulkApiGravity", req.bulk_api_gravity.is_some()),
            ("bulkMolecularWeight", req.bulk_molecular_weight.is_some()),
            ("bulkBoilingPoint", req.bulk_boiling_point.is_some()),
            ("lightEnds", !req.light_ends.is_empty()),
            ("lightEndsBasis", req.light_ends_basis.is_some()),
            ("lightEndsInCurve", req.light_ends_in_curve),
            ("d1160Pressure", req.d1160_pressure.is_some()),
            ("crackingCorrected", req.cracking_corrected.is_some()),
            ("residueSpecificGravity", req.residue_specific_gravity.is_some()),
            ("residueApiGravity", req.residue_api_gravity.is_some()),
            ("residueMolecularWeight", req.residue_molecular_weight.is_some()),
            ("startAtLightEnds", req.start_at_light_ends == Some(true)),
            ("bulkSulfurWeightPercent", req.bulk_sulfur_weight_percent.is_some()),
            ("curveType", req.curve_type.as_deref().is_some_and(|c| c != "tbp")),
            ("basis", req.basis.as_deref().is_some_and(|b| b != "volume")),
        ]
        .iter()
        .filter(|(_, g)| *g)
        .map(|(k, _)| *k)
        .collect();
        if !given.is_empty() {
            return Err(format!(
                "assay: a blend's own request gives its name, cuts, methods and viscosities only; {} belong to the \
                 assays of the blend (D156 Q-G8)",
                given.join(", ")
            ));
        }
        Ok(())
    }

    fn check_inner(part: &AssayBlendPart) -> Result<(), String> {
        let a = &part.assay;
        let name = &a.name;
        if !a.blend.is_empty() || a.blend_basis.is_some() || a.blend_mode.is_some() {
            return Err(format!(
                "assay: '{name}': a blend inside a blend is refused (D156 Q-G8)"
            ));
        }
        if !a.kinematic_viscosities.is_empty() {
            return Err(format!(
                "assay: '{name}': kinematic viscosities do not blend linearly: give the blend's measured viscosity on \
                 the blend's own request (D156 Q-G9)"
            ));
        }
        // Flowstead always sends cuts: 10 (D155 Q-F1); the blend's cuts are used.
        if !a.cut_temperatures.is_empty() || a.cuts.is_some_and(|c| c != CUT_COUNT_DEFAULT) {
            return Err(format!(
                "assay: '{name}': cuts belong to the blend's own request (each assay is cut at the blend's \
                 temperatures, D156 Q-G7)"
            ));
        }
        if let Some(s) = a.bulk_sulfur_weight_percent
            && !(s.is_finite() && (0.0..=100.0).contains(&s))
        {
            return Err(format!(
                "assay: '{name}': bulkSulfurWeightPercent {s} is not in 0 to 100"
            ));
        }
        Ok(())
    }

    pub(super) fn run(req: &AssayRequest) -> Result<(AssayResult, Vec<fs_components::Compound>), String> {
        check_outer(req)?;
        let name = req.name.trim();
        if name.is_empty() {
            return Err("assay: name is empty".into());
        }
        let blend_basis = basis(req.blend_basis.as_deref(), "blendBasis")?.unwrap_or(Basis::Volume);
        let mode = match req.blend_mode.as_deref() {
            None | Some("mix") => BlendMode::Mixed,
            Some("weave") => BlendMode::Weave,
            Some(o) => return Err(format!("assay: blendMode '{o}' (mix, weave)")),
        };
        let (_, _, methods) = options(req)?;
        let cuts = match (req.cuts, req.cut_temperatures.is_empty()) {
            (Some(CUT_COUNT_DEFAULT) | None, false) => CutBy::Temperatures(req.cut_temperatures.clone()),
            (Some(_), false) => return Err("assay: give cuts or cutTemperatures, not both".into()),
            (Some(k), true) => CutBy::Count(k),
            (None, true) => CutBy::default(),
        };
        let mut parts = Vec::new();
        let mut methods_out = Vec::new();
        let mut warnings = Vec::new();
        for part in &req.blend {
            check_inner(part)?;
            let mut inner = part.assay.clone();
            inner.cuts = None;
            let pr = prepare(&inner)?;
            methods_out.push(format!("assay '{}': {}", inner.name.trim(), pr.tbp.method));
            methods_out.extend(
                pr.tbp
                    .flags
                    .iter()
                    .map(|f| format!("assay '{}': {f}", inner.name.trim())),
            );
            warnings.extend(pr.tbp.warnings.iter().map(|w| fs_components::assay::Warning {
                code: w.code,
                message: format!("assay '{}': {}", inner.name.trim(), w.message),
            }));
            parts.push(BlendPart {
                fraction: part.fraction,
                curve: pr.curve,
                basis: pr.tbp.basis,
                req: pr.cut_req,
            });
        }
        let b = blend(name, &parts, blend_basis, &cuts, methods, mode).map_err(|e| format!("assay: {e}"))?;
        // The light ends' requested names in the order the blend merged them (by compound, first mention).
        let db = Database::builtin();
        let mut le_names: Vec<String> = Vec::new();
        let mut ids = Vec::new();
        for part in &req.blend {
            for k in part.assay.light_ends.keys() {
                if let Some(c) = db.find(k)
                    && !ids.contains(&c.id)
                {
                    ids.push(c.id);
                    le_names.push(k.clone());
                }
            }
        }
        let mode_id = match mode {
            BlendMode::Mixed => {
                "blend: mixed, every assay cut at the blend's TBP temperatures and added on mass (D156 Q-G7)"
            }
            BlendMode::Weave => "blend: woven, each assay cut alone and kept (D156 Q-G7)",
        };
        let mut out = result(
            &b.tbp,
            (mode_id.to_string(), methods_out),
            &warnings,
            Basis::Volume,
            &b.result,
            le_names.iter(),
        );
        out.methods.push(format!(
            "blend fractions on the {} basis of the whole samples (D156 Q-G8)",
            super::basis_name(blend_basis)
        ));
        // Bulk sulfur of the blend: mass-weighted from the assays' when every assay gives it (sulfur is a weight
        // percent); echoed per assay otherwise.
        let sulfur: Option<Vec<f64>> = req.blend.iter().map(|p| p.assay.bulk_sulfur_weight_percent).collect();
        if let Some(s) = sulfur {
            let num: Vec<f64> = s.iter().zip(&b.part_masses).map(|(s, w)| s * w).collect();
            out.properties.insert(
                "sulfurWeightPercent".into(),
                fs_numerics::sum(&num) / fs_numerics::sum(&b.part_masses),
            );
            out.methods
                .push("sulfur: mass-weighted from the assays' bulk sulfur of their whole samples (D156 Q-G9)".into());
        }
        bulk_inputs(req, &mut out)?;
        let compounds = b.result.cuts.iter().map(|c| c.compound.clone()).collect();
        Ok((out, compounds))
    }
}

// ---- Bulk sulfur and viscosity (D150 Q-A21, D156 Q-G9) -------------------------------------------------------------

/// Relative difference above which a measured kinematic viscosity is warned as a mismatch (D156 Q-G9; Pedersen CS
/// on dead oils, Pedersen et al. 2024 ch. 10).
pub const VISCOSITY_MISMATCH: f64 = 0.30;

fn bulk_inputs(req: &AssayRequest, out: &mut AssayResult) -> Result<(), String> {
    if let Some(s) = req.bulk_sulfur_weight_percent {
        if !(s.is_finite() && (0.0..=100.0).contains(&s)) {
            return Err(format!("assay: bulkSulfurWeightPercent {s} is not in 0 to 100"));
        }
        out.properties.insert("sulfurWeightPercent".into(), s);
        out.methods.push("sulfur: echoed, not used (D150 Q-A21)".into());
    }
    if req.kinematic_viscosities.len() > 2 {
        return Err("assay: give one or two kinematic viscosities (D150 Q-A21)".into());
    }
    for (k, v) in req.kinematic_viscosities.iter().enumerate() {
        if !(v.temperature.is_finite() && v.temperature > 0.0 && v.value.is_finite() && v.value > 0.0) {
            return Err(format!(
                "assay: kinematic viscosity {} m2/s at {} K is not valid",
                v.value, v.temperature
            ));
        }
        if req.kinematic_viscosities[..k]
            .iter()
            .any(|o| o.temperature.to_bits() == v.temperature.to_bits())
        {
            return Err(format!("assay: two kinematic viscosities at {} K", v.temperature));
        }
    }
    for v in &req.kinematic_viscosities {
        for (t, key) in [(313.15, "kinematicViscosity40C"), (373.15, "kinematicViscosity100C")] {
            if (v.temperature - t).abs() < 1e-9 {
                out.properties.insert(key.into(), v.value);
            }
        }
        let check = viscosity_check(out, v.temperature, v.value);
        match (check.engine, check.relative_difference) {
            (Some(e), Some(d)) => {
                out.warnings.push(format!(
                    "bulk-viscosity-compared: measured {:.4e} m2/s at {:.2} K, engine {e:.4e} ({:+.1} %; Pedersen CS \
                     over COSTALD, the liquid of the whole sample at 101.325 kPa{}); compared only, never tuned (D150 \
                     Q-A21)",
                    v.value,
                    v.temperature,
                    100.0 * d,
                    if check.liquid_fraction.is_some_and(|l| l < 1.0) {
                        ", which is not all liquid there: the liquid phase"
                    } else {
                        ""
                    }
                ));
                if d.abs() > VISCOSITY_MISMATCH {
                    out.warnings.push(format!(
                        "bulk-viscosity-mismatch: the engine's viscosity differs from the measured by {:+.1} % at \
                         {:.2} K, above {:.0} % (D156 Q-G9)",
                        100.0 * d,
                        v.temperature,
                        100.0 * VISCOSITY_MISMATCH
                    ));
                }
            }
            _ => out.warnings.push(format!(
                "bulk-viscosity-compared: measured {:.4e} m2/s at {:.2} K not compared: {}",
                v.value,
                v.temperature,
                check.reason.as_deref().unwrap_or("no engine value")
            )),
        }
        out.viscosity_checks.push(check);
    }
    if !req.kinematic_viscosities.is_empty() {
        out.methods.push(
            "kinematic viscosity check: PT flash of the whole sample at 101.325 kPa (Peng-Robinson, no shift), \
             Pedersen corresponding-states viscosity of the liquid over its COSTALD density; report only (D156 Q-G9)"
                .into(),
        );
    }
    Ok(())
}

/// The engine's kinematic viscosity of the sample's liquid at `t` and 101.325 kPa, through `solve` with the result's
/// own hypotheticals (D156 Q-G1).
fn viscosity_check(out: &AssayResult, t: f64, measured: f64) -> crate::contract::ViscosityCheck {
    let mut check = crate::contract::ViscosityCheck {
        temperature: t,
        measured,
        engine: None,
        relative_difference: None,
        liquid_fraction: None,
        reason: None,
    };
    let fs = serde_json::json!({
        "propertyPackage": "pr",
        "compounds": out.composition.keys().collect::<Vec<_>>(),
        "hypotheticals": out.hypotheticals,
        "objects": [{
            "id": "sample", "type": "material_stream",
            "specs": { "temperature": { "si": t }, "pressure": { "si": 101_325.0 }, "molarFlow": { "si": 1.0 } },
            "composition": out.composition
        }],
        "connections": []
    });
    let fs: crate::contract::Flowsheet = match serde_json::from_value(fs) {
        Ok(f) => f,
        Err(e) => {
            check.reason = Some(format!("flowsheet: {e}"));
            return check;
        }
    };
    let r = crate::solve(&fs);
    let Some(o) = r.objects.get("sample") else {
        check.reason = Some("the sample was not solved".into());
        return check;
    };
    if let Some(e) = &o.error {
        check.reason = Some(e.clone());
        return check;
    }
    let Some(liq) = o.phases.as_ref().and_then(|p| p.get("liquid1")) else {
        check.reason = Some("no liquid at this temperature and 101.325 kPa".into());
        return check;
    };
    check.liquid_fraction = liq.properties.get("phaseMoleFraction").copied();
    match (liq.properties.get("viscosity"), liq.properties.get("density")) {
        (Some(mu), Some(rho)) if *rho > 0.0 => {
            let nu = mu / rho;
            check.engine = Some(nu);
            check.relative_difference = Some((nu - measured) / measured);
        }
        _ => {
            check.reason = Some(
                liq.reasons
                    .get("viscosity")
                    .map_or_else(|| "no liquid viscosity".to_string(), |r| r.text.clone()),
            );
        }
    }
    check
}
