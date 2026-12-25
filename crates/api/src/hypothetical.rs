//! A flowsheet hypothetical that does not give everything (docs/M6-DESIGN.md 4.5; owner's answer O6 in D190, built by D191).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! What is missing is estimated with the engine's own correlations and written into the request's hypothetical; from there on it is
//! one that gives everything (D156 Q-G1). So a request with the estimated values typed in gives the same bits. A given value is
//! never replaced. One info message per hypothetical names every estimate, its value and its method.

use crate::contract::Hypothetical;
use fs_components::assay::cut::cut_carbon_number;
use fs_components::fluid::SG_DIVISOR;
use fs_components::{Characterisation, HypotheticalSpec, characterise};

/// A method id as a person writes it.
fn method(id: &str) -> &str {
    match id {
        "twu-1984" => "Twu 1984",
        "twu-1984-continued-by-kesler-lee-1976" => "Twu 1984, continued by Kesler-Lee 1976 above 1060 K",
        "lee-kesler-1975" => "Lee-Kesler 1975",
        "lee-kesler-1975-held-above-tb-1150-k" => "Lee-Kesler 1975, held above a boiling point of 1150 K",
        "watson-k-12" => "a Watson factor of 12",
        "tb-equivalent-carbon-number-extrapolated" => "the n-paraffin with this boiling point, Riazi 2005 Eq. 2.49",
        "tb-equivalent-carbon-number-capped-c40" => "Riazi 2005 Eq. 2.49, capped at 40",
        o => o,
    }
}

/// `h` with every property the engine needs, and the message naming what was estimated (`None`: nothing was).
pub(crate) fn complete(h: &Hypothetical) -> Result<(Hypothetical, Option<String>), String> {
    let refuse = |why: String| Err(format!("hypothetical '{}': {why}", h.name));
    let by_structure = h.smiles.as_deref().is_some_and(|s| !s.trim().is_empty())
        || h.joback_groups
            .as_ref()
            .is_some_and(|g| !g.is_null() && g.as_object().is_none_or(|m| !m.is_empty()));
    if by_structure {
        return refuse(
            "a compound by its structure (smiles, jobackGroups) is not built; give its boiling point or molecular \
             weight, and its specific gravity"
                .into(),
        );
    }
    let missing: Vec<&str> = [
        ("normalBoilingPoint", h.normal_boiling_point),
        ("molecularWeight", h.molecular_weight),
        ("specificGravity", h.specific_gravity),
        ("criticalTemperature", h.critical_temperature),
        ("criticalPressure", h.critical_pressure),
        ("acentricFactor", h.acentric_factor),
        ("criticalVolume", h.critical_volume),
        ("carbonNumber", h.carbon_number),
    ]
    .into_iter()
    .filter_map(|(k, v)| v.is_none().then_some(k))
    .collect();
    if missing.is_empty() {
        return Ok((h.clone(), None));
    }
    if let Some(set) = &h.eos_set {
        return refuse(format!(
            "{} not given. With eosSet '{set}' its constants belong together (a characterizeFluid result), and none of \
             them is estimated (D156 Q-G2); send back every field of that result",
            missing.join(", ")
        ));
    }
    if !h.viscosity_correction.is_empty() && (h.normal_boiling_point.is_none() || h.specific_gravity.is_none()) {
        return refuse(
            "viscosityCorrection belongs to one boiling point and specific gravity (D176): give both, as the assay \
             result has them"
                .into(),
        );
    }
    // Checked here because a value that stays unused by the correlations would otherwise be estimated around.
    for (what, v) in [
        ("criticalVolume", h.critical_volume),
        ("carbonNumber", h.carbon_number),
        ("density15c", h.density_15c),
    ] {
        if let Some(x) = v
            && !(x.is_finite() && x > 0.0)
        {
            return refuse(format!("{what} {x} is not valid"));
        }
    }
    // A measured density goes before the Watson factor (D152 Q-B12's convention).
    let from_density = h
        .specific_gravity
        .is_none()
        .then_some(h.density_15c)
        .flatten()
        .map(|rho| rho / SG_DIVISOR);
    let spec = HypotheticalSpec {
        name: h.name.trim().to_owned(),
        nbp: h.normal_boiling_point,
        molar_mass: h.molecular_weight,
        sg: h.specific_gravity.or(from_density),
        tc: h.critical_temperature,
        pc: h.critical_pressure,
        omega: h.acentric_factor,
    };
    let ch = characterise(&spec, Characterisation::default(), 0).map_err(|e| e.to_string())?;
    let p = &ch.properties;
    let by = |property: &str| {
        ch.estimated
            .iter()
            .find(|e| e.property == property)
            .map_or("", |e| method(e.method))
    };
    let mut said: Vec<String> = Vec::new();
    let mut fill = |given: Option<f64>, value: f64, text: &str, unit: &str, how: &str| {
        Some(given.unwrap_or_else(|| {
            said.push(format!("{text} {value}{unit} ({how})"));
            value
        }))
    };
    let mut c = h.clone();
    c.normal_boiling_point = fill(
        h.normal_boiling_point,
        p.normal_boiling_point,
        "normal boiling point",
        " K",
        &format!("{} solved for the given mass", by("normal boiling point")),
    );
    c.molecular_weight = fill(
        h.molecular_weight,
        p.molecular_weight,
        "molecular weight",
        "",
        by("molar mass"),
    );
    c.specific_gravity = fill(
        h.specific_gravity,
        p.specific_gravity,
        "specific gravity",
        "",
        if from_density.is_some() {
            "density15c / 1000"
        } else {
            by("specific gravity")
        },
    );
    c.critical_temperature = fill(
        h.critical_temperature,
        p.critical_temperature,
        "critical temperature",
        " K",
        by("critical temperature"),
    );
    c.critical_pressure = fill(
        h.critical_pressure,
        p.critical_pressure,
        "critical pressure",
        " Pa",
        by("critical pressure"),
    );
    c.acentric_factor = fill(
        h.acentric_factor,
        p.acentric_factor,
        "acentric factor",
        "",
        by("acentric factor"),
    );
    if h.critical_volume.is_none() {
        let Some(vc) = &ch.compound.vc else {
            return refuse("no critical volume could be estimated".into());
        };
        c.critical_volume = fill(None, vc.value, "critical volume", " m3/mol", method(vc.source));
    }
    if h.carbon_number.is_none() {
        let Some((n, id)) = cut_carbon_number(p.normal_boiling_point) else {
            return refuse(format!(
                "no carbon number can be estimated for a boiling point of {} K, below that of any n-paraffin: give \
                 carbonNumber",
                p.normal_boiling_point
            ));
        };
        c.carbon_number = fill(None, n, "carbon number", "", method(id));
    }
    let text = format!(
        "{}: estimated {}. A value you give is used instead. If this component came from assay or characterizeFluid, send \
         back every field of that result: a measured viscosity correction or a characterisation for one equation of state \
         is lost otherwise, and this engine cannot see that",
        h.name.trim(),
        said.join(", ")
    );
    Ok((c, Some(text)))
}
