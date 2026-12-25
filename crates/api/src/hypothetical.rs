//! The compounds of a flowsheet: its hypotheticals, completed where they do not give everything (docs/M6-DESIGN.md 4.5; owner's answer O6 in
//! D190, built by D191), and the component set they form with the database's compounds (D156).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! What is missing is estimated with the engine's own correlations and written into the request's hypothetical; from there on it is
//! one that gives everything (D156 Q-G1). So a request with the estimated values typed in gives the same bits. A given value is
//! never replaced. One info message per hypothetical names every estimate, its value and its method.

use crate::contract::{self, Flowsheet, Hypothetical};
use fs_components::assay::cut::cut_carbon_number;
use fs_components::fluid::SG_DIVISOR;
use fs_components::{Characterisation, ComponentSet, Database, HypotheticalSpec, characterise};
use fs_thermo::EosFamily;
use fs_thermo::density::{RHO_WATER_60F, T_60F};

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

/// The flowsheet's compounds in the request's order, database compounds and hypotheticals (D156 Q-G1), with each
/// hypothetical's density datum: at 15 C, or its SG at 60 F (`None` for database compounds).
pub(crate) fn flowsheet_set(
    fs: &Flowsheet,
    family: EosFamily,
) -> Result<(ComponentSet, Vec<Option<fs_thermo::DensityDatum>>), String> {
    let db = Database::builtin();
    if fs.compounds.is_empty() {
        return Err(fs_components::ComponentError::Empty.to_string());
    }
    let key = |s: &str| s.trim().to_ascii_lowercase();
    for (k, h) in fs.hypotheticals.iter().enumerate() {
        if fs.hypotheticals[..k].iter().any(|o| key(&o.name) == key(&h.name)) {
            return Err(format!("hypothetical '{}' is given twice", h.name));
        }
        if !fs.compounds.iter().any(|c| key(c) == key(&h.name)) {
            return Err(format!("hypothetical '{}' is not listed in compounds", h.name));
        }
        if db.find(h.name.trim()).is_some() {
            return Err(format!(
                "hypothetical '{}' has the name of a database compound: rename it",
                h.name
            ));
        }
    }
    let mut set = ComponentSet::new_empty();
    let mut data = Vec::with_capacity(fs.compounds.len());
    let mut index = 0u32;
    for name in &fs.compounds {
        match fs.hypotheticals.iter().find(|h| key(&h.name) == key(name)) {
            Some(h) => {
                let c = hypothetical_compound(h, name, index, family)?;
                index += 1;
                let constants = density_constants(h);
                data.push(Some(match h.density_15c {
                    Some(rho) => fs_thermo::DensityDatum {
                        rho,
                        t: 288.15,
                        constants,
                    },
                    None => fs_thermo::DensityDatum {
                        rho: h.specific_gravity.unwrap_or(0.0) * RHO_WATER_60F,
                        t: T_60F,
                        constants,
                    },
                }));
                set.push_hypothetical(c).map_err(|e| e.to_string())?;
            }
            None => {
                set.push_database(db, name).map_err(|e| e.to_string())?;
                data.push(None);
            }
        }
    }
    Ok((set, data))
}

/// Source id of a flowsheet hypothetical's carbon number (D156 Q-G1).
const CARBON_NUMBER_GIVEN: &str = "flowsheet-hypothetical-given-d156";

/// Tc, Pc and omega of a hypothetical for the density method only: from its boiling point and SG by Kesler-Lee and
/// Lee-Kesler (Watson-K omega above Tbr 0.8, with which the density was tested; D165 changed the EOS default only),
/// whatever constants it was given or characterised with (D164). `None` when the two do not give any: the density
/// then uses its own, with a note.
fn density_constants(h: &contract::Hypothetical) -> Option<fs_thermo::DensityConstants> {
    let spec = fs_components::HypotheticalSpec {
        name: h.name.trim().to_owned(),
        nbp: Some(h.normal_boiling_point?),
        molar_mass: h.molecular_weight,
        sg: Some(h.specific_gravity?),
        ..Default::default()
    };
    let how = fs_components::Characterisation {
        critical: fs_components::PseudoMethod::LeeKesler,
        omega: fs_components::OmegaMethod::LeeKeslerWatson,
    };
    let c = fs_components::characterise(&spec, how, 0).ok()?.compound;
    Some(fs_thermo::DensityConstants {
        tc: c.tc.value,
        pc: c.pc.value,
        omega: c.omega.value,
    })
}

/// A flowsheet hypothetical as a compound: every property given, or estimated and named before this (D156 Q-G1 as amended by D190,
/// D191), the pseudo-component conventions of D150 Q-A17 and the given carbon number.
/// The ideal-gas Cp (Kesler-Lee 1976) and parachor (Pedersen Eq. 10.85) follow from the given MW, NBP, SG and omega
/// by the same functions as on the `assay` and `characterizeFluid` routes, so the compound is the route's own.
fn hypothetical_compound(
    h: &contract::Hypothetical,
    name: &str,
    index: u32,
    family: EosFamily,
) -> Result<fs_components::Compound, String> {
    // `hypothetical::complete` has filled every one of them (D191); a gap here is a fault of this engine.
    let need = |v: Option<f64>, what: &str| v.ok_or_else(|| format!("hypothetical '{}': {what} is missing", h.name));
    let nbp = need(h.normal_boiling_point, "normalBoilingPoint")?;
    let mw = need(h.molecular_weight, "molecularWeight")?;
    let sg = need(h.specific_gravity, "specificGravity")?;
    let tc = need(h.critical_temperature, "criticalTemperature")?;
    let pc = need(h.critical_pressure, "criticalPressure")?;
    let omega = need(h.acentric_factor, "acentricFactor")?;
    let vc = need(h.critical_volume, "criticalVolume")?;
    let cn = need(h.carbon_number, "carbonNumber")?;
    match h.eos_set.as_deref().map(str::trim) {
        None => {}
        Some(s) => {
            let want = match s {
                "srk" => EosFamily::Srk,
                "pr" => EosFamily::PengRobinson,
                "pr78" => EosFamily::PengRobinson78,
                o => return Err(format!("hypothetical '{}': eosSet '{o}' (srk, pr, pr78)", h.name)),
            };
            if want != family {
                return Err(format!(
                    "hypothetical '{}': its critical constants are Pedersen's {s} set, which belongs to another \
                     property package (D156 Q-G2); characterise the fluid for this package",
                    h.name
                ));
            }
        }
    }
    for (what, v) in [("criticalVolume", vc), ("carbonNumber", cn)] {
        if !(v.is_finite() && v > 0.0) {
            return Err(format!("hypothetical '{}': {what} {v} is not valid", h.name));
        }
    }
    if let Some(r) = h.density_15c
        && !(r.is_finite() && r > 0.0)
    {
        return Err(format!("hypothetical '{}': density15c {r} is not valid", h.name));
    }
    let spec = fs_components::HypotheticalSpec {
        name: name.trim().to_owned(),
        nbp: Some(nbp),
        molar_mass: Some(mw),
        sg: Some(sg),
        tc: Some(tc),
        pc: Some(pc),
        omega: Some(omega),
    };
    // Every constant is given, so the method estimates none of them; Kesler-Lee has values at every boiling point.
    let given = fs_components::Characterisation {
        critical: fs_components::PseudoMethod::LeeKesler,
        ..Default::default()
    };
    let mut c = fs_components::characterise(&spec, given, index)
        .map_err(|e| e.to_string())?
        .compound;
    c.vc = Some(fs_components::Sourced {
        value: vc,
        source: "user",
        note: "given with the flowsheet hypothetical (D156 Q-G1)",
        grade: fs_components::Grade::SingleSource,
    });
    fs_components::fluid::pseudo_conventions(
        &mut c,
        fs_components::Sourced {
            value: cn,
            source: CARBON_NUMBER_GIVEN,
            note: "given with the flowsheet hypothetical: the hydrocarbon k_ij family (D152 Q-B6, D156 Q-G1)",
            grade: fs_components::Grade::Estimated,
        },
    );
    Ok(c)
}

/// Each hypothetical's density at 15 C for the Pedersen shift, given or 1000 SG (D156 Q-G3); `None` for database
/// compounds.
pub(crate) fn flowsheet_rho15(fs: &Flowsheet, set: &ComponentSet) -> Vec<Option<f64>> {
    let key = |s: &str| s.trim().to_ascii_lowercase();
    set.iter()
        .map(|c| {
            let h = fs.hypotheticals.iter().find(|h| key(&h.name) == key(&c.name))?;
            Some(
                h.density_15c
                    .unwrap_or_else(|| h.specific_gravity.unwrap_or(0.0) * fs_components::fluid::SG_DIVISOR),
            )
        })
        .collect()
}
