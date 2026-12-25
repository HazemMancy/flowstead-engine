//! What a request with the property package "Steam Tables (IAPWS-IF97)" may ask (task M4-6, D125; owner's rulings 2026-11-18). The states
//! are those of [`fs_unitops::fluid::steam`].
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! - Pure water only; any other compound makes the solve invalid.
//! - States in Region 3 or 5 or outside IF97 are an object error naming the region; never a fallback.
//! - Enthalpy and entropy on IF97's own basis; `enthalpyBasis` other than null is invalid.
//! - Options that do not apply are ignored with one warning.

use crate::contract::{Flowsheet, MessageLevel, SimObject, SolverMessage};
use crate::message;
use fs_components::{Database, Family};
use fs_thermo::density::RHO_WATER_60F;
use fs_unitops::fluid::steam::MW;

/// Ideal-liquid molar volume of water at 60 F, m3/mol.
pub(crate) fn std_molar_volume() -> f64 {
    MW / RHO_WATER_60F
}

/// The name of water as the request spelled it, or why the package cannot take the request.
pub(crate) fn check(fs: &Flowsheet) -> Result<String, String> {
    let water = match fs.compounds.as_slice() {
        [one] => Database::builtin()
            .find(one)
            .filter(|c| c.family == Family::Water)
            .map(|_| one.clone()),
        _ => None,
    };
    let water = water.ok_or_else(|| {
        format!(
            "Steam Tables (IAPWS-IF97) is for pure water only; the flowsheet's compounds are: {}",
            fs.compounds.join(", ")
        )
    })?;
    match &fs.enthalpy_basis {
        None => Ok(water),
        Some(b) => Err(format!(
            "enthalpy basis '{b}' is not available with Steam Tables (IAPWS-IF97), which has its own (leave it \
             null)"
        )),
    }
}

/// What the package says about itself, and which options of the request it ignores.
pub(crate) fn messages(fs: &Flowsheet) -> Vec<SolverMessage> {
    let mut messages: Vec<SolverMessage> = [
        "property package: Steam Tables (IAPWS-IF97), IAPWS R7-97(2012), Regions 1, 2 and 4 (Region 3, near the \
         critical point, and Region 5, above 1073.15 K, are not available)",
        "enthalpy and entropy: the IAPWS-IF97 basis (u = 0 and s = 0 for the saturated liquid at the triple point), \
         not the formation basis of the cubic packages",
        "molar mass of water: 18.015268 kg/kmol (IAPWS)",
        "pressure with enthalpy or entropy: the IAPWS-IF97 backward equation, then Newton on the basic equation",
    ]
    .into_iter()
    .map(|t| message(MessageLevel::Info, t, None))
    .collect();
    let ignored: Vec<&str> = [
        ("waterHandling", fs.water_handling.is_some()),
        ("waterDew", fs.water_dew.is_some()),
        ("waterContentBasis", fs.water_content_basis.is_some()),
        ("liquidDensity", fs.liquid_density.is_some()),
        ("volumeShift", fs.volume_shift.is_some()),
        ("interactionParameters", !fs.interaction_parameters.is_empty()),
        ("hypotheticals", !fs.hypotheticals.is_empty()),
        ("transport", fs.transport.is_some()),
        ("vapourViscosity", fs.vapour_viscosity.is_some()),
    ]
    .into_iter()
    .filter_map(|(k, set)| set.then_some(k))
    .collect();
    if !ignored.is_empty() {
        messages.push(message(
            MessageLevel::Warning,
            format!("ignored with Steam Tables (IAPWS-IF97): {}", ignored.join(", ")),
            None,
        ));
    }
    messages
}

/// The composition must be water alone.
pub(crate) fn check_composition(water: &str, o: &SimObject) -> Result<(), String> {
    for (name, x) in &o.composition {
        if !name.eq_ignore_ascii_case(water) {
            return Err(format!("composition: '{name}' is not a compound of this flowsheet"));
        }
        if !(x.is_finite() && *x > 0.0) {
            return Err(format!("composition: {name} = {x} is not a positive mole fraction"));
        }
    }
    if o.composition.is_empty() {
        return Err("composition: no compound has a positive fraction".into());
    }
    Ok(())
}
