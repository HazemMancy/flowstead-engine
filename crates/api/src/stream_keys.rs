//! The stream keys of docs/M6-DESIGN.md 7.1 (D191) that are made of values the stream already reports: Cv, Cp/Cv, kinematic viscosity,
//! standard liquid volume; and which streams are asked for their bubble and dew points.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Every key has a number or a reason (D20). The bubble and dew points themselves are the fluid's ([`fs_unitops::fluid::saturation`]).

use crate::contract::{Flowsheet, MessageLevel, Reason, ReasonCode, SolverMessage};
use crate::message;
use crate::results::{NO_FLOW, SINGLE_PHASE, reason};
use fs_components::ComponentSet;
use fs_thermo::density::ideal_liquid_density_60f;
use fs_unitops::fluid::saturation::SATURATION;
use std::collections::{BTreeMap, BTreeSet};

type Numbers = BTreeMap<String, f64>;
type Reasons = BTreeMap<String, Reason>;

/// Ideal-liquid molar volume at 60 F of each compound, m3/mol; its name where the engine has no density for it.
pub(crate) fn std_molar_volumes(set: &ComponentSet) -> Vec<Result<f64, String>> {
    set.iter()
        .map(|c| match ideal_liquid_density_60f(c) {
            Some((rho, _)) => Ok(c.molar_mass.value / rho),
            None => Err(c.name.to_string()),
        })
        .collect()
}

/// `stdLiquidVolumeFlow` of `n` mol/s of composition `x`: `n sum x_i M_i / rho_i`, m3/s.
pub(crate) fn put_std_volume(
    props: &mut Numbers,
    reasons: &mut Reasons,
    volumes: &[Result<f64, String>],
    n: Option<f64>,
    x: &[f64],
) {
    const KEY: &str = "stdLiquidVolumeFlow";
    let Some(n) = n else {
        reasons.insert(KEY.into(), reason(ReasonCode::NotSpecified, NO_FLOW));
        return;
    };
    let mut v = 0.0;
    for (vi, &xi) in volumes.iter().zip(x) {
        if xi > 0.0 {
            match vi {
                Ok(vi) => v += xi * vi,
                Err(name) => {
                    reasons.insert(
                        KEY.into(),
                        reason(
                            ReasonCode::MissingData,
                            &format!("not calculated: {name} has no liquid density at 60 F"),
                        ),
                    );
                    return;
                }
            }
        }
    }
    props.insert(KEY.into(), n * v);
}

/// `massHeatCapacityCv` and `heatCapacityRatio` of a phase, J/(kg K) and -; `missing`: why the heat capacities are not calculated (D81).
pub(crate) fn put_cv(props: &mut Numbers, reasons: &mut Reasons, cp: f64, cv: f64, missing: Option<&str>) {
    for (key, v) in [("massHeatCapacityCv", cv), ("heatCapacityRatio", cp / cv)] {
        match missing {
            Some(why) => {
                reasons.insert(
                    key.into(),
                    reason(ReasonCode::MissingData, &format!("not calculated: {why}")),
                );
            }
            None if v.is_finite() && cv > 0.0 => {
                props.insert(key.into(), v);
            }
            None => {
                reasons.insert(
                    key.into(),
                    reason(ReasonCode::NotFinite, "not a finite number at this state"),
                );
            }
        }
    }
}

/// `kinematicViscosity` of a phase, m2/s, once its `viscosity` and `density` are written: their ratio, or the reason of the viscosity.
pub(crate) fn put_kinematic(props: &mut Numbers, reasons: &mut Reasons) {
    const KEY: &str = "kinematicViscosity";
    match (props.get("viscosity"), props.get("density")) {
        (Some(mu), Some(rho)) => {
            let nu = mu / rho;
            props.insert(KEY.into(), nu);
        }
        _ => {
            if let Some(r) = reasons.get("viscosity").cloned() {
                reasons.insert(KEY.into(), r);
            }
        }
    }
}

/// The keys that belong to one phase, as reasons of the overall stream.
pub(crate) fn overall_single_phase(reasons: &mut Reasons) {
    for k in ["massHeatCapacityCv", "heatCapacityRatio", "kinematicViscosity"] {
        reasons.insert(k.into(), reason(ReasonCode::SinglePhaseProperty, SINGLE_PHASE));
    }
}

/// Which streams `saturationFor` asks for, and a warning for each id that is none (D191).
pub(crate) fn requested(
    fs: &Flowsheet,
    solved: &BTreeSet<&str>,
    messages: &mut Vec<SolverMessage>,
) -> Option<BTreeSet<String>> {
    let list = fs.saturation_for.as_ref()?;
    for id in list {
        if !solved.contains(id.as_str()) {
            messages.push(message(
                MessageLevel::Warning,
                format!("saturationFor: '{id}' is not a solved material stream"),
                None,
            ));
        }
    }
    Some(list.iter().cloned().collect())
}

/// The four keys as `notRequested`.
pub(crate) fn not_requested(reasons: &mut Reasons) {
    for k in SATURATION {
        reasons.insert(
            k.into(),
            reason(
                ReasonCode::NotRequested,
                "not asked for: the stream is not in the request's saturationFor",
            ),
        );
    }
}
