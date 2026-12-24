//! `solve` with the property package "Steam Tables (IAPWS-IF97)" (task M4-6, D125; owner's rulings 2026-11-18):
//! pure water by IAPWS-IF97 Regions 1, 2 and 4 (`fs_thermo::if97`).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! - Pure water only; any other compound makes the solve invalid.
//! - States in Region 3 or 5 or outside IF97 are an object error naming the region; never a fallback.
//! - Enthalpy and entropy on IF97's own basis (u = s = 0 for the saturated liquid at the triple point);
//!   `enthalpyBasis` other than null is invalid.
//! - Molar mass 18.015268 kg/kmol (IAPWS, consistent with R = 0.461526 kJ/(kg K)).
//! - Feeds by (p, h) or (p, s) and valve outlets: the backward equation, then Newton on the basic equation.
//! - The liquid is `liquid2` (D106), the vapour `vapour`; options that do not apply are ignored with one warning.

use super::{
    ENGINE_VERSION, NO_FLOW, RHO_WATER_60F, invalid, message, negative_flow, not_solved, object_error, object_errors,
    put_prop, reason, stream_keys,
};
use crate::contract::{
    Flowsheet, MessageLevel, ObjectResult, ObjectStatus, PhaseResult, ReasonCode, SimObject, SolveResult, SolveStatus,
    SolverMessage,
};
use fs_components::{Database, Family};
use fs_thermo::if97::{
    self, Props,
    state::{State, state_p_vf, state_ph, state_ps, state_pt, state_t_vf},
};
use fs_thermo::{Prop, ReasonCode as ThermoReason};
use std::collections::BTreeMap;

/// Molar mass of water used with IF97, kg/mol (IAPWS; owner's ruling, D125).
const MW: f64 = 18.015_268e-3;

/// A solved stream as a valve downstream needs it.
struct Solved {
    t: f64,
    p: f64,
    h: f64,
    flow: Option<f64>,
}

pub(crate) fn solve(fs: &Flowsheet) -> SolveResult {
    // Pure water only.
    let water = match fs.compounds.as_slice() {
        [one] => Database::builtin()
            .find(one)
            .filter(|c| c.family == Family::Water)
            .map(|_| one.clone()),
        _ => None,
    };
    let Some(water) = water else {
        return invalid(
            Vec::new(),
            format!(
                "Steam Tables (IAPWS-IF97) is for pure water only; the flowsheet's compounds are: {}",
                fs.compounds.join(", ")
            ),
        );
    };
    if let Some(b) = &fs.enthalpy_basis {
        return invalid(
            Vec::new(),
            format!(
                "enthalpy basis '{b}' is not available with Steam Tables (IAPWS-IF97), which has its own (leave it \
                 null)"
            ),
        );
    }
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
    messages.extend(crate::contract::unread::messages(fs));
    let fed: std::collections::BTreeSet<&str> = fs.connections.iter().map(|c| c.to_object.as_str()).collect();
    let mut objects = BTreeMap::new();
    let mut solved: BTreeMap<String, Solved> = BTreeMap::new();
    for o in &fs.objects {
        if o.kind == "material_stream" && !fed.contains(o.id.as_str()) {
            let (r, st) = feed_stream(&water, o, &mut messages);
            if let Some(st) = st {
                solved.insert(o.id.clone(), st);
            }
            objects.insert(o.id.clone(), r);
        }
    }
    // Valves in sequence, as with the cubic packages (D71).
    for _ in 0..fs.objects.len() {
        let mut progress = false;
        for o in &fs.objects {
            if o.kind != "valve" || objects.contains_key(&o.id) {
                continue;
            }
            let inlet = fs
                .connections
                .iter()
                .find(|c| c.to_object == o.id)
                .map(|c| c.from_object.as_str());
            let Some(feed) = inlet.and_then(|i| solved.get(i)) else {
                continue;
            };
            let outlet = fs
                .connections
                .iter()
                .find(|c| c.from_object == o.id)
                .map(|c| c.to_object.clone());
            let (r, out) = valve(&water, o, feed);
            if let (Some(id), Some((sr, st))) = (outlet, out) {
                objects.insert(id.clone(), sr);
                solved.insert(id, st);
            }
            objects.insert(o.id.clone(), r);
            progress = true;
        }
        if !progress {
            break;
        }
    }
    for o in &fs.objects {
        if objects.contains_key(&o.id) {
            continue;
        }
        let r = match o.kind.as_str() {
            "material_stream" => not_solved(
                "calculated by the unit upstream of it; that unit is not solved by this build yet (milestone 6)",
            ),
            "valve" => not_solved("the valve's inlet stream is not solved"),
            k => not_solved(&format!("'{k}' is not solved by this build yet (milestone 6)")),
        };
        objects.insert(o.id.clone(), r);
    }
    let ids: std::collections::BTreeSet<&str> = solved.keys().map(String::as_str).collect();
    let asked = stream_keys::requested(fs, &ids, &mut messages);
    for (id, st) in &solved {
        if let Some(r) = objects.get_mut(id) {
            if asked.as_ref().is_none_or(|a| a.contains(id)) {
                stream_keys::put_saturation_if97(st.t, st.p, r);
            } else {
                stream_keys::not_requested(&mut r.reasons);
            }
        }
    }
    object_errors(fs, &objects, &mut messages);
    let all = objects.values().all(|r| r.status == ObjectStatus::Solved);
    SolveResult {
        status: if all {
            SolveStatus::Converged
        } else {
            SolveStatus::Failed
        },
        elapsed_ms: 0,
        iterations: None,
        engine_version: ENGINE_VERSION.into(),
        dwsim_version: String::new(),
        messages,
        objects,
    }
}

/// The feed's state from two of its specifications, in the precedence of the cubic packages (D73).
fn feed_state(o: &SimObject, messages: &mut Vec<SolverMessage>) -> Result<State, String> {
    let spec = |k: &str| o.specs.get(k).map(|s| s.si);
    let (t, p, vf, h, s) = (
        spec("temperature"),
        spec("pressure"),
        spec("vapourFraction"),
        spec("massEnthalpy"),
        spec("massEntropy"),
    );
    let (used, r): (&[&str], _) = match (t, p, vf, h, s) {
        (Some(t), Some(p), ..) => (&["temperature", "pressure"], state_pt(t, p)),
        (_, Some(p), Some(vf), ..) => (&["pressure", "vapourFraction"], state_p_vf(p, vf)),
        (Some(t), None, Some(vf), ..) => (&["temperature", "vapourFraction"], state_t_vf(t, vf)),
        (_, Some(p), None, Some(h), _) => (&["pressure", "massEnthalpy"], state_ph(p, h)),
        (_, Some(p), None, None, Some(s)) => (&["pressure", "massEntropy"], state_ps(p, s)),
        _ => {
            let given: Vec<&str> = o.specs.keys().map(String::as_str).collect();
            return Err(format!(
                "a feed stream needs temperature and pressure, pressure or temperature with vapourFraction, or \
                 pressure with massEnthalpy or massEntropy; given: {}",
                given.join(", ")
            ));
        }
    };
    for k in [
        "temperature",
        "pressure",
        "vapourFraction",
        "massEnthalpy",
        "massEntropy",
    ] {
        if !used.contains(&k) && o.specs.contains_key(k) {
            messages.push(message(
                MessageLevel::Warning,
                format!("{k} is ignored: {} already fix the stream", used.join(" and ")),
                Some(&o.id),
            ));
        }
    }
    r.map_err(|e| format!("IAPWS-IF97: {e}"))
}

/// The composition must be water alone.
fn check_composition(water: &str, o: &SimObject) -> Result<(), String> {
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

fn feed_stream(water: &str, o: &SimObject, messages: &mut Vec<SolverMessage>) -> (ObjectResult, Option<Solved>) {
    if let Some(e) = negative_flow(o) {
        return (object_error(e), None);
    }
    if let Err(e) = check_composition(water, o) {
        return (object_error(e), None);
    }
    let st = match feed_state(o, messages) {
        Ok(s) => s,
        Err(e) => return (object_error(e), None),
    };
    let spec = |k: &str| o.specs.get(k).map(|s| s.si);
    let flow = match (spec("molarFlow"), spec("massFlow")) {
        (Some(n), None) => Some(n),
        (None, Some(m)) => Some(m / MW),
        (Some(n), Some(_)) => {
            messages.push(message(
                MessageLevel::Warning,
                "massFlow is ignored: molarFlow already fixes the flow",
                Some(&o.id),
            ));
            Some(n)
        }
        (None, None) => None,
    };
    (
        stream_result(water, &st, flow),
        Some(Solved {
            t: st.t,
            p: st.p,
            h: st.h(),
            flow,
        }),
    )
}

/// An isenthalpic valve (D71) with IF97: the outlet by (p, h) at the outlet pressure.
fn valve(water: &str, o: &SimObject, feed: &Solved) -> (ObjectResult, Option<(ObjectResult, Solved)>) {
    let spec = |k: &str| o.specs.get(k).map(|s| s.si);
    let p_out = match (spec("outletPressure"), spec("pressureDrop")) {
        (Some(p), _) => p,
        (None, Some(dp)) => feed.p - dp,
        (None, None) => {
            return (
                object_error("the valve needs outletPressure or pressureDrop".into()),
                None,
            );
        }
    };
    if !(p_out.is_finite() && p_out > 0.0 && p_out <= feed.p) {
        return (
            object_error(format!(
                "outlet pressure {p_out} Pa is not between 0 and the inlet's {} Pa",
                feed.p
            )),
            None,
        );
    }
    let st = match state_ph(p_out, feed.h) {
        Ok(s) => s,
        Err(e) => return (object_error(format!("IAPWS-IF97: {e}")), None),
    };
    let mut props = BTreeMap::new();
    props.insert("outletPressure".into(), p_out);
    props.insert("pressureDrop".into(), feed.p - p_out);
    let vr = ObjectResult {
        properties: props,
        ..ObjectResult::new(ObjectStatus::Solved)
    };
    let out = stream_result(water, &st, feed.flow);
    let solved = Solved {
        t: st.t,
        p: p_out,
        h: st.h(),
        flow: feed.flow,
    };
    (vr, Some((out, solved)))
}

/// Z = p v / (R T) of the vapour; not applicable to the liquid (as the cubic packages report it).
fn z_of(p: &Props, vapour: bool) -> Prop<f64> {
    if vapour {
        Prop::Value(p.p * p.v / (if97::R * p.t))
    } else {
        Prop::NotApplicable {
            code: ThermoReason::ZVapourOnly,
        }
    }
}

fn flows(
    props: &mut BTreeMap<String, f64>,
    reasons: &mut BTreeMap<String, crate::contract::Reason>,
    n: Option<f64>,
    v: f64,
) {
    match n {
        Some(n) => {
            props.insert("molarFlow".into(), n);
            props.insert("massFlow".into(), n * MW);
            props.insert("volumeFlow".into(), n * MW * v);
        }
        None => {
            for k in ["molarFlow", "massFlow", "volumeFlow"] {
                reasons.insert(k.into(), reason(ReasonCode::NotSpecified, NO_FLOW));
            }
        }
    }
}

/// The contract's keys of a stream, as the cubic packages write them (SI; J/kg, J/(kg K), kg/m3, kg/kmol).
fn stream_result(water: &str, st: &State, flow: Option<f64>) -> ObjectResult {
    let comp: BTreeMap<String, f64> = [(water.to_string(), 1.0)].into_iter().collect();
    let mut props = BTreeMap::new();
    let mut reasons = BTreeMap::new();
    props.insert("temperature".into(), st.t);
    props.insert("pressure".into(), st.p);
    props.insert("vapourFraction".into(), st.vf);
    props.insert("massEnthalpy".into(), st.h());
    {
        let (mut p2, mut r2) = (BTreeMap::new(), BTreeMap::new());
        flows(&mut p2, &mut r2, flow, st.v());
        for k in ["molarFlow", "massFlow"] {
            if let Some(v) = p2.get(k) {
                props.insert(k.into(), *v);
            }
            if let Some(r) = r2.remove(k) {
                reasons.insert(k.into(), r);
            }
        }
    }
    let present: Vec<(&Props, bool, f64)> = [
        st.liquid.as_ref().map(|p| (p, false, 1.0 - st.vf)),
        st.vapour.as_ref().map(|p| (p, true, st.vf)),
    ]
    .into_iter()
    .flatten()
    .collect();
    let mut phases = BTreeMap::new();
    let mut op = PhaseResult {
        composition: comp.clone(),
        ..PhaseResult::default()
    };
    op.properties.insert("temperature".into(), st.t);
    op.properties.insert("pressure".into(), st.p);
    op.properties.insert("phaseMoleFraction".into(), 1.0);
    op.properties.insert("massEnthalpy".into(), st.h());
    op.properties.insert("massEntropy".into(), st.s());
    // The mole-weighted phase cp, as THERMO-DESIGN 4.1 for the cubic packages.
    let cp: f64 = present.iter().map(|(p, _, f)| f * p.cp).sum();
    op.properties.insert("massHeatCapacity".into(), cp);
    op.properties.insert("density".into(), 1.0 / st.v());
    op.properties.insert("molecularWeight".into(), MW * 1e3);
    flows(&mut op.properties, &mut op.reasons, flow, st.v());
    op.properties.insert("molarEnthalpy".into(), st.h() * MW);
    let std_volume = [Ok(MW / RHO_WATER_60F)];
    stream_keys::put_std_volume(&mut op.properties, &mut op.reasons, &std_volume, flow, &[1.0]);
    stream_keys::overall_single_phase(&mut op.reasons);
    let z = match present[..] {
        [(p, vapour, _)] => z_of(p, vapour),
        _ => Prop::NotApplicable {
            code: ThermoReason::SinglePhaseProperty,
        },
    };
    put_prop(&mut op.properties, &mut op.reasons, "compressibilityFactor", &z);
    crate::transport_reasons(
        &mut op.properties,
        &mut op.reasons,
        &Default::default(),
        crate::TransportPhase::Overall,
        None,
        &mut Vec::new(),
    );
    phases.insert("overall".to_string(), op);
    for (p, vapour, fraction) in present {
        let mut pr = PhaseResult {
            composition: comp.clone(),
            ..PhaseResult::default()
        };
        pr.properties.insert("phaseMoleFraction".into(), fraction);
        pr.properties.insert("massEnthalpy".into(), p.h);
        pr.properties.insert("massEntropy".into(), p.s);
        pr.properties.insert("massHeatCapacity".into(), p.cp);
        pr.properties.insert("density".into(), p.density());
        pr.properties.insert("molecularWeight".into(), MW * 1e3);
        flows(&mut pr.properties, &mut pr.reasons, flow.map(|n| n * fraction), p.v);
        pr.properties.insert("molarEnthalpy".into(), p.h * MW);
        stream_keys::put_std_volume(
            &mut pr.properties,
            &mut pr.reasons,
            &std_volume,
            flow.map(|n| n * fraction),
            &[1.0],
        );
        stream_keys::put_cv(&mut pr.properties, &mut pr.reasons, p.cp, p.cv, None);
        put_prop(
            &mut pr.properties,
            &mut pr.reasons,
            "compressibilityFactor",
            &z_of(p, vapour),
        );
        crate::transport_reasons(
            &mut pr.properties,
            &mut pr.reasons,
            &Default::default(),
            if vapour {
                crate::TransportPhase::Vapour
            } else {
                crate::TransportPhase::Aqueous
            },
            None,
            // No state is passed, so no value and no warning arise here; M5-4 routes its own (D143 Q8, Q9).
            &mut Vec::new(),
        );
        // Water by IAPWS (task M5-4, D145): R12-08 viscosity with this phase's IF97 density (industrial use,
        // section 3), both phases; the liquid's surface tension by R1-76(2014) at T.
        crate::put_water(
            &mut pr.properties,
            &mut pr.reasons,
            "viscosity",
            fs_transport::water_iapws::viscosity_checked(st.t, p.density()),
            "",
        );
        // IAPWS 2011 thermal conductivity, industrial form, with this phase's IF97 state (task M5-3, D146).
        crate::put_water(
            &mut pr.properties,
            &mut pr.reasons,
            "thermalConductivity",
            fs_transport::water_iapws::conductivity_checked(p),
            "",
        );
        if !vapour {
            crate::put_water(
                &mut pr.properties,
                &mut pr.reasons,
                "surfaceTension",
                fs_transport::water_iapws::surface_tension(st.t),
                "",
            );
        }
        stream_keys::put_kinematic(&mut pr.properties, &mut pr.reasons);
        // D106: the aqueous liquid is always liquid2.
        phases.insert(if vapour { "vapour" } else { "liquid2" }.to_string(), pr);
    }
    ObjectResult {
        properties: props,
        phases: Some(phases),
        reasons,
        ..ObjectResult::new(ObjectStatus::Solved)
    }
}
