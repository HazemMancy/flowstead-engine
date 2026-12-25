//! From the solution to the contract's result: every stream, unit, reason and message (docs/M6-DESIGN.md 3.1, 4.4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! One writer for every package. Values are SI: K, Pa, mol/s, kg/s, m3/s, J/kg, J/(kg K), kg/m3; molar masses in kg/kmol.

use crate::build::{Model, Package, ReadFeed};
use crate::contract::{
    self, Flowsheet, MessageLevel, ObjectResult, ObjectStatus, PhaseResult, Reason, ReasonCode, SolveResult,
    SolveStatus, SolverMessage,
};
use crate::{ENGINE_VERSION, message, stream_keys};
use fs_flash::WaterHandling;
use fs_solver::{Relief, Solution, UnitOutcome};
use fs_thermo::Prop;
use fs_unitops::fluid::{AmountBasis, FluidPhase, FluidState, Needed, StreamTransport, saturation};
use fs_unitops::notice::{self, Notice, NoticeCode, Severity};
use fs_unitops::registry;
use fs_unitops::stream::{Flow, StreamState};
use fs_unitops::unit::{ObjectKind, UnitError};
use std::collections::{BTreeMap, BTreeSet};

type Numbers = BTreeMap<String, f64>;
type Reasons = BTreeMap<String, Reason>;

pub(crate) const NO_FLOW: &str = "the stream has no molarFlow or massFlow specification";
pub(crate) const SINGLE_PHASE: &str = "a single-phase property; ask the phase, not the overall stream";
/// The reason text of the free-water aqueous phase's dissolved gas (owner's ruling, D105).
const FREE_WATER_REASON: &str = "dissolved gas not calculated: free-water mode";
const RELIEF: &str = "relief is a separate calculation (milestone 8)";

/// Units that need an energy balance (D81 ruling B): fed by a stream without an enthalpy, they fail with the reason also before they are
/// built.
const ENERGY_UNITS: &[ObjectKind] = &[
    ObjectKind::Heater,
    ObjectKind::Cooler,
    ObjectKind::HeatExchanger,
    ObjectKind::Mixer,
];

pub(crate) fn reason(code: ReasonCode, text: &str) -> Reason {
    Reason {
        code,
        text: text.into(),
    }
}

fn reason_of(r: &notice::Reason) -> Reason {
    use notice::ReasonCode as U;
    let code = match r.code {
        U::ZVapourOnly => ReasonCode::ZVapourOnly,
        U::SinglePhaseProperty => ReasonCode::SinglePhaseProperty,
        U::NotFinite => ReasonCode::NotFinite,
        U::NotImplemented => ReasonCode::NotImplemented,
        U::MissingData => ReasonCode::MissingData,
        U::FreeWater => ReasonCode::FreeWater,
        U::NoWater => ReasonCode::NoWater,
        U::WaterDewFailed => ReasonCode::WaterDewFailed,
        U::NotApplicable => ReasonCode::NotApplicable,
        U::OutOfRange => ReasonCode::OutOfRange,
        U::NoFlow => ReasonCode::NoFlow,
        U::NotSpecified => ReasonCode::NotSpecified,
        U::NotRequested => ReasonCode::NotRequested,
        U::NotConverged => ReasonCode::NotConverged,
    };
    reason(code, &r.text)
}

fn level(s: Severity) -> MessageLevel {
    match s {
        Severity::Error => MessageLevel::Error,
        Severity::Warning => MessageLevel::Warning,
        Severity::Info => MessageLevel::Info,
    }
}

/// A notice as a message on an object.
fn told(n: &Notice, id: &str) -> SolverMessage {
    message(level(n.severity), n.line(), Some(id))
}

/// The density warnings and those of the glycols (D164, D167, D173, D180) come with the stream's transport warnings, after its other notes.
fn comes_late(n: &Notice) -> bool {
    matches!(n.code, NoticeCode::Density | NoticeCode::Glycol)
}

fn put(props: &mut Numbers, reasons: &mut Reasons, key: &str, v: Result<f64, &notice::Reason>) {
    match v {
        Ok(v) => {
            props.insert(key.into(), v);
        }
        Err(r) => {
            reasons.insert(key.into(), reason_of(r));
        }
    }
}

fn put_prop(props: &mut Numbers, reasons: &mut Reasons, key: &str, v: &Prop<f64>) {
    match v {
        Prop::Value(x) => {
            props.insert(key.into(), *x);
        }
        Prop::NotApplicable { code } | Prop::NotCalculated { code, .. } => {
            let (c, t) = match code {
                fs_thermo::ReasonCode::ZVapourOnly => {
                    (ReasonCode::ZVapourOnly, "Z is reported for a vapour phase only")
                }
                fs_thermo::ReasonCode::SinglePhaseProperty => (
                    ReasonCode::SinglePhaseProperty,
                    "a single-phase property; the stream has more than one phase",
                ),
                fs_thermo::ReasonCode::NotFinite => (ReasonCode::NotFinite, "not a finite number at this state"),
            };
            reasons.insert(key.into(), reason(c, t));
        }
    }
}

fn dew_point(d: &fs_flash::WaterDew) -> contract::WaterDewPoint {
    contract::WaterDewPoint {
        basis: dew_basis(d.basis),
        temperature: d.t,
        pressure: d.p,
        notes: d.notes.clone(),
    }
}

fn dew_basis(b: fs_flash::DewBasis) -> contract::DewBasis {
    match b {
        fs_flash::DewBasis::Liquid => contract::DewBasis::Liquid,
        fs_flash::DewBasis::Ice => contract::DewBasis::Ice,
    }
}

fn standard_reference(r: fs_flash::StandardReference) -> contract::StandardReference {
    contract::StandardReference {
        name: r.name.into(),
        temperature: r.t,
        pressure: r.p,
    }
}

fn content(c: &fs_flash::WaterContent) -> contract::WaterContent {
    contract::WaterContent {
        basis: dew_basis(c.basis),
        mole_fraction: c.y,
        content_basis: match c.content_basis {
            fs_flash::ContentBasis::WetGas => contract::ContentBasis::WetGas,
            fs_flash::ContentBasis::DryGas => contract::ContentBasis::DryGas,
        },
        mg_per_sm3: c.mg_per_sm3,
        mg_reference: standard_reference(c.mg_reference),
        lb_per_mmscf: c.lb_per_mmscf,
        lb_reference: standard_reference(c.lb_reference),
        mg_per_nm3: c.mg_per_nm3,
        nm_reference: standard_reference(c.nm_reference),
        notes: c.notes.clone(),
    }
}

/// The `waterDew` block of a solved stream (D113). A refusal or a root not found is the reason `waterDewFailed` with the engine's text,
/// and a warning.
fn water_dew_block(
    d: &fs_unitops::fluid::eos::StreamWaterDew,
    id: &str,
    messages: &mut Vec<SolverMessage>,
) -> contract::WaterDewBlock {
    let mut b = contract::WaterDewBlock::default();
    let mut absent = |b: &mut contract::WaterDewBlock, key: &str, r: &notice::Reason| {
        if r.code == notice::ReasonCode::WaterDewFailed {
            messages.push(message(MessageLevel::Warning, format!("{key}: {}", r.text), Some(id)));
        }
        b.reasons.insert(key.into(), reason_of(r));
    };
    match &d.dew {
        Ok(r) => {
            b.dew_point = Some(dew_point(&r.dew));
            b.frost_point = r.frost.as_ref().map(dew_point);
        }
        Err(r) => absent(&mut b, "dewPoint", r),
    }
    match &d.dew_pressure {
        Ok(r) => {
            b.dew_pressure = Some(dew_point(&r.dew));
            b.frost_pressure = r.frost.as_ref().map(dew_point);
        }
        Err(r) => absent(&mut b, "dewPressure", r),
    }
    match &d.content {
        Ok(r) => {
            b.content = Some(content(&r.liquid));
            b.ice_content = r.ice.as_ref().map(content);
        }
        Err(r) => absent(&mut b, "content", r),
    }
    b
}

/// Writes one state of one fluid.
struct Writer<'a> {
    model: &'a Model,
    state: &'a FluidState,
    basis: AmountBasis,
}

impl Writer<'_> {
    /// A value per unit of amount, per kilogram.
    fn per_mass(&self, v: f64, molar_mass: f64) -> f64 {
        match self.basis {
            AmountBasis::Mole => v / molar_mass,
            AmountBasis::Mass => v,
        }
    }

    /// The same, per mole.
    fn per_mole(&self, v: f64, molar_mass: f64) -> f64 {
        match self.basis {
            AmountBasis::Mole => v,
            AmountBasis::Mass => v * molar_mass,
        }
    }

    /// An energy value; why there is none (D81 ruling B) is a reason, never 0 or an empty value.
    fn energy(&self, props: &mut Numbers, reasons: &mut Reasons, key: &str, v: Result<f64, &notice::Reason>) {
        match v {
            Ok(v) => {
                props.insert(key.into(), v);
            }
            Err(why) => {
                let mut r = reason_of(why);
                r.text = format!("not calculated: {}", r.text);
                reasons.insert(key.into(), r);
            }
        }
    }

    /// Of a phase of molar flow `n`, molar mass `m` and volume `v` per unit of amount.
    fn flows(&self, props: &mut Numbers, reasons: &mut Reasons, n: Option<f64>, m: f64, v: f64) {
        match n {
            Some(n) => {
                props.insert("molarFlow".into(), n);
                props.insert("massFlow".into(), n * m);
                let volume = match self.basis {
                    AmountBasis::Mole => n * v,
                    AmountBasis::Mass => n * m * v,
                };
                props.insert("volumeFlow".into(), volume);
            }
            None => {
                for k in ["molarFlow", "massFlow", "volumeFlow"] {
                    reasons.insert(k.into(), reason(ReasonCode::NotSpecified, NO_FLOW));
                }
            }
        }
    }

    fn composition(&self, x: &[f64]) -> Numbers {
        let fluid = self.model.fluid();
        x.iter()
            .enumerate()
            .map(|(i, x)| (fluid.component(i).to_string(), *x))
            .collect()
    }

    fn overall(&self, n: Option<f64>) -> PhaseResult {
        let s = self.state;
        let m = s.molar_mass;
        let mut pr = PhaseResult {
            composition: self.composition(&s.z),
            ..PhaseResult::default()
        };
        let (p, r) = (&mut pr.properties, &mut pr.reasons);
        p.insert("temperature".into(), s.t);
        p.insert("pressure".into(), s.p);
        p.insert("phaseMoleFraction".into(), 1.0);
        self.energy(p, r, "massEnthalpy", s.h.as_ref().map(|v| self.per_mass(*v, m)));
        self.energy(p, r, "massEntropy", s.s.as_ref().map(|v| self.per_mass(*v, m)));
        // The mole-weighted phase Cp (THERMO-DESIGN 4.1), per kg.
        self.energy(p, r, "massHeatCapacity", s.cp.as_ref().map(|v| self.per_mass(*v, m)));
        p.insert("density".into(), s.density);
        p.insert("molecularWeight".into(), m * 1e3);
        self.flows(p, r, n, m, s.v);
        self.energy(p, r, "molarEnthalpy", s.h.as_ref().map(|h| self.per_mole(*h, m)));
        stream_keys::put_std_volume(p, r, &self.model.std_volumes, n, &s.z);
        stream_keys::overall_single_phase(r);
        put_prop(p, r, "compressibilityFactor", &s.compressibility);
        for k in ["viscosity", "thermalConductivity", "surfaceTension"] {
            r.insert(k.into(), reason(ReasonCode::SinglePhaseProperty, SINGLE_PHASE));
        }
        pr
    }

    fn phase(&self, k: usize, ph: &FluidPhase, n: Option<f64>, transport: &StreamTransport) -> PhaseResult {
        let s = self.state;
        let q = &ph.data;
        let m = q.molar_mass();
        let mut pr = PhaseResult {
            composition: self.composition(&ph.x),
            ..PhaseResult::default()
        };
        if s.free_water == Some(k)
            && let Package::Eos(f) = &self.model.package
        {
            let water: Vec<&str> = f.water_components().map(|i| self.model.fluid().component(i)).collect();
            pr.composition.retain(|name, _| water.contains(&name.as_str()));
            pr.reasons
                .insert("composition".into(), reason(ReasonCode::FreeWater, FREE_WATER_REASON));
        }
        let missing = s.h.as_ref().err();
        let n = n.map(|n| n * ph.fraction);
        let (p, r) = (&mut pr.properties, &mut pr.reasons);
        p.insert("phaseMoleFraction".into(), ph.fraction);
        let or_missing = |v: f64| missing.map_or(Ok(v), Err);
        self.energy(p, r, "massEnthalpy", or_missing(self.per_mass(q.h(), m)));
        self.energy(p, r, "massEntropy", or_missing(self.per_mass(q.s(), m)));
        self.energy(p, r, "massHeatCapacity", or_missing(self.per_mass(q.cp(), m)));
        p.insert("density".into(), q.density());
        p.insert("molecularWeight".into(), m * 1e3);
        self.flows(p, r, n, m, q.v());
        self.energy(p, r, "molarEnthalpy", or_missing(self.per_mole(q.h(), m)));
        stream_keys::put_std_volume(p, r, &self.model.std_volumes, n, &ph.x);
        stream_keys::put_cv(
            p,
            r,
            self.per_mass(q.cp(), m),
            self.per_mass(q.cv(), m),
            missing.map(|r| r.text.as_str()),
        );
        put_prop(p, r, "compressibilityFactor", &q.compressibility(ph.key));
        let t = &transport.phases[k];
        if let Some(v) = &t.viscosity {
            put(p, r, "viscosity", v.value());
        }
        put(p, r, "thermalConductivity", t.conductivity.value());
        put(p, r, "surfaceTension", Needed::value(&t.surface_tension));
        stream_keys::put_kinematic(p, r);
        pr
    }
}

fn transport(model: &Model, s: &FluidState) -> StreamTransport {
    match &model.package {
        Package::Eos(f) => f.transport(s),
        Package::Steam(f) => f.transport(s),
    }
}

/// The contract's keys of a stream, and the messages of its transport properties.
fn stream_result(model: &Model, state: &FluidState, flow: Option<Flow>) -> (ObjectResult, Vec<Notice>) {
    let w = Writer {
        model,
        state,
        basis: model.fluid().basis(),
    };
    let n = flow.map(|f| f.molar);
    let t = transport(model, state);
    let mut phases = BTreeMap::new();
    let overall = w.overall(n);
    let mut result = ObjectResult::new(ObjectStatus::Solved);
    for k in ["temperature", "pressure", "massEnthalpy", "molarFlow", "massFlow"] {
        if let Some(v) = overall.properties.get(k) {
            result.properties.insert(k.into(), *v);
        }
        if let Some(r) = overall.reasons.get(k) {
            result.reasons.insert(k.into(), r.clone());
        }
    }
    result.properties.insert("vapourFraction".into(), state.vapour_fraction);
    phases.insert("overall".to_string(), overall);
    for (k, ph) in state.phases.iter().enumerate() {
        phases.insert(ph.key.name().to_string(), w.phase(k, ph, n, &t));
    }
    result.phases = Some(phases);
    (result, t.notices)
}

/// A stream without a flow and without a state (docs/M6-DESIGN.md 5.5): temperature, pressure and zero flow; every other key says why it is
/// absent.
fn empty_stream(t: f64, p: f64) -> ObjectResult {
    let mut r = ObjectResult::new(ObjectStatus::Solved);
    r.properties = [
        ("temperature", t),
        ("pressure", p),
        ("molarFlow", 0.0),
        ("massFlow", 0.0),
    ]
    .map(|(k, v)| (k.to_string(), v))
    .into();
    r.reasons = ["vapourFraction", "massEnthalpy"]
        .into_iter()
        .chain(saturation::SATURATION)
        .map(|k| (k.to_string(), reason(ReasonCode::NoFlow, "the stream has no flow")))
        .collect();
    r
}

fn not_solved(why: impl Into<String>) -> ObjectResult {
    ObjectResult {
        error: Some(why.into()),
        ..ObjectResult::new(ObjectStatus::NotSolved)
    }
}

fn object_error(why: String) -> ObjectResult {
    ObjectResult {
        error: Some(why),
        ..ObjectResult::new(ObjectStatus::Error)
    }
}

/// The result of an object the solver did not solve.
fn unsolved(fs: &Flowsheet, i: usize, solution: &Solution, relief: &[Relief]) -> ObjectResult {
    let o = &fs.objects[i];
    let kind = ObjectKind::of(&o.kind);
    if let Some(r) = relief.iter().find(|r| r.object == i) {
        return if r.in_path {
            object_error(format!(
                "a relief valve cannot stand in a flow path of the solve: {RELIEF}. Remove its outlet stream"
            ))
        } else {
            not_solved(RELIEF)
        };
    }
    if kind == ObjectKind::MaterialStream {
        return not_solved(
            "calculated by the unit upstream of it; that unit is not solved by this build yet (milestone 6)",
        );
    }
    match &solution.units[i] {
        Some(UnitOutcome::Failed(e)) if !matches!(e, UnitError::NotBuilt(_)) => return object_error(e.to_string()),
        _ => {}
    }
    if registry::module(kind).is_some_and(|m| m.built) {
        return not_solved(format!("the {}'s inlet stream is not solved", o.kind.replace('_', " ")));
    }
    if ENERGY_UNITS.contains(&kind) {
        let refused = (fs.connections.iter())
            .filter(|c| c.to_object == o.id)
            .filter_map(|c| fs.objects.iter().position(|q| q.id == c.from_object))
            .filter_map(|k| solution.streams[k].as_ref()?.state())
            .find_map(|s| s.h.as_ref().err());
        if let Some(why) = refused {
            return object_error(format!("energy balance refused: {why}"));
        }
    }
    not_solved(format!("'{}' is not solved by this build yet (milestone 6)", o.kind))
}

/// The text of every object without a result, in request order: `error` for one that failed, `warning` for one that was not calculated
/// (ruling C8, D191), `info` for a relief valve that is left out.
fn object_texts(
    fs: &Flowsheet,
    objects: &BTreeMap<String, ObjectResult>,
    left_out: &BTreeSet<&str>,
) -> Vec<SolverMessage> {
    fs.objects
        .iter()
        .filter_map(|o| {
            let r = objects.get(&o.id)?;
            let level = match r.status {
                ObjectStatus::Solved => return None,
                ObjectStatus::Error => MessageLevel::Error,
                ObjectStatus::NotSolved if left_out.contains(o.id.as_str()) => MessageLevel::Info,
                ObjectStatus::NotSolved => MessageLevel::Warning,
            };
            Some(message(level, r.error.clone()?, Some(&o.id)))
        })
        .collect()
}

/// A solved stream's result, with its messages. `feed`: what was read of it; `None` for a unit's outlet.
fn write_stream(
    model: &Model,
    id: &str,
    st: &StreamState,
    feed: Option<&ReadFeed>,
    messages: &mut Vec<SolverMessage>,
) -> ObjectResult {
    let state = match st {
        StreamState::Empty { t, p } => return empty_stream(*t, *p),
        StreamState::Flowing { state, .. } => state,
    };
    let (r, transport) = stream_result(model, state, st.flow());
    let say = |n: &Notice| told(n, id);
    match (feed, &model.package) {
        (Some(f), _) => {
            messages.extend(state.notices.iter().filter(|n| !comes_late(n)).map(say));
            messages.extend(f.after.iter().cloned());
        }
        // Known fault, kept here and recorded in D192; task M6-1C: an outlet's notes are given in free-water mode only (D114), and
        // then its density and glycol warnings a second time, as information.
        (None, Package::Eos(f)) if f.water_handling() == WaterHandling::FreeWater => {
            messages.extend((state.notices.iter()).map(|n| message(MessageLevel::Info, n.line(), Some(id))));
        }
        (None, _) => {}
    }
    messages.extend(state.notices.iter().filter(|n| comes_late(n)).map(say));
    messages.extend(transport.iter().map(say));
    r
}

/// Bubble, dew and water dew points of the solved streams, in the order of their ids.
fn saturation_points(
    fs: &Flowsheet,
    model: &Model,
    solved: &BTreeMap<&str, &StreamState>,
    objects: &mut BTreeMap<String, ObjectResult>,
    messages: &mut Vec<SolverMessage>,
) {
    if model.water_dew
        && let Package::Eos(f) = &model.package
    {
        for (&id, st) in solved {
            if let (Some(s), Some(r)) = (st.state(), objects.get_mut(id)) {
                r.water_dew = Some(water_dew_block(&f.water_dew(s), id, messages));
            }
        }
    }
    let ids: BTreeSet<&str> = solved.keys().copied().collect();
    let asked = stream_keys::requested(fs, &ids, messages);
    for (&id, st) in solved {
        let (Some(s), Some(r)) = (st.state(), objects.get_mut(id)) else {
            continue;
        };
        if asked.as_ref().is_some_and(|a| !a.contains(id)) {
            stream_keys::not_requested(&mut r.reasons);
            continue;
        }
        let (points, notices) = match &model.package {
            Package::Eos(f) => f.saturation(s),
            Package::Steam(f) => (f.saturation(s), Vec::new()),
        };
        messages.extend(notices.iter().map(|n| told(n, id)));
        for (key, v) in points {
            put(&mut r.properties, &mut r.reasons, key, v.as_ref().map(|v| *v));
        }
    }
}

/// The contract's result. `messages`: those of the request, which come first.
pub(crate) fn write(
    fs: &Flowsheet,
    model: &Model,
    feeds: &[Option<ReadFeed>],
    relief: &[Relief],
    solution: &Solution,
    mut messages: Vec<SolverMessage>,
) -> SolveResult {
    let mut objects = BTreeMap::new();
    let id = |i: usize| fs.objects[i].id.as_str();
    for (i, f) in feeds.iter().enumerate() {
        let Some(f) = f else { continue };
        messages.extend(f.before.iter().cloned());
        let failed = solution.failed_feeds.iter().find(|(k, _)| *k == i);
        let r = if let Some(why) = &f.refused {
            object_error(why.clone())
        } else if let Some((_, e)) = failed {
            messages.extend(e.notices().iter().map(|n| told(n, id(i))));
            object_error(e.to_string())
        } else if let Some(st) = &solution.streams[i] {
            write_stream(model, id(i), st, Some(f), &mut messages)
        } else {
            not_solved("not reached before the deadline")
        };
        objects.insert(id(i).to_string(), r);
    }
    for &i in &solution.outlets {
        if let Some(st) = &solution.streams[i] {
            let r = write_stream(model, id(i), st, None, &mut messages);
            objects.insert(id(i).to_string(), r);
        }
    }
    for (i, o) in fs.objects.iter().enumerate() {
        if objects.contains_key(&o.id) {
            continue;
        }
        let r = match &solution.units[i] {
            Some(UnitOutcome::Solved { report, notices }) => {
                messages.extend(notices.iter().chain(&report.notices).map(|n| told(n, &o.id)));
                ObjectResult {
                    properties: report.values.iter().map(|(k, v)| ((*k).to_string(), *v)).collect(),
                    reasons: (report.reasons.iter())
                        .map(|(k, r)| ((*k).to_string(), reason_of(r)))
                        .collect(),
                    texts: report
                        .texts
                        .iter()
                        .map(|(k, v)| ((*k).to_string(), v.clone()))
                        .collect(),
                    profiles: (report.profiles.iter())
                        .map(|(k, v)| ((*k).to_string(), v.clone()))
                        .collect(),
                    ..ObjectResult::new(ObjectStatus::Solved)
                }
            }
            _ => unsolved(fs, i, solution, relief),
        };
        objects.insert(o.id.clone(), r);
    }
    let solved: BTreeMap<&str, &StreamState> = (solution.streams.iter().enumerate())
        .filter_map(|(i, s)| s.as_ref().map(|s| (id(i), s)))
        .collect();
    saturation_points(fs, model, &solved, &mut objects, &mut messages);
    let left_out: BTreeSet<&str> = relief.iter().filter(|r| !r.in_path).map(|r| id(r.object)).collect();
    messages.extend(object_texts(fs, &objects, &left_out));
    let all = objects
        .iter()
        .all(|(id, r)| r.status == ObjectStatus::Solved || left_out.contains(id.as_str()));
    SolveResult {
        status: if solution.timed_out {
            SolveStatus::Timeout
        } else if all {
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

#[cfg(test)]
mod tests {
    use super::*;

    /// No built unit makes one yet: an outlet without a state is `solved` with zero flow, and every other key says `noFlow`.
    #[test]
    fn a_stream_without_flow_and_state() {
        let r = empty_stream(280.0, 1e5);
        assert_eq!(r.status, ObjectStatus::Solved);
        let keys: Vec<&str> = r.properties.keys().map(String::as_str).collect();
        assert_eq!(keys, ["massFlow", "molarFlow", "pressure", "temperature"]);
        assert_eq!(r.reasons.len(), 6);
        assert!(r.reasons.values().all(|r| r.code == ReasonCode::NoFlow));
        assert!(r.phases.is_none());
        let j = serde_json::to_value(&r).unwrap();
        assert_eq!(j["reasons"]["vapourFraction"]["code"], "noFlow");
    }
}
