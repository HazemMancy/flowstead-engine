//! Validation targets of task M6-1B: the fluid interface against what the engine gave before it, and against the flashes it calls
//! (cases V103, V104; D192).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use super::{Answer, Target};
use crate::targets::Outputs;
use fs_api::contract::{Flowsheet, SolveResult};
use fs_flash::{EnergyFlashOptions, FlashOptions, SaturationOptions, StreamProps, WaterHandling};
use fs_thermo::if97::{self, state};
use fs_unitops::balance;
use fs_unitops::fluid::{AmountBasis, Fluid, FluidState, PhaseData, StateSpec};
use fs_unitops::registry;
use fs_unitops::spec::SpecSet;
use fs_unitops::stream::{FlowSpec, StreamState};
use fs_unitops::unit::{ObjectKind, Pass, UnitDef, UnitHint, UnitInput};
use serde::Deserialize;
use serde_json::Value;
use std::collections::BTreeMap;

pub const TARGETS: &[Target] = &[
    ("fluid.recorded_bits", recorded_bits),
    ("fluid.against_direct_calls", against_direct_calls),
    ("fluid.valve", valve),
];

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Recorded {
    requests: Vec<RecordedRequest>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RecordedRequest {
    name: String,
    flowsheet: Value,
    status: String,
    /// Every number of the result by its path, as the 16 hexadecimal digits of its bits: a decimal number could lose the last bit on the
    /// way (D156).
    bits: BTreeMap<String, String>,
}

fn numbers(r: &SolveResult) -> BTreeMap<String, u64> {
    let mut v = BTreeMap::new();
    let mut put = |path: String, x: f64| {
        v.insert(path, x.to_bits());
    };
    for (id, o) in &r.objects {
        for (k, x) in &o.properties {
            put(format!("{id}.{k}"), *x);
        }
        for (name, ph) in o.phases.iter().flatten() {
            for (k, x) in &ph.properties {
                put(format!("{id}.{name}.{k}"), *x);
            }
            for (k, x) in &ph.composition {
                put(format!("{id}.{name}.x.{k}"), *x);
            }
        }
    }
    v
}

fn status(s: impl serde::Serialize) -> String {
    serde_json::to_value(s)
        .ok()
        .and_then(|v| v.as_str().map(str::to_string))
        .unwrap_or_default()
}

/// `fluid.recorded_bits`: requests with every number of their results as main 283bdee gave it. For each: `numbers[<name>]` recorded,
/// `moved[<name>]` that differ in a bit or are gone, `new[<name>]` that were not there.
fn recorded_bits(input: &Value) -> Result<Answer, String> {
    let inp = Recorded::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut a = Answer::default();
    for q in inp.requests {
        let fs: Flowsheet = serde_json::from_value(q.flowsheet).map_err(|e| format!("{}: {e}", q.name))?;
        let r = fs_api::solve(&fs);
        let now = numbers(&r);
        let mut moved = 0;
        for (path, bits) in &q.bits {
            let was = u64::from_str_radix(bits, 16).map_err(|e| format!("{} {path}: {e}", q.name))?;
            moved += usize::from(now.get(path) != Some(&was));
        }
        let new = now.keys().filter(|k| !q.bits.contains_key(*k)).count();
        if status(r.status) != q.status {
            return Err(format!("{}: {} was {}", q.name, status(r.status), q.status));
        }
        a.outputs.insert(format!("numbers[{}]", q.name), q.bits.len() as f64);
        a.outputs.insert(format!("moved[{}]", q.name), moved as f64);
        a.outputs.insert(format!("new[{}]", q.name), new as f64);
        a.statuses.insert(q.name.clone(), status(r.status));
        for (id, o) in &r.objects {
            a.statuses.insert(format!("{}.{id}", q.name), status(o.status));
        }
    }
    Ok(a)
}

/// Name, "pt" (Pa, K), "pvf" (Pa, -), "tvf" (K, -), "ph" (Pa, J), "ps" (Pa, J/K), its two values.
type State = (String, String, f64, f64);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct StatesInput {
    /// The package, its compounds and options, as a request has them; no objects.
    flowsheet: Value,
    /// Fractions of the amount.
    z: Vec<f64>,
    states: Vec<State>,
}

fn spec((name, kind, a, b): &State) -> Result<StateSpec, String> {
    let (a, b) = (*a, *b);
    Ok(match kind.as_str() {
        "pt" => StateSpec::Pt { p: a, t: b },
        "pvf" => StateSpec::PVf { p: a, vf: b },
        "tvf" => StateSpec::TVf { t: a, vf: b },
        "ph" => StateSpec::Ph { p: a, h: b },
        "ps" => StateSpec::Ps { p: a, s: b },
        _ => return Err(format!("{name}: '{kind}' is not a kind of state")),
    })
}

/// One number of a state, by the interface and by the direct call.
type Pair = (f64, f64);

/// The numbers of a state beside those of the direct call. `None`: only whether the direct call refuses, and why.
fn steam_pairs(s: Option<&FluidState>, spec: StateSpec) -> Result<Vec<Pair>, String> {
    let d = match spec {
        StateSpec::Pt { p, t } => state::state_pt(t, p),
        StateSpec::PVf { p, vf } => state::state_p_vf(p, vf),
        StateSpec::TVf { t, vf } => state::state_t_vf(t, vf),
        StateSpec::Ph { p, h } => state::state_ph(p, h),
        StateSpec::Ps { p, s } => state::state_ps(p, s),
    }
    .map_err(|e| e.to_string())?;
    let Some(s) = s else { return Ok(Vec::new()) };
    let mut v = vec![
        (s.t, d.t),
        (s.p, d.p),
        (s.vapour_fraction, d.vf),
        (s.h.clone().map_err(|r| r.text)?, d.h()),
        (s.s.clone().map_err(|r| r.text)?, d.s()),
        (s.v, d.v()),
        (s.density, 1.0 / d.v()),
    ];
    let of = |p: &if97::Props| [p.h, p.s, p.cp, p.cv, p.v, p.density()];
    let direct: Vec<(f64, [f64; 6])> = [
        d.liquid.as_ref().map(|p| (1.0 - d.vf, of(p))),
        d.vapour.as_ref().map(|p| (d.vf, of(p))),
    ]
    .into_iter()
    .flatten()
    .collect();
    phase_pairs(s, &direct, &mut v)?;
    Ok(v)
}

fn phase_pairs(s: &FluidState, direct: &[(f64, [f64; 6])], v: &mut Vec<Pair>) -> Result<(), String> {
    if s.phases.len() != direct.len() {
        return Err(format!("{} phases, directly {}", s.phases.len(), direct.len()));
    }
    for (ph, (fraction, want)) in s.phases.iter().zip(direct) {
        let d: &PhaseData = &ph.data;
        v.push((ph.fraction, *fraction));
        v.extend(
            [d.h(), d.s(), d.cp(), d.cv(), d.v(), d.density()]
                .into_iter()
                .zip(*want),
        );
    }
    Ok(())
}

fn eos_pairs(
    pkg: &fs_thermo::CubicPackage,
    water: WaterHandling,
    z: &[f64],
    s: Option<&FluidState>,
    spec: StateSpec,
) -> Result<Vec<Pair>, String> {
    let (fo, eo, so) = (
        FlashOptions::default(),
        EnergyFlashOptions::default(),
        SaturationOptions::default(),
    );
    let free = water == WaterHandling::FreeWater;
    let at = |r: Result<fs_flash::SaturationResult, fs_flash::FlashError>| {
        r.and_then(|r| fs_flash::saturation_state(&pkg.eos, &r.primary))
    };
    let r = match spec {
        StateSpec::Pt { p, t } => fs_flash::flash_pt_water(pkg, t, p, z, &fo, water),
        StateSpec::PVf { p, vf } if free => fs_flash::flash_p_vf_free_water(pkg, p, vf, z, &fo),
        StateSpec::TVf { t, vf } if free => fs_flash::flash_t_vf_free_water(pkg, t, vf, z, &fo),
        StateSpec::PVf { p, vf } => at(fs_flash::flash_p_vf(&pkg.eos, p, vf, z, &so)),
        StateSpec::TVf { t, vf } => at(fs_flash::flash_t_vf(&pkg.eos, t, vf, z, &so)),
        StateSpec::Ph { p, h } => fs_flash::flash_ph_water(pkg, p, h, z, &eo, water).map(|e| e.flash),
        StateSpec::Ps { p, s } => fs_flash::flash_ps_water(pkg, p, s, z, &eo, water).map(|e| e.flash),
    }
    .map_err(|e| e.to_string())?;
    let d: StreamProps = fs_flash::stream_props(pkg, &r).map_err(|e| e.to_string())?;
    let Some(s) = s else { return Ok(Vec::new()) };
    let o = &d.overall;
    let vf: f64 = d
        .phases
        .iter()
        .filter(|p| p.label == fs_thermo::PhaseLabel::Vapour)
        .fold(0.0, |a, p| a + p.fraction);
    let mut v = vec![
        (s.t, d.t),
        (s.p, d.p),
        (s.vapour_fraction, vf),
        (s.h.clone().map_err(|r| r.text)?, o.h),
        (s.s.clone().map_err(|r| r.text)?, o.s),
        (s.cp.clone().map_err(|r| r.text)?, o.cp_mole_weighted),
        (s.v, o.molar_volume),
        (s.density, o.density),
    ];
    let direct: Vec<(f64, [f64; 6])> = d
        .phases
        .iter()
        .map(|p| {
            let q = &p.props;
            (p.fraction, [q.h, q.s, q.cp, q.cv, q.molar_volume, q.density])
        })
        .collect();
    phase_pairs(s, &direct, &mut v)?;
    for (a, b) in s.phases.iter().zip(&d.phases) {
        v.extend(a.x.iter().copied().zip(b.x.iter().copied()));
    }
    Ok(v)
}

/// `fluid.against_direct_calls`: each state through [`Fluid::flash`] and by the function of `fs-flash` or IF97 itself. For each: its T, P,
/// vapour fraction, enthalpy, volume, and `phases`; or `refused`, which both must do in the same words. `compared`: numbers; `moved`: those that differ in a bit.
fn against_direct_calls(input: &Value) -> Result<Answer, String> {
    let inp = StatesInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let fs: Flowsheet = serde_json::from_value(inp.flowsheet).map_err(|e| format!("flowsheet: {e}"))?;
    let fluid = fs_api::fluid(&fs)?;
    let water = match fs.water_handling.as_deref() {
        Some("free_water") => WaterHandling::FreeWater,
        _ => WaterHandling::Rigorous,
    };
    let (mut out, mut compared, mut moved) = (Outputs::new(), 0, 0);
    for q in &inp.states {
        let name = &q.0;
        let spec = spec(q)?;
        let direct = |s: Option<&FluidState>| match fluid.basis() {
            AmountBasis::Mass => steam_pairs(s, spec),
            AmountBasis::Mole => eos_pairs(&fs_api::package(&fs)?, water, &inp.z, s, spec),
        };
        let s = match fluid.flash(spec, &inp.z, None) {
            Ok(s) => s,
            Err(e) => {
                // Refused: then the function itself must refuse, in the same words.
                let same = direct(None).is_err_and(|why| e.to_string().ends_with(&format!(": {why}")));
                out.insert(format!("refused[{name}]"), 1.0);
                compared += 1;
                moved += usize::from(!same);
                continue;
            }
        };
        let pairs = direct(Some(&s)).map_err(|e| format!("{name}: {e}"))?;
        compared += pairs.len();
        moved += pairs.iter().filter(|(a, b)| a.to_bits() != b.to_bits()).count();
        for (k, v) in [
            ("t", s.t),
            ("p", s.p),
            ("vf", s.vapour_fraction),
            ("h", s.h.clone().map_err(|r| r.text)?),
            ("v", s.v),
            ("phases", s.phases.len() as f64),
        ] {
            out.insert(format!("{k}[{name}]"), v);
        }
    }
    out.insert("compared".into(), compared as f64);
    out.insert("moved".into(), moved as f64);
    Ok(Answer {
        outputs: out,
        ..Answer::default()
    })
}

/// The valve on one feed, its balance checked.
fn through_valve(fluid: &dyn Fluid, feed: &StreamState, key: &str, value: f64) -> Result<StreamState, String> {
    let def = UnitDef {
        id: "v".into(),
        kind: ObjectKind::Valve,
        specs: SpecSet::new([(key.to_string(), value)].into()),
        refs: BTreeMap::new(),
        curve: None,
        pipe_sections: Vec::new(),
    };
    let unit = registry::build(&def).map_err(|e| e.to_string())?;
    let inlets = [Some(feed.clone())];
    let mut i = UnitInput {
        fluid,
        inlets: &inlets,
        energy_in: &[],
        hint: &mut UnitHint::default(),
        p_atm: 101_325.0,
        pass: Pass::Final,
    };
    let o = unit.solve(&mut i).map_err(|e| e.to_string())?;
    balance::material(&i, &o).map_err(|e| e.to_string())?;
    balance::energy(&i, &o).map_err(|e| e.to_string())?;
    o.outlets.into_iter().next().flatten().ok_or("no outlet".into())
}

/// `fluid.valve`: a valve on each state, to half and to a tenth of its pressure. `t[<name>]`: the outlet at a tenth. Over all states:
/// `mass`: largest change of a component flow, relative; `energy`: largest |h_out - h_in| / max(1, |h_in|); `zero_drop`: change of the
/// temperature without a pressure drop, K; `series_t`, `series_vf`: two valves in series against one; `joule_thomson`: dT/dP over a drop of
/// 1e-4 of the pressure against the coefficient of the equation of state, relative, for one phase; `joule_thomson_states`: how many;
/// `zero_flow`: change of the outlet's temperature when nothing flows, K.
fn valve(input: &Value) -> Result<Answer, String> {
    let inp = StatesInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let fs: Flowsheet = serde_json::from_value(inp.flowsheet).map_err(|e| format!("flowsheet: {e}"))?;
    let fluid = fs_api::fluid(&fs)?;
    let mut out = Outputs::new();
    let mut worst: BTreeMap<&str, f64> = BTreeMap::new();
    let mut keep = |key: &'static str, v: f64| {
        let w = worst.entry(key).or_insert(0.0);
        // A NaN is kept as the largest.
        if !(v.abs() <= *w) {
            *w = v.abs();
        }
    };
    let mut with_coefficient = 0.0;
    for q in &inp.states {
        let name = &q.0;
        let bad = |e: String| format!("{name}: {e}");
        let state = fluid.flash(spec(q)?, &inp.z, None).map_err(|e| bad(e.to_string()))?;
        let (t, p, h) = (state.t, state.p, state.h.clone().map_err(|r| r.text)?);
        let flowing = |n: f64| {
            let flow = FlowSpec::Molar(n).flow(state.molar_mass, fluid.basis());
            StreamState::new(Some(flow), state.clone())
        };
        let feed = flowing(2.0);
        let run = |feed: &StreamState, key: &str, v: f64| through_valve(&*fluid, feed, key, v).map_err(bad);
        let half = run(&feed, "outletPressure", 0.5 * p)?;
        let one = run(&feed, "outletPressure", 0.1 * p)?;
        let two = run(&half, "outletPressure", 0.1 * p)?;
        let vf = |s: &StreamState| s.state().map_or(f64::NAN, |s| s.vapour_fraction);
        for s in [&half, &one, &two] {
            let st = s.state().ok_or("an outlet without a state")?;
            let n = |s: &StreamState| s.flow().map_or(f64::NAN, |f| f.amount);
            for (a, b) in st.z.iter().zip(&inp.z) {
                let (a, b) = (n(s) * a, n(&feed) * b);
                keep("mass", if b == 0.0 { a } else { a / b - 1.0 });
            }
            keep("energy", (st.h.clone().map_err(|r| r.text)? - h) / h.abs().max(1.0));
        }
        keep("zero_drop", run(&feed, "pressureDrop", 0.0)?.t() - t);
        keep("series_t", two.t() - one.t());
        keep("series_vf", vf(&two) - vf(&one));
        keep(
            "zero_flow",
            run(&flowing(0.0), "outletPressure", 0.1 * p)?.t() - one.t(),
        );
        if let [ph] = &state.phases[..]
            && let PhaseData::Eos(d) = &ph.data
            && let Some(mu) = d.joule_thomson.value()
        {
            let drop = 1e-4 * p;
            let near = run(&feed, "pressureDrop", drop)?;
            if near.state().is_some_and(|s| s.phases.len() == 1) {
                keep("joule_thomson", (t - near.t()) / drop / mu - 1.0);
                with_coefficient += 1.0;
            }
        }
        out.insert(format!("t[{name}]"), one.t());
    }
    out.extend(worst.into_iter().map(|(k, v)| (k.to_string(), v)));
    out.insert("joule_thomson_states".into(), with_coefficient);
    Ok(Answer {
        outputs: out,
        ..Answer::default()
    })
}
