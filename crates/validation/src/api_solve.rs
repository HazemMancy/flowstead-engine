//! The JSON contract of `solve` as a whole (task M6-1A, D191): flowsheets through `fs_api`, the fixtures' round trip, every field used or
//! named, estimated hypotheticals, and the stream keys against each other.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_api::contract::{Flowsheet, SolveResult};
use serde::Deserialize;
use serde::de::DeserializeOwned;
use serde_json::{Value, json};

fn call(flowsheet: &Value) -> Result<Value, String> {
    let doc: Value =
        serde_json::from_str(&fs_api::handle("solve", &flowsheet.to_string())).map_err(|e| e.to_string())?;
    if doc["error"].is_null() {
        Ok(doc["result"].clone())
    } else {
        Err(doc["error"].to_string())
    }
}

/// Every number below `v`, by its dot-separated path.
fn numbers(v: &Value, path: &str, out: &mut Outputs) {
    let join = |k: &str| {
        if path.is_empty() {
            k.to_string()
        } else {
            format!("{path}.{k}")
        }
    };
    match v {
        Value::Number(n) => {
            if let Some(x) = n.as_f64() {
                out.insert(path.to_string(), x);
            }
        }
        Value::Object(m) => m.iter().for_each(|(k, v)| numbers(v, &join(k), out)),
        Value::Array(a) => a
            .iter()
            .enumerate()
            .for_each(|(i, v)| numbers(v, &join(&i.to_string()), out)),
        _ => {}
    }
}

fn messages<'a>(r: &'a Value, level: &str) -> Vec<&'a str> {
    r["messages"].as_array().map_or(Vec::new(), |m| {
        m.iter()
            .filter(|m| m["level"] == level)
            .filter_map(|m| m["text"].as_str())
            .collect()
    })
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SolveInput {
    flowsheet: Value,
    /// Texts to look for in the messages.
    #[serde(default)]
    said: Vec<String>,
}

/// `api.solve`: a flowsheet through `solve`. Every number of the objects by its path (`objects.<id>.properties.<key>`,
/// `objects.<id>.phases.<phase>.properties.<key>`), `status[<status>]` 1, the count of `messages[<level>]`, and `said[i]`, how many
/// messages hold the text i.
pub fn solve(input: &Value) -> Result<Outputs, String> {
    let inp = SolveInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let r = call(&inp.flowsheet)?;
    let mut out = Outputs::new();
    numbers(&r["objects"], "objects", &mut out);
    out.insert(format!("status[{}]", r["status"].as_str().unwrap_or("?")), 1.0);
    for level in ["info", "warning", "error"] {
        out.insert(format!("messages[{level}]"), messages(&r, level).len() as f64);
    }
    for (i, t) in inp.said.iter().enumerate() {
        let n = ["info", "warning", "error"]
            .iter()
            .flat_map(|l| messages(&r, l))
            .filter(|m| m.contains(t.as_str()))
            .count();
        out.insert(format!("said[{i}]"), n as f64);
    }
    Ok(out)
}

/// `api.equilibrium`: the phases of the stream `s` of a flowsheet, as `solve` reports them, judged by the equation of state of the same
/// request (D233): `phases`, their number; `balance`, the worst mole balance of a compound; `ln_f`, the worst difference of ln f of a
/// compound between two phases; `gain`, how much G/RT per mole lies below that of the best state of at most two phases, and
/// `below_two_phases`, 1 where it does; `tm`, the lowest tangent plane distance of a new phase grown from each pure compound, 0 where
/// none is negative.
pub fn equilibrium(input: &Value) -> Result<Outputs, String> {
    use fs_numerics::math;
    use fs_thermo::RootChoice::MinGibbs;
    let inp = SolveInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let r = call(&inp.flowsheet)?;
    let s = &r["objects"]["s"];
    let number = |v: &Value, what: &str| v.as_f64().ok_or_else(|| format!("no {what}: {s}"));
    let fs: Flowsheet = serde_json::from_value(inp.flowsheet.clone()).map_err(|e| e.to_string())?;
    let eos = fs_api::package(&fs)?.eos;
    let overall = &s["phases"]["overall"];
    let t = number(&overall["properties"]["temperature"], "temperature")?;
    let p = number(&overall["properties"]["pressure"], "pressure")?;
    let x_of = |phase: &Value| -> Result<Vec<f64>, String> {
        let x: Result<Vec<f64>, String> = (fs.compounds.iter())
            .map(|c| number(&phase["composition"][c], "composition"))
            .collect();
        let x = x?;
        let sum: f64 = x.iter().sum();
        Ok(x.iter().map(|v| v / sum).collect())
    };
    let ln_f = |x: &[f64]| -> Result<Vec<f64>, String> {
        let e = eos.eval(t, p, x, MinGibbs).map_err(|e| e.to_string())?;
        Ok(x.iter().zip(&e.ln_phi).map(|(x, l)| math::ln(*x) + l).collect())
    };
    let g = |phases: &[(f64, Vec<f64>)]| -> Result<f64, String> {
        let mut sum = 0.0;
        for (b, x) in phases {
            sum += b * x.iter().zip(ln_f(x)?).map(|(x, f)| x * f).sum::<f64>();
        }
        Ok(sum)
    };
    let z = x_of(overall)?;
    let mut phases = Vec::new();
    for (key, phase) in s["phases"].as_object().ok_or("no phases")? {
        if key != "overall" {
            let share = number(&phase["properties"]["phaseMoleFraction"], "phase fraction")?;
            phases.push((share, x_of(phase)?));
        }
    }
    let balance = (0..z.len())
        .map(|i| (phases.iter().map(|(b, x)| b * x[i]).sum::<f64>() - z[i]).abs())
        .fold(0.0, f64::max);
    let first = ln_f(&phases[0].1)?;
    let mut worst = 0.0_f64;
    for (_, x) in &phases[1..] {
        worst = ln_f(x)?
            .iter()
            .zip(&first)
            .fold(worst, |m, (a, b)| m.max((a - b).abs()));
    }
    let two = fs_flash::FlashOptions {
        max_phases: 2,
        ..fs_flash::FlashOptions::default()
    };
    let two = fs_flash::flash_pt(&eos, t, p, &z, &two).map_err(|e| e.to_string())?;
    let two: Vec<(f64, Vec<f64>)> = two.phases.iter().map(|q| (q.fraction, q.x.clone())).collect();
    let gain = g(&two)? - g(&phases)?;
    // Successive substitution ln W = ln f - ln phi(W) from each compound nearly pure.
    let mut tm = 0.0_f64;
    for k in 0..z.len() {
        let mut w = vec![1e-6; z.len()];
        w[k] = 1.0;
        for _ in 0..300 {
            let sum: f64 = w.iter().sum();
            let x: Vec<f64> = w.iter().map(|v| v / sum).collect();
            let e = eos.eval(t, p, &x, MinGibbs).map_err(|e| e.to_string())?;
            tm = tm.min(
                (0..z.len())
                    .map(|i| x[i] * (math::ln(x[i]) + e.ln_phi[i] - first[i]))
                    .sum(),
            );
            w = first.iter().zip(&e.ln_phi).map(|(f, l)| math::exp(f - l)).collect();
        }
    }
    Ok([
        ("phases", phases.len() as f64),
        ("balance", balance),
        ("ln_f", worst),
        ("gain", gain),
        ("below_two_phases", f64::from(u8::from(gain > 1e-9))),
        ("tm", tm),
    ]
    .map(|(k, v)| (k.to_string(), v))
    .into())
}

/// How two documents differ: (values of `a` that `b` lacks or changes, the largest relative difference of a number, values only in `b`).
fn compare(a: &Value, b: &Value, path: &str, d: &mut (Vec<String>, f64, Vec<String>)) {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap_or(f64::NAN), y.as_f64().unwrap_or(f64::NAN));
            let r = (x - y).abs() / x.abs().max(f64::MIN_POSITIVE);
            // NaN and infinity are kept as the largest.
            d.1 = if r <= d.1 { d.1 } else { r };
        }
        (Value::Object(x), Value::Object(y)) => {
            for (k, v) in x {
                match y.get(k) {
                    Some(w) => compare(v, w, &format!("{path}.{k}"), d),
                    None => d.0.push(format!("{path}.{k}")),
                }
            }
            d.2.extend(y.keys().filter(|k| !x.contains_key(*k)).map(|k| format!("{path}.{k}")));
        }
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => {
            for (i, (v, w)) in x.iter().zip(y).enumerate() {
                compare(v, w, &format!("{path}[{i}]"), d);
            }
        }
        _ if a == b => {}
        _ => d.0.push(path.to_string()),
    }
}

fn through<T: DeserializeOwned + serde::Serialize>(v: &Value) -> Result<Value, String> {
    let t: T = serde_json::from_value(v.clone()).map_err(|e| e.to_string())?;
    let text = serde_json::to_string(&t).map_err(|e| e.to_string())?;
    serde_json::from_str(&text).map_err(|e| e.to_string())
}

/// `api.round_trip`: each recorded document of the app read into the contract's types and written again. `lost[<name>]`: values that did
/// not come back; `added[<name>]`: values written that were not there (defaults); `worst[<name>]`: largest relative difference of a
/// number.
pub fn round_trip(_: &Value) -> Result<Outputs, String> {
    const REQUESTS: [(&str, &str); 4] = [
        (
            "flowsheet-lines",
            include_str!("../../../reference/flowstead/shared/fixtures/flowsheet-lines.json"),
        ),
        (
            "benchmark 16",
            include_str!("../../../reference/flowstead/benchmarks/16-gas-and-two-phase-lines/input.json"),
        ),
        (
            "benchmark 19",
            include_str!("../../../reference/flowstead/benchmarks/19-letdown-control-loops/input.json"),
        ),
        (
            "benchmark 20",
            include_str!("../../../reference/flowstead/benchmarks/20-separator-dynamics/input.json"),
        ),
    ];
    const RESULTS: [(&str, &str); 3] = [
        (
            "solve-result-06",
            include_str!("../../../reference/flowstead/shared/fixtures/solve-result-06.json"),
        ),
        (
            "solve-result-letdown",
            include_str!("../../../reference/flowstead/shared/fixtures/solve-result-letdown.json"),
        ),
        (
            "solve-result-lines",
            include_str!("../../../reference/flowstead/shared/fixtures/solve-result-lines.json"),
        ),
    ];
    let mut out = Outputs::new();
    let mut put = |name: &str, before: &Value, after: &Value| {
        let mut d = (Vec::new(), 0.0, Vec::new());
        compare(before, after, "", &mut d);
        out.insert(format!("lost[{name}]"), d.0.len() as f64);
        out.insert(format!("added[{name}]"), d.2.len() as f64);
        out.insert(format!("worst[{name}]"), d.1);
    };
    for (name, text) in REQUESTS {
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("{name}: {e}"))?;
        // A benchmark's input holds its flowsheet; the fixture is one.
        let fs = doc.get("flowsheet").unwrap_or(&doc);
        put(name, fs, &through::<Flowsheet>(fs).map_err(|e| format!("{name}: {e}"))?);
    }
    for (name, text) in RESULTS {
        let doc: Value = serde_json::from_str(text).map_err(|e| format!("{name}: {e}"))?;
        put(
            name,
            &doc,
            &through::<SolveResult>(&doc).map_err(|e| format!("{name}: {e}"))?,
        );
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FieldsInput {
    flowsheet: Value,
    /// (what the case calls it, JSON pointer of the object that holds the field, the field, its value).
    fields: Vec<(String, String, String, Value)>,
}

/// `api.request_fields`: each field added to the flowsheet by itself. `said[<name>]`: 0 no new message, 1 an info message, 2 a warning,
/// 3 the solve is invalid; `moves[<name>]`: 1 when a number of the result changes. `silent`: how many fields neither move a number nor
/// say a word.
pub fn request_fields(input: &Value) -> Result<Outputs, String> {
    let inp = FieldsInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let base = call(&inp.flowsheet)?;
    let all = |r: &Value| {
        let mut o = Outputs::new();
        numbers(&r["objects"], "", &mut o);
        o
    };
    let before = all(&base);
    let mut out = Outputs::new();
    let mut silent = 0.0;
    for (name, holder, field, value) in &inp.fields {
        let mut fs = inp.flowsheet.clone();
        fs.pointer_mut(holder)
            .and_then(Value::as_object_mut)
            .ok_or_else(|| format!("{name}: no object at '{holder}'"))?
            .insert(field.clone(), value.clone());
        let r = call(&fs).map_err(|e| format!("{name}: {e}"))?;
        let new = |level: &str| messages(&r, level).iter().any(|t| !messages(&base, level).contains(t));
        let said = if r["status"] == "invalid" {
            3.0
        } else if new("warning") {
            2.0
        } else if new("info") {
            1.0
        } else {
            0.0
        };
        let moves = r["status"] != "invalid" && all(&r) != before;
        if said == 0.0 && !moves {
            silent += 1.0;
        }
        out.insert(format!("said[{name}]"), said);
        out.insert(format!("moves[{name}]"), f64::from(u8::from(moves)));
    }
    out.insert("silent".into(), silent);
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct EstimatesInput {
    flowsheet: Value,
}

/// `api.hypothetical_estimates`: the flowsheet solved as it is, and once more, in memory, with every estimate its message names typed in.
/// `estimate[<name>.<key>]`: the values; `named`: how many; `bits_moved`: numbers of the two results that differ in any bit;
/// `still_estimated`: messages about estimates in the second one.
pub fn hypothetical_estimates(input: &Value) -> Result<Outputs, String> {
    // The words of the message, the contract's key.
    const KEYS: [(&str, &str); 8] = [
        ("normal boiling point", "normalBoilingPoint"),
        ("molecular weight", "molecularWeight"),
        ("specific gravity", "specificGravity"),
        ("critical temperature", "criticalTemperature"),
        ("critical pressure", "criticalPressure"),
        ("acentric factor", "acentricFactor"),
        ("critical volume", "criticalVolume"),
        ("carbon number", "carbonNumber"),
    ];
    let inp = EstimatesInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut fs: Flowsheet = serde_json::from_value(inp.flowsheet).map_err(|e| format!("flowsheet: {e}"))?;
    let first = fs_api::solve(&fs);
    let mut out = Outputs::new();
    let mut named = 0.0;
    for h in &mut fs.hypotheticals {
        let head = format!("{}: estimated ", h.name.trim());
        let Some(text) = first.messages.iter().find_map(|m| m.text.strip_prefix(&head)) else {
            continue;
        };
        let list = text.split(". A value you give").next().unwrap_or(text);
        for (words, key) in KEYS {
            let Some(at) = list.find(&format!("{words} ")) else {
                continue;
            };
            let rest = &list[at + words.len() + 1..];
            let number = rest.split([' ', ',']).next().unwrap_or("");
            let v: f64 = number.parse().map_err(|_| format!("{key}: '{number}' in: {text}"))?;
            let slot = match key {
                "normalBoilingPoint" => &mut h.normal_boiling_point,
                "molecularWeight" => &mut h.molecular_weight,
                "specificGravity" => &mut h.specific_gravity,
                "criticalTemperature" => &mut h.critical_temperature,
                "criticalPressure" => &mut h.critical_pressure,
                "acentricFactor" => &mut h.acentric_factor,
                "criticalVolume" => &mut h.critical_volume,
                _ => &mut h.carbon_number,
            };
            if slot.is_some() {
                return Err(format!("{}: {key} was given and is named as an estimate", h.name));
            }
            *slot = Some(v);
            named += 1.0;
            out.insert(format!("estimate[{}.{key}]", h.name), v);
        }
    }
    let second = fs_api::solve(&fs);
    let bits = |r: &SolveResult| -> Vec<(String, u64)> {
        let mut v = Vec::new();
        for (id, o) in &r.objects {
            v.extend(o.properties.iter().map(|(k, x)| (format!("{id}.{k}"), x.to_bits())));
            for (name, ph) in o.phases.iter().flatten() {
                for (k, x) in ph.properties.iter().chain(&ph.composition) {
                    v.push((format!("{id}.{name}.{k}"), x.to_bits()));
                }
            }
        }
        v
    };
    let (a, b) = (bits(&first), bits(&second));
    let moved = a.iter().filter(|x| !b.contains(x)).count() + b.iter().filter(|x| !a.contains(x)).count();
    out.insert("named".into(), named);
    out.insert("numbers".into(), a.len() as f64);
    out.insert("bits_moved".into(), moved as f64);
    out.insert(
        "still_estimated".into(),
        second
            .messages
            .iter()
            .filter(|m| m.text.contains(": estimated "))
            .count() as f64,
    );
    Ok(out)
}

/// Name, property package, water handling or null, compounds, mole fractions, K, Pa.
type State = (String, String, Option<String>, Vec<String>, Vec<f64>, f64, f64);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct KeysInput {
    states: Vec<State>,
}

/// `api.stream_keys`: the keys of docs/M6-DESIGN.md 7.1 on each state. `<key>[<name>]` for the four saturation points that have a number,
/// `std[<name>]` the standard volume flow. Over all states: `no_answer`, keys with neither or both of a number and a reason;
/// `worst_std`, `worst_h`: phases against overall, relative; `worst_nu`, `worst_ratio`: kinematic viscosity and Cp/Cv against the
/// values they are made of; `cp_not_above_cv`; `contradictions`: a stream with vapour and liquid outside its own bubble or dew point;
/// `off_line`: points at which a stream fixed there by its T and P does not gain or lose a phase.
pub fn stream_keys(input: &Value) -> Result<Outputs, String> {
    const POINTS: [(&str, bool); 4] = [
        ("bubblePointTemperature", true),
        ("dewPointTemperature", true),
        ("bubblePointPressure", false),
        ("dewPointPressure", false),
    ];
    const PHASE: [&str; 5] = [
        "molarEnthalpy",
        "stdLiquidVolumeFlow",
        "massHeatCapacityCv",
        "heatCapacityRatio",
        "kinematicViscosity",
    ];
    let inp = KeysInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut out = Outputs::new();
    let (mut no_answer, mut contradictions, mut off_line, mut cp_low) = (0.0, 0.0, 0.0, 0.0);
    let (mut worst_std, mut worst_h, mut worst_nu, mut worst_ratio) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for (name, package, water, compounds, x, t, p) in &inp.states {
        let composition: serde_json::Map<String, Value> =
            compounds.iter().zip(x).map(|(c, x)| (c.clone(), json!(x))).collect();
        let request = |t: f64, p: f64, points: bool| {
            let mut fs = json!({
                "propertyPackage": package, "compounds": compounds, "waterHandling": water,
                "objects": [{ "id": "s", "type": "material_stream", "composition": composition,
                    "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 2.0 } } }]
            });
            if !points {
                fs["saturationFor"] = json!([]);
            }
            fs
        };
        let r = call(&request(*t, *p, true))?;
        let s = &r["objects"]["s"];
        if s["status"] != "solved" {
            return Err(format!("{name}: {}", s["error"]));
        }
        let answer = |v: &Value, k: &str| v["properties"][k].is_number() != v["reasons"][k].is_object();
        let phases = s["phases"].as_object().ok_or("no phases")?;
        let mut add = |v: f64| no_answer += v;
        for (k, _) in POINTS {
            add(f64::from(u8::from(!answer(s, k))));
        }
        for ph in phases.values() {
            for k in PHASE {
                add(f64::from(u8::from(!answer(ph, k))));
            }
        }
        let of = |ph: &Value, k: &str| ph["properties"][k].as_f64();
        let overall = &phases["overall"];
        let parts: Vec<(&String, &Value)> = phases.iter().filter(|(k, _)| *k != "overall").collect();
        let total = |f: &dyn Fn(&Value) -> f64| parts.iter().map(|(_, ph)| f(ph)).sum::<f64>();
        let num = |v: Option<f64>| v.unwrap_or(f64::NAN);
        if let Some(v) = of(overall, "stdLiquidVolumeFlow") {
            out.insert(format!("std[{name}]"), v);
            let d = (total(&|ph| num(of(ph, "stdLiquidVolumeFlow"))) / v - 1.0).abs();
            worst_std = if d <= worst_std { worst_std } else { d };
        }
        if let Some(h) = of(overall, "molarEnthalpy") {
            let d = (total(&|ph| num(of(ph, "molarEnthalpy")) * num(of(ph, "phaseMoleFraction"))) / h - 1.0).abs();
            worst_h = if d <= worst_h { worst_h } else { d };
        }
        for (_, ph) in &parts {
            if let (Some(nu), Some(mu), Some(rho)) =
                (of(ph, "kinematicViscosity"), of(ph, "viscosity"), of(ph, "density"))
            {
                worst_nu = worst_nu.max((nu * rho / mu - 1.0).abs());
            }
            if let (Some(g), Some(cp), Some(cv)) = (
                of(ph, "heatCapacityRatio"),
                of(ph, "massHeatCapacity"),
                of(ph, "massHeatCapacityCv"),
            ) {
                worst_ratio = worst_ratio.max((g * cv / cp - 1.0).abs());
                cp_low += f64::from(u8::from(g <= 1.0));
            }
        }
        let has = |k: &str| phases.contains_key(k);
        let two = has("vapour") && parts.len() > 1;
        for (k, is_t) in POINTS {
            let Some(v) = s["properties"][k].as_f64() else {
                continue;
            };
            out.insert(format!("{k}[{name}]"), v);
            let bubble = k.starts_with("bubble");
            let (own, below) = if is_t { (*t, bubble) } else { (*p, !bubble) };
            // A bubble temperature may lie on either side (D191).
            if two
                && k != "bubblePointTemperature"
                && (if below {
                    v > own * (1.0 + 1e-6)
                } else {
                    v < own * (1.0 - 1e-6)
                })
            {
                contradictions += 1.0;
            }
            // Beside the point: one phase on one side, more on the other. A pure fluid has one phase on both.
            if x.iter().filter(|x| **x > 0.0).count() < 2 {
                continue;
            }
            let count = |f: f64| -> Result<usize, String> {
                let r = call(&if is_t {
                    request(v * f, *p, false)
                } else {
                    request(*t, v * f, false)
                })?;
                Ok(r["objects"]["s"]["phases"].as_object().map_or(0, |m| m.len() - 1))
            };
            let (a, b) = (count(1.0 - 2e-4)?, count(1.0 + 2e-4)?);
            // In free-water mode the aqueous phase may stand on both sides of a bubble point.
            if a == b || (water.is_none() && a.min(b) != 1) {
                off_line += 1.0;
                out.insert(format!("off_line[{k}, {name}]"), 1.0);
            }
        }
    }
    for (k, v) in [
        ("no_answer", no_answer),
        ("contradictions", contradictions),
        ("off_line", off_line),
        ("cp_not_above_cv", cp_low),
        ("worst_std", worst_std),
        ("worst_h", worst_h),
        ("worst_nu", worst_nu),
        ("worst_ratio", worst_ratio),
        ("states", inp.states.len() as f64),
    ] {
        out.insert(k.into(), v);
    }
    Ok(out)
}
