//! V077: viscosity and conductivity of dense fluids through the API (D171).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::BTreeMap;

/// [gas, T K, P Pa, viscosity Pa s, conductivity W/(m K)]; a reference that does not exist is null.
type Point = (String, f64, f64, Option<f64>, Option<f64>);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    package: String,
    compounds: Vec<String>,
    /// Label -> mole fractions in the order of `compounds` (normalised here).
    gases: BTreeMap<String, Vec<f64>>,
    points: Vec<Point>,
}

/// Each state solved as a stream with the default methods; it must have one phase. `viscosity[i]` and
/// `conductivity[i]`, SI, of state i; `n_*` the states with a value; `aad_*` and `bias_*`, %, over those with a reference.
pub fn dense_fluid(input: &Value) -> Result<Outputs, String> {
    let inp: Input = serde_json::from_value(input.clone()).map_err(|e| format!("input: {e}"))?;
    let mut out = Outputs::new();
    let (mut n, mut dev) = ([0.0_f64; 2], [Vec::new(), Vec::new()]);
    for (i, (gas, t, p, mu, k)) in inp.points.iter().enumerate() {
        let x = inp.gases.get(gas).ok_or_else(|| format!("no gas {gas}"))?;
        if x.len() != inp.compounds.len() {
            return Err(format!("{gas}: composition and compounds differ in length"));
        }
        let sum: f64 = x.iter().sum();
        let composition: serde_json::Map<String, Value> = inp
            .compounds
            .iter()
            .zip(x)
            .map(|(c, x)| (c.clone(), json!(x / sum)))
            .collect();
        let request = json!({
            "propertyPackage": inp.package,
            "compounds": inp.compounds,
            "saturationFor": [],
            "objects": [{
                "id": "s", "type": "material_stream",
                "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } },
                "composition": composition
            }]
        });
        let doc: Value =
            serde_json::from_str(&fs_api::handle("solve", &request.to_string())).map_err(|e| e.to_string())?;
        let phases = doc["result"]["objects"]["s"]["phases"]
            .as_object()
            .ok_or_else(|| format!("no phases at {t} K, {p} Pa: {doc}"))?;
        let one: Vec<&Value> = phases.iter().filter(|(k, _)| *k != "overall").map(|(_, v)| v).collect();
        let [phase] = one[..] else {
            return Err(format!("{gas} at {t} K, {p} Pa: {} phases", one.len()));
        };
        for (j, (name, key, reference)) in [
            ("viscosity", "viscosity", mu),
            ("conductivity", "thermalConductivity", k),
        ]
        .into_iter()
        .enumerate()
        {
            let Some(v) = phase["properties"][key].as_f64() else {
                continue;
            };
            out.insert(format!("{name}[{i}]"), v);
            n[j] += 1.0;
            if let Some(r) = reference {
                dev[j].push(100.0 * (v / r - 1.0));
            }
        }
    }
    for (j, name) in ["viscosity", "conductivity"].into_iter().enumerate() {
        out.insert(format!("n_{name}"), n[j]);
        if !dev[j].is_empty() {
            let m = dev[j].len() as f64;
            out.insert(format!("aad_{name}"), dev[j].iter().map(|d| d.abs()).sum::<f64>() / m);
            out.insert(format!("bias_{name}"), dev[j].iter().sum::<f64>() / m);
        }
    }
    Ok(out)
}
