//! V078 (D176): an oil tuned on a measured viscosity through `assay` gives its other ones through `solve`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_numerics::math;
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    oils: Vec<Oil>,
    /// Temperatures, K, and the pressure, Pa, at which the viscosity must fall from each to the next.
    #[serde(default)]
    sweep: Vec<f64>,
    #[serde(default)]
    sweep_pressure: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Oil {
    assay: Value,
    /// (K, m2/s), two or more.
    measured: Vec<(f64, f64)>,
}

fn call(method: &str, req: &Value) -> Result<Value, String> {
    let doc: Value = serde_json::from_str(&fs_api::handle(method, &req.to_string())).map_err(|e| e.to_string())?;
    if doc["error"].is_null() {
        Ok(doc["result"].clone())
    } else {
        Err(format!("{method}: {}", doc["error"]))
    }
}

/// Kinematic viscosity, m2/s, of the liquid of the oil at `t` and `p`, by the default method or a named one.
fn stream(oil: &Value, t: f64, p: f64, method: Option<&str>) -> Result<f64, String> {
    let compounds: Vec<&String> = (oil["composition"].as_object().ok_or("composition")?).keys().collect();
    let r = call(
        "solve",
        &json!({
            "propertyPackage": "pr", "compounds": compounds, "hypotheticals": oil["hypotheticals"],
            "transport": { "liquidViscosity": method }, "saturationFor": [],
            "objects": [{ "id": "s", "type": "material_stream", "composition": oil["composition"],
                "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } } }],
            "connections": []
        }),
    )?;
    let l = &r["objects"]["s"]["phases"]["liquid1"];
    match (
        l["properties"]["viscosity"].as_f64(),
        l["properties"]["density"].as_f64(),
    ) {
        (Some(mu), Some(rho)) => Ok(mu / rho),
        _ => Err(format!("no viscosity at {t} K: {}", l["reasons"]["viscosity"]["text"])),
    }
}

/// Per oil: every point through every other one alone, `one_point_factor` (the larger of calculated / measured and its inverse), and
/// `untuned_factor` at the target; with all of its points `returned`, the largest relative difference. Over the oils the RMS of the
/// two factors (an oil counts once) and the worst one-point factor; `rises`, how often a viscosity does not fall along the sweep.
pub fn measured_viscosity(input: &Value) -> Result<Outputs, String> {
    const P: f64 = 101_325.0;
    const NAMED: Option<&str> = Some("pedersenCsTwu1985");
    let inp = Input::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut out = Outputs::new();
    let (mut tuned, mut untuned, mut worst, mut rises, mut returned) = (Vec::new(), Vec::new(), 0.0_f64, 0.0, 0.0_f64);
    let assay = |o: &Oil, points: &[(f64, f64)]| {
        let mut a = o.assay.clone();
        a["kinematicViscosities"] = (points.iter())
            .map(|(t, v)| json!({ "temperature": t, "value": v }))
            .collect();
        call("assay", &a)
    };
    let mean = |v: &[f64]| v.iter().map(|x| x * x).fold(0.0, |a, b| a + b) / v.len() as f64;
    for o in &inp.oils {
        let name = o.assay["name"].as_str().ok_or("name")?;
        let plain = assay(o, &[])?;
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for given in &o.measured {
            let one = assay(o, &[*given])?;
            for (t, v) in o.measured.iter().filter(|m| m.0.to_bits() != given.0.to_bits()) {
                let e = math::ln(stream(&one, *t, P, None)? / v);
                let u = math::ln(stream(&plain, *t, P, NAMED)? / v);
                out.insert(
                    format!("one_point_factor({name}, {} to {t} K)", given.0),
                    math::exp(e.abs()),
                );
                out.insert(format!("untuned_factor({name}, {t} K)"), math::exp(u.abs()));
                worst = worst.max(e.abs());
                a.push(e);
                b.push(u);
            }
        }
        tuned.push(mean(&a).sqrt());
        untuned.push(mean(&b).sqrt());
        let all = assay(o, &o.measured)?;
        for (t, v) in &o.measured {
            returned = returned.max((stream(&all, *t, P, None)? / v - 1.0).abs());
        }
        let mut last = f64::INFINITY;
        for t in &inp.sweep {
            let v = stream(&all, *t, inp.sweep_pressure, NAMED)?;
            if !(v < last && v > 0.0) {
                rises += 1.0;
            }
            last = v;
        }
    }
    out.insert("rms_one_point_factor".into(), math::exp(mean(&tuned).sqrt()));
    out.insert("rms_untuned_factor".into(), math::exp(mean(&untuned).sqrt()));
    out.insert("worst_one_point_factor".into(), math::exp(worst));
    out.insert("returned".into(), returned);
    out.insert("rises".into(), rises);
    Ok(out)
}
