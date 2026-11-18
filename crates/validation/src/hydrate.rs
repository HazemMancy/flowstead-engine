//! Validation targets of the hydrate model (task M4-4; THERMO-DESIGN 9 "Hydrate design", D97, D98).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! - `flash.hydrate_p` (V044, Deaton and Frost 1946): the formation pressure at each measured T against the measured
//!   P, by water reference (liquid water at or above 0 C, ice below).
//! - `flash.hydrate_t` (V044, HYSYS R13 Part 3): formation temperatures at given P.
//! - `flash.hydrate_branch` (V044 identity): the liquid and ice references at 0 C differ by the volume term alone.

use crate::targets::Outputs;
use crate::water_dew::package;
use fs_flash::{HydrateOptions, Structure, WaterHandling, WaterReference, hydrate_p, hydrate_t};
use serde::Deserialize;
use serde_json::Value;

const T0: f64 = 273.15;
const R_GAS: f64 = fs_numerics::consts::R;

fn handling(h: Option<&str>) -> Result<WaterHandling, String> {
    match h {
        None | Some("rigorous") => Ok(WaterHandling::Rigorous),
        Some("free_water") => Ok(WaterHandling::FreeWater),
        Some(o) => Err(format!("unknown waterHandling '{o}'")),
    }
}

fn structure_number(s: Structure) -> f64 {
    match s {
        Structure::SI => 1.0,
        Structure::SII => 2.0,
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct PInput {
    /// Database names; water among them.
    components: Vec<String>,
    /// Dry gas (the water entry is ignored), unless a point gives its own.
    dry: Option<Vec<f64>>,
    points: Vec<PPoint>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct PPoint {
    /// Measured T (K) and P (Pa).
    t: f64,
    p: f64,
    dry: Option<Vec<f64>>,
    /// The water handling of this point (owner's ruling, D122: named in each point).
    water_handling: String,
}

/// V044, Deaton and Frost. `p[i]` (Pa), `dev[i]` (%, engine / measured - 1), `structure[i]` (1 sI, 2 sII); by
/// reference (`liquid`, `ice`): `n_*`, `aad_*`, `bias_*` (%); `solved`; `residual_max` (the largest |r| in RT at
/// the results).
pub fn formation_p(input: &Value) -> Result<Outputs, String> {
    let inp: PInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let names: Vec<&str> = inp.components.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let o = HydrateOptions::default();
    let mut out = Outputs::new();
    let (mut liq, mut ice) = (Vec::new(), Vec::new());
    let mut res_max = 0.0f64;
    for (i, pt) in inp.points.iter().enumerate() {
        let (t, pm) = (pt.t, pt.p);
        let dry = pt
            .dry
            .as_ref()
            .or(inp.dry.as_ref())
            .ok_or("a point without a dry gas")?;
        let h = handling(Some(&pt.water_handling))?;
        let Ok(r) = hydrate_p(&pkg, t, dry, h, &o) else {
            continue;
        };
        let d = 100.0 * (r.p / pm - 1.0);
        out.insert(format!("p[{i}]"), r.p);
        out.insert(format!("dev[{i}]"), d);
        out.insert(format!("structure[{i}]"), structure_number(r.structure));
        res_max = res_max.max(r.residual.abs());
        match r.water_reference {
            WaterReference::Liquid => liq.push(d),
            WaterReference::Ice => ice.push(d),
        }
    }
    out.insert("solved".into(), (liq.len() + ice.len()) as f64);
    out.insert("residual_max".into(), res_max);
    for (k, d) in [("liquid", &liq), ("ice", &ice)] {
        if d.is_empty() {
            continue;
        }
        let n = d.len() as f64;
        out.insert(format!("n_{k}"), n);
        out.insert(format!("aad_{k}"), d.iter().map(|v| v.abs()).sum::<f64>() / n);
        out.insert(format!("bias_{k}"), d.iter().sum::<f64>() / n);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct TInput {
    components: Vec<String>,
    water_handling: Option<String>,
    dry: Vec<f64>,
    /// Pressure (Pa) and HYSYS's formation T (K).
    points: Vec<[f64; 2]>,
}

/// V044, HYSYS R13 Part 3 (report-only, D122). `t[i]` (K), `dt[i]` (K, engine - HYSYS; HYSYS uses Ng-Robinson,
/// the engine [MSR88]), `structure[i]` (1 sI, 2 sII), `residual[i]`.
pub fn formation_t(input: &Value) -> Result<Outputs, String> {
    let inp: TInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let names: Vec<&str> = inp.components.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let h = handling(inp.water_handling.as_deref())?;
    let o = HydrateOptions::default();
    let mut out = Outputs::new();
    for (i, &[p, t_hysys]) in inp.points.iter().enumerate() {
        let r = hydrate_t(&pkg, p, &inp.dry, h, &o).map_err(|e| format!("point {i}: {e}"))?;
        out.insert(format!("t[{i}]"), r.t);
        out.insert(format!("dt[{i}]"), r.t - t_hysys);
        out.insert(format!("structure[{i}]"), structure_number(r.structure));
        out.insert(format!("residual[{i}]"), r.residual);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BranchInput {
    /// Pressures, Pa.
    p: Vec<f64>,
}

/// V044 identity (D98). At 0 C the liquid and ice references of [MSR88] differ by `(dV_liq - dV_ice) P / (R T0)`
/// alone: `step_max` is the largest departure from that over sI, sII and the pressures (0 with dmu0(ice) =
/// dmu0(liq); about 0.39 to 0.56 with the footnote's zero). `step_misprint_min`: the smallest such departure with the
/// footnote's dmu0(ice) = 0 (printed: it must be far outside `step_max`'s tolerance).
pub fn branch(input: &Value) -> Result<Outputs, String> {
    let inp: BranchInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let (mut max, mut misprint_min) = (0.0f64, f64::INFINITY);
    for s in Structure::ALL {
        let props = s.props();
        let misprinted = fs_flash::StructureProps {
            dmu0_ice: 0.0,
            ..*props
        };
        for &p in &inp.p {
            let dv = (props.dv_liq - props.dv_ice) * p / (R_GAS * T0);
            let step = |x: &fs_flash::StructureProps| {
                x.delta_mu_rt(WaterReference::Liquid, T0, p) - x.delta_mu_rt(WaterReference::Ice, T0, p) - dv
            };
            max = max.max(step(props).abs());
            misprint_min = misprint_min.min(step(&misprinted).abs());
        }
    }
    Ok(Outputs::from([
        ("step_max".to_string(), max),
        ("step_misprint_min".to_string(), misprint_min),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct TDataInput {
    /// Database names; water among them.
    components: Vec<String>,
    points: Vec<TDataPoint>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct TDataPoint {
    /// Group label (the gas), for the per-group statistics.
    group: String,
    /// Measured P (Pa) and T (K).
    p: f64,
    t: f64,
    /// Dry gas (water entry ignored).
    dry: Vec<f64>,
    water_handling: String,
}

/// V044, Deaton and Frost natural gases (D124): the formation T at each measured P against the measured T.
/// `t[i]`, `dt[i]` (K, engine - measured), `structure[i]`; `solved`, `residual_max`; over all points and per group
/// `g`: `dt_aad`, `dt_bias`, `dt_worst` and `dt_aad[g]`, `dt_bias[g]`.
pub fn formation_t_data(input: &Value) -> Result<Outputs, String> {
    let inp: TDataInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let names: Vec<&str> = inp.components.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let o = HydrateOptions::default();
    let mut out = Outputs::new();
    let mut all = Vec::new();
    let mut groups: std::collections::BTreeMap<&str, Vec<f64>> = std::collections::BTreeMap::new();
    let mut res_max = 0.0f64;
    for (i, pt) in inp.points.iter().enumerate() {
        let h = handling(Some(&pt.water_handling))?;
        let Ok(r) = hydrate_t(&pkg, pt.p, &pt.dry, h, &o) else {
            continue;
        };
        let d = r.t - pt.t;
        out.insert(format!("t[{i}]"), r.t);
        out.insert(format!("dt[{i}]"), d);
        out.insert(format!("structure[{i}]"), structure_number(r.structure));
        res_max = res_max.max(r.residual.abs());
        all.push(d);
        groups.entry(pt.group.as_str()).or_default().push(d);
    }
    out.insert("solved".into(), all.len() as f64);
    out.insert("residual_max".into(), res_max);
    let stats = |d: &[f64]| {
        let n = d.len().max(1) as f64;
        (d.iter().map(|v| v.abs()).sum::<f64>() / n, d.iter().sum::<f64>() / n)
    };
    let (aad, bias) = stats(&all);
    out.insert("dt_aad".into(), aad);
    out.insert("dt_bias".into(), bias);
    out.insert(
        "dt_worst".into(),
        all.iter()
            .copied()
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))
            .unwrap_or(0.0),
    );
    for (g, d) in &groups {
        let (aad, bias) = stats(d);
        out.insert(format!("dt_aad[{g}]"), aad);
        out.insert(format!("dt_bias[{g}]"), bias);
    }
    Ok(out)
}
