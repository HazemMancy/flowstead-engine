//! Validation targets of the hydrate model (task M4-4; THERMO-DESIGN 9 "Hydrate design", D97, D98).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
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
    /// The lumping alternative's components (D123: butane and heavier as isobutane), for points with `alt_dry`.
    #[serde(default)]
    alt_components: Option<Vec<String>>,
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
    /// HYSYS's formation T at this P (K; R16, D136), when the case carries it. `None` where HYSYS gave none ("Ice
    /// Forms First").
    #[serde(default)]
    hysys: Option<f64>,
    /// The dry gas with the lumping alternative (in `alt_components`): marks the point for D127's judged set.
    #[serde(default)]
    alt_dry: Option<Vec<f64>>,
    /// Free text for the reader (e.g. "Ice Forms First (no value)"); not used.
    #[serde(default)]
    #[allow(dead_code)]
    note: Option<String>,
}

/// V044, Deaton and Frost natural gases (D124): the formation T at each measured P against the measured T.
/// `t[i]`, `dt[i]` (K, engine - measured), `structure[i]`; `solved`, `residual_max`; over all points and per group
/// `g`: `dt_aad`, `dt_bias`, `dt_worst` and `dt_aad[g]`, `dt_bias[g]`. Points with a HYSYS T (R16, D136) also give
/// `dt_hysys[i]` (HYSYS - measured) and `gap[i]` (engine - HYSYS), and per group `dth_aad[g]`, `dth_bias[g]`,
/// `n_hysys[g]` and `n_hysys`, `n_hysys_none`, `dth_aad`, `dth_bias`; nothing of these when no point carries one.
/// Points with `alt_dry` also give `t_alt[i]` and `lump[i]` (engine with the alternative - engine), and `judged[i]`
/// (1 or 0): judged when HYSYS gave no T ("Ice Forms First": the owner's ruling, D136) or `|lump| <= |gap|` (D123's
/// lumping rule). Then `n_judged[g]` for every such group and, over its judged points, `dtj_aad[g]`, `dtj_bias[g]`
/// (none for a group with no judged point).
pub fn formation_t_data(input: &Value) -> Result<Outputs, String> {
    let inp: TDataInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let names: Vec<&str> = inp.components.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let alt_pkg = match &inp.alt_components {
        Some(a) => Some(package(&a.iter().map(String::as_str).collect::<Vec<_>>())?),
        None => None,
    };
    let o = HydrateOptions::default();
    let mut out = Outputs::new();
    let mut all = Vec::new();
    let mut groups: std::collections::BTreeMap<&str, Vec<f64>> = std::collections::BTreeMap::new();
    let mut hysys: std::collections::BTreeMap<&str, Vec<f64>> = std::collections::BTreeMap::new();
    let mut judged: std::collections::BTreeMap<&str, Vec<f64>> = std::collections::BTreeMap::new();
    let mut hysys_none = 0usize;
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
        if let Some(th) = pt.hysys {
            out.insert(format!("dt_hysys[{i}]"), th - pt.t);
            out.insert(format!("gap[{i}]"), r.t - th);
            hysys.entry(pt.group.as_str()).or_default().push(th - pt.t);
        } else if inp.points.iter().any(|p| p.hysys.is_some()) {
            hysys_none += 1;
        }
        if let Some(alt) = &pt.alt_dry {
            let ap = alt_pkg.as_ref().ok_or("altDry needs altComponents")?;
            let ra = hydrate_t(ap, pt.p, alt, h, &o).map_err(|e| format!("point {i}, lumping alternative: {e}"))?;
            let lump = ra.t - r.t;
            out.insert(format!("t_alt[{i}]"), ra.t);
            out.insert(format!("lump[{i}]"), lump);
            let is = pt.hysys.is_none_or(|th| lump.abs() <= (r.t - th).abs());
            out.insert(format!("judged[{i}]"), if is { 1.0 } else { 0.0 });
            let j = judged.entry(pt.group.as_str()).or_default();
            if is {
                j.push(d);
            }
        }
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
    for (g, d) in &hysys {
        let (aad, bias) = stats(d);
        out.insert(format!("dth_aad[{g}]"), aad);
        out.insert(format!("dth_bias[{g}]"), bias);
        out.insert(format!("n_hysys[{g}]"), d.len() as f64);
    }
    if !hysys.is_empty() {
        let h: Vec<f64> = hysys.values().flatten().copied().collect();
        let (aad, bias) = stats(&h);
        out.insert("dth_aad".into(), aad);
        out.insert("dth_bias".into(), bias);
        out.insert("n_hysys".into(), h.len() as f64);
        out.insert("n_hysys_none".into(), hysys_none as f64);
    }
    for (g, d) in &judged {
        out.insert(format!("n_judged[{g}]"), d.len() as f64);
        if !d.is_empty() {
            let (aad, bias) = stats(d);
            out.insert(format!("dtj_aad[{g}]"), aad);
            out.insert(format!("dtj_bias[{g}]"), bias);
        }
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct MethanolInput {
    /// Database names: one former, methanol, water.
    components: Vec<String>,
    /// The former's index in `components`.
    former: usize,
    points: Vec<MethanolPoint>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct MethanolPoint {
    /// Group label (gas and wt %), for the per-group statistics.
    group: String,
    /// Measured P (Pa) and T (K).
    p: f64,
    t: f64,
    /// Methanol mass fraction of the solution (methanol + water basis); 0: the uninhibited baseline (rigorous).
    methanol: f64,
}

/// Hammerschmidt's depression, K, at methanol mass fraction `w`: `1297 w / (M (1 - w))` with `M = 32.04` g/mol (the
/// constant 2335 in F, divided by 1.8). A sanity check only, never a target (D132).
fn hammerschmidt(w: f64) -> f64 {
    1297.0 * w / (32.04 * (1.0 - w))
}

/// V051, Ng and Robinson 1985 (D132): the formation T at each measured P and methanol mass fraction against the
/// measured T, rigorous. Per point `t[i]`, `dt[i]` (K, engine - measured), `structure[i]`, `region[i]` (1 the former
/// is vapour at the result, 2 liquid: P above its EOS vapour pressure), `ice_note[i]` (1 with the note); with methanol
/// also `k_methanol[i]` (y / x), `y_methanol[i]`, `x_methanol[i]`, `y_water[i]`, `ln_a_w[i]`, and the depression
/// `depression[i]` (K, the engine's uninhibited T at the same P minus `t[i]`) and `dt_hammerschmidt[i]` (depression
/// minus Hammerschmidt's). `solved`, `residual_max`; per group `g`: `dt_aad[g]`, `dt_bias[g]`, `n[g]`.
pub fn formation_t_methanol(input: &Value) -> Result<Outputs, String> {
    let inp: MethanolInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let names: Vec<&str> = inp.components.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let n = names.len();
    let mut dry = vec![0.0; n];
    *dry.get_mut(inp.former).ok_or("former index")? = 1.0;
    let mut out = Outputs::new();
    let mut groups: std::collections::BTreeMap<&str, Vec<f64>> = std::collections::BTreeMap::new();
    let (mut solved, mut res_max) = (0usize, 0.0f64);
    for (i, pt) in inp.points.iter().enumerate() {
        let base = HydrateOptions::default();
        let o = HydrateOptions {
            methanol_mass_fraction: (pt.methanol > 0.0).then_some(pt.methanol),
            ..base.clone()
        };
        let Ok(r) = fs_flash::hydrate_t_report_only(&pkg, pt.p, &dry, WaterHandling::Rigorous, &o) else {
            continue;
        };
        solved += 1;
        let d = r.t - pt.t;
        out.insert(format!("t[{i}]"), r.t);
        out.insert(format!("dt[{i}]"), d);
        out.insert(format!("structure[{i}]"), structure_number(r.structure));
        let psat = fs_flash::pure_saturation(&pkg.eos, r.t, inp.former)
            .map_err(|e| e.to_string())?
            .map_or(f64::INFINITY, |s| s.p);
        out.insert(format!("region[{i}]"), if pt.p > psat { 2.0 } else { 1.0 });
        let ice = r.notes.iter().any(|s| s == fs_flash::METHANOL_ICE_NOTE);
        out.insert(format!("ice_note[{i}]"), f64::from(u8::from(ice)));
        res_max = res_max.max(r.residual.abs());
        if let Some(m) = r.methanol {
            out.insert(format!("k_methanol[{i}]"), m.k);
            out.insert(format!("y_methanol[{i}]"), m.y_gas);
            out.insert(format!("x_methanol[{i}]"), m.x_aqueous);
            out.insert(format!("y_water[{i}]"), m.y_water);
            out.insert(format!("ln_a_w[{i}]"), r.ln_a_w);
            if let Ok(b) = hydrate_t(&pkg, pt.p, &dry, WaterHandling::Rigorous, &base) {
                let dep = b.t - r.t;
                out.insert(format!("depression[{i}]"), dep);
                out.insert(format!("dt_hammerschmidt[{i}]"), dep - hammerschmidt(pt.methanol));
            }
        }
        groups.entry(pt.group.as_str()).or_default().push(d);
    }
    out.insert("solved".into(), solved as f64);
    out.insert("residual_max".into(), res_max);
    for (g, d) in &groups {
        let k = d.len().max(1) as f64;
        out.insert(format!("dt_aad[{g}]"), d.iter().map(|v| v.abs()).sum::<f64>() / k);
        out.insert(format!("dt_bias[{g}]"), d.iter().sum::<f64>() / k);
        out.insert(format!("n[{g}]"), d.len() as f64);
    }
    Ok(out)
}
