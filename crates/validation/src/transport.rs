//! Transport targets of task M5-4 (D145): IAPWS water viscosity and surface tension (V052, V054), and the
//! Macleod-Sugden / Weinaug-Katz surface tension (V060).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::{ComponentSet, Database};
use fs_thermo::RootChoice;
use fs_transport::{PhaseState, TransportComponent, water_iapws};
use serde::Deserialize;
use serde_json::Value;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    serde_json::from_value(input.clone()).map_err(|e| format!("bad input: {e}"))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WaterInput {
    /// (T K, density kg/m3) for R12-08 Eq. (10) with mu2 = 1.
    #[serde(default)]
    viscosity: Vec<[f64; 2]>,
    /// T K for R1-76(2014).
    #[serde(default)]
    surface_tension: Vec<f64>,
}

/// `viscosity[i]` in uPa s and `surface_tension[i]` in mN/m, the units of the releases' tables.
pub fn water(input: &Value) -> Result<Outputs, String> {
    let inp: WaterInput = parse(input)?;
    let mut out = Outputs::new();
    for (i, &[t, rho]) in inp.viscosity.iter().enumerate() {
        out.insert(format!("viscosity[{i}]"), water_iapws::viscosity_t_rho(t, rho) * 1e6);
    }
    for (i, &t) in inp.surface_tension.iter().enumerate() {
        let s = water_iapws::surface_tension(t).map_err(|e| e.text())?;
        out.insert(format!("surface_tension[{i}]"), s * 1e3);
    }
    Ok(out)
}

fn components(names: &[&str]) -> Result<Vec<TransportComponent>, String> {
    let set = ComponentSet::from_names(Database::builtin(), names).map_err(|e| e.to_string())?;
    Ok(set.iter().map(TransportComponent::from_compound).collect())
}

fn sigma(liquid: &PhaseState, vapour: &PhaseState) -> Result<f64, String> {
    fs_transport::surface_tension::macleod_sugden(liquid, vapour)
        .map(|v| v.value)
        .map_err(|e| e.text())
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BinaryPoint {
    /// Liquid and vapour mole fractions of the first compound; densities g/cm3 (the paper's table).
    x1: f64,
    y1: f64,
    d_l: f64,
    d_v: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BinaryInput {
    components: [String; 2],
    points: Vec<BinaryPoint>,
    /// Observed surface tensions, dyn/cm, for the average deviation `aad` over the points flagged in `in_aad`.
    #[serde(default)]
    observed: Vec<f64>,
    #[serde(default)]
    in_aad: Vec<bool>,
}

/// A phase at a table's density (g/cm3); T and P are not used by Weinaug-Katz.
fn state<'a>(x: &'a [f64], comps: &'a [TransportComponent], d_g_cc: f64, m: f64) -> PhaseState<'a> {
    PhaseState {
        t: f64::NAN,
        p: f64::NAN,
        x,
        components: comps,
        density: d_g_cc * 1e3,
        molar_mass: m,
    }
}

/// Weinaug-Katz Eq. 6 on a binary at the paper's own phase compositions and densities, with the database parachors
/// and molar masses: `sigma[i]` dyn/cm (= mN/m), and `aad` (dyn/cm) against `observed` over the flagged points.
pub fn surface_tension_binary(input: &Value) -> Result<Outputs, String> {
    let inp: BinaryInput = parse(input)?;
    let comps = components(&[inp.components[0].as_str(), inp.components[1].as_str()])?;
    let (m1, m2) = (comps[0].molar_mass, comps[1].molar_mass);
    let mut out = Outputs::new();
    let (mut sum, mut n) = (0.0, 0usize);
    for (i, pt) in inp.points.iter().enumerate() {
        let (xl, xv) = ([pt.x1, 1.0 - pt.x1], [pt.y1, 1.0 - pt.y1]);
        let ml = pt.x1 * m1 + (1.0 - pt.x1) * m2;
        let mv = pt.y1 * m1 + (1.0 - pt.y1) * m2;
        let s = sigma(&state(&xl, &comps, pt.d_l, ml), &state(&xv, &comps, pt.d_v, mv))? * 1e3;
        out.insert(format!("sigma[{i}]"), s);
        if inp.in_aad.get(i).copied().unwrap_or(false)
            && let Some(o) = inp.observed.get(i)
        {
            sum += (s - o).abs();
            n += 1;
        }
    }
    if n > 0 {
        out.insert("aad".into(), sum / n as f64);
    }
    Ok(out)
}

/// Label, K, Pa, mole fractions of the feed, measured tension in mN/m (none: the value only).
type WaterTensionPoint = (String, f64, f64, Vec<f64>, Option<f64>);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WaterTensionInput {
    package: String,
    compounds: Vec<String>,
    points: Vec<WaterTensionPoint>,
}

/// Tension of the aqueous liquid against the other phase through `api.solve` (D178): `sigma[label]` in mN/m; against the measured ones the
/// number of values, the mean absolute error in per cent (`mean_abs_error`) and how many are more than 20 % off.
pub fn water_tension(input: &Value) -> Result<Outputs, String> {
    let inp: WaterTensionInput = parse(input)?;
    let mut out = Outputs::new();
    let (mut n, mut sum, mut far) = (0usize, 0.0, 0usize);
    for (label, t, p, x, observed) in &inp.points {
        let z: serde_json::Map<String, Value> = (inp.compounds.iter().zip(x))
            .map(|(c, x)| (c.clone(), serde_json::json!(x)))
            .collect();
        let request = serde_json::json!({
            "propertyPackage": inp.package, "compounds": inp.compounds, "saturationFor": [],
            "objects": [{ "id": "s", "type": "material_stream", "composition": z,
                "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } } }]
        });
        let doc: Value =
            serde_json::from_str(&fs_api::handle("solve", &request.to_string())).map_err(|e| e.to_string())?;
        let value = &doc["result"]["objects"]["s"]["phases"]["liquid2"]["properties"]["surfaceTension"];
        let Some(sigma) = value.as_f64().map(|s| s * 1e3) else {
            continue;
        };
        out.insert(format!("sigma[{label}]"), sigma);
        if let Some(o) = observed {
            let e = 100.0 * (sigma / o - 1.0).abs();
            n += 1;
            sum += e;
            far += usize::from(e > 20.0);
        }
    }
    out.insert("n".into(), n as f64);
    if n > 0 {
        out.insert("mean_abs_error".into(), sum / n as f64);
        out.insert("n_beyond_20".into(), far as f64);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PureInput {
    component: String,
    /// Temperatures, K.
    t: Vec<f64>,
}

/// Macleod-Sugden on a pure compound at saturation (Peng-Robinson, database data): the reported densities, COSTALD
/// liquid (D8) and EOS vapour, at the PR saturation pressure (D141 Q4). `sigma[i]` mN/m.
pub fn surface_tension_pure(input: &Value) -> Result<Outputs, String> {
    let inp: PureInput = parse(input)?;
    let pkg = crate::water_dew::package(&[inp.component.as_str()])?;
    let comps = components(&[inp.component.as_str()])?;
    let m = comps[0].molar_mass;
    let mut out = Outputs::new();
    for (i, &t) in inp.t.iter().enumerate() {
        let sat = fs_flash::pure_saturation(&pkg.eos, t, 0)
            .map_err(|e| e.to_string())?
            .ok_or_else(|| format!("{t} K: no saturation state"))?;
        let props = |root| pkg.phase_props(t, sat.p, &[1.0], root).map_err(|e| e.to_string());
        let (l, v) = (props(RootChoice::Liquid)?, props(RootChoice::Vapour)?);
        let st = |vm: f64| PhaseState {
            t,
            p: sat.p,
            x: &[1.0],
            components: &comps,
            density: m / vm,
            molar_mass: m,
        };
        out.insert(
            format!("sigma[{i}]"),
            sigma(&st(l.molar_volume), &st(v.molar_volume))? * 1e3,
        );
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FlashPoint {
    /// K, Pa.
    t: f64,
    p: f64,
    /// Measured interfacial tension, mN/m, and the isotherm label for the per-group AAD and bias.
    observed: f64,
    group: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FlashInput {
    package: String,
    /// Two compounds; `feeds` are mole fractions of the first, tried in order until the flash gives two phases (a
    /// binary's phase compositions at fixed T, P do not depend on the feed inside the two-phase region).
    components: [String; 2],
    feeds: Vec<f64>,
    points: Vec<FlashPoint>,
}

/// Weinaug-Katz on the two phases of the engine's PT flash (`api.solve`), mN/m, at the first feed that splits into
/// exactly two phases, whatever their labels: the lighter phase stands as the vapour (D145 V060 (c) ruling). The
/// phases' reported compositions, densities and molar masses, and the database parachors, as the API uses them.
fn engine_sigma(
    inp: &FlashInput,
    comps: &[TransportComponent],
    t: f64,
    p: f64,
) -> Result<Option<(f64, Option<f64>)>, String> {
    for &z in &inp.feeds {
        let fs = serde_json::json!({
            "propertyPackage": inp.package,
            "compounds": inp.components,
            "saturationFor": [],
            "objects": [{
                "id": "s", "type": "material_stream",
                "specs": { "temperature": { "si": t }, "pressure": { "si": p }, "molarFlow": { "si": 1.0 } },
                "composition": { inp.components[0].clone(): z, inp.components[1].clone(): 1.0 - z }
            }],
            "connections": []
        });
        let doc: Value = serde_json::from_str(&fs_api::handle("solve", &fs.to_string())).map_err(|e| e.to_string())?;
        let Some(phases) = doc["result"]["objects"]["s"]["phases"].as_object() else {
            return Err(format!("no phases at {t} K, {p} Pa"));
        };
        let two: Vec<&Value> = phases.iter().filter(|(k, _)| *k != "overall").map(|(_, v)| v).collect();
        if two.len() != 2 {
            continue;
        }
        let read = |ph: &Value| -> Option<(Vec<f64>, f64, f64)> {
            let x = inp
                .components
                .iter()
                .map(|c| ph["composition"][c.as_str()].as_f64())
                .collect::<Option<Vec<f64>>>()?;
            Some((
                x,
                ph["properties"]["density"].as_f64()?,
                ph["properties"]["molecularWeight"].as_f64()? * 1e-3,
            ))
        };
        let (Some(a), Some(b)) = (read(two[0]), read(two[1])) else {
            return Err(format!("incomplete phase data at {t} K, {p} Pa"));
        };
        // The API's own value on the denser phase (ruling (b)), mN/m, for the agreement check.
        let api = if a.1 >= b.1 { two[0] } else { two[1] }["properties"]["surfaceTension"]
            .as_f64()
            .map(|s| s * 1e3);
        let (liq, vap) = if a.1 >= b.1 { (a, b) } else { (b, a) };

        let (lx, ld, lm) = liq;
        let (vx, vd, vm) = vap;
        let ls = PhaseState {
            t,
            p,
            x: &lx,
            components: comps,
            density: ld,
            molar_mass: lm,
        };
        let vs = PhaseState {
            t,
            p,
            x: &vx,
            components: comps,
            density: vd,
            molar_mass: vm,
        };
        return Ok(Some((sigma(&ls, &vs)? * 1e3, api)));
    }
    Ok(None)
}

/// Surface tension of a binary through the whole engine (PT flash, reported phase densities, Weinaug-Katz):
/// `sigma[i]` mN/m for each point that splits into two phases, and per group `aad[<group>]` and
/// `bias[<group>]` (mean of engine minus observed), mN/m, over those points.
pub fn surface_tension_flash(input: &Value) -> Result<Outputs, String> {
    let inp: FlashInput = parse(input)?;
    let comps = components(&[inp.components[0].as_str(), inp.components[1].as_str()])?;
    let mut out = Outputs::new();
    let mut groups: std::collections::BTreeMap<&str, (f64, f64, usize)> = std::collections::BTreeMap::new();
    let (mut max_rel, mut n_api) = (0.0_f64, 0usize);
    for (i, pt) in inp.points.iter().enumerate() {
        if let Some((s, api)) = engine_sigma(&inp, &comps, pt.t, pt.p)? {
            out.insert(format!("sigma[{i}]"), s);
            if let Some(a) = api {
                max_rel = max_rel.max((a - s).abs() / s.abs());
                n_api += 1;
            }
            let g = groups.entry(pt.group.as_str()).or_insert((0.0, 0.0, 0));
            g.0 += (s - pt.observed).abs();
            g.1 += s - pt.observed;
            g.2 += 1;
        }
    }
    // The API path (ruling (b)): how many points it gives a value for, and its largest relative difference from the
    // validation path's own Weinaug-Katz on the same phases.
    out.insert("api_points".into(), n_api as f64);
    out.insert("api_max_rel_diff".into(), max_rel);
    for (g, (a, b, n)) in groups {
        out.insert(format!("aad[{g}]"), a / n as f64);
        out.insert(format!("bias[{g}]"), b / n as f64);
    }
    Ok(out)
}
