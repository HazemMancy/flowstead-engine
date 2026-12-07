//! Validation targets of the water dew point (task M4-3, D111; THERMO-DESIGN 9 "Water dew point", D95).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! - `flash.water_dew_round_trip` (V047): every V042 point is a gas (or hydrocarbon liquid) saturated with water.
//!   (a) Identity: the water fraction of the water-poor phase of the two-phase PT flash at the point's T, P (as
//!   V042) has its dew temperature at that P equal to T. (b) Consistency with the data (the points the k_ij were
//!   fitted to, so not independent): the dew temperature at the measured water fraction against the measured T.
//! - `flash.water_dew_t` (V048 part 1): dew temperatures, and frost points below 0 C, of given wet feeds.
//! - `flash.water_content_sat` (V048 part 2): saturated water contents of given dry gases.
//! - `flash.water_content_units` (V049, R15): the engine's mg/Sm3 and lb/MMscf from given mole fractions.
//! - `flash.water_content_nm3` (V049 part 4, D121): the engine's mg/Nm3 (DIN 1343) from given mole fractions.

use crate::targets::Outputs;
use crate::water_content::{Point, compound, model_y};
use fs_components::{ComponentSet, Database};
use fs_flash::{
    ISO_13443, STD_60F, WaterDewOptions, WaterHandling, lb_per_mmscf, mg_per_nm3, mg_per_sm3, water_content,
    water_dew_t,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosConfig, EosFamily, HydrocarbonKij, WaterKij, database_kij_with};
use serde::Deserialize;
use serde_json::Value;

/// PR with the database constants and the database k_ij (hydrocarbon pairs and the D90 water pairs).
pub fn package(names: &[&str]) -> Result<CubicPackage, String> {
    let set = ComponentSet::from_names(Database::builtin(), names).map_err(|e| e.to_string())?;
    let base = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let kij = database_kij_with(&set, HydrocarbonKij::default(), WaterKij::Engine)
        .map_err(|e| e.to_string())?
        .matrix;
    let config = EosConfig {
        kij,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).map_err(|e| e.to_string())?;
    Ok(CubicPackage::new(set, eos, Basis::default()))
}

fn handling(h: Option<&str>) -> Result<WaterHandling, String> {
    match h {
        None | Some("rigorous") => Ok(WaterHandling::Rigorous),
        Some("free_water") => Ok(WaterHandling::FreeWater),
        Some(o) => Err(format!("unknown waterHandling '{o}'")),
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RoundTripInput {
    system: String,
    points: Vec<[f64; 3]>,
}

/// V047. Outputs `points`; `identity_solved` and `identity_max` (K, the largest |T_dew(y_flash) - T|); `solved`,
/// `t_aad`, `t_bias`, `t_worst` (K, T_dew(y_measured) - T_measured).
pub fn round_trip(input: &Value) -> Result<Outputs, String> {
    let inp: RoundTripInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let name = compound(&inp.system).ok_or_else(|| format!("unknown system '{}'", inp.system))?;
    let pkg = package(&["Water", name])?;
    let o = WaterDewOptions::default();
    let dew = |y: f64, p: f64| water_dew_t(&pkg, p, &[y, 1.0 - y], WaterHandling::Rigorous, &o).map(|r| r.dew.t);
    let (mut id_solved, mut id_max) = (0usize, 0.0f64);
    let mut dev = Vec::new();
    for &[t, p, y] in &inp.points {
        let pt = Point {
            system: inp.system.clone(),
            source: String::new(),
            t,
            p,
            y_water: y,
        };
        if let Some(ym) = model_y(&pkg.eos, &pt)
            && let Ok(td) = dew(ym, p)
        {
            id_solved += 1;
            id_max = id_max.max((td - t).abs());
        }
        if let Ok(td) = dew(y, p) {
            dev.push(td - t);
        }
    }
    let n = dev.len().max(1) as f64;
    Ok(Outputs::from([
        ("points".to_string(), inp.points.len() as f64),
        ("identity_solved".to_string(), id_solved as f64),
        ("identity_max".to_string(), id_max),
        ("solved".to_string(), dev.len() as f64),
        ("t_aad".to_string(), dev.iter().map(|d| d.abs()).sum::<f64>() / n),
        ("t_bias".to_string(), dev.iter().sum::<f64>() / n),
        (
            "t_worst".to_string(),
            dev.iter()
                .copied()
                .max_by(|a, b| a.abs().total_cmp(&b.abs()))
                .unwrap_or(0.0),
        ),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct DewInput {
    /// Database names; water among them.
    components: Vec<String>,
    water_handling: Option<String>,
    /// Wet feed and pressure, Pa.
    points: Vec<DewPoint>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DewPoint {
    z: Vec<f64>,
    p: f64,
}

/// V048 part 1. `t_dew[i]` (K) for every point; `t_frost[i]` (K) where the frost point is reported.
pub fn dew_t(input: &Value) -> Result<Outputs, String> {
    let inp: DewInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let names: Vec<&str> = inp.components.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let h = handling(inp.water_handling.as_deref())?;
    let o = WaterDewOptions::default();
    let mut out = Outputs::new();
    for (i, pt) in inp.points.iter().enumerate() {
        let r = water_dew_t(&pkg, pt.p, &pt.z, h, &o).map_err(|e| format!("point {i}: {e}"))?;
        out.insert(format!("t_dew[{i}]"), r.dew.t);
        if let Some(f) = r.frost {
            out.insert(format!("t_frost[{i}]"), f.t);
        }
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct ContentInput {
    components: Vec<String>,
    water_handling: Option<String>,
    /// Dry gas (the water entry is ignored).
    dry: Vec<f64>,
    /// T (K), P (Pa).
    points: Vec<[f64; 2]>,
}

/// V048 part 2. `y[i]`, `mg_per_sm3[i]` (ISO 13443), `lb_per_mmscf[i]` (60 F, 14.696 psia).
pub fn content(input: &Value) -> Result<Outputs, String> {
    let inp: ContentInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let names: Vec<&str> = inp.components.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let h = handling(inp.water_handling.as_deref())?;
    let o = WaterDewOptions::default();
    let mut out = Outputs::new();
    for (i, &[t, p]) in inp.points.iter().enumerate() {
        let r = water_content(&pkg, t, p, &inp.dry, h, &o).map_err(|e| format!("point {i}: {e}"))?;
        out.insert(format!("y[{i}]"), r.liquid.y);
        out.insert(format!("mg_per_sm3[{i}]"), r.liquid.mg_per_sm3);
        out.insert(format!("lb_per_mmscf[{i}]"), r.liquid.lb_per_mmscf);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct UnitsInput {
    /// Molar mass of water, g/mol (HYSYS's, R12).
    mw: f64,
    /// Water mole fractions, each with its own output index.
    y: Vec<f64>,
}

/// V049 (R15). `mg_per_sm3[i]` (ISO 13443) and `lb_per_mmscf[i]` (60 F, 14.696 psia) of `y[i]` mol water per mol of
/// gas, with the given water molar mass: the engine's units from HYSYS's own mole fractions (wet-gas basis, D113).
pub fn content_units(input: &Value) -> Result<Outputs, String> {
    let inp: UnitsInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let mut out = Outputs::new();
    for (i, &y) in inp.y.iter().enumerate() {
        out.insert(format!("mg_per_sm3[{i}]"), mg_per_sm3(y, inp.mw, ISO_13443));
        out.insert(format!("lb_per_mmscf[{i}]"), lb_per_mmscf(y, inp.mw, STD_60F));
    }
    Ok(out)
}

/// V049 part 4 (R15, D121). `mg_per_nm3[i]` (0 C, 101.325 kPa, DIN 1343) of `y[i]` mol water per mol of gas, with the
/// given water molar mass.
pub fn content_nm3(input: &Value) -> Result<Outputs, String> {
    let inp: UnitsInput = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let mut out = Outputs::new();
    for (i, &y) in inp.y.iter().enumerate() {
        out.insert(format!("mg_per_nm3[{i}]"), mg_per_nm3(y, inp.mw));
    }
    Ok(out)
}
