//! V072 (task D164): the density of phases with pseudo-components against the density they are defined by and against
//! measured densities, through the API's own package.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_api::contract::Flowsheet;
use fs_components::{Characterisation, HypotheticalSpec, characterise};
use fs_flash::{SaturationOptions, flash_t_vf};
use fs_thermo::{CubicPackage, RootChoice};
use serde::Deserialize;
use serde_json::{Value, json};

const T_60F: f64 = (60.0 - 32.0) / 1.8 + 273.15;
const RHO_W: f64 = 999.016;
const R: f64 = 8.314_462_618_153_24;

/// One pseudo-component by its boiling point, molar mass and density: at 15 C (kg/m3) or as SG 60 F / 60 F.
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Single {
    tb_k: f64,
    molar_mass: f64,
    rho15: Option<f64>,
    sg: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Fluid {
    name: String,
    package: String,
    /// Exactly one of the three.
    single: Option<Single>,
    assay: Option<Value>,
    /// The assay's bulk SG is its density at 15 C over 1000 kg/m3: each cut's density is then given at 15 C.
    #[serde(default)]
    #[serde(rename = "datum15c")]
    datum_15c: bool,
    characterize_fluid: Option<Value>,
    /// Database compounds and amounts added to `single` (a live oil with one plus fraction, whose amount is
    /// `pseudoAmount`).
    #[serde(default)]
    with: Vec<(String, f64)>,
    pseudo_amount: Option<f64>,
    /// Measured: (K, MPa, kg/m3).
    #[serde(default)]
    density: Vec<(f64, f64, f64)>,
    /// Measured: (K, MPa, Z).
    #[serde(default)]
    z_factor: Vec<(f64, f64, f64)>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Input {
    fluids: Vec<Fluid>,
    /// Report the errors of all fluids together only (kg/m3), under this name.
    group: Option<String>,
}

fn call(method: &str, q: &Value) -> Result<Value, String> {
    let v: Value = serde_json::from_str(&fs_api::handle(method, &q.to_string())).map_err(|e| e.to_string())?;
    if v["error"].is_null() {
        Ok(v["result"].clone())
    } else {
        Err(v["error"].to_string())
    }
}

/// The package and composition, and the bulk SG of an assay.
fn build(f: &Fluid) -> Result<(CubicPackage, Vec<f64>, Option<f64>), String> {
    let (fs, z, sg) = match (&f.single, &f.assay, &f.characterize_fluid) {
        (Some(s), None, None) => {
            let sg = match (s.rho15, s.sg) {
                (Some(r), None) => r / fs_components::fluid::SG_DIVISOR,
                (None, Some(sg)) => sg,
                _ => return Err("give rho15 or sg".into()),
            };
            let c = characterise(
                &HypotheticalSpec {
                    name: "X".into(),
                    nbp: Some(s.tb_k),
                    molar_mass: Some(s.molar_mass),
                    sg: Some(sg),
                    ..Default::default()
                },
                Characterisation::default(),
                0,
            )
            .map_err(|e| e.to_string())?
            .compound;
            let h = json!([{"name": "X", "normalBoilingPoint": s.tb_k, "molecularWeight": s.molar_mass,
                "specificGravity": sg, "density15c": s.rho15, "criticalTemperature": c.tc.value,
                "criticalPressure": c.pc.value, "acentricFactor": c.omega.value,
                "criticalVolume": c.vc.ok_or("no Vc")?.value, "carbonNumber": 10.0}]);
            let mut names: Vec<String> = f.with.iter().map(|w| w.0.clone()).collect();
            names.push("X".into());
            let mut z: Vec<f64> = f.with.iter().map(|w| w.1).collect();
            z.push(f.pseudo_amount.unwrap_or(1.0));
            let total = fs_numerics::sum(&z);
            (
                json!({"propertyPackage": f.package, "compounds": names, "hypotheticals": h}),
                z.iter().map(|x| x / total).collect(),
                None,
            )
        }
        (None, a, c) => {
            let r = match (a, c) {
                (Some(q), None) => call("assay", q)?,
                (None, Some(q)) => call("characterizeFluid", q)?,
                _ => return Err("give one of single, assay, characterizeFluid".into()),
            };
            let comp = r["composition"].as_object().ok_or("no composition")?;
            let z = comp.values().filter_map(Value::as_f64).collect();
            let sg = a.as_ref().and(r["specificGravity"].as_f64());
            let mut hypotheticals = r["hypotheticals"].clone();
            if f.datum_15c {
                for h in hypotheticals.as_array_mut().into_iter().flatten() {
                    let sg = h["specificGravity"].as_f64().ok_or("no SG")?;
                    h["density15c"] = json!(sg * fs_components::fluid::SG_DIVISOR);
                }
            }
            (
                json!({"propertyPackage": f.package, "compounds": comp.keys().collect::<Vec<_>>(),
                    "hypotheticals": hypotheticals}),
                z,
                sg,
            )
        }
        _ => return Err("give one of single, assay, characterizeFluid".into()),
    };
    let fs: Flowsheet = serde_json::from_value(fs).map_err(|e| e.to_string())?;
    Ok((fs_api::package(&fs)?, z, sg))
}

/// Density of the whole fluid as the one dense phase it was measured as, kg/m3.
fn density(p: &CubicPackage, z: &[f64], t: f64, pr: f64) -> Result<f64, String> {
    // The bubble pressure matters to the default method only; a phase with pseudo-components does not use it.
    let bubble = if p.pseudo_density.is_some() {
        pr
    } else {
        flash_t_vf(&p.eos, t, 0.0, z, &SaturationOptions::default()).map_or(pr, |s| s.primary.p.min(pr))
    };
    p.phase_props_without_energy(t, pr, z, RootChoice::MinGibbs, None, Some(bubble))
        .map(|q| q.density)
        .map_err(|e| e.to_string())
}

/// - `sg_dev(f)`: an assay's density at 60 F and 1 atm over its bulk SG, minus 1.
/// - `aad_pct(f)`, `max_pct(f)`, `n(f)`: against the measured densities or Z-factors, percent of density.
/// - With `group`: `mean_kg_m3(g)`, `rms_kg_m3(g)`, `max_kg_m3(g)`, `n(g)` over every point of every fluid.
pub fn pseudo_density(input: &Value) -> Result<Outputs, String> {
    let inp = Input::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut o = Outputs::new();
    let mut all = Vec::new();
    for f in &inp.fluids {
        let e = |e: String| format!("{}: {e}", f.name);
        let (p, z, sg) = build(f).map_err(e)?;
        if inp.group.is_none()
            && let Some(sg) = sg
        {
            let d = density(&p, &z, T_60F, 101_325.0).map_err(e)?;
            o.insert(format!("sg_dev({})", f.name), (d / (sg * RHO_W) - 1.0).abs());
        }
        let m: f64 = fs_numerics::sum(
            &p.set
                .iter()
                .zip(&z)
                .map(|(c, x)| x * c.molar_mass.value)
                .collect::<Vec<_>>(),
        );
        let measured = f
            .density
            .iter()
            .copied()
            .chain(f.z_factor.iter().map(|&(t, q, zf)| (t, q, q * 1e6 * m / (zf * R * t))));
        let mut dev = Vec::new();
        for (t, q, want) in measured {
            let d = density(&p, &z, t, q * 1e6).map_err(e)?;
            dev.push(100.0 * (d / want - 1.0).abs());
            all.push(d - want);
        }
        if inp.group.is_none() && !dev.is_empty() {
            o.insert(
                format!("aad_pct({})", f.name),
                fs_numerics::sum(&dev) / dev.len() as f64,
            );
            o.insert(format!("max_pct({})", f.name), dev.iter().fold(0.0, |a, &b| a.max(b)));
            o.insert(format!("n({})", f.name), dev.len() as f64);
        }
    }
    if let Some(g) = &inp.group {
        let n = all.len() as f64;
        let sq: Vec<f64> = all.iter().map(|d| d * d).collect();
        o.insert(format!("mean_kg_m3({g})"), fs_numerics::sum(&all) / n);
        o.insert(format!("rms_kg_m3({g})"), (fs_numerics::sum(&sq) / n).sqrt());
        o.insert(
            format!("max_kg_m3({g})"),
            all.iter().fold(0.0_f64, |a, b| a.max(b.abs())),
        );
        o.insert(format!("n({g})"), n);
    }
    Ok(o)
}
