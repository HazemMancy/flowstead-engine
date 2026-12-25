//! Target `flash.glycols` of V085 to V092: ethylene, diethylene, triethylene and propylene glycol against measurement (D180), through the
//! package a user gets by default (Peng-Robinson, the database's constants and k_ij, COSTALD density).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use crate::water_dew::package;
use fs_flash::{FlashOptions, SaturationOptions, flash_p_vf, flash_pt, pure_saturation};
use fs_thermo::{CubicPackage, PhaseLabel, RootChoice};
use serde::Deserialize;
use serde_json::Value;

/// [label, T K, P Pa, mole fraction, measured value].
type Point = (String, f64, f64, f64, f64);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    /// What the points hold; see [`value`].
    kind: String,
    compounds: Vec<String>,
    #[serde(default)]
    points: Vec<Point>,
    /// For `dried_gas_*`: the gas charged, mole fractions of the compounds before water and the glycol (the last two).
    #[serde(default)]
    gas: Vec<f64>,
}

/// How a deviation is stated: in % of the measured value, or as the plain difference.
fn relative(kind: &str) -> bool {
    !matches!(kind, "bubble_t" | "bubble_y" | "water_activity")
}

/// The engine's value for one point. Compounds: the first is the one of the mole fraction `x`, the second (if any) the rest.
/// - `vapour_pressure`: of the pure compound at T, Pa. `heat_of_vaporisation`: at T on its saturation line, J/mol.
/// - `bubble_t`, `bubble_y`: temperature and vapour fraction of the first compound at the bubble point at P.
/// - `water_activity`: against pure liquid water at 1 bar; at x = 0 the activity coefficient at infinite dilution.
/// - `solubility`: mole fraction of the first compound (a gas) in the liquid at T, P.
/// - `water_in_gas`: of the second compound (water) in the first (the gas) above a liquid with the ratio x of water to the third.
/// - `liquid_cp`: J/(mol K). `liquid_density`: kg/m3.
fn value(kind: &str, pkg: &CubicPackage, t: f64, p: f64, x: f64) -> Result<f64, String> {
    let e = |e: &dyn std::fmt::Display| e.to_string();
    let z: Vec<f64> = if pkg.eos.len() == 1 {
        vec![1.0]
    } else {
        vec![x, 1.0 - x]
    };
    match kind {
        "vapour_pressure" => Ok(pure_saturation(&pkg.eos, t, 0).map_err(|m| e(&m))?.ok_or("above Tc")?.p),
        "heat_of_vaporisation" => {
            let p = pure_saturation(&pkg.eos, t, 0).map_err(|m| e(&m))?.ok_or("above Tc")?.p;
            let h = |r| pkg.phase_props(t, p, &z, r).map(|s| s.h).map_err(|m| e(&m));
            Ok(h(RootChoice::Vapour)? - h(RootChoice::Liquid)?)
        }
        "bubble_t" | "bubble_y" => {
            let s = flash_p_vf(&pkg.eos, p, 0.0, &z, &SaturationOptions::default()).map_err(|m| e(&m))?;
            Ok(if kind == "bubble_t" {
                s.primary.t
            } else {
                s.primary.y[0]
            })
        }
        "water_activity" => {
            let ln = |x: &[f64]| {
                pkg.eos
                    .eval(t, 1e5, x, RootChoice::Liquid)
                    .map(|s| s.ln_phi[0])
                    .map_err(|m| e(&m))
            };
            let gamma = fs_numerics::math::exp(ln(&z)? - ln(&[1.0, 0.0])?);
            Ok(if x == 0.0 { gamma } else { x * gamma })
        }
        "solubility" => {
            // Any feed that gives two phases; the liquid is the phase richest in the glycol.
            for feed in [0.5, 0.8, 0.95] {
                let r = flash_pt(&pkg.eos, t, p, &[feed, 1.0 - feed], &FlashOptions::default()).map_err(|m| e(&m))?;
                if r.phases.len() > 1 {
                    return Ok(r.phases.iter().map(|ph| ph.x[0]).fold(1.0, f64::min));
                }
            }
            Err("one phase".into())
        }
        "water_in_gas" => {
            // Little gas over much liquid, so the liquid keeps its measured composition.
            let feed = [0.1, 0.9 * x, 0.9 * (1.0 - x)];
            let r = flash_pt(&pkg.eos, t, p, &feed, &FlashOptions::default()).map_err(|m| e(&m))?;
            let gas = r.phases.iter().find(|ph| ph.x[0] > 0.5).ok_or("no gas")?;
            Ok(gas.x[1])
        }
        "liquid_cp" => Ok(pkg.phase_props(t, p, &z, RootChoice::Liquid).map_err(|m| e(&m))?.cp),
        "liquid_density" => Ok(pkg
            .phase_props_as(t, p, &z, RootChoice::Liquid, PhaseLabel::Liquid)
            .map_err(|m| e(&m))?
            .density),
        k => Err(format!("unknown kind '{k}'")),
    }
}

/// `dried_gas_water` (mole ppm in the gas) and `dried_gas_dissolved` (all gases in the liquid, mole fraction): the cell of Qvistgaard et al. 2023, 50 ml
/// (56 g) of glycol with the mass % `w` of water and 250 ml of gas at T, P, Z 0.85.
fn dried_gas(kind: &str, pkg: &CubicPackage, gas: &[f64], t: f64, p: f64, w: f64) -> Result<f64, String> {
    let n = pkg.eos.len();
    if gas.len() + 2 != n {
        return Err("gas: one mole fraction for each compound but water and the glycol".into());
    }
    let m = |i: usize| pkg.set.get(i).map_or(0.0, |c| c.molar_mass.value);
    let charged = p * 250e-6 / (0.85 * fs_numerics::consts::R * t);
    let mut z: Vec<f64> = gas.iter().map(|y| y * charged).collect();
    z.push(0.056 * w / 100.0 / m(n - 2));
    z.push(0.056 * (1.0 - w / 100.0) / m(n - 1));
    let sum: f64 = z.iter().sum();
    z.iter_mut().for_each(|v| *v /= sum);
    let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).map_err(|e| e.to_string())?;
    let most = |i: usize| {
        r.phases
            .iter()
            .max_by(|a, b| a.x[i].total_cmp(&b.x[i]))
            .ok_or("no phase")
    };
    Ok(if kind == "dried_gas_water" {
        let vapour = r
            .phases
            .iter()
            .min_by(|a, b| a.x[n - 1].total_cmp(&b.x[n - 1]))
            .ok_or("no phase")?;
        1e6 * vapour.x[n - 2]
    } else {
        let liquid = most(n - 1)?;
        1.0 - liquid.x[n - 2] - liquid.x[n - 1]
    })
}

/// States with two liquids, each more than 10 mol % of the second compound, over 250 to 480 K in 10 K steps, 1, 10 and 100 bar and
/// twelve compositions: a glycol and water, or a gas and a glycol, have none in reality.
fn false_splits(pkg: &CubicPackage) -> Result<f64, String> {
    let mut n = 0.0;
    for k in 0..24 {
        let t = 250.0 + 10.0 * f64::from(k);
        for p in [1e5, 1e6, 1e7] {
            for x in [0.02, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.98] {
                let r = flash_pt(&pkg.eos, t, p, &[x, 1.0 - x], &FlashOptions::default()).map_err(|m| m.to_string())?;
                let liquids = r.phases.iter().filter(|ph| ph.eval.z < 0.3).count();
                if liquids > 1 {
                    n += 1.0;
                }
            }
        }
    }
    Ok(n)
}

/// `n` points with a value; over them `aad`, `bias` and `worst`, in % or in the unit of the point (kelvin, mole fraction, activity).
/// Kind `false_splits`: `n_split`, the states with two liquids.
pub fn glycols(input: &Value) -> Result<Outputs, String> {
    let inp: Input = serde_json::from_value(input.clone()).map_err(|e| format!("input: {e}"))?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let pkg = package(&names)?;
    let mut out = Outputs::new();
    if inp.kind == "false_splits" {
        out.insert("n_split".into(), false_splits(&pkg)?);
        return Ok(out);
    }
    let mut dev = Vec::with_capacity(inp.points.len());
    for (i, (label, t, p, x, measured)) in inp.points.iter().enumerate() {
        let v = if inp.kind.starts_with("dried_gas") {
            dried_gas(&inp.kind, &pkg, &inp.gas, *t, *p, *x)
        } else {
            value(&inp.kind, &pkg, *t, *p, *x)
        }
        .map_err(|e| format!("{label}: {e}"))?;
        out.insert(format!("value[{i}]"), v);
        dev.push(if relative(&inp.kind) {
            100.0 * (v / measured - 1.0)
        } else {
            v - measured
        });
    }
    let n = dev.len() as f64;
    out.insert("n".into(), n);
    out.insert("aad".into(), dev.iter().map(|d| d.abs()).sum::<f64>() / n);
    out.insert("bias".into(), dev.iter().sum::<f64>() / n);
    out.insert("worst".into(), dev.iter().fold(0.0, |a: f64, d| a.max(d.abs())));
    Ok(out)
}
