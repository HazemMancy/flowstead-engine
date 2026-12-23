//! V075 (D167): densities of dense phases against measured mixtures.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, flash_pt, stream_props_without_energy};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicEos, CubicPackage, EosFamily, LiquidDensityMethod, PhaseLabel, RootChoice};
use serde::Deserialize;
use serde_json::Value;

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Input {
    /// "pr" or "srk".
    package: String,
    compounds: Vec<String>,
    points: Vec<Point>,
    /// The points are liquids at their bubble pressure: one liquid phase of the composition given is evaluated, without a
    /// flash, and `rms_hysys` the same way.
    #[serde(default)]
    saturated: bool,
}

/// One measured point: K, Pa, kg/m3.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Point {
    t: f64,
    p: f64,
    rho: f64,
    x: Vec<f64>,
}

/// Outputs, in % of the measured density: `error[i]` per point, `rms`, `bias`, `max`; `*_hysys` the same with HYSYS's rule at
/// every temperature (`CostaldHysys`); `n_two_phase` points the EOS splits, which are left out.
pub fn measured(input: &Value) -> Result<Outputs, String> {
    let inp: Input = serde_json::from_value(input.clone()).map_err(|e| e.to_string())?;
    let family = match inp.package.as_str() {
        "pr" => EosFamily::PengRobinson,
        "srk" => EosFamily::Srk,
        o => return Err(format!("package '{o}'")),
    };
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let set = ComponentSet::from_names(Database::builtin(), &names).map_err(|e| e.to_string())?;
    let kij = fs_thermo::database_kij(&set, fs_thermo::HydrocarbonKij::default()).map_err(|e| e.to_string())?;
    let base = CubicEos::from_set(&set, family).map_err(|e| e.to_string())?;
    let config = fs_thermo::EosConfig {
        kij: kij.matrix,
        ..base.config().clone()
    };
    let eos = CubicEos::new((0..set.len()).map(|i| base.constants(i)).collect(), config).map_err(|e| e.to_string())?;
    let pkg = CubicPackage::new(set, eos, Basis::default());
    let mut hysys = pkg.clone();
    if let LiquidDensityMethod::Costald(c) = hysys.liquid_density {
        hysys.liquid_density = LiquidDensityMethod::CostaldHysys(c);
    }
    let mut out = Outputs::new();
    let (mut now, mut other, mut split) = (Vec::new(), Vec::new(), 0usize);
    for (i, q) in inp.points.iter().enumerate() {
        let sum = fs_numerics::sum(&q.x);
        let x: Vec<f64> = q.x.iter().map(|v| v / sum).collect();
        if inp.saturated {
            let error = |pkg: &CubicPackage| -> Result<f64, String> {
                let liquid = Some(PhaseLabel::Liquid);
                let p = pkg
                    .phase_props_without_energy(q.t, q.p, &x, RootChoice::Liquid, liquid, None)
                    .map_err(|e| e.to_string())?;
                Ok(100.0 * (p.density / q.rho - 1.0))
            };
            let e = error(&pkg)?;
            out.insert(format!("error[{i}]"), e);
            now.push(e);
            other.push(error(&hysys)?);
            continue;
        }
        let r = flash_pt(&pkg.eos, q.t, q.p, &x, &FlashOptions::default()).map_err(|e| e.to_string())?;
        if r.phases.len() != 1 {
            split += 1;
            continue;
        }
        let error = |pkg: &CubicPackage| -> Result<f64, String> {
            let s = stream_props_without_energy(pkg, &r).map_err(|e| e.to_string())?;
            Ok(100.0 * (s.phases[0].props.density / q.rho - 1.0))
        };
        let e = error(&pkg)?;
        out.insert(format!("error[{i}]"), e);
        now.push(e);
        other.push(error(&hysys)?);
    }
    if now.is_empty() {
        return Err("no single-phase point".into());
    }
    let n = now.len() as f64;
    let rms = |v: &[f64]| (fs_numerics::sum(&v.iter().map(|e| e * e).collect::<Vec<_>>()) / n).sqrt();
    out.insert("rms".into(), rms(&now));
    out.insert("rms_hysys".into(), rms(&other));
    let worst = |v: &[f64]| v.iter().fold(0.0, |m: f64, e| m.max(e.abs()));
    out.insert("bias".into(), fs_numerics::sum(&now) / n);
    out.insert("bias_hysys".into(), fs_numerics::sum(&other) / n);
    out.insert("max".into(), worst(&now));
    out.insert("max_hysys".into(), worst(&other));
    out.insert("n".into(), n);
    out.insert("n_two_phase".into(), split as f64);
    Ok(out)
}
