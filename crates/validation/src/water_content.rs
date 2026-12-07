//! Water content of hydrocarbon gases and liquids in equilibrium with liquid water, from the engine's own Peng-Robinson
//! (database constants, the default PR1980 water alpha, one k_ij in both phases) and its two-phase PT flash; and the
//! one-parameter fit of the water / hydrocarbon k_ij to the measured data (owner's ruling, M4-0 step 1; D90).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Data: `validation/literature/water-content/water_content_data.csv` (owner's transcription of Olds 1942, Reamer
//! 1943, Kobayashi and Katz 1953, Reamer 1952: the data Soreide and Whitson 1992 fitted their k_NA to).

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, flash_pt};
use fs_thermo::{CubicEos, EosFamily};
use std::path::Path;

/// One measured point: the mole fraction of water in the hydrocarbon-rich phase at T, P.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    /// "methane", "ethane", "propane", "n-butane".
    pub system: String,
    pub source: String,
    pub t: f64,
    pub p: f64,
    pub y_water: f64,
}

/// The database name of a system in the data file.
pub fn compound(system: &str) -> Option<&'static str> {
    match system {
        "methane" => Some("Methane"),
        "ethane" => Some("Ethane"),
        "propane" => Some("Propane"),
        "n-butane" => Some("N-butane"),
        _ => None,
    }
}

/// The data file's rows, without the excluded ones.
pub fn load(path: &Path) -> Result<Vec<Point>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate().skip(1) {
        let f: Vec<&str> = line.splitn(8, ',').collect();
        if f.len() < 7 {
            return Err(format!("line {}: too few fields", n + 1));
        }
        if f.get(7).is_some_and(|note| note.contains("excluded")) {
            continue;
        }
        let num = |i: usize| {
            f[i].parse::<f64>()
                .map_err(|e| format!("line {} field {}: {e}", n + 1, i + 1))
        };
        out.push(Point {
            system: f[0].to_string(),
            source: f[1].to_string(),
            t: num(3)?,
            p: num(5)? * 1e3,
            y_water: num(6)?,
        });
    }
    Ok(out)
}

/// PR for water and one hydrocarbon with the database constants, the default water alpha and k_ij = `k`.
pub fn eos(system: &str, k: f64) -> Result<CubicEos, String> {
    let name = compound(system).ok_or_else(|| format!("unknown system '{system}'"))?;
    let set = ComponentSet::from_names(Database::builtin(), &["Water", name]).map_err(|e| e.to_string())?;
    let mut eos = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let mut config = eos.config().clone();
    config.kij.set(0, 1, k, 0.0, 0.0).map_err(|e| e.to_string())?;
    eos = CubicEos::new((0..2).map(|i| eos.constants(i)).collect(), config).map_err(|e| e.to_string())?;
    Ok(eos)
}

/// The engine's water mole fraction in the water-poor phase at the point's T and P, or `None` when the flash does
/// not give two phases at any feed. The feed's water fraction is 1 - f (1 - y_measured), f = 0.5, 0.2, 0.05, 0.01:
/// it must lie between the model's water content and pure water, and where the model's water content is well above
/// the measured one (water-rich gas at high T) the first feeds are single vapour, correctly. The equilibrium phases
/// do not depend on the feed inside the two-phase region.
pub fn model_y(eos: &CubicEos, pt: &Point) -> Option<f64> {
    for f in [0.5, 0.2, 0.05, 0.01] {
        let zw = 1.0 - f * (1.0 - pt.y_water);
        let Ok(r) = flash_pt(eos, pt.t, pt.p, &[zw, 1.0 - zw], &FlashOptions::default()) else {
            continue;
        };
        if r.phases.len() == 2 {
            return r.phases.iter().map(|ph| ph.x[0]).min_by(f64::total_cmp);
        }
    }
    None
}

/// Deviations of one system at k: 100 (y_model / y_measured - 1) per point, `None` where there are not two phases.
pub fn deviations(points: &[Point], system: &str, k: f64) -> Result<Vec<Option<f64>>, String> {
    let eos = eos(system, k)?;
    Ok(points
        .iter()
        .filter(|p| p.system == system)
        .map(|p| model_y(&eos, p).map(|y| 100.0 * (y / p.y_water - 1.0)))
        .collect())
}

/// Summary of the deviations: points, solved, AAD %, bias %, worst %.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Summary {
    pub points: usize,
    pub solved: usize,
    pub aad: f64,
    pub bias: f64,
    pub worst: f64,
}

pub fn summary(dev: &[Option<f64>]) -> Summary {
    let ok: Vec<f64> = dev.iter().flatten().copied().collect();
    let n = ok.len().max(1) as f64;
    Summary {
        points: dev.len(),
        solved: ok.len(),
        aad: ok.iter().map(|d| d.abs()).sum::<f64>() / n,
        bias: ok.iter().sum::<f64>() / n,
        worst: ok
            .iter()
            .copied()
            .fold(0.0, |w: f64, d| if d.abs() > w.abs() { d } else { w }),
    }
}

/// Least squares in ln y (the owner's objective): mean of ln(y_model / y_measured)^2; an unsolved point adds 1.
fn objective(points: &[Point], system: &str, k: f64) -> Result<f64, String> {
    let dev = deviations(points, system, k)?;
    let mut s = 0.0;
    for d in &dev {
        s += match d {
            Some(d) => {
                let l = fs_numerics::math::ln(1.0 + d / 100.0);
                l * l
            }
            None => 1.0,
        };
    }
    Ok(s / dev.len().max(1) as f64)
}

/// The fitted k_ij of one system: a grid of 0.01 from 0.40 to 0.65, then golden-section search to 1e-6 around the
/// best grid point.
pub fn fit(points: &[Point], system: &str) -> Result<f64, String> {
    let mut best = (f64::INFINITY, 0.0);
    for i in 0..=25 {
        let k = 0.40 + 0.01 * f64::from(i);
        let f = objective(points, system, k)?;
        if f < best.0 {
            best = (f, k);
        }
    }
    let (mut a, mut b) = (best.1 - 0.01, best.1 + 0.01);
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (objective(points, system, c)?, objective(points, system, d)?);
    while b - a > 1e-6 {
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - g * (b - a);
            fc = objective(points, system, c)?;
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + g * (b - a);
            fd = objective(points, system, d)?;
        }
    }
    Ok(0.5 * (a + b))
}
