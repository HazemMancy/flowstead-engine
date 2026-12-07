//! Targets of the liquid-viscosity cases V057 (Lohrenz-Bray-Clark) and V058 (Pedersen corresponding states), task
//! M5-2 (D144).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::{Database, PedersenSet, pedersen_c7plus};
use fs_transport::liquid_viscosity::{LiquidComponent, jst_residual, lbc, methane, pedersen_cs};
use serde::Deserialize;
use serde_json::{Value, json};

const ATM: f64 = 101_325.0;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

/// A database compound by name, or a C7+ fraction by its molar mass (kg/kmol) and density at 15 C (kg/m3),
/// characterised by Pedersen Eqs. 5.1 to 5.5, Peng-Robinson set (D69).
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Comp {
    name: String,
    #[serde(default)]
    molar_mass: Option<f64>,
    #[serde(default)]
    rho15: Option<f64>,
}

fn component(c: &Comp) -> Result<LiquidComponent, String> {
    match (c.molar_mass, c.rho15) {
        (Some(m), Some(r)) => {
            let p = pedersen_c7plus(PedersenSet::PengRobinson, m, r).map_err(|e| format!("{}: {e:?}", c.name))?;
            Ok(LiquidComponent {
                tc: p.tc,
                pc: p.pc,
                molar_mass: m * 1e-3,
                vc: None,
            })
        }
        (None, None) => {
            let d = Database::builtin()
                .find(&c.name)
                .ok_or_else(|| format!("compound '{}' is not in the database", c.name))?;
            Ok(LiquidComponent {
                tc: d.tc.value,
                pc: d.pc.value,
                molar_mass: d.molar_mass.value,
                vc: d.vc.map(|v| v.value),
            })
        }
        _ => Err(format!("{}: give both molarMass and rho15, or neither", c.name)),
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct ViscosityInput {
    /// "pedersenCs" | "lbc".
    method: String,
    components: Vec<Comp>,
    /// Mole fractions or percentages; normalised here.
    composition: Vec<f64>,
    /// (T K, P Pa) states.
    points: Vec<[f64; 2]>,
}

/// Viscosity, mPa s, at each point: `viscosity(T K, P Pa)`. Pedersen CS takes the composition as the phase (the
/// cases use single-phase states only). LBC takes the engine's reported liquid density (PR, COSTALD, D8; D141 Q4),
/// for database compounds only.
pub fn liquid_viscosity(input: &Value) -> Result<Outputs, String> {
    let inp: ViscosityInput = parse(input)?;
    if inp.components.len() != inp.composition.len() || inp.components.is_empty() {
        return Err("components and composition differ in length".into());
    }
    let sum: f64 = inp.composition.iter().sum();
    let x: Vec<f64> = inp.composition.iter().map(|v| v / sum).collect();
    let comps = inp.components.iter().map(component).collect::<Result<Vec<_>, _>>()?;
    let mut out = Outputs::new();
    for [t, p] in inp.points {
        let v = match inp.method.as_str() {
            "pedersenCs" => pedersen_cs(t, p, &x, &comps).map_err(|e| e.text())?.value,
            "lbc" => {
                let cubic = json!({
                    "model": { "eos": "PR", "kij": [] },
                    "components": inp.components.iter().map(|c| json!({ "name": c.name })).collect::<Vec<_>>(),
                    "composition": x,
                    "state": { "t": t, "p": p },
                    "root": "liquid",
                });
                let d = crate::targets::thermo_liquid_density(&cubic)?;
                let rho = d.get("density_costald").copied().ok_or("no COSTALD density")?;
                let mw: f64 = x.iter().zip(&comps).map(|(a, c)| a * c.molar_mass).sum();
                lbc(t, p, &x, &comps, rho / mw).map_err(|e| e.text())?.value
            }
            m => return Err(format!("unknown method '{m}'")),
        };
        out.insert(format!("viscosity(T {t} K, P {p} Pa)"), v * 1e3);
    }
    Ok(out)
}

/// [JST62] Eq. 8: `residual_x1e5(<rho_r>)` = (mu - mu*) xi x 1e5 at each reduced density of the input list.
pub fn lbc_residual(input: &Value) -> Result<Outputs, String> {
    let r: Vec<f64> = parse(&input["rhoR"])?;
    Ok(r.iter()
        .map(|v| (format!("residual_x1e5({v})"), jst_residual(*v) * 1e5))
        .collect())
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct MethaneInput {
    /// (T K, rho mol/L) states.
    densities: Vec<[f64; 2]>,
    /// (T K, P Pa) states for the database methane against the reference (D144 Q6).
    states: Vec<[f64; 2]>,
}

/// The methane reference: `bwr_pc_atm` (BWR at [HMH75]'s Tc, rho_c), `viscosity_uP(T K, rho mol/L)` by [HMH75]
/// Eq. 1 at a given density, and `db_methane_rel(T K, P Pa)`: Pedersen CS on the database methane over the
/// reference correlation, minus one.
pub fn methane_reference(input: &Value) -> Result<Outputs, String> {
    let inp: MethaneInput = parse(input)?;
    let mut out = Outputs::new();
    out.insert(
        "bwr_pc_atm".into(),
        methane::pressure(methane::RHO_C_MOL_L, methane::TC),
    );
    for [t, r] in inp.densities {
        out.insert(
            format!("viscosity_uP(T {t} K, rho {r} mol/L)"),
            methane::viscosity_hmh75(r * methane::M * 1e-3, t),
        );
    }
    let db = component(&Comp {
        name: "methane".into(),
        molar_mass: None,
        rho15: None,
    })?;
    for [t, p] in inp.states {
        let v = pedersen_cs(t, p, &[1.0], &[db]).map_err(|e| e.text())?.value;
        let rho = methane::density(t, p / ATM).map_err(|e| e.text())? * methane::M * 1e-3;
        let r = methane::viscosity_pf87(rho, t) * 1e-7;
        out.insert(format!("db_methane_rel(T {t} K, P {p} Pa)"), v / r - 1.0);
    }
    Ok(out)
}
