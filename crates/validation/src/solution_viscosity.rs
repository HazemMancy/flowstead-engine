//! Target `transport.solution_viscosity` of V081 to V084: the liquid viscosity of solvents and their solutions (D179).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::Database;
use fs_transport::{PhaseState, TransportComponent, solution_viscosity};
use serde::Deserialize;
use serde_json::Value;

/// [label, T K, P Pa, mole fractions, viscosity Pa s or null].
type Point = (String, f64, f64, Vec<f64>, Option<f64>);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    compounds: Vec<String>,
    points: Vec<Point>,
}

/// The method on a phase of the given composition, without a flash: a measured solution loaded with gas is no equilibrium the engine finds. `viscosity[i]`, Pa s;
/// `n` the states with a value; over those with a reference `aad`, `bias` and `worst`, %, and `n_beyond_10`, `n_beyond_15`, `n_beyond_20`.
pub fn solution(input: &Value) -> Result<Outputs, String> {
    let inp: Input = serde_json::from_value(input.clone()).map_err(|e| format!("input: {e}"))?;
    let components = (inp.compounds.iter())
        .map(|n| {
            Database::builtin()
                .find(n)
                .map(TransportComponent::from_compound)
                .ok_or_else(|| format!("compound '{n}' is not in the database"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let (mut out, mut dev, mut n) = (Outputs::new(), Vec::new(), 0.0);
    for (i, (label, t, p, x, reference)) in inp.points.iter().enumerate() {
        if x.len() != components.len() {
            return Err(format!("{label}: composition and compounds differ in length"));
        }
        let st = PhaseState {
            t: *t,
            p: *p,
            x,
            components: &components,
            density: 1000.0,
            molar_mass: 0.03,
        };
        let v = solution_viscosity::viscosity(&st, true).ok_or_else(|| format!("{label}: no solution"))?;
        let Ok(v) = v else { continue };
        out.insert(format!("viscosity[{i}]"), v.value);
        n += 1.0;
        dev.extend(reference.map(|r| 100.0 * (v.value / r - 1.0)));
    }
    out.insert("n".into(), n);
    if !dev.is_empty() {
        let m = dev.len() as f64;
        out.insert("aad".into(), dev.iter().map(|d| d.abs()).sum::<f64>() / m);
        out.insert("bias".into(), dev.iter().sum::<f64>() / m);
        out.insert("worst".into(), dev.iter().fold(0.0, |a, d| a.max(d.abs())));
        for limit in [10.0, 15.0, 20.0] {
            let beyond = dev.iter().filter(|d| d.abs() > limit).count() as f64;
            out.insert(format!("n_beyond_{limit}"), beyond);
        }
    }
    Ok(out)
}
