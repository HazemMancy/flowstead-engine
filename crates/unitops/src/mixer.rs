//! Mixer (docs/M6-DESIGN.md 7.3). [`mix`] is also what a vessel with two feeds does (7.8).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The unit itself is not built yet: task M6-2.

use crate::fluid::{Fluid, FluidError, Hint, StateSpec};
use crate::registry::Module;
use crate::stream::{Flow, StreamState};
use crate::unit::{Port, UnitError};

pub const MODULE: Module = Module::stub(
    "M6-2",
    &[
        Port::inlet(0, "inlet 1"),
        Port::inlet(1, "inlet 2").and_more(),
        Port::outlet(0, "outlet"),
    ],
    |_| Err(UnitError::NotBuilt("M6-2")),
);

/// Streams mixed without heat or work, at the lowest pressure of those that flow: component flows and enthalpy add, and a PH flash gives
/// the state. `hint`: a warm start; without one the search starts at the flow-weighted mean temperature.
///
/// Streams with zero flow are left out. If nothing flows, a lone stream passes with its state, and several leave no composition: the
/// result is empty.
pub fn mix(fluid: &dyn Fluid, inlets: &[&StreamState], hint: Option<&Hint>) -> Result<StreamState, UnitError> {
    let mut flowing = Vec::with_capacity(inlets.len());
    for &s in inlets {
        let f = s
            .flow()
            .ok_or_else(|| UnitError::Infeasible("an inlet has no flow".into()))?;
        if f.amount != 0.0
            && let Some(st) = s.state()
        {
            flowing.push((f, st));
        }
    }
    let lowest = |p: &mut dyn Iterator<Item = f64>| p.fold(f64::INFINITY, f64::min);
    if flowing.is_empty() {
        let mut still = inlets.iter().copied().filter(|s| s.state().is_some());
        return match (still.next(), still.next()) {
            (Some(one), None) => Ok(one.clone()),
            (first, _) => first
                .or(inlets.first().copied())
                .map(|s| StreamState::Empty {
                    t: s.t(),
                    p: lowest(&mut inlets.iter().map(|q| q.p())),
                })
                .ok_or_else(|| UnitError::Infeasible("no stream to mix".into())),
        };
    }
    let mut n = vec![0.0; fluid.n_components()];
    let mut flow = Flow {
        molar: 0.0,
        amount: 0.0,
    };
    let (mut h, mut t) = (0.0, 0.0);
    for (f, st) in &flowing {
        flow.molar += f.molar;
        flow.amount += f.amount;
        for (ni, zi) in n.iter_mut().zip(&st.z) {
            *ni += f.amount * zi;
        }
        h += f.amount * st.h.clone().map_err(FluidError::NoEnergy)?;
        t += f.amount * st.t;
    }
    let total: f64 = n.iter().sum();
    let z: Vec<f64> = n.iter().map(|x| x / total).collect();
    let start = Hint {
        t: Some(t / flow.amount),
        k: None,
    };
    let spec = StateSpec::Ph {
        p: lowest(&mut flowing.iter().map(|(_, s)| s.p)),
        h: h / flow.amount,
    };
    let state = fluid.flash(spec, &z, Some(hint.unwrap_or(&start)))?;
    Ok(StreamState::new(Some(flow), state))
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;
    use crate::example;
    use crate::fluid::steam::SteamFluid;

    const IN1: [f64; 4] = [0.75, 0.12, 0.08, 0.05];
    const IN2: [f64; 4] = [0.10, 0.20, 0.35, 0.35];

    /// docs/M6-DESIGN.md 14.1 (`units1.py`), limit 1e-8 as V106 will have it.
    #[test]
    fn example_14_1() {
        let f = example::fluid();
        let a = example::stream(&f, 30.0, &IN1, 303.15, 3.0e6);
        let b = example::stream(&f, 10.0, &IN2, 263.15, 3.2e6);
        let close = |x: f64, y: f64| assert!((x / y - 1.0).abs() < 1e-8, "{x} {y}");
        close(a.state().unwrap().h.clone().unwrap(), -761.073_183);
        close(b.state().unwrap().h.clone().unwrap(), -19_704.618_211);
        let m = mix(&f, &[&a, &b], None).unwrap();
        let s = m.state().unwrap();
        close(s.t, 282.526_212);
        close(s.vapour_fraction, 0.766_574_98);
        close(s.h.clone().unwrap(), -5_496.959_440);
        assert_eq!(s.p.to_bits(), 3.0e6_f64.to_bits());
        for (z, want) in s.z.iter().zip([0.5875, 0.14, 0.1475, 0.125]) {
            assert!((z - want).abs() < 1e-15);
        }
        assert_eq!(m.flow().unwrap().molar.to_bits(), 40.0_f64.to_bits());
        // The other order: rounding only.
        let n = mix(&f, &[&b, &a], None).unwrap();
        assert!((n.t() - m.t()).abs() < 1e-9);
    }

    #[test]
    fn limiting_cases() {
        let f = example::fluid();
        let a = example::stream(&f, 30.0, &IN1, 303.15, 3.0e6);
        let still = example::stream(&f, 0.0, &IN2, 263.15, 1.0e6);
        let empty = StreamState::Empty { t: 250.0, p: 2.0e6 };
        // One that flows, beside one that does not and an empty one: itself, at its own pressure.
        let m = mix(&f, &[&still, &a, &empty], None).unwrap();
        assert!((m.t() - 303.15).abs() < 1e-6 && m.p() == 3.0e6);
        assert_eq!(m.flow(), a.flow());
        // Two equal streams.
        let m = mix(&f, &[&a, &a], None).unwrap();
        assert!((m.t() - 303.15).abs() < 1e-6 && m.flow().unwrap().molar == 60.0);
        // Nothing flows.
        assert_eq!(mix(&f, &[&still, &empty], None).unwrap(), still);
        assert_eq!(
            mix(&f, &[&empty, &empty], None).unwrap(),
            StreamState::Empty { t: 250.0, p: 2.0e6 }
        );
        assert_eq!(
            mix(&f, &[&still, &still], None).unwrap(),
            StreamState::Empty { t: 263.15, p: 1.0e6 }
        );
        assert!(mix(&f, &[], None).is_err());
        let unknown = StreamState::new(None, a.state().unwrap().clone());
        assert!(mix(&f, &[&a, &unknown], None).is_err());
    }

    /// Per kilogram: hot and cold water, the enthalpy by hand.
    #[test]
    fn steam_mixes_by_mass() {
        let f = SteamFluid::new("Water".into());
        let hot = example::stream(&f, 100.0, &[1.0], 450.0, 5e5);
        let cold = example::stream(&f, 300.0, &[1.0], 300.0, 6e5);
        let m = mix(&f, &[&hot, &cold], None).unwrap();
        let h = |s: &StreamState| s.state().unwrap().h.clone().unwrap();
        assert!((h(&m) / (0.25 * h(&hot) + 0.75 * h(&cold)) - 1.0).abs() < 1e-12);
        assert!(m.p() == 5e5);
    }
}
