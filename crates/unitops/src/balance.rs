//! The balance every unit must close (docs/M6-DESIGN.md 5.3). The solver asserts it after each unit.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::fluid::{AmountBasis, Fluid};
use crate::stream::StreamState;
use crate::unit::{UnitError, UnitInput, UnitOutput};

/// Component flows, relative.
const MATERIAL: f64 = 1e-12;
/// Per unit of amount and of `max(1, abs(h))`: twice what a PH flash may legally leave (1e-7).
const FLASH: f64 = 2e-7;
/// Rounding of the sum itself, relative to the sum of its terms.
const ROUNDING: f64 = 1e-12;

fn streams(s: &[Option<StreamState>]) -> impl Iterator<Item = &StreamState> {
    s.iter().flatten()
}

/// Whether what enters leaves. Streams without a flow cannot be summed and are not judged; an energy balance needs every enthalpy.
pub fn check(i: &UnitInput, o: &UnitOutput) -> Result<(), UnitError> {
    let all = || streams(i.inlets).chain(streams(&o.outlets));
    if o.outlets.iter().any(Option::is_none) || all().any(|s| s.flow().is_none()) {
        return Ok(());
    }
    let amount = |s: &StreamState| s.flow().map_or(0.0, |f| f.amount);
    let of = |s: &StreamState, c: usize| match s.state() {
        Some(st) => amount(s) * st.z.get(c).copied().unwrap_or(0.0),
        None => 0.0,
    };
    for c in 0..i.fluid.n_components() {
        let a: f64 = streams(i.inlets).map(|s| of(s, c)).sum();
        let b: f64 = streams(&o.outlets).map(|s| of(s, c)).sum();
        if !((a - b).abs() <= MATERIAL * a.abs().max(b.abs())) {
            return Err(UnitError::Balance(format!(
                "{} in {a:e}, out {b:e} {}",
                i.fluid.component(c),
                unit(i.fluid)
            )));
        }
    }
    let (mut sum, mut terms, mut room) = (0.0, 0.0, 0.0);
    for (sign, list) in [(1.0, i.inlets), (-1.0, &o.outlets[..])] {
        for s in streams(list) {
            let Some(st) = s.state() else { continue };
            let Ok(h) = st.h else { return Ok(()) };
            let e = amount(s) * h;
            sum += sign * e;
            terms += e.abs();
            if sign < 0.0 {
                room += amount(s) * h.abs().max(1.0);
            }
        }
    }
    for e in [o.energy.heat, o.energy.work, -o.energy.mechanical] {
        sum += e;
        terms += e.abs();
    }
    if sum.abs() <= FLASH * room + ROUNDING * terms {
        Ok(())
    } else {
        Err(UnitError::Balance(format!(
            "the energy balance does not close by {sum:e} W"
        )))
    }
}

fn unit(f: &dyn Fluid) -> &'static str {
    match f.basis() {
        AmountBasis::Mole => "mol/s",
        AmountBasis::Mass => "kg/s",
    }
}
