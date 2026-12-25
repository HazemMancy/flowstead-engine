//! The balances every unit must close (docs/M6-DESIGN.md 5.3). The solver asserts [`material`] after each unit.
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

fn outlets(o: &UnitOutput) -> impl Iterator<Item = &StreamState> {
    o.outlets.iter().flatten()
}

/// Whether every flow is known: without one there is nothing to sum.
fn summable(i: &UnitInput, o: &UnitOutput) -> bool {
    let mut all = i.inlets.iter().copied().flatten().chain(outlets(o));
    !o.outlets.iter().any(Option::is_none) && all.all(|s| s.flow().is_some())
}

fn amount(s: &StreamState) -> f64 {
    s.flow().map_or(0.0, |f| f.amount)
}

/// Every component that enters leaves.
pub fn material(i: &UnitInput, o: &UnitOutput) -> Result<(), UnitError> {
    if !summable(i, o) {
        return Ok(());
    }
    let of = |s: &StreamState, c: usize| match s.state() {
        Some(st) => amount(s) * st.z.get(c).copied().unwrap_or(0.0),
        None => 0.0,
    };
    for c in 0..i.fluid.n_components() {
        let a: f64 = i.inlets.iter().flatten().map(|s| of(s, c)).sum();
        let b: f64 = outlets(o).map(|s| of(s, c)).sum();
        if !((a - b).abs() <= MATERIAL * a.abs().max(b.abs())) {
            return Err(UnitError::Balance(format!(
                "{} in {a:e}, out {b:e} {}",
                i.fluid.component(c),
                unit(i.fluid)
            )));
        }
    }
    Ok(())
}

/// How far the energy balance of a unit is from closing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residual {
    /// What enters less what leaves: W, or J per unit of amount where no flow is given.
    pub value: f64,
    /// What a flash may legally leave, in the same unit.
    pub limit: f64,
}

/// What the energy balance says of a unit that is not at fault.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Energy {
    Closes,
    /// A stream has no enthalpy, or several streams have no flow.
    NotJudged,
    /// An outlet lies at a temperature where the enthalpy of the model itself jumps ([`Fluid::enthalpy_switches`]). No state has the
    /// enthalpy asked for, and the flash returns the closer side (D71).
    AtSwitch(Residual),
}

/// Distance, K, from such a temperature at which a flash returns the closer side: its probe of 1e-6 K and the width of its bracket.
const AT_SWITCH: f64 = 2e-6;

/// The residual of the energy balance. With one inlet and one outlet and no flow the enthalpies themselves are compared, and the terms of
/// [`UnitOutput::energy`] are then per unit of amount.
pub fn residual(i: &UnitInput, o: &UnitOutput) -> Option<Residual> {
    let known = summable(i, o);
    let single = i.inlets.iter().flatten().count() == 1 && o.outlets.len() == 1 && o.outlets[0].is_some();
    if !known && !single {
        return None;
    }
    let amount = |s: &StreamState| if known { amount(s) } else { 1.0 };
    let (mut sum, mut terms, mut room) = (0.0, 0.0, 0.0);
    let entering = i.inlets.iter().copied().flatten().map(|s| (1.0, s));
    for (sign, s) in entering.chain(outlets(o).map(|s| (-1.0, s))) {
        let Some(st) = s.state() else { continue };
        let Ok(h) = st.h else { return None };
        let e = amount(s) * h;
        sum += sign * e;
        terms += e.abs();
        if sign < 0.0 {
            room += amount(s) * h.abs().max(1.0);
        }
    }
    for e in [o.energy.heat, o.energy.work, -o.energy.mechanical] {
        sum += e;
        terms += e.abs();
    }
    Some(Residual {
        value: sum,
        limit: FLASH * room + ROUNDING * terms,
    })
}

/// The energy that enters, with heat and work, leaves. The solver does not assert it yet (`fs_solver`, `ASSERT_ENERGY`; D192): at a jump of
/// h(T) that is not the model's own a PH flash may return a state with another enthalpy though one with the right enthalpy exists. That is
/// a fault, and an error here. The jump of the model itself is told from it by its temperature alone.
pub fn energy(i: &UnitInput, o: &UnitOutput) -> Result<Energy, UnitError> {
    let Some(r) = residual(i, o) else {
        return Ok(Energy::NotJudged);
    };
    // A NaN does not close.
    if r.value.abs() <= r.limit {
        return Ok(Energy::Closes);
    }
    let at_switch = outlets(o).filter_map(StreamState::state).any(|s| {
        let switches = i.fluid.enthalpy_switches(&s.z);
        switches.iter().any(|t| (s.t - t).abs() <= AT_SWITCH)
    });
    if at_switch && r.value.is_finite() {
        return Ok(Energy::AtSwitch(r));
    }
    Err(UnitError::Balance(format!(
        "the energy balance does not close by {:e} {}",
        r.value,
        if summable(i, o) { "W" } else { "J per unit of amount" }
    )))
}

fn unit(f: &dyn Fluid) -> &'static str {
    match f.basis() {
        AmountBasis::Mole => "mol/s",
        AmountBasis::Mass => "kg/s",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::example;
    use crate::stream::Flow;
    use crate::unit::{EnergyTerms, Pass, UnitHint};

    /// A stream split in two halves closes; a lost component, a lost flow and a wrong duty do not.
    #[test]
    fn what_closes_and_what_does_not() {
        let f = example::fluid();
        let z = [0.75, 0.12, 0.08, 0.05];
        let feed = example::stream(&f, 30.0, &z, 303.15, 3e6);
        let inlets = [Some(&feed)];
        let judge = |outlets: Vec<StreamState>, heat: f64| {
            let i = UnitInput {
                fluid: &f,
                inlets: &inlets,
                energy_in: &[],
                hint: &mut UnitHint::default(),
                p_atm: 101_325.0,
                pass: Pass::Final,
            };
            let o = UnitOutput {
                outlets: outlets.into_iter().map(Some).collect(),
                energy: EnergyTerms {
                    heat,
                    ..EnergyTerms::default()
                },
                ..UnitOutput::default()
            };
            (material(&i, &o).is_ok(), energy(&i, &o).is_ok())
        };
        let at = |n: f64, t: f64| example::stream(&f, n, &z, t, 3e6);
        assert_eq!(judge(vec![at(15.0, 303.15), at(15.0, 303.15)], 0.0), (true, true));
        assert_eq!(judge(vec![at(29.9, 303.15)], 0.0), (false, false));
        assert_eq!(judge(vec![at(30.0, 303.16)], 0.0), (true, false));
        let h = |s: &StreamState| s.state().unwrap().h.clone().unwrap();
        let duty = 30.0 * (h(&at(1.0, 350.0)) - h(&at(1.0, 303.15)));
        assert_eq!(judge(vec![at(30.0, 350.0)], duty), (true, true));
        assert_eq!(judge(vec![at(30.0, 350.0)], duty + 1.0), (true, false));
        let swapped = example::stream(&f, 30.0, &[0.74, 0.13, 0.08, 0.05], 303.15, 3e6);
        assert!(!judge(vec![swapped], 0.0).0);
        // Without a flow the material cannot be summed; the enthalpies can still be compared, the duty per mole.
        let without = |t: f64| StreamState::new(None::<Flow>, at(1.0, t).state().unwrap().clone());
        assert_eq!(judge(vec![without(303.15)], 0.0), (true, true));
        assert_eq!(judge(vec![without(303.16)], 0.0), (true, false));
        assert_eq!(judge(vec![without(350.0)], duty / 30.0), (true, true));
    }
}
