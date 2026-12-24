//! Viscosity and conductivity of a dense fluid by its density, whatever its name (D171).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! `ln y = w ln y_liquid + (1 - w) ln y_gas`, `w` from [`fs_thermo::dense::liquid_weight`]: the gas method up to the EOS
//! critical volume, the liquid method from the saturated liquid at 0.90 of the one-fluid critical temperature. The gas
//! method is Chung's. The liquid method is Pedersen corresponding states for the viscosity (D144, with D162 and
//! D166 for petroleum phases) and [`liquid_conductivity`] for the conductivity. When one of the two refuses, the phase takes the
//! method of its name alone. Methods other than these, chosen explicitly, are used by the name of the phase, as before.

use crate::liquid_viscosity::methane::Root;
use crate::{
    Conductivity, LiquidConductivity, LiquidViscosity, PhaseKind, PhaseState, TransportConfig, TransportError,
    Transported, VapourViscosity, gas_viscosity, liquid_viscosity, positive, rice_teja, thermal_conductivity,
};
use fs_numerics::math;

/// Viscosity, Pa s, of one phase. `weight`: that of the liquid method, `None` when it is not known (by name then).
pub fn viscosity_by_density(
    cfg: &TransportConfig,
    kind: PhaseKind,
    st: &PhaseState,
    weight: Option<f64>,
) -> Result<Transported, TransportError> {
    // A solution of solvents is never joined to the gas method (D179).
    if kind == PhaseKind::Liquid
        && let Some(r) = crate::solution_viscosity::viscosity(st, false)
    {
        return positive("viscosity", r);
    }
    match weight {
        Some(w) if cfg.vapour_viscosity == VapourViscosity::Chung && cfg.liquid_viscosity != LiquidViscosity::Lbc => {
            blend(
                kind,
                w,
                || positive("viscosity", liquid_viscosity::dispatch(cfg.liquid_viscosity, st)),
                || positive("viscosity", gas_viscosity::chung_phase(st)),
            )
        }
        _ => crate::viscosity(cfg, kind, st),
    }
}

/// Thermal conductivity, W/(m K), of one phase. `weight` as for [`viscosity_by_density`].
pub fn thermal_conductivity_by_density(
    cfg: &TransportConfig,
    kind: PhaseKind,
    st: &PhaseState,
    weight: Option<f64>,
) -> Result<Transported, TransportError> {
    const WHAT: &str = "thermal conductivity";
    // A liquid whose composition the liquid methods refuse has no value at any density, as by its name.
    if kind == PhaseKind::Liquid
        && weight.is_some_and(|w| w <= 0.0)
        && crate::thermal_conductivity(cfg, kind, st).is_err()
    {
        liquid_conductivity(st, kind)?;
    }
    match weight {
        Some(w)
            if cfg.thermal_conductivity == Conductivity::Chung
                && cfg.liquid_thermal_conductivity == LiquidConductivity::RiceTeja =>
        {
            blend(
                kind,
                w,
                || positive(WHAT, liquid_conductivity(st, kind)),
                || positive(WHAT, thermal_conductivity::chung_phase(st)),
            )
        }
        _ => crate::thermal_conductivity(cfg, kind, st),
    }
}

type Value = Result<Transported, TransportError>;

/// Before a message of the liquid method on a phase named vapour, and of the gas method on one named liquid.
const LIQUID_PART: &str = "dense phase, from the liquid part of the blend";
const GAS_PART: &str = "dense phase, from the gas part of the blend";

fn blend(kind: PhaseKind, w: f64, liquid: impl Fn() -> Value, gas: impl Fn() -> Value) -> Value {
    let by_name = || match kind {
        PhaseKind::Liquid => liquid(),
        PhaseKind::Vapour => gas(),
    };
    // Messages of the method that the name of the phase does not suggest say that they are.
    let other = |mut v: Transported, own: PhaseKind| {
        if own != kind {
            let part = match own {
                PhaseKind::Liquid => LIQUID_PART,
                PhaseKind::Vapour => GAS_PART,
            };
            for m in v.warnings.iter_mut().chain(&mut v.info) {
                *m = format!("{part}: {m}");
            }
        }
        v
    };
    let liquid_part = || liquid().map(|v| other(v, PhaseKind::Liquid));
    let gas_part = || gas().map(|v| other(v, PhaseKind::Vapour));
    if w >= 1.0 {
        return liquid_part().or_else(|_| by_name());
    }
    if w <= 0.0 {
        return gas_part().or_else(|_| by_name());
    }
    match (liquid_part(), gas_part()) {
        (Ok(l), Ok(g)) => {
            let join = |mut a: Vec<String>, b: Vec<String>| {
                let new: Vec<String> = b.into_iter().filter(|n| !a.contains(n)).collect();
                a.extend(new);
                a
            };
            Ok(Transported {
                value: math::exp(w * math::ln(l.value) + (1.0 - w) * math::ln(g.value)),
                warnings: join(l.warnings, g.warnings),
                info: join(l.info, g.info),
            })
        }
        (l, g) => match kind {
            PhaseKind::Liquid => l,
            PhaseKind::Vapour => g,
        },
    }
}

const CARBON_DIOXIDE: &str = "124-38-9";
/// The components Pedersen's conductivity is given for without Rice-Teja beside it (D171): carbon dioxide, nitrogen and
/// the alkanes up to the longest one where it stays within 10 % of Rice-Teja, pure and with methane. That is methane
/// alone: pure ethane is 11 % off, methane with n-butane 16 %, with n-dodecane 65 %.
const PEDERSEN_ALONE: [&str; 3] = [CARBON_DIOXIDE, "7727-37-9", "74-82-8"];

/// Conductivity of the liquid end: Rice-Teja where it applies. Outside its temperatures or pressures, Pedersen
/// corresponding states times the ratio of the two at the nearest state it covers, same composition, so that the
/// hand-over has no step. Where it refuses the composition, Pedersen as it is for [`PEDERSEN_ALONE`], with a note on a
/// phase named liquid; any other composition is refused with Rice-Teja's reason, which names the component.
fn liquid_conductivity(st: &PhaseState, kind: PhaseKind) -> Value {
    let (x, note) = traces_out(st);
    let mut out = liquid_conductivity_of(
        &PhaseState {
            x: x.as_deref().unwrap_or(st.x),
            ..*st
        },
        kind,
    )?;
    out.warnings.extend(note);
    Ok(out)
}

/// Rice-Teja alone, traces it has no reference for left out (D177).
pub(crate) fn rice_teja_without_traces(st: &PhaseState) -> Value {
    let (x, note) = traces_out(st);
    let mut out = rice_teja::rice_teja_phase(&PhaseState {
        x: x.as_deref().unwrap_or(st.x),
        ..*st
    })?;
    out.warnings.extend(note);
    Ok(out)
}

/// The composition without the components the liquid methods cannot treat, where these are a trace (D177): in a hydrocarbon phase what
/// Rice-Teja has no reference for; in one of carbon dioxide, nitrogen and methane, what is neither these nor a hydrocarbon it knows.
fn traces_out(st: &PhaseState) -> (Option<Vec<f64>>, Option<String>) {
    let limit = crate::solvents::CONDUCTIVITY_TRACE_MAX;
    // Light compounds only: 2 mol % of a heavy one, or of a pseudo-component, is no trace by mass.
    let unknown = |c: &crate::TransportComponent| {
        !c.hypothetical && c.molar_mass <= crate::solvents::TRACE_MOLAR_MASS_MAX && !rice_teja::has_reference(c)
    };
    let foreign = |c: &crate::TransportComponent| unknown(c) && !PEDERSEN_ALONE.contains(&c.cas.as_str());
    let carbon_dioxide = |c: &crate::TransportComponent| unknown(c) && c.cas == CARBON_DIOXIDE;
    let of = |f: &dyn Fn(&crate::TransportComponent) -> bool| {
        (st.components.iter().zip(st.x))
            .filter(|(c, _)| f(c))
            .fold(0.0, |s, (_, x)| s + x)
    };
    let co2 = of(&carbon_dioxide);
    // Carbon dioxide up to its own limit, but not from a phase of it, nitrogen and methane, which has a method of its own (D171).
    let own_method = (st.components.iter().zip(st.x))
        .all(|(c, x)| *x <= 0.0 || foreign(c) || PEDERSEN_ALONE.contains(&c.cas.as_str()));
    let within = |share: f64| {
        if own_method {
            share <= limit
        } else {
            co2 <= crate::solvents::CARBON_DIOXIDE_LEFT_OUT_MAX && share - co2 <= limit
        }
    };
    let all = crate::solvents::without(st, unknown).filter(|w| within(w.2));
    let Some((x, names, share)) = all.or_else(|| crate::solvents::without(st, foreign).filter(|w| w.2 <= limit)) else {
        return (None, None);
    };
    let note = if co2 > crate::solvents::CONDUCTIVITY_TRACE_MAX {
        format!(
            "liquid conductivity: {names} ({:.1} mol %) left out: no reference for the method; carbon dioxide up to 20 mol % changes measured n-hexane \
             and n-decane by up to about 5 %, other liquids untested (D178)",
            share * 100.0
        )
    } else {
        format!(
            "liquid conductivity: {names} ({:.2} mol %) left out: no reference for the method; hiding as much of a light hydrocarbon changes a \
             liquid by up to 0.8 % (D177)",
            share * 100.0
        )
    };
    (Some(x), Some(note))
}

/// [`liquid_conductivity`] of a composition as it is.
fn liquid_conductivity_of(st: &PhaseState, kind: PhaseKind) -> Value {
    let why = match rice_teja::rice_teja_phase(st) {
        Ok(v) => return Ok(v),
        Err(e) => e,
    };
    let pedersen = |st: &PhaseState| thermal_conductivity::pedersen_phase(st, Root::Densest);
    let ratio = rice_teja::range(st).ok().and_then(|r| {
        // Just inside the limits, so that rounding does not put the state outside.
        const IN: f64 = 1e-9;
        let edge = PhaseState {
            t: st.t.clamp(r.t_min * (1.0 + IN), r.t_max * (1.0 - IN)),
            p: st.p.min(r.p_max * (1.0 - IN)),
            ..*st
        };
        let k = rice_teja::rice_teja_phase(&edge).ok()?.value / pedersen(&edge).ok()?.value;
        (k.is_finite() && k > 0.0).then_some(k)
    });
    let alone = |(c, x): (&crate::TransportComponent, &f64)| *x <= 0.0 || PEDERSEN_ALONE.contains(&c.cas.as_str());
    if ratio.is_none() && !st.components.iter().zip(st.x).all(alone) {
        return Err(why);
    }
    let mut out = pedersen(st).map_err(|e| TransportError::Refused(format!("{}; {}", why.text(), e.text())))?;
    match ratio {
        Some(k) => out.value *= k,
        None if kind == PhaseKind::Liquid => out.warnings.push(format!(
            "Pedersen corresponding states in place of Rice-Teja: {}",
            why.text()
        )),
        None => {}
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
