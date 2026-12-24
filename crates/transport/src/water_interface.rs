//! Tension of water against a gas or a hydrocarbon liquid (D178; amends D141 Q6).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Sources, transcribed from the page images:
//! - Whitson and Brule 2000, Phase Behavior, Eq. 9.26 with 15 mN/m at equal densities; pure water's tension at T stands for its 72.
//! - Pedersen et al. 2024, Eqs. 16.31 and 16.32 with Table 16.21 (Firoozabadi and Ramey 1988). The printed exponent would make the tension
//!   rise as the phases become alike; 1 + b1 is meant, and the measurements confirm it.
//! - Whitson and Brule 2000, Eq. 9.27, their fit of Ramey's reservoir and stock-tank oils, for petroleum pseudo-components: Pedersen's is 2 to 2.7
//!   times too high on 333 measured points of crudes, this one 16 % off (median).
//! - Hebach et al. 2002 for carbon dioxide, as printed by Cui and Li 2021 (Pet. Sci. 18, 509), Eqs. 50 and 51 and Table 13, original
//!   values; its correction of the carbon dioxide density (Eq. 52), below 1e-6 g/cm3, is left out.
//!
//! The rule, written before its scores: each part of the other phase counts by its mole fraction. Water and what has no rule count as no
//! change; carbon dioxide by Hebach; hydrocarbons and nitrogen between the gas and the oil rule by the density weight of D171. All use the
//! density of the phase itself: pure carbon dioxide condenses below 304 K where a gas with some of it does not, and its own density would put a
//! step into that gas.

use crate::water_iapws::{self, WaterRefusal};
use crate::{PhaseState, TransportError, Transported};
use fs_components::Family;
use fs_numerics::math;

const METHOD: &str = "tension of water";
const CARBON_DIOXIDE: &str = "124-38-9";
const NITROGEN: &str = "7727-37-9";
const HYDROGEN: &str = "1333-74-0";

/// Whitson and Brule's tension at equal densities, mN/m.
const GAS_INTERCEPT: f64 = 15.0;
/// Pedersen Table 16.21: a1 and b1 below 0.2 and from 0.2 to 0.5 g/cm3. The third segment, from 0.5 up, starts 23 % higher and no
/// measurement in hand lies in it, so the second is carried on.
const OIL_LOW: (f64, f64) = (2.2062, -0.94716);
const OIL_HIGH: (f64, f64) = (2.9150, -0.76852);
/// Smallest density difference of the measured liquids, g/cm3 (toluene and benzene): held below it, or an oil as heavy as water would have
/// no tension.
pub const OIL_DIFFERENCE_MIN: f64 = 0.12;
/// Carbon dioxide's range (278 to 400 K, to 200 bar), and the mole fraction above which it is refused outside it.
pub const CO2_T: (f64, f64) = (278.0, 400.0);
pub const CO2_P_MAX: f64 = 200e5;
pub const CO2_SHARE_FREE: f64 = 0.1;

/// Highest temperature measured, K.
const T_MEASURED: f64 = 480.0;
/// Shares below this are not named in a message, and a change below it is information, not a warning.
const SMALL: f64 = 0.01;

/// Reduced temperatures between which the oil rule fades out of a dense supercritical fluid: full at the critical temperature, none at 1.4, just
/// below the lowest measured methane (1.43), which the gas rule fits at every density.
const OIL_TR: (f64, f64) = (1.0, 1.4);

/// The gas rule, mN/m: `sw` of pure water, `d` g/cm3.
pub fn gas_rule(sw: f64, d: f64) -> f64 {
    GAS_INTERCEPT + (sw - GAS_INTERCEPT) * d
}

/// The oil rule, mN/m, at the reduced temperature `tr` of the oil. The two segments are changed where they meet (0.2102 g/cm3), not at the
/// printed 0.2, where they differ by 3.5 %.
pub fn oil_rule(d: f64, tr: f64) -> f64 {
    let d = d.max(OIL_DIFFERENCE_MIN);
    let segment = |(a, b): (f64, f64)| a * math::pow(d, 1.0 + b);
    let r = segment(OIL_LOW).max(segment(OIL_HIGH)) / math::pow(tr, 0.3125);
    let r2 = r * r;
    r2 * r2
}

/// The petroleum rule, mN/m; `d` g/cm3. It does not vanish at equal densities, as measured oils do not.
pub fn petroleum_rule(d: f64) -> f64 {
    20.0 + 36.0 * d
}

/// Hebach's rule for carbon dioxide, mN/m; `d` g/cm3. Its last term runs away above a difference of 0.998, so the caller limits it to pure
/// water's tension.
pub fn carbon_dioxide_rule(d: f64) -> f64 {
    let dd = d * d;
    27.514 * (1.0 - math::exp(-35.25 * d)) + 31.916 * dd - 91.016 * dd * dd
        + 103.233 * dd * dd * dd
        + 4.513 * math::exp(351.903 * (dd - 0.9958))
}

fn refusal(r: &WaterRefusal) -> TransportError {
    TransportError::Refused(r.text())
}

/// Tension, N/m, of an aqueous liquid against `other`, called `name` in the messages. `weight` is D171's liquid weight of that phase.
pub fn tension(other: &PhaseState, name: &str, weight: Option<f64>) -> Result<Transported, TransportError> {
    let sw = 1e3 * water_iapws::surface_tension(other.t).map_err(|e| refusal(&e))?;
    let (mut water, mut co2, mut hc, mut rest) = (0.0, 0.0, 0.0, 0.0);
    let (mut tc, mut kg, mut petroleum, mut untested) = (0.0, 0.0, 0.0, Vec::new());
    for (c, &x) in other.components.iter().zip(other.x) {
        if x <= 0.0 {
            continue;
        }
        if c.family == Family::Water {
            water += x;
            continue;
        }
        tc += x * c.tc;
        kg += x * c.molar_mass;
        if c.hypothetical {
            petroleum += x * c.molar_mass;
        }
        if c.cas == CARBON_DIOXIDE {
            co2 += x;
        } else if c.hypothetical
            || c.cas == NITROGEN
            || matches!(
                c.family,
                Family::Paraffin | Family::Naphthene | Family::Aromatic | Family::Olefin
            )
        {
            hc += x;
        } else {
            rest += x;
            if x > SMALL && c.cas != HYDROGEN {
                untested.push(c.name.as_str());
            }
        }
    }
    let dry = co2 + hc + rest;
    let done = |value: f64, warnings, info| {
        Ok(Transported {
            value: value * 1e-3,
            warnings,
            info,
        })
    };
    if co2 + hc <= 0.0 && untested.is_empty() {
        return done(sw, Vec::new(), Vec::new());
    }
    let measured = (CO2_T.0..=CO2_T.1).contains(&other.t) && other.p <= CO2_P_MAX;
    if co2 > CO2_SHARE_FREE && !measured {
        return Err(TransportError::Refused(format!(
            "{METHOD} against {name}: {:.0} mol % carbon dioxide at {:.1} K and {:.0} bar, outside the 278 to 400 K and 200 bar its rule was \
             tested in; pure water's value would be 1.5 to 3 times too high (D178)",
            100.0 * co2,
            other.t,
            other.p * 1e-5
        )));
    }
    if other.t > fs_thermo::if97::T_13 {
        return Err(TransportError::Refused(format!(
            "{METHOD} against {name}: no water density above {} K (IF97 Region 1)",
            fs_thermo::if97::T_13
        )));
    }
    let signed = (fs_thermo::if97::region1(other.t, other.p).density() - other.density) * 1e-3;
    let d = signed.abs();
    let tr = other.t * dry / tc;
    let w = weight.unwrap_or(0.0) * ((OIL_TR.1 - tr) / (OIL_TR.1 - OIL_TR.0)).clamp(0.0, 1.0);
    // Mass fraction of petroleum pseudo-components in the phase without its water.
    let m = petroleum / kg;
    let gas = gas_rule(sw, d);
    let hydrocarbon = if w > 0.0 {
        let oil = (1.0 - m) * math::ln(oil_rule(d, tr)) + m * math::ln(petroleum_rule(d));
        math::exp(w * oil + (1.0 - w) * math::ln(gas))
    } else {
        gas
    };
    let value = (water + rest) * sw + co2 * carbon_dioxide_rule(d).min(sw) + hc * hydrocarbon;
    let mut parts = Vec::new();
    if hc > SMALL && w < 1.0 {
        parts.push(
            "hydrocarbon gas or nitrogen by Whitson and Brule: 6 % off on average and 15 % at most against measured methane, other gases untested",
        );
    }
    if hc > SMALL && w > 0.0 && m < 1.0 - SMALL {
        parts.push(
            "hydrocarbon liquid by Pedersen: 3 % off on average and up to 28 % at 443 K against n-hexane to n-dodecane, benzene and toluene; \
             lighter liquids untested",
        );
    }
    if hc > SMALL && w > 0.0 && m > SMALL {
        parts.push(
            "petroleum by Whitson and Brule: half of 333 measured points of crudes within 16 %, 9 of 10 within 50 %",
        );
    }
    if w > 0.0 && m < 1.0 - SMALL && signed < OIL_DIFFERENCE_MIN {
        parts.push(
            "its density is close to water's or above it, where nothing is measured: held at 0.12 g/cm3 of difference",
        );
    }
    if co2 > SMALL {
        parts.push("carbon dioxide by Hebach: 8 % off on average, 8 of 100 measured points by more than 20 %");
    }
    let named = format!("counted as without effect, untested: {}", untested.join(", "));
    if !untested.is_empty() {
        parts.push(&named);
    }
    if other.t > T_MEASURED {
        parts.push("above 480 K nothing is measured");
    }
    let text = format!(
        "against {name}, {:.0} % below pure water's own tension; {} (D178)",
        100.0 * (1.0 - value / sw),
        parts.join("; ")
    );
    if parts.is_empty() {
        done(value, Vec::new(), Vec::new())
    } else if (value / sw - 1.0).abs() < SMALL && untested.is_empty() {
        done(value, Vec::new(), vec![text])
    } else {
        done(value, vec![text], Vec::new())
    }
}

#[cfg(test)]
mod tests;
