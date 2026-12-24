//! Tension of water against a gas or a hydrocarbon liquid (D178; amends D141 Q6).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Sources, transcribed from the page images:
//! - Whitson and Brule 2000, Phase Behavior, Eq. 9.26 with 15 mN/m at equal densities; pure water's tension at T stands for its 72.
//! - Firoozabadi and Ramey 1988, J. Can. Pet. Technol. 27(3), 41: one curve of (tension^0.25 / d) Tr^0.3125 against d, printed as Fig. 9 (p. 46) with
//!   parts of it magnified as Figs. 6 to 8 (pp. 44, 45). Read by tracing the pixels (D178): the tension is read to 1 to 3 % where magnified, 3 to 6 %
//!   between. The three power laws that later books print for it (Pedersen 2024, Table 16.21) step by 23 % at 0.5 g/cm3 and are not used.
//! - Whitson and Brule 2000, Eq. 9.27, their fit of Ramey's reservoir and stock-tank oils, for petroleum pseudo-components: the curve is 2 to 2.7
//!   times too high on 333 measured points of crudes, this one 16 % off (median).
//! - Hebach et al. 2002 for carbon dioxide, as printed by Cui and Li 2021 (Pet. Sci. 18, 509), Eqs. 50 and 51 and Table 13, original
//!   values; its correction of the carbon dioxide density (Eq. 52), below 1e-6 g/cm3, is left out.
//!
//! No rule may give more than pure water's own tension: a gas or an oil at its surface lowers it. (Hot liquid propane would, by the curve.)
//!
//! The rule, written before its scores: each part of the other phase counts by its mole fraction. Water and what has no rule count as no
//! change; carbon dioxide by Hebach; hydrocarbons and nitrogen by the oil rule up to a reduced temperature of 1, by the gas rule from 1.4, between by both.
//! Not by the density or the name of the phase: a weight by density takes the tension from the lower rule to the higher one as the pressure rises, a hump.
//! All use the
//! density of the phase itself: pure carbon dioxide condenses below 304 K where a gas with some of it does not, and its own density would put a
//! step into that gas.

use crate::water_iapws::{self, WaterRefusal};
use crate::{PhaseState, TransportError, Transported};
use fs_components::Family;
use fs_components::assay::curve::MonotoneCubic;
use fs_numerics::math;
use std::sync::OnceLock;

const METHOD: &str = "tension of water";
const CARBON_DIOXIDE: &str = "124-38-9";
const NITROGEN: &str = "7727-37-9";
const HYDROGEN: &str = "1333-74-0";
const METHANE: &str = "74-82-8";

/// Whitson and Brule's tension at equal densities, mN/m.
const GAS_INTERCEPT: f64 = 15.0;
/// The curve's points, d in g/cm3 and (tension^0.25 / d) Tr^0.3125: 0.12 to 0.15 from Fig. 8 (benzene), 0.25 to 0.32 from Fig. 7 (n-octane, n-dodecane),
/// 0.70 up from Fig. 6 (methane), the rest from Fig. 9.
const OIL_CURVE: [(f64, f64); 25] = [
    (0.12, 16.333),
    (0.13, 15.117),
    (0.14, 14.053),
    (0.15, 13.196),
    (0.18, 11.103),
    (0.20, 10.236),
    (0.22, 9.474),
    (0.25, 8.481),
    (0.28, 7.754),
    (0.30, 7.337),
    (0.32, 6.941),
    (0.35, 6.525),
    (0.40, 6.057),
    (0.45, 5.613),
    (0.50, 5.355),
    (0.55, 5.068),
    (0.60, 4.792),
    (0.65, 4.525),
    (0.70, 4.299),
    (0.75, 4.091),
    (0.80, 3.900),
    (0.85, 3.738),
    (0.90, 3.592),
    (0.95, 3.454),
    (1.00, 3.306),
];
/// Smallest density difference of the measured liquids, g/cm3 (toluene and benzene): held below it, or an oil as heavy as water would have
/// no tension.
pub const OIL_DIFFERENCE_MIN: f64 = OIL_CURVE[0].0;
/// Carbon dioxide's range (278 to 400 K, to 200 bar), and the mole fraction above which it is refused outside it.
pub const CO2_T: (f64, f64) = (278.0, 400.0);
pub const CO2_P_MAX: f64 = 200e5;
pub const CO2_SHARE_FREE: f64 = 0.1;

/// Highest temperature measured, K.
const T_MEASURED: f64 = 480.0;
/// Shares below this are not named in a message, and a change below it is information, not a warning.
const SMALL: f64 = 0.01;
/// Densest gas, kg/m3, whose effect may be called small: 20 kg/m3 of methane lowers the tension by 1.6 %.
const THIN: f64 = 20.0;

/// Reduced temperatures between which the oil rule gives way to the gas rule: 1.4 is just below the lowest measured methane (1.43), which the gas rule
/// fits at every density.
const OIL_TR: (f64, f64) = (1.0, 1.4);

/// The gas rule, mN/m: `sw` of pure water, `d` g/cm3.
pub fn gas_rule(sw: f64, d: f64) -> f64 {
    GAS_INTERCEPT + (sw - GAS_INTERCEPT) * d
}

/// ln(d Y) over ln d, monotone between the points, so that the tension rises with the density difference everywhere.
fn oil_curve() -> Option<&'static MonotoneCubic> {
    static CURVE: OnceLock<Option<MonotoneCubic>> = OnceLock::new();
    CURVE
        .get_or_init(|| {
            let (x, y): (Vec<f64>, Vec<f64>) = OIL_CURVE.iter().map(|&(d, y)| (math::ln(d), math::ln(d * y))).unzip();
            MonotoneCubic::new(&x, &y).ok()
        })
        .as_ref()
}

/// The oil rule, mN/m, at the reduced temperature `tr` of the oil; not a number if the curve cannot be built (tested).
pub fn oil_rule(d: f64, tr: f64) -> f64 {
    let d = d.clamp(OIL_CURVE[0].0, OIL_CURVE[OIL_CURVE.len() - 1].0);
    let root = oil_curve().and_then(|c| c.eval(math::ln(d).clamp(c.x_min(), c.x_max())));
    let r = math::exp(root.unwrap_or(f64::NAN)) / math::pow(tr, 0.3125);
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

/// Tension, N/m, of an aqueous liquid against `other`, called `name` in the messages.
pub fn tension(other: &PhaseState, name: &str) -> Result<Transported, TransportError> {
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
    let methane = (other.components.iter().zip(other.x))
        .filter(|(c, _)| c.cas == METHANE)
        .fold(0.0, |s, (_, x)| s + x);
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
    let w = ((OIL_TR.1 - tr) / (OIL_TR.1 - OIL_TR.0)).clamp(0.0, 1.0);
    // Mass fraction of petroleum pseudo-components in the phase without its water.
    let m = petroleum / kg;
    let gas = gas_rule(sw, d);
    // Constant along pressure, and both rules fall as the other phase gets denser: so does the tension.
    let hydrocarbon = if w > 0.0 {
        let oil = (1.0 - m) * math::ln(oil_rule(d, tr).min(sw)) + m * math::ln(petroleum_rule(d));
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
            "hydrocarbons by the curve of Firoozabadi and Ramey: 3 % off on average and up to 24 % at 443 K against liquid n-hexane to n-dodecane, benzene and \
             toluene; propane to n-pentane are in the curve but were not tested",
        );
    }
    if w > 0.0 && m < 1.0 - SMALL && methane > CO2_SHARE_FREE && methane < 1.0 - CO2_SHARE_FREE {
        parts.push("with much methane dissolved it was about 50 % too high at 296 K and 11 to 14 % at 373 to 450 K (methane + n-decane)");
    }
    if hc > SMALL && w > 0.0 && m > SMALL {
        parts.push(
            "petroleum by Whitson and Brule: half of 333 measured points of crudes within 16 %, 9 of 10 within 50 %; a real crude can be far lower, its \
             surface-active components are not modelled",
        );
    }
    if w > 0.0 && m < 1.0 - SMALL && signed < OIL_DIFFERENCE_MIN {
        parts.push(
            "its density is close to water's or above it, where nothing is measured: held at 0.12 g/cm3 of difference",
        );
    }
    if hc > SMALL && w > 0.0 && m < 1.0 - SMALL && other.density > THIN && oil_rule(d, tr) > sw {
        parts.push(
            "the curve is above pure water's own tension here and is limited to it: nothing is measured, probably too high; methane as dense lowers \
             it by 9 to 28 %",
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
    } else if (value / sw - 1.0).abs() < SMALL && untested.is_empty() && (other.density <= THIN || hc + co2 <= SMALL) {
        done(value, Vec::new(), vec![text])
    } else {
        done(value, vec![text], Vec::new())
    }
}

#[cfg(test)]
mod tests;
