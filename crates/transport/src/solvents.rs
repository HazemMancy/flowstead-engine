//! Solvents and traces: where the transport methods do not apply to what a phase holds (D177).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The limits follow from criteria written before any score (D177); no constant is fitted.
//! - Alcohols, glycols, amines and sulfolane in water, or with water in another liquid: the engine has no method. Pure water's
//!   viscosity stands for the solution to [`SOLVENT_MASS_MAX`]; above it nothing is given.
//! - A trace that a conductivity or surface-tension method cannot treat is left out, with a warning, instead of taking the value away.

use crate::{PhaseState, TransportComponent, TransportError};
use fs_components::Family;

/// Mass fraction of solvents up to which pure water stands for a solution (D178; 2 % in D177). At 2 % ethanol is 12 % off in viscosity at
/// 273.5 K and about 11 % in surface tension; at 1 % about 6 and 5 %. No solvent is measured below 5 %: slopes carried down.
pub const SOLUTION_MASS_MAX: f64 = 0.01;
/// Mass fraction of amines, glycols and water up to which a hydrocarbon method stands in another liquid (D177).
pub const SOLVENT_MASS_MAX: f64 = 0.02;
/// Mole fraction of alcohols and sulfolane up to which it does (D178): at most 10 % off on 31 measured points with ethanol, 4 with methanol and
/// 5 with sulfolane in hydrocarbons; 60 % at 15 mol %.
pub const ALCOHOL_MOLE_MAX: f64 = 0.10;
/// Mole fraction of sulfolane from which its own viscosity by the method is given (D178): 5 to 7 % low on 6 points, 373 to 423 K.
const SULFOLANE_MOLE_MIN: f64 = 0.90;
/// Mass fraction of anything dissolved in water below which nothing is said, and of solvents below which it is no warning.
const DISSOLVED_NOTE: f64 = 1e-6;
const SOLVENT_WARN: f64 = 1e-3;
/// Mole fraction of components without a Rice-Teja reference left out of a liquid's conductivity: hiding methane, ethane or propane in
/// four liquids costs at most 0.80 % at 2 mol % and 2.07 % at 5 (criterion 2 %).
pub const CONDUCTIVITY_TRACE_MAX: f64 = 0.02;
/// Mole fraction of carbon dioxide left out beside the others (D178): on n-hexane and n-decane with up to 20 mol % of it, 25 to 55 C, at most 3.2 % off
/// the measured mixture (Kian and Scurto 2017, their compositions by an equation of state); its own effect there is at most 4.3 %.
pub const CARBON_DIOXIDE_LEFT_OUT_MAX: f64 = 0.20;
/// Heaviest component left out so, kg/mol: a choice, the components of the test above weigh 0.016 to 0.044.
pub const TRACE_MOLAR_MASS_MAX: f64 = 0.1;
/// Mole fraction of polar components that take Chung's non-polar beta in a gas. At 5 mol % water is 3.1 % off against Wassiljewa's mixture
/// rule, hydrogen sulfide 3.9 % if its true value is twice Chung's: above D177's criterion of 2 %, inside D178's of 5 % with a warning.
pub const POLAR_GAS_TRACE_MAX: f64 = 0.05;
/// Mole fraction, in either phase, of components without a parachor left out of the surface tension. At 1 mol % carbonyl sulfide missed
/// the 2 % criterion (3.0 %), so the limit was set below every candidate: 1.5 % beside propane, about 3 % in a methane-rich liquid.
pub const PARACHOR_TRACE_MAX: f64 = 0.005;

const SULFOLANE: &str = "126-33-0";
const HYDROGEN_SULFIDE: &str = "7783-06-4";

/// Hydrogen-bonding or strongly polar solvents, water aside: no corresponding-states method made for hydrocarbons holds.
fn solvent(c: &TransportComponent) -> bool {
    !c.hypothetical && (matches!(c.family, Family::Alcohol | Family::Glycol | Family::Amine) || c.cas == SULFOLANE)
}

/// Mass fraction of the components `f` picks, and their names.
fn mass_share<'a>(st: &PhaseState<'a>, f: impl Fn(&TransportComponent) -> bool) -> (f64, Vec<&'a str>) {
    let (mut part, mut all, mut names) = (0.0, 0.0, Vec::new());
    for (x, c) in st.x.iter().zip(st.components) {
        let m = x * c.molar_mass;
        all += m;
        if *x > 0.0 && f(c) {
            part += m;
            names.push(c.name.as_str());
        }
    }
    (part / all, names)
}

/// May pure water stand for an aqueous phase? The refusal, or what to tell the user: (text, is it a warning).
pub fn water_for_solution(st: &PhaseState) -> Result<Option<(String, bool)>, String> {
    let (share, names) = mass_share(st, solvent);
    if share > SOLUTION_MASS_MAX {
        return Err(format!(
            "not calculated: the aqueous liquid holds {:.1} mass % of {}, and the engine has no method for such solutions. Pure water's value \
             stands up to {:.0} %; at 50 % the viscosity is about 1.5 to 10 times that of water (D177, D178)",
            share * 100.0,
            names.join(", "),
            SOLUTION_MASS_MAX * 100.0
        ));
    }
    let (all, dissolved) = mass_share(st, |c| c.family != Family::Water);
    if all < DISSOLVED_NOTE {
        return Ok(None);
    }
    Ok(Some((
        format!(
            "viscosity and conductivity are those of pure water, and the surface tension leaves out the same: {:.3} mass % of dissolved components \
             neglected ({}) (D141, D177)",
            all * 100.0,
            dissolved.join(", ")
        ),
        all > SOLUTION_MASS_MAX || share > SOLVENT_WARN,
    )))
}

/// Alcohol or sulfolane: measured in hydrocarbons (D178).
fn measured_solvent(c: &TransportComponent) -> bool {
    solvent(c) && (c.family == Family::Alcohol || c.cas == SULFOLANE)
}

/// The hydrocarbon liquid viscosities on a phase with solvents or water, petroleum phases aside (D166): refused above [`SOLVENT_MASS_MAX`] or, for
/// alcohols and sulfolane, [`ALCOHOL_MOLE_MAX`]; else warnings.
pub(crate) fn hydrocarbon_liquid(st: &PhaseState) -> Result<Vec<String>, TransportError> {
    let refused = |share: f64, names: &[&str], limit: &str| {
        Err(TransportError::Refused(format!(
            "liquid viscosity: the methods are for hydrocarbons, and this liquid holds {:.1} mass % of {}. On pure methanol and ethanol they \
             read 2 to 6 times too low. Limit {limit} (D177, D178)",
            share * 100.0,
            names.join(", "),
        )))
    };
    let (share, names) = mass_share(st, |c| {
        (solvent(c) && !measured_solvent(c)) || c.family == Family::Water
    });
    if share > SOLVENT_MASS_MAX {
        return refused(share, &names, "2 mass %");
    }
    let mole = |f: &dyn Fn(&TransportComponent) -> bool| {
        (st.x.iter().zip(st.components))
            .filter(|(_, c)| f(c))
            .fold(0.0, |s, (x, _)| s + x)
    };
    let (share, names) = mass_share(st, measured_solvent);
    let alcohols = mole(&measured_solvent);
    let sulfolane = mole(&|c| c.cas == SULFOLANE);
    let mut warnings = Vec::new();
    if sulfolane >= SULFOLANE_MOLE_MIN && alcohols <= sulfolane {
        warnings.push("liquid viscosity: sulfolane by the hydrocarbon method, 5 to 7 % low on 6 measured points, 373 to 423 K (D178)".into());
    } else if alcohols > ALCOHOL_MOLE_MAX {
        return refused(share, &names, "10 mol % of alcohols and sulfolane");
    } else if alcohols > 1e-3 {
        warnings.push(format!(
            "liquid viscosity: the method is for hydrocarbons; {:.1} mol % of {}: up to 10 % off at 10 mol % on 31 measured points with ethanol, 4 \
             with methanol and 5 with sulfolane (D178)",
            100.0 * alcohols,
            names.join(", ")
        ));
    }
    let (polar, names) = mass_share(st, |c| {
        crate::gas_viscosity::polar(c) && !solvent(c) && c.family != Family::Water && c.cas != HYDROGEN_SULFIDE
    });
    if polar > SOLVENT_MASS_MAX {
        warnings.push(format!(
            "liquid viscosity: the method is for hydrocarbons; {:.0} mass % of this liquid is {}, polar. Liquid ammonia comes out up to 39 % too \
             low (D177)",
            polar * 100.0,
            names.join(", ")
        ));
    }
    Ok(warnings)
}

/// The composition without the components `f` picks, normalised, and their names and mole fraction; `None` when there are none.
pub(crate) fn without(st: &PhaseState, f: impl Fn(&TransportComponent) -> bool) -> Option<(Vec<f64>, String, f64)> {
    let out = |(c, x): (&TransportComponent, &f64)| *x > 0.0 && f(c);
    let (mut share, mut names) = (0.0, Vec::new());
    for (c, x) in st.components.iter().zip(st.x) {
        if out((c, x)) {
            share += x;
            names.push(c.name.as_str());
        }
    }
    if names.is_empty() || share >= 1.0 {
        return None;
    }
    let x = (st.components.iter().zip(st.x))
        .map(|q| if out(q) { 0.0 } else { q.1 / (1.0 - share) })
        .collect();
    Some((x, names.join(", "), share))
}
