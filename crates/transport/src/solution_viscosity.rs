//! Liquid viscosity of alcohols, glycols, amines and sulfolane, pure, mixed and with water (D179).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! ```text
//! ln eta = ln eta_w + sum_i w_i [ln eta_i - ln eta_w + w_w sum_k (c_ik + d_ik 300/T)(S - w_w)^k] + 0.0699 S^2 P / 100 bar
//! ```
//! `w` mass fractions of the solvents and water, `S = 1 - w_w`. The form is Grunberg and Nissan's with Redlich-Kister terms, on mass fractions.
//! `eta_w` is water by IAPWS, so without solvent the result is the engine's value for water. **The constants are the project's own regression**
//! (`data/transport/solution-viscosity.csv`), scored on papers the fit had not seen; the pressure constant and those for carbon dioxide and for other dissolved components too.
//! Sources, scores and failed limits: DECISIONS D179. The same function serves an aqueous phase and any other, so a change of name makes no step.

use crate::{PhaseState, TransportComponent, TransportError, Transported, solvents, water_iapws};
use fs_components::Family;
use fs_numerics::math;
use std::sync::OnceLock;

/// Mass fraction (of solvents and water) up to which a solvent is a trace: it takes no value away, and outside its temperatures the ratio of solution to water is
/// held at that of the nearest one (D179).
pub const TRACE: f64 = solvents::SOLUTION_MASS_MAX;
/// Mole fraction of solvents and water from which a phase that is not aqueous is a solution.
pub const SOLUTION_MOLE_MIN: f64 = 0.90;
/// Least mass fraction of water in a mixture of two solvents: 5.2 % average on 411 points with water, 25 % on 811 without.
pub const BLEND_WATER_MIN: f64 = 0.10;
/// Per pascal and squared mass share of solvents: 1.4 % off on 625 points to 420 bar.
const PRESSURE: f64 = 0.0699 / 1e7;
const PRESSURE_TESTED: f64 = 4.2e7;
/// Carbon dioxide in monoethanolamine: `C1 z + C2 z^2`, z mol per mol of solvents and water. The form of Karunarathne et al. 2020 Eq. 13 without its
/// temperature term; 2.7 % off on 330 points of six papers, each unseen by its fit.
const CO2_1: f64 = 6.813;
const CO2_2: f64 = 18.808;
/// Its measured range: mol per mol of amine, and mass % of amine in the solution without gas.
const CO2_LOADING_MAX: f64 = 0.55;
const CO2_MEA_MAX: f64 = 0.50;
/// So that a composition given as exactly a limit is inside it.
const ROUNDING: f64 = 1.0 + 1e-6;
/// Hydrogen sulfide in methyl diethanolamine: at most 4 % on the viscosity up to this loading (one paper).
const H2S_LOADING_MAX: f64 = 1.1;
/// Acid gas without a tested correction, mol per mol of solvents and water, up to which it is left out with a warning: about 10 % by the monoethanolamine curve.
pub const ACID_GAS_LEFT_OUT: f64 = 0.015;
/// Viscosity of anything else dissolved, Pa s, by mole fraction: 5.5 % off on 156 points to 10 mol %, each family unseen by its fit.
const DISSOLVED: f64 = 0.3e-3;

const MEA: &str = "141-43-5";
const MDEA: &str = "105-59-9";
const CARBON_DIOXIDE: &str = "124-38-9";
const HYDROGEN_SULFIDE: &str = "7783-06-4";

struct Solvent {
    cas: &'static str,
    /// a, b, t0 of the pure solvent.
    pure: [f64; 3],
    /// (c_k, d_k); `None`: no terms with water in hand.
    water: Option<Vec<(f64, f64)>>,
    /// Refused below the first, warned to the second and from the third, refused above the fourth, K.
    range: [f64; 4],
    /// Average and worst error on unseen papers, %.
    error: [f64; 2],
}

fn table() -> &'static [Solvent] {
    static TABLE: OnceLock<Vec<Solvent>> = OnceLock::new();
    TABLE.get_or_init(|| parse(include_str!("../../../data/transport/solution-viscosity.csv")))
}

/// Rows that cannot be read are left out; a test holds the count and every number of the committed file.
fn parse(text: &'static str) -> Vec<Solvent> {
    let row = |line: &'static str| {
        let f: Vec<&'static str> = line.split(',').collect();
        let v: Vec<f64> = (f.iter().skip(3).take_while(|s| !s.is_empty()))
            .map(|s| s.parse().ok())
            .collect::<Option<_>>()?;
        if v.len() < 9 || !(v.len() - 9).is_multiple_of(2) {
            return None;
        }
        Some(Solvent {
            cas: f.first()?,
            pure: [v[0], v[1], v[2]],
            range: [v[3], v[4], v[5], v[6]],
            error: [v[7], v[8]],
            water: (*f.get(2)? == "water").then(|| v[9..].chunks_exact(2).map(|c| (c[0], c[1])).collect()),
        })
    };
    (text.lines().filter(|l| !l.starts_with(['#', 'c'])))
        .filter_map(row)
        .collect()
}

impl Solvent {
    fn ln_pure(&self, t: f64) -> f64 {
        self.pure[0] + self.pure[1] / (t - self.pure[2])
    }

    /// Its part of ln(solution / water) per mass fraction of it.
    fn part(&self, t: f64, ln_water: f64, share: f64) -> f64 {
        let w = 1.0 - share;
        let (mut sum, mut power) = (0.0, 1.0);
        for (c, d) in self.water.iter().flatten() {
            sum += (c + d * 300.0 / t) * power;
            power *= share - w;
        }
        self.ln_pure(t) - ln_water + w * sum
    }
}

/// ln of water's viscosity in a solution: the engine's own where water is liquid; below the triple point the formulation with the density held at the triple
/// point's, above water's boiling point the saturated liquid.
fn ln_water(t: f64, p: f64) -> Result<f64, TransportError> {
    use fs_thermo::if97;
    let at = t.max(water_iapws::T_TRIPLE);
    if !(at <= 623.15 && p > 0.0 && p <= 1e8) {
        return Err(TransportError::Refused(format!(
            "liquid viscosity of a solution: water's own value at {t:.2} K and {:.0} bar is outside IAPWS-IF97 Region 1 (D179)",
            p / 1e5
        )));
    }
    let rho = if97::region1(at, p.max(if97::psat(at))).density();
    Ok(math::ln(water_iapws::viscosity_t_rho(t, rho)))
}

/// The viscosity of a phase as a solution, Pa s; `None` when it is none: no solvent, a petroleum phase, or, unless `aqueous`, more than 10 mol % of other
/// components.
pub fn viscosity(st: &PhaseState, aqueous: bool) -> Option<Result<Transported, TransportError>> {
    if crate::liquid_viscosity::pseudo_mass_fraction(st) >= crate::cut_viscosity::PSEUDO_MASS_MIN {
        return None;
    }
    let mut own = 0.0;
    let mut any = false;
    for (x, c) in st.x.iter().zip(st.components) {
        let s = solvents::solvent(c);
        any |= s && *x > 0.0;
        if s || c.family == Family::Water {
            own += x;
        }
    }
    (any && (aqueous || own >= SOLUTION_MOLE_MIN)).then(|| solution(st))
}

/// One solvent of the phase, amounts of the same compound added.
struct Part<'a> {
    c: &'a TransportComponent,
    moles: f64,
    w: f64,
    data: Option<&'static Solvent>,
}

fn solution(st: &PhaseState) -> Result<Transported, TransportError> {
    let refused = |why: String| {
        Err(TransportError::Refused(format!(
            "liquid viscosity not calculated: {why} (D179)"
        )))
    };
    let (mut parts, mut water, mut co2, mut h2s, mut other, mut all) = (Vec::<Part>::new(), 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut water_mass = 0.0;
    for (&x, c) in st.x.iter().zip(st.components).filter(|(x, _)| **x > 0.0) {
        all += x;
        if solvents::solvent(c) {
            match parts.iter_mut().find(|p| p.c.cas == c.cas) {
                Some(p) => p.moles += x,
                None => parts.push(Part {
                    c,
                    moles: x,
                    w: 0.0,
                    data: table().iter().find(|s| s.cas == c.cas),
                }),
            }
        } else if c.family == Family::Water {
            water += x;
            water_mass += x * c.molar_mass;
        } else {
            match c.cas.as_str() {
                CARBON_DIOXIDE => co2 += x,
                HYDROGEN_SULFIDE => h2s += x,
                _ => other += x,
            }
        }
    }
    let mass = parts.iter().map(|p| p.moles * p.c.molar_mass).sum::<f64>() + water_mass;
    for p in &mut parts {
        p.w = p.moles * p.c.molar_mass / mass;
    }
    let ww = water_mass / mass;
    let share = 1.0 - ww;
    let dilute = share <= TRACE;
    let names = |f: &dyn Fn(&Part) -> bool| {
        let n: Vec<&str> = parts.iter().filter(|p| f(p)).map(|p| p.c.name.as_str()).collect();
        n.join(", ")
    };
    let (mut warnings, mut info) = (Vec::new(), Vec::new());

    // What no measurement stands behind.
    if let Some(p) = parts.iter().find(|p| p.w > TRACE && p.data.is_none()) {
        return refused(format!("the engine has no viscosity constants for {}", p.c.name));
    }
    let no_water_terms = |p: &Part| p.w > TRACE && p.data.is_some_and(|d| d.water.is_none());
    if ww > TRACE && parts.iter().any(no_water_terms) {
        return refused(format!(
            "{} with {:.1} mass % water; only one paper measured it, to 16 mass % of {0}. Pure {0} has a value to 1 mass % water",
            names(&no_water_terms),
            ww * 100.0
        ));
    }
    let main = |p: &Part| p.w > TRACE * share;
    if parts.iter().filter(|p| main(p)).count() > 1 {
        if ww < BLEND_WATER_MIN {
            return refused(format!(
                "{} together with only {:.1} mass % water; without water such mixtures were 25 % off on average, up to 132 %. From 10 mass % water there is a value",
                names(&main),
                ww * 100.0
            ));
        }
        info.push(format!(
            "liquid viscosity: {} together: 5 % off on average on 411 measured points, 20 % at most; nothing was fitted to such mixtures (D179)",
            names(&main)
        ));
    }

    // Temperature: a solvent within its own range, or a trace held at the ratio of the nearest end of it.
    let t = st.t;
    let outside = |p: &Part| p.data.is_some_and(|d| t < d.range[0] || t > d.range[3]);
    let held: f64 = parts.iter().filter(|p| outside(p)).map(|p| p.w).sum();
    if held > TRACE {
        let (lo, hi) = (parts.iter().filter(|p| outside(p)).filter_map(|p| p.data))
            .fold((0.0_f64, f64::INFINITY), |a, d| {
                (a.0.max(d.range[0]), a.1.min(d.range[3]))
            });
        return refused(format!(
            "{} at {t:.2} K; its constants hold from {lo:.0} to {hi:.0} K",
            names(&outside)
        ));
    }
    let lw = ln_water(t, st.p)?;
    let mut ln = lw + PRESSURE * share * share * st.p;
    for p in &parts {
        // Without terms for water a trace is water, as before D179.
        let Some(d) = p.data.filter(|d| d.water.is_some() || p.w > TRACE) else {
            continue;
        };
        let at = t.clamp(d.range[0], d.range[3]);
        let lw = if outside(p) { ln_water(at, st.p)? } else { lw };
        ln += p.w * d.part(at, lw, share);
        if p.w > TRACE {
            let text = format!(
                "liquid viscosity: {}: the engine's own regression of measured data; {} % off on average on papers it had not seen, up to {} %",
                p.c.name, d.error[0], d.error[1]
            );
            if p.c.cas == MEA {
                warnings.push(format!("{text}; three of the limits set beforehand are missed (D179)"));
            } else {
                info.push(format!("{text} (D179)"));
            }
            if t < d.range[1] || t > d.range[2] {
                warnings.push(format!(
                    "liquid viscosity: {} at {t:.2} K is outside {:.0} to {:.0} K, where the constants were tested; up to about 30 % off (D179)",
                    p.c.name, d.range[1], d.range[2]
                ));
            }
        }
    }
    if held > 0.0 {
        warnings.push(format!(
            "liquid viscosity: {}, at most 1 mass %, outside its temperatures: the ratio of solution to water is held at the nearest one (D179)",
            names(&outside)
        ));
    }
    if t < water_iapws::T_TRIPLE && ww > 0.0 {
        warnings.push("liquid viscosity: below 273.16 K water's value is extrapolated, about 3 % at 253 K; whether ice forms is not checked (D179)".into());
    }
    if st.p > PRESSURE_TESTED {
        warnings.push(format!(
            "liquid viscosity: the effect of pressure was tested to 420 bar, here {:.0} (D179)",
            st.p / 1e5
        ));
    }

    // Acid gas on an amine; what no amine can hold is only dissolved.
    let amine = |f: &dyn Fn(&str) -> bool| {
        (parts.iter().filter(|p| p.c.family == Family::Amine && f(&p.c.cas)))
            .fold((0.0, 0.0), |a, p| (a.0 + p.moles, a.1 + p.w))
    };
    let (mea, mea_w) = amine(&|c| c == MEA);
    let (_, not_mea_w) = amine(&|c| c != MEA);
    let (_, not_mdea_w) = amine(&|c| c != MDEA);
    let (amines, amines_w) = amine(&|_| true);
    let solution: f64 = water + parts.iter().map(|p| p.moles).sum::<f64>();
    let (zc, zs) = (co2 / solution, h2s / solution);
    let bound = (co2 + h2s).min(amines);
    let mut co2_measured = true;
    if amines_w > TRACE && bound > 0.0 {
        let per = |g: f64| g / amines;
        if co2 > 0.0 {
            let measured =
                not_mea_w <= TRACE && per(co2) <= CO2_LOADING_MAX * ROUNDING && mea_w <= CO2_MEA_MAX * ROUNDING;
            if !measured && zc > ACID_GAS_LEFT_OUT {
                return refused(format!(
                    "{:.2} mol of carbon dioxide per mol of {}. It raises the viscosity up to 2 to 3 times, and the tested correction is for monoethanolamine alone, to 50 mass % and 0.55 mol/mol",
                    per(co2),
                    names(&|p| p.c.family == Family::Amine)
                ));
            }
            co2_measured = measured;
            // With monoethanolamine in it the solution gets the rise below, and one message there (D180).
            if !measured && mea == 0.0 {
                warnings.push(format!(
                    "liquid viscosity: {:.2} mol of carbon dioxide per mol of amine, up to about 10 % too low: no tested correction here. {NO_CHEMISTRY}",
                    per(co2)
                ));
            }
        }
        if h2s > 0.0 {
            let measured = not_mdea_w <= TRACE && per(h2s) <= H2S_LOADING_MAX;
            if !measured && zs > ACID_GAS_LEFT_OUT {
                return refused(format!(
                    "{:.2} mol of hydrogen sulfide per mol of {}; measured in methyl diethanolamine alone, to 1.1 mol/mol",
                    per(h2s),
                    names(&|p| p.c.family == Family::Amine)
                ));
            }
            warnings.push(format!(
                "liquid viscosity: {:.2} mol of hydrogen sulfide per mol of amine left out, {}. {NO_CHEMISTRY}",
                per(h2s),
                if measured {
                    "at most 4 % in the one paper that measured it"
                } else {
                    "up to about 10 %"
                }
            ));
        }
    }
    let z = co2.min(CO2_LOADING_MAX * mea) / solution;
    if z > 0.0 {
        let rise = CO2_1 * z + CO2_2 * z * z;
        ln += rise;
        if amines_w > TRACE && !co2_measured {
            warnings.push(format!(
                "liquid viscosity: raised {:.2} times for carbon dioxide by a correction measured on monoethanolamine alone; untested {}, up to about 10 % off (D180). {NO_CHEMISTRY}",
                math::exp(rise),
                if not_mea_w > TRACE { "in a blend of amines" } else { "above 50 mass % amine or 0.55 mol/mol" }
            ));
        } else if amines_w > TRACE {
            warnings.push(format!(
                "liquid viscosity: raised {:.2} times for {:.2} mol of carbon dioxide per mol of monoethanolamine, 3 % off on average on 330 measured points{}. {NO_CHEMISTRY}",
                math::exp(rise),
                co2.min(CO2_LOADING_MAX * mea) / mea,
                if (293.0..=353.2).contains(&t) { "" } else { ", none at this temperature" }
            ));
        }
    }

    // Everything else dissolved, in proportion to the solvent: in water alone it is left out, as before.
    let dissolved = (other + co2 + h2s - bound).max(0.0) / all;
    if !dilute && dissolved > 1.0 - SOLUTION_MOLE_MIN {
        return refused(format!(
            "{:.0} mol % of the liquid is neither solvent nor water; mixtures with hydrocarbons were 22 % off on average, up to 87 %. Limit 10 mol %",
            dissolved * 100.0
        ));
    }
    ln += dissolved * share * (math::ln(DISSOLVED) - ln);
    if !dilute && dissolved > 1e-3 {
        warnings.push(format!(
            "liquid viscosity: {:.1} mol % of dissolved gas or hydrocarbon taken as 0.3 mPa s, 6 % off on average on 156 measured points, up to 18 % (D179)",
            dissolved * 100.0
        ));
    }
    Ok(Transported {
        value: math::exp(ln),
        warnings,
        info,
    })
}

const NO_CHEMISTRY: &str =
    "The flash has no amine chemistry, so the loading it finds may be far too low, and the viscosity with it (D179)";

#[cfg(test)]
mod tests;
