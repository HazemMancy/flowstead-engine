//! Warnings of a result with a glycol (task D180): what the cubic equation of state gets wrong there, and by how much.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! One warning per cause, each with the size of the error against measured data (docs/DECISIONS.md D180, VALIDATION V086
//! to V092). MEG = ethylene glycol, and so on.

use crate::PtFlash;
use fs_components::{Compound, Family};
use fs_thermo::{CubicPackage, GlycolGas, PhaseLabel, glycol_gas_pair};

/// A phase counts as a glycol liquid from this mole fraction of the glycol; below it a glycol is a trace in the phase.
const GLYCOL_LIQUID: f64 = 0.01;

/// Water in two natural gases dried by triethylene glycol, 59 measured states, 15 to 40 C, 60 to 125 bar (Qvistgaard et al. 2023): 9.2 % off on
/// average; with 1 mass % water in the glycol 24 % too dry on average, 33 % at worst.
pub const TEG_WATER_WARNING: &str = "Water in gas over triethylene glycol: about 10 % off on average. Above 98 mass % glycol about \
     25 % too dry (up to 33 %), not the safe side: do not use it for final dehydration design (D180).";
pub const DEG_WATER_WARNING: &str = "Diethylene glycol and water: fitted to one paper, 360 to 430 K (D180).";
pub const TEG_CP_WARNING: &str = "Liquid heat capacity of triethylene glycol is about 10 % too low (D180).";

/// What every warning of this module ends with; [`is_glycol_warning`] knows them by it.
const MARK: &str = "(D180).";

/// Whether a note of a stream is a warning of this module, for the level the caller gives it.
pub fn is_glycol_warning(note: &str) -> bool {
    note.ends_with(MARK)
}

fn names(c: &[&Compound]) -> String {
    let mut n: Vec<&str> = c.iter().map(|c| &*c.name).collect();
    n.sort_unstable();
    n.dedup();
    n.join(", ")
}

/// The warnings of `r`; `energy` false leaves out the one on the heat capacity.
pub(crate) fn glycol_warnings(pkg: &CubicPackage, r: &PtFlash, energy: bool) -> Vec<String> {
    let set: Vec<&Compound> = pkg.set.iter().collect();
    let glycols: Vec<usize> = (0..set.len()).filter(|&i| set[i].family == Family::Glycol).collect();
    let mut out = Vec::new();
    if glycols.is_empty() {
        return out;
    }
    let water = set.iter().position(|c| c.family == Family::Water);
    let is = |i: usize, name: &str| set[i].name == name;
    let (mut aromatics, mut in_aromatic, mut loose): (Vec<&Compound>, Vec<&Compound>, Vec<(usize, usize)>) =
        Default::default();
    let mut below: Vec<(usize, usize, &str)> = Vec::new();
    let (mut lost, mut teg, mut teg_water, mut deg_water) = (Vec::new(), false, false, false);
    for ph in &r.phases {
        let x = |i: usize| ph.x.get(i).copied().unwrap_or(0.0);
        if ph.label == PhaseLabel::Vapour {
            // The gas over a glycol: what is neither water nor a glycol is more than half of it.
            let carrier: f64 = (0..set.len())
                .filter(|i| Some(*i) != water && !glycols.contains(i))
                .map(x)
                .sum();
            if carrier > 0.5 {
                lost.extend(glycols.iter().copied().filter(|&g| x(g) > 0.0));
            }
            continue;
        }
        for &g in glycols.iter().filter(|&&g| x(g) >= GLYCOL_LIQUID) {
            teg |= is(g, "Triethylene glycol");
            if water.is_some_and(|w| x(w) > 0.0) {
                teg_water |= is(g, "Triethylene glycol");
                deg_water |= is(g, "Diethylene glycol");
            }
            for i in (0..set.len()).filter(|&i| x(i) > 0.0 && Some(i) != water && !glycols.contains(&i)) {
                if set[i].family == Family::Aromatic {
                    aromatics.push(set[i]);
                    in_aromatic.push(set[g]);
                    continue;
                }
                match glycol_gas_pair(set[g], set[i]) {
                    Some(GlycolGas { below: Some(error), .. }) => below.push((g, i, error)),
                    Some(_) => {}
                    None => loose.push((g, i)),
                }
            }
        }
    }
    if teg_water {
        out.push(TEG_WATER_WARNING.into());
    }
    if deg_water {
        out.push(DEG_WATER_WARNING.into());
    }
    if !lost.is_empty() {
        lost.sort_unstable();
        lost.dedup();
        let how: Vec<String> = lost
            .iter()
            .map(|&g| match &*set[g].name {
                "Ethylene glycol" => "ethylene glycol about 5 times".into(),
                "Triethylene glycol" => "triethylene glycol 1.5 to 7 times".into(),
                n => format!("{} not tested", n.to_lowercase()),
            })
            .collect();
        out.push(format!(
            "Glycol in the gas is overestimated: {} (D180).",
            how.join(", ")
        ));
    }
    below.sort_unstable();
    below.dedup();
    if !below.is_empty() {
        let how: Vec<String> = below
            .iter()
            .map(|(g, i, e)| format!("{} in {} up to {e}", set[*i].name, set[*g].name.to_lowercase()))
            .collect();
        out.push(format!(
            "Gas solubility in glycol, error on unseen data: {} (D180).",
            how.join(", ")
        ));
    }
    if !loose.is_empty() {
        // The one uncalibrated pair with a measured solubility: about twice too high at 303 K.
        let co2_in_deg = |&(g, i): &(usize, usize)| is(g, "Diethylene glycol") && set[i].cas == "124-38-9";
        if loose.iter().any(co2_in_deg) {
            out.push("Solubility of carbon dioxide in diethylene glycol is about 2 times too high at 303 K, one paper (D180).".into());
            loose.retain(|p| !co2_in_deg(p));
        }
    }
    if !loose.is_empty() {
        let gases: Vec<&Compound> = loose.iter().map(|&(_, i)| set[i]).collect();
        let hosts: Vec<&Compound> = loose.iter().map(|&(g, _)| set[g]).collect();
        out.push(format!(
            "Solubility of {} in {} is not calibrated: such pairs came out 2 to 4 times too high where measured (D180).",
            names(&gases),
            names(&hosts).to_lowercase()
        ));
    }
    if !aromatics.is_empty() {
        out.push(format!(
            "{} in {}: not usable for emissions, activity up to 97 % too low (D180).",
            names(&aromatics),
            names(&in_aromatic).to_lowercase()
        ));
    }
    if teg && energy {
        out.push(TEG_CP_WARNING.into());
    }
    debug_assert!(out.iter().all(|w| is_glycol_warning(w)));
    out
}
