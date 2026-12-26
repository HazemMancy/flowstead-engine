//! CPA parameters used as test inputs only (task K1, D182). The data files are a later step; nothing here ships.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Units as printed: b in L/mol, a0 in bar L2/mol2, energy in bar L/mol.
//!
//! - Water, methanol: Kontogeorgis et al., Fluid Phase Equilib. 158-160 (1999) 201, Table 1, from the page image.
//! - "Water, thesis": **second-hand**, only to repeat the coordinator's independent values with the inputs they had:
//!   Raghunanan, thesis UKZN 2024, Table B.2, converted from monomer Tc, Pc, m.
//! - The Tc of each set: Kontogeorgis et al., Ind. Eng. Chem. Res. 45 (2006) 4855, Table A1, from the page image.
//! - Glycols, and n-heptane as fitted for CPA: Derawi et al., Fluid Phase Equilib. 209 (2003) 163, Tables 5 and 8, from
//!   the page images. The same constants stand in the paper of 2006.
//! - k_ij and solvation betas: own fits of the D181 design unless said otherwise.
#![allow(
    dead_code,
    clippy::type_complexity,
    clippy::unwrap_used,
    clippy::panic,
    reason = "shared by several test files"
)]

use fs_components::{ComponentSet, Database};
use fs_thermo::Critical;
use fs_thermo::cpa::{Bond, CpaCompound, CpaEos, CpaPair, CrossRule, Physical, Scheme, SiteKind};

/// Name, b, a0, c1, energy, beta, Tc of the set, four sites?
pub const SETS: [(&str, f64, f64, f64, f64, f64, f64, bool); 8] = [
    ("Water", 0.014515, 1.2277, 0.67359, 166.55, 0.0692, 647.29, true),
    ("Water, thesis", 0.014501, 1.2281, 0.67345, 166.56, 0.0692, 647.13, true),
    ("Methanol", 0.030978, 4.0531, 0.43102, 245.91, 0.0161, 512.64, false),
    ("MEG", 0.0514, 10.819, 0.6744, 197.52, 0.0141, 720.0, true),
    ("PG", 0.0675, 13.836, 0.9372, 174.42, 0.0190, 626.0, true),
    ("DEG", 0.0921, 26.408, 0.7991, 196.84, 0.0064, 744.6, true),
    ("TEG", 0.1321, 39.126, 1.1692, 143.37, 0.0188, 769.5, true),
    // The same constants; with water the pair D185 ships: the modified Elliott rule.
    ("TEG, D185", 0.1321, 39.126, 1.1692, 143.37, 0.0188, 769.5, true),
];

/// Compounds with one solvating site: the acid gases bond to the acceptors of water, the aromatics to its hydrogens
/// (ruling of the M5 coordinator, D182).
fn solvating(name: &str) -> Option<SiteKind> {
    match name {
        "Carbon dioxide" | "Hydrogen sulfide" => Some(SiteKind::Donor),
        "Benzene" | "Toluene" => Some(SiteKind::Acceptor),
        _ => None,
    }
}

pub fn is_set(name: &str) -> bool {
    SETS.iter().any(|s| s.0 == name)
}

/// The compound of a set.
fn plain(name: &str) -> &str {
    name.strip_suffix(", thesis")
        .or(name.strip_suffix(", D185"))
        .unwrap_or(name)
}

/// Critical constants only steer starting values and labels here. Those of the glycols: Derawi 2003, Table 5; the
/// acentric factors of the glycols are round numbers.
fn critical(name: &str) -> Critical {
    let name = plain(name);
    match name {
        "MEG" => (720.0, 8.20e6, 0.5),
        "PG" => (626.0, 6.10e6, 1.1),
        "DEG" => (744.6, 4.60e6, 0.6),
        "TEG" => (769.5, 3.32e6, 0.75),
        "n-heptane, fitted" => (540.2, 2.736e6, 0.349),
        _ => {
            let set = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
            let c = set.iter().next().unwrap();
            return Critical {
                tc: c.tc.value,
                pc: c.pc.value,
                omega: c.omega.value,
            };
        }
    }
    .into_critical()
}

trait IntoCritical {
    fn into_critical(self) -> Critical;
}
impl IntoCritical for (f64, f64, f64) {
    fn into_critical(self) -> Critical {
        Critical {
            tc: self.0,
            pc: self.1,
            omega: self.2,
        }
    }
}

pub fn compound(name: &str) -> CpaCompound {
    let base = CpaCompound {
        critical: critical(name),
        physical: Physical::Srk,
        scheme: Scheme::Inert,
        quantum: None,
        multiphase_trial: is_set(name) || solvating(name).is_some(),
    };
    if name == "n-heptane, fitted" {
        return CpaCompound {
            physical: Physical::Fitted {
                a0: 28.944 * 0.1,
                b: 0.1249e-3,
                c1: 0.9146,
                tc: 540.2,
            },
            ..base
        };
    }
    if let Some(&(_, b, a0, c1, e, beta, tc, four)) = SETS.iter().find(|s| s.0 == name) {
        let bond = Bond {
            energy: e * 100.0,
            beta,
        };
        return CpaCompound {
            physical: Physical::Fitted {
                a0: a0 * 0.1,
                b: b * 1e-3,
                c1,
                tc,
            },
            scheme: if four { Scheme::FourC(bond) } else { Scheme::TwoB(bond) },
            ..base
        };
    }
    if let Some(kind) = solvating(name) {
        return CpaCompound {
            scheme: Scheme::Solvating(kind),
            ..base
        };
    }
    base
}

/// k_ij(T) and rule of a pair. Pairs the design does not give get k = 0 and, where they can bond, CR-1 or the beta of
/// the same compound with water: states for the numerics, not physics.
pub fn pair(a: &str, b: &str) -> ([f64; 3], CrossRule) {
    if matches!((a, b), ("Water", "TEG, D185") | ("TEG, D185", "Water")) {
        return ([-0.238, 0.0, 0.0], CrossRule::ElliottModified { e: -0.443 });
    }
    let (a, b) = (plain(a), plain(b));
    let known = |x: &str, y: &str| -> Option<([f64; 3], CrossRule)> {
        Some(match (x, y) {
            // Kontogeorgis et al., Ind. Eng. Chem. Res. 45 (2006) 4869 (Part 2), Table 2, Elliott, 298 to 523 K.
            ("Water", "Methanol") => ([-0.09, 0.0, 0.0], CrossRule::Elliott),
            // Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470, Table 3, CR-1, at 297.60 K.
            ("Water", "TEG") => ([-0.211, 0.0, 0.0], CrossRule::Cr1),
            ("Water", "MEG") => ([-0.1155, 0.0, 0.0], CrossRule::Elliott),
            ("Water", "DEG") => ([-0.1153, 0.0, 0.0], CrossRule::Cr1),
            ("Water", "PG") => ([-0.1483, 0.0, 0.0], CrossRule::Elliott),
            ("Water", "Carbon dioxide") => ([-0.2223, 8.58e-4, 0.0], CrossRule::Solvation { beta: 0.139 }),
            ("Water", "Hydrogen sulfide") => ([0.1020, 0.0, 0.0], CrossRule::Solvation { beta: 0.249 }),
            ("Water", "Benzene") => ([-0.0234, 0.0, 0.0], CrossRule::Solvation { beta: 0.063 }),
            ("Water", "Toluene") => ([-0.0617, 0.0, 0.0], CrossRule::Solvation { beta: 0.050 }),
            ("Water", "Methane") => ([-0.0516, 0.0, 0.0], CrossRule::None),
            ("Water", "Nitrogen") => ([-1.428, 3.95e-3, 0.0], CrossRule::None),
            // Derawi 2003, Table 5.
            ("n-heptane, fitted", "MEG") => ([0.047, 0.0, 0.0], CrossRule::None),
            ("n-heptane, fitted", "DEG") => ([0.065, 0.0, 0.0], CrossRule::None),
            ("n-heptane, fitted", "TEG") => ([0.094, 0.0, 0.0], CrossRule::None),
            _ => return None,
        })
    };
    if let Some(p) = known(a, b).or_else(|| known(b, a)) {
        return p;
    }
    let rule = match (is_set(a), is_set(b)) {
        (true, true) => CrossRule::Cr1,
        (true, false) if solvating(b).is_some() => pair("Water", b).1,
        (false, true) if solvating(a).is_some() => pair("Water", a).1,
        _ => CrossRule::None,
    };
    ([0.0; 3], rule)
}

pub fn pairs(names: &[&str]) -> Vec<CpaPair> {
    let mut v = Vec::new();
    for i in 0..names.len() {
        for j in (i + 1)..names.len() {
            let (kij, rule) = pair(names[i], names[j]);
            v.push(CpaPair { i, j, kij, rule });
        }
    }
    v
}

/// A binary with its own k_ij and rule.
pub fn binary(names: [&str; 2], k: f64, rule: CrossRule) -> CpaEos {
    let kij = [k, 0.0, 0.0];
    CpaEos::new(&names.map(compound), &[CpaPair { i: 0, j: 1, kij, rule }]).unwrap()
}

pub fn model(names: &[&str]) -> CpaEos {
    let c: Vec<CpaCompound> = names.iter().map(|n| compound(n)).collect();
    CpaEos::new(&c, &pairs(names)).unwrap()
}
