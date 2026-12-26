//! k_ij and bond of the CPA pairs, with where each comes from and what it was tested on (task D185, DECISIONS D185).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The constants of the compounds are in `data/cpa/compounds.csv`. **Nothing here has a default:** a compound without
//! constants, and a pair of an associating compound without an entry, is an error that names it. Pairs in which
//! nothing associates keep the engine's own k_ij (`crate::kij`), so CPA without water, alcohols, glycols and amines
//! is the engine's SRK.
//!
//! "Out of sample" below: on papers or temperatures the value was not fitted to.

use super::{Bond, CpaCompound, CpaEos, CpaPair, CrossRule, Physical, Scheme, SiteKind};
use crate::ThermoError;
use crate::cubic::{EosConfig, EosFamily};
use crate::kij::{HydrocarbonKij, database_kij};
use crate::model::Critical;
use fs_components::{ComponentSet, Compound, CpaScheme};

/// Whether a pair meets every limit it was tested against.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Standing {
    /// All limits met on data the value had not seen.
    Tested(&'static str),
    /// A limit is missed: usable with this text as a warning.
    BelowStandard(&'static str),
}

/// One pair of an associating compound (`a`) with another.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairData {
    pub a: &'static str,
    pub b: &'static str,
    /// k = k0 + k1 T + k2 / T, T in K.
    pub k: [f64; 3],
    pub rule: CrossRule,
    /// "published: ..." or "own fit: ...".
    pub source: &'static str,
    pub standing: Standing,
}

use Standing::{BelowStandard, Tested};

const W: &str = "Water";
const MEG: &str = "Ethylene glycol";
const DEG: &str = "Diethylene glycol";
const TEG: &str = "Triethylene glycol";
const PG: &str = "Propylene glycol";

const SDS81: &str = "own fit: IUPAC-NIST SDS-81 to 373 K";
const HC_IN_WATER: &str = "the water content of the hydrocarbon is within its limit; the hydrocarbon dissolved in water is \
                           not (a third to a factor of 3 off)";
const ONE_T: &str = "one or two values at 298 to 313 K; follows the trend of n-hexane and n-heptane, tested on nothing";

const fn pair(
    a: &'static str,
    b: &'static str,
    k: [f64; 3],
    rule: CrossRule,
    source: &'static str,
    standing: Standing,
) -> PairData {
    PairData {
        a,
        b,
        k,
        rule,
        source,
        standing,
    }
}

const fn solvation(beta: f64) -> CrossRule {
    CrossRule::Solvation { beta }
}

/// Every pair, scores in DECISIONS D185.
pub const PAIRS: &[PairData] = &[
    // Water with what bonds to itself.
    pair(
        W,
        MEG,
        [-0.115, 0.0, 0.0],
        CrossRule::Elliott,
        "published: Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470, Table 4",
        Tested("bubble T 0.78 to 0.95 K, vapour 0.0035, water activity 0.0125 (four papers)"),
    ),
    pair(
        W,
        DEG,
        [-0.115, 0.0, 0.0],
        CrossRule::Cr1,
        "published: Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470, Table 3",
        Tested("bubble T 0.84 K, one paper; not tested near freezing"),
    ),
    pair(
        W,
        TEG,
        [-0.238, 0.0, 0.0],
        CrossRule::ElliottModified { e: -0.443 },
        "published: Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470, Table 4, fitted by them to Herskowitz 1984 at \
         332.6 K",
        BelowStandard(
            "below the standard: boiling points 2.3 K off (limit 1.0), water in dried gas 16 to 17 % off \
             (limit 10); for drying gas use Peng-Robinson (15 %), which also misses the 10 % limit",
        ),
    ),
    pair(
        W,
        PG,
        [-0.1483, 0.0, 0.0],
        CrossRule::Elliott,
        "own fit: Fendu and Oprea 2014 (doi 10.1021/je4009014)",
        Tested("water activity 0.014 at 298 K, 0.004 at freezing points"),
    ),
    pair(
        W,
        "Methanol",
        [-0.09, 0.0, 0.0],
        CrossRule::Elliott,
        "published: Kontogeorgis et al., Ind. Eng. Chem. Res. 45 (2006) 4869, Table 2 (298 to 523 K)",
        Tested("bubble T 0.53 K, vapour 0.011, water activity coefficient 0.002 (Kurihara 1993)"),
    ),
    pair(
        W,
        "Ethanol",
        [-0.0983, 0.0, 0.0],
        CrossRule::Elliott,
        "own fit: Kurihara et al. 1995",
        Tested("bubble T 0.28 K, vapour 0.008 (Kurihara 1993)"),
    ),
    pair(
        W,
        "Monoethanolamine",
        [-0.2176, 0.0, 0.0],
        CrossRule::Elliott,
        "own fit: Kim et al. 2008",
        BelowStandard("bubble T 1.4 K off (limit 1.0; Peng-Robinson 3.1); vapour 0.008 (Park and Lee 1997)"),
    ),
    // Water with gases.
    pair(
        W,
        "Carbon dioxide",
        [-0.222_73, 8.6175e-4, 0.0],
        solvation(0.1390),
        "own fit: Wiebe and Gaddy 1939, 1940, 1941",
        BelowStandard(
            "water in the gas 13 % off (limit 10), Peng-Robinson slightly better, 12 %; dissolved carbon \
             dioxide 3.9 %, Peng-Robinson 97 % (Spycher 2003, Appendix A)",
        ),
    ),
    pair(
        W,
        "Hydrogen sulfide",
        [0.103_28, 0.0, 0.0],
        solvation(0.2473),
        "own fit: Selleck et al. 1952, to 378 K",
        Tested("above 378 K: water in the gas 6.5 %, dissolved hydrogen sulfide 11.7 %"),
    ),
    pair(
        W,
        "Nitrogen",
        [-1.4507, 4.0417e-3, 0.0],
        CrossRule::None,
        "own fit: Rigby and Prausnitz 1968, 298 and 323 K; Chapoy et al. 2004",
        Tested("water in the gas 2.3 %, dissolved nitrogen 1.9 %; 274 to 373 K only"),
    ),
    pair(
        W,
        "Methane",
        [-0.029_248, 0.0, 0.0],
        CrossRule::None,
        "own fit: Olds et al. 1942, the colder half",
        Tested("water in the gas 4.2 %; dissolved methane not tested"),
    ),
    pair(
        W,
        "Ethane",
        [-0.467_44, 1.334e-3, 0.0],
        CrossRule::None,
        "own fit: Reamer et al. 1943, the colder half",
        Tested("water in the gas 5.5 %; dissolved ethane not tested"),
    ),
    pair(
        W,
        "Propane",
        [0.1135, 0.0, 0.0],
        CrossRule::None,
        "published: Qvistgaard et al., Fluid Phase Equilib. 565 (2023) 113660, Table 2, from Folas 2006",
        Tested("water in the gas 4.7 %; dissolved propane not tested"),
    ),
    pair(
        W,
        "N-butane",
        [0.128_05, 0.0, 0.0],
        CrossRule::None,
        "own fit: Reamer et al. 1952, the colder half",
        Tested("water in the gas 7.3 %; dissolved butane not tested"),
    ),
    // Water with liquid hydrocarbons.
    pair(
        W,
        "Benzene",
        [-0.0227, 0.0, 0.0],
        solvation(0.0628),
        SDS81,
        Tested("above 373 K: water in benzene 11.7 %, benzene in water 11.9 %"),
    ),
    pair(
        W,
        "Toluene",
        [-0.060_958, 0.0, 0.0],
        solvation(0.0501),
        SDS81,
        Tested("above 373 K: water in toluene 15.8 %, toluene in water 25 %"),
    ),
    pair(
        W,
        "Ethylbenzene",
        [-0.084_932, 0.0, 0.0],
        solvation(0.0446),
        SDS81,
        Tested("above 373 K: water in ethylbenzene 14.4 %, ethylbenzene in water 22.5 %"),
    ),
    pair(
        W,
        "p-Xylene",
        [-0.091_693, 0.0, 0.0],
        solvation(0.0400),
        SDS81,
        Tested("above 373 K: water in p-xylene 2.6 % (one value), p-xylene in water 28.6 %"),
    ),
    pair(
        W,
        "m-Xylene",
        [-0.089_607, 0.0, 0.0],
        solvation(0.0455),
        SDS81,
        BelowStandard("water in m-xylene 35 % off above 373 K (limit 11); Peng-Robinson is better, 17 %"),
    ),
    pair(
        W,
        "o-Xylene",
        [-0.072_856, 0.0, 0.0],
        solvation(0.0481),
        "own fit: IUPAC-NIST SDS-81, three values of water in o-xylene",
        BelowStandard("no data left to test it on"),
    ),
    pair(
        W,
        "Isopentane",
        [-0.0641, 0.0, 0.0],
        CrossRule::None,
        "own fit: IUPAC-NIST SDS-81",
        BelowStandard(HC_IN_WATER),
    ),
    pair(
        W,
        "N-hexane",
        [-0.0848, 0.0, 0.0],
        CrossRule::None,
        SDS81,
        BelowStandard(HC_IN_WATER),
    ),
    pair(
        W,
        "N-heptane",
        [-0.0884, 0.0, 0.0],
        CrossRule::None,
        "own fit: IUPAC-NIST SDS-81",
        BelowStandard(HC_IN_WATER),
    ),
    pair(
        W,
        "N-octane",
        [-0.0867, 0.0, 0.0],
        CrossRule::None,
        SDS81,
        BelowStandard(HC_IN_WATER),
    ),
    pair(
        W,
        "N-nonane",
        [-0.0814, 0.0, 0.0],
        CrossRule::None,
        "own fit: IUPAC-NIST SDS-81",
        BelowStandard(ONE_T),
    ),
    pair(
        W,
        "N-decane",
        [-0.0727, 0.0, 0.0],
        CrossRule::None,
        SDS81,
        BelowStandard(
            "water in n-decane 17 % off above 373 K (limit 5), Peng-Robinson 17 % too; n-decane in water \
             about 98 % low",
        ),
    ),
    pair(
        W,
        "N-undecane",
        [-0.0970, 0.0, 0.0],
        CrossRule::None,
        "own fit: IUPAC-NIST SDS-81",
        BelowStandard(ONE_T),
    ),
    pair(
        W,
        "N-dodecane",
        [-0.1098, 0.0, 0.0],
        CrossRule::None,
        "own fit: IUPAC-NIST SDS-81",
        BelowStandard(ONE_T),
    ),
    pair(
        W,
        "Cyclohexane",
        [0.051, 0.0, 0.0],
        CrossRule::None,
        "published: Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470, Table 6 (290 to 340 K)",
        BelowStandard("water in cyclohexane 36 % off above 373 K (limit 20); Peng-Robinson is better, 18 %"),
    ),
    // Glycols with gases: k fitted to the gas dissolved in the dry glycol.
    pair(
        MEG,
        "Methane",
        [0.124, 0.0, 0.0],
        CrossRule::None,
        "published: Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470, Table 6 (323 K)",
        BelowStandard(
            "dissolved methane 6, 6 and 20 % off on three papers, 16 % over all points (limit 15); \
             Peng-Robinson 16 %",
        ),
    ),
    pair(
        MEG,
        "Ethane",
        [0.0980, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1016/j.fluid.2005.12.032, the colder half",
        Tested("the hotter half 5.8 %, one paper"),
    ),
    pair(
        MEG,
        "Carbon dioxide",
        [0.0591, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1021/acs.jced.7b00537",
        Tested("four other papers 6.5 to 18 %, 13 % on average"),
    ),
    pair(
        MEG,
        "Hydrogen sulfide",
        [-0.0022, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1021/acs.jced.5b00680",
        Tested("another paper 11 %"),
    ),
    pair(
        DEG,
        "Ethane",
        [0.0957, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1021/je050219z, the colder half",
        Tested("the hotter half 6.2 %, one paper"),
    ),
    pair(
        TEG,
        "Methane",
        [0.1901, 0.0, 0.0],
        CrossRule::None,
        "own fit, one k for methane, ethane and propane: the real gas of Qvistgaard et al. 2023",
        Tested("gas dissolved from the synthetic gas 7.9 %"),
    ),
    pair(
        TEG,
        "Ethane",
        [0.1901, 0.0, 0.0],
        CrossRule::None,
        "own fit, one k for methane, ethane and propane: the real gas of Qvistgaard et al. 2023",
        Tested("gas dissolved from the synthetic gas 7.9 %"),
    ),
    pair(
        TEG,
        "Propane",
        [0.1901, 0.0, 0.0],
        CrossRule::None,
        "own fit, one k for methane, ethane and propane: the real gas of Qvistgaard et al. 2023",
        Tested("gas dissolved from the synthetic gas 7.9 %"),
    ),
    pair(
        TEG,
        "Carbon dioxide",
        [0.0213, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1016/j.fluid.2016.03.007, the colder half",
        Tested("the hotter half 3.3 %, one paper"),
    ),
    pair(
        TEG,
        "Hydrogen sulfide",
        [-0.0734, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1016/j.fluid.2011.12.025, the colder half",
        Tested("the hotter half 5.9 %, one paper"),
    ),
    pair(
        PG,
        "Methane",
        [0.2227, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1016/j.fluid.2009.12.006, the colder half",
        Tested("the hotter half 12.8 %, one paper"),
    ),
    pair(
        PG,
        "Carbon dioxide",
        [0.0483, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1016/j.jct.2019.05.003",
        BelowStandard(
            "dissolved carbon dioxide 24 and 49 % off on two other papers (limit 15); Peng-Robinson is \
             better, 31 %",
        ),
    ),
    pair(
        PG,
        "Hydrogen sulfide",
        [-0.0092, 0.0, 0.0],
        CrossRule::None,
        "own fit: doi 10.1021/acs.jced.5b00680, the colder half",
        Tested("the hotter half 8.8 %, one paper"),
    ),
];

/// The entry of a pair, in either order.
pub fn find(a: &str, b: &str) -> Option<&'static PairData> {
    PAIRS.iter().find(|p| (p.a == a && p.b == b) || (p.a == b && p.b == a))
}

fn compound(c: &Compound) -> Result<CpaCompound, ThermoError> {
    let missing = || ThermoError::MissingData {
        compound: c.name.to_string(),
        property: "CPA constants ([cpa])",
    };
    let data = c.cpa.as_ref().ok_or_else(missing)?.value;
    let (physical, scheme) = match (data.scheme, data.fitted) {
        (CpaScheme::Inert, None) => (Physical::Srk, Scheme::Inert),
        (CpaScheme::Donor, None) => (Physical::Srk, Scheme::Solvating(SiteKind::Donor)),
        (CpaScheme::Acceptor, None) => (Physical::Srk, Scheme::Solvating(SiteKind::Acceptor)),
        (s @ (CpaScheme::TwoB | CpaScheme::FourC), Some(f)) => {
            let bond = Bond {
                energy: f.energy,
                beta: f.beta,
            };
            let physical = Physical::Fitted {
                a0: f.a0,
                b: f.b,
                c1: f.c1,
                tc: f.tc,
            };
            let four = s == CpaScheme::FourC;
            (physical, if four { Scheme::FourC(bond) } else { Scheme::TwoB(bond) })
        }
        _ => return Err(missing()),
    };
    Ok(CpaCompound {
        critical: Critical {
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
        },
        physical,
        scheme,
        quantum: None,
        multiphase_trial: scheme != Scheme::Inert,
    })
}

fn associates(c: &CpaCompound) -> bool {
    matches!(c.scheme, Scheme::TwoB(_) | Scheme::FourC(_))
}

/// The CPA model of a component list from the database, and the pairs of associating compounds it uses, for their
/// warnings. No package uses it yet (task D187).
pub fn from_database(set: &ComponentSet) -> Result<(CpaEos, Vec<&'static PairData>), ThermoError> {
    let names: Vec<&str> = set.iter().map(|c| &*c.name).collect();
    let mut compounds = set.iter().map(compound).collect::<Result<Vec<_>, _>>()?;
    // What the engine's SRK knows of a compound besides Tc, Pc and omega comes from the one place that makes it (D233).
    let srk = EosConfig::of(set, EosFamily::Srk);
    let bonds = compounds.iter().any(associates);
    for (i, c) in compounds.iter_mut().enumerate() {
        c.quantum = srk.quantum[i];
        // A site gives a trial phase only where something can bond.
        c.multiphase_trial = srk.multiphase_trial[i] || (bonds && c.multiphase_trial);
    }
    let engine = database_kij(set, HydrocarbonKij::default())?;
    let (mut pairs, mut used) = (Vec::new(), Vec::new());
    for i in 0..names.len() {
        for j in (i + 1)..names.len() {
            if associates(&compounds[i]) || associates(&compounds[j]) {
                let p = find(names[i], names[j]).ok_or_else(|| ThermoError::MissingData {
                    compound: format!("The pair {} and {}", names[i], names[j]),
                    property: "CPA interaction (k_ij and bond)",
                })?;
                used.push(p);
                pairs.push(CpaPair {
                    i,
                    j,
                    kij: p.k,
                    rule: p.rule,
                });
            } else if let Some(e) = engine
                .entries
                .iter()
                .find(|e| (e.i, e.j) == (i, j) || (e.i, e.j) == (j, i))
            {
                pairs.push(CpaPair {
                    i,
                    j,
                    kij: [e.k, 0.0, 0.0],
                    rule: CrossRule::None,
                });
            }
        }
    }
    Ok((CpaEos::new(&compounds, &pairs)?, used))
}
