//! The engine's own binary interaction parameters (DECISIONS D63; DATA_SOURCES section 3).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Sources, each checked by the owner against the paper (the PDFs are cited, never stored):
//! - [CP67] Chueh, P.L., Prausnitz, J.M., AIChE J. 13(6) (1967) 1099-1107, Eq. 12, p. 1101:
//!   `k_ij = 1 - [ (Vci Vcj)^(1/6) / ((Vci^(1/3) + Vcj^(1/3)) / 2) ]^n`. The paper's n is 3, for paraffins; the
//!   default here is n = 1, "HYSYS parity (D25), not from the 1967 paper" (HYSYS's choice, D63).
//! - [G92] Gao et al., Fluid Phase Equilib. 74 (1992) 85-93, Eqs. 8, 9: `1 - k_ij = [2 sqrt(Tci Tcj) / (Tci +
//!   Tcj)]^Zcij`, `Zcij = (Zci + Zcj) / 2`. Hydrocarbon pairs only (C1 to C10); an option.
//! - [N88] Nishiumi, H., Arai, T., Takeuchi, K., Fluid Phase Equilib. 42 (1988) 43-62, Eqs. 17 to 19, Tables 9
//!   and 10: `k_ij = 1 - m_ij`, `m_ij = C + D r + E r^2`, `C = c1 + c2 |wi - wj|`, `D = d1 + d2 |wi - wj|`,
//!   `r = Vc(larger) / Vc(smaller)`. Used for the pairs with N2, CO2 or H2S. Group 6 d1 = -0.0084 and Table 9
//!   alkene-alkene = group 2 are as printed: the owner's 200 dpi reading (2026-11-15) shows the minus sign and the
//!   "2", so the earlier "misprints" (D63) were scan quality; the values are unchanged. Tested against Tables 1
//!   to 8 (`tests/kij_papers.rs`).
//!
//! - [SW92] Soreide, I., Whitson, C.H., Fluid Phase Equilib. 77 (1992) 217-240: Table 5 (p. 229) k_NA for water
//!   with C1, C2, C3, n-C4, N2, CO2; Eq. 17 (p. 231) for H2S, k = 0.19031 - 0.05965 T / Tc,H2S with their Table 3
//!   Tc,H2S = 373.2 K; p. 236: 0.5 for the hydrocarbon / water pairs not in Table 5 (owner's transcription, D90).
//! - Water with methane, ethane, propane and n-butane: one constant k_ij each, fitted by the engine (its database
//!   constants, the default PR1980 water alpha, its two-phase flash) to the water contents SW92 used (Olds 1942,
//!   Reamer 1943, Kobayashi and Katz 1953, Reamer 1952; `fs_validation::water_content`, VALIDATION V042; D90).
//! - Water with the C5+ hydrocarbons, N2, H2S and methanol (D130, task M4-7): fitted by the engine (the same
//!   constants, alpha and flash; `fs_validation::water_pairs` and `validation/literature/water-pairs/
//!   fit_water_pairs.py`) to the M4-5 data (D129), each accepted only after an out-of-sample test (or, with data at
//!   one temperature, the C5-C10 n-alkane trend test) under the owner's standard. The objective is the water content
//!   of the non-aqueous phase (hydrocarbon and gas pairs) or the bubble pressure (methanol). Pairs that failed, or
//!   have no accepted water-side data, keep their earlier value and say so.
//!
//! - [PCS24] Pedersen, K.S., Christensen, P.L., Shaikh, J.A., Phase Behavior of Petroleum Reservoir Fluids, 3rd ed.,
//!   CRC Press 2024: p. 138 (hydrocarbon-hydrocarbon k_ij zero) and Table 4.2, p. 107 (the pairs with N2, CO2 and
//!   H2S, SRK and PR blocks), transcribed from the page image (`validation/literature/kij/pedersen-2024-table-4.2.csv`).
//!   The set of Pedersen-characterised fluids (`HydrocarbonKij::Pedersen2024`, D156). Two misprints ruled against
//!   in-book witnesses: CO2-C7+ 0.1000 (printed 0.0100; Tables 7.12, 7.16, 9.16, 9.23) and PR N2-CO2 -0.0170
//!   (printed +0.0170; Table 7.12). H2S-C7+ 0 is the book's.
//!
//! Pairs no source covers get 0 and say so.

use crate::ThermoError;
use crate::cubic::{EosFamily, KijMatrix};
use fs_components::{ComponentSet, Compound, Family};
use fs_numerics::math;

/// How hydrocarbon-hydrocarbon pairs are estimated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HydrocarbonKij {
    /// [CP67] Eq. 12 with exponent `n`. Default n = 1 (HYSYS parity, D63); the paper's value is 3.
    ChuehPrausnitz { n: f64 },
    /// [G92] Eqs. 8, 9.
    Gao,
    /// All hydrocarbon pairs zero.
    Zero,
    /// The whole set of [PCS24] for Pedersen-characterised fluids (D156): every hydrocarbon pair zero (p. 138), the
    /// pairs with N2, CO2 and H2S from Table 4.2 (the SRK block for SRK, the PR block for PR and PR78). Pairs the
    /// table does not cover (water, other compounds, C4 and C5 isomers it does not list) keep the engine's (D63).
    Pedersen2024 { family: EosFamily },
}

/// Which water-pair k_ij (D90).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum WaterKij {
    /// The default set: methane, ethane, propane, n-butane fitted by the engine with the PR1980 alpha (D90); the C5+
    /// pairs, N2, H2S and methanol fitted and tested by the engine (D130); CO2 from [SW92] (provisional, the D130
    /// refit failed); other hydrocarbons 0.5 ([SW92] p. 236, a placeholder with its reason).
    #[default]
    Engine,
    /// [SW92] Table 5 and Eq. 17 for every listed pair, 0.5 for other hydrocarbons: with `WaterAlpha::SW92`, the
    /// named SW92 option.
    SoreideWhitson1992,
}

/// The water pairs fitted and tested in D130 (owner's rulings of 2026-11-19): name, (k0, k2) of k = k0 + k2 / T,
/// the fit data, the test, and a note.
const D130: &[(&str, f64, f64, &str, &str, &str)] = &[
    (
        "Isopentane",
        0.4660,
        0.0,
        "SDS-81 Part 1 Table 10 (R, T)",
        "leave one reference out",
        "",
    ),
    (
        "N-hexane",
        0.4541,
        0.0,
        "SDS-81 Part 4 Table 8 (R, T, up to 373 K)",
        "the same table above 373 K",
        "",
    ),
    (
        "N-heptane",
        0.4537,
        0.0,
        "SDS-81 Part 5 Table 18 (R, T)",
        "leave one reference out",
        "",
    ),
    (
        "N-nonane",
        0.4567,
        0.0,
        "SDS-81 Part 8 Table 12 (T)",
        "the C5-C10 n-alkane trend",
        "; fitted at 298 K only",
    ),
    (
        "N-undecane",
        0.4491,
        0.0,
        "SDS-81 Part 10 Table 7 (T)",
        "the C5-C10 n-alkane trend",
        "; fitted at 298-313 K only",
    ),
    (
        "N-dodecane",
        0.4438,
        0.0,
        "SDS-81 Part 10 Table 18 (T)",
        "the C5-C10 n-alkane trend",
        "; fitted at 298-313 K only",
    ),
    (
        "N-tridecane",
        0.4400,
        0.0,
        "Schatzberg 1963 (SDS-81 Part 11 data sheet 2.7)",
        "the C5-C10 n-alkane trend",
        "; fitted at 298-313 K only",
    ),
    (
        "Cyclohexane",
        0.53295,
        -9.53479,
        "SDS-81 Part 3 Table 10 (R, T, up to 373 K)",
        "the same table above 373 K",
        "; k = 0.53295 - 9.53479 / T (T in K): one constant failed the test",
    ),
    (
        "Benzene",
        0.2856,
        0.0,
        "SDS-81 Part 2 Table 4 (R, T, up to 373 K)",
        "the same table above 373 K",
        "",
    ),
    (
        "Toluene",
        0.2788,
        0.0,
        "SDS-81 Part 5 Table 6 (R, T, up to 373 K)",
        "the same table above 373 K",
        "",
    ),
    (
        "Ethylbenzene",
        0.2930,
        0.0,
        "SDS-81 Part 6 Table 6 (R, T, up to 373 K)",
        "the same table above 373 K",
        "",
    ),
    (
        "o-Xylene",
        0.2847,
        0.0,
        "SDS-81 Part 6 Table 9 (R, T)",
        "leave one reference out",
        "",
    ),
    (
        "p-Xylene",
        0.3033,
        0.0,
        "SDS-81 Part 6 Table 16 (R, T, up to 373 K)",
        "the same table above 373 K (one value)",
        "",
    ),
    (
        "Nitrogen",
        0.4659,
        0.0,
        "Rigby and Prausnitz 1968, Table I, 25 and 50 C",
        "the same table, 75 and 100 C",
        "",
    ),
    (
        "Hydrogen sulfide",
        0.1647,
        0.0,
        "Selleck, Carmichael and Sage 1952, Table III (gas), 100-220 F",
        "the same table, 280 and 340 F",
        "",
    ),
    // D149: refitted on the IUPAC critical constants (Gude and Teja 1995) by D130's procedure; was -0.0729.
    (
        "Methanol",
        -0.0780,
        0.0,
        "Kurihara et al. 1995, Table 2 (bubble P)",
        "Kurihara et al. 1993, Table II (bubble T, y)",
        "",
    ),
];

/// D131 (owner's rulings on D130's open questions, 2026-11-19): fitted values shipped below the D130 standard.
/// Name, (k0, k1, k2) of k = k0 + k1 T + k2 / T, the verdict the label starts with, the fit data, the test, a note.
/// - Rule 2: the pair meets D130's absolute limit (20 % SDS-81, 10 % gases) but not the 2 x fit factor, and beats
///   the earlier shipped value on the same out-of-sample set (`review_d131.py`, `d131_results.json`).
/// - Rule 3: ethanol, MEA, MDEA take their D130 constants (they beat k = 0 on every measure and remove the false
///   liquid splits); a result with water and one of them carries [`water_below_standard_reason`]'s warning.
type BelowStandardRow = (
    &'static str,
    [f64; 3],
    &'static str,
    &'static str,
    &'static str,
    &'static str,
);
const D131: &[BelowStandardRow] = &[
    (
        "Carbon dioxide",
        [0.11942, 0.000245014, 0.0],
        "tested; below the 2x standard (D130)",
        "Wiebe and Gaddy 1941, Table II",
        "Spycher, Pruess and Ennis-King 2003, Appendix A (13 other references): 9.70 % against 9.74 % for SW92's 0.1896",
        "; k = 0.11942 + 2.45014e-4 T (T in K)",
    ),
    (
        "N-decane",
        [0.4604, 0.0, 0.0],
        "tested; below the 2x standard (D130)",
        "SDS-81 Part 9 Table 20 (R, T, up to 373 K)",
        "the same table above 373 K: 17.31 % against 22.97 % for 0.5",
        "",
    ),
    (
        "m-Xylene",
        [0.40734, 0.0, -36.5317],
        "tested; below the 2x standard (D130)",
        "SDS-81 Part 6 Table 13 (R, T, up to 373 K)",
        "the same table above 373 K: 16.75 % against 56.55 % for 0.5",
        "; k = 0.40734 - 36.5317 / T (T in K)",
    ),
    // D149: refitted on the IUPAC critical constants (Gude and Teja 1995) by D130's procedure; was -0.0988.
    (
        "Ethanol",
        [-0.1041, 0.0, 0.0],
        "fitted; below the D130 standard; on the CPA list",
        "Kurihara et al. 1995, Table 3 (bubble P)",
        "Kurihara et al. 1993, Table II: bubble T 0.67 K, y 0.027 (limit 0.02)",
        "",
    ),
    (
        "Monoethanolamine",
        [-0.1036, 0.0, 0.0],
        "fitted; below the D130 standard; on the CPA list",
        "Kim, Svendsen and Borresen 2008, Tables 6 and 7 (bubble P)",
        "Park and Lee 1997, Table 2: bubble T 3.14 K (limit 1.0 K), y 0.035",
        "",
    ),
    (
        "Methyl diethanolamine",
        [-0.2054, 0.0, 0.0],
        "fitted; below the D130 standard; on the CPA list",
        "Kim, Svendsen and Borresen 2008, Table 8 (bubble P)",
        "Voutsas, Vrachnos and Magoulas 2004, Table 2: bubble T 3.32 K (limit 1.0 K)",
        "",
    ),
];

/// D180 (coordinator's rulings Q3, Q4 and change 2): water with the glycols, by D130's procedure on the shipped constants
/// (`validation/literature/glycols/`). Name, (k0, k1, k2) of k = k0 + k1 T + k2 / T, the label. The warnings are in
/// `fs_flash::glycol_warnings`.
const D180_WATER: &[(&str, [f64; 3], &str)] = &[
    (
        "Ethylene glycol",
        [-0.00820, 0.0, -22.172],
        "fitted to Horstmann et al. 2004 by the engine, tested on three papers (bubble T 0.9 K, y 0.017) and on Marcolli \
         and Peter 2005 (water activity 0.008), D180; k = -0.00820 - 22.172 / T (T in K)",
    ),
    (
        "Diethylene glycol",
        [-0.1560, 0.0, 0.0],
        "fitted to Chouireb et al. 2018 at 50 kPa by the engine, tested on the same paper at 70 and 100 kPa (bubble T 0.9 K); \
         one paper, D180",
    ),
    (
        "Triethylene glycol",
        [-0.1364, 0.0, -35.09],
        "fitted; below the D130 standard: fitted to six sources by the engine (water in natural gas dried by it, activity, bubble P); \
         8.6 % off on a source left out, 9 % on the dried gas, D180; k = -0.1364 - 35.09 / T (T in K)",
    ),
    (
        "Propylene glycol",
        [-0.10762, 1.4125e-4, 0.0],
        "fitted to Fendu and Oprea 2014 by the engine, tested on Marcolli and Peter 2005 (water activity 0.010) and on freezing \
         points (0.015), D180; k = -0.10762 + 1.4125e-4 T (T in K)",
    ),
];

/// A gas or light hydrocarbon in a glycol (D180, coordinator's ruling Q8 and change 3).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GlycolGas {
    pub k: f64,
    pub label: &'static str,
    /// For a pair shipped below the standard set beforehand (15 % on unseen data): its worst error there. `None`: met.
    pub below: Option<&'static str>,
}

/// Glycol, gas, k, label, error on unseen data when the limit of 15 % is missed. The rows with an error were ruled after
/// their scores were known: they beat k = 0 on every data set left out, and add no liquid split.
const D180_GAS: &[(&str, &str, GlycolGas)] = &[
    (
        "Ethylene glycol",
        "Methane",
        GlycolGas {
            k: 0.108,
            label: "fitted to three papers by the engine; error on unseen papers 5 to 16 %, below the 15 % standard, D180",
            below: Some("16 %"),
        },
    ),
    (
        "Ethylene glycol",
        "Hydrogen sulfide",
        GlycolGas {
            k: 0.0781,
            label: "fitted to one paper by the engine, 6 % off on a second, D180",
            below: None,
        },
    ),
    (
        "Ethylene glycol",
        "Carbon dioxide",
        GlycolGas {
            k: 0.0966,
            label: "fitted to five papers by the engine; error on unseen papers 7 to 34 %, below the 15 % standard, D180",
            below: Some("34 %"),
        },
    ),
    (
        "Ethylene glycol",
        "Ethane",
        GlycolGas {
            k: 0.1365,
            label: "fitted to one paper by the engine; 57 % off on its hotter half when fitted to the colder, below the 15 % standard, D180",
            below: Some("57 %"),
        },
    ),
    (
        "Diethylene glycol",
        "Ethane",
        GlycolGas {
            k: 0.1687,
            label: "fitted to one paper by the engine; 41 % off on its hotter half when fitted to the colder, below the 15 % standard, D180",
            below: Some("41 %"),
        },
    ),
    (
        "Triethylene glycol",
        "Methane",
        GlycolGas {
            k: 0.208,
            label: "one value for methane, ethane and propane, fitted to a natural gas by the engine, 5 % off on a second gas, D180",
            below: None,
        },
    ),
    (
        "Triethylene glycol",
        "Ethane",
        GlycolGas {
            k: 0.208,
            label: "one value for methane, ethane and propane, fitted to a natural gas by the engine, 5 % off on a second gas, D180",
            below: None,
        },
    ),
    (
        "Triethylene glycol",
        "Propane",
        GlycolGas {
            k: 0.208,
            label: "one value for methane, ethane and propane, fitted to a natural gas by the engine, 5 % off on a second gas, D180",
            below: None,
        },
    ),
    (
        "Triethylene glycol",
        "Carbon dioxide",
        GlycolGas {
            k: 0.0957,
            label: "fitted to one paper by the engine, 14 % off on its hotter part when fitted to the colder, D180",
            below: None,
        },
    ),
    (
        "Triethylene glycol",
        "Hydrogen sulfide",
        GlycolGas {
            k: 0.0,
            label: "0 tested by the engine on one paper, 9 % off, D180",
            below: None,
        },
    ),
    (
        "Propylene glycol",
        "Methane",
        GlycolGas {
            k: 0.0669,
            label: "fitted to one paper by the engine, 12 % off on its hotter part when fitted to the colder, D180",
            below: None,
        },
    ),
    (
        "Propylene glycol",
        "Hydrogen sulfide",
        GlycolGas {
            k: 0.0347,
            label: "fitted to one paper by the engine, 3 % off on its hotter half when fitted to the colder, D180",
            below: None,
        },
    ),
    (
        "Propylene glycol",
        "Carbon dioxide",
        GlycolGas {
            k: 0.0617,
            label: "fitted to three papers by the engine; error on unseen papers 15 to 31 %, below the 15 % standard, D180",
            below: Some("31 %"),
        },
    ),
];

/// The k_ij of a gas or light hydrocarbon with a glycol, `None` when none is adopted (k = 0, not calibrated).
pub fn glycol_gas_pair(a: &Compound, b: &Compound) -> Option<GlycolGas> {
    let of = |g: &Compound, s: &Compound| D180_GAS.iter().find(|e| e.0 == g.name && e.1 == s.name).map(|e| e.2);
    of(a, b).or_else(|| of(b, a))
}

/// D134 (owner's ruling, 2026-11-19): D130 pairs kept at their D130 value but put on the CPA list, with the
/// owner's label. A result with water and one of them carries [`water_cpa_listed_reason`]'s warning.
const D134: &[(&str, &str)] = &[(
    "Methanol",
    "fitted to bubble P, tested on bubble T and y (D130); water activity coefficient 4-7 % high (D134); on the CPA \
     list",
)];

/// Hydrocarbon pairs whose D130 fit failed the owner's test and no D131 rule applies: the 0.5 placeholder stays.
const D130_FAILED: &[&str] = &["N-pentane", "N-octane"];
/// Polar pairs whose D130 fit failed the owner's test and no D131 rule applies: k_ij 0 stays (D88 warning).
const D130_FAILED_POLAR: &[&str] = &["Sulfolane"];

/// Water-pair k_ij as (k0, k1, k2) of k = k0 + k1 T + k2 / T, with the source; `None` for a pair no source covers.
fn water_pair(other: &Compound, water: WaterKij) -> Option<([f64; 3], KijSource)> {
    let sw = |k: f64, what: &'static str| {
        let provisional = water == WaterKij::Engine;
        ([k, 0.0, 0.0], KijSource::SoreideWhitson1992 { what, provisional })
    };
    let fitted = |k: f64, data: &'static str| ([k, 0.0, 0.0], KijSource::WaterFitted { data });
    let engine = water == WaterKij::Engine;
    let name = &*other.name;
    if engine {
        if let Some(&(_, k0, k2, data, test, note)) = D130.iter().find(|e| e.0 == name) {
            if let Some(&(_, label)) = D134.iter().find(|e| e.0 == name) {
                return Some(([k0, 0.0, k2], KijSource::WaterCpaListed { label }));
            }
            return Some(([k0, 0.0, k2], KijSource::WaterTested { data, test, note }));
        }
        if let Some(&(_, k, verdict, data, test, note)) = D131.iter().find(|e| e.0 == name) {
            return Some((
                k,
                KijSource::WaterBelowStandard {
                    verdict,
                    data,
                    test,
                    note,
                },
            ));
        }
        if let Some(&(_, k, label)) = D180_WATER.iter().find(|e| e.0 == name) {
            return Some((k, KijSource::Glycol { label }));
        }
        if D130_FAILED.contains(&name) {
            return Some((
                [0.5, 0.0, 0.0],
                KijSource::WaterPlaceholder {
                    reason: "the fit failed the out-of-sample or trend test; on the CPA list",
                },
            ));
        }
        if D130_FAILED_POLAR.contains(&name) {
            return Some((
                [0.0; 3],
                KijSource::NotCovered {
                    reason: "water pair k_ij not available: the fit failed the out-of-sample test (D130); on the \
                             CPA list",
                },
            ));
        }
    }
    Some(match name {
        "Methane" if engine => fitted(0.4977, "Olds, Sage and Lacey 1942, Table II"),
        "Ethane" if engine => fitted(0.4888, "Reamer, Olds, Sage and Lacey 1943, Table II"),
        "Propane" if engine => fitted(0.5339, "Kobayashi and Katz 1953, Table V"),
        "N-butane" if engine => fitted(0.5380, "Reamer, Sage and Lacey 1952, Table I"),
        "Carbon dioxide" if engine => sw(0.1896, "Table 5; the D130 refit failed the out-of-sample test"),
        "Methane" => sw(0.4850, "Table 5"),
        "Ethane" => sw(0.4920, "Table 5"),
        "Propane" => sw(0.5525, "Table 5"),
        "N-butane" => sw(0.5091, "Table 5"),
        "Nitrogen" => sw(0.4778, "Table 5"),
        "Carbon dioxide" => sw(0.1896, "Table 5"),
        "Hydrogen sulfide" => {
            // Eq. 17 with SW92 Table 3 Tc,H2S = 373.2 K: k = 0.19031 - (0.05965 / 373.2) T.
            let (k, src) = sw(0.19031, "Eq. 17");
            ([k[0], -0.05965 / 373.2, 0.0], src)
        }
        _ if is_hydrocarbon(other) && engine => (
            [0.5, 0.0, 0.0],
            KijSource::WaterPlaceholder {
                reason: "no accepted water-side data",
            },
        ),
        _ if is_hydrocarbon(other) => sw(0.5, "p. 236, hydrocarbons not in Table 5"),
        _ => return None,
    })
}

/// D130 (owner's ruling Q4): the reason when the default water k_ij of `other` is the 0.5 placeholder (no accepted
/// water-side data, or a fit that failed its test), `None` otherwise.
pub fn water_placeholder_reason(other: &Compound) -> Option<&'static str> {
    match water_pair(other, WaterKij::Engine) {
        Some((_, KijSource::WaterPlaceholder { reason })) => Some(reason),
        _ => None,
    }
}

/// D131 (owner's ruling 3): the warning for a polar water pair shipped below the D130 standard (ethanol, MEA,
/// MDEA), `None` otherwise.
pub fn water_below_standard_reason(other: &Compound) -> Option<&'static str> {
    match water_pair(other, WaterKij::Engine) {
        Some((_, KijSource::WaterBelowStandard { verdict, .. })) if verdict.contains("CPA list") => Some(verdict),
        _ => None,
    }
}

/// D134 (owner's ruling): the label of a D130 water pair put on the CPA list (methanol), `None` otherwise.
pub fn water_cpa_listed_reason(other: &Compound) -> Option<&'static str> {
    match water_pair(other, WaterKij::Engine) {
        Some((_, KijSource::WaterCpaListed { label })) => Some(label),
        _ => None,
    }
}

impl Default for HydrocarbonKij {
    fn default() -> Self {
        Self::ChuehPrausnitz { n: 1.0 }
    }
}

/// Where one k_ij came from.
#[derive(Debug, Clone, PartialEq)]
pub enum KijSource {
    ChuehPrausnitz1967 {
        n: f64,
    },
    Gao1992,
    /// Group of [N88] Table 10.
    Nishiumi1988 {
        group: u8,
    },
    /// A characterised pseudo-component above C16 taken as an alkane of its carbon number in an [N88] alkane group:
    /// outside the paper's C1-C16 range (D152 Q-B6).
    Nishiumi1988Extrapolated {
        group: u8,
        carbon_number: u32,
    },
    /// One constant water k_ij fitted by the engine to the measured water contents of `data` (D90).
    WaterFitted {
        data: &'static str,
    },
    /// One water k_ij (constant, or k0 + k2 / T) fitted by the engine to `data` and accepted by `test` (D130).
    WaterTested {
        data: &'static str,
        test: &'static str,
        note: &'static str,
    },
    /// A water k_ij fitted by the engine and shipped below the D130 standard by the owner's D131 rules, with the
    /// verdict ("tested; below the 2x standard (D130)" or "fitted; below the D130 standard; on the CPA list").
    WaterBelowStandard {
        verdict: &'static str,
        data: &'static str,
        test: &'static str,
        note: &'static str,
    },
    /// A D130 water k_ij kept at its tested value but put on the CPA list by the owner (D134), with the owner's
    /// label.
    WaterCpaListed {
        label: &'static str,
    },
    /// Water or a gas with a glycol, fitted by the engine (D180), with its test.
    Glycol {
        label: &'static str,
    },
    /// The 0.5 placeholder for a water / hydrocarbon pair ([SW92] p. 236), with the reason no fitted value is
    /// shipped (D130).
    WaterPlaceholder {
        reason: &'static str,
    },
    /// [SW92] k_NA. `provisional`: with the PR1980 water alpha in the default set, before a refit (D90).
    SoreideWhitson1992 {
        what: &'static str,
        provisional: bool,
    },
    /// Given by the request (replaces the engine's value).
    Request,
    /// [PCS24] for a Pedersen-characterised fluid (D156): `what` names the page or table entry.
    Pedersen2024 {
        what: &'static str,
    },
    /// No source covers the pair: k_ij = 0, with the reason.
    NotCovered {
        reason: &'static str,
    },
}

impl KijSource {
    /// Short label for messages and the `interactionParameters` API.
    pub fn label(&self) -> String {
        match self {
            Self::ChuehPrausnitz1967 { n } if (*n - 1.0).abs() < 1e-12 => {
                "Chueh-Prausnitz 1967 Eq. 12, n = 1: HYSYS parity (D25), not from the 1967 paper".into()
            }
            Self::ChuehPrausnitz1967 { n } => format!("Chueh-Prausnitz 1967 Eq. 12, n = {n}"),
            Self::Gao1992 => "Gao et al. 1992 Eqs. 8, 9".into(),
            Self::Nishiumi1988 { group } => format!("Nishiumi, Arai and Takeuchi 1988, group {group}"),
            Self::Nishiumi1988Extrapolated { group, carbon_number } => format!(
                "Nishiumi, Arai and Takeuchi 1988, group {group}, extrapolated: pseudo-component C{carbon_number} taken as an alkane above the paper's C16 (D152)"
            ),
            Self::WaterFitted { data } => format!("fitted to {data} by the engine, D90"),
            Self::WaterTested { data, test, note } => {
                format!("fitted to {data} by the engine, tested on {test}, D130{note}")
            }
            Self::WaterBelowStandard {
                verdict,
                data,
                test,
                note,
            } => format!("{verdict}: fitted to {data} by the engine, tested on {test}, D131{note}"),
            Self::WaterCpaListed { label } | Self::Glycol { label } => (*label).into(),
            Self::WaterPlaceholder { reason } => {
                format!("0.5 placeholder (Soreide and Whitson 1992, p. 236): {reason} (D130)")
            }
            Self::SoreideWhitson1992 {
                what,
                provisional: true,
            } => {
                format!(
                    "SW92 k_NA with the PR1980 alpha: provisional, refit pending (Soreide and Whitson 1992, {what})"
                )
            }
            Self::SoreideWhitson1992 {
                what,
                provisional: false,
            } => format!("Soreide and Whitson 1992, {what}"),
            Self::Request => "given in the request".into(),
            Self::NotCovered { reason } => format!("default 0: {reason}"),
            Self::Pedersen2024 { what } => format!("Pedersen et al. 2024, {what} (D156)"),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct KijEntry {
    pub i: usize,
    pub j: usize,
    pub k: f64,
    pub source: KijSource,
}

/// A k_ij matrix with the source of every pair (i < j).
#[derive(Debug, Clone, PartialEq)]
pub struct KijTable {
    pub matrix: KijMatrix,
    pub entries: Vec<KijEntry>,
}

impl KijTable {
    /// Replace one pair (a request's value).
    pub fn set_request(&mut self, i: usize, j: usize, k: f64) -> Result<(), ThermoError> {
        self.matrix.set(i, j, k, 0.0, 0.0)?;
        let (a, b) = if i < j { (i, j) } else { (j, i) };
        if let Some(e) = self.entries.iter_mut().find(|e| e.i == a && e.j == b) {
            e.k = k;
            e.source = KijSource::Request;
        }
        Ok(())
    }

    /// Pairs set to 0 for want of a source.
    pub fn not_covered(&self) -> impl Iterator<Item = &KijEntry> {
        self.entries
            .iter()
            .filter(|e| matches!(e.source, KijSource::NotCovered { .. }))
    }
}

/// [CP67] Eq. 12 (critical volumes in any one unit).
pub fn chueh_prausnitz(vci: f64, vcj: f64, n: f64) -> f64 {
    let ratio = math::pow(vci * vcj, 1.0 / 6.0) / ((math::cbrt(vci) + math::cbrt(vcj)) / 2.0);
    1.0 - math::pow(ratio, n)
}

/// [G92] Eqs. 8, 9 (temperatures in K, critical compressibility factors).
pub fn gao(tci: f64, tcj: f64, zci: f64, zcj: f64) -> f64 {
    let base = 2.0 * (tci * tcj).sqrt() / (tci + tcj);
    1.0 - math::pow(base, (zci + zcj) / 2.0)
}

/// [N88] Table 10: (c1, c2, d1, d2, E) for groups 1 to 9, the constant m_ij for groups 10 to 14.
enum Group {
    Eq(f64, f64, f64, f64, f64),
    Const(f64),
}

fn group(g: u8) -> Option<Group> {
    Some(match g {
        1 => Group::Eq(1.041, 0.110, -0.0403, 0.0367, 0.0),
        2 => Group::Eq(1.017, -0.417, -0.0124, 0.0852, 0.0),
        3 => Group::Eq(1.025, 0.317, -0.0385, -0.0258, 0.0),
        4 => Group::Eq(0.823, 0.0, 0.0673, 0.0, -0.0051),
        5 => Group::Eq(0.883, 0.0, 0.0023, 0.0, 0.0),
        // d1 = -0.0084 as printed (the minus sign is visible at 200 dpi; owner, 2026-11-15).
        6 => Group::Eq(0.948, 0.0, -0.0084, 0.0, 0.0),
        7 => Group::Eq(0.982, 0.0, -0.0241, 0.0, 0.0),
        8 => Group::Eq(0.907, 0.0, 0.0109, 0.0, 0.0),
        9 => Group::Eq(1.090, 0.0, -0.1435, 0.0, 0.0),
        10 => Group::Const(0.855),
        11 => Group::Const(0.965),
        12 => Group::Const(1.016),
        13 => Group::Const(0.894),
        14 => Group::Const(0.848),
        _ => return None,
    })
}

/// [N88] Eqs. 17 to 19: m_ij of a group from r = Vc(larger) / Vc(smaller) and |wi - wj|. `None` for an unknown
/// group.
pub fn nishiumi_m(g: u8, r: f64, dw: f64) -> Option<f64> {
    Some(match group(g)? {
        Group::Const(m) => m,
        Group::Eq(c1, c2, d1, d2, e) => (c1 + c2 * dw) + (d1 + d2 * dw) * r + e * r * r,
    })
}

/// The families of [N88] Table 9.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum NishiumiFamily {
    /// C1 to C16 alkanes.
    Alkane,
    Cycloalkane,
    Alkene,
    Aromatic,
    /// C18 to C20 alkanes.
    HeavyAlkane,
    Co2,
    N2,
    H2s,
    Acetylene,
}

/// [N88] Table 9 (symmetric), with alkene-alkene as group 2 (as printed; owner, 2026-11-15). `None`: not covered by the paper.
pub fn nishiumi_group(a: NishiumiFamily, b: NishiumiFamily) -> Option<u8> {
    use NishiumiFamily::*;
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    Some(match (a, b) {
        (Alkane, Alkane) | (Alkane, Cycloalkane) | (Cycloalkane, Cycloalkane) => 1,
        (Alkane, Alkene) | (Alkene, Alkene) => 2,
        (Alkane, Aromatic) | (Cycloalkane, Aromatic) | (Alkene, Aromatic) | (Aromatic, Aromatic) => 3,
        (Alkane, HeavyAlkane) | (Alkene, HeavyAlkane) | (HeavyAlkane, Co2) => 4,
        (Alkane, Co2) | (Cycloalkane, Co2) => 5,
        (Alkene, Co2) | (Aromatic, Co2) => 6,
        (Alkane, N2) | (Alkene, N2) | (Aromatic, N2) => 7,
        (Alkane, H2s) | (Alkene, H2s) => 8,
        (Alkene, Acetylene) => 9,
        (Alkane, Acetylene) => 10,
        (Aromatic, Acetylene) => 11,
        (Aromatic, H2s) | (Co2, N2) => 12,
        (Co2, H2s) => 13,
        (N2, H2s) => 14,
        _ => return None,
    })
}

pub(crate) const CAS_CO2: &str = "124-38-9";
const CAS_N2: &str = "7727-37-9";
pub(crate) const CAS_H2S: &str = "7783-06-4";
const CAS_ACETYLENE: &str = "74-86-2";

/// Carbon count from a formula starting "C<n>H" (or "CH").
fn carbons(formula: &str) -> Option<u32> {
    let rest = formula.strip_prefix('C')?;
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    let after = &rest[digits.len()..];
    if !after.starts_with('H') {
        return None;
    }
    if digits.is_empty() {
        Some(1)
    } else {
        digits.parse().ok()
    }
}

/// The carbon number of a characterised pseudo-component (D152 Q-B6, Q-B7): its SCN, or a lump's rounded mole-mean.
fn pseudo_carbons(c: &Compound) -> Option<u32> {
    let n = c.carbon_number.as_ref()?.value.round();
    // A carbon number is a small positive integer; anything else is not a pseudo-component's.
    (1.0..=1000.0).contains(&n).then_some(n as u32)
}

fn nishiumi_family(c: &Compound) -> Option<NishiumiFamily> {
    use NishiumiFamily::*;
    if pseudo_carbons(c).is_some() {
        // A pseudo-component is a hydrocarbon of its carbon number: the alkane groups, extrapolated above C16.
        return Some(Alkane);
    }
    Some(match c.cas {
        CAS_CO2 => Co2,
        CAS_N2 => N2,
        CAS_H2S => H2s,
        CAS_ACETYLENE => Acetylene,
        _ => match c.family {
            Family::Paraffin => match carbons(c.formula)? {
                1..=16 => Alkane,
                18..=20 => HeavyAlkane,
                _ => return None,
            },
            Family::Naphthene => Cycloalkane,
            Family::Olefin => Alkene,
            Family::Aromatic => Aromatic,
            _ => return None,
        },
    })
}

fn is_hydrocarbon(c: &Compound) -> bool {
    pseudo_carbons(c).is_some()
        || c.cas == CAS_ACETYLENE
        || matches!(
            c.family,
            Family::Paraffin | Family::Naphthene | Family::Olefin | Family::Aromatic
        )
}

fn is_gas(c: &Compound) -> bool {
    [CAS_CO2, CAS_N2, CAS_H2S].contains(&c.cas)
}

/// One pair's k_ij as (k0, k1, k2) of k = k0 + k1 T + k2 / T, with its source.
fn pair(a: &Compound, b: &Compound, hc: HydrocarbonKij, water: WaterKij) -> ([f64; 3], KijSource) {
    if a.family == Family::Water || b.family == Family::Water {
        let other = if a.family == Family::Water { b } else { a };
        return water_pair(other, water).unwrap_or((
            [0.0; 3],
            KijSource::NotCovered {
                reason: "water pair k_ij not available: no data in hand (D130)",
            },
        ));
    }
    if let HydrocarbonKij::Pedersen2024 { family } = hc
        && let Some(r) = pcs24_pair(a, b, family)
    {
        return ([r.0, 0.0, 0.0], r.1);
    }
    let hc = match hc {
        HydrocarbonKij::Pedersen2024 { .. } => HydrocarbonKij::default(),
        h => h,
    };
    if let Some(g) = glycol_gas_pair(a, b) {
        return ([g.k, 0.0, 0.0], KijSource::Glycol { label: g.label });
    }
    let (k, source) = pair_constant(a, b, hc);
    ([k, 0.0, 0.0], source)
}

/// [PCS24] Table 4.2 (p. 107), as printed except the two ruled misprints (D156). Rows N2, CO2, H2S, C1, C2, C3, iC4,
/// nC4, iC5, nC5, C6, C7+; columns N2, CO2, H2S.
const PCS24_SRK: [[f64; 3]; 12] = [
    [0.0, -0.0315, 0.1696],
    [-0.0315, 0.0, 0.0989],
    [0.1696, 0.0989, 0.0],
    [0.0278, 0.1200, 0.0800],
    [0.0407, 0.1200, 0.0852],
    [0.0763, 0.1200, 0.0885],
    [0.0944, 0.1200, 0.0511],
    [0.0700, 0.1200, 0.0600],
    [0.0867, 0.1200, 0.0600],
    [0.0878, 0.1200, 0.0689],
    [0.0800, 0.1200, 0.0500],
    // CO2-C7+ printed 0.0100: a misprint (D156).
    [0.0800, 0.1000, 0.0],
];
const PCS24_PR: [[f64; 3]; 12] = [
    // N2-CO2 printed +0.0170: a dropped minus sign (D156).
    [0.0, -0.0170, 0.1767],
    [-0.0170, 0.0, 0.0974],
    [0.1767, 0.0974, 0.0],
    [0.0311, 0.1200, 0.0800],
    [0.0515, 0.1200, 0.0833],
    [0.0852, 0.1200, 0.0878],
    [0.1033, 0.1200, 0.0474],
    [0.0800, 0.1200, 0.0600],
    [0.0922, 0.1200, 0.0600],
    [0.1000, 0.1200, 0.0630],
    [0.0800, 0.1200, 0.0500],
    // CO2-C7+ printed 0.0100: a misprint (D156).
    [0.0800, 0.1000, 0.0],
];

/// The row of Table 4.2 a compound takes: the gases and the named light ends by CAS, any C6 hydrocarbon the C6 row,
/// pseudo-components and hydrocarbons of seven carbons or more the C7+ row.
fn pcs24_row(c: &Compound) -> Option<usize> {
    let by_cas = [
        (CAS_N2, 0),
        (CAS_CO2, 1),
        (CAS_H2S, 2),
        ("74-82-8", 3),
        ("74-84-0", 4),
        ("74-98-6", 5),
        ("75-28-5", 6),
        ("106-97-8", 7),
        ("78-78-4", 8),
        ("109-66-0", 9),
    ];
    if let Some(&(_, r)) = by_cas.iter().find(|(cas, _)| *cas == c.cas) {
        return Some(r);
    }
    if pseudo_carbons(c).is_some() {
        return Some(11);
    }
    if !is_hydrocarbon(c) {
        return None;
    }
    match carbons(c.formula)? {
        6 => Some(10),
        n if n >= 7 => Some(11),
        _ => None,
    }
}

/// One pair of a Pedersen-characterised fluid, or `None` where [PCS24] does not cover it (the engine's then).
fn pcs24_pair(a: &Compound, b: &Compound, family: EosFamily) -> Option<(f64, KijSource)> {
    if is_hydrocarbon(a) && is_hydrocarbon(b) {
        return Some((
            0.0,
            KijSource::Pedersen2024 {
                what: "p. 138: hydrocarbon pairs zero",
            },
        ));
    }
    let (ra, rb) = (pcs24_row(a)?, pcs24_row(b)?);
    // The column is a gas's: the pair's gas with the larger row, so a gas-gas pair reads its off-diagonal entry.
    let (row, col) = if rb <= 2 && (ra > 2 || rb > ra) {
        (ra, rb)
    } else if ra <= 2 {
        (rb, ra)
    } else {
        return None;
    };
    let table = if family == EosFamily::Srk {
        &PCS24_SRK
    } else {
        &PCS24_PR
    };
    let what = match (family, row.max(col), row.min(col)) {
        (_, 11, 1) => "Table 4.2 (CO2-C7+ 0.1000; printed 0.0100, a misprint)",
        (EosFamily::Srk, _, _) => "Table 4.2, SRK",
        (_, 1, 0) => "Table 4.2, PR (N2-CO2 -0.0170; printed +0.0170, a misprint)",
        _ => "Table 4.2, PR",
    };
    Some((table[row][col], KijSource::Pedersen2024 { what }))
}

/// Pairs without water: constant k_ij.
fn pair_constant(a: &Compound, b: &Compound, hc: HydrocarbonKij) -> (f64, KijSource) {
    let vc = |c: &Compound| c.vc.as_ref().map(|v| v.value);
    let not = |reason| (0.0, KijSource::NotCovered { reason });
    if is_hydrocarbon(a) && is_hydrocarbon(b) {
        return match hc {
            HydrocarbonKij::Zero => not("hydrocarbon pairs set to zero by the option"),
            HydrocarbonKij::Pedersen2024 { .. } => (
                0.0,
                KijSource::Pedersen2024 {
                    what: "p. 138: hydrocarbon pairs zero",
                },
            ),
            HydrocarbonKij::ChuehPrausnitz { n } => match (vc(a), vc(b)) {
                (Some(x), Some(y)) => (chueh_prausnitz(x, y, n), KijSource::ChuehPrausnitz1967 { n }),
                _ => not("Chueh-Prausnitz needs both critical volumes"),
            },
            HydrocarbonKij::Gao => match (vc(a), vc(b)) {
                (Some(x), Some(y)) => {
                    let z = |c: &Compound, v: f64| c.pc.value * v / (fs_numerics::consts::R * c.tc.value);
                    (gao(a.tc.value, b.tc.value, z(a, x), z(b, y)), KijSource::Gao1992)
                }
                _ => not("Gao needs both critical volumes"),
            },
        };
    }
    if is_gas(a) || is_gas(b) {
        let (Some(fa), Some(fb)) = (nishiumi_family(a), nishiumi_family(b)) else {
            return not("pair not covered by Nishiumi et al. 1988");
        };
        let Some(g) = nishiumi_group(fa, fb) else {
            return not("pair not covered by Nishiumi et al. 1988 Table 9");
        };
        let (Some(x), Some(y)) = (vc(a), vc(b)) else {
            return not("Nishiumi needs both critical volumes");
        };
        let r = x.max(y) / x.min(y);
        let dw = (a.omega.value - b.omega.value).abs();
        return match nishiumi_m(g, r, dw) {
            Some(m) => match [a, b].iter().filter_map(|c| pseudo_carbons(c)).find(|&n| n > 16) {
                Some(carbon_number) => (
                    1.0 - m,
                    KijSource::Nishiumi1988Extrapolated {
                        group: g,
                        carbon_number,
                    },
                ),
                None => (1.0 - m, KijSource::Nishiumi1988 { group: g }),
            },
            None => not("pair not covered by Nishiumi et al. 1988"),
        };
    }
    not("no source for this pair yet")
}

/// The engine's k_ij for a component set (D63): hydrocarbon pairs by `hc`, pairs with N2, CO2, H2S by [N88],
/// everything else 0 with its reason.
pub fn database_kij(set: &ComponentSet, hc: HydrocarbonKij) -> Result<KijTable, ThermoError> {
    database_kij_with(set, hc, WaterKij::default())
}

/// As [`database_kij`], choosing the water-pair set (D90).
pub fn database_kij_with(set: &ComponentSet, hc: HydrocarbonKij, water: WaterKij) -> Result<KijTable, ThermoError> {
    let n = set.len();
    let mut matrix = KijMatrix::zero(n);
    let mut entries = Vec::new();
    let comps: Vec<&Compound> = set.iter().collect();
    for i in 0..n {
        for j in i + 1..n {
            let (k, source) = pair(comps[i], comps[j], hc, water);
            matrix.set(i, j, k[0], k[1], k[2])?;
            entries.push(KijEntry { i, j, k: k[0], source });
        }
    }
    Ok(KijTable { matrix, entries })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn carbon_count() {
        assert_eq!(carbons("CH4"), Some(1));
        assert_eq!(carbons("C10H22"), Some(10));
        assert_eq!(carbons("CO2"), None);
        assert_eq!(carbons(""), None);
    }

    #[test]
    fn table_9_is_symmetric() {
        use NishiumiFamily::*;
        let all = [
            Alkane,
            Cycloalkane,
            Alkene,
            Aromatic,
            HeavyAlkane,
            Co2,
            N2,
            H2s,
            Acetylene,
        ];
        for a in all {
            for b in all {
                assert_eq!(nishiumi_group(a, b), nishiumi_group(b, a));
            }
        }
    }
}
