//! The engine's own binary interaction parameters (DECISIONS D63; DATA_SOURCES section 3).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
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
//!
//! Pairs no source covers get 0 and say so.

use crate::ThermoError;
use crate::cubic::KijMatrix;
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
}

/// Which water-pair k_ij (D90).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum WaterKij {
    /// The default set (owner's ruling, M4-0 step 1): methane, ethane, propane, n-butane fitted by the engine with the
    /// PR1980 alpha; N2, CO2, H2S from [SW92] (provisional); other hydrocarbons 0.5 ([SW92] p. 236, provisional).
    #[default]
    Engine,
    /// [SW92] Table 5 and Eq. 17 for every listed pair, 0.5 for other hydrocarbons: with `WaterAlpha::SW92`, the
    /// named SW92 option.
    SoreideWhitson1992,
}

/// Water-pair k_ij as (k0, k1) of k = k0 + k1 T, with the source; `None` for a pair no source covers.
fn water_pair(other: &Compound, water: WaterKij) -> Option<(f64, f64, KijSource)> {
    let sw = |k: f64, what: &'static str| {
        let provisional = water == WaterKij::Engine;
        (k, 0.0, KijSource::SoreideWhitson1992 { what, provisional })
    };
    let fitted = |k: f64, data: &'static str| (k, 0.0, KijSource::WaterFitted { data });
    let engine = water == WaterKij::Engine;
    Some(match &*other.name {
        "Methane" if engine => fitted(0.4977, "Olds, Sage and Lacey 1942, Table II"),
        "Ethane" if engine => fitted(0.4888, "Reamer, Olds, Sage and Lacey 1943, Table II"),
        "Propane" if engine => fitted(0.5339, "Kobayashi and Katz 1953, Table V"),
        "N-butane" if engine => fitted(0.5380, "Reamer, Sage and Lacey 1952, Table I"),
        "Methane" => sw(0.4850, "Table 5"),
        "Ethane" => sw(0.4920, "Table 5"),
        "Propane" => sw(0.5525, "Table 5"),
        "N-butane" => sw(0.5091, "Table 5"),
        "Nitrogen" => sw(0.4778, "Table 5"),
        "Carbon dioxide" => sw(0.1896, "Table 5"),
        "Hydrogen sulfide" => {
            // Eq. 17 with SW92 Table 3 Tc,H2S = 373.2 K: k = 0.19031 - (0.05965 / 373.2) T.
            let (k0, _, src) = sw(0.19031, "Eq. 17");
            (k0, -0.05965 / 373.2, src)
        }
        _ if is_hydrocarbon(other) => sw(0.5, "p. 236, hydrocarbons not in Table 5"),
        _ => return None,
    })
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
    /// One constant water k_ij fitted by the engine to the measured water contents of `data` (D90).
    WaterFitted {
        data: &'static str,
    },
    /// [SW92] k_NA. `provisional`: with the PR1980 water alpha in the default set, before a refit (D90).
    SoreideWhitson1992 {
        what: &'static str,
        provisional: bool,
    },
    /// Given by the request (replaces the engine's value).
    Request,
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
            Self::WaterFitted { data } => format!("fitted to {data} by the engine, D90"),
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

fn nishiumi_family(c: &Compound) -> Option<NishiumiFamily> {
    use NishiumiFamily::*;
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
    c.cas == CAS_ACETYLENE
        || matches!(
            c.family,
            Family::Paraffin | Family::Naphthene | Family::Olefin | Family::Aromatic
        )
}

fn is_gas(c: &Compound) -> bool {
    [CAS_CO2, CAS_N2, CAS_H2S].contains(&c.cas)
}

/// One pair's k_ij as (k0, k1) of k = k0 + k1 T, with its source.
fn pair(a: &Compound, b: &Compound, hc: HydrocarbonKij, water: WaterKij) -> (f64, f64, KijSource) {
    if a.family == Family::Water || b.family == Family::Water {
        let other = if a.family == Family::Water { b } else { a };
        return water_pair(other, water).unwrap_or((
            0.0,
            0.0,
            KijSource::NotCovered {
                reason: "water pair k_ij not available (milestone 4, task M4-7)",
            },
        ));
    }
    let (k, source) = pair_constant(a, b, hc);
    (k, 0.0, source)
}

/// Pairs without water: constant k_ij.
fn pair_constant(a: &Compound, b: &Compound, hc: HydrocarbonKij) -> (f64, KijSource) {
    let vc = |c: &Compound| c.vc.as_ref().map(|v| v.value);
    let not = |reason| (0.0, KijSource::NotCovered { reason });
    if is_hydrocarbon(a) && is_hydrocarbon(b) {
        return match hc {
            HydrocarbonKij::Zero => not("hydrocarbon pairs set to zero by the option"),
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
            Some(m) => (1.0 - m, KijSource::Nishiumi1988 { group: g }),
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
            let (k, k1, source) = pair(comps[i], comps[j], hc, water);
            matrix.set(i, j, k, k1, 0.0)?;
            entries.push(KijEntry { i, j, k, source });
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
