//! Ideal-gas properties of mixtures on the engine's reference bases (THERMO-DESIGN 6.2; task M1-6).
//!
//! h_ig(T, x)    = sum x_i [Hf_i + int_298.15^T cp_i dT]
//! s_ig(T, P, x) = sum x_i [s_i(298.15, P_ref,i) + int_298.15^T cp_i/T dT - R ln(P / P_ref,i)] - R sum x_i ln x_i
//!
//! Reference values per compound (DECISIONS D27, D28, D31):
//!
//! - `ReferenceSet::HysysCompatible` (default): HYSYS's heat of formation and entropy datum (s at 298.15 K,
//!   1 kPa); a compound without them uses the literature value, and a note says so.
//! - `ReferenceSet::Literature`: NASA Glenn heats of formation and third-law entropies (1 bar).
//!
//! `EnthalpyBasis::IdealGas298` sets every Hf and every s(298.15 K) to zero, with P_ref = 101.325 kPa, for comparing
//! with values recorded on that basis.

use crate::ThermoError;
use fs_components::{ComponentSet, Compound, CpIdealGas};
use fs_numerics::{consts::R, math};

pub const T_REF: f64 = 298.15;
const P_BAR: f64 = 1.0e5;
const P_KPA: f64 = 1.0e3;
const P_ATM: f64 = 101_325.0;

/// Where enthalpy and entropy are zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EnthalpyBasis {
    /// Ideal-gas heats of formation at 298.15 K and absolute (or HYSYS-datum) entropies.
    #[default]
    Formation,
    /// h = 0 and s = 0 for every pure ideal gas at 298.15 K and 101.325 kPa.
    IdealGas298,
}

/// Which reference values the formation basis uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ReferenceSet {
    #[default]
    HysysCompatible,
    Literature,
}

/// The ideal-gas basis of a calculation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Basis {
    pub enthalpy: EnthalpyBasis,
    pub reference: ReferenceSet,
}

/// A value and the notes that qualify it (fallbacks, extrapolation), never silent.
#[derive(Debug, Clone, PartialEq)]
pub struct Noted {
    pub value: f64,
    pub notes: Vec<String>,
}

fn check_state(set: &ComponentSet, t: f64, x: &[f64]) -> Result<(), ThermoError> {
    if !(t.is_finite() && t > 0.0) {
        return Err(ThermoError::InvalidInput {
            what: "temperature, K",
            value: t,
        });
    }
    if x.len() != set.len() {
        return Err(ThermoError::InvalidInput {
            what: "number of mole fractions",
            value: x.len() as f64,
        });
    }
    if let Some(&bad) = x.iter().find(|v| !(v.is_finite() && **v >= 0.0)) {
        return Err(ThermoError::InvalidInput {
            what: "mole fraction",
            value: bad,
        });
    }
    let sum = fs_numerics::sum(x);
    if (sum - 1.0).abs() > 1e-6 {
        return Err(ThermoError::InvalidInput {
            what: "sum of mole fractions",
            value: sum,
        });
    }
    Ok(())
}

fn cp_of(c: &Compound) -> Result<&CpIdealGas, ThermoError> {
    c.cp_ig
        .as_ref()
        .map(|s| &s.value)
        .ok_or_else(|| ThermoError::MissingData {
            compound: c.name.to_string(),
            property: "ideal-gas heat capacity",
        })
}

fn range_note(c: &Compound, cp: &CpIdealGas, t: f64, notes: &mut Vec<String>) -> Result<(), ThermoError> {
    if !cp.in_range(t) {
        let (lo, hi) = cp.range();
        if c.cp_ig_strict {
            return Err(ThermoError::OutOfRange {
                compound: c.name.to_string(),
                t,
                lo,
                hi,
            });
        }
        notes.push(format!(
            "ideal-gas heat capacity of {} used at {t:.2} K, outside its fitted range {lo:.2} to {hi:.2} K",
            c.name
        ));
    }
    Ok(())
}

/// Heat of formation of one compound on the basis.
fn hf(c: &Compound, basis: Basis, notes: &mut Vec<String>) -> Result<f64, ThermoError> {
    if basis.enthalpy == EnthalpyBasis::IdealGas298 {
        return Ok(0.0);
    }
    let literature = || {
        c.hf_ig_298.map(|v| v.value).ok_or_else(|| ThermoError::MissingData {
            compound: c.name.to_string(),
            property: "ideal-gas heat of formation",
        })
    };
    match (basis.reference, c.hf_ig_298_hysys) {
        (ReferenceSet::HysysCompatible, Some(v)) => Ok(v.value),
        (ReferenceSet::HysysCompatible, None) => {
            let v = literature()?;
            notes.push(format!(
                "{}: no HYSYS heat of formation; literature value used ({})",
                c.name,
                sourced_by(c)
            ));
            Ok(v)
        }
        (ReferenceSet::Literature, Some(_)) if c.hf_ig_298.is_none() => Err(ThermoError::MissingLiterature {
            compound: c.name.to_string(),
            property: "ideal-gas heat of formation",
        }),
        (ReferenceSet::Literature, _) => literature(),
    }
}

fn sourced_by(c: &Compound) -> &'static str {
    c.hf_ig_298.map(|v| v.source).unwrap_or("none")
}

/// Entropy at 298.15 K and its reference pressure, for one compound on the basis.
fn s_ref(c: &Compound, basis: Basis, notes: &mut Vec<String>) -> Result<(f64, f64), ThermoError> {
    if basis.enthalpy == EnthalpyBasis::IdealGas298 {
        return Ok((0.0, P_ATM));
    }
    let third_law = || {
        c.s_ig_298
            .map(|v| (v.value, P_BAR))
            .ok_or_else(|| ThermoError::MissingData {
                compound: c.name.to_string(),
                property: "ideal-gas entropy at 298.15 K",
            })
    };
    match (basis.reference, c.s_ig_datum_hysys) {
        (ReferenceSet::HysysCompatible, Some(v)) => Ok((v.value, P_KPA)),
        (ReferenceSet::HysysCompatible, None) => {
            let v = third_law()?;
            notes.push(format!("{}: no HYSYS entropy datum; third-law entropy used", c.name));
            Ok(v)
        }
        (ReferenceSet::Literature, Some(_)) if c.s_ig_298.is_none() => Err(ThermoError::MissingLiterature {
            compound: c.name.to_string(),
            property: "ideal-gas entropy at 298.15 K",
        }),
        (ReferenceSet::Literature, _) => third_law(),
    }
}

/// Ideal-gas heat capacity of the mixture, J/(mol K).
pub fn cp(set: &ComponentSet, t: f64, x: &[f64]) -> Result<Noted, ThermoError> {
    check_state(set, t, x)?;
    let mut notes = Vec::new();
    let mut v = 0.0;
    for (c, &xi) in set.iter().zip(x) {
        if xi == 0.0 {
            continue;
        }
        let cp = cp_of(c)?;
        range_note(c, cp, t, &mut notes)?;
        v += xi * cp.cp(t);
    }
    Ok(Noted { value: v, notes })
}

/// Ideal-gas molar enthalpy of the mixture on the basis, J/mol.
pub fn h(set: &ComponentSet, t: f64, x: &[f64], basis: Basis) -> Result<Noted, ThermoError> {
    check_state(set, t, x)?;
    let mut notes = Vec::new();
    let mut v = 0.0;
    for (c, &xi) in set.iter().zip(x) {
        if xi == 0.0 {
            continue;
        }
        let cp = cp_of(c)?;
        range_note(c, cp, t, &mut notes)?;
        v += xi * (hf(c, basis, &mut notes)? + cp.h_integral(T_REF, t));
    }
    Ok(Noted { value: v, notes })
}

/// Ideal-gas molar entropy of the mixture at T and P on the basis, J/(mol K), including the mixing term.
pub fn s(set: &ComponentSet, t: f64, p: f64, x: &[f64], basis: Basis) -> Result<Noted, ThermoError> {
    check_state(set, t, x)?;
    if !(p.is_finite() && p > 0.0) {
        return Err(ThermoError::InvalidInput {
            what: "pressure, Pa",
            value: p,
        });
    }
    let mut notes = Vec::new();
    let mut v = 0.0;
    for (c, &xi) in set.iter().zip(x) {
        if xi == 0.0 {
            continue;
        }
        let cp = cp_of(c)?;
        range_note(c, cp, t, &mut notes)?;
        let (s0, p_ref) = s_ref(c, basis, &mut notes)?;
        v += xi * (s0 + cp.s_integral(T_REF, t) - R * math::ln(p / p_ref) - R * math::ln(xi));
    }
    Ok(Noted { value: v, notes })
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "identities at the reference state are exact")]
mod tests {
    use super::*;
    use fs_components::Database;

    fn one(name: &str) -> ComponentSet {
        ComponentSet::from_names(Database::builtin(), &[name]).unwrap()
    }

    /// VALIDATION V006 (a): at 298.15 K and the datum pressure, h and s equal the database values exactly, for
    /// every compound and both reference sets.
    #[test]
    fn v006a_reference_state_identities() {
        let db = Database::builtin();
        let mut n = 0;
        for c in db.compounds() {
            if c.cp_ig.is_none() {
                continue;
            }
            let set = one(&c.name);
            if let (Some(hl), Some(sl)) = (c.hf_ig_298, c.s_ig_298) {
                let lit = Basis {
                    enthalpy: EnthalpyBasis::Formation,
                    reference: ReferenceSet::Literature,
                };
                assert_eq!(h(&set, T_REF, &[1.0], lit).unwrap().value, hl.value, "{}", c.name);
                assert_eq!(
                    s(&set, T_REF, P_BAR, &[1.0], lit).unwrap().value,
                    sl.value,
                    "{}",
                    c.name
                );
                n += 1;
            }
            let hys = Basis::default();
            if let Some(hh) = c.hf_ig_298_hysys {
                assert_eq!(h(&set, T_REF, &[1.0], hys).unwrap().value, hh.value, "{}", c.name);
            }
            if let Some(sh) = c.s_ig_datum_hysys {
                assert_eq!(
                    s(&set, T_REF, P_KPA, &[1.0], hys).unwrap().value,
                    sh.value,
                    "{}",
                    c.name
                );
            }
            let zero = Basis {
                enthalpy: EnthalpyBasis::IdealGas298,
                reference: ReferenceSet::Literature,
            };
            assert_eq!(h(&set, T_REF, &[1.0], zero).unwrap().value, 0.0);
            assert_eq!(s(&set, T_REF, P_ATM, &[1.0], zero).unwrap().value, 0.0);
        }
        assert!(n >= 30, "{n}");
    }

    /// The HYSYS entropy datum against the owner's readout at 1 kPa (VALIDATION 8.4 R3, methane at 25 C:
    /// 221.91638): equal within the HYSYS gas-constant difference and the departure at 1 kPa (< 0.001).
    #[test]
    fn hysys_datum_reproduces_readout() {
        let v = s(&one("Methane"), T_REF, 1000.0, &[1.0], Basis::default()).unwrap();
        assert!((v.value - 221.91638).abs() < 1e-3, "{}", v.value);
        assert!(v.notes.is_empty());
    }

    #[test]
    fn mixing_pressure_and_notes() {
        let db = Database::builtin();
        let set = ComponentSet::from_names(db, &["Methane", "Ethane"]).unwrap();
        let lit = Basis {
            enthalpy: EnthalpyBasis::Formation,
            reference: ReferenceSet::Literature,
        };
        let s_mix = s(&set, 400.0, 2.0e5, &[0.5, 0.5], lit).unwrap().value;
        let s1 = s(&one("Methane"), 400.0, 2.0e5, &[1.0], lit).unwrap().value;
        let s2 = s(&one("Ethane"), 400.0, 2.0e5, &[1.0], lit).unwrap().value;
        assert!((s_mix - (0.5 * s1 + 0.5 * s2 + R * math::ln(2.0))).abs() < 1e-12);
        // Pressure term: doubling P lowers s by R ln 2.
        let s_hi = s(&set, 400.0, 4.0e5, &[0.5, 0.5], lit).unwrap().value;
        assert!((s_mix - s_hi - R * math::ln(2.0)).abs() < 1e-12);
        // HYSYS reference set on a compound without HYSYS values: literature used, with a note. Every database
        // compound has them since D66, so the test removes them from a copy of isobutane.
        let mut iso = one("Methane");
        let mut c = one("Isobutane").get(0).unwrap().clone();
        c.name = "Isobutane without HYSYS values".to_string().into();
        c.aliases = &[];
        c.hf_ig_298_hysys = None;
        c.s_ig_datum_hysys = None;
        iso.push_hypothetical(c).unwrap();
        let v = h(&iso, 350.0, &[0.0, 1.0], Basis::default()).unwrap();
        assert!(
            v.notes.iter().any(|n| n.contains("no HYSYS heat of formation")),
            "{:?}",
            v.notes
        );
        // Outside the fitted range: a note, never silence.
        let v = cp(&one("Methane"), 100.0, &[1.0]).unwrap();
        assert!(
            v.notes.iter().any(|n| n.contains("outside its fitted range")),
            "{:?}",
            v.notes
        );
    }

    #[test]
    fn refusals() {
        let set = one("Methane");
        assert!(matches!(
            h(&set, -1.0, &[1.0], Basis::default()),
            Err(ThermoError::InvalidInput { .. })
        ));
        assert!(matches!(
            h(&set, 300.0, &[0.9], Basis::default()),
            Err(ThermoError::InvalidInput { .. })
        ));
        assert!(matches!(
            s(&set, 300.0, 0.0, &[1.0], Basis::default()),
            Err(ThermoError::InvalidInput { .. })
        ));
        assert!(matches!(
            cp(&set, 300.0, &[1.0, 0.0]),
            Err(ThermoError::InvalidInput { .. })
        ));
        // D81 ruling A: a compound with only HYSYS's values is refused on the literature reference set, naming the
        // value and where it is available; the default basis still gives it.
        let lit = Basis {
            enthalpy: EnthalpyBasis::Formation,
            reference: ReferenceSet::Literature,
        };
        let pg = one("Propylene glycol");
        let e = h(&pg, 300.0, &[1.0], lit).unwrap_err();
        assert_eq!(
            e.to_string(),
            "Propylene glycol has no class A ideal-gas heat of formation in the database for the literature \
             reference set; available on the default (HYSYS-parity) basis"
        );
        assert!(matches!(
            s(&pg, 300.0, 1e5, &[1.0], lit),
            Err(ThermoError::MissingLiterature {
                property: "ideal-gas entropy at 298.15 K",
                ..
            })
        ));
        assert!(h(&pg, 300.0, &[1.0], Basis::default()).is_ok());
        // A compound with no heat of formation in the database: a typed error, not a zero.
        let db = Database::builtin();
        if let Some(c) = db
            .compounds()
            .iter()
            .find(|c| c.cp_ig.is_some() && c.hf_ig_298.is_none() && c.hf_ig_298_hysys.is_none())
        {
            let set = one(&c.name);
            assert!(
                matches!(
                    h(&set, 300.0, &[1.0], Basis::default()),
                    Err(ThermoError::MissingData { .. })
                ),
                "{}",
                c.name
            );
        }
    }
}
