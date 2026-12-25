//! Compound database for Flowstead Engine, with the source of every value.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md section 4.3; data rules: docs/DATA_SOURCES.md. The table is generated at build time
//! from `data/compounds/*.toml`; the build refuses a value whose source is missing from `data/SOURCES.toml`, whose
//! licence class is not allowed, or that uses the owner's HYSYS readout outside the approved list (D25-D27, D31).
//! Values are SI: K, Pa, m3/mol, kg/mol, J/mol, J/(mol K), C m, kg/m3.

use core::fmt;
use std::borrow::Cow;

/// How far a value has been checked (DECISIONS D37; the evidence is in `data/components_check.md`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Grade {
    /// At least one independent open source agrees within tolerance, none disagrees, and every physics
    /// consistency check that involves the value passes.
    Verified,
    /// One source: no second source was found, or one disagrees, or a consistency check failed. Also a value the
    /// user typed in.
    SingleSource,
    /// From a correlation; `Sourced::source` or `Sourced::note` names the method.
    Estimated,
}

impl Grade {
    /// The label shown to the user and written in the data files.
    pub fn as_str(self) -> &'static str {
        match self {
            Grade::Verified => "verified",
            Grade::SingleSource => "single source",
            Grade::Estimated => "estimated",
        }
    }
}

impl fmt::Display for Grade {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// A value, where it comes from, and how far it has been checked.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sourced<T> {
    pub value: T,
    /// Id of a [`Source`] (or, for an estimated value of a hypothetical, the method id).
    pub source: &'static str,
    pub note: &'static str,
    pub grade: Grade,
}

/// Licence class of a source (docs/DATA_SOURCES.md section 2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LicenceClass {
    /// Free to use with citation.
    A,
    /// Free to read; shipped only with the owner's approval.
    B,
    /// The owner's HYSYS readout, for the approved pairs only.
    OwnerException,
}

/// One entry of `data/SOURCES.toml`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Source {
    pub id: &'static str,
    pub citation: &'static str,
    pub kind: &'static str,
    pub licence_class: LicenceClass,
    pub licence: &'static str,
    /// Where the digits were copied from.
    pub obtained: &'static str,
    pub accessed: &'static str,
    pub url: &'static str,
}

/// Ideal-gas heat capacity correlation (THERMO-DESIGN 6.1). Evaluation and integrals arrive with task M1-6.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CpIdealGas {
    /// cp/R = a0 + a1 T + a2 T^2 + a3 T^3 + a4 T^4.
    Polynomial { a: [f64; 5], t_min: f64, t_max: f64 },
    /// cp/R = c0 + sum v_k (u_k/T)^2 e^(u_k/T) / (e^(u_k/T) - 1)^2, terms (v_k, u_k).
    PlanckEinstein {
        c0: f64,
        terms: &'static [(f64, f64)],
        t_min: f64,
        t_max: f64,
    },
    /// cp = A + B ((C/T)/sinh(C/T))^2 + D ((E/T)/cosh(E/T))^2, J/(mol K).
    AlyLee {
        a: f64,
        b: f64,
        c: f64,
        d: f64,
        e: f64,
        t_min: f64,
        t_max: f64,
    },
    /// NASA Glenn 9-coefficient ranges (McBride, Zehe, Gordon, NASA TP-2002-211556):
    /// cp/R = a1 T^-2 + a2 T^-1 + a3 + a4 T + a5 T^2 + a6 T^3 + a7 T^4 in each range. `r` is the gas constant the
    /// coefficients were made with (8.31451 for thermo.inp), so cp = r * (cp/R) reproduces the source exactly.
    Nasa9 { r: f64, ranges: &'static [Nasa9Range] },
    /// cp/R = c0 + sum c T^e + sum v (u/T)^2 e^(u/T) / (e^(u/T) - 1)^2: the ideal-gas parts of reference equations
    /// of state (as CoolProp holds them) in one form; `r` as for Nasa9.
    Sum {
        r: f64,
        c0: f64,
        power: &'static [(f64, f64)],
        planck: &'static [(f64, f64)],
        t_min: f64,
        t_max: f64,
    },
}

/// One temperature range of a NASA 9-coefficient fit; `b` are the enthalpy and entropy integration constants.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nasa9Range {
    pub t_min: f64,
    pub t_max: f64,
    pub a: [f64; 7],
    pub b: [f64; 2],
}

/// Chemical family, for defaults (k_ij estimates, initial guesses) and for grouping in the app.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Family {
    Paraffin,
    Naphthene,
    Aromatic,
    Olefin,
    Water,
    AcidGas,
    Inert,
    Alcohol,
    Glycol,
    Amine,
    Sulfur,
    Refrigerant,
    Other,
}

/// Where a compound's data come from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Origin {
    Database,
    /// A pseudo-component from NBP, SG and MW (task M1-10); the method is recorded per property.
    Hypothetical,
}

/// Vapour-pressure equation of a pure compound (task M1-7; DATA_SOURCES section 3: estimates and checks only).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VapourPressure {
    /// Water: IAPWS-IF97 Region 4 saturation equations (IAPWS R7-97(2012), equations 29 to 31).
    Iapws97Region4,
}

/// Position in the built-in table (sorted by data file name). Internal only: never stored or sent.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct CompoundId(pub u32);

/// One compound. Optional properties are `None` when no allowed source has them; nothing is defaulted.
#[derive(Debug, Clone, PartialEq)]
pub struct Compound {
    pub id: CompoundId,
    /// Canonical name (the spelling the Flowstead app sends).
    pub name: Cow<'static, str>,
    pub aliases: &'static [&'static str],
    pub cas: &'static str,
    pub formula: &'static str,
    pub family: Family,
    pub origin: Origin,
    /// kg/mol.
    pub molar_mass: Sourced<f64>,
    pub tc: Sourced<f64>,
    pub pc: Sourced<f64>,
    pub omega: Sourced<f64>,
    /// m3/mol.
    pub vc: Option<Sourced<f64>>,
    /// Normal boiling point, K.
    pub tb: Option<Sourced<f64>>,
    /// Melting or triple point, K.
    pub tm: Option<Sourced<f64>>,
    /// C m.
    pub dipole: Option<Sourced<f64>>,
    /// Ideal-gas enthalpy and Gibbs energy of formation at 298.15 K, J/mol.
    pub hf_ig_298: Option<Sourced<f64>>,
    /// The heat of formation HYSYS uses, for HYSYS parity (owner exception, D27).
    pub hf_ig_298_hysys: Option<Sourced<f64>>,
    pub gf_ig_298: Option<Sourced<f64>>,
    /// Third-law ideal-gas entropy at 298.15 K and 1 bar, J/(mol K).
    pub s_ig_298: Option<Sourced<f64>>,
    /// HYSYS entropy datum, ideal gas at 298.15 K and 1 kPa, J/(mol K) (THERMO-DESIGN 6.2, D31).
    pub s_ig_datum_hysys: Option<Sourced<f64>>,
    /// Standard ideal liquid density at 60 F, kg/m3, where it is a convention (D26).
    pub std_liquid_density: Option<Sourced<f64>>,
    /// COSTALD characteristic volume V*, m3/mol, and the acentric factor COSTALD uses with it (Hankinson and
    /// Thomson 1979, Table 6; for water the fitted pair of the paper's text). DECISIONS D51.
    pub costald_vstar: Option<Sourced<f64>>,
    pub costald_omega: Option<Sourced<f64>>,
    /// Rackett compressibility Z_RA (Hankinson and Thomson 1979, Table 6).
    pub z_ra: Option<Sourced<f64>>,
    /// Chung association factor kappa (D141 Q9; Chung et al. 1988 Table I; water, methanol, ethanol; D143).
    pub chung_kappa: Option<Sourced<f64>>,
    /// Parachor, (mN/m)^(1/4) cm3/mol, the unit of its sources (D145): `data/transport/parachor.toml` (Quayle 1953,
    /// Pedersen 2024 Table 10.19, D145 Q2); pseudo-components by Pedersen 2024 Eq. 10.85.
    pub parachor: Option<Sourced<f64>>,
    pub cp_ig: Option<Sourced<CpIdealGas>>,
    /// True when the heat capacity must not be used outside its range: Cp, H and S are refused there instead of
    /// extrapolated with a note (owner's ruling on a provisional range, D86).
    pub cp_ig_strict: bool,
    pub vapour_pressure: Option<Sourced<VapourPressure>>,
    /// Carbon number of a pseudo-component, for the k_ij rules that select by carbon number (D150 Q-A18, D152 Q-B7):
    /// the single carbon number of a Pedersen fraction, the mole-mean carbon number of a lump, the Tb-equivalent
    /// n-paraffin carbon number of an assay cut. `None` for database compounds and plain hypotheticals.
    pub carbon_number: Option<Sourced<f64>>,
    /// Constants of the CPA equation (D185). `None`: CPA refuses the compound; never a default.
    pub cpa: Option<Sourced<CpaConstants>>,
}

/// The bonding sites of a compound in the CPA equation (D182).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CpaScheme {
    /// No site: the engine's SRK.
    Inert,
    /// One donor, one acceptor.
    TwoB,
    /// Two donors, two acceptors.
    FourC,
    /// SRK with one site that bonds to the acceptors of associating compounds (carbon dioxide, hydrogen sulfide).
    Donor,
    /// SRK with one site that bonds to the donors of associating compounds (aromatics).
    Acceptor,
}

/// The fitted constants of an associating compound, SI: a = a0 (1 + c1 (1 - sqrt(T / tc)))^2.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CpaFitted {
    /// Pa m6/mol2.
    pub a0: f64,
    /// m3/mol.
    pub b: f64,
    pub c1: f64,
    /// The critical temperature the set was fitted with, K; not the compound's own.
    pub tc: f64,
    /// J/mol.
    pub energy: f64,
    pub beta: f64,
}

/// `fitted` is present for `TwoB` and `FourC` and absent for the others (checked at the build).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CpaConstants {
    pub scheme: CpaScheme,
    pub fitted: Option<CpaFitted>,
}

/// Whether a compound has every property an energy calculation needs (owner's ruling, D81).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tier {
    /// Ideal-gas heat capacity, heat of formation and entropy are all present.
    Complete,
    /// TP flashes and VLE only. Enthalpy, entropy, PH, PS and energy balances are refused, naming the compound and
    /// the missing property. Not offered in the app's component picker.
    Incomplete { missing: &'static str },
}

impl Compound {
    /// The first property an energy calculation needs that this compound lacks, if any: the ideal-gas heat
    /// capacity, then a heat of formation, then a 298.15 K entropy (either reference set; D27, D31). Never a
    /// default in its place.
    pub fn missing_energy_property(&self) -> Option<&'static str> {
        if self.cp_ig.is_none() {
            Some("ideal-gas heat capacity")
        } else if self.hf_ig_298.is_none() && self.hf_ig_298_hysys.is_none() {
            Some("ideal-gas heat of formation")
        } else if self.s_ig_298.is_none() && self.s_ig_datum_hysys.is_none() {
            Some("ideal-gas entropy at 298.15 K")
        } else {
            None
        }
    }

    pub fn tier(&self) -> Tier {
        match self.missing_energy_property() {
            Some(missing) => Tier::Incomplete { missing },
            None => Tier::Complete,
        }
    }
}

pub mod assay;
mod cp;
pub mod fluid;
mod hypo;
mod pedersen;
pub mod plus_fraction;
mod vp;

pub use pedersen::{
    PR78_SWITCH, PedersenError, PedersenProps, PedersenSet, m_pr76, m_pr78, omega_pr78_backsolved, pedersen_c7plus,
};

pub use hypo::{
    Characterisation, Characterised, Estimated, HypotheticalError, HypotheticalProperties, HypotheticalSpec, LK75_HELD,
    OMEGA_TB_MAX, OmegaMethod, PseudoMethod, RD_MW_API, TWU_TB_MAX, TWU84_CONTINUED, characterise,
    estimate_hypotheticals, riazi_daubert_api_mw,
};

mod generated {
    #[allow(unused_imports, reason = "which types the generated table needs depends on the data")]
    use super::{
        Compound, CompoundId, CpIdealGas, CpaConstants, CpaFitted, CpaScheme, Family, Grade, LicenceClass, Nasa9Range,
        Origin, Source, Sourced, VapourPressure,
    };
    use std::borrow::Cow;
    include!(concat!(env!("OUT_DIR"), "/compounds.rs"));
}

/// The built-in compound database.
#[derive(Debug)]
pub struct Database {
    compounds: &'static [Compound],
    sources: &'static [Source],
}

static BUILTIN: Database = Database {
    compounds: &generated::COMPOUNDS,
    sources: &generated::SOURCES,
};

fn matches_key(c: &Compound, key: &str) -> bool {
    c.name.eq_ignore_ascii_case(key)
        || c.cas.eq_ignore_ascii_case(key)
        || c.aliases.iter().any(|a| a.eq_ignore_ascii_case(key))
}

impl Database {
    pub fn builtin() -> &'static Database {
        &BUILTIN
    }

    pub fn compounds(&self) -> &'static [Compound] {
        self.compounds
    }

    /// The compounds the app's component picker offers: the complete tier only (D81).
    pub fn picker(&self) -> impl Iterator<Item = &'static Compound> {
        self.compounds.iter().filter(|c| c.tier() == Tier::Complete)
    }

    pub fn sources(&self) -> &'static [Source] {
        self.sources
    }

    /// By name, alias or CAS number, case-insensitive.
    pub fn find(&self, key: &str) -> Option<&'static Compound> {
        let key = key.trim();
        self.compounds.iter().find(|c| matches_key(c, key))
    }

    /// Case-insensitive substring search over name, aliases, formula and CAS, in table order.
    pub fn search(&self, query: &str, limit: usize, offset: usize) -> Vec<&'static Compound> {
        let q = query.trim().to_lowercase();
        self.compounds
            .iter()
            .filter(|c| {
                q.is_empty()
                    || c.name.to_lowercase().contains(&q)
                    || c.formula.to_lowercase().contains(&q)
                    || c.cas.contains(&q)
                    || c.aliases.iter().any(|a| a.to_lowercase().contains(&q))
            })
            .skip(offset)
            .take(limit)
            .collect()
    }

    pub fn source(&self, id: &str) -> Option<&'static Source> {
        self.sources.iter().find(|s| s.id == id)
    }
}

/// Why a component set could not be built.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ComponentError {
    Empty,
    Unknown { name: String },
    Duplicate { name: String },
}

impl fmt::Display for ComponentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "the flowsheet has no compounds"),
            Self::Unknown { name } => write!(f, "compound '{name}' is not in the database"),
            Self::Duplicate { name } => write!(f, "compound '{name}' is listed twice"),
        }
    }
}

impl std::error::Error for ComponentError {}

/// The ordered compounds of one flowsheet. Compositions are slices in this order.
#[derive(Debug, Clone, PartialEq)]
pub struct ComponentSet {
    compounds: Vec<Compound>,
    /// The names as the request spelled them, echoed in results (ARCHITECTURE section 6).
    requested: Vec<String>,
}

impl ComponentSet {
    /// A set with no compounds yet, to be filled with [`ComponentSet::push_hypothetical`] (a fluid of
    /// pseudo-components only, M5A-3).
    pub(crate) fn empty() -> Self {
        Self {
            compounds: Vec::new(),
            requested: Vec::new(),
        }
    }

    /// Append a hypothetical compound (from [`characterise`]). Its name must not match a compound already in the
    /// set by any of its names.
    pub fn push_hypothetical(&mut self, c: Compound) -> Result<(), ComponentError> {
        if self.index_of(&c.name).is_some() {
            return Err(ComponentError::Duplicate {
                name: c.name.into_owned(),
            });
        }
        self.requested.push(c.name.to_string());
        self.compounds.push(c);
        Ok(())
    }

    /// A set with no compounds yet, filled in the request's order by [`ComponentSet::push_database`] and
    /// [`ComponentSet::push_hypothetical`] (a flowsheet with hypotheticals, D156 Q-G1).
    pub fn new_empty() -> Self {
        Self::empty()
    }

    /// Append a database compound by name, alias or CAS number, keeping the request's spelling.
    pub fn push_database(&mut self, db: &Database, name: &str) -> Result<(), ComponentError> {
        let c = db
            .find(name)
            .ok_or_else(|| ComponentError::Unknown { name: name.to_owned() })?;
        if self.compounds.iter().any(|x| x.id == c.id) || self.index_of(name).is_some() {
            return Err(ComponentError::Duplicate { name: name.to_owned() });
        }
        self.requested.push(name.to_owned());
        self.compounds.push(c.clone());
        Ok(())
    }

    /// From names, aliases or CAS numbers; hypotheticals are added with [`ComponentSet::push_hypothetical`].
    pub fn from_names(db: &Database, names: &[&str]) -> Result<Self, ComponentError> {
        if names.is_empty() {
            return Err(ComponentError::Empty);
        }
        let mut compounds: Vec<Compound> = Vec::with_capacity(names.len());
        for n in names {
            let c = db
                .find(n)
                .ok_or_else(|| ComponentError::Unknown { name: (*n).to_owned() })?;
            if compounds.iter().any(|x| x.id == c.id) {
                return Err(ComponentError::Duplicate { name: (*n).to_owned() });
            }
            compounds.push(c.clone());
        }
        Ok(Self {
            compounds,
            requested: names.iter().map(|n| (*n).to_owned()).collect(),
        })
    }

    pub fn len(&self) -> usize {
        self.compounds.len()
    }

    pub fn is_empty(&self) -> bool {
        self.compounds.is_empty()
    }

    pub fn get(&self, i: usize) -> Option<&Compound> {
        self.compounds.get(i)
    }

    pub fn iter(&self) -> impl Iterator<Item = &Compound> {
        self.compounds.iter()
    }

    /// Index of a compound by any of its names, or by the spelling used in the request.
    pub fn index_of(&self, name: &str) -> Option<usize> {
        let name = name.trim();
        self.requested
            .iter()
            .position(|r| r.eq_ignore_ascii_case(name))
            .or_else(|| self.compounds.iter().position(|c| matches_key(c, name)))
    }

    /// The name the request used for compound `i`.
    pub fn requested_name(&self, i: usize) -> Option<&str> {
        self.requested.get(i).map(String::as_str)
    }
}

#[cfg(test)]
#[allow(
    clippy::float_cmp,
    reason = "values are copied, not computed; exact comparison is the point"
)]
mod tests {
    use super::*;

    #[test]
    fn builtin_values_in_si_with_sources() {
        let db = Database::builtin();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-6 * b.abs();
        let m = db.find("methane").unwrap();
        assert_eq!(m.name, "Methane");
        // From the formula CH4 with the CIAAW 2024 abridged standard atomic weights (D78): 12.011 + 4 x 1.0080.
        assert!(close(m.molar_mass.value, 16.043e-3), "{}", m.molar_mass.value);
        assert_eq!(m.molar_mass.source, "ciaaw-2024");
        assert!(close(m.pc.value, 4.5992e6), "{}", m.pc.value);
        assert_eq!(m.tc.source, "coolprop");
        assert_eq!(m.hf_ig_298.unwrap().source, "nasa-glenn-thermo-inp");
        assert_eq!(m.hf_ig_298_hysys.unwrap().value, -74_900.0);
        assert!(matches!(m.cp_ig.unwrap().value, CpIdealGas::Nasa9 { .. }));
        assert_eq!(db.find("74-82-8").unwrap().id, m.id);
        assert_eq!(db.find(" CH4 ").unwrap().id, m.id);
        let w = db.find("H2O").unwrap();
        assert!(close(w.tc.value, 647.096));
        assert!(close(w.pc.value, 22.064e6));
        assert_eq!(w.tc.source, "iapws-95");
        assert!(
            w.std_liquid_density.is_none(),
            "water's standard density is computed, not taken from HYSYS (D26)"
        );
    }

    /// DQ-3: the grade of data/components.csv reaches the API (DECISIONS D37, D57).
    #[test]
    fn grades_reach_the_api() {
        let db = Database::builtin();
        let p = db.find("propane").unwrap();
        // Molar mass (NASA header), Tc and Pc (NIST), Tb (Wikidata, NIST), Cp (CoolProp) have a second source.
        for v in [p.molar_mass, p.tc, p.pc, p.tb.unwrap()] {
            assert_eq!(v.grade, Grade::Verified, "{v:?}");
        }
        assert_eq!(p.cp_ig.unwrap().grade, Grade::Verified);
        // No open second source for the acentric factor or Vc.
        assert_eq!(p.omega.grade, Grade::SingleSource);
        assert_eq!(p.vc.unwrap().grade, Grade::SingleSource);
        // Owner exceptions and Table 6 constants: one source each.
        let m = db.find("methane").unwrap();
        assert_eq!(m.hf_ig_298_hysys.unwrap().grade, Grade::SingleSource);
        assert_eq!(m.costald_vstar.unwrap().grade, Grade::SingleSource);
        // Methane's NASA heat of formation disagrees with NIST-JANAF by 270 J/mol: not verified.
        assert_eq!(m.hf_ig_298.unwrap().grade, Grade::SingleSource);
        // Propylene glycol's acentric factor fails both physics checks: not verified, and nor are the constants
        // the Lee-Kesler check ties to it.
        let pg = db.find("propylene glycol").unwrap();
        assert_eq!(pg.omega.grade, Grade::SingleSource);
        assert_eq!(pg.tc.grade, Grade::SingleSource);
        assert_eq!(Grade::Verified.to_string(), "verified");
        assert_eq!(Grade::SingleSource.as_str(), "single source");
        assert_eq!(Grade::Estimated.as_str(), "estimated");
    }

    #[test]
    fn every_value_cites_a_registered_source() {
        let db = Database::builtin();
        for c in db.compounds() {
            let mut cited = vec![c.molar_mass.source, c.tc.source, c.pc.source, c.omega.source];
            for v in [
                c.vc,
                c.tb,
                c.tm,
                c.dipole,
                c.hf_ig_298,
                c.hf_ig_298_hysys,
                c.gf_ig_298,
                c.s_ig_298,
                c.s_ig_datum_hysys,
                c.std_liquid_density,
                c.costald_vstar,
                c.costald_omega,
                c.z_ra,
            ]
            .into_iter()
            .flatten()
            {
                cited.push(v.source);
            }
            for s in cited {
                assert!(db.source(s).is_some(), "{}: source {s} not registered", c.name);
            }
        }
    }

    #[test]
    fn search_and_sets() {
        let db = Database::builtin();
        let found: Vec<&str> = db.search("meth", 10, 0).iter().map(|c| c.name.as_ref()).collect();
        assert!(found.contains(&"Methane") && found.contains(&"Methanol"), "{found:?}");
        assert_eq!(db.search("", 1, 0).len(), 1);
        let set = ComponentSet::from_names(db, &["Water", "c1"]).unwrap();
        assert_eq!(set.len(), 2);
        assert_eq!(set.index_of("C1"), Some(1));
        assert_eq!(set.index_of("methane"), Some(1));
        assert_eq!(set.requested_name(1), Some("c1"));
        assert_eq!(ComponentSet::from_names(db, &[]), Err(ComponentError::Empty));
        assert_eq!(
            ComponentSet::from_names(db, &["unobtainium"]),
            Err(ComponentError::Unknown {
                name: "unobtainium".into()
            })
        );
        assert_eq!(
            ComponentSet::from_names(db, &["Methane", "CH4"]),
            Err(ComponentError::Duplicate { name: "CH4".into() })
        );
    }

    /// D81: the incomplete tier is exactly the compounds without an ideal-gas Cp (eight since MEA's Cp from Herrig,
    /// D86), and the picker leaves them out.
    #[test]
    fn incomplete_tier_and_picker() {
        let db = Database::builtin();
        let mut names: Vec<&str> = db
            .compounds()
            .iter()
            .filter(|c| c.tier() != Tier::Complete)
            .map(|c| &*c.name)
            .collect();
        names.sort_unstable();
        assert_eq!(
            names,
            [
                "Methyl diethanolamine",
                "Methylcyclohexane",
                "Methylcyclopentane",
                "N-eicosane",
                "N-hexadecane",
                "N-tetradecane",
                "N-tridecane",
                "Sulfolane",
            ]
        );
        let sulfolane = db.find("Sulfolane").unwrap();
        assert_eq!(
            sulfolane.tier(),
            Tier::Incomplete {
                missing: "ideal-gas heat capacity"
            }
        );
        // MEA: Cp from Herrig 2018, Hf and S from HYSYS (owner exception): complete on the default basis (D86).
        let mea = db.find("MEA").unwrap();
        assert_eq!(mea.tier(), Tier::Complete);
        assert!(mea.cp_ig_strict);
        assert_eq!(db.picker().count(), db.compounds().len() - 8);
        assert!(db.picker().all(|c| c.missing_energy_property().is_none()));
        assert!(db.picker().any(|c| c.name == "Methane"));
    }
}
