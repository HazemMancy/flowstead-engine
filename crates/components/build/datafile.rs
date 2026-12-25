// Reads and checks the compound data files (data/SOURCES.toml, data/compounds/*.toml) and renders them as Rust.
// Shared by build.rs and tests/datafile.rs, so the refusal rules are tested on fixtures (STATUS M1-4).
// Rules: docs/DATA_SOURCES.md; DECISIONS D21 (no paid sources), D25-D27, D31 (owner exceptions).
//
// Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use serde::Deserialize;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

/// Property -> compounds for which the owner-approved HYSYS readout may be used. Changing this list needs a
/// DECISIONS entry. D26: ideal liquid density of the eight compounds supercritical at 60 F. D27: heats of
/// formation of batch 1. D31: HYSYS entropy datum of batch 1.
pub const OWNER_EXCEPTIONS: &[(&str, &[&str])] = &[
    (
        "std_liquid_density",
        &[
            "Methane",
            "Ethylene",
            "Nitrogen",
            "Oxygen",
            "Argon",
            "Hydrogen",
            "Helium",
            "Carbon monoxide",
        ],
    ),
    (
        "hf_ig_298_hysys",
        &[
            // batch 1 (D27, D31)
            "Methane",
            "Ethane",
            "Propane",
            "Water",
            "Nitrogen",
            "Carbon dioxide",
            // batch 2 R7 (D66 item 4)
            "Hydrogen",
            "Helium",
            "Oxygen",
            "Argon",
            "Carbon monoxide",
            "Hydrogen sulfide",
            "Sulfur dioxide",
            "Carbonyl sulfide",
            "Ammonia",
            "Isobutane",
            "N-butane",
            "Isopentane",
            "N-pentane",
            "Neopentane",
            "N-hexane",
            "N-heptane",
            "N-octane",
            "N-nonane",
            "N-decane",
            "N-undecane",
            "N-dodecane",
            "Ethylene",
            "Propylene",
            "1-butene",
            "Isobutene",
            "Cyclopentane",
            "Cyclohexane",
            "Benzene",
            "Toluene",
            "Ethylbenzene",
            "o-Xylene",
            "m-Xylene",
            "p-Xylene",
            "Methanol",
            "Ethanol",
            "R134a",
            "Propylene glycol",
            // D180 (D66 item 4: the R7 values enter with their compound)
            "Ethylene glycol",
            "Diethylene glycol",
            "Triethylene glycol",
            "Nitrous oxide",
            // D76: in the database since the owner's Q12 digest; HYSYS values by the D66 ruling (R7 compounds).
            "Methyl diethanolamine",
            "Carbon disulfide",
            "Sulfolane",
            // D77: in the database since the owner's digest v2.
            "N-tridecane",
            "N-tetradecane",
            "N-hexadecane",
            "N-eicosane",
            "1,3-butadiene",
            "Methylcyclopentane",
            "Methylcyclohexane",
            "Monoethanolamine",
        ],
    ),
    (
        "s_ig_datum_hysys",
        &[
            // batch 1 (D27, D31)
            "Methane",
            "Ethane",
            "Propane",
            "Water",
            "Nitrogen",
            "Carbon dioxide",
            // batch 2 R7 (D66 item 4)
            "Hydrogen",
            "Helium",
            "Oxygen",
            "Argon",
            "Carbon monoxide",
            "Hydrogen sulfide",
            "Sulfur dioxide",
            "Carbonyl sulfide",
            "Ammonia",
            "Isobutane",
            "N-butane",
            "Isopentane",
            "N-pentane",
            "Neopentane",
            "N-hexane",
            "N-heptane",
            "N-octane",
            "N-nonane",
            "N-decane",
            "N-undecane",
            "N-dodecane",
            "Ethylene",
            "Propylene",
            "1-butene",
            "Isobutene",
            "Cyclopentane",
            "Cyclohexane",
            "Benzene",
            "Toluene",
            "Ethylbenzene",
            "o-Xylene",
            "m-Xylene",
            "p-Xylene",
            "Methanol",
            "Ethanol",
            "R134a",
            "Propylene glycol",
            // D180 (D66 item 4: the R7 values enter with their compound)
            "Ethylene glycol",
            "Diethylene glycol",
            "Triethylene glycol",
            "Nitrous oxide",
            // D76: in the database since the owner's Q12 digest; HYSYS values by the D66 ruling (R7 compounds).
            "Methyl diethanolamine",
            "Carbon disulfide",
            "Sulfolane",
            // D77: in the database since the owner's digest v2.
            "N-tridecane",
            "N-tetradecane",
            "N-hexadecane",
            "N-eicosane",
            "1,3-butadiene",
            "Methylcyclopentane",
            "Methylcyclohexane",
            "Monoethanolamine",
        ],
    ),
];

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SourcesFile {
    pub sources: BTreeMap<String, SourceEntry>,
}

/// `data/transport/parachor.toml` (task M5-4, D145): one `[parachor."<compound name>"]` value per compound.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ParachorFile {
    pub parachor: BTreeMap<String, Value>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SourceEntry {
    pub citation: String,
    pub kind: String,
    pub licence_class: String,
    pub licence: String,
    pub obtained: String,
    pub accessed: String,
    pub url: Option<String>,
    pub owner_approved: Option<String>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Value {
    pub value: f64,
    pub unit: String,
    pub source: String,
    /// "verified", "single source" or "estimated" (DECISIONS D37; data/components_check.md). Required.
    pub grade: String,
    pub note: Option<String>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CpEntry {
    /// "polynomial" (cp/R = sum a_k T^k, k = 0..4), "planck-einstein" (cp/R), "aly-lee" (J/(mol K)),
    /// "nasa9" (NASA 9-coefficient ranges, cp/R = sum a_k T^(k-3), k = 1..7), "sum" (cp/R = c0 + sum c T^e +
    /// sum Planck-Einstein terms). nasa9 and sum carry `r`, the gas constant the coefficients were made with.
    pub form: String,
    pub r: Option<f64>,
    pub ranges: Option<Vec<Nasa9Entry>>,
    /// "sum": power terms [c, e] and Planck-Einstein terms [v, u] (u in K).
    pub power: Option<Vec<[f64; 2]>>,
    pub planck: Option<Vec<[f64; 2]>>,
    pub a: Option<Vec<f64>>,
    pub c0: Option<f64>,
    /// Planck-Einstein terms [v_k, u_k], u_k in K.
    pub terms: Option<Vec<[f64; 2]>>,
    /// Aly-Lee A, B, C, D, E (A, B, D in J/(mol K); C, E in K).
    pub aly_lee: Option<[f64; 5]>,
    pub t_min: f64,
    pub t_max: f64,
    /// True: outside [t_min, t_max] the heat capacity, enthalpy and entropy are refused, not extrapolated with a
    /// note (an owner's ruling for a provisional range, D86).
    pub strict_range: Option<bool>,
    pub source: String,
    pub grade: String,
    pub note: Option<String>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Nasa9Entry {
    pub t_min: f64,
    pub t_max: f64,
    pub a: [f64; 7],
    pub b: [f64; 2],
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompoundFile {
    pub name: String,
    pub cas: String,
    pub formula: String,
    #[serde(default)]
    pub aliases: Vec<String>,
    pub family: String,
    pub molar_mass: Value,
    pub tc: Value,
    pub pc: Value,
    pub omega: Value,
    pub vc: Option<Value>,
    pub tb: Option<Value>,
    pub tm: Option<Value>,
    pub dipole: Option<Value>,
    pub hf_ig_298: Option<Value>,
    /// HYSYS parity heat of formation (owner exception, D27); `hf_ig_298` holds the literature value.
    pub hf_ig_298_hysys: Option<Value>,
    pub gf_ig_298: Option<Value>,
    pub s_ig_298: Option<Value>,
    pub s_ig_datum_hysys: Option<Value>,
    pub std_liquid_density: Option<Value>,
    /// COSTALD characteristic volume V* and the acentric factor COSTALD uses with it, and the Rackett
    /// compressibility (Hankinson and Thomson 1979, Table 6; DECISIONS D51).
    pub costald_vstar: Option<Value>,
    pub costald_omega: Option<Value>,
    pub z_ra: Option<Value>,
    /// Chung association factor kappa (Chung et al. 1988 Table I; D141 Q9, D143).
    pub chung_kappa: Option<Value>,
    pub cp_ig: Option<CpEntry>,
    pub vapour_pressure: Option<VpEntry>,
    /// Constants of the CPA equation (D185). Absent: CPA refuses the compound; never a default.
    pub cpa: Option<CpaEntry>,
}

/// `[cpa]`: schemes "4C" and "2B" need all six constants, in the units of the papers (b L/mol, a0 bar L2/mol2, tc K,
/// energy bar L/mol); "donor", "acceptor" (one solvating site) and "inert" take none: the engine's SRK.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CpaEntry {
    pub scheme: String,
    pub b: Option<f64>,
    pub a0: Option<f64>,
    pub c1: Option<f64>,
    pub tc: Option<f64>,
    pub energy: Option<f64>,
    pub beta: Option<f64>,
    pub source: String,
    pub grade: String,
    pub note: Option<String>,
}

/// The schemes of `[cpa]`, whether they need the six constants, and the Rust they render to.
pub const CPA_SCHEMES: &[(&str, bool, &str)] = &[
    ("4C", true, "CpaScheme::FourC"),
    ("2B", true, "CpaScheme::TwoB"),
    ("donor", false, "CpaScheme::Donor"),
    ("acceptor", false, "CpaScheme::Acceptor"),
    ("inert", false, "CpaScheme::Inert"),
];

/// `[vapour_pressure]`: an equation named by `form`; its constants are those of the cited release.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VpEntry {
    pub form: String,
    pub source: String,
    pub grade: String,
    pub note: Option<String>,
}

/// The grades of DECISIONS D37 as written in the data files, with the Rust they render to.
pub const GRADES: &[(&str, &str)] = &[
    ("verified", "Grade::Verified"),
    ("single source", "Grade::SingleSource"),
    ("estimated", "Grade::Estimated"),
];

/// A grade must be one of the three; "estimated" must name its method in the note; a value read from the owner's
/// HYSYS is one readout, never "verified".
fn check_grade(
    file: &str,
    property: &str,
    grade: &str,
    note: Option<&str>,
    source: Option<&SourceEntry>,
    p: &mut Problems,
) {
    if !GRADES.iter().any(|(g, _)| *g == grade) {
        p.push(
            file,
            format!("{property}: grade '{grade}' is not one of verified, single source, estimated (D37)"),
        );
        return;
    }
    if grade == "estimated" && note.is_none_or(|n| n.trim().is_empty()) {
        p.push(
            file,
            format!("{property}: grade 'estimated' needs a note that names the method (D37)"),
        );
    }
    if grade == "verified" && source.is_some_and(|s| s.licence_class == "owner-exception") {
        p.push(
            file,
            format!("{property}: an owner-readout value cannot be graded 'verified' (D37 item 4)"),
        );
    }
}

fn grade_code(grade: &str) -> &'static str {
    GRADES
        .iter()
        .find(|(g, _)| *g == grade)
        .map_or("Grade::SingleSource", |(_, code)| code)
}

/// Vapour-pressure forms and the source each must cite.
pub const VP_FORMS: &[(&str, &str)] = &[("iapws-if97-region4", "iapws-if97")];

pub const FAMILIES: &[&str] = &[
    "paraffin",
    "naphthene",
    "aromatic",
    "olefin",
    "water",
    "acid_gas",
    "inert",
    "alcohol",
    "glycol",
    "amine",
    "sulfur",
    "refrigerant",
    "other",
];

/// Accepted units per property, with the factor to the engine's internal SI unit.
fn unit_factor(property: &str, unit: &str) -> Option<f64> {
    let table: &[(&str, f64)] = match property {
        "molar_mass" => &[("kg/mol", 1.0), ("kg/kmol", 1e-3), ("g/mol", 1e-3)],
        "tc" | "tb" | "tm" => &[("K", 1.0)],
        "pc" => &[("Pa", 1.0), ("kPa", 1e3), ("MPa", 1e6), ("bar", 1e5)],
        "vc" => &[("m3/mol", 1.0), ("m3/kmol", 1e-3), ("cm3/mol", 1e-6)],
        "omega" => &[("-", 1.0)],
        // 1 debye = 1e-21 / c C m, c = 299 792 458 m/s (exact).
        "dipole" => &[("C m", 1.0), ("debye", 1e-21 / 299_792_458.0)],
        "hf_ig_298" | "hf_ig_298_hysys" | "gf_ig_298" => &[("J/mol", 1.0), ("kJ/mol", 1e3), ("kJ/kgmole", 1.0)],
        "s_ig_298" | "s_ig_datum_hysys" => &[("J/mol/K", 1.0), ("kJ/kgmole/K", 1.0)],
        "std_liquid_density" => &[("kg/m3", 1.0)],
        "costald_vstar" => &[("m3/mol", 1.0), ("L/mol", 1e-3)],
        "costald_omega" | "z_ra" | "chung_kappa" => &[("-", 1.0)],
        // Kept in the unit of the sources (Weinaug-Katz Eq. 6 with mN/m and mol/cm3; D145).
        "parachor" => &[("(mN/m)^(1/4) cm3/mol", 1.0)],
        _ => &[],
    };
    table.iter().find(|(u, _)| *u == unit).map(|(_, f)| *f)
}

/// A checked compound, values in internal SI.
#[derive(Debug)]
pub struct Checked {
    pub file: String,
    pub data: CompoundFile,
    pub si: BTreeMap<&'static str, f64>,
}

pub struct Loaded {
    pub sources: BTreeMap<String, SourceEntry>,
    pub compounds: Vec<Checked>,
    /// Parachors by compound name, checked (D145); a compound absent here has none.
    pub parachors: BTreeMap<String, Value>,
}

/// Every problem found, so one run reports all of them.
#[derive(Debug, Default)]
pub struct Problems(pub Vec<String>);

impl Problems {
    fn push(&mut self, file: &str, msg: String) {
        self.0.push(format!("{file}: {msg}"));
    }
}

fn check_sources(sources: &BTreeMap<String, SourceEntry>, p: &mut Problems) {
    for (id, s) in sources {
        let at = format!("SOURCES.toml [sources.{id}]");
        match s.licence_class.as_str() {
            "A" | "owner-exception" => {}
            "B" => {
                if s.owner_approved.as_deref().is_none_or(str::is_empty) {
                    p.push(&at, "licence class B needs owner_approved = \"<decision id>\"".into());
                }
            }
            "C" | "D" => p.push(
                &at,
                format!(
                    "licence class {} is not allowed (paid or copyleft; DATA_SOURCES section 2)",
                    s.licence_class
                ),
            ),
            other => p.push(&at, format!("unknown licence class '{other}'")),
        }
        if !["journal", "book", "release", "dataset", "software", "owner-readout"].contains(&s.kind.as_str()) {
            p.push(
                &at,
                format!(
                    "unknown kind '{}' (a paid standard is not an allowed source, D21)",
                    s.kind
                ),
            );
        }
        if (s.licence_class == "owner-exception") != (s.kind == "owner-readout") {
            p.push(
                &at,
                "kind owner-readout and licence class owner-exception go together".into(),
            );
        }
        for (field, v) in [
            ("citation", &s.citation),
            ("licence", &s.licence),
            ("obtained", &s.obtained),
            ("accessed", &s.accessed),
        ] {
            if v.trim().is_empty() {
                p.push(&at, format!("{field} is empty"));
            }
        }
    }
}

fn check_value(
    file: &str,
    compound: &str,
    property: &'static str,
    v: &Value,
    sources: &BTreeMap<String, SourceEntry>,
    p: &mut Problems,
) -> Option<f64> {
    let mut ok = true;
    match sources.get(&v.source) {
        None => {
            p.push(
                file,
                format!("{property}: source '{}' is not in SOURCES.toml", v.source),
            );
            ok = false;
        }
        Some(s) if s.licence_class == "owner-exception" => {
            let allowed = OWNER_EXCEPTIONS
                .iter()
                .any(|(prop, names)| *prop == property && names.contains(&compound));
            if !allowed {
                p.push(
                    file,
                    format!(
                        "{property}: the owner-readout source '{}' is not approved for {compound} (D25)",
                        v.source
                    ),
                );
                ok = false;
            }
        }
        Some(_) => {}
    }
    check_grade(file, property, &v.grade, v.note.as_deref(), sources.get(&v.source), p);
    if !v.value.is_finite() {
        p.push(file, format!("{property}: value is not finite"));
        ok = false;
    }
    let factor = unit_factor(property, &v.unit);
    if factor.is_none() {
        p.push(
            file,
            format!("{property}: unit '{}' is not accepted for this property", v.unit),
        );
        ok = false;
    }
    if ok { factor.map(|f| v.value * f) } else { None }
}

fn check_vp(file: &str, vp: &VpEntry, sources: &BTreeMap<String, SourceEntry>, p: &mut Problems) {
    check_grade(
        file,
        "vapour_pressure",
        &vp.grade,
        vp.note.as_deref(),
        sources.get(&vp.source),
        p,
    );
    match sources.get(&vp.source) {
        None => p.push(
            file,
            format!("vapour_pressure: source '{}' is not in SOURCES.toml", vp.source),
        ),
        Some(s) if s.licence_class == "owner-exception" => p.push(
            file,
            "vapour_pressure: the owner readout is not approved for vapour pressures (D25)".into(),
        ),
        Some(_) => {}
    }
    match VP_FORMS.iter().find(|(f, _)| *f == vp.form) {
        None => p.push(file, format!("vapour_pressure: unknown form '{}'", vp.form)),
        Some((_, src)) if *src != vp.source => p.push(
            file,
            format!("vapour_pressure: form '{}' must cite source '{src}'", vp.form),
        ),
        Some(_) => {}
    }
}

fn check_cpa(file: &str, c: &CpaEntry, sources: &BTreeMap<String, SourceEntry>, p: &mut Problems) {
    let source = sources.get(&c.source);
    check_grade(file, "cpa", &c.grade, c.note.as_deref(), source, p);
    match source {
        None => p.push(file, format!("cpa: source '{}' is not in SOURCES.toml", c.source)),
        Some(s) if s.licence_class == "owner-exception" => {
            p.push(
                file,
                "cpa: the owner readout is not approved for CPA constants (D25)".into(),
            );
        }
        Some(_) => {}
    }
    let Some((_, fitted, _)) = CPA_SCHEMES.iter().find(|(s, _, _)| *s == c.scheme) else {
        let names: Vec<&str> = CPA_SCHEMES.iter().map(|s| s.0).collect();
        p.push(
            file,
            format!("cpa: unknown scheme '{}' (one of {})", c.scheme, names.join(", ")),
        );
        return;
    };
    let constants = [
        ("b", c.b),
        ("a0", c.a0),
        ("c1", c.c1),
        ("tc", c.tc),
        ("energy", c.energy),
        ("beta", c.beta),
    ];
    for (name, v) in constants {
        match v {
            None if *fitted => p.push(
                file,
                format!(
                    "cpa: scheme '{}' needs {name}; it is missing, and there is no default",
                    c.scheme
                ),
            ),
            Some(_) if !fitted => p.push(file, format!("cpa: scheme '{}' takes no {name}", c.scheme)),
            Some(x) if !(x.is_finite() && x > 0.0) => p.push(file, format!("cpa: {name} must be positive, is {x}")),
            _ => {}
        }
    }
}

/// SI: b m3/mol, a0 Pa m6/mol2, energy J/mol. `check_cpa` has accepted the scheme and the constants.
fn cpa_code(c: &Option<CpaEntry>) -> String {
    let Some(c) = c else {
        return "None".into();
    };
    let scheme = CPA_SCHEMES
        .iter()
        .find(|s| s.0 == c.scheme)
        .map_or("CpaScheme::Inert", |s| s.2);
    let fitted = match (c.b, c.a0, c.c1, c.tc, c.energy, c.beta) {
        (Some(b), Some(a0), Some(c1), Some(tc), Some(e), Some(beta)) => format!(
            "Some(CpaFitted {{ a0: {:?}, b: {:?}, c1: {c1:?}, tc: {tc:?}, energy: {:?}, beta: {beta:?} }})",
            a0 * 0.1,
            b * 1e-3,
            e * 100.0
        ),
        _ => "None".into(),
    };
    format!(
        "Some(Sourced {{ value: CpaConstants {{ scheme: {scheme}, fitted: {fitted} }}, source: {:?}, note: {:?}, grade: {} }})",
        c.source,
        c.note.as_deref().unwrap_or(""),
        grade_code(&c.grade)
    )
}

fn vp_code(vp: &Option<VpEntry>) -> String {
    match vp {
        None => "None".into(),
        Some(v) => {
            // check_vp has accepted the form; iapws-if97-region4 is the only one so far.
            let body = "VapourPressure::Iapws97Region4";
            format!(
                "Some(Sourced {{ value: {body}, source: {:?}, note: {:?}, grade: {} }})",
                v.source,
                v.note.as_deref().unwrap_or(""),
                grade_code(&v.grade)
            )
        }
    }
}

fn check_cp(file: &str, cp: &CpEntry, sources: &BTreeMap<String, SourceEntry>, p: &mut Problems) {
    check_grade(file, "cp_ig", &cp.grade, cp.note.as_deref(), sources.get(&cp.source), p);
    match sources.get(&cp.source) {
        None => p.push(file, format!("cp_ig: source '{}' is not in SOURCES.toml", cp.source)),
        Some(s) if s.licence_class == "owner-exception" => p.push(
            file,
            "cp_ig: the owner readout is not approved for heat capacities (D25)".into(),
        ),
        Some(_) => {}
    }
    if !(cp.t_min > 0.0 && cp.t_max > cp.t_min) {
        p.push(file, "cp_ig: need 0 < t_min < t_max".into());
    }
    // Which optional fields each form takes; any other one present is an error. power and planck may be absent.
    let present = [
        ("a", cp.a.is_some()),
        ("c0", cp.c0.is_some()),
        ("terms", cp.terms.is_some()),
        ("aly_lee", cp.aly_lee.is_some()),
        ("r", cp.r.is_some()),
        ("ranges", cp.ranges.is_some()),
        ("power", cp.power.is_some()),
        ("planck", cp.planck.is_some()),
    ];
    let only = |allowed: &[&str], required: &[&str]| {
        present.iter().all(|(k, there)| !*there || allowed.contains(k))
            && required
                .iter()
                .all(|r| present.iter().any(|(k, there)| k == r && *there))
    };
    let shape_ok = match cp.form.as_str() {
        "polynomial" => only(&["a"], &["a"]) && cp.a.as_ref().is_some_and(|a| a.len() == 5),
        "planck-einstein" => only(&["c0", "terms"], &["c0", "terms"]),
        "aly-lee" => only(&["aly_lee"], &["aly_lee"]),
        "nasa9" => only(&["r", "ranges"], &["r", "ranges"]) && cp.ranges.as_ref().is_some_and(|r| !r.is_empty()),
        "sum" => only(&["r", "c0", "power", "planck"], &["r", "c0"]),
        _ => false,
    };
    if !shape_ok {
        p.push(
            file,
            format!(
                "cp_ig: form '{}' needs: polynomial -> a (5 values); planck-einstein -> c0 and terms; aly-lee -> \
                 aly_lee; nasa9 -> r and ranges; sum -> r, c0 and optionally power, planck",
                cp.form
            ),
        );
    }
    if matches!(cp.form.as_str(), "nasa9" | "sum") && !cp.r.is_some_and(|r| (8.30..8.33).contains(&r)) {
        p.push(
            file,
            "cp_ig: r (gas constant of the coefficients, J/(mol K)) must be between 8.30 and 8.33".into(),
        );
    }
    if cp
        .terms
        .iter()
        .chain(cp.planck.iter())
        .flatten()
        .any(|[_, u]| !(*u > 0.0))
    {
        p.push(
            file,
            "cp_ig: every Planck-Einstein characteristic temperature u must be positive".into(),
        );
    }
    if let Some(rs) = &cp.ranges {
        #[allow(
            clippy::float_cmp,
            reason = "range bounds are copied numbers; adjacent ranges share the same value"
        )]
        let gap = rs.windows(2).any(|w| w[0].t_max != w[1].t_min);
        if gap {
            p.push(file, "cp_ig: nasa9 ranges must be contiguous and ascending".into());
        }
        if rs.iter().any(|r| !(r.t_min > 0.0 && r.t_max > r.t_min)) {
            p.push(file, "cp_ig: every nasa9 range needs 0 < t_min < t_max".into());
        }
    }
    let nums =
        cp.a.iter()
            .flatten()
            .copied()
            .chain(cp.c0)
            .chain(cp.r)
            .chain(cp.terms.iter().flatten().flatten().copied())
            .chain(cp.aly_lee.iter().flatten().copied())
            .chain(cp.power.iter().flatten().flatten().copied())
            .chain(cp.planck.iter().flatten().flatten().copied())
            .chain(
                cp.ranges
                    .iter()
                    .flatten()
                    .flat_map(|r| r.a.iter().chain(r.b.iter()).copied().chain([r.t_min, r.t_max])),
            );
    if nums.into_iter().any(|x| !x.is_finite()) {
        p.push(file, "cp_ig: a coefficient is not finite".into());
    }
}

fn check_compound(
    file: &str,
    c: &CompoundFile,
    sources: &BTreeMap<String, SourceEntry>,
    p: &mut Problems,
) -> BTreeMap<&'static str, f64> {
    let mut si = BTreeMap::new();
    if c.name.trim().is_empty() || c.cas.trim().is_empty() || c.formula.trim().is_empty() {
        p.push(file, "name, cas and formula must not be empty".into());
    }
    if !FAMILIES.contains(&c.family.as_str()) {
        p.push(
            file,
            format!("unknown family '{}' (one of {})", c.family, FAMILIES.join(", ")),
        );
    }
    let required: [(&'static str, &Value); 4] = [
        ("molar_mass", &c.molar_mass),
        ("tc", &c.tc),
        ("pc", &c.pc),
        ("omega", &c.omega),
    ];
    let optional: [(&'static str, &Option<Value>); 14] = [
        ("vc", &c.vc),
        ("tb", &c.tb),
        ("tm", &c.tm),
        ("dipole", &c.dipole),
        ("hf_ig_298", &c.hf_ig_298),
        ("hf_ig_298_hysys", &c.hf_ig_298_hysys),
        ("gf_ig_298", &c.gf_ig_298),
        ("s_ig_298", &c.s_ig_298),
        ("s_ig_datum_hysys", &c.s_ig_datum_hysys),
        ("std_liquid_density", &c.std_liquid_density),
        ("costald_vstar", &c.costald_vstar),
        ("costald_omega", &c.costald_omega),
        ("z_ra", &c.z_ra),
        ("chung_kappa", &c.chung_kappa),
    ];
    for (prop, v) in required
        .into_iter()
        .chain(optional.into_iter().filter_map(|(k, v)| v.as_ref().map(|v| (k, v))))
    {
        if let Some(x) = check_value(file, &c.name, prop, v, sources, p) {
            si.insert(prop, x);
        }
    }
    // Physical sanity: a mistyped unit or digit should not pass.
    let get = |k: &str| si.get(k).copied();
    let positive = [
        "molar_mass",
        "tc",
        "pc",
        "vc",
        "tb",
        "tm",
        "std_liquid_density",
        "costald_vstar",
        "z_ra",
        "chung_kappa",
    ];
    for k in positive {
        if let Some(x) = get(k)
            && !(x > 0.0)
        {
            p.push(file, format!("{k} must be positive, is {x}"));
        }
    }
    if let Some(w) = get("omega")
        && !(-1.0..=2.0).contains(&w)
    {
        p.push(file, format!("omega = {w} is outside -1 to 2"));
    }
    if let (Some(tb), Some(tc)) = (get("tb"), get("tc"))
        && !(tb < tc)
    {
        p.push(file, format!("tb = {tb} K must be below tc = {tc} K"));
    }
    if let (Some(tm), Some(tc)) = (get("tm"), get("tc"))
        && !(tm < tc)
    {
        p.push(file, format!("tm = {tm} K must be below tc = {tc} K"));
    }
    if let Some(m) = get("molar_mass")
        && !(1e-3..=2.0).contains(&m)
    {
        p.push(
            file,
            format!("molar mass {m} kg/mol is outside 0.001 to 2 (wrong unit?)"),
        );
    }
    if let Some(cp) = &c.cp_ig {
        check_cp(file, cp, sources, p);
    }
    if let Some(cpa) = &c.cpa {
        check_cpa(file, cpa, sources, p);
    }
    if let Some(vp) = &c.vapour_pressure {
        check_vp(file, vp, sources, p);
    }
    si
}

/// Load and check a data directory (`<dir>/SOURCES.toml`, `<dir>/compounds/*.toml`). Files are read in sorted
/// order, so the result does not depend on the file system. Returns every problem found.
pub fn load(dir: &Path) -> Result<Loaded, Problems> {
    let mut p = Problems::default();
    let sources: BTreeMap<String, SourceEntry> = match std::fs::read_to_string(dir.join("SOURCES.toml")) {
        Ok(t) => match toml::from_str::<SourcesFile>(&t) {
            Ok(f) => f.sources,
            Err(e) => {
                p.push("SOURCES.toml", e.to_string());
                BTreeMap::new()
            }
        },
        Err(e) => {
            p.push("SOURCES.toml", e.to_string());
            BTreeMap::new()
        }
    };
    check_sources(&sources, &mut p);

    let mut files: Vec<_> = match std::fs::read_dir(dir.join("compounds")) {
        Ok(rd) => rd
            .filter_map(Result::ok)
            .map(|e| e.path())
            .filter(|x| x.extension().is_some_and(|e| e == "toml"))
            .collect(),
        Err(e) => {
            p.push("compounds/", e.to_string());
            Vec::new()
        }
    };
    files.sort();
    let mut compounds = Vec::new();
    for path in files {
        let file = format!(
            "compounds/{}",
            path.file_name()
                .map(|f| f.to_string_lossy().into_owned())
                .unwrap_or_default()
        );
        let text = match std::fs::read_to_string(&path) {
            Ok(t) => t,
            Err(e) => {
                p.push(&file, e.to_string());
                continue;
            }
        };
        match toml::from_str::<CompoundFile>(&text) {
            Ok(data) => {
                let si = check_compound(&file, &data, &sources, &mut p);
                compounds.push(Checked { file, data, si });
            }
            Err(e) => p.push(&file, e.to_string().trim_end().to_string()),
        }
    }
    // Names, aliases and CAS numbers unique (case-insensitive) across the database.
    let mut seen: BTreeMap<String, String> = BTreeMap::new();
    for c in &compounds {
        let keys = std::iter::once(&c.data.name)
            .chain(&c.data.aliases)
            .chain(std::iter::once(&c.data.cas));
        for k in keys {
            let key = k.to_lowercase();
            if let Some(other) = seen.get(&key) {
                if other != &c.file {
                    p.push(&c.file, format!("'{k}' is also used by {other}"));
                }
            } else {
                seen.insert(key, c.file.clone());
            }
        }
    }
    let parachors = load_parachors(dir, &compounds, &sources, &mut p);
    if p.0.is_empty() {
        Ok(Loaded {
            sources,
            compounds,
            parachors,
        })
    } else {
        Err(p)
    }
}

/// `<dir>/transport/parachor.toml`, if present: each key a compound name of the database, each value checked as any
/// other (source, grade, unit) and positive (D145).
fn load_parachors(
    dir: &Path,
    compounds: &[Checked],
    sources: &BTreeMap<String, SourceEntry>,
    p: &mut Problems,
) -> BTreeMap<String, Value> {
    const FILE: &str = "transport/parachor.toml";
    let Ok(text) = std::fs::read_to_string(dir.join(FILE)) else {
        return BTreeMap::new();
    };
    let map = match toml::from_str::<ParachorFile>(&text) {
        Ok(f) => f.parachor,
        Err(e) => {
            p.push(FILE, e.to_string().trim_end().to_string());
            return BTreeMap::new();
        }
    };
    for (name, v) in &map {
        if !compounds.iter().any(|c| &c.data.name == name) {
            p.push(FILE, format!("'{name}' is not a compound of the database"));
        }
        if let Some(x) = check_value(FILE, name, "parachor", v, sources, p)
            && !(x > 0.0)
        {
            p.push(FILE, format!("parachor of {name} must be positive, is {x}"));
        }
    }
    map
}

fn parachor_code(l: &Loaded, name: &str) -> String {
    match l.parachors.get(name) {
        Some(v) => format!(
            "Some(Sourced {{ value: {:?}, source: {:?}, note: {:?}, grade: {} }})",
            v.value,
            v.source,
            v.note.as_deref().unwrap_or(""),
            grade_code(&v.grade)
        ),
        None => "None".into(),
    }
}

fn sourced(c: &Checked, prop: &str, v: &Value) -> String {
    format!(
        "Sourced {{ value: {:?}, source: {:?}, note: {:?}, grade: {} }}",
        c.si[prop],
        v.source,
        v.note.as_deref().unwrap_or(""),
        grade_code(&v.grade)
    )
}

fn opt(c: &Checked, prop: &str, v: &Option<Value>) -> String {
    match v {
        Some(v) => format!("Some({})", sourced(c, prop, v)),
        None => "None".into(),
    }
}

fn cp_code(cp: &Option<CpEntry>) -> String {
    let Some(cp) = cp else { return "None".into() };
    let body = match cp.form.as_str() {
        "polynomial" => {
            let a = cp.a.as_deref().unwrap_or(&[]);
            format!(
                "CpIdealGas::Polynomial {{ a: [{:?}, {:?}, {:?}, {:?}, {:?}], t_min: {:?}, t_max: {:?} }}",
                a[0], a[1], a[2], a[3], a[4], cp.t_min, cp.t_max
            )
        }
        "planck-einstein" => {
            let terms: Vec<String> = cp
                .terms
                .iter()
                .flatten()
                .map(|[v, u]| format!("({v:?}, {u:?})"))
                .collect();
            format!(
                "CpIdealGas::PlanckEinstein {{ c0: {:?}, terms: &[{}], t_min: {:?}, t_max: {:?} }}",
                cp.c0.unwrap_or(0.0),
                terms.join(", "),
                cp.t_min,
                cp.t_max
            )
        }
        "nasa9" => {
            let ranges: Vec<String> = cp
                .ranges
                .iter()
                .flatten()
                .map(|r| {
                    format!(
                        "Nasa9Range {{ t_min: {:?}, t_max: {:?}, a: [{}], b: [{:?}, {:?}] }}",
                        r.t_min,
                        r.t_max,
                        r.a.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(", "),
                        r.b[0],
                        r.b[1]
                    )
                })
                .collect();
            format!(
                "CpIdealGas::Nasa9 {{ r: {:?}, ranges: &[{}] }}",
                cp.r.unwrap_or(0.0),
                ranges.join(", ")
            )
        }
        "sum" => {
            let pairs = |v: &Option<Vec<[f64; 2]>>| {
                v.iter()
                    .flatten()
                    .map(|[x, y]| format!("({x:?}, {y:?})"))
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            format!(
                "CpIdealGas::Sum {{ r: {:?}, c0: {:?}, power: &[{}], planck: &[{}], t_min: {:?}, t_max: {:?} }}",
                cp.r.unwrap_or(0.0),
                cp.c0.unwrap_or(0.0),
                pairs(&cp.power),
                pairs(&cp.planck),
                cp.t_min,
                cp.t_max
            )
        }
        _ => {
            let k = cp.aly_lee.unwrap_or([0.0; 5]);
            format!(
                "CpIdealGas::AlyLee {{ a: {:?}, b: {:?}, c: {:?}, d: {:?}, e: {:?}, t_min: {:?}, t_max: {:?} }}",
                k[0], k[1], k[2], k[3], k[4], cp.t_min, cp.t_max
            )
        }
    };
    format!(
        "Some(Sourced {{ value: {body}, source: {:?}, note: {:?}, grade: {} }})",
        cp.source,
        cp.note.as_deref().unwrap_or(""),
        grade_code(&cp.grade)
    )
}

fn family_code(f: &str) -> &'static str {
    match f {
        "paraffin" => "Family::Paraffin",
        "naphthene" => "Family::Naphthene",
        "aromatic" => "Family::Aromatic",
        "olefin" => "Family::Olefin",
        "water" => "Family::Water",
        "acid_gas" => "Family::AcidGas",
        "inert" => "Family::Inert",
        "alcohol" => "Family::Alcohol",
        "glycol" => "Family::Glycol",
        "amine" => "Family::Amine",
        "sulfur" => "Family::Sulfur",
        "refrigerant" => "Family::Refrigerant",
        _ => "Family::Other",
    }
}

/// Rust source for the checked data: `SOURCES` and `COMPOUNDS` statics.
pub fn render(l: &Loaded) -> String {
    let mut s = String::from("// Generated by crates/components/build.rs from data/. Do not edit.\n\n");
    let _ = writeln!(s, "pub(crate) static SOURCES: [Source; {}] = [", l.sources.len());
    for (id, e) in &l.sources {
        let class = match e.licence_class.as_str() {
            "A" => "LicenceClass::A",
            "B" => "LicenceClass::B",
            _ => "LicenceClass::OwnerException",
        };
        let _ = writeln!(
            s,
            "    Source {{ id: {id:?}, citation: {:?}, kind: {:?}, licence_class: {class}, licence: {:?}, obtained: {:?}, accessed: {:?}, url: {:?} }},",
            e.citation,
            e.kind,
            e.licence,
            e.obtained,
            e.accessed,
            e.url.as_deref().unwrap_or("")
        );
    }
    s.push_str("];\n\n");
    let _ = writeln!(s, "pub(crate) static COMPOUNDS: [Compound; {}] = [", l.compounds.len());
    for (i, c) in l.compounds.iter().enumerate() {
        let d = &c.data;
        let aliases: Vec<String> = d.aliases.iter().map(|a| format!("{a:?}")).collect();
        let _ = writeln!(
            s,
            "    Compound {{ id: CompoundId({i}), name: Cow::Borrowed({:?}), aliases: &[{}], cas: {:?}, formula: {:?}, family: {}, origin: Origin::Database,\n        molar_mass: {}, tc: {}, pc: {}, omega: {},\n        vc: {}, tb: {}, tm: {}, dipole: {},\n        hf_ig_298: {}, hf_ig_298_hysys: {}, gf_ig_298: {}, s_ig_298: {}, s_ig_datum_hysys: {}, std_liquid_density: {},\n        costald_vstar: {}, costald_omega: {}, z_ra: {}, chung_kappa: {}, parachor: {},\n        cp_ig: {}, cp_ig_strict: {}, vapour_pressure: {}, carbon_number: None, cpa: {} }},",
            d.name,
            aliases.join(", "),
            d.cas,
            d.formula,
            family_code(&d.family),
            sourced(c, "molar_mass", &d.molar_mass),
            sourced(c, "tc", &d.tc),
            sourced(c, "pc", &d.pc),
            sourced(c, "omega", &d.omega),
            opt(c, "vc", &d.vc),
            opt(c, "tb", &d.tb),
            opt(c, "tm", &d.tm),
            opt(c, "dipole", &d.dipole),
            opt(c, "hf_ig_298", &d.hf_ig_298),
            opt(c, "hf_ig_298_hysys", &d.hf_ig_298_hysys),
            opt(c, "gf_ig_298", &d.gf_ig_298),
            opt(c, "s_ig_298", &d.s_ig_298),
            opt(c, "s_ig_datum_hysys", &d.s_ig_datum_hysys),
            opt(c, "std_liquid_density", &d.std_liquid_density),
            opt(c, "costald_vstar", &d.costald_vstar),
            opt(c, "costald_omega", &d.costald_omega),
            opt(c, "z_ra", &d.z_ra),
            opt(c, "chung_kappa", &d.chung_kappa),
            parachor_code(l, &d.name),
            cp_code(&d.cp_ig),
            d.cp_ig.as_ref().and_then(|c| c.strict_range).unwrap_or(false),
            vp_code(&d.vapour_pressure),
            cpa_code(&d.cpa),
        );
    }
    s.push_str("];\n");
    s
}
