//! A characterised reservoir fluid (task M5A-3, D150, D152): defined database compounds plus Pedersen
//! pseudo-components, as one `ComponentSet` and composition; the mixed and weaved blends of [PCS24] section 5.5.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The pseudo-components' Tc, Pc and omega are [PCS24] Eqs. 5.1-5.5 (single SCNs) or their weight means Eqs.
//! 5.29-5.31 (lumps). The other properties a calculation needs come from [`crate::characterise`] with the
//! pseudo-component's molar mass and specific gravity: Tb from the molar-mass solve, Vc (Riazi-Daubert 1980),
//! cp_ig (Kesler-Lee 1976) and the parachor (Eq. 10.85). Heat of formation and 298.15 K entropy are zero by
//! convention (D150 Q-A17), source `convention-pseudo-zero`.

use crate::plus_fraction::{
    PlusFractionError, PlusSplit, Pseudo, SplitSpec, lump_equal_weight, mix_scns, pedersen_pseudos, split_plus_fraction,
};
use crate::{
    Characterisation, ComponentError, ComponentSet, Compound, Database, Grade, HypotheticalError, HypotheticalSpec,
    PR78_SWITCH, PedersenError, PedersenSet, PseudoMethod, Sourced, characterise, omega_pr78_backsolved,
};

/// SG 60 F / 60 F of a pseudo-component = rho(15 C) / this (kg/m3): the density in g/cm3, as [PCS24] uses it
/// (p. 149 under Eq. 5.55, p. 224 under Eq. 8.10; D152 Q-B12). Within about 0.03 % of the true SG(60/60): the oil's
/// expansion from 15 C to 15.56 C offsets most of the water's 999.016 kg/m3 at 60 F, where rho15 / 999.016 would be
/// 0.06 % high.
pub const SG_DIVISOR: f64 = 1000.0;
/// Twu (1984) fitted Tb up to 1778 R = 987.8 K (p. 137, abstract): Tb and Vc above it are labelled extrapolated
/// (D152 Q-B11).
pub const TWU_TB_MAX: f64 = 987.8;
/// Method id of a Twu 1984 Tb or Vc above [`TWU_TB_MAX`].
pub const TWU_EXTRAPOLATED: &str = "twu-1984-extrapolated";
/// Method id of a PR78 acentric factor back-solved so the PR78 m equals Eq. 5.3's (D152 Q-B10).
pub const PR78_BACKSOLVED: &str = "pedersen-2024-eq-5.3-pr78-backsolved";
/// Source id of the zero heat of formation and entropy of pseudo-components (D150 Q-A17).
pub const CONVENTION_PSEUDO_ZERO: &str = "convention-pseudo-zero";
/// Source id of a pseudo-component's carbon number (D152 Q-B7).
pub const CARBON_NUMBER_SOURCE: &str = "pedersen-2024-characterisation";

/// One reservoir fluid to characterise.
#[derive(Debug, Clone, PartialEq)]
pub struct FluidSpec {
    /// Short label, used in the names of weaved pseudo-components.
    pub name: String,
    /// Database compounds (name, alias or CAS) and their amounts, on the basis of the split's amounts.
    pub defined: Vec<(String, f64)>,
    pub split: SplitSpec,
}

/// Why a fluid could not be characterised.
#[derive(Debug, Clone, PartialEq)]
pub enum FluidError {
    PlusFraction(PlusFractionError),
    Pedersen { name: String, error: PedersenError },
    Component(ComponentError),
    Hypothetical(HypotheticalError),
    Invalid { what: String, value: f64 },
}

impl core::fmt::Display for FluidError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::PlusFraction(e) => write!(f, "{e}"),
            Self::Pedersen { name, error } => write!(f, "{name}: Pedersen correlations: {error:?}"),
            Self::Component(e) => write!(f, "{e}"),
            Self::Hypothetical(e) => write!(f, "{e}"),
            Self::Invalid { what, value } => write!(f, "invalid {what}: {value}"),
        }
    }
}

impl std::error::Error for FluidError {}

impl From<PlusFractionError> for FluidError {
    fn from(e: PlusFractionError) -> Self {
        Self::PlusFraction(e)
    }
}

impl From<ComponentError> for FluidError {
    fn from(e: ComponentError) -> Self {
        Self::Component(e)
    }
}

/// The characterised fluid: compounds, mole fractions (summing to one), and for each pseudo-component (the
/// compounds from `n_defined` on) its fractions, density at 15 C and source fluid.
#[derive(Debug, Clone, PartialEq)]
pub struct CharacterisedFluid {
    pub set: ComponentSet,
    pub z: Vec<f64>,
    pub n_defined: usize,
    pub pseudos: Vec<Pseudo>,
    /// Index into the input fluids for weaved pseudo-components; `None` for mixed or single-fluid ones.
    pub pseudo_fluid: Vec<Option<usize>>,
    /// The EOS the Pedersen properties belong to.
    pub eos: PedersenSet,
    /// One per input fluid.
    pub splits: Vec<PlusSplit>,
    /// Method ids of the result.
    pub methods: Vec<String>,
    pub warnings: Vec<String>,
    /// The pseudo-components' acentric factors are back-solved for PR78 ([`CharacterisedFluid::for_pr78`]).
    pub pr78: bool,
}

impl CharacterisedFluid {
    /// The same fluid for PR78 (D152 Q-B10 (a)): the Pedersen PR set defines m by Eq. 5.3 and omega through the
    /// PR76 m(omega) (Eq. 5.5); PR78 takes another m(omega) above 0.49 (Eq. 4.42), so each pseudo-component's omega
    /// is back-solved through it and the EOS m stays Eq. 5.3's. This back-solved omega is the omega the rest of the
    /// engine sees under PR78 (correlations, reports); it differs from the PR omega of the same fluid above 0.49.
    /// Refused for a fluid characterised with the SRK set, and for a pseudo-component whose m falls in the PR78 jump
    /// at omega 0.49 (no PR78 omega gives it).
    pub fn for_pr78(&self) -> Result<Self, FluidError> {
        if self.eos != PedersenSet::PengRobinson {
            return Err(FluidError::Invalid {
                what: "PR78: the fluid was characterised with the SRK coefficient set (PR78 takes the PR set)".into(),
                value: 0.0,
            });
        }
        if self.pr78 {
            return Ok(self.clone());
        }
        let names: Vec<&str> = self.set.iter().take(self.n_defined).map(|c| c.name.as_ref()).collect();
        let mut set = if names.is_empty() {
            ComponentSet::empty()
        } else {
            ComponentSet::from_names(Database::builtin(), &names)?
        };
        let mut pseudos = self.pseudos.clone();
        for (k, p) in pseudos.iter_mut().enumerate() {
            let name = self
                .set
                .get(self.n_defined + k)
                .map(|c| c.name.to_string())
                .unwrap_or_else(|| p.name());
            let w = omega_pr78_backsolved(p.omega).ok_or_else(|| FluidError::Invalid {
                what: format!(
                    "{name}: PR78 omega: the Eq. 5.3 m lies in the PR78 jump at omega 0.49 (Pedersen et al. 2024 \
                     p. 108), no PR78 omega gives it (PR omega)"
                ),
                value: p.omega,
            })?;
            let moved = p.omega > PR78_SWITCH;
            p.omega = w;
            let mut c = pseudo_compound(p, name, k as u32)?;
            if moved {
                c.omega.source = PR78_BACKSOLVED;
                c.omega.note = "back-solved through the PR78 m(omega) so the EOS m equals Pedersen et al. 2024 \
                                Eq. 5.3 (D152 Q-B10)";
            }
            set.push_hypothetical(c)?;
        }
        let mut f = self.clone();
        f.set = set;
        f.pseudos = pseudos;
        f.pr78 = true;
        f.methods.push(
            "PR78: pseudo-component omega above 0.49 back-solved through the PR78 m(omega) (Eq. 4.42) so the EOS m \
             equals Eq. 5.3 (D152 Q-B10)"
                .into(),
        );
        Ok(f)
    }
}

/// The ordered defined compounds of a fluid and its single-SCN pseudo-components, every amount as a mole fraction
/// of the fluid.
struct Scned {
    defined: Vec<(&'static Compound, f64)>,
    scns: Vec<Pseudo>,
    split: PlusSplit,
}

fn positive(what: &str, v: f64) -> Result<(), FluidError> {
    if v.is_finite() && v > 0.0 {
        Ok(())
    } else {
        Err(FluidError::Invalid {
            what: what.to_owned(),
            value: v,
        })
    }
}

fn to_scns(spec: &FluidSpec, eos: PedersenSet) -> Result<Scned, FluidError> {
    let db = Database::builtin();
    let mut defined = Vec::with_capacity(spec.defined.len());
    for (name, a) in &spec.defined {
        let c = db
            .find(name)
            .ok_or_else(|| ComponentError::Unknown { name: name.clone() })?;
        if defined.iter().any(|(d, _): &(&Compound, f64)| d.id == c.id) {
            return Err(ComponentError::Duplicate { name: name.clone() }.into());
        }
        if !(a.is_finite() && *a >= 0.0) {
            return Err(FluidError::Invalid {
                what: format!("amount of {name}"),
                value: *a,
            });
        }
        defined.push((c, *a));
    }
    let split = split_plus_fraction(&spec.split)?;
    let mut scns = pedersen_pseudos(&split, eos).map_err(|error| FluidError::Pedersen {
        name: spec.name.clone(),
        error,
    })?;
    let amounts: Vec<f64> = defined
        .iter()
        .map(|d| d.1)
        .chain(scns.iter().map(|s| s.amount))
        .collect();
    let total = fs_numerics::sum(&amounts);
    positive(&format!("total amount of fluid '{}'", spec.name), total)?;
    for d in &mut defined {
        d.1 /= total;
    }
    for s in &mut scns {
        s.amount /= total;
    }
    Ok(Scned { defined, scns, split })
}

/// Lump single-SCN pseudo-components when a group count is given; `None` keeps every SCN (D150 Q-A14).
fn maybe_lump(scns: &[Pseudo], groups: Option<usize>, warnings: &mut Vec<String>) -> Result<Vec<Pseudo>, FluidError> {
    match groups {
        None => Ok(scns.to_vec()),
        Some(g) => {
            let l = lump_equal_weight(scns, g)?;
            if l.len() < g {
                warnings.push(format!(
                    "{g} lumped groups were asked for; {} formed, because a single carbon number fraction holds more than 1/{g} of the C7+ weight (groups are cut between carbon numbers)",
                    l.len()
                ));
            }
            Ok(l)
        }
    }
}

/// One pseudo-component as a compound.
fn pseudo_compound(p: &Pseudo, name: String, index: u32) -> Result<Compound, FluidError> {
    let spec = HypotheticalSpec {
        name,
        nbp: None,
        molar_mass: Some(p.molar_mass),
        sg: Some(p.rho15 / SG_DIVISOR),
        tc: Some(p.tc),
        pc: Some(p.pc),
        omega: Some(p.omega),
    };
    // D152 Q-B11 (a): Twu 1984 Tb (from M and SG) and Vc; Tc, Pc and omega stay Pedersen's. Kesler-Lee gives Tb
    // above the Pedersen Tc from C69 up for the Table 5.11 gas.
    let how = Characterisation {
        critical: PseudoMethod::Twu,
        ..Characterisation::default()
    };
    let mut c = characterise(&spec, how, index)
        .map_err(FluidError::Hypothetical)?
        .compound;
    if c.tb.as_ref().is_some_and(|tb| tb.value > TWU_TB_MAX) {
        let note = "Twu 1984 above its data (Tb to 1778 R = 987.8 K, Twu 1984 p. 137): extrapolated (D152 Q-B11)";
        for v in [&mut c.tb, &mut c.vc].into_iter().flatten() {
            v.source = TWU_EXTRAPOLATED;
            v.note = note;
            v.grade = Grade::Estimated;
        }
    }
    pseudo_conventions(
        &mut c,
        Sourced {
            value: p.carbon_number,
            source: CARBON_NUMBER_SOURCE,
            note: "the SCN, or a lump's mole-mean carbon number rounded: the hydrocarbon k_ij family (D152 Q-B6)",
            grade: Grade::Estimated,
        },
    );
    Ok(c)
}

/// The pseudo-component conventions shared by every characterisation route (Pedersen split here, assay cuts in
/// D154): zero heat of formation and 298.15 K entropy (D150 Q-A17), and the carbon number that places the
/// pseudo-component in the hydrocarbon k_ij family (D152 Q-B6). `carbon_number` is the route's own, with its own
/// source and note (an SCN, a lump's mole-mean, an assay cut's Tb-equivalent n-paraffin); its value is rounded.
pub fn pseudo_conventions(c: &mut Compound, carbon_number: Sourced<f64>) {
    let zero = Sourced {
        value: 0.0,
        source: CONVENTION_PSEUDO_ZERO,
        note: "pseudo-component: zero by convention (D150 Q-A17); valid for separations, refused for reactions",
        grade: Grade::Estimated,
    };
    c.hf_ig_298 = Some(zero);
    c.s_ig_298 = Some(zero);
    c.carbon_number = Some(Sourced {
        value: carbon_number.value.round(),
        ..carbon_number
    });
}

fn assemble(
    defined: Vec<(&'static Compound, f64)>,
    pseudos: Vec<(Pseudo, String, Option<usize>)>,
    eos: PedersenSet,
    splits: Vec<PlusSplit>,
    mut methods: Vec<String>,
    mut warnings: Vec<String>,
) -> Result<CharacterisedFluid, FluidError> {
    let names: Vec<&str> = defined.iter().map(|d| d.0.name.as_ref()).collect();
    let mut set = if names.is_empty() {
        ComponentSet::empty()
    } else {
        ComponentSet::from_names(Database::builtin(), &names)?
    };
    let mut z: Vec<f64> = defined.iter().map(|d| d.1).collect();
    for (k, (p, name, _)) in pseudos.iter().enumerate() {
        set.push_hypothetical(pseudo_compound(p, name.clone(), k as u32)?)?;
        z.push(p.amount);
    }
    let total = fs_numerics::sum(&z);
    positive("total amount", total)?;
    for v in &mut z {
        *v /= total;
    }
    let extrapolated: Vec<&str> = set
        .iter()
        .skip(defined.len())
        .filter(|c| c.tb.as_ref().is_some_and(|t| t.source == TWU_EXTRAPOLATED))
        .map(|c| c.name.as_ref())
        .collect();
    if let (Some(first), Some(last)) = (extrapolated.first(), extrapolated.last()) {
        warnings.push(format!(
            "{first} to {last}: Tb and Vc by Twu 1984 above its data (Tb 987.8 K, Twu 1984 p. 137), extrapolated; Tc, Pc and omega are Pedersen's"
        ));
    }
    methods.push(format!(
        "pseudo-components: Tc, Pc, omega {}; Tb (from M and SG) and Vc Twu 1984, cp_ig Kesler-Lee 1976, parachor Pedersen et al. 2024 Eq. 10.85, SG = rho(15 C) / {SG_DIVISOR} kg/m3 (Pedersen et al. 2024 pp. 149, 224); Hf and S at 298.15 K zero ({CONVENTION_PSEUDO_ZERO})",
        eos.method_id()
    ));
    let n_defined = defined.len();
    Ok(CharacterisedFluid {
        set,
        z,
        n_defined,
        pseudo_fluid: pseudos.iter().map(|p| p.2).collect(),
        pseudos: pseudos.into_iter().map(|p| p.0).collect(),
        eos,
        splits,
        methods,
        warnings,
        pr78: false,
    })
}

fn split_methods(spec: &SplitSpec) -> String {
    format!(
        "split Pedersen et al. 2024 Eqs. 5.10-5.12, 5.20-5.21 to C{}; SCN molar mass {}",
        spec.c_max,
        spec.molar_mass.method_id()
    )
}

/// Molar mass of a C7+ plus fraction, g/mol, above which ending the split at C80 instead of C200 lowers the
/// heavy-oil viscosity of the live oil by more than a factor of 2 at 300 K (D162: 413 to 425 with the light ends of
/// the eight oils of Lindeloff et al. 2004 in the 2024 form, 431 to 457 in the 2004 form). Not defined for a plus fraction that starts later.
const C80_TRUNCATION_M_PLUS: f64 = 413.0;

fn truncation_warning(spec: &SplitSpec) -> Option<String> {
    (spec.plus.carbon_number == 7
        && spec.c_max <= crate::plus_fraction::C_MAX_DEFAULT
        && spec.plus.molar_mass > C80_TRUNCATION_M_PLUS)
        .then(|| {
            format!(
                "C7+ molar mass {} is above {C80_TRUNCATION_M_PLUS}: ending the split at C{} leaves out heavy ends, \
                 and the heavy-oil viscosity can come out low by more than a factor of 2 (D162)",
                spec.plus.molar_mass, spec.c_max
            )
        })
}

/// Characterise one fluid; lump the C7+ into `groups` pseudo-components when given (Eqs. 5.29-5.31).
pub fn characterise_fluid(
    spec: &FluidSpec,
    eos: PedersenSet,
    groups: Option<usize>,
) -> Result<CharacterisedFluid, FluidError> {
    let s = to_scns(spec, eos)?;
    let mut warnings: Vec<String> = truncation_warning(&spec.split).into_iter().collect();
    let lumps = maybe_lump(&s.scns, groups, &mut warnings)?;
    let pseudos = lumps.into_iter().map(|p| (p, p.name(), None)).collect();
    let mut methods = vec![split_methods(&spec.split)];
    if let Some(g) = groups {
        methods.push(format!("lumping: {g} equal-weight groups, Eqs. 5.29-5.31"));
    }
    assemble(s.defined, pseudos, eos, vec![s.split], methods, warnings)
}

fn check_blend(fluids: &[(f64, FluidSpec)]) -> Result<f64, FluidError> {
    if fluids.is_empty() {
        return Err(FluidError::Invalid {
            what: "number of fluids".into(),
            value: 0.0,
        });
    }
    let fr: Vec<f64> = fluids.iter().map(|f| f.0).collect();
    for (f, s) in fluids {
        if !(f.is_finite() && *f >= 0.0) {
            return Err(FluidError::Invalid {
                what: format!("molar fraction of fluid '{}'", s.name),
                value: *f,
            });
        }
    }
    let total = fs_numerics::sum(&fr);
    positive("sum of fluid fractions", total)?;
    Ok(total)
}

/// Defined compounds of several fluids, merged by database identity in order of first appearance, amounts
/// weighted by the fluid fractions.
fn merge_defined(parts: &[(f64, &Scned)]) -> Vec<(&'static Compound, f64)> {
    let mut out: Vec<(&'static Compound, f64)> = Vec::new();
    for (f, s) in parts {
        for (c, a) in &s.defined {
            match out.iter_mut().find(|o| o.0.id == c.id) {
                Some(o) => o.1 += f * a,
                None => out.push((c, f * a)),
            }
        }
    }
    out
}

/// Mix fluids SCN by SCN (Eqs. 5.41-5.43), then lump once (D150 Q-A15 (a), "recommended", [PCS24] p. 145).
pub fn mix_fluids(
    fluids: &[(f64, FluidSpec)],
    eos: PedersenSet,
    groups: Option<usize>,
) -> Result<CharacterisedFluid, FluidError> {
    let total = check_blend(fluids)?;
    let scned: Vec<Scned> = fluids.iter().map(|(_, s)| to_scns(s, eos)).collect::<Result<_, _>>()?;
    let parts: Vec<(f64, &Scned)> = fluids.iter().zip(&scned).map(|((f, _), s)| (f / total, s)).collect();
    let defined = merge_defined(&parts);
    let blend: Vec<(f64, &[Pseudo])> = parts.iter().map(|(f, s)| (*f, s.scns.as_slice())).collect();
    let mut mixed = mix_scns(&blend)?;
    // mix_scns normalises by the fluid fractions, which already sum to one; amounts stay fractions of the blend.
    for m in &mut mixed {
        positive("mixed amount", m.amount)?;
    }
    let mut warnings: Vec<String> = fluids
        .iter()
        .filter_map(|(_, s)| truncation_warning(&s.split))
        .collect();
    let lumps = maybe_lump(&mixed, groups, &mut warnings)?;
    let pseudos = lumps.into_iter().map(|p| (p, p.name(), None)).collect();
    let mut methods: Vec<String> = fluids.iter().map(|(_, s)| split_methods(&s.split)).collect();
    methods.push("mixing: Pedersen et al. 2024 Eqs. 5.41-5.43, SCN by SCN, before lumping".into());
    if let Some(g) = groups {
        methods.push(format!("lumping: {g} equal-weight groups, Eqs. 5.29-5.31"));
    }
    assemble(
        defined,
        pseudos,
        eos,
        scned.into_iter().map(|s| s.split).collect(),
        methods,
        warnings,
    )
}

/// Weave fluids ([PCS24] p. 144, Table 5.12): each fluid characterised and lumped on its own; its
/// pseudo-components kept, named `<SCN range> [<fluid>]`; defined compounds averaged by the fluid fractions.
pub fn weave_fluids(
    fluids: &[(f64, FluidSpec)],
    eos: PedersenSet,
    groups: Option<usize>,
) -> Result<CharacterisedFluid, FluidError> {
    let total = check_blend(fluids)?;
    let scned: Vec<Scned> = fluids.iter().map(|(_, s)| to_scns(s, eos)).collect::<Result<_, _>>()?;
    let parts: Vec<(f64, &Scned)> = fluids.iter().zip(&scned).map(|((f, _), s)| (f / total, s)).collect();
    let defined = merge_defined(&parts);
    let mut warnings: Vec<String> = fluids
        .iter()
        .filter_map(|(_, s)| truncation_warning(&s.split))
        .collect();
    let mut pseudos = Vec::new();
    for (k, ((f, s), (_, spec))) in parts.iter().zip(fluids).enumerate() {
        for mut p in maybe_lump(&s.scns, groups, &mut warnings)? {
            p.amount *= f;
            if p.amount > 0.0 {
                pseudos.push((p, format!("{} [{}]", p.name(), spec.name), Some(k)));
            }
        }
    }
    let mut methods: Vec<String> = fluids.iter().map(|(_, s)| split_methods(&s.split)).collect();
    methods.push("weave: each fluid's pseudo-components kept (Pedersen et al. 2024 p. 144)".into());
    if let Some(g) = groups {
        methods.push(format!("lumping: {g} equal-weight groups per fluid, Eqs. 5.29-5.31"));
    }
    assemble(
        defined,
        pseudos,
        eos,
        scned.into_iter().map(|s| s.split).collect(),
        methods,
        warnings,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plus_fraction::{C_MAX_DEFAULT, PlusSpec, ScnMolarMass};

    fn oil(n: u32, m: f64, c_max: u32) -> SplitSpec {
        SplitSpec {
            scns: vec![],
            plus: PlusSpec {
                carbon_number: n,
                amount: 1.0,
                molar_mass: m,
                rho15: 1000.0,
            },
            c_max,
            molar_mass: ScnMolarMass::default(),
            generalized_density: None,
        }
    }

    /// D162: a heavy C7+ split to C80 warns; a lighter one, a longer split and a later plus fraction do not.
    #[test]
    fn truncation_is_warned_for_heavy_c7_plus() {
        let w = truncation_warning(&oil(7, 530.2, C_MAX_DEFAULT)).unwrap_or_default();
        assert!(w.contains("C7+ molar mass 530.2 is above 413"), "{w}");
        assert!(truncation_warning(&oil(7, 382.0, C_MAX_DEFAULT)).is_none());
        assert!(truncation_warning(&oil(7, 530.2, 200)).is_none());
        assert!(truncation_warning(&oil(20, 530.2, C_MAX_DEFAULT)).is_none());
        // The warning reaches the characterised fluid.
        let spec = FluidSpec {
            name: "oil".into(),
            defined: vec![],
            split: oil(7, 530.2, C_MAX_DEFAULT),
        };
        let f = characterise_fluid(&spec, PedersenSet::Srk, Some(3)).map(|f| f.warnings);
        assert!(f.is_ok_and(|w| w.iter().any(|t| t.contains("above 413"))));
    }
}
