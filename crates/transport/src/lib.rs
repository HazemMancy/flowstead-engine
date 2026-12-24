//! Transport properties: viscosity, thermal conductivity, surface tension.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md section 4.6, docs/THERMO-DESIGN.md section 12A; rulings D141, scaffold D142.
//! The method selection and the dispatch (M5-0b, D142); the methods: M5-1 vapour viscosity (D143), M5-2 liquid
//! viscosity (D144), M5-3 thermal conductivity (D146), M5-4 surface tension and water (D145).

pub mod cut_viscosity;
mod dense;
pub mod gas_viscosity;
pub mod liquid_viscosity;
pub mod rice_teja;
pub mod solution_viscosity;
pub mod solvents;
pub mod surface_tension;
pub mod thermal_conductivity;
pub mod water_iapws;
pub mod water_interface;

/// Vapour viscosity method (D141 Q2). Default Chung 1988.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum VapourViscosity {
    #[default]
    Chung,
    LeeGonzalezEakin,
}

/// Liquid viscosity method (D141 Q3). Default Pedersen corresponding states, with the heavy-oil correlation for
/// characterised petroleum phases in its default form ([`liquid_viscosity::HeavyOilForm`]) or in a named one (D162).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LiquidViscosity {
    #[default]
    PedersenCs,
    PedersenCsTwu1985,
    PedersenCsPedersen2024,
    PedersenCsLindeloff2004,
    Lbc,
}

/// Vapour thermal conductivity method: Chung 1988 fed the engine's phase density is the default (D148 Q-D1);
/// Pedersen corresponding states (methane's lightest BWR root, D146) is chosen explicitly.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Conductivity {
    #[default]
    Chung,
    PedersenCs,
}

/// Hydrocarbon-liquid thermal conductivity method (D146 C13): the default is Rice-Teja 1981 over the D148 reference
/// library, which refuses with its reason and has no fallback (D148 stage 2); Chung 1988 and Pedersen corresponding
/// states (methane's densest BWR root) are chosen explicitly.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LiquidConductivity {
    #[default]
    RiceTeja,
    Chung,
    PedersenCs,
}

/// Surface tension method (D141): Macleod-Sugden with Weinaug-Katz mixing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SurfaceTension {
    #[default]
    MacleodSugden,
}

/// Method selection. Water is by the IAPWS releases always (THERMO-DESIGN 12A.6); the density input is the reported
/// phase density (D141 Q4); neither is an option.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct TransportConfig {
    pub vapour_viscosity: VapourViscosity,
    pub liquid_viscosity: LiquidViscosity,
    pub thermal_conductivity: Conductivity,
    pub liquid_thermal_conductivity: LiquidConductivity,
    pub surface_tension: SurfaceTension,
}

/// Which kind of phase a single-phase property is asked of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhaseKind {
    Vapour,
    Liquid,
}

/// The method is selected but not built yet. `text` names the method and the task that builds it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NotBuilt {
    pub method: &'static str,
    pub task: &'static str,
}

impl NotBuilt {
    /// Reason text for the contract.
    pub fn text(&self) -> String {
        format!("{}: not built; arrives with task {}", self.method, self.task)
    }
}

/// Component data a transport method may need, in SI (taken from `fs_components::Compound`). Missing values stay
/// `None`; each method decides whether it refuses, warns or needs none (D141 Q9).
#[derive(Debug, Clone, PartialEq)]
pub struct TransportComponent {
    pub name: String,
    pub cas: String,
    pub family: fs_components::Family,
    /// A pseudo-component (petroleum fraction, M1-10).
    pub hypothetical: bool,
    /// kg/mol.
    pub molar_mass: f64,
    /// K, Pa.
    pub tc: f64,
    pub pc: f64,
    pub omega: f64,
    /// m3/mol.
    pub vc: Option<f64>,
    /// C m.
    pub dipole: Option<f64>,
    /// Chung association factor kappa (D141 Q9).
    pub chung_kappa: Option<f64>,
    /// Parachor, (mN/m)^(1/4) cm3/mol (D145).
    pub parachor: Option<f64>,
    /// Ideal-gas heat capacity (Chung conductivity, D146 Q3) and whether it is refused outside its range (D86).
    pub cp_ig: Option<fs_components::CpIdealGas>,
    /// Normal boiling point, K, and SG 60 F / 60 F of a pseudo-component (its Watson K, D162).
    pub tb: Option<f64>,
    pub sg: Option<f64>,
    pub cp_ig_strict: bool,
    /// Correction of a pseudo-component's viscosity from measured ones (D176, [`cut_viscosity::tuning`]); empty: none.
    pub viscosity_correction: cut_viscosity::tuning::Correction,
}

impl TransportComponent {
    pub fn from_compound(c: &fs_components::Compound) -> Self {
        Self {
            name: c.name.to_string(),
            cas: c.cas.to_string(),
            family: c.family,
            hypothetical: c.origin == fs_components::Origin::Hypothetical,
            molar_mass: c.molar_mass.value,
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            vc: c.vc.map(|v| v.value),
            dipole: c.dipole.map(|v| v.value),
            chung_kappa: c.chung_kappa.map(|v| v.value),
            parachor: c.parachor.map(|v| v.value),
            cp_ig: c.cp_ig.map(|v| v.value),
            tb: c.tb.map(|v| v.value),
            sg: c
                .std_liquid_density
                .filter(|_| c.origin == fs_components::Origin::Hypothetical)
                .map(|v| v.value / fs_components::fluid::SG_DIVISOR),
            cp_ig_strict: c.cp_ig_strict,
            viscosity_correction: Vec::new(),
        }
    }
}

/// One phase at its state: what a viscosity method takes (12A.1). The density is the reported phase density
/// (D141 Q4: COSTALD liquid by default, EOS vapour).
#[derive(Debug, Clone, Copy)]
pub struct PhaseState<'a> {
    /// K, Pa.
    pub t: f64,
    pub p: f64,
    /// Mole fractions, in the order of `components`.
    pub x: &'a [f64],
    pub components: &'a [TransportComponent],
    /// Reported phase density, kg/m3, and the phase molar mass, kg/mol.
    pub density: f64,
    pub molar_mass: f64,
}

impl PhaseState<'_> {
    /// Molar density, mol/m3, from the reported density.
    pub fn molar_density(&self) -> f64 {
        self.density / self.molar_mass
    }

    /// SG 60 F / 60 F and Watson K (MeABP, D152 Q-B13) of the pseudo-components of the phase together; `None` when it
    /// has none or one lacks its boiling point or SG.
    pub fn pseudo_gravity_and_watson_k(&self) -> Option<(f64, f64)> {
        use fs_components::assay::bulk::{BulkPart, bulk_watson_k};
        let (mut parts, mut kg, mut volume) = (Vec::new(), 0.0, 0.0);
        for (x, c) in self.x.iter().zip(self.components) {
            if !c.hypothetical || *x <= 0.0 {
                continue;
            }
            let m = x * c.molar_mass;
            let v = m / c.sg?;
            parts.push(BulkPart {
                tb: c.tb?,
                moles: *x,
                volume: v,
            });
            kg += m;
            volume += v;
        }
        if parts.is_empty() {
            return None;
        }
        let sg = kg / volume;
        bulk_watson_k(&parts, sg).map(|k| (sg, k))
    }
}

/// A computed transport value with its warnings (outside a validity range, a defaulted datum; D141 Q9, Q10).
#[derive(Debug, Clone, PartialEq)]
pub struct Transported {
    pub value: f64,
    pub warnings: Vec<String>,
    /// What is known of the method inside its class (its measured accuracy, say): information, not a warning (D166).
    pub info: Vec<String>,
}

/// Why a transport value is not given.
#[derive(Debug, Clone, PartialEq)]
pub enum TransportError {
    NotBuilt(NotBuilt),
    /// No default method is decided yet and none was chosen (the text says which task decides it).
    Pending(&'static str),
    /// A compound lacks a datum the method needs (never a silent zero, 12A.1).
    MissingData {
        method: &'static str,
        compound: String,
        item: &'static str,
    },
    /// The state is outside what the method can evaluate at all (not a range warning).
    Refused(String),
    /// The method returned a value that is not finite and positive (D156 Q-H3): never reported as a number.
    NotFinite(String),
}

impl TransportError {
    /// Reason text for the contract.
    pub fn text(&self) -> String {
        match self {
            Self::NotBuilt(nb) => nb.text(),
            Self::Pending(t) => (*t).to_string(),
            Self::MissingData { method, compound, item } => format!("{method}: {compound} has no {item}"),
            Self::Refused(t) | Self::NotFinite(t) => t.clone(),
        }
    }
}

impl From<NotBuilt> for TransportError {
    fn from(nb: NotBuilt) -> Self {
        Self::NotBuilt(nb)
    }
}

/// Viscosity, Pa s, of one phase by the selected method. M5-1 owns the vapour arms, M5-2 the liquid arms.
pub fn viscosity(cfg: &TransportConfig, kind: PhaseKind, state: &PhaseState) -> Result<Transported, TransportError> {
    positive("viscosity", viscosity_raw(cfg, kind, state))
}

/// A computed transport value must be finite and positive, or it is not reported (D156 Q-H3).
fn positive(what: &str, r: Result<Transported, TransportError>) -> Result<Transported, TransportError> {
    guarded(what, r, false)
}

/// The non-finite guard (D156 Q-H3): a value that is not finite, or not positive (zero allowed with `zero_ok`: surface
/// tension of equal phases is 0 with a warning), is `NotFinite`.
fn guarded(what: &str, r: Result<Transported, TransportError>, zero_ok: bool) -> Result<Transported, TransportError> {
    match r {
        Ok(v) if zero_ok && v.value.to_bits() == 0.0_f64.to_bits() => Ok(v),
        Ok(v) if !(v.value.is_finite() && v.value > 0.0) => Err(TransportError::NotFinite(format!(
            "{what}: the method gave {:e}, not a finite positive value",
            v.value
        ))),
        r => r,
    }
}

fn viscosity_raw(cfg: &TransportConfig, kind: PhaseKind, state: &PhaseState) -> Result<Transported, TransportError> {
    match kind {
        // M5-1 (D143).
        PhaseKind::Vapour => match cfg.vapour_viscosity {
            VapourViscosity::Chung => gas_viscosity::chung_phase(state),
            VapourViscosity::LeeGonzalezEakin => gas_viscosity::lge_phase(state),
        },
        // M5-2 (D144).
        PhaseKind::Liquid => liquid_viscosity::dispatch(cfg.liquid_viscosity, state),
    }
}

/// Thermal conductivity, W/(m K), of one vapour or hydrocarbon-liquid phase by the selected method (task M5-3,
/// D146): Chung 1988 (fed the reported phase density, D146 Q6) or Pedersen corresponding states (methane's lightest
/// BWR root for a vapour, its densest for a liquid; D146 step 2b Q3), or, for a liquid, Rice-Teja (D148 stage 2). The
/// vapour default is Chung (D148 Q-D1), the liquid default Rice-Teja (D148 stage 2). Water and aqueous phases use IAPWS 2011 (12A.6; D146), not this function.
pub fn thermal_conductivity(
    cfg: &TransportConfig,
    kind: PhaseKind,
    state: &PhaseState,
) -> Result<Transported, TransportError> {
    positive("thermal conductivity", conductivity_raw(cfg, kind, state))
}

fn conductivity_raw(cfg: &TransportConfig, kind: PhaseKind, state: &PhaseState) -> Result<Transported, TransportError> {
    use liquid_viscosity::methane::Root;
    match kind {
        PhaseKind::Vapour => match cfg.thermal_conductivity {
            Conductivity::Chung => thermal_conductivity::chung_phase(state),
            Conductivity::PedersenCs => thermal_conductivity::pedersen_phase(state, Root::Lightest),
        },
        PhaseKind::Liquid => match cfg.liquid_thermal_conductivity {
            LiquidConductivity::PedersenCs => thermal_conductivity::pedersen_phase(state, Root::Densest),
            LiquidConductivity::Chung => thermal_conductivity::chung_phase(state),
            LiquidConductivity::RiceTeja => dense::rice_teja_without_traces(state),
        },
    }
}

pub use dense::{thermal_conductivity_by_density, viscosity_by_density};

/// Why a liquid with no vapour phase has no surface tension (D142 Q-B; D145 Q3c).
pub const NO_VAPOUR: &str =
    "surface tension is reported against the lighter coexisting non-aqueous phase, and this stream has none";
/// Why the lighter of two non-aqueous phases with no vapour has no surface tension of its own (D145, ruling (b)).
pub const LIGHTER_SIDE: &str =
    "surface tension is reported on the denser coexisting non-aqueous phase, against this lighter one";
/// Why a middle phase of three or more non-aqueous phases with no vapour has none (D145, ruling (b)).
pub const NOT_PAIRED: &str = "with three or more non-aqueous phases and no vapour, surface tension is reported for the      densest phase against the lightest only";

/// The role of one non-aqueous fluid phase for the surface tension (D145, ruling (b); phase labels unchanged, D133).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SurfaceRole {
    /// Reported against the phase at this index of the input.
    Against(usize),
    /// The vapour, or with no vapour the lightest phase: the other side of the interface, no value of its own.
    OtherSide,
    /// No vapour and three or more phases: a middle phase, not paired ([`NOT_PAIRED`]).
    NotPaired,
    /// The only non-aqueous phase ([`NO_VAPOUR`]).
    Alone,
}

/// Which non-aqueous phase is reported against which (D145, ruling (b)). `phases`: (labelled vapour, density) of each
/// non-aqueous fluid phase. With a vapour, every other phase stands against it. Without one, the densest stands
/// against the lightest; any others are not paired. Equal densities resolve by index (the first is taken).
pub fn surface_roles(phases: &[(bool, f64)]) -> Vec<SurfaceRole> {
    if let Some(v) = phases.iter().position(|p| p.0) {
        return (0..phases.len())
            .map(|i| {
                if i == v {
                    SurfaceRole::OtherSide
                } else {
                    SurfaceRole::Against(v)
                }
            })
            .collect();
    }
    if phases.len() < 2 {
        return vec![SurfaceRole::Alone; phases.len()];
    }
    let mut densest = 0;
    let mut lightest = 0;
    for (i, p) in phases.iter().enumerate() {
        if p.1 > phases[densest].1 {
            densest = i;
        }
        if p.1 < phases[lightest].1 {
            lightest = i;
        }
    }
    (0..phases.len())
        .map(|i| {
            if i == densest {
                SurfaceRole::Against(lightest)
            } else if i == lightest {
                SurfaceRole::OtherSide
            } else {
                SurfaceRole::NotPaired
            }
        })
        .collect()
}

/// Surface tension, N/m, of a non-aqueous phase against the lighter coexisting phase, the vapour if present (task M5-4,
/// D145; [`surface_roles`]). `vapour` is `None` when there is no other side: refused with [`NO_VAPOUR`]. Water phases use [`water_iapws`] (12A.6).
pub fn surface_tension(
    cfg: &TransportConfig,
    liquid: &PhaseState,
    vapour: Option<&PhaseState>,
) -> Result<Transported, TransportError> {
    match cfg.surface_tension {
        SurfaceTension::MacleodSugden => match vapour {
            Some(v) => guarded("surface tension", surface_tension::macleod_sugden(liquid, v), true),
            None => Err(TransportError::Refused(NO_VAPOUR.into())),
        },
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_the_d141_methods() {
        let c = TransportConfig::default();
        assert_eq!(c.vapour_viscosity, VapourViscosity::Chung);
        assert_eq!(c.liquid_viscosity, LiquidViscosity::PedersenCs);
        assert_eq!(c.thermal_conductivity, Conductivity::Chung);
        assert_eq!(c.liquid_thermal_conductivity, LiquidConductivity::RiceTeja);
        assert_eq!(c.surface_tension, SurfaceTension::MacleodSugden);
    }

    fn methane() -> Vec<TransportComponent> {
        vec![TransportComponent {
            name: "methane".into(),
            cas: "74-82-8".into(),
            family: fs_components::Family::Paraffin,
            hypothetical: false,
            molar_mass: 0.016_043,
            tc: 190.56,
            pc: 4.599e6,
            omega: 0.011,
            vc: Some(9.86e-5),
            dipole: None,
            chung_kappa: None,
            parachor: Some(72.6),
            cp_ig: None,
            cp_ig_strict: false,
            viscosity_correction: Vec::new(),
            tb: None,
            sg: None,
        }]
    }

    #[test]
    fn every_method_reports_not_built() {
        let comps = methane();
        let st = PhaseState {
            t: 300.0,
            p: 1e5,
            x: &[1.0],
            components: &comps,
            density: 0.65,
            molar_mass: 0.016_043,
        };
        // M5-1: both vapour methods are built (D143); methane at 300 K, 1 bar is about 11.2 uPa s.
        for v in [VapourViscosity::Chung, VapourViscosity::LeeGonzalezEakin] {
            let c = TransportConfig {
                vapour_viscosity: v,
                ..Default::default()
            };
            let r = viscosity(&c, PhaseKind::Vapour, &st).unwrap();
            assert!((10e-6..12e-6).contains(&r.value), "{v:?}: {}", r.value);
        }
        for l in [LiquidViscosity::PedersenCs, LiquidViscosity::Lbc] {
            let c = TransportConfig {
                liquid_viscosity: l,
                ..Default::default()
            };
            // M5-2 (D144): built.
            let v = viscosity(&c, PhaseKind::Liquid, &st).unwrap().value;
            assert!(v > 0.0 && v.is_finite());
        }
        // D148: the vapour default is Chung (refused here, below); the liquid default Rice-Teja refuses methane at
        // 300 K (reduced temperature above 0.9), naming the alternatives.
        let c = TransportConfig::default();
        let e = thermal_conductivity(&c, PhaseKind::Liquid, &st).unwrap_err();
        assert!(matches!(e, TransportError::Refused(_)), "{e:?}");
        assert!(
            e.text().starts_with("Rice-Teja (D148): reduced temperature"),
            "{}",
            e.text()
        );
        assert_eq!(
            thermal_conductivity(&c, PhaseKind::Vapour, &st).unwrap_err().text(),
            "thermal conductivity (Chung): methane has no ideal-gas heat capacity"
        );
        // Chosen: methane has no ideal-gas heat capacity in this test component, so each is refused, named.
        let c = TransportConfig {
            thermal_conductivity: Conductivity::Chung,
            liquid_thermal_conductivity: LiquidConductivity::Chung,
            ..Default::default()
        };
        for k in [PhaseKind::Vapour, PhaseKind::Liquid] {
            let e = thermal_conductivity(&c, k, &st).unwrap_err();
            assert_eq!(
                e.text(),
                "thermal conductivity (Chung): methane has no ideal-gas heat capacity"
            );
        }
        let c = TransportConfig {
            thermal_conductivity: Conductivity::PedersenCs,
            liquid_thermal_conductivity: LiquidConductivity::PedersenCs,
            ..Default::default()
        };
        for k in [PhaseKind::Vapour, PhaseKind::Liquid] {
            let e = thermal_conductivity(&c, k, &st).unwrap_err();
            assert_eq!(
                e.text(),
                "thermal conductivity (Pedersen corresponding states): methane has no ideal-gas heat capacity"
            );
        }
        assert_eq!(surface_tension(&c, &st, None).unwrap_err().text(), NO_VAPOUR);
    }

    /// Ruling (b): who stands against whom. Covers a vapour with one and with two hydrocarbon liquids (each liquid
    /// against the vapour), two phases with no vapour (the denser against the lighter), three hydrocarbon phases with no
    /// vapour (only the densest, against the lightest; the middle one not paired), one phase, none.
    #[test]
    fn surface_roles_rules() {
        use SurfaceRole::*;
        assert_eq!(surface_roles(&[(false, 600.0), (true, 50.0)]), [Against(1), OtherSide]);
        assert_eq!(
            surface_roles(&[(false, 600.0), (false, 700.0), (true, 50.0)]),
            [Against(2), Against(2), OtherSide]
        );
        assert_eq!(
            surface_roles(&[(false, 160.0), (false, 580.0)]),
            [OtherSide, Against(0)]
        );
        assert_eq!(
            surface_roles(&[(false, 400.0), (false, 700.0), (false, 150.0)]),
            [NotPaired, Against(2), OtherSide]
        );
        assert_eq!(surface_roles(&[(false, 600.0)]), [Alone]);
        assert!(surface_roles(&[]).is_empty());
    }

    /// Pure methane against its own vapour: Macleod-Sugden with the database parachor 72.6, hand-computed.
    #[test]
    fn surface_tension_pure_methane() {
        let comps = methane();
        let m = 0.016_043;
        let liq = PhaseState {
            t: 120.0,
            p: 1.9e5,
            x: &[1.0],
            components: &comps,
            density: 410.0,
            molar_mass: m,
        };
        let vap = PhaseState { density: 3.2, ..liq };
        // Molar densities in mol/cm3 (mol/m3 x 1e-6); S in (mN/m)^(1/4).
        let s = 72.6 * (410.0 - 3.2) / m * 1e-6;
        let got = surface_tension(&TransportConfig::default(), &liq, Some(&vap)).unwrap();
        let hand = s * s * s * s * 1e-3;
        assert!((got.value - hand).abs() <= 1e-12 * hand);
        assert!(got.warnings.is_empty());
        // A component with no parachor is refused, named.
        let mut none = comps.clone();
        none[0].parachor = None;
        let liq2 = PhaseState {
            components: &none,
            ..liq
        };
        let e = surface_tension(
            &TransportConfig::default(),
            &liq2,
            Some(&PhaseState { density: 3.2, ..liq2 }),
        )
        .unwrap_err();
        assert!(e.text().contains("methane has no parachor"), "{}", e.text());
        // Equal phases: 0 with a warning.
        let z = surface_tension(&TransportConfig::default(), &liq, Some(&liq)).unwrap();
        assert_eq!(z.value, 0.0);
        assert_eq!(z.warnings.len(), 1);
    }
}
