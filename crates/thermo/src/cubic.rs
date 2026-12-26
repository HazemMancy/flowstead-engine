//! Cubic equations of state: Peng-Robinson (1976), Peng-Robinson 1978 and Soave-Redlich-Kwong (task M2-1).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! THERMO-DESIGN 1.1 to 1.6: parameters, alpha functions (Soave form; Peng-Robinson 1980 water alpha with its
//! switch at Tr = 0.85, discontinuity kept), van der Waals one-fluid mixing with k_ij(T) = k0 + k1 T + k2 / T,
//! the cubic in Z and root selection. Fugacity and residual properties follow in task M2-2.

use crate::ThermoError;
use crate::kij::{CAS_CO2, CAS_H2S};
use fs_components::{ComponentSet, Family};
use fs_numerics::{DenseMatrix, RootTol, brent, consts::R, cubic_real_roots, math};

const SQRT2: f64 = core::f64::consts::SQRT_2;

/// Which cubic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EosFamily {
    #[default]
    PengRobinson,
    PengRobinson78,
    Srk,
}

impl EosFamily {
    /// (d1, d2, Omega_a, Omega_b) of THERMO-DESIGN 1.1 (exact critical-point solutions, D7).
    #[allow(
        clippy::excessive_precision,
        reason = "digits as THERMO-DESIGN 1.1 prints them; they round to the same f64"
    )]
    pub fn constants(self) -> (f64, f64, f64, f64) {
        match self {
            Self::PengRobinson | Self::PengRobinson78 => (
                1.0 + SQRT2,
                1.0 - SQRT2,
                0.457_235_528_921_382_18,
                0.077_796_073_903_888_455,
            ),
            Self::Srk => (1.0, 0.0, 0.427_480_233_540_341_40, 0.086_640_349_964_957_721),
        }
    }

    /// m(omega) of THERMO-DESIGN 1.2. PR78: Eq. 4.40 (the PR76 form) for omega <= 0.49 and Eq. 4.42 above, the
    /// limit as printed by Pedersen, Christensen and Shaikh (3rd ed., 2024), section 4.4, p. 108 (owner's ruling,
    /// closes D54); at the switch Eq. 4.42 is higher by 0.00425.
    pub fn m(self, w: f64) -> f64 {
        match self {
            Self::PengRobinson => 0.37464 + 1.54226 * w - 0.26992 * w * w,
            Self::PengRobinson78 if w > PR78_OMEGA_SWITCH => {
                0.379_642 + 1.485_03 * w - 0.164_423 * w * w + 0.016_666 * w * w * w
            }
            Self::PengRobinson78 => 0.37464 + 1.54226 * w - 0.26992 * w * w,
            Self::Srk => 0.480 + 1.574 * w - 0.176 * w * w,
        }
    }

    fn is_pr(self) -> bool {
        matches!(self, Self::PengRobinson | Self::PengRobinson78)
    }
}

/// Acentric factor above which PR78 uses Pedersen et al. (2024) Eq. 4.42 (p. 108; D54, closed).
pub const PR78_OMEGA_SWITCH: f64 = 0.49;

/// Alpha function of water (THERMO-DESIGN 1.2, D22, D29, D31).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WaterAlpha {
    /// Peng and Robinson (1980): sqrt(alpha) = a + b (1 - sqrt(Tr)) below `tr_switch`, 1 + m_hi (1 - sqrt(Tr))
    /// from it; `m_hi = None` is the general m(omega) (the shipped default, D31).
    PengRobinson1980 {
        a: f64,
        b: f64,
        tr_switch: f64,
        m_hi: Option<f64>,
    },
    /// The general Soave form, as for every other compound (continuous).
    Soave,
    /// Soreide and Whitson 1992 Eq. 9 for pure water (salinity 0): sqrt(alpha) = 1 + 0.4530 (1 - Tr) +
    /// 0.0034 (Tr^-3 - 1), with Tr = T / `tc` and `tc` = 647.3 K, SW92 Table 3 (the constant inside its correlation;
    /// a_c keeps the database Tc and pc). Continuous. The option of D90 only: it underpredicts the water vapour
    /// pressure below 75 C (-7.5 % at 25 C).
    SoreideWhitson1992 { tc: f64 },
}

impl WaterAlpha {
    /// Soreide and Whitson 1992 Eq. 9 with their Table 3 water Tc, 647.3 K (D90).
    pub const SW92: Self = Self::SoreideWhitson1992 { tc: 647.3 };
    /// The default of Peng-Robinson: A = 1.0085677, B = 0.82154 (Peng and Robinson 1980, Eq. 6), switch at
    /// Tr = 0.85 as derived from our own HYSYS results (VALIDATION 8.5), general m above.
    pub const PR1980: Self = Self::PengRobinson1980 {
        a: 1.008_567_7,
        b: 0.821_54,
        tr_switch: 0.85,
        m_hi: None,
    };
    /// As Peng and Robinson (1980) state it: Eq. 6 for sqrt(Tr) < 0.85, that is Tr < 0.7225, the general form
    /// from there. An option; the default switch at Tr = 0.85 is what our HYSYS runs show (D29, D53, D54).
    pub const PR1980_PAPER: Self = Self::PengRobinson1980 {
        a: 1.008_567_7,
        b: 0.821_54,
        tr_switch: 0.7225,
        m_hi: None,
    };
    /// As HYSYS behaves, for validation cases that compare with HYSYS only (never the shipped default, D25):
    /// m_hi = 0.87865 (VALIDATION 8.5) and the switch at sqrt(Tr) = 0.922, that is Tr = 0.850084. The switch rule is
    /// inferred from HYSYS (R12b, R12c, D104): HYSYS's enthalpy of water at 20 MPa drops between 277.10 and 277.11 C
    /// (Tr 0.8500708 to 0.8500863 with its Tc 647.29901 K), and sqrt(Tr) = 0.922 falls inside; not documented by
    /// HYSYS.
    pub const PR1980_HYSYS: Self = Self::PengRobinson1980 {
        a: 1.008_567_7,
        b: 0.821_54,
        tr_switch: HYSYS_SQRT_TR_SWITCH * HYSYS_SQRT_TR_SWITCH,
        m_hi: Some(0.87865),
    };
}

/// HYSYS's water alpha switch as inferred from R12c (D104): sqrt(Tr) = 0.922. HYSYS parity only.
pub const HYSYS_SQRT_TR_SWITCH: f64 = 0.922;

/// Binary interaction parameters, k_ij(T) = k0 + k1 T + k2 / T, symmetric, zero on the diagonal. Pairs not set
/// are zero (the database table and the Chueh-Prausnitz default arrive with the k_ij data).
#[derive(Debug, Clone, PartialEq)]
pub struct KijMatrix {
    n: usize,
    /// (k0, k1, k2) per pair, row-major n x n.
    k: Vec<[f64; 3]>,
}

impl KijMatrix {
    pub fn zero(n: usize) -> Self {
        Self {
            n,
            k: vec![[0.0; 3]; n * n],
        }
    }

    /// Set the pair (i, j) and (j, i). Refuses i == j, an index out of range or a non-finite coefficient.
    pub fn set(&mut self, i: usize, j: usize, k0: f64, k1: f64, k2: f64) -> Result<(), ThermoError> {
        if i == j || i >= self.n || j >= self.n {
            return Err(ThermoError::InvalidInput {
                what: "k_ij pair index",
                value: if i >= self.n { i } else { j } as f64,
            });
        }
        for v in [k0, k1, k2] {
            if !v.is_finite() {
                return Err(ThermoError::InvalidInput {
                    what: "k_ij coefficient",
                    value: v,
                });
            }
        }
        self.k[i * self.n + j] = [k0, k1, k2];
        self.k[j * self.n + i] = [k0, k1, k2];
        Ok(())
    }

    pub fn len(&self) -> usize {
        self.n
    }

    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// (k, dk/dT) at T, the first two of [`KijMatrix::at`].
    fn value(&self, i: usize, j: usize, t: f64) -> (f64, f64) {
        let [k0, k1, k2] = self.k[i * self.n + j];
        (k0 + k1 * t + k2 / t, k1 - k2 / (t * t))
    }

    /// (k, dk/dT, d2k/dT2) at T.
    pub fn at(&self, i: usize, j: usize, t: f64) -> (f64, f64, f64) {
        let [k0, k1, k2] = self.k[i * self.n + j];
        (k0 + k1 * t + k2 / t, k1 - k2 / (t * t), 2.0 * k2 / (t * t * t))
    }
}

/// The constants one component brings to the cubic.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CubicConstants {
    pub tc: f64,
    pub pc: f64,
    pub omega: f64,
    /// Water gets the configured water alpha (Peng-Robinson only).
    pub water: bool,
}

/// Quantum-gas effective critical constants of Gunn, Chueh and Prausnitz, AIChE J. 12 (1966) 937-941, Eqs. 2 to 5
/// (restated by Chueh and Prausnitz, I&EC Fundam. 6 (1967) 492, Eqs. 18, 19): `Tc = Tc0 / (1 + 21.8 / (m T))`,
/// `Pc = Pc0 / (1 + 44.2 / (m T))`, m in g/mol, T in K; Tc0, Pc0 the classical constants of their Table 1. HYSYS's
/// "Modify Tc, Pc for H2, He" (D75, closes D66 finding 1): with the component's own acentric factor, and with Tc
/// and Pc held constant when differentiating in T, this reproduces R8's hydrogen and helium.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuantumGas {
    /// K, Pa, g/mol.
    pub tc0: f64,
    pub pc0: f64,
    pub molar_mass: f64,
}

impl QuantumGas {
    /// [GCP66] Table 1, hydrogen: Tc0 43.6 K, Pc0 20.2 atm; molar mass from the caller.
    pub fn hydrogen(molar_mass: f64) -> Self {
        Self {
            tc0: 43.6,
            pc0: 20.2 * 101_325.0,
            molar_mass,
        }
    }

    /// [GCP66] Table 1, helium-4: Tc0 10.47 K, Pc0 6.67 atm.
    pub fn helium(molar_mass: f64) -> Self {
        Self {
            tc0: 10.47,
            pc0: 6.67 * 101_325.0,
            molar_mass,
        }
    }

    /// Effective (Tc, Pc) at T, K and Pa.
    pub fn effective(&self, t: f64) -> (f64, f64) {
        let mt = self.molar_mass * t;
        (self.tc0 / (1.0 + 21.8 / mt), self.pc0 / (1.0 + 44.2 / mt))
    }
}

/// The quantum-gas constants for hydrogen (CAS 1333-74-0) and helium-4 (7440-59-7); `None` for anything else.
/// `molar_mass` in g/mol.
pub fn quantum_gas(cas: &str, molar_mass: f64) -> Option<QuantumGas> {
    match cas {
        "1333-74-0" => Some(QuantumGas::hydrogen(molar_mass)),
        "7440-59-7" => Some(QuantumGas::helium(molar_mass)),
        _ => None,
    }
}

/// Model choices of the cubic. Volume shift and the liquid density method arrive with task M2-4.
#[derive(Debug, Clone, PartialEq)]
pub struct EosConfig {
    pub family: EosFamily,
    /// Used for water in Peng-Robinson; SRK always uses the Soave form (THERMO-DESIGN 1.2).
    pub water_alpha: WaterAlpha,
    pub kij: KijMatrix,
    /// Per component: quantum-gas effective critical constants in place of its Tc, Pc in a and b (D75). Its Tc,
    /// Pc stay for everything else (Wilson K-values, phase labels).
    pub quantum: Vec<Option<QuantumGas>>,
    /// Per component: the extra constant k1 of the alpha function, 0 for none ([`alpha_k1`], D180).
    pub alpha_k1: Vec<f64>,
    /// Per component: true for the compounds that get a pure-component trial phase in the multiphase stability
    /// test (THERMO-DESIGN 7.2 item 4: water, CO2, H2S, alcohols, glycols). Missing entries count as false.
    pub multiphase_trial: Vec<bool>,
}

impl EosConfig {
    /// The complete configuration of a component set, and the only place that makes one (D233): everything the engine knows of
    /// each compound besides Tc, Pc and omega. Hydrogen and helium get their effective critical constants (D75), a compound its
    /// extra alpha constant ([`alpha_k1`], D180), and water, CO2, H2S, alcohols and glycols their trial phase
    /// ([`multiphase_trial_flags`]). The k_ij are zero: their source is the caller's choice. What a caller wants otherwise it
    /// changes afterwards, where it can be seen.
    pub fn of(set: &ComponentSet, family: EosFamily) -> Self {
        Self {
            quantum: set
                .iter()
                .map(|c| quantum_gas(c.cas, c.molar_mass.value * 1e3))
                .collect(),
            alpha_k1: set.iter().map(|c| alpha_k1(c.cas, family)).collect(),
            multiphase_trial: multiphase_trial_flags(set),
            ..Self::new(family, set.len())
        }
    }

    /// The family with its default water alpha and all k_ij zero, for constants without a compound: nothing of
    /// [`EosConfig::of`] is set.
    pub fn new(family: EosFamily, n: usize) -> Self {
        Self {
            family,
            water_alpha: if family.is_pr() {
                WaterAlpha::PR1980
            } else {
                WaterAlpha::Soave
            },
            kij: KijMatrix::zero(n),
            quantum: vec![None; n],
            alpha_k1: vec![0.0; n],
            multiphase_trial: vec![false; n],
        }
    }
}

/// The extra alpha constant k1 of a compound (D180, coordinator's ruling Q2; D86 asked for a ruling): diethylene glycol
/// only, the project's fit to its measured vapour pressures (validation/literature/glycols/). Without it Peng-Robinson is
/// 18 % off above 1 kPa and 3.5 times too high at 300 K. 0 for every other compound.
pub fn alpha_k1(cas: &str, family: EosFamily) -> f64 {
    match (cas, family) {
        ("111-46-6", EosFamily::PengRobinson) => 0.2721,
        ("111-46-6", EosFamily::PengRobinson78) => 0.2534,
        ("111-46-6", EosFamily::Srk) => 0.2000,
        _ => 0.0,
    }
}

/// Decay of the k1 term above the critical temperature (D180): a control parameter, not from a source.
const K1_DECAY: f64 = 4.0;

/// The k1 term of sqrt(alpha) divided by k1, with its first and second derivative in Tr. Up to Tr = 1 it is
/// (1 - Tr) (0.7 - Tr), of the form of Stryjek and Vera, Can. J. Chem. Eng. 64 (1986) 323: zero at Tr = 0.7, so the
/// acentric factor keeps its definition, and at Tr = 1. Stryjek and Vera stop it at Tr = 1, where its slope is not zero:
/// the enthalpy would jump there. Above, with u = Tr - 1, it is u (0.3 + (1 + 0.3 g) u) exp(-g u), g = [`K1_DECAY`]: value,
/// slope and second derivative go on without a step, and the term dies out, so alpha stays that of the family.
fn k1_term(tr: f64) -> (f64, f64, f64) {
    let u = tr - 1.0;
    if u <= 0.0 {
        return (u * (u + 0.3), 2.0 * u + 0.3, 2.0);
    }
    let (g, c) = (K1_DECAY, 1.0 + 0.3 * K1_DECAY);
    let e = math::exp(-g * u);
    let (p, dp) = (u * (0.3 + c * u), 0.3 + 2.0 * c * u);
    (p * e, (dp - g * p) * e, (2.0 * c - 2.0 * g * dp + g * g * p) * e)
}

/// The components of `set` that get a pure-component trial phase in the multiphase stability test (THERMO-DESIGN
/// 7.2 item 4): water, CO2, H2S, the alcohols (methanol) and the glycols.
pub fn multiphase_trial_flags(set: &ComponentSet) -> Vec<bool> {
    set.iter()
        .map(|c| {
            matches!(c.family, Family::Water | Family::Alcohol | Family::Glycol) || matches!(c.cas, CAS_CO2 | CAS_H2S)
        })
        .collect()
}

/// Which root to return (THERMO-DESIGN 1.6).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RootChoice {
    /// The largest root.
    Vapour,
    /// The smallest root.
    Liquid,
    /// The lower residual Gibbs energy of the largest and the smallest root; the larger on an exact tie.
    MinGibbs,
}

/// Mixture parameters at T and x, with temperature derivatives and sum_j x_j a_ij (for fugacities, M2-2).
#[derive(Debug, Clone, PartialEq)]
pub struct Mixture {
    pub a: f64,
    pub da_dt: f64,
    pub d2a_dt2: f64,
    pub b: f64,
    /// sum_j x_j a_ij, per component.
    pub a_i: Vec<f64>,
    /// sum_j x_j da_ij/dT, per component (for the derivatives of task M2-3).
    pub da_i_dt: Vec<f64>,
    /// b_i, per component.
    pub b_i: Vec<f64>,
}

/// One solution of the cubic at T, P, x.
#[derive(Debug, Clone, PartialEq)]
pub struct CubicState {
    pub z: f64,
    /// Molar volume from the EOS (untranslated), m3/mol.
    pub v: f64,
    /// Dimensionless A = a P / (R T)^2 and B = b P / (R T).
    pub a_dimless: f64,
    pub b_dimless: f64,
    /// Real roots above B at this state.
    pub n_roots: u8,
    pub root: RootChoice,
    pub mixture: Mixture,
}

/// A cubic equation of state for a fixed list of components.
#[derive(Debug, Clone, PartialEq)]
pub struct CubicEos {
    consts: Vec<CubicConstants>,
    config: EosConfig,
    ac: Vec<f64>,
    b: Vec<f64>,
    m: Vec<f64>,
    d1: f64,
    d2: f64,
}

impl CubicEos {
    /// From per-component constants (exact validation cases give them inline).
    pub fn new(consts: Vec<CubicConstants>, config: EosConfig) -> Result<Self, ThermoError> {
        if consts.is_empty() {
            return Err(ThermoError::InvalidInput {
                what: "number of components",
                value: 0.0,
            });
        }
        if config.quantum.len() != consts.len() {
            return Err(ThermoError::InvalidInput {
                what: "quantum-gas list size",
                value: config.quantum.len() as f64,
            });
        }
        if config.alpha_k1.len() != consts.len() || config.alpha_k1.iter().any(|k| !k.is_finite()) {
            return Err(ThermoError::InvalidInput {
                what: "alpha constant k1 list",
                value: config.alpha_k1.len() as f64,
            });
        }
        if config.kij.len() != consts.len() {
            return Err(ThermoError::InvalidInput {
                what: "k_ij matrix size",
                value: config.kij.len() as f64,
            });
        }
        for c in &consts {
            for (what, v) in [("critical temperature, K", c.tc), ("critical pressure, Pa", c.pc)] {
                if !(v.is_finite() && v > 0.0) {
                    return Err(ThermoError::InvalidInput { what, value: v });
                }
            }
            if !c.omega.is_finite() {
                return Err(ThermoError::InvalidInput {
                    what: "acentric factor",
                    value: c.omega,
                });
            }
        }
        if let WaterAlpha::SoreideWhitson1992 { tc } = config.water_alpha
            && !(tc.is_finite() && tc > 0.0)
        {
            return Err(ThermoError::InvalidInput {
                what: "water alpha critical temperature",
                value: tc,
            });
        }
        if let WaterAlpha::PengRobinson1980 { a, b, tr_switch, m_hi } = config.water_alpha {
            let ok = a.is_finite() && b.is_finite() && tr_switch > 0.0 && m_hi.is_none_or(f64::is_finite);
            if !ok {
                return Err(ThermoError::InvalidInput {
                    what: "water alpha constants",
                    value: tr_switch,
                });
            }
        }
        let (d1, d2, oa, ob) = config.family.constants();
        let ac = consts.iter().map(|c| oa * R * R * c.tc * c.tc / c.pc).collect();
        let b = consts.iter().map(|c| ob * R * c.tc / c.pc).collect();
        let m = consts.iter().map(|c| config.family.m(c.omega)).collect();
        Ok(Self {
            consts,
            config,
            ac,
            b,
            m,
            d1,
            d2,
        })
    }

    /// From a component set: Tc, Pc and omega from the compounds; water is the compound of family `Water`.
    /// Hydrogen and helium get the quantum-gas effective critical constants (D75, default on as in HYSYS); see
    /// [`CubicEos::from_set_with`] to turn them off.
    pub fn from_set(set: &ComponentSet, family: EosFamily) -> Result<Self, ThermoError> {
        Self::from_set_with(set, family, true)
    }

    /// As [`CubicEos::from_set`], choosing whether hydrogen and helium get the quantum-gas effective critical
    /// constants of [`QuantumGas`].
    pub fn from_set_with(set: &ComponentSet, family: EosFamily, quantum: bool) -> Result<Self, ThermoError> {
        let consts: Vec<CubicConstants> = set
            .iter()
            .map(|c| CubicConstants {
                tc: c.tc.value,
                pc: c.pc.value,
                omega: c.omega.value,
                water: c.family == Family::Water,
            })
            .collect();
        let mut config = EosConfig::of(set, family);
        if !quantum {
            config.quantum = vec![None; set.len()];
        }
        Self::new(consts, config)
    }

    /// Whether component `i` gets a pure-component trial phase in the multiphase stability test.
    pub fn multiphase_trial(&self, i: usize) -> bool {
        self.config.multiphase_trial.get(i).copied().unwrap_or(false)
    }

    pub fn config(&self) -> &EosConfig {
        &self.config
    }

    pub fn len(&self) -> usize {
        self.consts.len()
    }

    pub fn is_empty(&self) -> bool {
        self.consts.is_empty()
    }

    /// The constants of component i.
    pub fn constants(&self, i: usize) -> CubicConstants {
        self.consts[i]
    }

    /// The same model with its components in another order: `order[k]` is the old index of new component k
    /// (k_ij follow). For the component-order identity (THERMO-DESIGN 12 item 8).
    pub fn permuted(&self, order: &[usize]) -> Result<Self, ThermoError> {
        let n = self.len();
        let mut seen = vec![false; n];
        for &i in order {
            if i >= n || seen[i] {
                return Err(ThermoError::InvalidInput {
                    what: "component order",
                    value: i as f64,
                });
            }
            seen[i] = true;
        }
        if order.len() != n {
            return Err(ThermoError::InvalidInput {
                what: "component order length",
                value: order.len() as f64,
            });
        }
        let mut kij = KijMatrix::zero(n);
        for (a, &i) in order.iter().enumerate() {
            for (b, &j) in order.iter().enumerate() {
                kij.k[a * n + b] = self.config.kij.k[i * n + j];
            }
        }
        Self::new(
            order.iter().map(|&i| self.consts[i]).collect(),
            EosConfig {
                family: self.config.family,
                water_alpha: self.config.water_alpha,
                kij,
                quantum: order.iter().map(|&i| self.config.quantum[i]).collect(),
                alpha_k1: order.iter().map(|&i| self.config.alpha_k1[i]).collect(),
                multiphase_trial: order.iter().map(|&i| self.multiphase_trial(i)).collect(),
            },
        )
    }

    /// (d1, d2) of the family.
    pub fn d(&self) -> (f64, f64) {
        (self.d1, self.d2)
    }

    /// (a_i, da_i/dT, d2a_i/dT2) of component i at T (THERMO-DESIGN 1.2). With the PR 1980 water alpha the
    /// derivatives are one-sided at the switch: the branch of `T` is used (never difference across it).
    pub fn a_pure(&self, i: usize, t: f64) -> (f64, f64, f64) {
        let mut c = self.consts[i];
        let mut ac = self.ac[i];
        if let Some(q) = self.config.quantum[i] {
            // D75: the effective constants at this T, held constant in the derivatives.
            let (tc, pc) = q.effective(t);
            ac *= (tc / c.tc) * (tc / c.tc) * (c.pc / pc);
            c.tc = tc;
        }
        if let (true, WaterAlpha::SoreideWhitson1992 { tc }) =
            (c.water && self.config.family.is_pr(), self.config.water_alpha)
        {
            // sqrt(alpha) = 1 + 0.4530 (1 - Tr) + 0.0034 (Tr^-3 - 1); Tr^-3 written as products (ARCHITECTURE 8).
            let tr = t / tc;
            let inv = 1.0 / tr;
            let inv3 = inv * inv * inv;
            let s = 1.0 + 0.4530 * (1.0 - tr) + 0.0034 * (inv3 - 1.0);
            let ds = (-0.4530 - 3.0 * 0.0034 * inv3 * inv) / tc;
            let d2s = 12.0 * 0.0034 * inv3 * inv * inv / (tc * tc);
            return (ac * s * s, 2.0 * ac * s * ds, 2.0 * ac * (ds * ds + s * d2s));
        }
        let (a0, b0) = match (c.water && self.config.family.is_pr(), self.config.water_alpha) {
            (true, WaterAlpha::PengRobinson1980 { a, b, tr_switch, m_hi }) => {
                if t / c.tc < tr_switch {
                    (a, b)
                } else {
                    (1.0, m_hi.unwrap_or(self.m[i]))
                }
            }
            _ => (1.0, self.m[i]),
        };
        // sqrt(alpha) = a0 + b0 (1 - sqrt(Tr)); the general form is a0 = 1, b0 = m.
        let stc = (t * c.tc).sqrt();
        let s = a0 + b0 * (1.0 - (t / c.tc).sqrt());
        let k1 = self.config.alpha_k1[i];
        if k1 != 0.0 {
            // The general form and the k1 term; the second derivative of sqrt(alpha) of the general form is b0 / (4 t stc).
            let (f, df, d2f) = k1_term(t / c.tc);
            let s = s + k1 * f;
            let ds = -b0 / (2.0 * stc) + k1 * df / c.tc;
            let d2s = b0 / (4.0 * t * stc) + k1 * d2f / (c.tc * c.tc);
            return (ac * s * s, 2.0 * ac * s * ds, 2.0 * ac * (ds * ds + s * d2s));
        }
        (ac * s * s, -ac * b0 * s / stc, ac * b0 * (a0 + b0) / (2.0 * t * stc))
    }

    /// Covolume of the mixture, sum_i x_i b_i, m3/mol (THERMO-DESIGN 1.3).
    pub fn covolume(&self, x: &[f64]) -> f64 {
        self.b.iter().zip(x).map(|(b, xi)| b * xi).sum()
    }

    /// Where the alpha function of component `i` reaches zero, K (D160): sqrt(alpha) = 1 + m (1 - sqrt(Tr)) is zero at
    /// Tr = (1 + 1 / m)^2, and past it alpha rises again without limit, so the attraction the model gives there is
    /// not physical. `None` when there is no such temperature (m <= 0) or the component has another alpha form
    /// (quantum gases, D75; the Soreide-Whitson water option, D90). Water's switched alpha is the general form above
    /// its switch.
    pub fn alpha_zero(&self, i: usize) -> Option<f64> {
        let c = self.consts[i];
        if self.config.quantum[i].is_some() {
            return None;
        }
        let m = match (c.water && self.config.family.is_pr(), self.config.water_alpha) {
            (true, WaterAlpha::SoreideWhitson1992 { .. }) => return None,
            (true, WaterAlpha::PengRobinson1980 { m_hi, .. }) => m_hi.unwrap_or(self.m[i]),
            _ => self.m[i],
        };
        let s = 1.0 + 1.0 / m;
        let mut tr = s * s;
        let k1 = self.config.alpha_k1[i];
        if k1 != 0.0 && m > 0.0 {
            // The k1 term has nearly died out there: a few Newton steps from the zero of the general form.
            for _ in 0..8 {
                let (f, df, _) = k1_term(tr);
                let r = tr.sqrt();
                tr -= (1.0 + m * (1.0 - r) + k1 * f) / (-m / (2.0 * r) + k1 * df);
            }
        }
        (m > 0.0).then_some(c.tc * tr)
    }

    /// Partial molar volumes (d(nV)/dn_i at T, P) of a solved state, m3/mol, from the EOS untranslated:
    /// `v_i = -(dP/dn_i)_(T,V) / (dP/dV)_(T,n)`. They sum to the molar volume, `sum x_i v_i = v`. At a mechanical
    /// stability limit (dP/dV = 0) they are not finite.
    pub fn partial_molar_volumes(&self, t: f64, s: &CubicState) -> Vec<f64> {
        let m = &s.mixture;
        let (v, a, b, rt) = (s.v, m.a, m.b, fs_numerics::consts::R * t);
        let (p1, p2, w) = (v + self.d1 * b, v + self.d2 * b, v - b);
        let d = p1 * p2;
        let dp_dv = -rt / (w * w) + a * (p1 + p2) / (d * d);
        m.a_i
            .iter()
            .zip(&m.b_i)
            .map(|(ai, bi)| {
                let dp_dn =
                    rt / w + rt * bi / (w * w) - 2.0 * ai / d + a * bi * (self.d1 * p2 + self.d2 * p1) / (d * d);
                -dp_dn / dp_dv
            })
            .collect()
    }

    /// Mixture parameters at T and x (THERMO-DESIGN 1.3). Sums run in component order.
    pub fn mixture(&self, t: f64, x: &[f64]) -> Mixture {
        self.mixture_with(t, x, None)
    }

    /// As [`CubicEos::mixture`], also storing a_ij in `a_ij` (n x n) when given.
    pub(crate) fn mixture_with(&self, t: f64, x: &[f64], mut a_ij: Option<&mut DenseMatrix>) -> Mixture {
        let n = self.len();
        let pure: Vec<(f64, f64, f64)> = (0..n).map(|i| self.a_pure(i, t)).collect();
        let (mut a, mut da, mut d2a) = (0.0, 0.0, 0.0);
        let mut a_i = vec![0.0; n];
        let mut da_i = vec![0.0; n];
        for i in 0..n {
            let (ai, dai, d2ai) = pure[i];
            for j in 0..n {
                let (aj, daj, d2aj) = pure[j];
                let (aij, daij, d2aij) = if i == j {
                    (ai, dai, d2ai)
                } else {
                    let r = (ai * aj).sqrt();
                    let num = ai * daj + aj * dai;
                    let r1 = num / (2.0 * r);
                    let r2 = (2.0 * dai * daj + ai * d2aj + aj * d2ai) / (2.0 * r) - num * num / (4.0 * r * r * r);
                    let (k, k1, k2) = self.config.kij.at(i, j, t);
                    (
                        (1.0 - k) * r,
                        (1.0 - k) * r1 - k1 * r,
                        (1.0 - k) * r2 - 2.0 * k1 * r1 - k2 * r,
                    )
                };
                a_i[i] += x[j] * aij;
                da_i[i] += x[j] * daij;
                if let Some(m) = a_ij.as_deref_mut() {
                    m[(i, j)] = aij;
                }
                a += x[i] * x[j] * aij;
                da += x[i] * x[j] * daij;
                d2a += x[i] * x[j] * d2aij;
            }
        }
        let b_i: Vec<f64> = self.b_at(t);
        let mut b = 0.0;
        for (xi, bi) in x.iter().zip(&b_i) {
            b += xi * bi;
        }
        Mixture {
            a,
            da_dt: da,
            d2a_dt2: d2a,
            b,
            a_i,
            da_i_dt: da_i,
            b_i,
        }
    }

    /// [`CubicEos::mixture`] without the temperature derivatives, which are NaN: all that Z and ln phi need, and the same bits.
    fn mixture_plain(&self, t: f64, x: &[f64]) -> Mixture {
        self.mixture_lean(t, x, false, None)
    }

    /// [`CubicEos::mixture`] without its second temperature derivative, and without the first unless `first`: what is left out is
    /// NaN, everything else has the same bits. `a_ij` as in [`CubicEos::mixture_with`]. a_ij and da_ij/dT are symmetric to the last
    /// bit, and an absent compound adds +0 to every sum.
    pub(crate) fn mixture_lean(&self, t: f64, x: &[f64], first: bool, out: Option<&mut DenseMatrix>) -> Mixture {
        let n = self.len();
        let pure: Vec<(f64, f64, f64)> = (0..n).map(|i| self.a_pure(i, t)).collect();
        let mut m = vec![(0.0, 0.0); n * n];
        for i in 0..n {
            let (ai, dai, _) = pure[i];
            m[i * n + i] = (ai, dai);
            for j in i + 1..n {
                if out.is_none() && x[i] == 0.0 && x[j] == 0.0 {
                    continue;
                }
                let (aj, daj, _) = pure[j];
                let r = (ai * aj).sqrt();
                let (k, k1) = self.config.kij.value(i, j, t);
                let v = if first {
                    let r1 = (ai * daj + aj * dai) / (2.0 * r);
                    ((1.0 - k) * r, (1.0 - k) * r1 - k1 * r)
                } else {
                    ((1.0 - k) * r, 0.0)
                };
                m[i * n + j] = v;
                m[j * n + i] = v;
            }
        }
        let (mut a, mut da) = (0.0, 0.0);
        let mut a_i = vec![0.0; n];
        let mut da_i = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                if x[j] == 0.0 {
                    continue;
                }
                let (aij, daij) = m[i * n + j];
                a_i[i] += x[j] * aij;
                a += x[i] * x[j] * aij;
                if first {
                    da_i[i] += x[j] * daij;
                    da += x[i] * x[j] * daij;
                }
            }
        }
        if let Some(out) = out {
            for i in 0..n {
                for j in 0..n {
                    out[(i, j)] = m[i * n + j].0;
                }
            }
        }
        let b_i: Vec<f64> = self.b_at(t);
        let mut b = 0.0;
        for (xi, bi) in x.iter().zip(&b_i) {
            b += xi * bi;
        }
        Mixture {
            a,
            da_dt: if first { da } else { f64::NAN },
            d2a_dt2: f64::NAN,
            b,
            a_i,
            da_i_dt: if first { da_i } else { vec![f64::NAN; n] },
            b_i,
        }
    }

    /// b_i at T: constant, except for a quantum gas (D75), whose effective Tc, Pc depend on T (db/dT taken as 0).
    fn b_at(&self, t: f64) -> Vec<f64> {
        (0..self.len()).map(|i| self.b_of(i, t)).collect()
    }

    fn b_of(&self, i: usize, t: f64) -> f64 {
        let Some(q) = self.config.quantum[i] else {
            return self.b[i];
        };
        let (tc, pc) = q.effective(t);
        let c = &self.consts[i];
        self.b[i] * ((tc / c.tc) * (c.pc / pc))
    }

    /// Reduced residual Gibbs energy g(Z) of THERMO-DESIGN 1.6.
    fn gibbs(&self, z: f64, a: f64, b: f64) -> f64 {
        let (d1, d2) = (self.d1, self.d2);
        z - 1.0 - math::ln(z - b) - a / ((d1 - d2) * b) * math::ln((z + d1 * b) / (z + d2 * b))
    }

    /// The selected root Z at the dimensionless A and B, and the number of real roots above B. `t`, `p` for the error only.
    fn root_of(&self, t: f64, p: f64, a_: f64, b_: f64, root: RootChoice) -> Result<(f64, u8), ThermoError> {
        let (u, w) = (self.d1 + self.d2, self.d1 * self.d2);
        let c2 = (u - 1.0) * b_ - 1.0;
        let c1 = a_ + w * b_ * b_ - u * b_ * (b_ + 1.0);
        let c0 = -(a_ * b_ + w * b_ * b_ * (b_ + 1.0));
        let roots = cubic_real_roots(c2, c1, c0);
        let mut zs: Vec<f64> = roots.as_slice().iter().copied().filter(|&z| z > b_).collect();
        if zs.is_empty() {
            // A root above B always exists (f(B) < 0, f -> +inf); recover one lost to rounding (1.5).
            let f = |z: f64| Ok::<_, ()>(((z + c2) * z + c1) * z + c0);
            let hi = (2.0 * b_ + 2.0).max(2.0);
            let r = brent(f, b_ * (1.0 + 1e-14), hi, RootTol::x(1e-15, 0.0), 300)
                .map_err(|_| ThermoError::NoRoot { t, p })?;
            zs.push(r.x);
        }
        let (lo, hi) = (zs[0], zs[zs.len() - 1]);
        let z = match root {
            RootChoice::Vapour => hi,
            RootChoice::Liquid => lo,
            RootChoice::MinGibbs => {
                if zs.len() > 1 && self.gibbs(lo, a_, b_) < self.gibbs(hi, a_, b_) {
                    lo
                } else {
                    hi
                }
            }
        };
        Ok((z, zs.len() as u8))
    }

    /// ln phi of component `i` pure at T, P, on its root of lower Gibbs energy: the cubic of one compound, without the mixing rules.
    pub fn pure_ln_phi(&self, t: f64, p: f64, i: usize) -> Result<f64, ThermoError> {
        for (what, v) in [("temperature, K", t), ("pressure, Pa", p)] {
            if !(v.is_finite() && v > 0.0) {
                return Err(ThermoError::InvalidInput { what, value: v });
            }
        }
        if i >= self.len() {
            return Err(ThermoError::InvalidInput {
                what: "component index",
                value: i as f64,
            });
        }
        let rt = R * t;
        let (a, b) = (self.a_pure(i, t).0 * p / (rt * rt), self.b_of(i, t) * p / rt);
        Ok(self.gibbs(self.root_of(t, p, a, b, RootChoice::MinGibbs)?.0, a, b))
    }

    /// Solve the cubic at T, P, x and select the root (THERMO-DESIGN 1.4 to 1.6). `x` must have one entry per
    /// component, each finite and not negative, summing to 1 within 1e-10.
    pub fn solve(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<CubicState, ThermoError> {
        self.solve_with(t, p, x, root, Self::mixture)
    }

    /// [`CubicEos::solve`] for Z and ln phi only: the mixture of the state has no temperature derivatives.
    pub(crate) fn solve_plain(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<CubicState, ThermoError> {
        self.solve_with(t, p, x, root, Self::mixture_plain)
    }

    fn solve_with(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
        mixture: fn(&Self, f64, &[f64]) -> Mixture,
    ) -> Result<CubicState, ThermoError> {
        for (what, v) in [("temperature, K", t), ("pressure, Pa", p)] {
            if !(v.is_finite() && v > 0.0) {
                return Err(ThermoError::InvalidInput { what, value: v });
            }
        }
        if x.len() != self.len() {
            return Err(ThermoError::InvalidInput {
                what: "composition length",
                value: x.len() as f64,
            });
        }
        let mut sum = 0.0;
        for &xi in x {
            if !(xi.is_finite() && xi >= 0.0) {
                return Err(ThermoError::InvalidInput {
                    what: "mole fraction",
                    value: xi,
                });
            }
            sum += xi;
        }
        if !((sum - 1.0).abs() <= 1e-10) {
            return Err(ThermoError::InvalidInput {
                what: "sum of mole fractions",
                value: sum,
            });
        }
        let mix = mixture(self, t, x);
        let rt = R * t;
        let a_ = mix.a * p / (rt * rt);
        let b_ = mix.b * p / rt;
        let (z, n_roots) = self.root_of(t, p, a_, b_, root)?;
        Ok(CubicState {
            z,
            v: z * rt / p,
            a_dimless: a_,
            b_dimless: b_,
            n_roots,
            root,
            mixture: mix,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The pure ln phi without mixing rules against the default of the trait, every compound and family, 150 to 800 K, 1 kPa to 100 MPa.
    #[test]
    fn pure_ln_phi_is_that_of_an_evaluation() {
        let names: Vec<&str> = fs_components::Database::builtin()
            .compounds()
            .iter()
            .map(|c| &*c.name)
            .collect();
        let set = ComponentSet::from_names(fs_components::Database::builtin(), &names).unwrap();
        for family in [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk] {
            let eos = CubicEos::from_set(&set, family).unwrap();
            for i in 0..names.len() {
                let mut x = vec![0.0; names.len()];
                x[i] = 1.0;
                for t in [150.0, 273.15, 400.0, 800.0] {
                    for p in [1e3, 1e5, 5e6, 1e8] {
                        let by_mixture = eos.eval(t, p, &x, RootChoice::MinGibbs).unwrap().ln_phi[i];
                        let alone = eos.pure_ln_phi(t, p, i).unwrap();
                        let d = (alone - by_mixture).abs();
                        assert!(
                            d <= 1e-12 * by_mixture.abs().max(1.0),
                            "{} {t} {p}: {alone} {by_mixture}",
                            names[i]
                        );
                    }
                }
            }
        }
        assert!(
            CubicEos::from_set(&set, EosFamily::Srk)
                .unwrap()
                .pure_ln_phi(300.0, 1e5, names.len())
                .is_err()
        );
    }

    /// The states of `solve_plain` are those of `solve` to the last bit: 300 random mixtures of the database, three families,
    /// each compound absent in a third of them.
    #[test]
    fn plain_states_have_the_same_bits() {
        let names: Vec<&str> = fs_components::Database::builtin()
            .compounds()
            .iter()
            .map(|c| &*c.name)
            .collect();
        let mut seed = 1u64;
        let mut random = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 33) as f64 / (1u64 << 31) as f64
        };
        for k in 0..300 {
            let n = 2 + (10.0 * random()) as usize;
            let first = (random() * (names.len() - n) as f64) as usize;
            let set = ComponentSet::from_names(fs_components::Database::builtin(), &names[first..first + n]).unwrap();
            let family = [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk][k % 3];
            let mut config = EosConfig::of(&set, family);
            for i in 0..n {
                for j in i + 1..n {
                    config
                        .kij
                        .set(i, j, 0.2 * random() - 0.05, 1e-4 * random(), 5.0 * random())
                        .unwrap();
                }
            }
            let base = CubicEos::from_set(&set, family).unwrap();
            let eos = CubicEos::new((0..n).map(|i| base.constants(i)).collect(), config).unwrap();
            let mut x: Vec<f64> = (0..n).map(|_| if random() < 0.33 { 0.0 } else { random() }).collect();
            x[0] += 0.1;
            let sum: f64 = x.iter().sum();
            x.iter_mut().for_each(|v| *v /= sum);
            let (t, p) = (150.0 + 500.0 * random(), 1e4 + 3e7 * random());
            for root in [RootChoice::Vapour, RootChoice::Liquid, RootChoice::MinGibbs] {
                let (a, b) = (
                    eos.solve(t, p, &x, root).unwrap(),
                    eos.solve_plain(t, p, &x, root).unwrap(),
                );
                assert_eq!(
                    (a.z.to_bits(), a.v.to_bits(), a.n_roots),
                    (b.z.to_bits(), b.v.to_bits(), b.n_roots)
                );
                for (u, v) in eos.ln_phi(&a).iter().zip(eos.ln_phi(&b)) {
                    assert_eq!(u.to_bits(), v.to_bits(), "{family:?} {t} {p} {x:?}");
                }
                // F and its derivatives, all but the second by temperature.
                let (mut full, mut lean) = (DenseMatrix::zeros(n), DenseMatrix::zeros(n));
                let (u, v) = (
                    eos.mixture_with(t, &x, Some(&mut full)),
                    eos.mixture_lean(t, &x, true, Some(&mut lean)),
                );
                let bits = |v: &[f64]| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
                assert_eq!(bits(&[u.a, u.da_dt, u.b]), bits(&[v.a, v.da_dt, v.b]));
                assert_eq!(
                    (bits(&u.a_i), bits(&u.da_i_dt), bits(&u.b_i)),
                    (bits(&v.a_i), bits(&v.da_i_dt), bits(&v.b_i))
                );
                assert!((0..n * n).all(|k| full[(k / n, k % n)].to_bits() == lean[(k / n, k % n)].to_bits()));
            }
        }
    }

    /// V008 and V016 (methane, 300 K, 5 MPa) in the library tests, so they also run on wasm32 in CI.
    #[test]
    fn v008_on_every_target() {
        let c = CubicConstants {
            tc: 190.564,
            pc: 4_599_200.0,
            omega: 0.01142,
            water: false,
        };
        for (family, z) in [
            (EosFamily::PengRobinson, 0.901_827_822_7),
            (EosFamily::Srk, 0.923_910_910_6),
        ] {
            let eos = CubicEos::new(vec![c], EosConfig::new(family, 1));
            let s = eos.and_then(|e| e.solve(300.0, 5e6, &[1.0], RootChoice::MinGibbs));
            assert!(s.is_ok_and(|s| (s.z / z - 1.0).abs() < 1e-8));
        }
    }
}
