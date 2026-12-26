//! Lee-Kesler-Plocker: corresponding states with two reference fluids (D183, task K2 of D181).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! [LK75] Lee, B.I., Kesler, M.G., AIChE J. 21 (1975) 510-527: the equation of the two fluids. [PKP78] Plocker, U.,
//! Knapp, H., Prausnitz, J., Ind. Eng. Chem. Process Des. Dev. 17 (1978) 324-332: the mixing rules and K_ij. Every
//! property is q = q0 + (omega / 0.3978) (qr - q0) of the simple and the reference fluid at the same Tr and Pr of the
//! mixture's pseudo-critical constants.
//!
//! **Roots.** Each fluid has its own volume, and both must lie on the same side: both vapour or both liquid. Mixing the
//! best root of each gives nonsense (Z1 = -2.4 for -0.05 at Tr 0.7, Pr 0.05). A side exists when both fluids have it;
//! of two sides the lower Gibbs energy wins.
//!
//! **No F(T, V, n).** A phase has two volumes, so the model has no Helmholtz energy at a volume: [`ThermoModel::pressure`]
//! and [`ThermoModel::helmholtz`] refuse. Critical points by Heidemann and Khalil are therefore not available.
//!
//! **Derivatives.** With a = ln(T / Tc_M), b = ln(P / Pc_M) and f = ln phi of the mixture as a function of a, b and
//! omega_M, ln phi_i = f + n df/dn_i, by the chain rule through the mixing rules. This is A7 of [PKP78] without its sums
//! over "k not equal to i, j". The enthalpy and the heat capacity follow from f as well, so they include the temperature
//! dependence of the effective constants of hydrogen and helium ([`crate::cubic::QuantumGas`]; Gunn, Chueh and Prausnitz
//! 1966, their Eq. 7), whose acentric factor is zero (p. 938).
//!
//! Not checked by an evaluation, because a flash passes through such states on its way: the range of the correlation.
//! The caller asks [`LkpEos::state_notes`] for the final state; it refuses what is outside.

mod fluid;
mod mixing;
mod pairs;

pub use fluid::Side;
pub use pairs::{FIGURE_10_END, FITTED, Fitted, PairSource, figure_10, fitted, table_i};

use crate::ThermoError;
use crate::cubic::{QuantumGas, RootChoice, quantum_gas};
use crate::helmholtz::{Helmholtz, PhaseDerivs, PressureEval};
use crate::label::PhaseLabel;
use crate::model::{Critical, ThermoModel};
use crate::phase::{PhaseEval, Residual};
use core::fmt;
use fluid::{OMEGA_REF, REFERENCE, Reduced, SIMPLE};
use fs_components::{ComponentSet, Compound, Database, Family, Origin};
use fs_numerics::{DenseMatrix, consts::R};
use mixing::{Mix, Pairs, critical_volume};
use pairs::{CARBON_DIOXIDE, HYDROGEN, REFUSE_ABOVE, WARN_ABOVE, gas_hydrocarbon, score};
use std::borrow::Cow;

/// The name of the package in every message.
pub const NAME: &str = "Lee-Kesler-Plocker";

/// [LK75], p. 511: the range of the correlation in the pseudo-critical variables.
pub const TR_RANGE: (f64, f64) = (0.3, 4.0);
pub const PR_MAX: f64 = 10.0;
/// Above this acentric factor of the mixture a state is warned.
pub const OMEGA_WARN: f64 = 0.6;
/// Near the critical point: from the Tr of [PKP78], p. 326, to as far above 1, and the pressures of the saturation line
/// there with a margin.
const NEAR_CRITICAL_TR: (f64, f64) = (0.96, 1.04);
const NEAR_CRITICAL_PR: (f64, f64) = (0.7, 1.4);

const HYDROGEN_PAIRS: &str = "the printed values of other hydrogen pairs miss measured bubble pressures by 11 to 79 %";

const SULFOLANE: &str = "126-33-0";
const AMMONIA: &str = "7664-41-7";

/// Why the package cannot be built for a list of compounds.
#[derive(Debug, Clone, PartialEq)]
pub enum LkpError {
    /// Compounds the method does not hold for.
    Compounds(Vec<String>),
    /// Pairs without a K_ij: not in Table I, not within one of the Figures 10 to 13, not given.
    Pairs(Vec<(String, String)>),
    /// Pairs whose estimated K_ij misses measured bubble pressures by more than 20 %: names and the average error, %.
    Poor(Vec<(String, String, f64)>),
    Input(ThermoError),
}

impl fmt::Display for LkpError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Compounds(names) => write!(
                f,
                "{NAME} does not hold for {}: water, alcohols, glycols, amines, sulfolane and ammonia are refused. \
                 Use Peng-Robinson",
                names.join(", ")
            ),
            Self::Pairs(pairs) => {
                let names: Vec<String> = pairs.iter().map(|(a, b)| format!("{a} + {b}")).collect();
                write!(
                    f,
                    "{NAME} has no binary parameter K_ij for {}: not in Table I of Plocker et al. (1978) and outside its \
                     Figures 10 to 13 (hydrocarbons with hydrocarbons, nitrogen, carbon dioxide and hydrogen). Give a \
                     value, or use Peng-Robinson",
                    names.join(", ")
                )
            }
            Self::Poor(pairs) => {
                let names: Vec<String> = pairs
                    .iter()
                    .map(|(a, b, e)| format!("{a} + {b} (bubble pressure {e:.0} % off)"))
                    .collect();
                write!(
                    f,
                    "{NAME} has only an estimated K_ij for {}, which measured data refute. Give a value, or use \
                     Peng-Robinson",
                    names.join(", ")
                )
            }
            Self::Input(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for LkpError {}

impl From<ThermoError> for LkpError {
    fn from(e: ThermoError) -> Self {
        Self::Input(e)
    }
}

/// The constants one component brings.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LkpConstants {
    /// K.
    pub tc: f64,
    /// Pa.
    pub pc: f64,
    pub omega: f64,
    /// Effective critical constants and an acentric factor of zero in place of the three above.
    pub quantum: Option<QuantumGas>,
}

impl LkpConstants {
    pub fn of(c: &Compound) -> Self {
        Self {
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            quantum: quantum_gas(c.cas, c.molar_mass.value * 1e3),
        }
    }

    fn effective_omega(&self) -> f64 {
        if self.quantum.is_some() { 0.0 } else { self.omega }
    }

    /// Tc v_c, the size of Figures 10 to 13; of hydrogen and helium with the classical constants.
    fn size(&self) -> f64 {
        let (tc, pc) = self.quantum.map_or((self.tc, self.pc), |q| (q.tc0, q.pc0));
        tc * critical_volume(tc, pc, self.effective_omega())
    }
}

/// A binary parameter in use.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LkpPair {
    pub i: usize,
    pub j: usize,
    pub k: f64,
    pub source: PairSource,
    /// Average error of the bubble pressure on measured points, %; `None`: not tested, or a value given by the caller.
    pub error: Option<f64>,
    /// One of the two is hydrogen, whose printed K_ij miss measured bubble pressures by 11 to 79 % (D230).
    pub hydrogen: bool,
}

/// Which sides both fluids have at a state, and the one evaluated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Sides {
    pub vapour: bool,
    pub liquid: bool,
    /// One fluid has a side the other lacks: near the critical point, where the method fails.
    pub incomplete: bool,
    /// The side the values are of. From Tr = 1 there is one root; it counts as vapour.
    pub used: Side,
}

/// Lee-Kesler-Plocker for a fixed list of components.
#[derive(Debug, Clone, PartialEq)]
pub struct LkpEos {
    consts: Vec<LkpConstants>,
    omegas: Vec<f64>,
    /// (Tc, Pc, omega) as [`Pairs::new`] takes them.
    plain: Vec<(f64, f64, f64)>,
    quantum: Vec<Option<QuantumGas>>,
    pairs: Vec<LkpPair>,
    k: DenseMatrix,
    /// The mixing matrices when no component has effective constants.
    fixed: Option<Pairs>,
    names: Vec<String>,
}

/// A solved state: the mixture's f and derivatives, and the change with omega.
struct State {
    mix: Mix,
    /// At the mixture's omega.
    m: Reduced,
    /// d/d omega.
    w: Reduced,
    sides: Sides,
}

fn is_hydrocarbon(c: &Compound) -> bool {
    matches!(
        c.family,
        Family::Paraffin | Family::Naphthene | Family::Aromatic | Family::Olefin
    ) || c.origin == Origin::Hypothetical
}

/// K_ij of two compounds and its source: fitted to measured data, else Table I, else Figures 10 to 13, else for hydrogen
/// sulfide the value of carbon dioxide. Not yet judged by [`LkpEos::from_set`]'s rule on measured data.
pub fn pair_k(a: &Compound, b: &Compound) -> Option<(f64, PairSource)> {
    let known = a.origin == Origin::Database && b.origin == Origin::Database;
    if known {
        if a.cas == b.cas {
            return Some((1.0, PairSource::SameCompound));
        }
        if let Some(f) = fitted(a.cas, b.cas) {
            return Some((f.k, PairSource::Fitted));
        }
        if let Some(k) = table_i(a.cas, b.cas) {
            return Some((k, PairSource::TableI));
        }
    }
    let size = |c: &Compound| LkpConstants::of(c).size();
    let (gas, hc) = match (is_hydrocarbon(a), is_hydrocarbon(b)) {
        (true, true) => {
            let (x, y) = (size(a), size(b));
            return figure_10(if x > y { x / y } else { y / x }).map(|k| (k, PairSource::Figure10));
        }
        (false, true) => (a, b),
        (true, false) => (b, a),
        (false, false) => return None,
    };
    let co2 = Database::builtin()
        .compounds()
        .iter()
        .find(|c| c.cas == CARBON_DIOXIDE)?;
    let cas = (hc.origin == Origin::Database).then_some(hc.cas);
    gas_hydrocarbon(gas.cas, cas, size(hc) / size(gas), size(hc) / size(co2))
}

impl LkpEos {
    /// With the constants of `set` and K_ij from Table I; for pairs not in it from Figures 10 to 13, and for hydrogen
    /// sulfide with hydrocarbons the values of carbon dioxide. A pair with neither is an error, and so is an estimate that
    /// misses measured bubble pressures by more than 20 %.
    pub fn from_set(set: &ComponentSet) -> Result<Self, LkpError> {
        Self::from_set_with(set, &[])
    }

    /// As [`Self::from_set`], with K_ij given for some pairs of indices; these take precedence.
    pub fn from_set_with(set: &ComponentSet, given: &[(usize, usize, f64)]) -> Result<Self, LkpError> {
        let refused: Vec<String> = set
            .iter()
            .filter(|c| {
                matches!(
                    c.family,
                    Family::Water | Family::Alcohol | Family::Glycol | Family::Amine
                ) || matches!(c.cas, SULFOLANE | AMMONIA)
            })
            .map(|c| c.name.to_string())
            .collect();
        if !refused.is_empty() {
            return Err(LkpError::Compounds(refused));
        }
        let compounds: Vec<&Compound> = set.iter().collect();
        let consts: Vec<LkpConstants> = compounds.iter().map(|c| LkpConstants::of(c)).collect();
        let (mut pairs, mut missing, mut poor) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..compounds.len() {
            for j in i + 1..compounds.len() {
                let (a, b) = (compounds[i], compounds[j]);
                let user = given
                    .iter()
                    .find(|(p, q, _)| (*p, *q) == (i, j) || (*p, *q) == (j, i))
                    .map(|(_, _, k)| (*k, PairSource::Given));
                let known = a.origin == Origin::Database && b.origin == Origin::Database;
                let found = user.or_else(|| pair_k(a, b));
                let names = || (a.name.to_string(), b.name.to_string());
                match found {
                    Some((k, source)) => {
                        // A value the caller gives is not the one that was scored.
                        let scored = known && !matches!(source, PairSource::Given | PairSource::SameCompound);
                        let error = if scored { score(a.cas, b.cas) } else { None };
                        if let Some(e) = error.filter(|e| *e > REFUSE_ABOVE && source.estimate().is_some()) {
                            poor.push((names().0, names().1, e));
                        }
                        let hydrogen = a.cas == HYDROGEN || b.cas == HYDROGEN;
                        pairs.push(LkpPair {
                            i,
                            j,
                            k,
                            source,
                            error,
                            hydrogen,
                        });
                    }
                    None => missing.push(names()),
                }
            }
        }
        if !missing.is_empty() {
            return Err(LkpError::Pairs(missing));
        }
        if !poor.is_empty() {
            return Err(LkpError::Poor(poor));
        }
        let names = compounds.iter().map(|c| c.name.to_string()).collect();
        Ok(Self::build(consts, pairs, names)?)
    }

    /// From constants and one K_ij for every pair i < j; a missing pair is an error.
    pub fn new(consts: Vec<LkpConstants>, pairs: Vec<LkpPair>) -> Result<Self, LkpError> {
        let names: Vec<String> = (0..consts.len()).map(|i| format!("component {}", i + 1)).collect();
        let mut missing = Vec::new();
        for i in 0..consts.len() {
            for j in i + 1..consts.len() {
                if !pairs.iter().any(|p| (p.i, p.j) == (i, j) || (p.j, p.i) == (i, j)) {
                    missing.push((names[i].clone(), names[j].clone()));
                }
            }
        }
        if !missing.is_empty() {
            return Err(LkpError::Pairs(missing));
        }
        Ok(Self::build(consts, pairs, names)?)
    }

    fn build(consts: Vec<LkpConstants>, pairs: Vec<LkpPair>, names: Vec<String>) -> Result<Self, ThermoError> {
        let n = consts.len();
        if n == 0 {
            return Err(ThermoError::InvalidInput {
                what: "number of components",
                value: 0.0,
            });
        }
        for c in &consts {
            for (what, v, ok) in [
                ("critical temperature, K", c.tc, c.tc > 0.0),
                ("critical pressure, Pa", c.pc, c.pc > 0.0),
                // Z_c = 0.2905 - 0.085 omega must stay positive.
                ("acentric factor", c.omega, c.omega < 3.0),
            ] {
                if !(v.is_finite() && ok) {
                    return Err(ThermoError::InvalidInput { what, value: v });
                }
            }
        }
        let mut k = DenseMatrix::identity(n);
        for p in &pairs {
            if p.i == p.j || p.i >= n || p.j >= n || !(p.k.is_finite() && p.k > 0.0) {
                return Err(ThermoError::InvalidInput {
                    what: "K_ij",
                    value: p.k,
                });
            }
            k[(p.i, p.j)] = p.k;
            k[(p.j, p.i)] = p.k;
        }
        let omegas: Vec<f64> = consts.iter().map(LkpConstants::effective_omega).collect();
        let plain: Vec<_> = consts.iter().zip(&omegas).map(|(c, w)| (c.tc, c.pc, *w)).collect();
        let quantum: Vec<_> = consts.iter().map(|c| c.quantum).collect();
        // Without a quantum gas the temperature given here is not used.
        let fixed = quantum
            .iter()
            .all(Option::is_none)
            .then(|| Pairs::new(1.0, &plain, &quantum, &k));
        Ok(Self {
            consts,
            omegas,
            plain,
            quantum,
            pairs,
            k,
            fixed,
            names,
        })
    }

    pub fn len(&self) -> usize {
        self.consts.len()
    }

    pub fn is_empty(&self) -> bool {
        self.consts.is_empty()
    }

    /// Every K_ij in use, with its source.
    pub fn pairs(&self) -> &[LkpPair] {
        &self.pairs
    }

    fn matrices(&self, t: f64) -> Cow<'_, Pairs> {
        match &self.fixed {
            Some(p) => Cow::Borrowed(p),
            None => Cow::Owned(Pairs::new(t, &self.plain, &self.quantum, &self.k)),
        }
    }

    fn check(&self, t: f64, p: f64, x: &[f64]) -> Result<(), ThermoError> {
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
        if let Some(&bad) = x.iter().find(|v| !(v.is_finite() && **v >= 0.0)) {
            return Err(ThermoError::InvalidInput {
                what: "mole fraction",
                value: bad,
            });
        }
        let sum: f64 = x.iter().sum();
        if !((sum - 1.0).abs() <= 1e-10) {
            return Err(ThermoError::InvalidInput {
                what: "sum of mole fractions",
                value: sum,
            });
        }
        Ok(())
    }

    /// Pseudo-critical temperature (K), pressure (Pa) and acentric factor of `x` at `t` (Eq. 9 to 14).
    pub fn pseudo_critical(&self, t: f64, x: &[f64]) -> Critical {
        let mix = Mix::new(&self.matrices(t), &self.omegas, x);
        Critical {
            tc: mix.tc,
            pc: mix.pc,
            omega: mix.omega,
        }
    }

    fn solve(&self, pairs: &Pairs, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<State, ThermoError> {
        self.check(t, p, x)?;
        let mix = Mix::new(pairs, &self.omegas, x);
        let (tr, pr) = (t / mix.tc, p / mix.pc);
        let roots = |side| (SIMPLE.density(tr, pr, side), REFERENCE.density(tr, pr, side));
        let at = |r0: f64, r1: f64| {
            let q0 = SIMPLE.at(tr, pr, r0);
            let w = REFERENCE.at(tr, pr, r1).plus(-1.0, q0);
            let slope = Reduced {
                f: w.f / OMEGA_REF,
                z: w.z / OMEGA_REF,
                f_a: w.f_a / OMEGA_REF,
                f_b: w.f_b / OMEGA_REF,
                f_aa: w.f_aa / OMEGA_REF,
                f_ab: w.f_ab / OMEGA_REF,
                f_bb: w.f_bb / OMEGA_REF,
            };
            (q0.plus(mix.omega, slope), slope)
        };
        let vapour = roots(Side::Vapour);
        let both = |r: (Option<f64>, Option<f64>)| r.0.zip(r.1).map(|(a, b)| at(a, b));
        if tr >= 1.0 {
            let (m, w) = both(vapour).ok_or(ThermoError::NoRoot { t, p })?;
            let sides = Sides {
                vapour: true,
                liquid: false,
                incomplete: false,
                used: Side::Vapour,
            };
            return Ok(State { mix, m, w, sides });
        }
        let liquid = roots(Side::Liquid);
        let (v, l) = (both(vapour), both(liquid));
        let mut sides = Sides {
            vapour: v.is_some(),
            liquid: l.is_some(),
            incomplete: vapour.0.is_some() != vapour.1.is_some() || liquid.0.is_some() != liquid.1.is_some(),
            used: Side::Vapour,
        };
        let (used, (m, w)) = match (v, l, root) {
            (Some(v), Some(l), RootChoice::MinGibbs) if l.0.f < v.0.f => (Side::Liquid, l),
            (Some(_), Some(l), RootChoice::Liquid) => (Side::Liquid, l),
            (Some(v), _, _) => (Side::Vapour, v),
            (None, Some(l), _) => (Side::Liquid, l),
            // Neither side has both fluids: a gap in Pr of at most 0.16 %, between Tr 0.9956 and 1.
            (None, None, _) => return Err(ThermoError::NoRoot { t, p }),
        };
        sides.used = used;
        Ok(State { mix, m, w, sides })
    }

    /// Which sides exist at a state and which one an evaluation with `root` uses. An evaluation with a side that does not
    /// exist gives the other one, as a cubic with one root does; this says so.
    pub fn sides(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Sides, ThermoError> {
        Ok(self.solve(&self.matrices(t), t, p, x, root)?.sides)
    }

    fn phase_eval(t: f64, p: f64, s: &State, root: RootChoice) -> PhaseEval {
        let ln_phi = (0..s.mix.tau_n.len())
            .map(|i| s.m.f - s.m.f_a * s.mix.tau_n[i] - s.m.f_b * s.mix.pi_n[i] + s.w.f * s.mix.omega_n[i])
            .collect();
        PhaseEval {
            z: s.m.z,
            v: s.m.z * R * t / p,
            ln_phi,
            // What the flashes read from a cubic: 3 when a vapour and a liquid root exist.
            n_roots: if s.sides.vapour && s.sides.liquid { 3 } else { 1 },
            root,
        }
    }

    /// (dv/dT at constant P, dv/dP at constant T).
    fn volume_slopes(t: f64, p: f64, s: &State) -> (f64, f64) {
        // Z by ln T at constant P: through Tr and Pr.
        let z_t = s.m.f_ab * (1.0 - s.mix.tau_t) - s.m.f_bb * s.mix.pi_t;
        (R / p * (s.m.z + z_t), R * t / (p * p) * (s.m.f_bb - s.m.z))
    }

    /// ln phi of the mixture as a whole, sum x_i ln phi_i.
    pub fn ln_phi_mixture(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<f64, ThermoError> {
        Ok(self.solve(&self.matrices(t), t, p, x, root)?.m.f)
    }

    /// Whether the package holds at a final state, with its warnings; `Err` refuses the state, naming the limit. `x` one
    /// phase of the result.
    pub fn state_notes(&self, t: f64, p: f64, x: &[f64]) -> Result<Vec<String>, ThermoError> {
        let s = self.solve(&self.matrices(t), t, p, x, RootChoice::MinGibbs)?;
        let (tr, pr) = (t / s.mix.tc, p / s.mix.pc);
        if !(tr >= TR_RANGE.0 && tr <= TR_RANGE.1) {
            return Err(ThermoError::InvalidInput {
                what: "temperature for Lee-Kesler-Plocker (T / Tc of the mixture must be 0.3 to 4), T / Tc",
                value: tr,
            });
        }
        if !(pr <= PR_MAX) {
            return Err(ThermoError::InvalidInput {
                what: "pressure for Lee-Kesler-Plocker (P / Pc of the mixture must be at most 10), P / Pc",
                value: pr,
            });
        }
        let mut notes = Vec::new();
        if s.mix.omega > OMEGA_WARN {
            notes.push(format!(
                "{NAME}: the acentric factor of the mixture is {:.2}; above {OMEGA_WARN} the method extrapolates far \
                 beyond n-octane (0.40), its reference fluid",
                s.mix.omega
            ));
        }
        let within = |v: f64, (lo, hi): (f64, f64)| v >= lo && v <= hi;
        if s.sides.incomplete || (within(tr, NEAR_CRITICAL_TR) && within(pr, NEAR_CRITICAL_PR)) {
            notes.push(format!(
                "{NAME}: near the critical point of the mixture (T / Tc {tr:.3}, P / Pc {pr:.3}) the method is not reliable"
            ));
        }
        let estimated: Vec<String> = self
            .pairs
            .iter()
            .filter(|q| x[q.i] > 0.0 && x[q.j] > 0.0)
            .filter_map(|q| {
                let label = q.source.estimate()?;
                let quality = match q.error {
                    Some(e) if e > WARN_ABOVE => format!(", bubble pressure {e:.0} % off on measured data"),
                    Some(_) => String::new(),
                    // The curve of Figure 10 rests on 86 pairs of Table I; the others on 8 to 13.
                    None if q.source == PairSource::Figure10 => String::new(),
                    None if q.hydrogen => format!(", not tested; {HYDROGEN_PAIRS}"),
                    None => ", not tested".to_string(),
                };
                Some(format!("{} + {} ({label}{quality})", self.names[q.i], self.names[q.j]))
            })
            .collect();
        if !estimated.is_empty() {
            notes.push(format!(
                "{NAME}: K_ij estimated by Plocker et al. (1978) for {}",
                estimated.join(", ")
            ));
        }
        for q in &self.pairs {
            if q.hydrogen && q.source == PairSource::TableI && q.error.is_none() && x[q.i] > 0.0 && x[q.j] > 0.0 {
                notes.push(format!(
                    "{NAME}: the K_ij of {} + {} printed by Plocker et al. (1978) is not tested; {HYDROGEN_PAIRS}",
                    self.names[q.i], self.names[q.j]
                ));
            }
            let Some(e) = q.error.filter(|e| *e > WARN_ABOVE && q.source.estimate().is_none()) else {
                continue;
            };
            if x[q.i] > 0.0 && x[q.j] > 0.0 {
                let (a, b) = (&self.names[q.i], &self.names[q.j]);
                let of = if q.source == PairSource::Fitted {
                    "fitted to other measured data"
                } else {
                    "printed by Plocker et al. (1978)"
                };
                notes.push(if e > REFUSE_ABOVE && q.hydrogen {
                    format!(
                        "{NAME}: {a} + {b} is more than 20 % off: do not use its bubble points or the hydrogen dissolved in \
                         the liquid (measured bubble pressure {e:.0} % off with the K_ij {of}; Peng-Robinson is no better)"
                    )
                } else if e > REFUSE_ABOVE {
                    format!(
                        "{NAME}: {a} + {b} is more than 20 % off: use Peng-Robinson for its bubble points (measured bubble \
                         pressure {e:.0} % off with the K_ij {of})"
                    )
                } else {
                    format!(
                        "{NAME}: the bubble pressure of {a} + {b} is {e:.0} % off on measured data with the K_ij {of}"
                    )
                });
            }
        }
        Ok(notes)
    }

    fn no_helmholtz(what: &'static str, v: f64) -> ThermoError {
        ThermoError::InvalidInput { what, value: v }
    }
}

impl ThermoModel for LkpEos {
    fn n_components(&self) -> usize {
        self.len()
    }

    /// The database constants, also of hydrogen and helium: what the Wilson estimate needs.
    fn critical(&self, i: usize) -> Critical {
        let c = &self.consts[i];
        Critical {
            tc: c.tc,
            pc: c.pc,
            omega: c.omega,
        }
    }

    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        let s = self.solve(&self.matrices(t), t, p, x, root)?;
        Ok(Self::phase_eval(t, p, &s, root))
    }

    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        let pairs = self.matrices(t);
        let s = self.solve(&pairs, t, p, x, root)?;
        let d2 = s.mix.second(&pairs, &self.omegas, x);
        let n = self.len();
        let (m, w, mix) = (&s.m, &s.w, &s.mix);
        // a = ln Tr and b = ln Pr by ln T.
        let (a_t, b_t) = (1.0 - mix.tau_t, -mix.pi_t);
        // n df_u/dn_i for u = a, b, omega.
        let by_n = |i: usize| {
            let (a, b, o) = (-mix.tau_n[i], -mix.pi_n[i], mix.omega_n[i]);
            (
                m.f_a * a + m.f_b * b + w.f * o,
                m.f_aa * a + m.f_ab * b + w.f_a * o,
                m.f_ab * a + m.f_bb * b + w.f_b * o,
                w.f_a * a + w.f_b * b,
            )
        };
        let rows: Vec<_> = (0..n).map(by_n).collect();
        let f_t = m.f_a * a_t + m.f_b * b_t;
        let dlnphi_dt = (0..n)
            .map(|i| (f_t + rows[i].1 * a_t + rows[i].2 * b_t - m.f_a * d2.tau_nt[i] - m.f_b * d2.pi_nt[i]) / t)
            .collect();
        let dlnphi_dp = (0..n).map(|i| (m.f_b + rows[i].2) / p).collect();
        let mut dn = DenseMatrix::zeros(n);
        for i in 0..n {
            for j in 0..n {
                dn[(i, j)] = rows[i].0 + rows[j].0 - rows[i].1 * mix.tau_n[j] - rows[i].2 * mix.pi_n[j]
                    + rows[i].3 * mix.omega_n[j]
                    - m.f_a * d2.tau_nn[(i, j)]
                    - m.f_b * d2.pi_nn[(i, j)]
                    + w.f * d2.omega_nn[(i, j)];
            }
        }
        let (dv_dt, dv_dp) = Self::volume_slopes(t, p, &s);
        Ok((
            Self::phase_eval(t, p, &s, root),
            PhaseDerivs {
                dlnphi_dt,
                dlnphi_dp,
                dlnphi_dn: dn,
                dv_dt,
                dv_dp,
            },
        ))
    }

    /// H from f by temperature, S from H and f, Cp from H. Cv follows from Cp and the model's own volume, so that
    /// Cp - Cv, the speed of sound and the Joule-Thomson coefficient agree with each other; Eq. 13 of [LK75], mixed
    /// between the two fluids, would not.
    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        let pairs = self.matrices(t);
        let s = self.solve(&pairs, t, p, x, root)?;
        let (m, mix) = (&s.m, &s.mix);
        let (a_t, b_t) = (1.0 - mix.tau_t, -mix.pi_t);
        let f_t = m.f_a * a_t + m.f_b * b_t;
        let mut f_tt = m.f_aa * a_t * a_t + 2.0 * m.f_ab * a_t * b_t + m.f_bb * b_t * b_t;
        if self.fixed.is_none() {
            let d2 = mix.second(&pairs, &self.omegas, x);
            f_tt -= m.f_a * d2.tau_tt + m.f_b * d2.pi_tt;
        }
        let cp = -R * (f_t + f_tt);
        let (dv_dt, dv_dp) = Self::volume_slopes(t, p, &s);
        Ok(Residual {
            h: -R * t * f_t,
            s: -R * (f_t + m.f),
            g: R * t * m.f,
            cp,
            cv: cp + R + t * dv_dt * dv_dt / dv_dp,
            dp_dt_v: -dv_dt / dv_dp,
            dp_dv_t: 1.0 / dv_dp,
        })
    }

    fn pressure(&self, _t: f64, v: f64, _x: &[f64]) -> Result<PressureEval, ThermoError> {
        Err(Self::no_helmholtz(
            "request: Lee-Kesler-Plocker has no pressure at a given volume (each phase has two volumes), m3/mol",
            v,
        ))
    }

    fn helmholtz(&self, _t: f64, v: f64, _n: &[f64]) -> Result<Helmholtz, ThermoError> {
        Err(Self::no_helmholtz(
            "request: Lee-Kesler-Plocker has no Helmholtz energy F(T, V, n) (each phase has two volumes), so no exact \
             critical point; volume, m3",
            v,
        ))
    }

    /// The equation has no covolume. This is the scale the flashes compare the packing of two phases with, and nothing
    /// else: Peng-Robinson's 0.0778 R Tc / Pc at the pseudo-critical constants (of hydrogen and helium the classical ones).
    fn covolume(&self, x: &[f64]) -> f64 {
        // The effective constants tend to the classical ones as T grows.
        let c = self.pseudo_critical(1e9, x);
        0.077_796 * R * c.tc / c.pc
    }

    /// Below the pseudo-critical temperature the side of the root; from it, vapour.
    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        Ok(match self.sides(t, p, x, root)?.used {
            Side::Vapour => PhaseLabel::Vapour,
            Side::Liquid => PhaseLabel::Liquid,
        })
    }
}

/// The terms Lee and Kesler tabulate in Tables 5 to 14: `[Z, (H - H*) / (R Tc), (S - S*) / R at equal P,
/// ln(f/P), (Cp - Cp*) / R]` of the simple fluid and of the deviation term, with both fluids on one side. `None` when a
/// fluid lacks that side.
pub fn reduced_terms(tr: f64, pr: f64, side: Side) -> Option<([f64; 5], [f64; 5])> {
    let of = |q: Reduced| [q.z, -q.f_a * tr, -q.f_a - q.f, q.f, -q.f_a - q.f_aa];
    let q0 = of(SIMPLE.at(tr, pr, SIMPLE.density(tr, pr, side)?));
    let q1 = of(REFERENCE.at(tr, pr, REFERENCE.density(tr, pr, side)?));
    let mut dev = [0.0; 5];
    for (d, (a, b)) in dev.iter_mut().zip(q0.iter().zip(&q1)) {
        *d = (b - a) / OMEGA_REF;
    }
    Some((q0, dev))
}
