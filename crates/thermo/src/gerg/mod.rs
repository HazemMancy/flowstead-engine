//! GERG-2008 for natural gases (task K3, D184; docs/PACKAGES-DESIGN.md 4; THERMO-DESIGN 6B).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Kunz, O., Wagner, W., J. Chem. Eng. Data 57 (2012) 3032-3091, Eq. 8 to 17. The residual Helmholtz energy with mole
//! numbers n, their sum N, u = ln delta and v = ln tau:
//!
//! ```text
//! F(T, V, n) = sum_i n_i a_i(delta, tau) + (1/N) sum_(i<j) n_i n_j F_ij a_ij(delta, tau)
//! delta = W / (N V),  W = N^2 / rho_r(x)        tau = S / (N^2 T),  S = N^2 T_r(x)
//! ```
//!
//! W and S are homogeneous of degree 2 in n ([`reducing`]), so F needs no constraint on mole fractions, and its derivatives
//! by n_i are partial derivatives. They are those of Tables B3 to B9.
//!
//! The model has its own gas constant (Eq. 13), used for everything inside it. It is a residual model: the ideal gas of
//! Table A1 is not used, the caller adds the engine's.
//!
//! An evaluation may pass outside the range of the equation, because a flash does on its way. The caller asks
//! [`GergEos::state_notes`] for the final state.

mod density;
mod reducing;
mod tables;
mod terms;

use crate::ThermoError;
use crate::cubic::{RootChoice, multiphase_trial_flags};
use crate::helmholtz::{Helmholtz, PhaseDerivs, PressureEval};
use crate::label::PhaseLabel;
use crate::model::{Critical, ThermoModel};
use crate::phase::{PhaseEval, Residual};
use core::fmt;
use fs_components::{ComponentSet, Origin};
use fs_numerics::{DenseMatrix, math};
use reducing::{Pair, Quadratic};
use tables::{DEPARTURES, FACTORS, FLUIDS, REDUCING};
use terms::{Basis, Coefficient, Isotherm, Reduced, TauPowers};

/// The name of the package in every message.
pub const NAME: &str = "GERG-2008";

/// The gas constant of the model, J/(mol K) (Eq. 13).
pub const R_GERG: f64 = 8.314472;

/// Section 4.3: the normal range, K and Pa (pressure from zero).
pub const NORMAL_T: (f64, f64) = (90.0, 450.0);
pub const NORMAL_P: f64 = 35e6;
/// The extended range. Outside it a state is refused.
pub const EXTENDED_T: (f64, f64) = (60.0, 700.0);
pub const EXTENDED_P: f64 = 70e6;

const WATER: &str = "7732-18-5";

/// Temperature steps of the isobaric search of THERMO-DESIGN 4.5 rule 2, as in `label`.
const HIGH_T_STEPS: usize = 32;

/// Why the package cannot be built for a list of compounds.
#[derive(Debug, Clone, PartialEq)]
pub enum GergError {
    /// Compounds the model has no equation for.
    Compounds(Vec<String>),
    Input(ThermoError),
}

impl fmt::Display for GergError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Compounds(names) => write!(
                f,
                "{NAME} has no equation for {}. Use Peng-Robinson, or lump C11 and heavier into n-decane yourself: the \
                 engine does not do it silently",
                names.join(", ")
            ),
            Self::Input(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for GergError {}

impl From<ThermoError> for GergError {
    fn from(e: ThermoError) -> Self {
        Self::Input(e)
    }
}

/// A pair with a departure function.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Departure {
    i: usize,
    j: usize,
    /// F_ij.
    f: f64,
    /// Index of [`GergEos::functions`].
    function: usize,
}

/// GERG-2008 for a fixed list of compounds.
#[derive(Debug, Clone, PartialEq)]
pub struct GergEos {
    /// Index of each compound in [`FLUIDS`].
    fluids: Vec<usize>,
    /// 1/rho_c (m3/mol) and Tc with their pairs.
    volume: Quadratic,
    temperature: Quadratic,
    departures: Vec<Departure>,
    /// The departure functions in use, indices of [`DEPARTURES`].
    functions: Vec<usize>,
    critical: Vec<Critical>,
    multiphase_trial: Vec<bool>,
    water: Option<usize>,
}

/// The terms of one T and n.
struct Mix {
    nt: f64,
    /// W, S and their first derivatives.
    w: (f64, Vec<f64>),
    s: (f64, Vec<f64>),
    tau: f64,
    /// All compounds' coefficients, one after the other; compound i has `ends[i - 1]..ends[i]`.
    pure: Vec<Coefficient>,
    ends: Vec<usize>,
    functions: Vec<Vec<Coefficient>>,
    iso: Isotherm,
}

impl Mix {
    /// rho_r, mol/m3.
    fn rho_r(&self) -> f64 {
        self.nt * self.nt / self.w.0
    }

    fn compound(&self, i: usize) -> &[Coefficient] {
        let start = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.pure[start..self.ends[i]]
    }
}

/// G(u, v, n) = F at a delta, with what its derivatives by n need.
struct Parts {
    /// G and its derivatives by u and v.
    g: Reduced,
    /// dG/dn_i at fixed u, v, and its derivatives by u and v.
    by_n: Vec<Reduced>,
    /// The departure functions, and sum_j n_j F_ij a_ij of every compound.
    a_ij: Vec<Reduced>,
    e_i: Vec<Reduced>,
    /// sum_(i<j) n_i n_j F_ij a_ij.
    e: Reduced,
}

/// One solved state of one mole.
struct State {
    mix: Mix,
    delta: f64,
    v: f64,
    z: f64,
    n_roots: u8,
    /// The branch the root is on; `None` when the isotherm has no branches.
    branch: Option<PhaseLabel>,
    /// The root lies between the branches ([`density`]).
    middle: bool,
}

fn invalid(what: &'static str, value: f64) -> ThermoError {
    ThermoError::InvalidInput { what, value }
}

fn positive(what: &'static str, value: f64) -> Result<(), ThermoError> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(invalid(what, value))
    }
}

impl GergEos {
    /// For the compounds of `set`. Every compound must be one of the 21 of the model; the others are named in the error,
    /// whatever their amount will be.
    pub fn from_set(set: &ComponentSet) -> Result<Self, GergError> {
        let mut fluids = Vec::with_capacity(set.len());
        let mut refused = Vec::new();
        for c in set.iter() {
            let found = (c.origin == Origin::Database)
                .then(|| FLUIDS.iter().position(|f| f.cas == c.cas))
                .flatten();
            match found {
                Some(k) => fluids.push(k),
                None => refused.push(c.name.to_string()),
            }
        }
        if !refused.is_empty() {
            return Err(GergError::Compounds(refused));
        }
        let critical = set
            .iter()
            .map(|c| Critical {
                tc: c.tc.value,
                pc: c.pc.value,
                omega: c.omega.value,
            })
            .collect();
        Ok(Self::build(fluids, critical, multiphase_trial_flags(set))?)
    }

    /// For compounds given by CAS number, each with the critical constants the flashes estimate K-values from. A compound
    /// may be given more than once, for tests; its parts behave as one only where every beta is 1 (D184).
    pub fn from_cas(compounds: &[(&str, Critical)]) -> Result<Self, GergError> {
        let find = |cas: &str| FLUIDS.iter().position(|f| f.cas == cas);
        let refused: Vec<String> = compounds
            .iter()
            .filter(|(cas, _)| find(cas).is_none())
            .map(|(cas, _)| (*cas).to_string())
            .collect();
        if !refused.is_empty() {
            return Err(GergError::Compounds(refused));
        }
        let fluids: Vec<usize> = compounds.iter().filter_map(|(cas, _)| find(cas)).collect();
        let trial = compounds.iter().map(|(cas, _)| *cas == WATER).collect();
        Ok(Self::build(fluids, compounds.iter().map(|c| c.1).collect(), trial)?)
    }

    fn build(fluids: Vec<usize>, critical: Vec<Critical>, multiphase_trial: Vec<bool>) -> Result<Self, ThermoError> {
        let n = fluids.len();
        if n == 0 {
            return Err(invalid("number of components", 0.0));
        }
        for c in &critical {
            positive("critical temperature, K", c.tc)?;
            positive("critical pressure, Pa", c.pc)?;
        }
        let v = |k: usize| 1e-3 / FLUIDS[k].rho_c;
        let mut volume = Quadratic {
            pure: fluids.iter().map(|&k| v(k)).collect(),
            pairs: Vec::new(),
        };
        let mut temperature = Quadratic {
            pure: fluids.iter().map(|&k| FLUIDS[k].tc).collect(),
            pairs: Vec::new(),
        };
        let (mut departures, mut functions) = (Vec::new(), Vec::new());
        for p in 0..n {
            for q in p + 1..n {
                // The tables have the pair in one order only: beta belongs to it.
                let (i, j) = if fluids[p] <= fluids[q] { (p, q) } else { (q, p) };
                let (a, b) = (fluids[i], fluids[j]);
                let (bv, gv, bt, gt) = REDUCING
                    .iter()
                    .find(|r| (usize::from(r.i), usize::from(r.j)) == (a, b))
                    .map_or((1.0, 1.0, 1.0, 1.0), |r| (r.beta_v, r.gamma_v, r.beta_t, r.gamma_t));
                let root = math::cbrt(v(a)) + math::cbrt(v(b));
                let (v_ij, t_ij) = if a == b {
                    (v(a), FLUIDS[a].tc)
                } else {
                    (0.125 * root * root * root, (FLUIDS[a].tc * FLUIDS[b].tc).sqrt())
                };
                volume.pairs.push(Pair {
                    i,
                    j,
                    c: 2.0 * bv * gv * v_ij,
                    b2: bv * bv,
                });
                temperature.pairs.push(Pair {
                    i,
                    j,
                    c: 2.0 * bt * gt * t_ij,
                    b2: bt * bt,
                });
                let factor = FACTORS.iter().find(|f| (usize::from(f.0), usize::from(f.1)) == (a, b));
                if let Some(&(_, _, f, k)) = factor {
                    let k = usize::from(k);
                    let function = functions.iter().position(|q| *q == k).unwrap_or_else(|| {
                        functions.push(k);
                        functions.len() - 1
                    });
                    departures.push(Departure { i, j, f, function });
                }
            }
        }
        Ok(Self {
            water: fluids.iter().position(|&k| FLUIDS[k].cas == WATER),
            fluids,
            volume,
            temperature,
            departures,
            functions,
            critical,
            multiphase_trial,
        })
    }

    pub fn len(&self) -> usize {
        self.fluids.len()
    }

    pub fn is_empty(&self) -> bool {
        self.fluids.is_empty()
    }

    fn check(&self, t: f64, n: &[f64]) -> Result<f64, ThermoError> {
        positive("temperature, K", t)?;
        if n.len() != self.len() {
            return Err(invalid("composition length", n.len() as f64));
        }
        let mut sum = 0.0;
        for &ni in n {
            if !(ni.is_finite() && ni >= 0.0) {
                return Err(invalid("mole number", ni));
            }
            sum += ni;
        }
        positive("sum of mole numbers", sum)?;
        Ok(sum)
    }

    /// The reducing density (mol/m3) and temperature (K) of a composition, Eq. 16 and 17.
    pub fn reducing(&self, x: &[f64]) -> Result<(f64, f64), ThermoError> {
        let nt = self.check(1.0, x)?;
        let (w, s) = (self.volume.first(x).0, self.temperature.first(x).0);
        Ok((nt * nt / w, s / (nt * nt)))
    }

    /// `by_v`: the isotherm of the derivative by ln tau.
    fn mix(&self, t: f64, n: &[f64], nt: f64, by_v: bool) -> Mix {
        let (w, s) = (self.volume.first(n), self.temperature.first(n));
        let tau = s.0 / (nt * nt * t);
        let powers = TauPowers::new(tau, !self.functions.is_empty());
        let (mut pure, mut ends) = (Vec::with_capacity(16 * n.len()), Vec::with_capacity(n.len()));
        for &k in &self.fluids {
            terms::pure(FLUIDS[k].terms, &powers, &mut pure);
            ends.push(pure.len());
        }
        let functions: Vec<_> = self
            .functions
            .iter()
            .map(|&k| terms::departure(DEPARTURES[k], &powers))
            .collect();
        let mut mix = Mix {
            nt,
            w,
            s,
            tau,
            pure,
            ends,
            functions,
            iso: Isotherm::new(),
        };
        let mut iso = Isotherm::new();
        for (i, ni) in n.iter().enumerate() {
            if *ni > 0.0 {
                iso.add(ni / nt, mix.compound(i), by_v);
            } else {
                iso.mark(mix.compound(i));
            }
        }
        for (k, f) in mix.functions.iter().enumerate() {
            let mut share = 0.0;
            for d in self.departures.iter().filter(|d| d.function == k) {
                share += n[d.i] * n[d.j] * d.f / (nt * nt);
            }
            iso.add(share, f, by_v);
        }
        mix.iso = iso;
        mix
    }

    fn parts(&self, m: &Mix, n: &[f64], delta: f64, second: bool) -> Parts {
        let basis = Basis::new(delta, m.iso.used());
        let sum = |c: &[Coefficient]| if second { basis.sum(c) } else { basis.first(c) };
        let a_ij: Vec<Reduced> = m.functions.iter().map(|f| sum(f)).collect();
        let mut e_i = vec![Reduced::default(); n.len()];
        let mut e = Reduced::default();
        for d in &self.departures {
            let a = &a_ij[d.function];
            e_i[d.i].add(n[d.j] * d.f, a);
            e_i[d.j].add(n[d.i] * d.f, a);
            e.add(n[d.i] * n[d.j] * d.f, a);
        }
        let mut g = Reduced::default();
        g.add(1.0 / m.nt, &e);
        let mut by_n = Vec::with_capacity(n.len());
        for (i, ni) in n.iter().enumerate() {
            let mut a = sum(m.compound(i));
            g.add(*ni, &a);
            a.add(1.0 / m.nt, &e_i[i]);
            a.add(-1.0 / (m.nt * m.nt), &e);
            by_n.push(a);
        }
        Parts { g, by_n, a_ij, e_i, e }
    }

    /// du/dn_i and dv/dn_i at constant T and V.
    fn slopes(m: &Mix) -> (Vec<f64>, Vec<f64>) {
        let u = m.w.1.iter().map(|w| w / m.w.0 - 1.0 / m.nt).collect();
        let v = m.s.1.iter().map(|s| s / m.s.0 - 2.0 / m.nt).collect();
        (u, v)
    }

    fn helmholtz_at(&self, m: &Mix, t: f64, v: f64, n: &[f64], delta: f64) -> Helmholtz {
        let q = self.parts(m, n, delta, true);
        let (ui, vi) = Self::slopes(m);
        let (g, nt, nc) = (&q.g, m.nt, n.len());
        let (w2, s2) = (self.volume.second(n), self.temperature.second(n));
        let mut link = vec![0.0; nc * nc];
        for d in &self.departures {
            let a = d.f * q.a_ij[d.function].f / nt;
            link[d.i * nc + d.j] += a;
            link[d.j * nc + d.i] += a;
        }
        let mut f_nn = DenseMatrix::zeros(nc);
        for i in 0..nc {
            let a = &q.by_n[i];
            for j in 0..=i {
                let b = &q.by_n[j];
                let u_ij = w2[i * nc + j] / m.w.0 - m.w.1[i] * m.w.1[j] / (m.w.0 * m.w.0) + 1.0 / (nt * nt);
                let v_ij = s2[i * nc + j] / m.s.0 - m.s.1[i] * m.s.1[j] / (m.s.0 * m.s.0) + 2.0 / (nt * nt);
                let g_ij = link[i * nc + j] - (q.e_i[i].f + q.e_i[j].f) / (nt * nt) + 2.0 * q.e.f / (nt * nt * nt);
                let f = g.uu * ui[i] * ui[j]
                    + g.uv * (ui[i] * vi[j] + ui[j] * vi[i])
                    + g.vv * vi[i] * vi[j]
                    + g.u * u_ij
                    + g.v * v_ij
                    + a.u * ui[j]
                    + b.u * ui[i]
                    + a.v * vi[j]
                    + b.v * vi[i]
                    + g_ij;
                f_nn[(i, j)] = f;
                f_nn[(j, i)] = f;
            }
        }
        Helmholtz {
            f: g.f,
            f_t: -g.v / t,
            f_v: -g.u / v,
            f_n: (0..nc).map(|i| g.u * ui[i] + g.v * vi[i] + q.by_n[i].f).collect(),
            f_tt: (g.vv + g.v) / (t * t),
            f_tv: g.uv / (t * v),
            f_vv: (g.uu + g.u) / (v * v),
            f_nt: (0..nc)
                .map(|i| -(g.uv * ui[i] + g.vv * vi[i] + q.by_n[i].v) / t)
                .collect(),
            f_nv: (0..nc)
                .map(|i| -(g.uu * ui[i] + g.uv * vi[i] + q.by_n[i].u) / v)
                .collect(),
            f_nn,
        }
    }

    /// F(T, V, n) and its first and second derivatives; `v` is the total volume of the `n` moles, m3.
    pub fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        let nt = self.check(t, n)?;
        positive("volume, m3", v)?;
        let m = self.mix(t, n, nt, false);
        let delta = m.w.0 / (nt * v);
        Ok(self.helmholtz_at(&m, t, v, n, delta))
    }

    fn pressure_of(h: &Helmholtz, t: f64, v: f64, nt: f64) -> PressureEval {
        let rt = R_GERG * t;
        let p = -rt * h.f_v + nt * rt / v;
        PressureEval {
            p,
            dp_dv: -rt * h.f_vv - nt * rt / (v * v),
            dp_dt: -rt * h.f_tv + p / t,
            dp_dn: h.f_nv.iter().map(|f| -rt * f + rt / v).collect(),
        }
    }

    /// Pressure and its derivatives from T, total volume and mole numbers.
    pub fn pressure(&self, t: f64, v: f64, n: &[f64]) -> Result<PressureEval, ThermoError> {
        let nt = self.check(t, n)?;
        let h = self.helmholtz(t, v, n)?;
        Ok(Self::pressure_of(&h, t, v, nt))
    }

    fn state(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<State, ThermoError> {
        positive("pressure, Pa", p)?;
        let nt = self.check(t, x)?;
        if !((nt - 1.0).abs() <= 1e-10) {
            return Err(invalid("sum of mole fractions", nt));
        }
        let mix = self.mix(t, x, nt, false);
        let (rt, rho_r) = (R_GERG * t, mix.rho_r());
        let target = p / (rho_r * rt);
        let roots = density::roots(&mix.iso, target, mix.tau)
            .map_err(|_| invalid("density for GERG-2008 (search not converged), pressure in Pa", p))?;
        let n_roots = if roots.vapour.is_some() && roots.liquid.is_some() {
            3
        } else {
            1
        };
        let (delta, vapour) = match (roots.vapour, roots.liquid) {
            (None, None) => match roots.middle {
                Some(d) => (d, false),
                None => return Err(ThermoError::NoRoot { t, p }),
            },
            (Some(d), None) => (d, true),
            (None, Some(d)) => (d, false),
            (Some(a), Some(b)) => match root {
                RootChoice::Vapour => (a, true),
                RootChoice::Liquid => (b, false),
                RootChoice::MinGibbs => {
                    // The reduced residual Gibbs energy, alpha^r + Z - 1 - ln Z.
                    let gibbs = |d: f64| {
                        let z = target / d;
                        mix.iso.at(d)[0] + z - math::ln(z)
                    };
                    if gibbs(b) < gibbs(a) { (b, false) } else { (a, true) }
                }
            },
        };
        let v = 1.0 / (delta * rho_r);
        let branch = if roots.joined || roots.middle.is_some() {
            None
        } else if vapour {
            Some(PhaseLabel::Vapour)
        } else {
            Some(PhaseLabel::Liquid)
        };
        Ok(State {
            delta,
            v,
            z: target / delta,
            n_roots,
            branch,
            middle: roots.middle.is_some(),
            mix,
        })
    }

    fn eval_of(s: &State, f_n: &[f64], root: RootChoice) -> PhaseEval {
        let ln_z = math::ln(s.z);
        PhaseEval {
            z: s.z,
            v: s.v,
            ln_phi: f_n.iter().map(|f| f - ln_z).collect(),
            n_roots: s.n_roots,
            root,
        }
    }

    /// Z, v, ln phi at T, P, x.
    pub fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        let s = self.state(t, p, x, root)?;
        let q = self.parts(&s.mix, x, s.delta, false);
        let (ui, vi) = Self::slopes(&s.mix);
        let f_n: Vec<f64> = (0..self.len())
            .map(|i| q.g.u * ui[i] + q.g.v * vi[i] + q.by_n[i].f)
            .collect();
        Ok(Self::eval_of(&s, &f_n, root))
    }

    /// Z, v, ln phi and their derivatives at T, P, x (THERMO-DESIGN 3.5).
    pub fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        let s = self.state(t, p, x, root)?;
        let h = self.helmholtz_at(&s.mix, t, s.v, x, s.delta);
        let pe = Self::pressure_of(&h, t, s.v, 1.0);
        let (rt, nc) = (R_GERG * t, self.len());
        let vbar: Vec<f64> = pe.dp_dn.iter().map(|d| -d / pe.dp_dv).collect();
        let mut dn = DenseMatrix::zeros(nc);
        for i in 0..nc {
            for j in 0..nc {
                dn[(i, j)] = h.f_nn[(i, j)] + 1.0 + pe.dp_dn[i] * pe.dp_dn[j] / (rt * pe.dp_dv);
            }
        }
        let d = PhaseDerivs {
            dlnphi_dt: (0..nc).map(|i| h.f_nt[i] + 1.0 / t - vbar[i] * pe.dp_dt / rt).collect(),
            dlnphi_dp: vbar.iter().map(|vb| vb / rt - 1.0 / p).collect(),
            dlnphi_dn: dn,
            dv_dt: -pe.dp_dt / pe.dp_dv,
            dv_dp: 1.0 / pe.dp_dv,
        };
        Ok((Self::eval_of(&s, &h.f_n, root), d))
    }

    /// Residual properties at T, P, x (THERMO-DESIGN 3.6, through F), with the model's gas constant.
    pub fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        let s = self.state(t, p, x, root)?;
        let g = self.parts(&s.mix, x, s.delta, true).g;
        let (rt, z) = (R_GERG * t, s.z);
        let dp_dv = -rt / (s.v * s.v) * (1.0 + g.u + g.uu);
        let dp_dt = R_GERG / s.v * (1.0 + g.u - g.uv);
        let hr = rt * (g.v + z - 1.0);
        let sr = R_GERG * (g.v - g.f + math::ln(z));
        let cv = R_GERG * (g.v - g.vv);
        Ok(Residual {
            h: hr,
            s: sr,
            g: hr - t * sr,
            cp: cv - t * dp_dt * dp_dt / dp_dv - R_GERG,
            cv,
            dp_dt_v: dp_dt,
            dp_dv_t: dp_dv,
        })
    }

    /// The phase identification parameter of THERMO-DESIGN 4.5 at a solved state.
    fn phase_identification(&self, t: f64, x: &[f64], s: &State) -> f64 {
        let [_, u, uu, uuu] = s.mix.iso.at(s.delta);
        let [_, uv, uuv, _] = self.mix(t, x, s.mix.nt, true).iso.at(s.delta);
        let slope = 1.0 + u + uu;
        (2.0 * slope + uu + uuu) / slope - (slope - uv - uuv) / (1.0 + u - uv)
    }

    /// The phase identification parameter at T, P, x (THERMO-DESIGN 4.5).
    pub fn phase_identification_at(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<f64, ThermoError> {
        let s = self.state(t, p, x, root)?;
        Ok(self.phase_identification(t, x, &s))
    }

    /// Whether the density of `x` at T and P is a root between the gas and the liquid branch, used because neither reaches P
    /// (D184). It may start a flash; as a phase of a result it needs a test of stability ([`Self::state_notes`]).
    pub fn between_branches(&self, t: f64, p: f64, x: &[f64]) -> Result<bool, ThermoError> {
        Ok(self.state(t, p, x, RootChoice::MinGibbs)?.middle)
    }

    /// Whether the model holds at a final state, with its warnings; `Err` refuses the state, naming the limit. `phases`:
    /// the composition of every phase of the result. `stable`: the stability test of a composition at T and P; asked only for
    /// a phase whose root lies between the branches, which is refused unless it passes.
    pub fn state_notes(
        &self,
        t: f64,
        p: f64,
        phases: &[&[f64]],
        stable: &dyn Fn(&[f64]) -> bool,
    ) -> Result<Vec<String>, ThermoError> {
        if !(t >= EXTENDED_T.0 && t <= EXTENDED_T.1) {
            return Err(invalid("temperature for GERG-2008 (its range is 60 to 700 K), K", t));
        }
        if !(p > 0.0 && p <= EXTENDED_P) {
            return Err(invalid("pressure for GERG-2008 (its range ends at 70 MPa), Pa", p));
        }
        for x in phases {
            if self.between_branches(t, p, x)? && !stable(x) {
                return Err(invalid(
                    "phase for GERG-2008 (its density lies between the gas and the liquid branch and it is not stable), Pa",
                    p,
                ));
            }
        }
        let mut notes = Vec::new();
        if !(t >= NORMAL_T.0 && t <= NORMAL_T.1 && p <= NORMAL_P) {
            notes.push(format!(
                "{NAME}: {t:.2} K and {:.3} MPa lie outside its normal range (90 to 450 K, to 35 MPa); in the extended range \
                 its authors give 0.2 to 0.5 % for the density of a gas, instead of 0.1 %",
                p / 1e6
            ));
        }
        if let Some(w) = self.water
            && phases.iter().any(|x| x.get(w).is_some_and(|x| *x > 0.5))
        {
            notes.push(format!(
                "{NAME}: an aqueous phase forms. Water is a secondary component of the model, without functions of its own \
                 for mixtures: do not use the dissolved gases or the water content of the gas"
            ));
        }
        Ok(notes)
    }
}

impl ThermoModel for GergEos {
    fn n_components(&self) -> usize {
        self.len()
    }

    /// The database constants, for the Wilson estimate; the model's own are those of Table A5.
    fn critical(&self, i: usize) -> Critical {
        self.critical[i]
    }

    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        GergEos::eval(self, t, p, x, root)
    }

    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        GergEos::eval_with_derivs(self, t, p, x, root)
    }

    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        GergEos::residual(self, t, p, x, root)
    }

    fn pressure(&self, t: f64, v: f64, x: &[f64]) -> Result<PressureEval, ThermoError> {
        GergEos::pressure(self, t, v, x)
    }

    fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        GergEos::helmholtz(self, t, v, n)
    }

    /// The equation has no covolume. This is the scale the flashes compare the packing of two phases with, and nothing
    /// else: Peng-Robinson's.
    fn covolume(&self, x: &[f64]) -> f64 {
        let mut b = 0.0;
        for (c, xi) in self.critical.iter().zip(x) {
            b += xi * 0.077_796 * R_GERG * c.tc / c.pc;
        }
        b
    }

    /// The branch of the root where the isotherm has a gas and a liquid branch, also when only one of them reaches P. On an
    /// isotherm without branches rule 2 of THERMO-DESIGN 4.5, as for the cubics. (Rule 2 alone calls cold water a vapour:
    /// its parameter divides by dP/dT, which this model rightly has near zero there.)
    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        let at = |t: f64, root| -> Result<PhaseLabel, ThermoError> {
            let s = self.state(t, p, x, root)?;
            Ok(s.branch.unwrap_or_else(|| {
                if self.phase_identification(t, x, &s) <= 1.0 {
                    PhaseLabel::Vapour
                } else {
                    PhaseLabel::Liquid
                }
            }))
        };
        if at(t, root)? == PhaseLabel::Vapour {
            return Ok(PhaseLabel::Vapour);
        }
        let mut tpc = 0.0;
        for (c, xi) in self.critical.iter().zip(x) {
            tpc += xi * c.tc;
        }
        if t > tpc {
            for k in 1..=HIGH_T_STEPS {
                let tk = t * math::pow(tpc / t, k as f64 / HIGH_T_STEPS as f64);
                if at(tk, RootChoice::Vapour)? == PhaseLabel::Vapour {
                    return Ok(PhaseLabel::Vapour);
                }
            }
        }
        Ok(PhaseLabel::Liquid)
    }

    fn multiphase_trial(&self, i: usize) -> bool {
        self.multiphase_trial[i]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The density of NIST's test point (21 compounds, 400 K, 50 MPa) and F's own ln phi. In the library, so it runs on
    /// wasm32 too.
    #[test]
    fn nist_density_on_every_target() {
        let x = [
            0.77824, 0.02, 0.06, 0.08, 0.03, 0.003, 0.0015, 0.00165, 0.0005, 0.00215, 0.00088, 0.00024, 0.00015,
            0.00009, 0.004, 0.005, 0.002, 0.0001, 0.0025, 0.007, 0.001,
        ];
        let c = Critical {
            tc: 300.0,
            pc: 5e6,
            omega: 0.1,
        };
        let all: Vec<_> = FLUIDS.iter().map(|f| (f.cas, c)).collect();
        let m = GergEos::from_cas(&all).unwrap();
        let (e, _) = m.eval_with_derivs(400.0, 50e6, &x, RootChoice::MinGibbs).unwrap();
        assert!((1e-3 / e.v / 12.798_286_260_820_62 - 1.0).abs() < 1e-13);
        let h = m.helmholtz(400.0, e.v, &x).unwrap();
        for (f, l) in h.f_n.iter().zip(&e.ln_phi) {
            assert!((f - math::ln(e.z) - l).abs() < 1e-12);
        }
    }
}
