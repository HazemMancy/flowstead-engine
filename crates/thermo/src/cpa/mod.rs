//! Cubic-plus-association (CPA): Soave-Redlich-Kwong with hydrogen bonds (task K1, D182; THERMO-DESIGN 1.7).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The simplified form, g = 1 / (1 - 1.9 eta) with eta = b rho / 4 (Kontogeorgis et al., Fluid Phase Equilib. 158-160
//! (1999) 201; Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470, Eqs. 4 to 9). Parameter
//! sets of the 1996 form (Carnahan-Starling g) and of Peng-Robinson CPA do not belong here.
//!
//! ```text
//! F       = F_SRK(T, V, n) + sum_i n_i sum_A (ln X_Ai - X_Ai / 2 + 1/2)
//! 1/X_Ai  = 1 + (1/V) sum_j n_j sum_B X_Bj D_AiBj
//! D_AiBj  = g [exp(e_AiBj / RT) - 1] beta_AiBj b_ij,   b_ij = (b_i + b_j) / 2
//! ```
//!
//! Second derivatives follow Michelsen and Hendriks, Fluid Phase Equilib. 180 (2001) 165 (derived here from the
//! stationary form; `sites`). The SRK part is the engine's own [`CubicEos`]. A mixture in which nothing can bond is
//! computed by that model alone, to the last bit. No package, no data: parameters come from the caller.

pub mod pairs;
mod sites;
mod volume;

use crate::ThermoError;
use crate::cubic::{CubicConstants, CubicEos, EosConfig, EosFamily, KijMatrix, Mixture, QuantumGas, RootChoice};
use crate::helmholtz::{Helmholtz, PhaseDerivs, PressureEval};
use crate::label::PhaseLabel;
use crate::model::{Critical, ThermoModel};
use crate::phase::{PhaseEval, Residual};
use fs_numerics::{DenseMatrix, consts::R, math};
use sites::{Bonding, Law, Site, SiteTable};
use volume::Isotherm;

/// Temperature steps of the isobaric search of THERMO-DESIGN 4.5 rule 2, as in `label`.
const HIGH_T_STEPS: usize = 32;

/// The SRK part of one compound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Physical {
    /// The engine's SRK from the compound's critical constants.
    Srk,
    /// Fitted: a = a0 [1 + c1 (1 - sqrt(T / tc))]^2.
    Fitted {
        /// Pa m6/mol2 (1 bar L2/mol2 = 0.1).
        a0: f64,
        /// m3/mol.
        b: f64,
        c1: f64,
        /// The critical temperature the set was fitted with, K.
        tc: f64,
    },
}

/// Energy (J/mol; 1 bar L/mol = 100) and volume (beta, -) of a bond between two molecules of the compound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bond {
    pub energy: f64,
    pub beta: f64,
}

/// The bonding sites of one compound. Only a donor and an acceptor bond.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Scheme {
    /// No site.
    Inert,
    /// One donor, one acceptor (methanol, ethanol).
    TwoB(Bond),
    /// Two donors, two acceptors (water, glycols, monoethanolamine).
    FourC(Bond),
    /// One site that bonds to associating compounds only, on the side its kind allows.
    Solvating(SiteKind),
}

/// What a site gives to a bond. A donor bonds to acceptors only, an acceptor to donors only.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SiteKind {
    /// Bonds to the lone pairs (acceptors) of water, alcohols and glycols: carbon dioxide, hydrogen sulfide.
    Donor,
    /// Gives electrons, and bonds to the hydrogens (donors) of water, alcohols and glycols: aromatic rings.
    Acceptor,
}

impl Scheme {
    fn bond(&self) -> Option<Bond> {
        match self {
            Self::TwoB(b) | Self::FourC(b) => Some(*b),
            _ => None,
        }
    }

    fn solvates(&self) -> bool {
        matches!(self, Self::Solvating(_))
    }

    /// Donors and acceptors.
    fn counts(&self) -> (u8, u8) {
        match self {
            Self::Inert => (0, 0),
            Self::TwoB(_) => (1, 1),
            Self::FourC(_) => (2, 2),
            Self::Solvating(SiteKind::Donor) => (1, 0),
            Self::Solvating(SiteKind::Acceptor) => (0, 1),
        }
    }
}

/// One compound of the model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CpaCompound {
    /// The real critical constants: Wilson K-values, labels, and the SRK part of [`Physical::Srk`].
    pub critical: Critical,
    pub physical: Physical,
    pub scheme: Scheme,
    /// As [`EosConfig::quantum`]; for [`Physical::Srk`] only.
    pub quantum: Option<QuantumGas>,
    /// As [`EosConfig::multiphase_trial`].
    pub multiphase_trial: bool,
}

/// How two compounds bond with each other. The k_ij of a pair is only valid with the rule it was fitted with.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CrossRule {
    /// No bond between them.
    None,
    /// CR-1: mean energy, geometric mean of beta.
    Cr1,
    /// Elliott: D_ij = sqrt(D_i D_j).
    Elliott,
    /// The modified Elliott rule, D_ij = sqrt(D_i D_j) (1 - e) (Derawi et al., Ind. Eng. Chem. Res. 42 (2003) 1470,
    /// Table 1; triethylene glycol with water, D185). e below 1; a negative one strengthens the bond.
    ElliottModified { e: f64 },
    /// A solvating compound with an associating one: half the energy of the associating one, and this beta.
    Solvation { beta: f64 },
}

/// A pair: k_ij(T) = k0 + k1 T + k2 / T of the SRK part, and the bonding rule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CpaPair {
    pub i: usize,
    pub j: usize,
    pub kij: [f64; 3],
    pub rule: CrossRule,
}

/// The fraction of the sites of one kind that are not bonded.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiteFraction {
    pub component: usize,
    pub donor: bool,
    /// Equal sites of this kind on one molecule.
    pub count: u8,
    pub free: f64,
}

/// The CPA model for a fixed list of compounds.
#[derive(Debug, Clone, PartialEq)]
pub struct CpaEos {
    srk: CubicEos,
    critical: Vec<Critical>,
    table: SiteTable,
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

/// The (Tc, Pc, omega) for which the engine's SRK has the fitted a(T) and b: the "monomer" constants.
///
/// sqrt(a) = s0 - s1 sqrt(T) in both forms; ac = (Omega_a / Omega_b) R Tc b, so sqrt(ac) = k sqrt(Tc).
fn monomer(a0: f64, b: f64, c1: f64, tc: f64) -> Result<CubicConstants, ThermoError> {
    for (what, v) in [
        ("CPA a0, Pa m6/mol2", a0),
        ("CPA b, m3/mol", b),
        ("CPA c1", c1),
        ("CPA reference temperature, K", tc),
    ] {
        positive(what, v)?;
    }
    let (_, _, oa, ob) = EosFamily::Srk.constants();
    let k = (oa / ob * R * b).sqrt();
    let s0 = a0.sqrt() * (1.0 + c1);
    let s1 = a0.sqrt() * c1 / tc.sqrt();
    let root = s0 / (k + s1);
    let m = s1 / k;
    // m = 0.480 + 1.574 w - 0.176 w^2, the lower root.
    let disc = 1.574 * 1.574 - 4.0 * 0.176 * (m - 0.480);
    if !(disc >= 0.0) {
        return Err(invalid("CPA c1 (alpha slope beyond the SRK form)", c1));
    }
    let omega = 2.0 * (m - 0.480) / (1.574 + disc.sqrt());
    Ok(CubicConstants {
        tc: root * root,
        pc: ob * R * root * root / b,
        omega,
        water: false,
    })
}

/// One solved state of a mixture with bonds.
struct State {
    mix: Mixture,
    v: f64,
    z: f64,
    n_roots: u8,
    bonds: Bonding,
    ln_phi: Vec<f64>,
}

impl CpaEos {
    /// Every pair of compounds that both have sites, one of them associating, must be given: there is no default
    /// rule. Other pairs not given have k_ij = 0.
    pub fn new(compounds: &[CpaCompound], pairs: &[CpaPair]) -> Result<Self, ThermoError> {
        let n = compounds.len();
        let mut consts = Vec::with_capacity(n);
        for c in compounds {
            consts.push(match c.physical {
                Physical::Srk => CubicConstants {
                    tc: c.critical.tc,
                    pc: c.critical.pc,
                    omega: c.critical.omega,
                    water: false,
                },
                Physical::Fitted { a0, b, c1, tc } => {
                    if c.quantum.is_some() {
                        return Err(invalid("quantum-gas constants with a fitted set, b", b));
                    }
                    monomer(a0, b, c1, tc)?
                }
            });
            positive("critical temperature, K", c.critical.tc)?;
            positive("critical pressure, Pa", c.critical.pc)?;
            if let Some(b) = c.scheme.bond() {
                positive("association energy, J/mol", b.energy)?;
                positive("association volume", b.beta)?;
            }
        }
        let mut config = EosConfig::new(EosFamily::Srk, n);
        config.kij = KijMatrix::zero(n);
        let mut rules: Vec<Option<CrossRule>> = vec![None; n * n];
        for p in pairs {
            config.kij.set(p.i, p.j, p.kij[0], p.kij[1], p.kij[2])?;
            if rules[p.i * n + p.j].is_some() {
                return Err(invalid("CPA pair given twice, index", p.i as f64));
            }
            rules[p.i * n + p.j] = Some(p.rule);
            rules[p.j * n + p.i] = Some(p.rule);
        }
        config.quantum = compounds.iter().map(|c| c.quantum).collect();
        config.multiphase_trial = compounds.iter().map(|c| c.multiphase_trial).collect();
        let srk = CubicEos::new(consts, config)?;
        let table = Self::sites_of(compounds, &rules, &srk)?;
        Ok(Self {
            srk,
            critical: compounds.iter().map(|c| c.critical).collect(),
            table,
        })
    }

    fn sites_of(
        compounds: &[CpaCompound],
        rules: &[Option<CrossRule>],
        srk: &CubicEos,
    ) -> Result<SiteTable, ThermoError> {
        let n = compounds.len();
        let mut table = SiteTable::default();
        // Donor and acceptor entry of each compound.
        let mut entry = vec![(None, None); n];
        for (i, c) in compounds.iter().enumerate() {
            let (d, a) = c.scheme.counts();
            let mut add = |count: u8, donor: bool| {
                (count > 0).then(|| {
                    table.sites.push(Site {
                        component: i,
                        donor,
                        count,
                    });
                    table.sites.len() - 1
                })
            };
            entry[i] = (add(d, true), add(a, false));
        }
        let b: Vec<f64> = (0..n)
            .map(|i| {
                let mut x = vec![0.0; n];
                x[i] = 1.0;
                srk.covolume(&x)
            })
            .collect();
        for i in 0..n {
            for j in i..n {
                let (si, sj) = (compounds[i].scheme, compounds[j].scheme);
                let rule = rules[i * n + j];
                let b_ij = 0.5 * (b[i] + b[j]);
                let law = match (si.bond(), sj.bond()) {
                    (Some(p), Some(q)) => match rule {
                        _ if i == j => Law::Exp {
                            theta: p.energy / R,
                            volume: p.beta * b[i],
                        },
                        Some(CrossRule::Cr1) => Law::Exp {
                            theta: 0.5 * (p.energy + q.energy) / R,
                            volume: (p.beta * q.beta).sqrt() * b_ij,
                        },
                        Some(CrossRule::Elliott) => {
                            Law::Geometric([(p.energy / R, p.beta * b[i]), (q.energy / R, q.beta * b[j])])
                        }
                        Some(CrossRule::ElliottModified { e }) => {
                            positive("1 - e of the modified Elliott rule", 1.0 - e)?;
                            // sqrt(D_i D_j) (1 - e): one volume times (1 - e)^2.
                            let f = (1.0 - e) * (1.0 - e);
                            Law::Geometric([(p.energy / R, p.beta * b[i] * f), (q.energy / R, q.beta * b[j])])
                        }
                        Some(CrossRule::None) => continue,
                        Some(CrossRule::Solvation { beta }) => {
                            return Err(invalid("solvation between two associating compounds, beta", beta));
                        }
                        None => return Err(invalid("CPA pair without a cross-association rule, index", j as f64)),
                    },
                    (Some(p), None) | (None, Some(p)) if si.solvates() || sj.solvates() => match rule {
                        Some(CrossRule::Solvation { beta }) => {
                            positive("solvation beta", beta)?;
                            Law::Exp {
                                theta: 0.5 * p.energy / R,
                                volume: beta * b_ij,
                            }
                        }
                        Some(CrossRule::None) => continue,
                        _ => return Err(invalid("CPA solvating pair without its beta, index", j as f64)),
                    },
                    _ => match rule {
                        None | Some(CrossRule::None) => continue,
                        Some(_) => return Err(invalid("CPA rule for a pair that cannot bond, index", j as f64)),
                    },
                };
                table.laws.push(law);
                let l = table.laws.len() - 1;
                for (p, q) in [(i, j), (j, i)] {
                    if let (Some(d), Some(a)) = (entry[p].0, entry[q].1) {
                        table.bonds.push((d, a, l));
                    }
                    if i == j {
                        break;
                    }
                }
            }
        }
        Ok(table)
    }

    pub fn len(&self) -> usize {
        self.critical.len()
    }

    pub fn is_empty(&self) -> bool {
        self.critical.is_empty()
    }

    /// The SRK part. Its constants are the fitted set's, not the compound's critical ones.
    pub fn srk(&self) -> &CubicEos {
        &self.srk
    }

    fn check(&self, t: f64, p: f64, x: &[f64]) -> Result<(), ThermoError> {
        positive("temperature, K", t)?;
        positive("pressure, Pa", p)?;
        if x.len() != self.len() {
            return Err(invalid("composition length", x.len() as f64));
        }
        let mut sum = 0.0;
        for &xi in x {
            if !(xi.is_finite() && xi >= 0.0) {
                return Err(invalid("mole fraction", xi));
            }
            sum += xi;
        }
        if !((sum - 1.0).abs() <= 1e-10) {
            return Err(invalid("sum of mole fractions", sum));
        }
        Ok(())
    }

    /// Whether anything can bond in `x`; false also for a composition of the wrong length (the caller's SRK path
    /// reports it).
    fn bonded(&self, x: &[f64]) -> bool {
        x.len() == self.len() && self.table.bonded(x)
    }

    fn state(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<State, ThermoError> {
        self.check(t, p, x)?;
        let mix = self.srk.mixture(t, x);
        let net = self.table.network(t, x);
        let mut sites = 0.0;
        for s in &self.table.sites {
            sites += f64::from(s.count) * x[s.component];
        }
        let rt = R * t;
        let iso = Isotherm {
            rt,
            a: mix.a,
            b: mix.b,
            net: &net,
            sites,
        };
        let roots = iso.roots(p)?;
        // The reduced residual Gibbs energy of one mole, F + Z - 1 - ln Z.
        let gibbs = |(v, b): &(f64, Bonding)| {
            let (y, z) = (mix.b / v, p * v / rt);
            net.f(b) - math::ln_1p(-y) - mix.a / (rt * mix.b) * math::ln_1p(y) + z - 1.0 - math::ln(z)
        };
        let n_roots = if roots.liquid.is_some() { 3 } else { 1 };
        let (v, bonds) = match (root, roots.liquid) {
            (_, None) | (RootChoice::Vapour, _) => roots.vapour,
            (RootChoice::Liquid, Some(l)) => l,
            (RootChoice::MinGibbs, Some(l)) => {
                if gibbs(&l) < gibbs(&roots.vapour) {
                    l
                } else {
                    roots.vapour
                }
            }
        };
        let z = p * v / rt;
        // F_n of SRK (THERMO-DESIGN 3.2 with d1 = 1, d2 = 0) plus that of the bonds, less ln Z.
        let y = mix.b / v;
        let head = -math::ln_1p(-y) - math::ln(z);
        let lb = math::ln_1p(y) / (mix.b * rt);
        let fb = (y / (1.0 + y) - math::ln_1p(y)) / (mix.b * mix.b * rt);
        let ln_phi = net
            .f_n(&bonds, &mix.b_i)
            .iter()
            .enumerate()
            .map(|(i, fa)| head + mix.b_i[i] * (1.0 / (v - mix.b) - mix.a * fb) - 2.0 * mix.a_i[i] * lb + fa)
            .collect();
        Ok(State {
            mix,
            v,
            z,
            n_roots,
            bonds,
            ln_phi,
        })
    }

    fn solve_bonds(&self, t: f64, v: f64, n: &[f64], b: f64) -> Result<(sites::Network<'_>, Bonding), ThermoError> {
        let net = self.table.network(t, n);
        let bonds = net.solve(1.0 / (v - sites::K * b), None)?;
        Ok((net, bonds))
    }

    /// The bonds of `n` moles in the volume `v` added to the SRK part `h`.
    fn add_bonds(&self, h: &mut Helmholtz, t: f64, v: f64, n: &[f64]) -> Result<(), ThermoError> {
        let m = self.srk.mixture(t, n);
        let (net, bonds) = self.solve_bonds(t, v, n, m.b)?;
        let a = net.second(&bonds, &m.b_i);
        let nc = self.len();
        h.f += a.f;
        h.f_t += a.f_t;
        h.f_v += a.f_v;
        h.f_tt += a.f_tt;
        h.f_tv += a.f_tv;
        h.f_vv += a.f_vv;
        for i in 0..nc {
            h.f_n[i] += a.f_n[i];
            h.f_nt[i] += a.f_nt[i];
            h.f_nv[i] += a.f_nv[i];
            for j in 0..nc {
                // Symmetric but for rounding.
                h.f_nn[(i, j)] += 0.5 * (a.f_nn[i * nc + j] + a.f_nn[j * nc + i]);
            }
        }
        Ok(())
    }

    /// F(T, V, n) and its first and second derivatives; `v` is the total volume of the `n` moles.
    pub fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        let mut h = self.srk.helmholtz(t, v, n)?;
        if self.table.bonded(n) || !self.table.touched(n).is_empty() {
            self.add_bonds(&mut h, t, v, n)?;
        }
        Ok(h)
    }

    fn pressure_of(h: &Helmholtz, t: f64, v: f64, nt: f64) -> PressureEval {
        let rt = R * t;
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
        let h = self.helmholtz(t, v, n)?;
        let mut nt = 0.0;
        for ni in n {
            nt += ni;
        }
        Ok(Self::pressure_of(&h, t, v, nt))
    }

    /// Z, v, ln phi at T, P, x.
    pub fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        if self.bonded(x) {
            let s = self.state(t, p, x, root)?;
            return Ok(PhaseEval {
                z: s.z,
                v: s.v,
                ln_phi: s.ln_phi,
                n_roots: s.n_roots,
                root,
            });
        }
        let mut e = self.srk.eval(t, p, x, root)?;
        let touched = self.table.touched(x);
        if !touched.is_empty() {
            let m = self.srk.mixture(t, x);
            let (net, bonds) = self.solve_bonds(t, e.v, x, m.b)?;
            let f = net.f_n(&bonds, &m.b_i);
            for i in touched {
                e.ln_phi[i] += f[i];
            }
        }
        Ok(e)
    }

    /// The derivatives of ln phi and of v at a solved state of one mole (THERMO-DESIGN 3.5).
    fn derivs(&self, h: &Helmholtz, t: f64, p: f64, v: f64) -> PhaseDerivs {
        let pe = Self::pressure_of(h, t, v, 1.0);
        let (rt, nc) = (R * t, self.len());
        let vbar: Vec<f64> = pe.dp_dn.iter().map(|d| -d / pe.dp_dv).collect();
        let mut dn = DenseMatrix::zeros(nc);
        for i in 0..nc {
            for j in 0..nc {
                dn[(i, j)] = h.f_nn[(i, j)] + 1.0 + pe.dp_dn[i] * pe.dp_dn[j] / (rt * pe.dp_dv);
            }
        }
        PhaseDerivs {
            dlnphi_dt: (0..nc).map(|i| h.f_nt[i] + 1.0 / t - vbar[i] * pe.dp_dt / rt).collect(),
            dlnphi_dp: vbar.iter().map(|vb| vb / rt - 1.0 / p).collect(),
            dlnphi_dn: dn,
            dv_dt: -pe.dp_dt / pe.dp_dv,
            dv_dp: 1.0 / pe.dp_dv,
        }
    }

    /// Z, v, ln phi and their derivatives at T, P, x.
    pub fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        if self.bonded(x) {
            let e = self.eval(t, p, x, root)?;
            let h = self.helmholtz(t, e.v, x)?;
            let d = self.derivs(&h, t, p, e.v);
            return Ok((e, d));
        }
        let (mut e, mut d) = self.srk.eval_with_derivs(t, p, x, root)?;
        let touched = self.table.touched(x);
        if !touched.is_empty() {
            let h = self.helmholtz(t, e.v, x)?;
            let own = self.derivs(&h, t, p, e.v);
            let ln_z = math::ln(e.z);
            for i in touched {
                e.ln_phi[i] = h.f_n[i] - ln_z;
                d.dlnphi_dt[i] = own.dlnphi_dt[i];
                d.dlnphi_dp[i] = own.dlnphi_dp[i];
                for j in 0..self.len() {
                    d.dlnphi_dn[(i, j)] = own.dlnphi_dn[(i, j)];
                    d.dlnphi_dn[(j, i)] = own.dlnphi_dn[(j, i)];
                }
            }
        }
        Ok((e, d))
    }

    /// Residual properties at T, P, x (THERMO-DESIGN 3.6, through F).
    pub fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        if !self.bonded(x) {
            return self.srk.residual(t, p, x, root);
        }
        let s = self.state(t, p, x, root)?;
        let h = self.helmholtz(t, s.v, x)?;
        let pe = Self::pressure_of(&h, t, s.v, 1.0);
        let cv = -R * t * t * h.f_tt - 2.0 * R * t * h.f_t;
        let hr = -R * t * t * h.f_t + R * t * (s.z - 1.0);
        let sr = -R * (t * h.f_t + h.f) + R * math::ln(s.z);
        Ok(Residual {
            h: hr,
            s: sr,
            g: hr - t * sr,
            cp: cv - t * pe.dp_dt * pe.dp_dt / pe.dp_dv - R,
            cv,
            dp_dt_v: pe.dp_dt,
            dp_dv_t: pe.dp_dv,
        })
    }

    /// The free fraction of every kind of site for `n` moles in the volume `v` at T.
    pub fn site_fractions(&self, t: f64, v: f64, n: &[f64]) -> Result<Vec<SiteFraction>, ThermoError> {
        // Validates T, v and n.
        self.srk.helmholtz(t, v, n)?;
        let m = self.srk.mixture(t, n);
        let (_, bonds) = self.solve_bonds(t, v, n, m.b)?;
        Ok(self
            .table
            .sites
            .iter()
            .zip(&bonds.x)
            .map(|(s, x)| SiteFraction {
                component: s.component,
                donor: s.donor,
                count: s.count,
                free: *x,
            })
            .collect())
    }

    /// The phase identification parameter of THERMO-DESIGN 4.5 at a solved state.
    fn phase_identification(&self, t: f64, s: &State, x: &[f64]) -> f64 {
        let net = self.table.network(t, x);
        let a = net.second(&s.bonds, &s.mix.b_i);
        let (vvv, vvt) = net.third(&s.bonds);
        let (m, v, rt) = (&s.mix, s.v, R * t);
        // The terms of SRK are those of `CubicEos::phase_identification` with d1 = 1, d2 = 0.
        let (g1, g2, g3) = (1.0 / (v - m.b), 1.0 / (v + m.b), 1.0 / v);
        let (g4, g6) = (g2 + g3, g2 * g3);
        let d2p_dvdt = -R * g1 * g1 + m.da_dt * g4 * g6 - rt * vvt - R * a.f_vv;
        let dp_dt = R * g1 - m.da_dt * g6 - rt * a.f_tv - R * a.f_v;
        let d2p_dv2 = 2.0 * rt * g1 * g1 * g1 - 2.0 * m.a * g6 * (g2 * g2 + g6 + g3 * g3) - rt * vvv;
        let dp_dv = -rt * g1 * g1 + m.a * g4 * g6 - rt * a.f_vv;
        v * (d2p_dvdt / dp_dt - d2p_dv2 / dp_dv)
    }

    /// The phase identification parameter at T, P, x (THERMO-DESIGN 4.5).
    pub fn phase_identification_at(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<f64, ThermoError> {
        if self.bonded(x) {
            let s = self.state(t, p, x, root)?;
            return Ok(self.phase_identification(t, &s, x));
        }
        let s = self.srk.solve(t, p, x, root)?;
        Ok(self.srk.phase_identification(t, &s))
    }
}

impl ThermoModel for CpaEos {
    fn n_components(&self) -> usize {
        self.len()
    }

    fn critical(&self, i: usize) -> Critical {
        self.critical[i]
    }

    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        CpaEos::eval(self, t, p, x, root)
    }

    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        CpaEos::eval_with_derivs(self, t, p, x, root)
    }

    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        CpaEos::residual(self, t, p, x, root)
    }

    fn pressure(&self, t: f64, v: f64, x: &[f64]) -> Result<PressureEval, ThermoError> {
        CpaEos::pressure(self, t, v, x)
    }

    fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        CpaEos::helmholtz(self, t, v, n)
    }

    fn covolume(&self, x: &[f64]) -> f64 {
        self.srk.covolume(x)
    }

    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        if !self.bonded(x) {
            return ThermoModel::label(&self.srk, t, p, x, root);
        }
        // Rules 1 and 2 of THERMO-DESIGN 4.5, as `CubicEos::phase_label`.
        let s = self.state(t, p, x, root)?;
        if s.n_roots > 1 {
            let vapour = match root {
                RootChoice::Vapour => true,
                RootChoice::Liquid => false,
                RootChoice::MinGibbs => s.z >= self.state(t, p, x, RootChoice::Vapour)?.z,
            };
            return Ok(if vapour { PhaseLabel::Vapour } else { PhaseLabel::Liquid });
        }
        if self.phase_identification(t, &s, x) <= 1.0 {
            return Ok(PhaseLabel::Vapour);
        }
        let mut tpc = 0.0;
        for (c, xi) in self.critical.iter().zip(x) {
            tpc += xi * c.tc;
        }
        if t > tpc {
            for k in 1..=HIGH_T_STEPS {
                let tk = t * math::pow(tpc / t, k as f64 / HIGH_T_STEPS as f64);
                let sk = self.state(tk, p, x, RootChoice::Vapour)?;
                if self.phase_identification(tk, &sk, x) <= 1.0 {
                    return Ok(PhaseLabel::Vapour);
                }
            }
        }
        Ok(PhaseLabel::Liquid)
    }

    fn alpha_zero(&self, i: usize) -> Option<f64> {
        self.srk.alpha_zero(i)
    }

    fn multiphase_trial(&self, i: usize) -> bool {
        self.srk.multiphase_trial(i)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two sites of each kind on one compound, and a gas with one that bonds to it, at 323.15 K and 100 bar: the
    /// fugacities follow from F, and the gas alone is the engine's SRK. In the library, so it runs on wasm32 too.
    #[test]
    fn bonds_on_every_target() {
        let compound = |tc, pc, omega, physical, scheme| CpaCompound {
            critical: Critical { tc, pc, omega },
            physical,
            scheme,
            quantum: None,
            multiphase_trial: true,
        };
        let water = Physical::Fitted {
            a0: 0.12281,
            b: 1.4501e-5,
            c1: 0.67345,
            tc: 647.13,
        };
        let bond = Bond {
            energy: 16656.0,
            beta: 0.0692,
        };
        let m = CpaEos::new(
            &[
                compound(647.096, 2.2064e7, 0.3443, water, Scheme::FourC(bond)),
                compound(
                    304.1282,
                    7.3773e6,
                    0.22394,
                    Physical::Srk,
                    Scheme::Solvating(SiteKind::Donor),
                ),
            ],
            &[CpaPair {
                i: 0,
                j: 1,
                kij: [-0.2223, 8.58e-4, 0.0],
                rule: CrossRule::Solvation { beta: 0.139 },
            }],
        )
        .unwrap();
        let (t, p) = (323.15, 1e7);
        let (e, _) = m.eval_with_derivs(t, p, &[0.98, 0.02], RootChoice::MinGibbs).unwrap();
        let h = m.helmholtz(t, e.v, &[0.98, 0.02]).unwrap();
        for i in 0..2 {
            assert!((h.f_n[i] - math::ln(e.z) - e.ln_phi[i]).abs() < 1e-11);
        }
        assert!((m.pressure(t, e.v, &[0.98, 0.02]).unwrap().p / p - 1.0).abs() < 1e-9);
        let gas = [0.0, 1.0];
        let (a, b) = (
            m.eval(t, p, &gas, RootChoice::MinGibbs).unwrap(),
            m.srk().eval(t, p, &gas, RootChoice::MinGibbs).unwrap(),
        );
        assert_eq!(
            (a.v.to_bits(), a.ln_phi[1].to_bits()),
            (b.v.to_bits(), b.ln_phi[1].to_bits())
        );
        // Absent water bonds to the gas at infinite dilution.
        assert!(a.ln_phi[0] < b.ln_phi[0]);
    }
}
