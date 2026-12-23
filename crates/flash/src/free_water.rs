//! Free-water mode of the PT flash (docs/THERMO-DESIGN.md section 9, "Free-water mode"; owner's rulings F2, D93,
//! and D99 ruling 1; task M4-2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The aqueous phase is pure water, and its fugacity is that of pure liquid water from the same EOS at T, P (the
//! liquid root of pure water, `x_w = 1`). Water distributes between the vapour and the hydrocarbon liquid by the
//! EOS; the aqueous amount closes the water balance. Built on Michelsen's multiphase Rachford-Rice [M94] (the
//! function Q of [`crate::multiphase`]): the aqueous phase enters it as a phase with fixed fugacity coefficients,
//! `ln phi_w = ln f_w* - ln P` for water and `phi_i = infinity` (no amount) for every other component. The active
//! set on its amount decides whether free water is present (water saturated) or not (water undersaturated, the
//! ordinary flash of the non-aqueous phases). Successive substitution on the EOS phases' fugacity coefficients;
//! started from the rigorous flash's non-aqueous phases, then tested for a missing non-aqueous phase.
//!
//! Every result with water in the feed carries [`FREE_WATER_NOTE`]; a feed without water gets the rigorous flash's
//! result with [`NO_WATER_NOTE`] alone (D105). Refused with a hydrophilic compound, with sulfur dioxide, and where
//! pure liquid water does not exist at (T, P); never a silent fallback.

use crate::FlashError;
use crate::multiphase::q_rachford_rice;
use crate::pt::{FlashDiagnostics, FlashOptions, FlashPhase, PtFlash, Route, flash_pt, pure_saturation};
use crate::stability::{StabilityVerdict, stability};
use fs_numerics::{DenseMatrix, math, trust_region_step};
use fs_thermo::{CubicPackage, PhaseEval, PhaseLabel, RootChoice, ThermoModel};

/// How the aqueous phase is treated (docs/ARCHITECTURE.md 4.5; THERMO-DESIGN 9). Rigorous is the default (F2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum WaterHandling {
    /// The three-phase flash of THERMO-DESIGN 9: the aqueous phase from the EOS with everything dissolved in it.
    #[default]
    Rigorous,
    /// The aqueous phase taken as pure water (D93).
    FreeWater,
}

/// The note of every free-water result (D93).
pub const FREE_WATER_NOTE: &str = "free-water mode: aqueous phase taken as pure water; dissolved gas not computed";
/// The warning with CO2 or H2S in the feed (D93).
pub const SOUR_WARNING: &str =
    "CO2/H2S dissolve in water; free-water mode ignores it; use the rigorous flash for sour systems";
/// The note of a free-water flash of a feed without water (owner's ruling, D105).
pub const NO_WATER_NOTE: &str = "free-water mode: no water in the feed, so no aqueous phase";
/// The reason SO2 is refused (owner's ruling, D99).
const SO2_REASON: &str = "SO2 dissolves in and reacts with water; free-water mode ignores it, and the EOS has no \
                          reaction either, so the rigorous flash is also approximate";
/// Where a refusal points.
const USE_RIGOROUS: &str = "use the rigorous flash (WaterHandling::Rigorous)";

/// The hydrophilic set of D93, by database name: the aqueous phase is not pure with any of them. Ethylene, diethylene
/// and triethylene glycol and diethanolamine are listed now so that they are refused when they enter the database.
pub(crate) const HYDROPHILIC: &[&str] = &[
    "Methanol",
    "Ethanol",
    "Propylene glycol",
    "Monoethanolamine",
    "Methyl diethanolamine",
    "Sulfolane",
    "Ammonia",
    "Ethylene glycol",
    "Diethylene glycol",
    "Triethylene glycol",
    "Diethanolamine",
];
const CAS_CO2: &str = "124-38-9";
const CAS_H2S: &str = "7783-06-4";
const CAS_SO2: &str = "7446-09-5";

/// Components with a feed fraction below this are absent (as the PT flash).
const ABSENT: f64 = 1e-100;
/// Successive-substitution steps of one solve.
const MAX_SS: usize = 2000;
/// Passes of phase addition by the stability test.
const MAX_PASSES: usize = 3;
/// Two EOS phases have merged when `sum (ln x_ik / x_il)^2` is below this (as 8.2 step 6).
const TRIVIAL: f64 = 1e-8;

/// PT flash with the given water handling: [`flash_pt`] for [`WaterHandling::Rigorous`], the free-water flash of
/// D93 for [`WaterHandling::FreeWater`] (it needs the package: the refusals go by component identity).
pub fn flash_pt_water(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    z: &[f64],
    o: &FlashOptions,
    water: WaterHandling,
) -> Result<PtFlash, FlashError> {
    match water {
        WaterHandling::Rigorous => flash_pt(&pkg.eos, t, p, z, o),
        WaterHandling::FreeWater => free_water(pkg, t, p, z, o, false),
    }
}

fn refused(reason: String) -> FlashError {
    FlashError::Refused { reason }
}

/// The checks of `flash_pt` on the feed, then the normalised feed (absent components 0).
fn normalised(z: &[f64], nc: usize) -> Result<Vec<f64>, FlashError> {
    if z.len() != nc || z.is_empty() {
        return Err(FlashError::InvalidInput {
            what: "composition length",
            value: z.len() as f64,
        });
    }
    let mut total = 0.0;
    for &v in z {
        if !(v.is_finite() && v >= 0.0) {
            return Err(FlashError::InvalidInput {
                what: "mole fraction",
                value: v,
            });
        }
        total += v;
    }
    if !((total - 1.0).abs() < 1e-6) {
        return Err(FlashError::InvalidInput {
            what: "sum of the mole fractions",
            value: total,
        });
    }
    Ok(z.iter()
        .map(|v| if v / total >= ABSENT { v / total } else { 0.0 })
        .collect())
}

/// A converged free-water state: the EOS phases and the aqueous amount.
struct Sol {
    x: Vec<Vec<f64>>,
    ev: Vec<PhaseEval>,
    beta: Vec<f64>,
    beta_aq: f64,
    iterations: usize,
    dem: usize,
    newton: usize,
}

/// A free-water state in mole numbers, for the Newton finish.
struct Fw {
    x: Vec<Vec<f64>>,
    ev: Vec<PhaseEval>,
    /// `ln x_i + ln phi_i` per EOS phase, present components.
    lnf: Vec<Vec<f64>>,
    /// `n_total d ln phi_i / d n_j` of every EOS phase (present components).
    dn: Vec<DenseMatrix>,
    /// Largest fugacity residual (water against the aqueous phase where it has an amount).
    gmax: f64,
    /// Gibbs energy over RT, less a constant.
    dg: f64,
    /// EOS-phase fractions, then the aqueous fraction where the aqueous phase takes part.
    beta: Vec<f64>,
}

struct Ctx<'a> {
    model: &'a dyn ThermoModel,
    t: f64,
    p: f64,
    nc: usize,
    /// Normalised feed, full length.
    z: Vec<f64>,
    present: Vec<usize>,
    /// The water component.
    w: usize,
    /// `ln f_w* - ln P` of pure liquid water: the aqueous phase's `ln phi_w` (with `x_w = 1`).
    ln_phi_aq: f64,
    /// Whether the aqueous phase takes part: false where pure liquid water cannot exist (D114 ruling 3), so the
    /// EOS phases alone hold the water.
    aqueous: bool,
    tol: f64,
}

impl Ctx<'_> {
    fn eval_all(&self, x: &[Vec<f64>]) -> Result<Vec<PhaseEval>, FlashError> {
        x.iter()
            .map(|xk| Ok(self.model.eval(self.t, self.p, xk, RootChoice::MinGibbs)?))
            .collect()
    }

    /// Successive substitution from the EOS-phase compositions `x0` and amounts `beta0` (EOS phases, then the
    /// aqueous phase), with dominant-eigenvalue extrapolation and a Newton finish (THERMO-DESIGN 8.2 steps 4 and 5;
    /// task M4-12). Phases that merge are dropped; phases left with no amount are dropped at the end.
    ///
    /// After `o.max_ss` steps without convergence, or when the steps stall (dominant eigenvalue above 0.95), the
    /// state goes to [`Self::newton`] once (also when the steps have settled with the residual above the tolerance). Plain successive substitution alone stops short just inside a water dew
    /// point: Q's minimisation ends where its decrease is below the rounding of Q (about 2e-16), with the aqueous
    /// amount resolved only to about 1e-11, which `1 / z_w` amplifies in the vapour's `ln x_w` (M4-12, D117). If
    /// the Newton loses a phase or fails, successive substitution goes on from where it stopped.
    fn solve(&self, x0: Vec<Vec<f64>>, beta0: Vec<f64>, o: &FlashOptions) -> Result<Sol, FlashError> {
        let zp: Vec<f64> = self.present.iter().map(|&i| self.z[i]).collect();
        let iw = self.present.iter().position(|&i| i == self.w);
        let mut x = x0;
        let mut beta = beta0;
        let mut ev = self.eval_all(&x)?;
        let mut done = false;
        let (mut iterations, mut dem, mut newton) = (0, 0, 0);
        let mut newton_tried = false;
        let mut history: Vec<Vec<f64>> = Vec::new();
        let (mut plain, mut prev_lambda) = (0_usize, None::<f64>);
        let ln_phi_of = |ev: &[PhaseEval]| -> Vec<Vec<f64>> {
            let mut l: Vec<Vec<f64>> = ev
                .iter()
                .map(|e| self.present.iter().map(|&i| e.ln_phi[i]).collect())
                .collect();
            if self.aqueous {
                l.push(
                    (0..self.present.len())
                        .map(|m| if Some(m) == iw { self.ln_phi_aq } else { f64::INFINITY })
                        .collect(),
                );
            }
            l
        };
        for it in 0..MAX_SS {
            iterations = it + 1;
            let ne = x.len();
            let ln_phi = ln_phi_of(&ev);
            history.push(ln_phi[..ne].concat());
            let (b, xr) = q_rachford_rice(&zp, &ln_phi, &beta)?;
            let mut change = 0.0_f64;
            let mut xn = Vec::with_capacity(ne);
            for k in 0..ne {
                let mut v = vec![0.0; self.nc];
                for (m, &i) in self.present.iter().enumerate() {
                    v[i] = xr[k][m];
                    if v[i] > 0.0 && x[k][i] > 0.0 {
                        change = change.max((math::ln(v[i]) - math::ln(x[k][i])).abs());
                    } else if (v[i] > 0.0) != (x[k][i] > 0.0) {
                        change = f64::INFINITY;
                    }
                }
                xn.push(v);
            }
            x = xn;
            beta = b;
            // Merged EOS phases: keep the one with the larger amount, give it both amounts.
            let mut k = 0;
            while k < x.len() {
                let mut merged = None;
                for l in 0..x.len() {
                    if l == k {
                        continue;
                    }
                    let d: f64 = self
                        .present
                        .iter()
                        .map(|&i| {
                            let r = math::ln(x[k][i]) - math::ln(x[l][i]);
                            r * r
                        })
                        .sum();
                    if d < TRIVIAL {
                        merged = Some(l);
                        break;
                    }
                }
                match merged {
                    Some(l) => {
                        let (keep, drop) = if beta[k] >= beta[l] { (k, l) } else { (l, k) };
                        beta[keep] += beta[drop];
                        x.remove(drop);
                        beta.remove(drop);
                        change = f64::INFINITY;
                        history.clear();
                        k = 0;
                    }
                    None => k += 1,
                }
            }
            ev = self.eval_all(&x)?;
            // Converged when the steps have settled and the fugacity residual is below the tolerance too: settled
            // steps alone can hide a Rachford-Rice result that is off by the same amount every time (D118).
            let settled = change < self.tol;
            if settled && self.ss_residual(&x, &ev, &beta) < self.tol {
                done = true;
                break;
            }
            plain += 1;
            // Dominant-eigenvalue extrapolation of the fugacity coefficients after every `dem_every` plain steps
            // (8.2 step 4); accepted only if the Gibbs energy did not increase.
            let mut stalled = false;
            if plain >= o.dem_every && history.len() >= 3 {
                plain = 0;
                let n = history.len();
                let (h0, h1, h2) = (&history[n - 3], &history[n - 2], &history[n - 1]);
                let (mut dd, mut dd1) = (0.0, 0.0);
                for ((a, b), c) in h0.iter().zip(h1).zip(h2) {
                    dd += (c - b) * (c - b);
                    dd1 += (c - b) * (b - a);
                }
                if dd1 != 0.0 {
                    let lambda = dd / dd1;
                    stalled = lambda > 0.95;
                    let steady = prev_lambda.is_none_or(|q| (lambda - q).abs() < 0.05);
                    if lambda > 0.0 && lambda < 1.0 && steady {
                        let f = lambda / (1.0 - lambda);
                        let nm = self.present.len();
                        let cand: Vec<f64> = h2.iter().zip(h1).map(|(c, b)| c + (c - b) * f).collect();
                        let mut lp: Vec<Vec<f64>> = cand.chunks(nm).map(<[f64]>::to_vec).collect();
                        if self.aqueous {
                            lp.push(ln_phi_of(&ev)[x.len()].clone());
                        }
                        // An extrapolation whose Q cannot be minimised is not taken (D118).
                        let (cb, cx) = match q_rachford_rice(&zp, &lp, &beta) {
                            Ok(r) => r,
                            Err(FlashError::NotConverged { .. }) => {
                                prev_lambda = Some(lambda);
                                continue;
                            }
                            Err(e) => return Err(e),
                        };
                        let full: Vec<Vec<f64>> = cx
                            .iter()
                            .take(x.len())
                            .map(|xk| {
                                let mut v = vec![0.0; self.nc];
                                for (m, &i) in self.present.iter().enumerate() {
                                    v[i] = xk[m];
                                }
                                v
                            })
                            .collect();
                        let cev = self.eval_all(&full)?;
                        if self.gibbs(&full, &cev, &cb) <= self.gibbs(&x, &ev, &beta) {
                            x = full;
                            ev = cev;
                            beta = cb;
                            history.clear();
                            dem += 1;
                        }
                    }
                    prev_lambda = Some(lambda);
                }
            }
            if !newton_tried && (stalled || settled || iterations >= o.max_ss) {
                newton_tried = true;
                let (r, its) = self.newton(&x, &beta, o)?;
                newton += its;
                if let Some((nx, nev, nb)) = r {
                    (x, ev, beta) = (nx, nev, nb);
                    done = true;
                    break;
                }
            }
        }
        if !done {
            return Err(FlashError::NotConverged {
                what: "free-water flash (successive substitution and Newton)",
                iterations: MAX_SS as u32,
            });
        }
        let ne = x.len();
        let beta_aq = if self.aqueous { beta[ne] } else { 0.0 };
        let keep: Vec<usize> = (0..ne).filter(|&k| beta[k] > 0.0).collect();
        Ok(Sol {
            x: keep.iter().map(|&k| x[k].clone()).collect(),
            ev: keep.iter().map(|&k| ev[k].clone()).collect(),
            beta: keep.iter().map(|&k| beta[k]).collect(),
            beta_aq,
            iterations,
            dem,
            newton,
        })
    }

    /// Largest fugacity residual of the EOS phases with an amount (water against the aqueous phase where it has one),
    /// as [`Self::residual`].
    fn ss_residual(&self, x: &[Vec<f64>], ev: &[PhaseEval], beta: &[f64]) -> f64 {
        let ne = x.len();
        let with_aq = self.aqueous && beta[ne] > 0.0;
        let live: Vec<usize> = (0..ne).filter(|&k| beta[k] > 0.0).collect();
        let Some(&first) = live.first() else {
            return 0.0;
        };
        let mut r = 0.0_f64;
        for &i in &self.present {
            let f = |k: usize| math::ln(x[k][i]) + ev[k].ln_phi[i];
            let reference = if i == self.w && with_aq {
                self.ln_phi_aq
            } else {
                f(first)
            };
            for &k in &live {
                r = r.max((f(k) - reference).abs());
            }
        }
        r
    }

    /// Gibbs energy over RT per mole of feed, less a constant: EOS phases `x`, `ev` with the amounts `beta` (EOS
    /// phases, then the aqueous phase).
    fn gibbs(&self, x: &[Vec<f64>], ev: &[PhaseEval], beta: &[f64]) -> f64 {
        let mut g = if self.aqueous {
            beta[x.len()] * self.ln_phi_aq
        } else {
            0.0
        };
        for k in 0..x.len() {
            for &i in &self.present {
                if x[k][i] > 0.0 {
                    g += beta[k] * x[k][i] * (math::ln(x[k][i]) + ev[k].ln_phi[i]);
                }
            }
        }
        g
    }

    /// The state of the EOS-phase mole numbers `n` (present components) and the aqueous amount `n_aq`.
    fn at_moles(&self, n: &[Vec<f64>], n_aq: f64) -> Result<Fw, FlashError> {
        let ne = n.len();
        let m = self.present.len();
        let sums: Vec<f64> = n.iter().map(|nk| nk.iter().sum::<f64>()).collect();
        let mut x = vec![vec![0.0; self.nc]; ne];
        let mut ev = Vec::with_capacity(ne);
        let mut dn = Vec::with_capacity(ne);
        for k in 0..ne {
            for (c, &i) in self.present.iter().enumerate() {
                x[k][i] = n[k][c] / sums[k];
            }
            let (e, de) = self
                .model
                .eval_with_derivs(self.t, self.p, &x[k], RootChoice::MinGibbs)?;
            let mut a = DenseMatrix::zeros(m);
            for (r, &i) in self.present.iter().enumerate() {
                for (c, &j) in self.present.iter().enumerate() {
                    a[(r, c)] = de.dlnphi_dn[(i, j)];
                }
            }
            ev.push(e);
            dn.push(a);
        }
        let lnf: Vec<Vec<f64>> = (0..ne)
            .map(|k| {
                self.present
                    .iter()
                    .map(|&i| math::ln(x[k][i]) + ev[k].ln_phi[i])
                    .collect()
            })
            .collect();
        let iw = self.present.iter().position(|&i| i == self.w);
        let mut gmax = 0.0_f64;
        let mut dg = n_aq * self.ln_phi_aq;
        for c in 0..m {
            let reference = if Some(c) == iw && n_aq > 0.0 {
                self.ln_phi_aq
            } else {
                lnf[0][c]
            };
            for k in 0..ne {
                gmax = gmax.max((lnf[k][c] - reference).abs());
                dg += n[k][c] * lnf[k][c];
            }
        }
        if !(gmax.is_finite() && dg.is_finite()) {
            return Err(FlashError::InvalidInput {
                what: "free-water state (not finite)",
                value: gmax,
            });
        }
        let total: f64 = sums.iter().sum::<f64>() + n_aq;
        let mut beta: Vec<f64> = sums.iter().map(|s| s / total).collect();
        if self.aqueous {
            beta.push(n_aq / total);
        }
        Ok(Fw {
            x,
            ev,
            lnf,
            dn,
            gmax,
            dg,
            beta,
        })
    }

    /// Gibbs-energy minimisation by Newton's method in the mole numbers of the EOS phases and the aqueous amount,
    /// inside a trust region (8.2 step 5, as the multiphase flash). The aqueous phase is pure water at fixed
    /// fugacity: its chemical potential has no second derivative. For each component the phase that holds most of
    /// it is the dependent one. Converged when the largest fugacity residual is below the solver's tolerance;
    /// `None` (with the iterations spent) when a phase is lost, two merge, or it does not converge, and where the
    /// result without an aqueous phase is supersaturated in water.
    #[allow(clippy::type_complexity)]
    fn newton(
        &self,
        x0: &[Vec<f64>],
        beta0: &[f64],
        o: &FlashOptions,
    ) -> Result<(Option<(Vec<Vec<f64>>, Vec<PhaseEval>, Vec<f64>)>, usize), FlashError> {
        let ne = x0.len();
        let m = self.present.len();
        let iw = self.present.iter().position(|&i| i == self.w);
        let has_aq = self.aqueous && beta0[ne] > 0.0;
        if beta0[..ne].iter().any(|&b| !(b > 0.0)) || (ne < 2 && !has_aq) {
            return Ok((None, 0));
        }
        let np = ne + usize::from(has_aq);
        let holds = |k: usize, c: usize| k < ne || Some(c) == iw;
        let amount = |n: &[Vec<f64>], n_aq: f64, k: usize, c: usize| if k < ne { n[k][c] } else { n_aq };
        // Mole numbers, each component's balance error on the phase that holds most of it.
        let mut n: Vec<Vec<f64>> = (0..ne)
            .map(|k| self.present.iter().map(|&i| beta0[k] * x0[k][i]).collect())
            .collect();
        let mut n_aq = if has_aq { beta0[ne] } else { 0.0 };
        let reference: Vec<usize> = (0..m)
            .map(|c| {
                (0..np)
                    .filter(|&k| holds(k, c))
                    .max_by(|&a, &b| amount(&n, n_aq, a, c).total_cmp(&amount(&n, n_aq, b, c)))
                    .unwrap_or(0)
            })
            .collect();
        for (c, &i) in self.present.iter().enumerate() {
            let r = reference[c];
            let others: f64 = (0..np)
                .filter(|&k| k != r && holds(k, c))
                .map(|k| amount(&n, n_aq, k, c))
                .sum();
            if r < ne {
                n[r][c] = self.z[i] - others;
            } else {
                n_aq = self.z[i] - others;
            }
        }
        let mut vars: Vec<(usize, usize)> = Vec::with_capacity(m * np);
        for (c, &r) in reference.iter().enumerate() {
            vars.extend((0..np).filter(|&k| k != r && holds(k, c)).map(|k| (c, k)));
        }
        let nv = vars.len();
        let lnf_of = |st: &Fw, k: usize, c: usize| if k < ne { st.lnf[k][c] } else { self.ln_phi_aq };
        let mut st = self.at_moles(&n, n_aq)?;
        let mut radius = 1.0_f64;
        let mut pinned = vec![0_usize; np];
        let mut its = 0;
        for _ in 0..o.max_newton {
            if st.gmax < self.tol {
                break;
            }
            if self.merged(&st.x) {
                return Ok((None, its));
            }
            its += 1;
            let tot: Vec<f64> = n.iter().map(|nk| nk.iter().sum::<f64>()).collect();
            // d mu_a^k / d n_b^k = (delta_ab / x_a - 1 + n d ln phi_a / d n_b) / N_k; zero for the aqueous phase.
            let mu = |k: usize, a: usize, b: usize| -> f64 {
                if k >= ne {
                    return 0.0;
                }
                let mut e = (st.dn[k][(a, b)] - 1.0) / tot[k];
                if a == b {
                    e += 1.0 / n[k][a];
                }
                e
            };
            // Scaled variables: the ideal part of the scaled Hessian has a unit diagonal.
            let mut s = vec![0.0; nv];
            let mut g = vec![0.0; nv];
            for (v, &(c, k)) in vars.iter().enumerate() {
                let r = reference[c];
                let (nk, nr) = (amount(&n, n_aq, k, c), amount(&n, n_aq, r, c));
                s[v] = (nk * nr / (nk + nr)).sqrt();
                g[v] = s[v] * (lnf_of(&st, k, c) - lnf_of(&st, r, c));
            }
            // As the multiphase Newton, with the reference amounts dependent.
            let mut h = DenseMatrix::zeros(nv);
            for (va, &(a, k)) in vars.iter().enumerate() {
                let ra = reference[a];
                for (vb, &(b, l)) in vars.iter().enumerate() {
                    let rb = reference[b];
                    let mut e = 0.0;
                    let w1 = f64::from(u8::from(k == l)) - f64::from(u8::from(k == rb));
                    if w1 != 0.0 {
                        e += w1 * mu(k, a, b);
                    }
                    let w2 = f64::from(u8::from(ra == l)) - f64::from(u8::from(ra == rb));
                    if w2 != 0.0 {
                        e -= w2 * mu(ra, a, b);
                    }
                    h[(va, vb)] = s[va] * e * s[vb];
                }
            }
            let step = trust_region_step(&h, &g, radius)?;
            // No amount may fall more than 90 % of the way to zero, in any phase.
            let mut cut = 1.0_f64;
            let mut dref = vec![0.0; m];
            for (v, &(c, k)) in vars.iter().enumerate() {
                let dv = s[v] * step.d[v];
                dref[c] -= dv;
                let nk = amount(&n, n_aq, k, c);
                if dv < 0.0 && -dv > 0.9 * nk {
                    cut = cut.min(0.9 * nk / -dv);
                }
            }
            for c in 0..m {
                let nr = amount(&n, n_aq, reference[c], c);
                if dref[c] < 0.0 && -dref[c] > 0.9 * nr {
                    cut = cut.min(0.9 * nr / -dref[c]);
                }
            }
            let gd: f64 = g.iter().zip(&step.d).map(|(a, b)| a * b).sum();
            let dhd = -2.0 * (step.predicted + gd);
            let predicted = -(cut * gd + 0.5 * cut * cut * dhd);
            let (mut cn, mut caq) = (n.clone(), n_aq);
            for (v, &(c, k)) in vars.iter().enumerate() {
                let dv = cut * s[v] * step.d[v];
                if k < ne {
                    cn[k][c] += dv;
                } else {
                    caq += dv;
                }
                let r = reference[c];
                if r < ne {
                    cn[r][c] -= dv;
                } else {
                    caq -= dv;
                }
            }
            let cand = self.at_moles(&cn, caq)?;
            // As the multiphase Newton: below 1e-9 the decrease is taken from the gradients at both ends.
            let actual = if predicted > 1e-9 {
                st.dg - cand.dg
            } else {
                let mut a = 0.0;
                for &(c, k) in &vars {
                    let r = reference[c];
                    let g0 = lnf_of(&st, k, c) - lnf_of(&st, r, c);
                    let g1 = lnf_of(&cand, k, c) - lnf_of(&cand, r, c);
                    a -= 0.5 * (g0 + g1) * (amount(&cn, caq, k, c) - amount(&n, n_aq, k, c));
                }
                a
            };
            if actual > 0.0 {
                if cut >= 1.0 && actual > 0.75 * predicted {
                    radius *= 2.0;
                }
                (n, n_aq, st) = (cn, caq, cand);
                for (k, pk) in pinned.iter_mut().enumerate() {
                    let b = if k < ne { st.beta[k] } else { n_aq };
                    *pk = if b < 1e-13 { *pk + 1 } else { 0 };
                    if *pk >= 3 {
                        return Ok((None, its));
                    }
                }
            } else {
                radius = 0.25 * radius.min(cut * step.norm);
                if radius < 1e-14 {
                    break;
                }
            }
        }
        if !(st.gmax < self.tol) {
            return Ok((None, its));
        }
        // Without an aqueous phase, the water must not be supersaturated (the active set of Q).
        if self.aqueous
            && !has_aq
            && let Some(c) = iw
            && st.lnf[0][c] > self.ln_phi_aq + self.tol
        {
            return Ok((None, its));
        }
        Ok((Some((st.x, st.ev, st.beta)), its))
    }

    /// Whether two EOS phases have merged (as 8.2 step 6).
    fn merged(&self, x: &[Vec<f64>]) -> bool {
        (1..x.len()).any(|k| {
            (0..k).any(|l| {
                let d: f64 = self
                    .present
                    .iter()
                    .map(|&i| {
                        let r = math::ln(x[k][i] / x[l][i]);
                        r * r
                    })
                    .sum();
                d < TRIVIAL
            })
        })
    }

    /// An unstable non-aqueous trial of the EOS phase `x` (water mole fraction at most 0.5, distinct from `x`):
    /// the missing phase. Aqueous trials are the free-water phase itself and are ignored.
    fn missing_phase(&self, x: &[f64], o: &FlashOptions) -> Result<Option<Vec<f64>>, FlashError> {
        let a = stability(self.model, self.t, self.p, x, &o.stability)?;
        let StabilityVerdict::Unstable { trials } = a.verdict else {
            return Ok(None);
        };
        for tr in trials {
            let s: f64 = tr.w.iter().sum();
            if !(s > 0.0) {
                continue;
            }
            let wn: Vec<f64> = tr.w.iter().map(|v| v / s).collect();
            if wn[self.w] > 0.5 {
                continue;
            }
            let d: f64 = self.present.iter().map(|&i| (wn[i] - x[i]) * (wn[i] - x[i])).sum();
            if d > 1e-10 {
                return Ok(Some(wn));
            }
        }
        Ok(None)
    }

    /// Largest `|ln x_ik + ln phi_ik - ref_i|` over the EOS phases; `ref` is the aqueous phase's for water when
    /// free water is present, else the first phase's.
    fn residual(&self, s: &Sol) -> f64 {
        let mut r = 0.0_f64;
        for &i in &self.present {
            let f = |k: usize| math::ln(s.x[k][i]) + s.ev[k].ln_phi[i];
            let reference = if i == self.w && s.beta_aq > 0.0 {
                self.ln_phi_aq
            } else {
                f(0)
            };
            for k in 0..s.x.len() {
                r = r.max((f(k) - reference).abs());
            }
        }
        r
    }
}

/// The free-water refusals by component identity (the hydrophilic set, SO2), on the normalised feed `zn`; then
/// the water component present (`None`: no water in the feed) and whether CO2 or H2S is present (the sour warning).
pub(crate) fn feed_checks(pkg: &CubicPackage, zn: &[f64]) -> Result<(Option<usize>, bool), FlashError> {
    let mut sour = false;
    for (i, c) in pkg.set.iter().enumerate() {
        if zn[i] <= 0.0 {
            continue;
        }
        if HYDROPHILIC.iter().any(|h| h.eq_ignore_ascii_case(&c.name)) {
            return Err(refused(format!(
                "free-water mode refused: {} is hydrophilic, so the aqueous phase is not pure water; {USE_RIGOROUS}",
                c.name
            )));
        }
        if c.cas == CAS_SO2 {
            return Err(refused(format!("free-water mode refused: {SO2_REASON}")));
        }
        sour |= c.cas == CAS_CO2 || c.cas == CAS_H2S;
    }
    let water = (0..zn.len()).find(|&i| pkg.eos.constants(i).water && zn[i] > 0.0);
    Ok((water, sour))
}

/// The feed normalised as the PT flash does, after the free-water refusals (for the flashes built on
/// [`flash_pt_water`]); with the water component present, if any.
pub(crate) fn checked_feed(pkg: &CubicPackage, z: &[f64]) -> Result<(Vec<f64>, Option<usize>), FlashError> {
    let zn = normalised(z, pkg.eos.n_components())?;
    let (water, _) = feed_checks(pkg, &zn)?;
    Ok((zn, water))
}

/// The free-water flash of the PH, PS and vapour-fraction flashes (task M4-10, owner's ruling D114 item 3): as
/// [`flash_pt_water`] in free-water mode, except where pure liquid water cannot exist at (T, P) (at or above water's
/// critical temperature, no liquid root, or P below its EOS saturation pressure). There the PT flash refuses; this
/// gives the free-water flash's undersaturated branch instead (the EOS phases alone, water dissolved in them, no
/// aqueous phase), with a note naming the reason. Every other refusal stands.
pub(crate) fn flash_free_water_any_t(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    z: &[f64],
    o: &FlashOptions,
) -> Result<PtFlash, FlashError> {
    free_water(pkg, t, p, z, o, true)
}

/// The note where pure liquid water cannot exist, so the free-water result has no aqueous phase (D114 ruling 3).
fn no_liquid_water_note(t: f64, p: f64, why: &str) -> String {
    format!(
        "free-water mode: pure liquid water cannot exist at {t:.6} K, {p:.6e} Pa ({why}), so there is no aqueous \
         phase; the water is in the EOS phases (D114)"
    )
}

fn free_water(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    z: &[f64],
    o: &FlashOptions,
    beyond: bool,
) -> Result<PtFlash, FlashError> {
    let model: &dyn ThermoModel = &pkg.eos;
    let nc = model.n_components();
    if pkg.set.len() != nc {
        return Err(FlashError::InvalidInput {
            what: "package (component set and EOS of different lengths)",
            value: pkg.set.len() as f64,
        });
    }
    let zn = normalised(z, nc)?;
    let (water, sour) = feed_checks(pkg, &zn)?;
    let Some(w) = water else {
        // Owner's ruling (D105): not refused (a stream may carry water only sometimes); the rigorous result with
        // the no-water note alone, since the pure-water note and the sour warning do not apply.
        let mut r = flash_pt(model, t, p, &zn, o)?;
        r.notes.insert(0, NO_WATER_NOTE.to_string());
        return Ok(r);
    };
    let mut notes = vec![FREE_WATER_NOTE.to_string()];
    if sour {
        notes.push(SOUR_WARNING.to_string());
    }

    // Pure liquid water at (T, P), or a refusal (in the PT flash) or no aqueous phase (in the others, D114).
    let tc = model.critical(w).tc;
    let cannot = if t >= tc {
        Some((
            "at or above water's critical temperature".to_string(),
            format!(
                "free-water mode refused: {t} K is at or above water's critical temperature ({tc} K in the EOS), so \
                 pure liquid water does not exist; {USE_RIGOROUS}"
            ),
        ))
    } else {
        match pure_saturation(model, t, w)? {
            None => Some((
                "pure water has no liquid root".to_string(),
                format!(
                    "free-water mode refused: pure water has no liquid root at {t} K (too close to its critical \
                     temperature, {tc} K in the EOS); {USE_RIGOROUS}"
                ),
            )),
            Some(sat) if p < sat.p => Some((
                format!("below its EOS saturation pressure, {:.6e} Pa", sat.p),
                format!(
                    "free-water mode refused: pure water is vapour at {t} K, {p} Pa (below its EOS saturation \
                     pressure, {:.6e} Pa), so liquid water does not exist; {USE_RIGOROUS}",
                    sat.p
                ),
            )),
            Some(_) => None,
        }
    };
    let mut xw = vec![0.0; nc];
    xw[w] = 1.0;
    let aq_eval = match cannot {
        Some((why, refusal)) => {
            if !beyond {
                return Err(refused(refusal));
            }
            notes.push(no_liquid_water_note(t, p, &why));
            None
        }
        None => Some(model.eval(t, p, &xw, RootChoice::Liquid)?),
    };
    let present: Vec<usize> = (0..nc).filter(|&i| zn[i] > 0.0).collect();
    let diag = |route, (iterations, dem, newton), residual, dg| FlashDiagnostics {
        route,
        ss_iterations: iterations,
        dem_extrapolations: dem,
        newton_iterations: newton,
        residual,
        dg,
        stability: None,
    };
    if let (1, Some(aq_eval)) = (present.len(), &aq_eval) {
        return Ok(PtFlash {
            t,
            p,
            beta: 0.0,
            phases: vec![FlashPhase {
                label: PhaseLabel::Liquid,
                fraction: 1.0,
                x: xw,
                eval: aq_eval.clone(),
            }],
            diagnostics: diag(Route::FreeWater, (0, 0, 0), 0.0, 0.0),
            notes,
            free_water: Some(0),
        });
    }
    let cx = Ctx {
        model,
        t,
        p,
        nc,
        z: zn.clone(),
        present: present.clone(),
        w,
        ln_phi_aq: aq_eval.as_ref().map_or(0.0, |e| e.ln_phi[w]),
        aqueous: aq_eval.is_some(),
        tol: 0.1 * o.tol,
    };

    // Start from the rigorous flash's non-aqueous phases; without one, from the feed's water-free part.
    let mut x0 = Vec::new();
    let mut beta0 = Vec::new();
    let mut aq0 = 0.0;
    if let Ok(r) = flash_pt(model, t, p, &zn, o) {
        for ph in &r.phases {
            if ph.x[w] > 0.5 && !cx.aqueous {
                // No aqueous phase can exist: a water-rich liquid is not a start for the EOS phases.
                if ph.label == PhaseLabel::Liquid {
                    continue;
                }
                x0.push(ph.x.clone());
                beta0.push(ph.fraction);
            } else if ph.x[w] > 0.5 {
                aq0 += ph.fraction;
            } else {
                x0.push(ph.x.clone());
                beta0.push(ph.fraction);
            }
        }
    }
    if x0.is_empty() && !cx.aqueous {
        x0.push(zn.clone());
        beta0.push(1.0);
    } else if x0.is_empty() {
        let s: f64 = (0..nc).filter(|&i| i != w).map(|i| zn[i]).sum();
        x0.push((0..nc).map(|i| if i == w { 0.0 } else { zn[i] / s }).collect());
        beta0.push(s);
        aq0 = zn[w];
    }
    if cx.aqueous {
        beta0.push(aq0);
    }
    let mut sol = cx.solve(x0, beta0, o)?;
    let (mut iterations, mut dem, mut newton) = (sol.iterations, sol.dem, sol.newton);
    for _ in 0..MAX_PASSES {
        if sol.x.len() != 1 {
            break;
        }
        let Some(trial) = cx.missing_phase(&sol.x[0], o)? else {
            break;
        };
        let mut x0 = sol.x.clone();
        x0.push(trial);
        let mut beta0 = sol.beta.clone();
        beta0.push(1e-3);
        if cx.aqueous {
            beta0.push(sol.beta_aq);
        }
        let next = cx.solve(x0, beta0, o)?;
        iterations += next.iterations;
        dem += next.dem;
        newton += next.newton;
        let added = next.x.len() > sol.x.len();
        sol = next;
        if !added {
            break;
        }
    }
    let residual = cx.residual(&sol);

    // Gibbs energy against the feed as one phase, over RT per mole of feed.
    let feed = model.eval(t, p, &zn, RootChoice::MinGibbs)?;
    let mut dg = sol.beta_aq * cx.ln_phi_aq;
    for k in 0..sol.x.len() {
        for &i in &present {
            dg += sol.beta[k] * sol.x[k][i] * (math::ln(sol.x[k][i]) + sol.ev[k].ln_phi[i]);
        }
    }
    for &i in &present {
        dg -= zn[i] * (math::ln(zn[i]) + feed.ln_phi[i]);
    }

    // EOS phases by decreasing v / b (D163), then the aqueous phase.
    let mut order: Vec<usize> = (0..sol.x.len()).collect();
    let loose = |k: usize| crate::pt::looseness(model, &sol.ev[k], &sol.x[k]);
    order.sort_by(|&a, &b| loose(b).total_cmp(&loose(a)));
    let mut phases = Vec::with_capacity(order.len() + 1);
    for &k in &order {
        phases.push(FlashPhase {
            label: model.label(t, p, &sol.x[k], sol.ev[k].root)?,
            fraction: sol.beta[k],
            x: sol.x[k].clone(),
            eval: sol.ev[k].clone(),
        });
    }
    let free = match aq_eval {
        Some(aq_eval) if sol.beta_aq > 0.0 => {
            phases.push(FlashPhase {
                label: PhaseLabel::Liquid,
                fraction: sol.beta_aq,
                x: xw,
                eval: aq_eval,
            });
            Some(phases.len() - 1)
        }
        _ => None,
    };
    let beta = phases
        .iter()
        .find(|ph| ph.label == PhaseLabel::Vapour)
        .map_or(0.0, |ph| ph.fraction);
    Ok(PtFlash {
        t,
        p,
        beta,
        phases,
        diagnostics: diag(Route::FreeWater, (iterations, dem, newton), residual, dg),
        notes,
        free_water: free,
    })
}
