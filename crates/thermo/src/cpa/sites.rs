//! Association between sites: strengths, site fractions and the derivatives of the association term (task K1, D182;
//! THERMO-DESIGN 1.7).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Equal sites of a compound are one entry with a count. With m_A the moles of site A, E_AB(T) the strength of a bond
//! without the radial distribution function, and g = 1 / (1 - 1.9 B / (4 V)), the term depends on volume and composition
//! through m and one number only:
//!
//! ```text
//! u = g / V = 1 / (V - K B),   K = 1.9 / 4
//! S_A = sum_B m_B X_B E_AB,    1 / X_A = 1 + u S_A,    W = 1/2 sum_A m_A X_A S_A
//! Q(X) = sum_A m_A (ln X_A - X_A + 1) - u W            F_a = its stationary value
//! ```
//!
//! The first derivatives of F_a are those of Q at fixed X. The second ones, and the third ones of the phase
//! identification parameter, need only the first derivatives of X, from one factorisation.

use crate::ThermoError;
use fs_numerics::math;

/// 1.9 / 4 of the simplified radial distribution function.
pub(super) const K: f64 = 0.475;

/// Damped substitutions before the second-order steps.
const DAMPED: usize = 3;
const MAX_STEPS: usize = 60;
/// The last second-order step must be below this, relative to X: the next one would be of the order of its square.
const STEP_TOL: f64 = 1e-10;
/// Stands for the amount of an absent site in the scaling of its row only (never in a sum).
const TRACE: f64 = 1e-200;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Site {
    pub component: usize,
    pub donor: bool,
    /// Equal sites of this kind on one molecule.
    pub count: u8,
}

/// E(T) of one kind of bond, m3/mol.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Law {
    /// `volume (exp(theta / T) - 1)`, theta = energy / R in K, volume = beta b_ij in m3/mol.
    Exp { theta: f64, volume: f64 },
    /// Geometric mean of the two compounds' own strengths (Elliott).
    Geometric([(f64, f64); 2]),
}

fn exp_law(theta: f64, volume: f64, t: f64) -> [f64; 3] {
    let q = theta / t;
    let e1 = volume * math::exp_m1(q);
    let e = e1 + volume;
    [e1, -e * q / t, e * q * (q + 2.0) / (t * t)]
}

impl Law {
    /// E, dE/dT, d2E/dT2.
    fn at(&self, t: f64) -> [f64; 3] {
        match *self {
            Self::Exp { theta, volume } => exp_law(theta, volume, t),
            Self::Geometric([(ti, vi), (tj, vj)]) => {
                let (a, b) = (exp_law(ti, vi, t), exp_law(tj, vj, t));
                let r = (a[0] * b[0]).sqrt();
                // Half the sum of the logarithmic derivatives.
                let (la, lb) = (a[1] / a[0], b[1] / b[0]);
                let l = 0.5 * (la + lb);
                let dl = 0.5 * (a[2] / a[0] - la * la + b[2] / b[0] - lb * lb);
                [r, r * l, r * (l * l + dl)]
            }
        }
    }
}

/// Every site of the model and which pairs can bond.
#[derive(Debug, Clone, PartialEq, Default)]
pub(super) struct SiteTable {
    pub sites: Vec<Site>,
    pub laws: Vec<Law>,
    /// (donor site, acceptor site, index in `laws`).
    pub bonds: Vec<(usize, usize, usize)>,
}

impl SiteTable {
    /// Whether any bond has both its sites present.
    pub fn bonded(&self, x: &[f64]) -> bool {
        self.bonds
            .iter()
            .any(|&(a, b, _)| x[self.sites[a].component] > 0.0 && x[self.sites[b].component] > 0.0)
    }

    /// The absent components that would bond to a present one: at infinite dilution their sites are not free.
    pub fn touched(&self, x: &[f64]) -> Vec<usize> {
        let mut v = Vec::new();
        for &(a, b, _) in &self.bonds {
            let (i, j) = (self.sites[a].component, self.sites[b].component);
            for (absent, present) in [(i, j), (j, i)] {
                if !(x[absent] > 0.0) && x[present] > 0.0 && !v.contains(&absent) {
                    v.push(absent);
                }
            }
        }
        v
    }

    /// Strengths at T for the amounts `n`.
    pub fn network(&self, t: f64, n: &[f64]) -> Network<'_> {
        let ns = self.sites.len();
        let mut e = [vec![0.0; ns * ns], vec![0.0; ns * ns], vec![0.0; ns * ns]];
        let at: Vec<[f64; 3]> = self.laws.iter().map(|l| l.at(t)).collect();
        for &(a, b, l) in &self.bonds {
            for (k, ek) in e.iter_mut().enumerate() {
                ek[a * ns + b] = at[l][k];
                ek[b * ns + a] = at[l][k];
            }
        }
        let m: Vec<f64> = self.sites.iter().map(|s| f64::from(s.count) * n[s.component]).collect();
        let present: Vec<usize> = (0..ns).filter(|&a| m[a] > 0.0).collect();
        // One compound with as many donors as acceptors, bonding to itself.
        let equal = match present[..] {
            [a, b]
                if self.sites[a].component == self.sites[b].component && self.sites[a].count == self.sites[b].count =>
            {
                Some((a, b))
            }
            _ => None,
        };
        Network {
            sites: &self.sites,
            n: ns,
            root_m: m.iter().map(|v| v.max(TRACE).sqrt()).collect(),
            m,
            e,
            equal,
        }
    }
}

/// The sites of one phase composition at one temperature.
#[derive(Debug, Clone)]
pub(super) struct Network<'a> {
    sites: &'a [Site],
    n: usize,
    /// Moles of each site, and their square roots (of a trace for an absent site).
    m: Vec<f64>,
    root_m: Vec<f64>,
    /// E and its first two temperature derivatives, n x n, symmetric.
    e: [Vec<f64>; 3],
    equal: Option<(usize, usize)>,
}

/// Solved site fractions at one u.
#[derive(Debug, Clone)]
pub(super) struct Bonding {
    pub u: f64,
    pub x: Vec<f64>,
    s: Vec<f64>,
    pub w: f64,
    /// Lower triangle of the Cholesky factor of `I + u sqrt(m_A m_B) X_A X_B E_AB`.
    factor: Vec<f64>,
}

/// In-place Cholesky factor of the lower triangle. The matrices here are positive definite by diagonal dominance (in
/// the scaling by X), so a pivot that is not positive means a value that is not finite.
fn factorise(h: &mut [f64], n: usize) -> bool {
    for j in 0..n {
        let mut d = h[j * n + j];
        for k in 0..j {
            d -= h[j * n + k] * h[j * n + k];
        }
        if !(d > 0.0) {
            return false;
        }
        let l = d.sqrt();
        h[j * n + j] = l;
        for i in (j + 1)..n {
            let mut s = h[i * n + j];
            for k in 0..j {
                s -= h[i * n + k] * h[j * n + k];
            }
            h[i * n + j] = s / l;
        }
    }
    true
}

fn substitute(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * n + k] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in (i + 1)..n {
            s -= l[k * n + i] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

fn not_converged(value: f64) -> ThermoError {
    ThermoError::InvalidInput {
        what: "CPA site fractions (not converged, last relative step)",
        value,
    }
}

impl Network<'_> {
    /// `sum_B m_B y_B E_AB` for every A, with E or one of its temperature derivatives.
    fn sum(&self, e: &[f64], y: &[f64], out: &mut [f64]) {
        for (a, o) in out.iter_mut().enumerate() {
            let mut s = 0.0;
            for b in 0..self.n {
                s += self.m[b] * y[b] * e[a * self.n + b];
            }
            *o = s;
        }
    }

    /// `sum_A m_A p_A q_A`.
    fn dot(&self, p: &[f64], q: &[f64]) -> f64 {
        let mut s = 0.0;
        for a in 0..self.n {
            s += self.m[a] * p[a] * q[a];
        }
        s
    }

    /// `diag_A + u sqrt(m_A m_B) X_A X_B E_AB`, lower triangle.
    fn matrix(&self, u: f64, x: &[f64], diag: impl Fn(usize) -> f64, h: &mut [f64]) {
        let n = self.n;
        for a in 0..n {
            for b in 0..a {
                h[a * n + b] = u * (self.root_m[a] * x[a]) * (self.root_m[b] * x[b]) * self.e[0][a * n + b];
            }
            h[a * n + a] = diag(a);
        }
    }

    fn q(&self, u: f64, x: &[f64], s: &[f64]) -> f64 {
        let mut q = 0.0;
        for a in 0..self.n {
            if self.m[a] > 0.0 {
                q += self.m[a] * (math::ln(x[a]) - x[a] + 1.0 - 0.5 * u * x[a] * s[a]);
            }
        }
        q
    }

    /// Site fractions at `u`. `start`: those of a nearby `u` in the same calculation.
    pub fn solve(&self, u: f64, start: Option<Vec<f64>>) -> Result<Bonding, ThermoError> {
        let n = self.n;
        let mut s = vec![0.0; n];
        let mut h = vec![0.0; n * n];
        let x = if let Some((a, b)) = self.equal {
            // 1 / X = 1 + u m E X. The absent sites follow from it without iteration.
            let mut x = vec![0.0; n];
            let k = u * self.m[a] * self.e[0][a * n + b];
            let v = 2.0 / (1.0 + (1.0 + 4.0 * k).sqrt());
            if !(v > 0.0) {
                return Err(not_converged(v));
            }
            x[a] = v;
            x[b] = v;
            self.sum(&self.e[0], &x, &mut s);
            for c in 0..n {
                if c != a && c != b {
                    x[c] = 1.0 / (1.0 + u * s[c]);
                }
            }
            x
        } else {
            self.iterate(u, start, &mut s, &mut h)?
        };
        self.sum(&self.e[0], &x, &mut s);
        self.matrix(u, &x, |_| 1.0, &mut h);
        if !factorise(&mut h, n) {
            return Err(not_converged(f64::NAN));
        }
        let w = 0.5 * self.dot(&x, &s);
        Ok(Bonding { u, x, s, w, factor: h })
    }

    fn iterate(&self, u: f64, start: Option<Vec<f64>>, s: &mut [f64], h: &mut [f64]) -> Result<Vec<f64>, ThermoError> {
        let n = self.n;
        let cold = start.is_none();
        let mut x = start.unwrap_or_else(|| vec![1.0; n]);
        self.sum(&self.e[0], &x, s);
        if cold {
            for _ in 0..DAMPED {
                for a in 0..n {
                    x[a] = 0.5 * (x[a] + 1.0 / (1.0 + u * s[a]));
                }
                self.sum(&self.e[0], &x, s);
            }
        }
        let mut d = vec![0.0; n];
        let mut trial = Vec::new();
        let mut last = f64::NAN;
        for _ in 0..MAX_STEPS {
            // Ascent of Q with m_A / X_A^2 replaced by (m_A / X_A)(1 + u S_A), its value at the solution (Michelsen
            // and Hendriks): negative definite everywhere, and still of second order.
            self.matrix(u, &x, |a| x[a] * (1.0 + u * s[a]), h);
            for (a, d) in d.iter_mut().enumerate() {
                *d = self.root_m[a] * (1.0 - x[a] * (1.0 + u * s[a]));
            }
            if !factorise(h, n) {
                return Err(not_converged(last));
            }
            substitute(h, n, &mut d);
            last = 0.0;
            for (d, r) in d.iter_mut().zip(&self.root_m) {
                *d /= r;
                last = last.max(d.abs());
            }
            if !last.is_finite() {
                return Err(not_converged(last));
            }
            if last <= 0.01 {
                for a in 0..n {
                    x[a] += x[a] * d[a];
                }
                self.sum(&self.e[0], &x, s);
                if last <= STEP_TOL {
                    return Ok(x);
                }
                continue;
            }
            // A long step must raise Q, and no X falls below a fifth of its value.
            let q0 = self.q(u, &x, s);
            let mut cut = 1.0;
            trial.resize(n, 0.0);
            for _ in 0..40 {
                for a in 0..n {
                    trial[a] = x[a] * (1.0 + cut * d[a]).max(0.2);
                }
                self.sum(&self.e[0], &trial, s);
                if self.q(u, &trial, s) >= q0 - 1e-14 * q0.abs() {
                    break;
                }
                cut *= 0.5;
            }
            x.copy_from_slice(&trial);
        }
        Err(not_converged(last))
    }

    /// X at `u + du`, first order: the start of the next solve of the same calculation.
    pub fn predict(&self, b: &Bonding, d_u: &[f64], du: f64) -> Vec<f64> {
        b.x.iter()
            .zip(d_u)
            .map(|(x, d)| (x * (1.0 + du * d).max(0.2)).min(1.0))
            .collect()
    }

    /// d ln X_A / dz where `c_A` is d(u S_A)/dz at fixed X.
    fn slope(&self, b: &Bonding, c: impl Fn(usize) -> f64) -> Vec<f64> {
        let mut d: Vec<f64> = (0..self.n).map(|a| -self.root_m[a] * b.x[a] * c(a)).collect();
        substitute(&b.factor, self.n, &mut d);
        for (d, r) in d.iter_mut().zip(&self.root_m) {
            *d /= r;
        }
        d
    }

    /// d ln X / du at constant T and n, and dW/du.
    pub fn by_u(&self, b: &Bonding) -> (Vec<f64>, f64) {
        let d = self.slope(b, |a| b.s[a]);
        let mut w = 0.0;
        for (a, d) in d.iter().enumerate() {
            w += self.m[a] * b.x[a] * b.s[a] * d;
        }
        (d, w)
    }

    /// F_a.
    pub fn f(&self, b: &Bonding) -> f64 {
        let mut f = 0.0;
        for a in 0..self.n {
            f += self.m[a] * (math::ln(b.x[a]) - 0.5 * b.x[a] + 0.5);
        }
        f
    }

    /// Adds `scale sum_(A in i) count_A y_A` to `out[i]`.
    fn per_component(&self, y: &[f64], scale: f64, out: &mut [f64]) {
        for (site, y) in self.sites.iter().zip(y) {
            out[site.component] += scale * f64::from(site.count) * y;
        }
    }

    /// dF_a / dn_i for the covolumes `b_i`.
    pub fn f_n(&self, b: &Bonding, b_i: &[f64]) -> Vec<f64> {
        let ln_x: Vec<f64> = b.x.iter().map(|x| math::ln(*x)).collect();
        let mut f: Vec<f64> = b_i.iter().map(|bi| -K * bi * b.u * b.u * b.w).collect();
        self.per_component(&ln_x, 1.0, &mut f);
        f
    }

    /// Every first and second derivative of F_a in T, V and n.
    pub fn second(&self, b: &Bonding, b_i: &[f64]) -> Second {
        let (n, nc, u) = (self.n, b_i.len(), b.u);
        let (u2, w) = (u * u, b.w);
        let (mut st, mut stt) = (vec![0.0; n], vec![0.0; n]);
        self.sum(&self.e[1], &b.x, &mut st);
        self.sum(&self.e[2], &b.x, &mut stt);
        let (d_u, w_u) = self.by_u(b);
        let d_t = self.slope(b, |a| u * st[a]);
        let (w_t, w_tt) = (0.5 * self.dot(&b.x, &st), 0.5 * self.dot(&b.x, &stt));
        let (mut dw_dt, mut tt) = (w_t, w_tt);
        for a in 0..n {
            dw_dt += self.m[a] * b.x[a] * b.s[a] * d_t[a];
            tt += self.m[a] * b.x[a] * st[a] * d_t[a];
        }
        // l_i = sum count d ln X / du, and its counterpart in T.
        let (mut l, mut l_t) = (vec![0.0; nc], vec![0.0; nc]);
        self.per_component(&d_u, 1.0, &mut l);
        self.per_component(&d_t, 1.0, &mut l_t);
        let c1 = K * u2;
        let c2 = K * K * (2.0 * u2 * u * w + u2 * u2 * w_u);
        let mut f_nn = vec![0.0; nc * nc];
        for i in 0..nc {
            for k in 0..nc {
                f_nn[i * nc + k] = c1 * (b_i[k] * l[i] + b_i[i] * l[k]) - c2 * b_i[i] * b_i[k];
            }
        }
        // The direct part of d/dn_k, for a compound with sites.
        let mut done = vec![false; nc];
        for site in self.sites {
            let k = site.component;
            if core::mem::replace(&mut done[k], true) {
                continue;
            }
            let d = self.slope(b, |a| {
                let mut c = 0.0;
                for (bb, s) in self.sites.iter().enumerate() {
                    if s.component == k {
                        c += f64::from(s.count) * b.x[bb] * self.e[0][a * n + bb];
                    }
                }
                u * c
            });
            for (site, d) in self.sites.iter().zip(&d) {
                f_nn[site.component * nc + k] += f64::from(site.count) * d;
            }
        }
        Second {
            f: self.f(b),
            f_t: -u * w_t,
            f_v: u2 * w,
            f_n: self.f_n(b, b_i),
            f_tt: -u * tt,
            f_tv: u2 * dw_dt,
            f_vv: -2.0 * u2 * u * w - u2 * u2 * w_u,
            f_nt: (0..nc).map(|i| l_t[i] - c1 * b_i[i] * dw_dt).collect(),
            f_nv: (0..nc)
                .map(|i| K * b_i[i] * (2.0 * u2 * u * w + u2 * u2 * w_u) - u2 * l[i])
                .collect(),
            f_nn,
        }
    }

    /// (F_VVV, F_VVT) of F_a, for the phase identification parameter.
    pub fn third(&self, b: &Bonding) -> (f64, f64) {
        let (n, u) = (self.n, b.u);
        let mut st = vec![0.0; n];
        self.sum(&self.e[1], &b.x, &mut st);
        let (d_u, w_u) = self.by_u(b);
        let d_t = self.slope(b, |a| u * st[a]);
        let y: Vec<f64> = (0..n).map(|a| b.x[a] * d_u[a]).collect();
        let z: Vec<f64> = (0..n).map(|a| b.x[a] * d_t[a]).collect();
        let (mut ey, mut ez, mut ety) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        self.sum(&self.e[0], &y, &mut ey);
        self.sum(&self.e[0], &z, &mut ez);
        self.sum(&self.e[1], &y, &mut ety);
        let (mut uuu, mut uut) = (-3.0 * self.dot(&y, &ey), -u * self.dot(&y, &ety));
        let mut dw_dt = 0.5 * self.dot(&b.x, &st);
        for a in 0..n {
            let m = self.m[a];
            uuu += 2.0 * m * d_u[a] * d_u[a] * d_u[a];
            uut += m * (2.0 * d_u[a] * d_u[a] * d_t[a] - 2.0 * st[a] * y[a] - 2.0 * y[a] * ez[a]);
            dw_dt += m * b.x[a] * b.s[a] * d_t[a];
        }
        // F_u = -W; u_V = -u^2, u_VV = 2 u^3, u_VVV = -6 u^4.
        let (u2, u4) = (u * u, u * u * u * u);
        (
            -uuu * u4 * u2 + 6.0 * w_u * u4 * u + 6.0 * b.w * u4,
            uut * u4 - 2.0 * dw_dt * u2 * u,
        )
    }
}

/// F_a and its derivatives; `f_nn` row-major.
#[derive(Debug, Clone)]
pub(super) struct Second {
    pub f: f64,
    pub f_t: f64,
    pub f_v: f64,
    pub f_n: Vec<f64>,
    pub f_tt: f64,
    pub f_tv: f64,
    pub f_vv: f64,
    pub f_nt: Vec<f64>,
    pub f_nv: Vec<f64>,
    pub f_nn: Vec<f64>,
}
