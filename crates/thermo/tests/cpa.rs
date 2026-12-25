//! Task K1 (D182): the CPA kernel against independent calculations. Limits were fixed before the first run.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::needless_range_loop,
    clippy::type_complexity,
    reason = "test file"
)]

mod cpa_sets;

use cpa_sets::{compound, model, pair, pairs};
use fs_numerics::{consts::R, math};
use fs_thermo::cpa::{CpaCompound, CpaEos, CpaPair, CrossRule, Physical, Scheme, SiteKind};
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, RootChoice, ThermoModel};

const LISTS: [&[&str]; 17] = [
    &["Water"],
    &["Methanol"],
    &["Water", "Methanol"],
    &["Water", "TEG"],
    &["Water", "MEG"],
    &["Water", "Carbon dioxide"],
    &["Water", "Methane"],
    &["Water", "Methanol", "Methane"],
    &["Water", "Methanol", "Carbon dioxide", "Methane"],
    &["Water", "Hydrogen sulfide", "Carbon dioxide", "Methane", "Propane"],
    &["Water", "Benzene", "N-heptane"],
    &["Water", "DEG", "PG", "N-heptane"],
    &["Water", "Methanol", "MEG", "Toluene", "Methane"],
    &["TEG", "N-heptane", "Methane"],
    &["Water", "Benzene", "Carbon dioxide"],
    &["Water", "TEG, D185"],
    &["Water", "TEG, D185", "Carbon dioxide", "Methane"],
];

/// States per mixture in the tests with difference quotients. A debug build is ten times slower and takes a quarter.
const DIFFERENCES: usize = if cfg!(debug_assertions) { 15 } else { 60 };

/// xorshift64*, uniform in [0, 1).
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
    fn log(&mut self, lo: f64, hi: f64) -> f64 {
        math::exp(self.within(math::ln(lo), math::ln(hi)))
    }
    /// Mole fractions, now and then with a small one.
    fn x(&mut self, n: usize) -> Vec<f64> {
        let mut x: Vec<f64> = (0..n)
            .map(|_| {
                let v = self.within(0.02, 1.0);
                if n > 1 && self.next() < 0.15 { v * 1e-4 } else { v }
            })
            .collect();
        let s: f64 = x.iter().sum();
        x.iter_mut().for_each(|v| *v /= s);
        x
    }
}

// ---------------------------------------------------------------- an independent model, written from the equations

/// Site (component, count, donor). One entry per kind, as printed equations group them.
struct Reference {
    n: usize,
    comps: Vec<CpaCompound>,
    names: Vec<String>,
    b: Vec<f64>,
    sites: Vec<(usize, f64, bool)>,
}

/// Values at one temperature: a_ij and the strength of each bond without g.
/// Site kinds of the largest mixture here, at most.
const NS: usize = 8;
type Square = [[f64; NS]; NS];

struct AtT {
    t: f64,
    aij: Vec<Vec<f64>>,
    d: Square,
}

impl Reference {
    fn new(names: &[&str]) -> Self {
        let comps: Vec<CpaCompound> = names.iter().map(|n| compound(n)).collect();
        let b = comps
            .iter()
            .map(|c| match c.physical {
                Physical::Srk => 0.086_640_349_964_957_72 * R * c.critical.tc / c.critical.pc,
                Physical::Fitted { b, .. } => b,
            })
            .collect();
        let mut sites = Vec::new();
        for (i, c) in comps.iter().enumerate() {
            match c.scheme {
                Scheme::Inert => {}
                Scheme::TwoB(_) => sites.extend([(i, 1.0, true), (i, 1.0, false)]),
                Scheme::FourC(_) => sites.extend([(i, 2.0, true), (i, 2.0, false)]),
                Scheme::Solvating(kind) => sites.push((i, 1.0, kind == SiteKind::Donor)),
            }
        }
        Self {
            n: names.len(),
            comps,
            names: names.iter().map(ToString::to_string).collect(),
            b,
            sites,
        }
    }

    fn a(&self, i: usize, t: f64) -> f64 {
        let c = &self.comps[i];
        let (a0, c1, tc) = match c.physical {
            Physical::Srk => {
                let (tc, w) = (c.critical.tc, c.critical.omega);
                let m = 0.480 + 1.574 * w - 0.176 * w * w;
                (0.427_480_233_540_341_4 * (R * tc) * (R * tc) / c.critical.pc, m, tc)
            }
            Physical::Fitted { a0, c1, tc, .. } => (a0, c1, tc),
        };
        let s = 1.0 + c1 * (1.0 - (t / tc).sqrt());
        a0 * s * s
    }

    fn strength(&self, i: usize, j: usize, t: f64) -> f64 {
        let bond = |k: usize| match self.comps[k].scheme {
            Scheme::TwoB(b) | Scheme::FourC(b) => Some(b),
            _ => None,
        };
        let f = |e: f64, beta: f64, b: f64| (math::exp(e / (R * t)) - 1.0) * beta * b;
        let mean = 0.5 * (self.b[i] + self.b[j]);
        if i == j {
            return bond(i).map_or(0.0, |p| f(p.energy, p.beta, self.b[i]));
        }
        match (pair(&self.names[i], &self.names[j]).1, bond(i), bond(j)) {
            (CrossRule::Cr1, Some(p), Some(q)) => f(0.5 * (p.energy + q.energy), (p.beta * q.beta).sqrt(), mean),
            (CrossRule::ElliottModified { e }, Some(p), Some(q)) => {
                (f(p.energy, p.beta, self.b[i]) * f(q.energy, q.beta, self.b[j])).sqrt() * (1.0 - e)
            }
            (CrossRule::Elliott, Some(p), Some(q)) => {
                (f(p.energy, p.beta, self.b[i]) * f(q.energy, q.beta, self.b[j])).sqrt()
            }
            (CrossRule::Solvation { beta }, Some(p), None) | (CrossRule::Solvation { beta }, None, Some(p)) => {
                f(0.5 * p.energy, beta, mean)
            }
            _ => 0.0,
        }
    }

    fn at(&self, t: f64) -> AtT {
        let mut aij = vec![vec![0.0; self.n]; self.n];
        for i in 0..self.n {
            for j in 0..self.n {
                let k = pair(&self.names[i], &self.names[j]).0;
                let k = if i == j { 0.0 } else { k[0] + k[1] * t + k[2] / t };
                aij[i][j] = (self.a(i, t) * self.a(j, t)).sqrt() * (1.0 - k);
            }
        }
        let mut d = [[0.0; NS]; NS];
        for (a, p) in self.sites.iter().enumerate() {
            for (b, q) in self.sites.iter().enumerate() {
                if p.2 != q.2 {
                    d[a][b] = self.strength(p.0, q.0, t);
                }
            }
        }
        AtT { t, aij, d }
    }

    fn moles(&self, n: &[f64]) -> Vec<f64> {
        self.sites.iter().map(|s| s.1 * n[s.0]).collect()
    }

    /// Site fractions from the equations 1 / X = 1 + (g / V) sum m X D, by Newton on their residuals with full
    /// elimination. A positive solution is the only one, so its residual is the check.
    fn fractions(&self, at: &AtT, g_v: f64, m: &[f64], start: Option<&[f64]>) -> Vec<f64> {
        let ns = m.len();
        let mut x = start.map_or_else(|| vec![0.3; ns], <[f64]>::to_vec);
        for _ in 0..300 {
            let mut j = [[0.0; NS]; NS];
            let mut r = [0.0; NS];
            let mut worst = 0.0f64;
            for a in 0..ns {
                let s: f64 = (0..ns).map(|b| m[b] * x[b] * at.d[a][b]).sum();
                r[a] = 1.0 - x[a] - x[a] * g_v * s;
                worst = worst.max((r[a] / (x[a] + x[a] * g_v * s)).abs());
                for b in 0..ns {
                    j[a][b] = x[a] * g_v * m[b] * at.d[a][b];
                }
                j[a][a] += 1.0 + g_v * s;
            }
            if worst < 1e-15 {
                break;
            }
            let dx = gauss(j, r, ns);
            let mut big = 0.0f64;
            for a in 0..ns {
                let new = (x[a] + dx[a]).clamp(0.1 * x[a], 1.0);
                big = big.max((new / x[a] - 1.0).abs());
                x[a] = new;
            }
            if big < 1e-14 {
                break;
            }
        }
        x
    }

    /// F(T, V, n) of the equations.
    fn f(&self, at: &AtT, v: f64, n: &[f64]) -> f64 {
        let b: f64 = (0..self.n).map(|i| n[i] * self.b[i]).sum();
        let mut a = 0.0;
        for i in 0..self.n {
            for j in 0..self.n {
                a += n[i] * n[j] * at.aij[i][j];
            }
        }
        let nt: f64 = n.iter().sum();
        let m = self.moles(n);
        let g = 1.0 / (1.0 - 1.9 * b / (4.0 * v));
        let x = self.fractions(at, g / v, &m, None);
        // ln X - X / 2 + 1/2 with 1 - X = X (g / V) sum m X D, so that a gas keeps its digits.
        let mut bonds = 0.0;
        for k in 0..m.len() {
            let s: f64 = (0..m.len()).map(|l| m[l] * x[l] * at.d[k][l]).sum();
            let bound = x[k] * g / v * s;
            bonds += m[k] * (math::ln_1p(-bound) + 0.5 * bound);
        }
        -nt * math::ln_1p(-b / v) - a / (b * R * at.t) * math::ln_1p(b / v) + bonds
    }

    fn mixture(&self, at: &AtT, x: &[f64]) -> (f64, f64, Vec<f64>) {
        let b: f64 = (0..self.n).map(|i| x[i] * self.b[i]).sum();
        let mut a = 0.0;
        for i in 0..self.n {
            for j in 0..self.n {
                a += x[i] * x[j] * at.aij[i][j];
            }
        }
        (a, b, self.moles(x))
    }

    /// P(v) of one mole in the form of the design, with h = sum n (1 - X), and the site fractions.
    fn p(&self, at: &AtT, v: f64, mix: &(f64, f64, Vec<f64>), start: Option<&[f64]>) -> (f64, Vec<f64>) {
        let (a, b, m) = mix;
        let eta = b / (4.0 * v);
        let g = 1.0 / (1.0 - 1.9 * eta);
        let free = self.fractions(at, g / v, m, start);
        let h: f64 = (0..m.len()).map(|k| m[k] * (1.0 - free[k])).sum();
        let rt = R * at.t;
        let p = rt / (v - b) - a / (v * (v + b)) - 0.5 * rt / v * (1.0 + 1.9 * eta * g) * h;
        (p, free)
    }
}

fn gauss(mut a: Square, mut b: [f64; NS], n: usize) -> [f64; NS] {
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap();
        a.swap(k, p);
        b.swap(k, p);
        for i in (k + 1)..n {
            let l = a[i][k] / a[k][k];
            for j in k..n {
                a[i][j] -= l * a[k][j];
            }
            b[i] -= l * b[k];
        }
    }
    for i in (0..n).rev() {
        for j in (i + 1)..n {
            b[i] -= a[i][j] * b[j];
        }
        b[i] /= a[i][i];
    }
    b
}

/// Twice the precision of f64: an unevaluated sum. Dekker's and Knuth's exact sums and products.
#[derive(Clone, Copy)]
struct Dd(f64, f64);
impl Dd {
    fn sum(a: f64, b: f64) -> Self {
        let s = a + b;
        let t = s - a;
        Self(s, (a - (s - t)) + (b - t))
    }
    fn add(self, o: Self) -> Self {
        let s = Self::sum(self.0, o.0);
        let t = Self::sum(self.1, o.1);
        let r = Self::sum(s.0, s.1 + t.0);
        Self::sum(r.0, r.1 + t.1)
    }
    fn mul(self, o: Self) -> Self {
        let split = |a: f64| {
            let c = 134_217_729.0 * a;
            let h = c - (c - a);
            (h, a - h)
        };
        let p = self.0 * o.0;
        let ((ah, al), (bh, bl)) = (split(self.0), split(o.0));
        let e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
        Self::sum(p, e + self.0 * o.1 + self.1 * o.0)
    }
}

/// The site fractions refined with residuals in twice the precision.
fn precise(at: &AtT, g_v: f64, m: &[f64], x0: &[f64]) -> (Vec<Dd>, f64) {
    let ns = m.len();
    let mut x: Vec<Dd> = x0.iter().map(|v| Dd(*v, 0.0)).collect();
    let mut worst = f64::NAN;
    for _ in 0..6 {
        let mut j = [[0.0; NS]; NS];
        let mut r = [0.0; NS];
        worst = 0.0;
        for a in 0..ns {
            let mut s = Dd(1.0, 0.0);
            for b in 0..ns {
                let c = Dd(m[b], 0.0).mul(Dd(at.d[a][b], 0.0)).mul(Dd(g_v, 0.0));
                s = s.add(c.mul(x[b]));
                j[a][b] = x[a].0 * c.0;
            }
            j[a][a] += s.0;
            let q = x[a].mul(s);
            r[a] = Dd(1.0, 0.0).add(Dd(-q.0, -q.1)).0;
            worst = worst.max(r[a].abs());
        }
        let dx = gauss(j, r, ns);
        for a in 0..ns {
            x[a] = x[a].add(Dd(dx[a], 0.0));
        }
    }
    (x, worst)
}

// ---------------------------------------------------------------------------------------------------- the tests

fn srk_twin(names: &[&str]) -> CubicEos {
    let consts = names
        .iter()
        .map(|n| {
            let c = compound(n).critical;
            CubicConstants {
                tc: c.tc,
                pc: c.pc,
                omega: c.omega,
                water: false,
            }
        })
        .collect();
    let mut cfg = EosConfig::new(EosFamily::Srk, names.len());
    for p in pairs(names) {
        cfg.kij.set(p.i, p.j, p.kij[0], p.kij[1], p.kij[2]).unwrap();
    }
    CubicEos::new(consts, cfg).unwrap()
}

/// Without association: the bits of the engine's SRK, in every method of the interface.
#[test]
fn without_association_the_bits_of_srk() {
    // Carbon dioxide and hydrogen sulfide have a site each, and nothing to bond to. Water is in the list at zero flow.
    let names = ["Methane", "Propane", "Carbon dioxide", "Hydrogen sulfide", "N-heptane"];
    let (cpa, srk) = (model(&names), srk_twin(&names));
    let with: Vec<&str> = names.iter().copied().chain(["Water"]).collect();
    let wet = model(&with);
    let mut rng = Rng(11);
    let mut n = 0;
    for _ in 0..2000 {
        let (t, p, x) = (rng.within(200.0, 600.0), rng.log(1e3, 5e7), rng.x(5));
        for root in [RootChoice::Vapour, RootChoice::Liquid, RootChoice::MinGibbs] {
            let (e, s) = (cpa.eval(t, p, &x, root).unwrap(), srk.eval(t, p, &x, root).unwrap());
            assert_eq!(e, s);
            assert_eq!(
                cpa.eval_with_derivs(t, p, &x, root).unwrap(),
                srk.eval_with_derivs(t, p, &x, root).unwrap()
            );
            assert_eq!(
                cpa.residual(t, p, &x, root).unwrap(),
                srk.residual(t, p, &x, root).unwrap()
            );
            assert_eq!(
                ThermoModel::label(&cpa, t, p, &x, root).unwrap(),
                ThermoModel::label(&srk, t, p, &x, root).unwrap()
            );
            assert_eq!(cpa.pressure(t, s.v, &x).unwrap(), srk.pressure(t, s.v, &x).unwrap());
            assert_eq!(cpa.helmholtz(t, s.v, &x).unwrap(), srk.helmholtz(t, s.v, &x).unwrap());
            // Water absent: the compounds present keep the bits.
            let mut xw = x.clone();
            xw.push(0.0);
            let (w, dw) = wet.eval_with_derivs(t, p, &xw, root).unwrap();
            let (_, ds) = srk.eval_with_derivs(t, p, &x, root).unwrap();
            let we = wet.eval(t, p, &xw, root).unwrap();
            assert_eq!((we.v, we.z, we.n_roots), (s.v, s.z, s.n_roots));
            assert_eq!(we.ln_phi[..5], s.ln_phi[..]);
            for i in 0..5 {
                for j in 0..5 {
                    assert_eq!(dw.dlnphi_dn[(i, j)], ds.dlnphi_dn[(i, j)]);
                }
            }
            // Absent water has the value a trace of it has.
            let tiny: Vec<f64> = x.iter().copied().chain([1e-13]).collect();
            if let Ok(tr) = wet.eval_with_derivs(t, p, &tiny, root)
                && (tr.0.v / w.v - 1.0).abs() < 1e-9
            {
                n += 1;
                assert!((tr.0.ln_phi[5] - we.ln_phi[5]).abs() < 1e-7 * we.ln_phi[5].abs().max(1.0));
                assert!((we.ln_phi[5] - w.ln_phi[5]).abs() < 1e-11 * we.ln_phi[5].abs().max(1.0));
            }
        }
    }
    println!("bits of SRK: 2000 states x 3 roots, 0 differ; trace of water compared at {n}");
    assert!(n > 5000);
}

/// Fourth-order difference quotient. Of the steps h, h/3, h/9, ... h/243 the one that agrees best with its neighbour: long
/// steps fail next to a limit of stability, short ones drown in rounding. The value under test plays no part.
fn five(f: impl Fn(f64) -> f64, h: f64) -> (f64, f64) {
    let d = |h: f64| (8.0 * (f(h) - f(-h)) - (f(2.0 * h) - f(-2.0 * h))) / (12.0 * h);
    let (mut last, mut best, mut h) = (d(h), (f64::NAN, h), h);
    let mut gap = f64::INFINITY;
    for _ in 0..5 {
        h /= 3.0;
        let q = d(h);
        if (q - last).abs() < gap {
            gap = (q - last).abs();
            best = (q, h);
        }
        last = q;
    }
    best
}

fn bump(n: &[f64], i: usize, d: f64) -> Vec<f64> {
    let mut m = n.to_vec();
    m[i] += d;
    m
}

/// F and its first derivatives against the independent F (limit 1e-8), the second against differences of the first
/// (1e-6), Gibbs-Duhem and the Euler sums (1e-10).
#[test]
fn derivatives_of_f() {
    let mut rng = Rng(5);
    let (mut w0, mut w1, mut w2, mut wgd, mut w3) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut states = 0;
    for names in LISTS {
        let (m, r) = (model(names), Reference::new(names));
        for _ in 0..DIFFERENCES {
            states += 1;
            let nc = names.len();
            let t = rng.within(230.0, 650.0);
            let n: Vec<f64> = (0..nc).map(|_| rng.within(0.05, 1.5)).collect();
            let nt: f64 = n.iter().sum();
            let b: f64 = (0..nc).map(|i| n[i] * r.b[i]).sum();
            let y = if rng.next() < 0.3 {
                rng.log(1e-6, 0.1)
            } else {
                rng.within(0.1, 0.95)
            };
            let v = b / y;
            let h = m.helmholtz(t, v, &n).unwrap();
            let at = r.at(t);
            let f = r.f(&at, v, &n);
            w0 = w0.max(((h.f - f) / f.abs().max(nt * 1e-3)).abs());
            let (ht, hv) = (2e-3 * t, 1e-3 * (v - b));
            let hn: Vec<f64> = (0..nc).map(|i| 1e-3 * n[i].min((v - b) / r.b[i])).collect();
            let err = |a: f64, num: (f64, f64), scale: f64| ((a - num.0) / a.abs().max(scale)).abs();
            let mut e1 = vec![
                err(h.f_t, five(|d| r.f(&r.at(t + d), v, &n), ht), f.abs() / t),
                err(h.f_v, five(|d| r.f(&at, v + d, &n), hv), f.abs() / v),
            ];
            for i in 0..nc {
                e1.push(err(
                    h.f_n[i],
                    five(|d| r.f(&at, v, &bump(&n, i, d)), hn[i]),
                    f.abs().max(1.0),
                ));
            }
            w1 = e1.into_iter().fold(w1, f64::max);
            let hh = |t: f64, v: f64, n: &[f64]| m.helmholtz(t, v, n).unwrap();
            let mut e2 = vec![
                err(h.f_tt, five(|d| hh(t + d, v, &n).f_t, ht), h.f_t.abs() / t),
                err(h.f_tv, five(|d| hh(t, v + d, &n).f_t, hv), h.f_v.abs() / t),
                err(h.f_vv, five(|d| hh(t, v + d, &n).f_v, hv), h.f_v.abs() / v),
            ];
            for i in 0..nc {
                e2.push(err(h.f_nt[i], five(|d| hh(t + d, v, &n).f_n[i], ht), 1e-3 / t));
                e2.push(err(h.f_nv[i], five(|d| hh(t, v + d, &n).f_n[i], hv), h.f_v.abs() / nt));
                for j in 0..nc {
                    let num = five(|d| hh(t, v, &bump(&n, j, d)).f_n[i], hn[j]);
                    e2.push(err(h.f_nn[(i, j)], num, 1e-3 / nt));
                    assert!((h.f_nn[(i, j)] - h.f_nn[(j, i)]).abs() <= 1e-13 * h.f_nn[(i, j)].abs().max(1.0 / nt));
                }
            }
            w2 = e2.into_iter().fold(w2, f64::max);
            // F is homogeneous: V F_V + sum n F_n = F, and the same for F_n: V F_nV + sum_j n_j F_nn = 0.
            let mut s = v * h.f_v - h.f;
            let mut size = h.f.abs() + (v * h.f_v).abs();
            for i in 0..nc {
                s += n[i] * h.f_n[i];
                size += (n[i] * h.f_n[i]).abs();
                let mut q = v * h.f_nv[i];
                let mut z = q.abs();
                for j in 0..nc {
                    q += n[j] * h.f_nn[(i, j)];
                    z += (n[j] * h.f_nn[(i, j)]).abs();
                }
                w3 = w3.max((q / z).abs());
            }
            w3 = w3.max((s / size).abs());
            // Gibbs-Duhem at T, P: sum_j n_j d ln phi_j / d n_i = 0.
            let x: Vec<f64> = n.iter().map(|q| q / nt).collect();
            let p = rng.log(1e3, 5e7);
            for root in [RootChoice::Vapour, RootChoice::Liquid] {
                let (e, d) = m.eval_with_derivs(t, p, &x, root).unwrap();
                for i in 0..nc {
                    let s: f64 = (0..nc).map(|j| x[j] * d.dlnphi_dn[(j, i)]).sum();
                    let z: f64 = (0..nc).map(|j| (x[j] * d.dlnphi_dn[(j, i)]).abs()).sum();
                    wgd = wgd.max(s.abs() / z.max(1.0));
                }
                // sum x d ln phi / dP = (Z - 1) / P.
                let s: f64 = (0..nc).map(|j| x[j] * d.dlnphi_dp[j]).sum();
                wgd = wgd.max((s * p - (e.z - 1.0)).abs() / e.z.max(1.0));
            }
        }
    }
    println!(
        "{states} states: F {w0:.1e}; first {w1:.1e} (1e-8); second {w2:.1e} (1e-6); Euler {w3:.1e}; Gibbs-Duhem {wgd:.1e} (1e-10)"
    );
    assert!(w0 < 1e-12 && w1 < 1e-8 && w2 < 1e-6 && w3 < 1e-10 && wgd < 1e-10);
}

/// ln phi and v at T, P: the two routes agree, and their derivatives against differences (1e-6, and 16 ulp of
/// max(1, |ln phi|) in each value for the quotient). H, S, Cp against ln phi. Pi against differences of P.
#[test]
fn derivatives_at_t_p() {
    let mut rng = Rng(7);
    let (mut wa, mut wd, mut wr, mut wpi, mut count) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0);
    for names in LISTS {
        let m = model(names);
        let nc = names.len();
        for _ in 0..DIFFERENCES {
            let (t, p, x) = (rng.within(230.0, 650.0), rng.log(1e3, 5e7), rng.x(nc));
            for root in [RootChoice::Vapour, RootChoice::Liquid] {
                let (e, d) = m.eval_with_derivs(t, p, &x, root).unwrap();
                let h = m.helmholtz(t, e.v, &x).unwrap();
                for i in 0..nc {
                    let alt = h.f_n[i] - math::ln(e.z);
                    wa = wa.max((alt - e.ln_phi[i]).abs() / e.ln_phi[i].abs().max(1.0));
                }
                let pe = m.pressure(t, e.v, &x).unwrap();
                // Next to a limit of stability the derivatives have no useful difference quotient.
                if -pe.dp_dv * e.v < 0.05 * p.max(R * t / e.v) {
                    continue;
                }
                count += 1;
                let big = e.ln_phi.iter().fold(1.0f64, |a, b| a.max(b.abs()));
                let noise = 16.0 * f64::EPSILON * big;
                // `unit`: 1 for ln phi, the volume for v.
                let mut check = |a: f64, num: (f64, f64), scale: f64, unit: f64| {
                    let e = ((a - num.0).abs() - noise * unit / num.1).max(0.0);
                    wd = wd.max(e / a.abs().max(scale));
                };
                let (ht, hp) = (5e-4 * t, 1e-3 * p);
                let ev = |t: f64, p: f64, n: &[f64]| {
                    let s: f64 = n.iter().sum();
                    let y: Vec<f64> = n.iter().map(|q| q / s).collect();
                    m.eval(t, p, &y, root).unwrap()
                };
                for i in 0..nc {
                    check(d.dlnphi_dt[i], five(|q| ev(t + q, p, &x).ln_phi[i], ht), 1.0 / t, 1.0);
                    check(d.dlnphi_dp[i], five(|q| ev(t, p + q, &x).ln_phi[i], hp), 1.0 / p, 1.0);
                    for j in 0..nc {
                        let hn = 1e-3 * x[j];
                        check(
                            d.dlnphi_dn[(i, j)],
                            five(|q| ev(t, p, &bump(&x, j, q)).ln_phi[i], hn),
                            1.0,
                            1.0,
                        );
                    }
                }
                check(d.dv_dt, five(|q| ev(t + q, p, &x).v, ht), e.v / t, e.v);
                check(d.dv_dp, five(|q| ev(t, p + q, &x).v, hp), e.v / p, e.v);
                // G = sum x ln phi R T; H = -R T^2 d(G / RT)/dT; Cp = dH/dT.
                let r = m.residual(t, p, &x, root).unwrap();
                let g: f64 = (0..nc).map(|i| x[i] * e.ln_phi[i]).sum();
                let ht_: f64 = (0..nc).map(|i| x[i] * d.dlnphi_dt[i]).sum();
                let cp = five(|q| m.residual(t + q, p, &x, root).unwrap().h, ht).0;
                wr = wr.max((r.g / (R * t) - g).abs() / big);
                wr = wr.max((r.h / (R * t) + t * ht_).abs() / (r.h / (R * t)).abs().max(1.0));
                wd = wd.max((r.cp - cp).abs() / r.cp.abs().max(R));
                // Pi from differences of the analytic dP/dv and dP/dT.
                let hv = 1e-3 * (e.v - m.covolume(&x));
                let vt = five(|q| m.pressure(t, e.v + q, &x).unwrap().dp_dt, hv).0;
                let vv = five(|q| m.pressure(t, e.v + q, &x).unwrap().dp_dv, hv).0;
                let pi = e.v * (vt / pe.dp_dt - vv / pe.dp_dv);
                let own = m.phase_identification_at(t, p, &x, root).unwrap();
                let size = e.v * ((vt / pe.dp_dt).abs() + (vv / pe.dp_dv).abs());
                wpi = wpi.max((own - pi).abs() / size);
            }
        }
    }
    println!(
        "{count} states: two routes of ln phi {wa:.1e}; derivatives at T, P {wd:.1e} (1e-6); G, H {wr:.1e}; Pi {wpi:.1e}"
    );
    assert!(count > 16 * DIFFERENCES);
    assert!(wa < 1e-11 && wd < 1e-6 && wr < 1e-10 && wpi < 1e-6);
}

/// Site fractions against a solution with residuals in twice the precision, limit 1e-12.
#[test]
fn site_fractions_high_precision() {
    let mut rng = Rng(3);
    let (mut worst, mut rel, mut left, mut count, mut lowest) = (0.0f64, 0.0f64, 0.0f64, 0, 1.0f64);
    for names in LISTS {
        let (m, r) = (model(names), Reference::new(names));
        for k in 0..200 {
            let (t, mut x) = (rng.within(200.0, 700.0), rng.x(names.len()));
            if k % 10 == 0 && x.len() > 1 {
                // A compound at zero amount.
                let l = x.len() - 1;
                x[l] = 0.0;
            }
            let b: f64 = (0..x.len()).map(|i| x[i] * r.b[i]).sum();
            let v = b / if k % 2 == 0 {
                rng.log(1e-7, 0.99)
            } else {
                rng.within(0.3, 0.99)
            };
            let g_v = 1.0 / (1.0 - 1.9 * b / (4.0 * v)) / v;
            let (at, mo) = (r.at(t), r.moles(&x));
            let (ex, res) = precise(&at, g_v, &mo, &r.fractions(&at, g_v, &mo, None));
            left = left.max(res);
            for (s, e) in m.site_fractions(t, v, &x).unwrap().iter().zip(&ex) {
                count += 1;
                lowest = lowest.min(e.0);
                worst = worst.max((s.free - e.0).abs());
                rel = rel.max((s.free / e.0 - 1.0).abs());
            }
        }
    }
    println!(
        "{count} site fractions, lowest {lowest:.1e}: absolute {worst:.1e}, relative {rel:.1e} (1e-12); residual left {left:.1e}"
    );
    assert!(left < 1e-28 && worst < 1e-12 && rel < 1e-12);
}

/// The model of `names` with other schemes for some of them.
fn with_schemes(names: &[&str], change: &[(usize, Scheme)]) -> CpaEos {
    let mut c: Vec<CpaCompound> = names.iter().map(|n| compound(n)).collect();
    let mut p = pairs(names);
    for &(i, scheme) in change {
        c[i].scheme = scheme;
        if scheme == Scheme::Inert {
            p.iter_mut()
                .filter(|q| q.i == i || q.j == i)
                .for_each(|q| q.rule = CrossRule::None);
        }
    }
    CpaEos::new(&c, &p).unwrap()
}

/// With one associating compound that has as many donors as acceptors, the kind of the solvating site changes nothing:
/// limits 1e-12 on ln phi and v, 1e-10 on the derivatives.
#[test]
fn site_kind_changes_no_binary() {
    let mut rng = Rng(21);
    let (mut value, mut deriv, mut count) = (0.0f64, 0.0f64, 0);
    for a in ["Water", "Methanol", "MEG", "TEG"] {
        for s in ["Benzene", "Toluene", "Carbon dioxide", "Hydrogen sulfide"] {
            let names = [a, s];
            let m = [SiteKind::Donor, SiteKind::Acceptor].map(|k| with_schemes(&names, &[(1, Scheme::Solvating(k))]));
            for _ in 0..60 {
                let (t, p, x) = (rng.within(230.0, 650.0), rng.log(1e3, 5e7), rng.x(2));
                for root in [RootChoice::Vapour, RootChoice::Liquid] {
                    let [(e, d), (f, g)] = [0, 1].map(|k: usize| m[k].eval_with_derivs(t, p, &x, root).unwrap());
                    count += 1;
                    assert_eq!(e.n_roots, f.n_roots);
                    value = value.max((e.v / f.v - 1.0).abs());
                    for i in 0..2 {
                        value = value.max((e.ln_phi[i] - f.ln_phi[i]).abs() / e.ln_phi[i].abs().max(1.0));
                        for (q, w, scale) in [
                            (d.dlnphi_dt[i], g.dlnphi_dt[i], 1.0 / t),
                            (d.dlnphi_dp[i], g.dlnphi_dp[i], 1.0 / p),
                            (d.dlnphi_dn[(i, 0)], g.dlnphi_dn[(i, 0)], 1.0),
                            (d.dlnphi_dn[(i, 1)], g.dlnphi_dn[(i, 1)], 1.0),
                        ] {
                            deriv = deriv.max((q - w).abs() / q.abs().max(scale));
                        }
                    }
                }
            }
        }
    }
    println!(
        "{count} binary states, donor against acceptor: values {value:.1e} (1e-12), derivatives {deriv:.1e} (1e-10)"
    );
    assert!(value < 1e-12 && deriv < 1e-10);
}

/// Water, benzene and carbon dioxide: benzene takes water's hydrogens, carbon dioxide its lone pairs, so neither takes
/// the other's sites. Site fractions against the solution in twice the precision, limit 1e-12.
#[test]
fn aromatics_and_acid_gases_do_not_compete() {
    let names = ["Water", "Benzene", "Carbon dioxide"];
    let (t, x) = (323.15, [0.6, 0.2, 0.2]);
    let (m, r) = (model(&names), Reference::new(&names));
    let v = m.eval(t, 1e7, &x, RootChoice::Liquid).unwrap().v;
    let free = |m: &CpaEos| -> Vec<f64> { m.site_fractions(t, v, &x).unwrap().iter().map(|s| s.free).collect() };
    // Water's hydrogens, water's lone pairs, benzene, carbon dioxide.
    let both = free(&m);
    let b: f64 = (0..3).map(|i| x[i] * r.b[i]).sum();
    let g_v = 1.0 / (1.0 - 1.9 * b / (4.0 * v)) / v;
    let (at, mo) = (r.at(t), r.moles(&x));
    let (exact, left) = precise(&at, g_v, &mo, &r.fractions(&at, g_v, &mo, None));
    let worst = both
        .iter()
        .zip(&exact)
        .map(|(a, e)| (a / e.0 - 1.0).abs())
        .fold(0.0, f64::max);
    println!("water, benzene, CO2, free: {both:.6?}; against the precise solution {worst:.1e} (1e-12)");
    assert!(left < 1e-28 && worst < 1e-12);
    // Every bond has one donor and one acceptor.
    let bound = |k: usize| mo[k] * (1.0 - both[k]);
    assert!((bound(0) + bound(3) - bound(1) - bound(2)).abs() < 1e-13);

    // Taking away one compound's site must not free the other: it can only lose the sites that were left open for it.
    let no_benzene = free(&with_schemes(&names, &[(1, Scheme::Inert)]));
    let no_co2 = free(&with_schemes(&names, &[(2, Scheme::Inert)]));
    println!(
        "CO2 free {:.6}, with benzene's site away {:.6}; benzene free {:.6}, with CO2's away {:.6}",
        both[3], no_benzene[2], both[2], no_co2[2]
    );
    assert!(both[3] < no_benzene[2] && both[2] < no_co2[2]);
    // Two sites of one kind do compete: the opposite sign.
    let same = free(&with_schemes(&names, &[(1, Scheme::Solvating(SiteKind::Donor))]));
    println!("both of one kind: CO2 free {:.6}", same[3]);
    assert!(same[3] > no_benzene[2]);
}

/// Every rising root of P(v) = p found by a fine scan, refined by bisection. The unknown is q = b / (v - b).
fn scan(r: &Reference, at: &AtT, p: f64, x: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    const N: usize = 500;
    let mix = r.mixture(at, x);
    let b = mix.1;
    let mut free: Option<Vec<f64>> = None;
    let mut f = |q: f64| {
        let (v, s) = r.p(at, b + b / q, &mix, free.as_deref());
        free = Some(s);
        v - p
    };
    let q = |k: usize| lo * math::exp(math::ln(hi / lo) * k as f64 / N as f64);
    let mut g: Vec<(f64, f64)> = (0..=N).map(|k| (q(k), 0.0)).collect();
    for e in &mut g {
        e.1 = f(e.0);
    }
    // Two close roots between grid points show as an extremum that does not reach zero: follow it.
    let mut extra = Vec::new();
    for w in g.windows(3) {
        let top = w[1].1 >= w[0].1 && w[1].1 >= w[2].1 && w[1].1 < 0.0;
        let bottom = w[1].1 <= w[0].1 && w[1].1 <= w[2].1 && w[1].1 > 0.0;
        if !(top || bottom) {
            continue;
        }
        let s = if top { 1.0 } else { -1.0 };
        let (mut a, mut c) = (w[0].0, w[2].0);
        for _ in 0..60 {
            let (m1, m2) = (a + 0.382 * (c - a), a + 0.618 * (c - a));
            let (f1, f2) = (f(m1), f(m2));
            if s * f1 > 0.0 || s * f2 > 0.0 {
                extra.push(if s * f1 > 0.0 { (m1, f1) } else { (m2, f2) });
                break;
            }
            if s * f1 > s * f2 {
                c = m2;
            } else {
                a = m1;
            }
        }
    }
    g.extend(extra);
    g.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut roots = Vec::new();
    for w in g.windows(2) {
        if w[0].1 <= 0.0 && w[1].1 > 0.0 {
            let (mut a, mut c) = (w[0].0, w[1].0);
            for _ in 0..70 {
                let m = 0.5 * (a + c);
                if f(m) <= 0.0 { a = m } else { c = m }
            }
            roots.push(0.5 * (a + c));
        }
    }
    roots
}

/// The largest and the smallest root against the scan, `n` random states of the mixtures.
fn roots_against_scan(seed: u64, n: usize) {
    let mut rng = Rng(seed);
    let all: Vec<_> = LISTS.iter().map(|l| (model(l), Reference::new(l))).collect();
    let (mut three, mut bad, mut worst) = (0, Vec::new(), 0.0f64);
    for k in 0..n {
        let l = k % LISTS.len();
        let (m, r) = &all[l];
        let (t, x) = (rng.within(230.0, 650.0), rng.x(LISTS[l].len()));
        let p = if k % 3 == 0 {
            rng.log(1e2, 1e5)
        } else {
            rng.log(1e5, 1e8)
        };
        let at = r.at(t);
        let b = m.covolume(&x);
        // Wider than the bounds of the model, and not taken from it.
        let (lo, hi) = (
            0.5 * b * p / (R * t),
            40.0 + 2.0 * b * p / (R * t) + 20.0 * r.a(0, t) / (r.b[0] * R * t),
        );
        let s = scan(r, &at, p, &x, lo, hi);
        let v = m.eval(t, p, &x, RootChoice::Vapour).unwrap();
        let q = m.eval(t, p, &x, RootChoice::Liquid).unwrap();
        let found = |e: &fs_thermo::PhaseEval| b / (e.v - b);
        let (qv, ql) = (found(&v), found(&q));
        let expect = if s.len() > 1 { 3 } else { 1 };
        if expect == 3 {
            three += 1;
        }
        let e = if s.is_empty() {
            f64::INFINITY
        } else {
            ((qv / s[0] - 1.0).abs()).max((ql / s[s.len() - 1] - 1.0).abs())
        };
        if s.len() > 2 || v.n_roots != expect || q.n_roots != expect || e > 1e-6 {
            bad.push(format!(
                "{:?} T {t} P {p} x {x:?}: scan {s:?}, model {qv} {ql} ({})",
                LISTS[l], v.n_roots
            ));
        } else {
            worst = worst.max(e);
        }
    }
    println!(
        "{n} states, {three} with two phases' roots: {} differ, others within {worst:.1e}",
        bad.len()
    );
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn roots_1() {
    roots_against_scan(101, 2500);
}
#[test]
fn roots_2() {
    roots_against_scan(202, 2500);
}
#[test]
fn roots_3() {
    roots_against_scan(303, 2500);
}
#[test]
fn roots_4() {
    roots_against_scan(404, 2500);
}

/// The same state gives the same bits whatever was calculated before, and the order of the compounds changes nothing
/// beyond rounding.
#[test]
fn same_bits_and_order() {
    let names = ["Water", "Methanol", "Carbon dioxide", "Methane"];
    let back = ["Methane", "Carbon dioxide", "Methanol", "Water"];
    let (a, b) = (model(&names), model(&back));
    let mut rng = Rng(9);
    let states: Vec<_> = (0..300)
        .map(|_| (rng.within(250.0, 600.0), rng.log(1e3, 5e7), rng.x(4)))
        .collect();
    let run = |m: &CpaEos| -> Vec<_> {
        states
            .iter()
            .map(|(t, p, x)| m.eval_with_derivs(*t, *p, x, RootChoice::MinGibbs).unwrap())
            .collect()
    };
    let first = run(&a);
    let mut again: Vec<_> = states
        .iter()
        .rev()
        .map(|(t, p, x)| a.eval_with_derivs(*t, *p, x, RootChoice::MinGibbs).unwrap())
        .collect();
    again.reverse();
    assert!(first == again);
    let mut worst = 0.0f64;
    for ((t, p, x), (e, _)) in states.iter().zip(&first) {
        let y: Vec<f64> = x.iter().rev().copied().collect();
        let o = b.eval(*t, *p, &y, RootChoice::MinGibbs).unwrap();
        for i in 0..4 {
            worst = worst.max((o.ln_phi[3 - i] - e.ln_phi[i]).abs() / e.ln_phi[i].abs().max(1.0));
        }
    }
    println!("order of compounds: {worst:.1e} (1e-11)");
    assert!(worst < 1e-11);
}

/// What the model refuses to build or to guess.
#[test]
fn refusals() {
    let c = |n: &[&str]| n.iter().map(|q| compound(q)).collect::<Vec<_>>();
    let p = |rule| {
        vec![CpaPair {
            i: 0,
            j: 1,
            kij: [0.0; 3],
            rule,
        }]
    };
    let ww = c(&["Water", "TEG"]);
    assert!(CpaEos::new(&ww, &[]).is_err(), "no default cross rule");
    assert!(CpaEos::new(&ww, &p(CrossRule::Solvation { beta: 0.1 })).is_err());
    assert!(CpaEos::new(&ww, &p(CrossRule::None)).is_ok());
    assert!(CpaEos::new(&ww, &p(CrossRule::ElliottModified { e: -0.4 })).is_ok());
    assert!(CpaEos::new(&ww, &p(CrossRule::ElliottModified { e: 1.0 })).is_err());
    let wc = c(&["Water", "Carbon dioxide"]);
    assert!(CpaEos::new(&wc, &[]).is_err(), "no default solvation");
    assert!(CpaEos::new(&wc, &p(CrossRule::Cr1)).is_err());
    assert!(CpaEos::new(&c(&["Water", "Methane"]), &p(CrossRule::Cr1)).is_err());
    assert!(CpaEos::new(&c(&["Water", "Methane"]), &[]).is_ok());
    let m = model(&["Water", "TEG"]);
    for (t, p, x) in [
        (f64::NAN, 1e5, [0.5, 0.5]),
        (300.0, 0.0, [0.5, 0.5]),
        (300.0, 1e5, [0.5, 0.6]),
        (300.0, 1e5, [1.5, -0.5]),
    ] {
        assert!(m.eval(t, p, &x, RootChoice::MinGibbs).is_err());
    }
    assert!(m.eval(300.0, 1e5, &[1.0], RootChoice::MinGibbs).is_err());
    assert!(
        m.pressure(300.0, 1e-9, &[0.5, 0.5]).is_err(),
        "volume below the covolume"
    );
}
