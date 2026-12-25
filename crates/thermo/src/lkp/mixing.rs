//! The mixing rules of Plocker, Knapp and Prausnitz (1978), Eq. 9 to 14, with the derivatives of the pseudo-critical
//! constants by mole number (their A9 to A13 and the second ones) and by temperature.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::cubic::QuantumGas;
use fs_numerics::{DenseMatrix, consts::R, math};

/// Exponent of the critical volume in Eq. 9.
const ETA: f64 = 0.25;
/// Z_c = 0.2905 - 0.085 omega (Eq. 14).
const ZC: (f64, f64) = (0.2905, 0.085);

pub(super) fn critical_volume(tc: f64, pc: f64, omega: f64) -> f64 {
    (ZC.0 - ZC.1 * omega) * R * tc / pc
}

/// v_cjk and v_cjk^eta T_cjk of every pair, with their first and second derivatives by ln T. The derivatives are zero but
/// for the effective constants of hydrogen and helium.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Pairs {
    v: DenseMatrix,
    s: DenseMatrix,
    /// (v', s', v'', s''), `None` without a quantum gas.
    by_t: Option<Box<[DenseMatrix; 4]>>,
}

/// One compound at one temperature: ln Tc and Vc^(1/3), each with two derivatives by ln T.
#[derive(Debug, Clone, Copy)]
struct Pure {
    ln_tc: [f64; 3],
    c: [f64; 3],
}

/// ln(1 / (1 + k / (m T))) by ln T: its first and second derivative.
fn effective_slopes(k: f64, mt: f64) -> (f64, f64) {
    let u = k / mt;
    (u / (1.0 + u), -u / ((1.0 + u) * (1.0 + u)))
}

fn pure(t: f64, (tc, pc, omega): (f64, f64, f64), q: Option<QuantumGas>) -> Pure {
    let Some(q) = q else {
        return Pure {
            ln_tc: [math::ln(tc), 0.0, 0.0],
            c: [math::cbrt(critical_volume(tc, pc, omega)), 0.0, 0.0],
        };
    };
    let (tc, pc) = q.effective(t);
    let mt = q.molar_mass * t;
    let ((t1, t2), (p1, p2)) = (effective_slopes(21.8, mt), effective_slopes(44.2, mt));
    let c = math::cbrt(critical_volume(tc, pc, omega));
    // c = Vc^(1/3), ln Vc = const + ln Tc - ln Pc.
    let (l1, l2) = ((t1 - p1) / 3.0, (t2 - p2) / 3.0);
    Pure {
        ln_tc: [math::ln(tc), t1, t2],
        c: [c, c * l1, c * (l2 + l1 * l1)],
    }
}

impl Pairs {
    /// At temperature `t`, which matters only with a quantum gas. `consts`: Tc, Pc, omega; `k`: K_jk, 1 on the diagonal.
    pub fn new(t: f64, consts: &[(f64, f64, f64)], quantum: &[Option<QuantumGas>], k: &DenseMatrix) -> Self {
        let n = consts.len();
        let pures: Vec<Pure> = consts.iter().zip(quantum).map(|(c, q)| pure(t, *c, *q)).collect();
        let has_t = quantum.iter().any(Option::is_some);
        let zeros = || DenseMatrix::zeros(n);
        let (mut v, mut s) = (zeros(), zeros());
        let mut by_t = has_t.then(|| Box::new([zeros(), zeros(), zeros(), zeros()]));
        for i in 0..n {
            for j in 0..n {
                let (a, b) = (&pures[i], &pures[j]);
                let m = 0.5 * (a.c[0] + b.c[0]);
                let vij = m * m * m;
                let sij = k[(i, j)] * math::exp(0.5 * (a.ln_tc[0] + b.ln_tc[0])) * math::pow(vij, ETA);
                v[(i, j)] = vij;
                s[(i, j)] = sij;
                if let Some(d) = by_t.as_deref_mut() {
                    let (m1, m2) = (0.5 * (a.c[1] + b.c[1]) / m, 0.5 * (a.c[2] + b.c[2]) / m);
                    // Logarithmic slopes: v = m^3, s = v^eta Tc.
                    let (lv1, lv2) = (3.0 * m1, 3.0 * (m2 - m1 * m1));
                    let ls1 = ETA * lv1 + 0.5 * (a.ln_tc[1] + b.ln_tc[1]);
                    let ls2 = ETA * lv2 + 0.5 * (a.ln_tc[2] + b.ln_tc[2]);
                    d[0][(i, j)] = vij * lv1;
                    d[1][(i, j)] = sij * ls1;
                    d[2][(i, j)] = vij * (lv2 + lv1 * lv1);
                    d[3][(i, j)] = sij * (ls2 + ls1 * ls1);
                }
            }
        }
        Self { v, s, by_t }
    }
}

/// sum_k m_jk x_k for every j.
fn row_sums(m: &DenseMatrix, x: &[f64]) -> Vec<f64> {
    (0..x.len())
        .map(|i| x.iter().enumerate().map(|(j, xj)| m[(i, j)] * xj).sum())
        .collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// The pseudo-critical constants of one composition. `tau` = ln Tc, `pi` = ln Pc; `_n` are n d/dn_i, `_t` d/d ln T.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Mix {
    pub tc: f64,
    pub pc: f64,
    pub omega: f64,
    pub tau_n: Vec<f64>,
    pub pi_n: Vec<f64>,
    pub omega_n: Vec<f64>,
    pub tau_t: f64,
    pub pi_t: f64,
    vc: f64,
    s: f64,
    qv: Vec<f64>,
    qs: Vec<f64>,
}

/// The second derivatives of [`Mix`].
#[derive(Debug, Clone, PartialEq)]
pub(super) struct MixSecond {
    pub tau_tt: f64,
    pub pi_tt: f64,
    pub tau_nt: Vec<f64>,
    pub pi_nt: Vec<f64>,
    pub tau_nn: DenseMatrix,
    pub pi_nn: DenseMatrix,
    pub omega_nn: DenseMatrix,
}

impl Mix {
    pub fn new(pairs: &Pairs, omegas: &[f64], x: &[f64]) -> Self {
        let (qv, qs) = (row_sums(&pairs.v, x), row_sums(&pairs.s, x));
        let (vc, s) = (dot(x, &qv), dot(x, &qs));
        let omega = dot(x, omegas);
        let tc = s / math::pow(vc, ETA);
        let zc = ZC.0 - ZC.1 * omega;
        let omega_n: Vec<f64> = omegas.iter().map(|w| w - omega).collect();
        // Of a quadratic form over n^2: n d/dn_i (Q / n^2) = 2 (q_i - Q).
        let ln_v = |i: usize| 2.0 * (qv[i] / vc - 1.0);
        let tau_n: Vec<f64> = (0..x.len()).map(|i| 2.0 * (qs[i] / s - 1.0) - ETA * ln_v(i)).collect();
        let pi_n = (0..x.len())
            .map(|i| tau_n[i] - ln_v(i) - ZC.1 * omega_n[i] / zc)
            .collect();
        let (mut tau_t, mut pi_t) = (0.0, 0.0);
        if let Some(d) = pairs.by_t.as_deref() {
            let lv = dot(x, &row_sums(&d[0], x)) / vc;
            tau_t = dot(x, &row_sums(&d[1], x)) / s - ETA * lv;
            pi_t = tau_t - lv;
        }
        Self {
            tc,
            pc: zc * R * tc / vc,
            omega,
            tau_n,
            pi_n,
            omega_n,
            tau_t,
            pi_t,
            vc,
            s,
            qv,
            qs,
        }
    }

    pub fn second(&self, pairs: &Pairs, omegas: &[f64], x: &[f64]) -> MixSecond {
        let n = x.len();
        let zc = ZC.0 - ZC.1 * self.omega;
        let (mut tau_nn, mut pi_nn, mut omega_nn) =
            (DenseMatrix::zeros(n), DenseMatrix::zeros(n), DenseMatrix::zeros(n));
        // d2 ln(Q / n^2) / dn_i dn_j of a quadratic form at n = 1.
        let form = |m: &DenseMatrix, q: &[f64], total: f64, i: usize, j: usize| {
            2.0 * m[(i, j)] / total - 4.0 * (q[i] / total) * (q[j] / total) + 2.0
        };
        for i in 0..n {
            for j in 0..n {
                let lv = form(&pairs.v, &self.qv, self.vc, i, j);
                let tau = form(&pairs.s, &self.qs, self.s, i, j) - ETA * lv;
                let w = 2.0 * self.omega - omegas[i] - omegas[j];
                let g = ZC.1 / zc;
                tau_nn[(i, j)] = tau;
                pi_nn[(i, j)] = tau - lv - g * w - g * g * self.omega_n[i] * self.omega_n[j];
                omega_nn[(i, j)] = w;
            }
        }
        let mut o = MixSecond {
            tau_tt: 0.0,
            pi_tt: 0.0,
            tau_nt: vec![0.0; n],
            pi_nt: vec![0.0; n],
            tau_nn,
            pi_nn,
            omega_nn,
        };
        if let Some(d) = pairs.by_t.as_deref() {
            let (qv1, qs1) = (row_sums(&d[0], x), row_sums(&d[1], x));
            let (v1, s1) = (dot(x, &qv1) / self.vc, dot(x, &qs1) / self.s);
            let (v2, s2) = (
                dot(x, &row_sums(&d[2], x)) / self.vc - v1 * v1,
                dot(x, &row_sums(&d[3], x)) / self.s - s1 * s1,
            );
            o.tau_tt = s2 - ETA * v2;
            o.pi_tt = o.tau_tt - v2;
            for i in 0..n {
                let lv = 2.0 * (qv1[i] - self.qv[i] * v1) / self.vc;
                o.tau_nt[i] = 2.0 * (qs1[i] - self.qs[i] * s1) / self.s - ETA * lv;
                o.pi_nt[i] = o.tau_nt[i] - lv;
            }
        }
        o
    }
}
