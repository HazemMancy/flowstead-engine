//! The reducing functions, Eq. 16 and 17 of Kunz and Wagner (2012), with mole numbers (D184).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Y(n) = sum_i n_i^2 y_i + sum_(i<j) 2 beta gamma y_ij n_i n_j (n_i + n_j) / (beta^2 n_i + n_j) is n^2 / rho_r for the
//! volumes and n^2 T_r for the temperatures: homogeneous of degree 2, so mole numbers need no x that sums to one.

/// One pair of a [`Quadratic`]; `b2` is beta^2 for the pair in the order (i, j).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Pair {
    pub i: usize,
    pub j: usize,
    pub c: f64,
    pub b2: f64,
}

/// n_i n_j (n_i + n_j) / (b n_i + n_j): value, derivatives by n_i and n_j, then second ones (ii, ij, jj). Written without
/// differences: with s = n_i + n_j the shares p and q alone decide. Two absent compounds have no limit for the second
/// derivatives (it depends on the way to zero); equal shares are taken.
fn pair(ni: f64, nj: f64, b: f64) -> ([f64; 3], [f64; 3]) {
    let s = ni + nj;
    let (p, q) = if s > 0.0 { (ni / s, nj / s) } else { (0.5, 0.5) };
    let d = b * p + q;
    let (d2, d3) = (d * d, d * d * d);
    let (pp, qq, pq) = (p * p, q * q, p * q);
    (
        [
            s * s * pq / d,
            s * q * (b * pp + 2.0 * pq + qq) / d2,
            s * p * (b * pp + 2.0 * b * pq + qq) / d2,
        ],
        [
            2.0 * (1.0 - b) * qq * q / d3,
            (b * b * pp * p + 3.0 * b * pq * (p + q) + qq * q) / d3,
            2.0 * b * (b - 1.0) * pp * p / d3,
        ],
    )
}

/// Y(n) for one property.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Quadratic {
    pub pure: Vec<f64>,
    pub pairs: Vec<Pair>,
}

impl Quadratic {
    /// Y and dY/dn_i.
    pub fn first(&self, n: &[f64]) -> (f64, Vec<f64>) {
        let mut y = 0.0;
        let mut d = Vec::with_capacity(n.len());
        for (ni, a) in n.iter().zip(&self.pure) {
            y += ni * ni * a;
            d.push(2.0 * ni * a);
        }
        for k in &self.pairs {
            let (ni, nj) = (n[k.i], n[k.j]);
            if (k.b2 - 1.0).abs() < f64::EPSILON {
                y += k.c * ni * nj;
                d[k.i] += k.c * nj;
                d[k.j] += k.c * ni;
            } else {
                let (f, _) = pair(ni, nj, k.b2);
                y += k.c * f[0];
                d[k.i] += k.c * f[1];
                d[k.j] += k.c * f[2];
            }
        }
        (y, d)
    }

    /// d2Y/dn_i dn_j, by rows.
    pub fn second(&self, n: &[f64]) -> Vec<f64> {
        let m = n.len();
        let mut h = vec![0.0; m * m];
        for (i, a) in self.pure.iter().enumerate() {
            h[i * m + i] = 2.0 * a;
        }
        for k in &self.pairs {
            let (_, [ii, ij, jj]) = pair(n[k.i], n[k.j], k.b2);
            h[k.i * m + k.i] += k.c * ii;
            h[k.j * m + k.j] += k.c * jj;
            h[k.i * m + k.j] += k.c * ij;
            h[k.j * m + k.i] += k.c * ij;
        }
        h
    }
}
