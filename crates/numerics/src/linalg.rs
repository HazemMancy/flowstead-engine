//! Small dense linear algebra (systems of size components + 2). Deterministic: fixed loop order, no threads.

use crate::error::NumericsError;
use core::ops::{Index, IndexMut};

/// Square matrix, row-major.
#[derive(Debug, Clone, PartialEq)]
pub struct DenseMatrix {
    n: usize,
    a: Vec<f64>,
}

impl DenseMatrix {
    /// n x n zero matrix.
    pub fn zeros(n: usize) -> Self {
        Self { n, a: vec![0.0; n * n] }
    }

    /// n x n identity.
    pub fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n);
        for i in 0..n {
            m[(i, i)] = 1.0;
        }
        m
    }

    /// From rows; `None` if the rows are not all of length `rows.len()`.
    pub fn from_rows(rows: &[&[f64]]) -> Option<Self> {
        let n = rows.len();
        if rows.iter().any(|r| r.len() != n) {
            return None;
        }
        Some(Self {
            n,
            a: rows.iter().flat_map(|r| r.iter().copied()).collect(),
        })
    }

    /// Size.
    pub fn n(&self) -> usize {
        self.n
    }

    /// y = A x. `None` on a size mismatch.
    pub fn mul_vec(&self, x: &[f64]) -> Option<Vec<f64>> {
        if x.len() != self.n {
            return None;
        }
        Some(
            (0..self.n)
                .map(|i| (0..self.n).map(|j| self[(i, j)] * x[j]).sum())
                .collect(),
        )
    }

    fn all_finite(&self) -> bool {
        self.a.iter().all(|v| v.is_finite())
    }
}

impl Index<(usize, usize)> for DenseMatrix {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        &self.a[i * self.n + j]
    }
}

impl IndexMut<(usize, usize)> for DenseMatrix {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        &mut self.a[i * self.n + j]
    }
}

fn check(a: &DenseMatrix, b: &[f64]) -> Result<(), NumericsError> {
    if a.n != b.len() {
        return Err(NumericsError::DimensionMismatch {
            matrix: a.n,
            vector: b.len(),
        });
    }
    if !a.all_finite() || !b.iter().all(|v| v.is_finite()) {
        return Err(NumericsError::NonFinite);
    }
    Ok(())
}

/// Solve `A x = b` by LU decomposition with partial pivoting (Golub and Van Loan, Matrix Computations,
/// 4th ed., Algorithm 3.4.1). `a` is overwritten by its factors, `b` by the solution.
/// A pivot whose magnitude is below `n * eps * max|A|` counts as zero: `Singular`.
pub fn lu_solve(a: &mut DenseMatrix, b: &mut [f64]) -> Result<(), NumericsError> {
    check(a, b)?;
    let n = a.n;
    let amax = a.a.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let tiny = (n.max(1) as f64) * f64::EPSILON * amax;
    if amax == 0.0 && n > 0 {
        return Err(NumericsError::Singular { column: 0 });
    }
    for k in 0..n {
        // Pivot: largest magnitude in column k at or below the diagonal; first such row on ties.
        let mut p = k;
        let mut pv = a[(k, k)].abs();
        for i in (k + 1)..n {
            if a[(i, k)].abs() > pv {
                pv = a[(i, k)].abs();
                p = i;
            }
        }
        if !(pv > tiny) {
            return Err(NumericsError::Singular { column: k });
        }
        if p != k {
            for j in 0..n {
                a.a.swap(k * n + j, p * n + j);
            }
            b.swap(k, p);
        }
        let d = a[(k, k)];
        for i in (k + 1)..n {
            let l = a[(i, k)] / d;
            a[(i, k)] = l;
            for j in (k + 1)..n {
                let v = a[(k, j)];
                a[(i, j)] -= l * v;
            }
            b[i] -= l * b[k];
        }
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[(i, j)] * b[j];
        }
        b[i] = s / a[(i, i)];
    }
    Ok(())
}

/// In-place Cholesky factor (lower triangle of `a` becomes L, A = L L^T). Only the lower triangle of the input
/// is read. Fails at the first non-positive pivot.
fn cholesky_factor(a: &mut DenseMatrix) -> Result<(), NumericsError> {
    let n = a.n;
    for j in 0..n {
        let mut d = a[(j, j)];
        for k in 0..j {
            d -= a[(j, k)] * a[(j, k)];
        }
        if !(d > 0.0) {
            return Err(NumericsError::NotPositiveDefinite { column: j });
        }
        let l = d.sqrt();
        a[(j, j)] = l;
        for i in (j + 1)..n {
            let mut s = a[(i, j)];
            for k in 0..j {
                s -= a[(i, k)] * a[(j, k)];
            }
            a[(i, j)] = s / l;
        }
    }
    Ok(())
}

fn cholesky_substitute(l: &DenseMatrix, b: &mut [f64]) {
    let n = l.n;
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[(i, k)] * b[k];
        }
        b[i] = s / l[(i, i)];
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in (i + 1)..n {
            s -= l[(k, i)] * b[k];
        }
        b[i] = s / l[(i, i)];
    }
}

/// Solve `A x = b` for symmetric positive definite `A` (only its lower triangle is used). `a` is overwritten by
/// the factor, `b` by the solution. Fails with `NotPositiveDefinite` if `A` is not SPD.
pub fn cholesky_solve(a: &mut DenseMatrix, b: &mut [f64]) -> Result<(), NumericsError> {
    check(a, b)?;
    cholesky_factor(a)?;
    cholesky_substitute(a, b);
    Ok(())
}

/// Solve `(A + tau I) x = b` with the smallest `tau >= 0` of the sequence below that makes the matrix positive
/// definite; returns `tau`. Method: Cholesky with added multiple of the identity (Nocedal and Wright, Numerical
/// Optimization, 2nd ed., Algorithm 3.3), with `beta = 1e-3 ||A||_F`, `tau_0 = 0` if every diagonal element is
/// positive else `-min(a_ii) + beta`, then `tau <- max(2 tau, beta)`. At most 60 attempts. Only the lower triangle
/// of `A` is used; `a` is overwritten by the factor of `A + tau I`, `b` by the solution. (DECISIONS D32.)
pub fn modified_cholesky_solve(a: &mut DenseMatrix, b: &mut [f64]) -> Result<f64, NumericsError> {
    check(a, b)?;
    let n = a.n;
    let original = a.clone();
    let mut fro = 0.0_f64;
    for i in 0..n {
        for j in 0..=i {
            let v = original[(i, j)];
            fro += if i == j { v * v } else { 2.0 * v * v };
        }
    }
    let beta = 1e-3 * fro.sqrt().max(f64::MIN_POSITIVE);
    let min_diag = (0..n).map(|i| original[(i, i)]).fold(f64::INFINITY, f64::min);
    let mut tau = if min_diag > 0.0 { 0.0 } else { beta - min_diag };
    for _ in 0..60 {
        *a = original.clone();
        for i in 0..n {
            a[(i, i)] += tau;
        }
        if cholesky_factor(a).is_ok() {
            cholesky_substitute(a, b);
            return Ok(tau);
        }
        tau = (2.0 * tau).max(beta);
    }
    Err(NumericsError::ShiftLimit { shift: tau })
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare exact and pinned values on purpose")]
mod tests {
    use super::*;

    fn residual(a: &DenseMatrix, x: &[f64], b: &[f64]) -> f64 {
        let ax = a.mul_vec(x).unwrap();
        ax.iter().zip(b).map(|(u, v)| (u - v).abs()).fold(0.0, f64::max)
    }

    #[test]
    fn lu_needs_pivoting() {
        // Zero in the (0,0) position: fails without pivoting.
        let a0 = DenseMatrix::from_rows(&[&[0.0, 2.0, 1.0], &[1.0, 1.0, 1.0], &[2.0, 1.0, 3.0]]).unwrap();
        let b0 = [3.0, 3.0, 6.0];
        let (mut a, mut b) = (a0.clone(), b0);
        lu_solve(&mut a, &mut b).unwrap();
        assert!(residual(&a0, &b, &b0) < 1e-14);
        for (x, e) in b.iter().zip([1.0, 1.0, 1.0]) {
            assert!((x - e).abs() < 1e-14);
        }
    }

    #[test]
    fn lu_singular() {
        let mut a = DenseMatrix::from_rows(&[&[1.0, 2.0], &[2.0, 4.0]]).unwrap();
        let mut b = [1.0, 2.0];
        assert!(matches!(lu_solve(&mut a, &mut b), Err(NumericsError::Singular { .. })));
    }

    #[test]
    fn lu_hilbert_6() {
        // Ill-conditioned (cond ~ 1.5e7): the residual must still be small.
        let n = 6;
        let mut a0 = DenseMatrix::zeros(n);
        for i in 0..n {
            for j in 0..n {
                a0[(i, j)] = 1.0 / ((i + j + 1) as f64);
            }
        }
        let xe = vec![1.0; n];
        let b0 = a0.mul_vec(&xe).unwrap();
        let (mut a, mut b) = (a0.clone(), b0.clone());
        lu_solve(&mut a, &mut b).unwrap();
        assert!(residual(&a0, &b, &b0) < 1e-14);
        assert!(b.iter().all(|x| (x - 1.0).abs() < 1e-8));
    }

    #[test]
    fn cholesky_spd_and_not() {
        let a0 = DenseMatrix::from_rows(&[&[4.0, 2.0, 0.4], &[2.0, 5.0, 1.0], &[0.4, 1.0, 3.0]]).unwrap();
        let b0 = [1.0, 2.0, 3.0];
        let (mut a, mut b) = (a0.clone(), b0);
        cholesky_solve(&mut a, &mut b).unwrap();
        assert!(residual(&a0, &b, &b0) < 1e-14);
        let mut c = DenseMatrix::from_rows(&[&[1.0, 2.0], &[2.0, 1.0]]).unwrap();
        let mut d = [1.0, 1.0];
        assert!(matches!(
            cholesky_solve(&mut c, &mut d),
            Err(NumericsError::NotPositiveDefinite { column: 1 })
        ));
    }

    #[test]
    fn modified_cholesky() {
        // SPD: no shift, same answer as Cholesky.
        let a0 = DenseMatrix::from_rows(&[&[4.0, 2.0], &[2.0, 5.0]]).unwrap();
        let (mut a, mut b) = (a0.clone(), [1.0, 2.0]);
        assert_eq!(modified_cholesky_solve(&mut a, &mut b).unwrap(), 0.0);
        assert!(residual(&a0, &b, &[1.0, 2.0]) < 1e-14);
        // Indefinite (eigenvalues 3, -1): needs tau > 1; the returned x solves the shifted system.
        let a1 = DenseMatrix::from_rows(&[&[1.0, 2.0], &[2.0, 1.0]]).unwrap();
        let (mut a, mut b) = (a1.clone(), [1.0, 0.0]);
        let tau = modified_cholesky_solve(&mut a, &mut b).unwrap();
        assert!(tau > 1.0);
        let mut shifted = a1.clone();
        shifted[(0, 0)] += tau;
        shifted[(1, 1)] += tau;
        assert!(residual(&shifted, &b, &[1.0, 0.0]) < 1e-13);
        // Deterministic: same input, same tau to the bit.
        let (mut a2, mut b2) = (a1.clone(), [1.0, 0.0]);
        assert_eq!(
            modified_cholesky_solve(&mut a2, &mut b2).unwrap().to_bits(),
            tau.to_bits()
        );
    }

    #[test]
    fn bad_input() {
        let mut a = DenseMatrix::zeros(2);
        let mut b = [1.0, 2.0, 3.0];
        assert!(matches!(
            lu_solve(&mut a, &mut b),
            Err(NumericsError::DimensionMismatch { .. })
        ));
        let mut a = DenseMatrix::identity(2);
        a[(0, 1)] = f64::NAN;
        let mut b = [1.0, 2.0];
        assert_eq!(lu_solve(&mut a, &mut b), Err(NumericsError::NonFinite));
        assert!(DenseMatrix::from_rows(&[&[1.0, 2.0], &[3.0]]).is_none());
    }
}
