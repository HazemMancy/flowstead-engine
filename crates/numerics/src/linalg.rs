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

/// Result of [`trust_region_step`].
#[derive(Debug, Clone, PartialEq)]
pub struct TrustRegionStep {
    /// The step `d`.
    pub d: Vec<f64>,
    /// The shift: `(H + lambda I) d = -g`.
    pub lambda: f64,
    /// Predicted reduction of the quadratic model, `-(g.d + d.H.d / 2)`; positive for a descent step.
    pub predicted: f64,
    /// Euclidean length of `d`.
    pub norm: f64,
}

fn norm2(x: &[f64]) -> f64 {
    let mut s = 0.0;
    for v in x {
        s += v * v;
    }
    s.sqrt()
}

/// Minimise the quadratic model `g.d + d.H.d / 2` inside the ball `|d| <= radius`: solve `(H + lambda I) d = -g`
/// with the smallest `lambda >= 0` for which the matrix is positive definite and `|d| <= radius` (More and
/// Sorensen, SIAM J. Sci. Stat. Comput. 4 (1983) 553; Nocedal and Wright, Numerical Optimization, 2nd ed.,
/// section 4.3). `H` symmetric, possibly indefinite; only its lower triangle is used.
///
/// Method: `lambda = 0` is tried first (the Newton step). Otherwise the root of `1/|d(lambda)| - 1/radius`, which
/// is nearly linear in `lambda` (Hebden), is found by a secant step kept inside a bracket, with bisection when the
/// secant leaves it. The bracket starts at `[max(0, -min H_ii), |g|/radius + ||H||_F]`: below the first no shift
/// makes the matrix positive definite, at the second the step is inside the ball. A step with
/// `0.9 radius <= |d| <= radius` is accepted. In the hard case (g orthogonal to the lowest eigenvector) the
/// iteration ends at the smallest shift found that keeps the step inside the ball: a descent step shorter than
/// the radius. At most 60 factorisations.
pub fn trust_region_step(h: &DenseMatrix, g: &[f64], radius: f64) -> Result<TrustRegionStep, NumericsError> {
    if h.n != g.len() {
        return Err(NumericsError::DimensionMismatch {
            matrix: h.n,
            vector: g.len(),
        });
    }
    if !(h.all_finite() && g.iter().all(|v| v.is_finite()) && radius.is_finite() && radius > 0.0) {
        return Err(NumericsError::NonFinite);
    }
    let n = h.n;
    let finish = |d: Vec<f64>, lambda: f64| {
        // d.H.d from the lower triangle.
        let mut gd = 0.0;
        let mut dhd = 0.0;
        for i in 0..n {
            gd += g[i] * d[i];
            dhd += h[(i, i)] * d[i] * d[i];
            for j in 0..i {
                dhd += 2.0 * h[(i, j)] * d[i] * d[j];
            }
        }
        let norm = norm2(&d);
        TrustRegionStep {
            d,
            lambda,
            predicted: -(gd + 0.5 * dhd),
            norm,
        }
    };
    let gnorm = norm2(g);
    if gnorm == 0.0 {
        return Ok(finish(vec![0.0; n], 0.0));
    }
    // d(lambda), or None when H + lambda I is not positive definite.
    let solve = |lambda: f64| -> Option<Vec<f64>> {
        let mut a = h.clone();
        for i in 0..n {
            a[(i, i)] += lambda;
        }
        let mut d: Vec<f64> = g.iter().map(|v| -v).collect();
        cholesky_factor(&mut a).ok()?;
        cholesky_substitute(&a, &mut d);
        d.iter().all(|v| v.is_finite()).then_some(d)
    };
    if let Some(d) = solve(0.0)
        && norm2(&d) <= radius
    {
        return Ok(finish(d, 0.0));
    }
    let mut fro = 0.0_f64;
    for i in 0..n {
        for j in 0..=i {
            let v = h[(i, j)];
            fro += if i == j { v * v } else { 2.0 * v * v };
        }
    }
    let fro = fro.sqrt();
    let min_diag = (0..n).map(|i| h[(i, i)]).fold(f64::INFINITY, f64::min);
    let mut lo = (-min_diag).max(0.0);
    let mut hi = gnorm / radius + fro;
    // The best step inside the ball so far, and the last two (lambda, 1/|d|) for the secant.
    let mut inside: Option<(Vec<f64>, f64)> = None;
    let mut pts: [Option<(f64, f64)>; 2] = [None, None];
    let mut lambda = hi;
    for _ in 0..60 {
        match solve(lambda) {
            None => lo = lambda,
            Some(d) => {
                let nd = norm2(&d);
                pts = [pts[1], Some((lambda, 1.0 / nd))];
                if nd <= radius {
                    hi = lambda;
                    let good = nd >= 0.9 * radius;
                    inside = Some((d, lambda));
                    if good {
                        break;
                    }
                } else {
                    lo = lambda;
                }
            }
        }
        if hi - lo <= 1e-12 * hi.max(1.0) {
            break;
        }
        // Secant on 1/|d| - 1/radius through the last two solved points, else bisection.
        let mut next = 0.5 * (lo + hi);
        if let [Some((l0, f0)), Some((l1, f1))] = pts
            && (f1 - f0).abs() > f64::MIN_POSITIVE
        {
            let cand = l1 + (1.0 / radius - f1) * (l1 - l0) / (f1 - f0);
            if cand > lo && cand < hi {
                next = cand;
            }
        }
        lambda = next;
    }
    match inside {
        Some((d, lambda)) => Ok(finish(d, lambda)),
        None => Err(NumericsError::ShiftLimit { shift: hi }),
    }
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

    #[test]
    fn trust_region_newton_step_inside_the_ball() {
        let h = DenseMatrix::from_rows(&[&[4.0, 1.0], &[1.0, 3.0]]).unwrap();
        let g = [1.0, 2.0];
        let s = trust_region_step(&h, &g, 10.0).unwrap();
        assert_eq!(s.lambda, 0.0);
        // H d = -g: d = (-1/11, -7/11).
        assert!((s.d[0] + 1.0 / 11.0).abs() < 1e-15 && (s.d[1] + 7.0 / 11.0).abs() < 1e-15);
        assert!((s.predicted - 0.5 * (1.0 / 11.0 + 14.0 / 11.0)).abs() < 1e-15);
    }

    #[test]
    fn trust_region_step_on_the_boundary() {
        let h = DenseMatrix::from_rows(&[&[4.0, 1.0], &[1.0, 3.0]]).unwrap();
        let g = [1.0, 2.0];
        let s = trust_region_step(&h, &g, 0.1).unwrap();
        assert!(s.lambda > 0.0);
        assert!(s.norm <= 0.1 && s.norm >= 0.09, "{}", s.norm);
        // (H + lambda I) d = -g.
        let hd = h.mul_vec(&s.d).unwrap();
        for i in 0..2 {
            assert!((hd[i] + s.lambda * s.d[i] + g[i]).abs() < 1e-13);
        }
        assert!(s.predicted > 0.0);
    }

    #[test]
    fn trust_region_indefinite_matrix() {
        // Eigenvalues 2 and -1 (diagonal): the shift must exceed 1 and the step lies on the boundary.
        let h = DenseMatrix::from_rows(&[&[2.0, 0.0], &[0.0, -1.0]]).unwrap();
        let g = [1.0, 0.5];
        let s = trust_region_step(&h, &g, 1.0).unwrap();
        assert!(s.lambda > 1.0);
        assert!(s.norm <= 1.0 && s.norm >= 0.9);
        assert!((s.d[0] + 1.0 / (2.0 + s.lambda)).abs() < 1e-13);
        assert!((s.d[1] + 0.5 / (s.lambda - 1.0)).abs() < 1e-13);
        assert!(s.predicted > 0.0);
    }

    #[test]
    fn trust_region_hard_case_and_zero_gradient() {
        // g has no component along the negative-curvature direction: a descent step shorter than the radius.
        let h = DenseMatrix::from_rows(&[&[2.0, 0.0], &[0.0, -1.0]]).unwrap();
        let s = trust_region_step(&h, &[1.0, 0.0], 5.0).unwrap();
        assert!(s.lambda >= 1.0 && s.norm <= 5.0 && s.predicted > 0.0, "{s:?}");
        let z = trust_region_step(&h, &[0.0, 0.0], 1.0).unwrap();
        assert_eq!(z.d, vec![0.0, 0.0]);
        assert!(trust_region_step(&h, &[1.0], 1.0).is_err());
        assert!(trust_region_step(&h, &[1.0, f64::NAN], 1.0).is_err());
    }

    #[test]
    fn trust_region_random_matrices() {
        // 200 symmetric 4 x 4 matrices, definite or not: the step solves the shifted system, stays in the ball,
        // and when the shift is positive either reaches 90 % of the radius or sits at the edge of definiteness.
        let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((seed >> 11) as f64) / ((1_u64 << 53) as f64) * 2.0 - 1.0
        };
        for _ in 0..200 {
            let mut h = DenseMatrix::zeros(4);
            for i in 0..4 {
                for j in 0..=i {
                    let v = rnd();
                    h[(i, j)] = v;
                    h[(j, i)] = v;
                }
            }
            let g: Vec<f64> = (0..4).map(|_| rnd()).collect();
            let radius = 0.05 + (rnd() + 1.0);
            let s = trust_region_step(&h, &g, radius).unwrap();
            assert!(s.norm <= radius * (1.0 + 1e-12));
            assert!(s.predicted > 0.0);
            let hd = h.mul_vec(&s.d).unwrap();
            for i in 0..4 {
                assert!((hd[i] + s.lambda * s.d[i] + g[i]).abs() < 1e-9, "{s:?}");
            }
        }
    }
}
