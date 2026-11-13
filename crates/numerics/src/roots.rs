//! One-dimensional root finders. Both are deterministic for a given input: no randomness, iteration counts are
//! limits, never time.

use core::fmt;

/// Convergence tolerances. A root is accepted when the bracket (or step) is below `x_abs + x_rel |x|`, or when
/// `|f(x)| <= f_abs`. Set `f_abs = 0` to rely on `x` only.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RootTol {
    pub x_abs: f64,
    pub x_rel: f64,
    pub f_abs: f64,
}

impl RootTol {
    /// Tolerance on x only, relative, with an absolute floor.
    pub fn x(x_rel: f64, x_abs: f64) -> Self {
        Self {
            x_abs,
            x_rel,
            f_abs: 0.0,
        }
    }

    fn x_tol(&self, x: f64) -> f64 {
        self.x_abs + self.x_rel * x.abs()
    }
}

/// A converged root.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Root {
    pub x: f64,
    pub f: f64,
    pub iterations: u32,
}

/// Why a root finder stopped without a root.
#[derive(Debug, Clone, PartialEq)]
pub enum RootError<E> {
    /// `f(a)` and `f(b)` have the same sign (or one is not finite).
    NotBracketed { a: f64, fa: f64, b: f64, fb: f64 },
    /// Iteration limit reached; `best` is the best point found, not an answer.
    MaxIterations { best: Root },
    /// Invalid arguments (non-finite bounds, `lo >= hi`, negative tolerances).
    InvalidInput,
    /// The function returned an error or a non-finite value at `x`.
    Function { x: f64, error: Option<E> },
}

impl<E: fmt::Display> fmt::Display for RootError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotBracketed { a, fa, b, fb } => {
                write!(
                    f,
                    "no sign change between x = {a:e} (f = {fa:e}) and x = {b:e} (f = {fb:e})"
                )
            }
            Self::MaxIterations { best } => write!(
                f,
                "no convergence in {} iterations (best x = {:e}, f = {:e})",
                best.iterations, best.x, best.f
            ),
            Self::InvalidInput => write!(f, "invalid bracket or tolerance"),
            Self::Function { x, error: Some(e) } => write!(f, "function failed at x = {x:e}: {e}"),
            Self::Function { x, error: None } => write!(f, "function not finite at x = {x:e}"),
        }
    }
}

fn call<F, E>(f: &mut F, x: f64) -> Result<f64, RootError<E>>
where
    F: FnMut(f64) -> Result<f64, E>,
{
    match f(x) {
        Ok(v) if v.is_finite() => Ok(v),
        Ok(_) => Err(RootError::Function { x, error: None }),
        Err(e) => Err(RootError::Function { x, error: Some(e) }),
    }
}

fn valid(a: f64, b: f64, tol: &RootTol) -> bool {
    a.is_finite() && b.is_finite() && tol.x_abs >= 0.0 && tol.x_rel >= 0.0 && tol.f_abs >= 0.0
}

/// Brent's method: inverse quadratic interpolation and secant steps, with bisection whenever interpolation is
/// not making the bracket shrink fast enough (R. P. Brent, Algorithms for Minimization without Derivatives,
/// Prentice-Hall 1973, chapter 4, procedure `zero`). Requires `f(a)` and `f(b)` of opposite signs (or one zero).
pub fn brent<F, E>(mut f: F, a: f64, b: f64, tol: RootTol, max_iter: u32) -> Result<Root, RootError<E>>
where
    F: FnMut(f64) -> Result<f64, E>,
{
    #[allow(clippy::float_cmp, reason = "an empty bracket is exactly a == b")]
    let empty = a == b;
    if !valid(a, b, &tol) || empty {
        return Err(RootError::InvalidInput);
    }
    let (mut a, mut b) = (a, b);
    let mut fa = call(&mut f, a)?;
    let mut fb = call(&mut f, b)?;
    if fa == 0.0 {
        return Ok(Root {
            x: a,
            f: fa,
            iterations: 0,
        });
    }
    if fb == 0.0 {
        return Ok(Root {
            x: b,
            f: fb,
            iterations: 0,
        });
    }
    if (fa > 0.0) == (fb > 0.0) {
        return Err(RootError::NotBracketed { a, fa, b, fb });
    }
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    for it in 1..=max_iter {
        if (fb > 0.0) == (fc > 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol.x_tol(b);
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol1 || fb == 0.0 || fb.abs() <= tol.f_abs {
            return Ok(Root {
                x: b,
                f: fb,
                iterations: it,
            });
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q);
            #[allow(
                clippy::float_cmp,
                reason = "Brent's test: a and c are the same stored point, not close values"
            )]
            let same = a == c;
            if same {
                // Secant.
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                // Inverse quadratic interpolation.
                let qq = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * xm * q - (tol1 * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol1 { d } else { tol1.copysign(xm) };
        fb = call(&mut f, b)?;
    }
    Err(RootError::MaxIterations {
        best: Root {
            x: b,
            f: fb,
            iterations: max_iter,
        },
    })
}

/// Newton's method kept inside a bracket: `f` returns `(f(x), f'(x))`. `f(lo)` and `f(hi)` must have opposite
/// signs. Each iteration narrows the bracket with the sign of `f(x)`; the Newton step is taken if it stays
/// strictly inside the bracket, otherwise the bracket is bisected. Converges quadratically near a simple root and
/// never leaves `[lo, hi]`.
pub fn safeguarded_newton<F, E>(
    mut f: F,
    x0: f64,
    lo: f64,
    hi: f64,
    tol: RootTol,
    max_iter: u32,
) -> Result<Root, RootError<E>>
where
    F: FnMut(f64) -> Result<(f64, f64), E>,
{
    if !valid(lo, hi, &tol) || !(lo < hi) || !x0.is_finite() {
        return Err(RootError::InvalidInput);
    }
    let mut value = |x: f64| -> Result<(f64, f64), RootError<E>> {
        match f(x) {
            Ok((v, d)) if v.is_finite() => Ok((v, d)),
            Ok(_) => Err(RootError::Function { x, error: None }),
            Err(e) => Err(RootError::Function { x, error: Some(e) }),
        }
    };
    let (flo, _) = value(lo)?;
    if flo == 0.0 {
        return Ok(Root {
            x: lo,
            f: 0.0,
            iterations: 0,
        });
    }
    let (fhi, _) = value(hi)?;
    if fhi == 0.0 {
        return Ok(Root {
            x: hi,
            f: 0.0,
            iterations: 0,
        });
    }
    if (flo > 0.0) == (fhi > 0.0) {
        return Err(RootError::NotBracketed {
            a: lo,
            fa: flo,
            b: hi,
            fb: fhi,
        });
    }
    // Orient so that f(neg) < 0 < f(pos).
    let (mut neg, mut pos) = if flo < 0.0 { (lo, hi) } else { (hi, lo) };
    let mut x = x0.clamp(lo, hi);
    let mut best = Root {
        x,
        f: f64::INFINITY,
        iterations: 0,
    };
    for it in 1..=max_iter {
        let (fx, dfx) = value(x)?;
        if fx.abs() < best.f.abs() {
            best = Root {
                x,
                f: fx,
                iterations: it,
            };
        }
        if fx == 0.0 || fx.abs() <= tol.f_abs {
            return Ok(Root {
                x,
                f: fx,
                iterations: it,
            });
        }
        if fx < 0.0 {
            neg = x;
        } else {
            pos = x;
        }
        let (blo, bhi) = if neg < pos { (neg, pos) } else { (pos, neg) };
        let newton = x - fx / dfx;
        let xn = if dfx.is_finite() && dfx != 0.0 && newton > blo && newton < bhi {
            newton
        } else {
            0.5 * (blo + bhi)
        };
        let small_step = (xn - x).abs() <= tol.x_tol(xn);
        let small_bracket = (bhi - blo) <= tol.x_tol(xn);
        x = xn;
        if small_step || small_bracket {
            let (fx, _) = value(x)?;
            return Ok(Root {
                x,
                f: fx,
                iterations: it,
            });
        }
    }
    best.iterations = max_iter;
    Err(RootError::MaxIterations { best })
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare exact and pinned values on purpose")]
mod tests {
    use super::*;
    use crate::math;

    type Never = core::convert::Infallible;

    #[test]
    fn brent_cubic_and_transcendental() {
        let r = brent(
            |x| Ok::<_, Never>(x * x * x - 2.0 * x - 5.0),
            2.0,
            3.0,
            RootTol::x(1e-15, 0.0),
            100,
        )
        .unwrap();
        // Wallis's example: root 2.0945514815423265...
        assert!((r.x - 2.094_551_481_542_326_5).abs() < 1e-14, "{}", r.x);
        assert!(r.iterations < 15);
        let r = brent(
            |x| Ok::<_, Never>(math::cos(x) - x),
            0.0,
            1.0,
            RootTol::x(1e-15, 0.0),
            100,
        )
        .unwrap();
        assert!((r.x - 0.739_085_133_215_160_6).abs() < 1e-15);
    }

    #[test]
    fn brent_bracket_errors() {
        assert!(matches!(
            brent(|x| Ok::<_, Never>(x * x + 1.0), -1.0, 1.0, RootTol::x(1e-12, 0.0), 50),
            Err(RootError::NotBracketed { .. })
        ));
        assert!(matches!(
            brent(Ok::<f64, Never>, f64::NAN, 1.0, RootTol::x(1e-12, 0.0), 50),
            Err(RootError::InvalidInput)
        ));
        let r: Result<Root, RootError<&str>> = brent(
            |x| if x > 0.5 { Err("out of range") } else { Ok(x - 0.7) },
            0.0,
            1.0,
            RootTol::x(1e-12, 0.0),
            50,
        );
        assert!(matches!(
            r,
            Err(RootError::Function {
                error: Some("out of range"),
                ..
            })
        ));
    }

    #[test]
    fn brent_hard_functions() {
        // Steep, flat and discontinuous-derivative functions all converge within the limit.
        let tol = RootTol::x(1e-14, 1e-300);
        let r = brent(|x| Ok::<_, Never>(math::pow(x, 9.0) - 1e-9), 0.0, 1.0, tol, 200).unwrap();
        assert!((r.x - 0.1).abs() < 1e-12, "{}", r.x);
        let r = brent(
            |x: f64| Ok::<_, Never>(x.abs().sqrt().copysign(x - 1e-3)),
            -1.0,
            1.0,
            tol,
            200,
        )
        .unwrap();
        assert!(r.f.abs() < 1e-6);
        let r = brent(
            |x| Ok::<_, Never>(if x < 0.3 { -1.0 } else { 1.0 }),
            0.0,
            1.0,
            RootTol::x(0.0, 1e-12),
            200,
        )
        .unwrap();
        assert!((r.x - 0.3).abs() < 2e-12);
    }

    #[test]
    fn newton_stays_in_bracket() {
        // atan has Newton steps that diverge from x0 = 2; the safeguard must still converge.
        let r = safeguarded_newton(
            |x| Ok::<_, Never>((math::atan(x), 1.0 / (1.0 + x * x))),
            2.0,
            -3.0,
            5.0,
            RootTol::x(1e-15, 1e-300),
            100,
        )
        .unwrap();
        assert!(r.x.abs() < 1e-14, "{}", r.x);
        // Quadratic convergence on a simple root.
        let r = safeguarded_newton(
            |x| Ok::<_, Never>((x * x - 2.0, 2.0 * x)),
            1.0,
            0.0,
            2.0,
            RootTol::x(1e-15, 0.0),
            100,
        )
        .unwrap();
        assert!((r.x - core::f64::consts::SQRT_2).abs() < 1e-15);
        assert!(r.iterations <= 7, "{}", r.iterations);
    }

    #[test]
    fn newton_zero_derivative_and_errors() {
        // f' = 0 at the start: bisection takes over.
        let r = safeguarded_newton(
            |x| Ok::<_, Never>((x * x * x - 0.125, 3.0 * x * x)),
            0.0,
            -1.0,
            1.0,
            RootTol::x(1e-14, 1e-300),
            200,
        )
        .unwrap();
        assert!((r.x - 0.5).abs() < 1e-13);
        assert!(matches!(
            safeguarded_newton(
                |x| Ok::<_, Never>((x * x + 1.0, 2.0 * x)),
                0.0,
                -1.0,
                1.0,
                RootTol::x(1e-12, 0.0),
                50
            ),
            Err(RootError::NotBracketed { .. })
        ));
        assert!(matches!(
            safeguarded_newton(|x| Ok::<_, Never>((x, 1.0)), 0.0, 1.0, -1.0, RootTol::x(1e-12, 0.0), 50),
            Err(RootError::InvalidInput)
        ));
    }

    #[test]
    fn deterministic() {
        let run = || {
            brent(
                |x| Ok::<_, Never>(math::exp(x) - 3.0),
                0.0,
                2.0,
                RootTol::x(1e-15, 0.0),
                100,
            )
            .unwrap()
        };
        let (a, b) = (run(), run());
        assert_eq!(a.x.to_bits(), b.x.to_bits());
        assert_eq!(a.iterations, b.iterations);
    }
}
