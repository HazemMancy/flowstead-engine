//! The working distillation curve (M5A-DESIGN 3.3, D150 Q-A7, D151).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! - Inside the data: monotone piecewise-cubic Hermite interpolation (Fritsch and Carlson, SIAM J. Numer. Anal.
//!   17 (1980) 238-246) of T against percent. It passes through every given point and never overshoots. Not a fit.
//! - Ends: the Riazi distribution `(T - To)/To = [(A/B) ln(1/(1 - x))]^(1/B)` ([R05] Eq. 3.35, p. 108), fitted
//!   through its linear form `Y = C1 + C2 X`, `Y = ln[(T - To)/To]`, `X = ln ln[1/(1 - x)]`, `B = 1/C2`,
//!   `A = B exp(C1 B)` ([R05] Eq. 3.36, p. 109), To chosen to maximise R^2 (p. 109). It gives T at 0 % (= To) and,
//!   for a curve without its 100 % point, T at 99 % (Riazi p. 109: reliable up to x = 0.99; Q-A7: the end of an
//!   open-ended curve). This is a fit. V063 tested it out of sample and it failed (errors up to 58 K, degenerate
//!   fits on wide curves), so it is not the default (D151 Q-C11, amending D150 Q-A7): the working curve spans the
//!   given points, and the Eq. 3.35 ends (its own shape shifted to meet the outermost point, Q-C10) are an explicit
//!   option, graded estimated, refused when the fit degenerates.

use super::AssayError;
use fs_numerics::math;

/// Upper end of an open-ended curve, fraction distilled (D150 Q-A7; [R05] p. 109).
pub const OPEN_END_FRACTION: f64 = 0.99;
/// B fixed for an open-ended residue ([R05] p. 110).
pub const RESIDUE_B: f64 = 1.5;
/// Lower bound of the To search as a fraction of the first fitted temperature (D151 Q-B7).
pub const TO_SEARCH_LOW: f64 = 0.5;
/// Grid points of the coarse To scan before the golden-section refinement.
const TO_SCAN_POINTS: usize = 400;
/// Golden-section iterations (the bracket shrinks by 0.618 each; 120 reach the last bit of any K value).
const GOLDEN_ITERATIONS: usize = 120;
/// Percent grid of the tabulated working curve (M5A-DESIGN 3.3); sensitivity test `grid_step_sensitivity`.
pub const GRID_STEP_PCT: f64 = 0.1;

/// Parameters of [R05] Eq. 3.35 and the quality of the fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RiaziFit {
    /// Initial boiling point parameter, K.
    pub to: f64,
    pub a: f64,
    pub b: f64,
    /// R^2 of the linear form Eq. 3.36 (1 when B is fixed and the fit is exact).
    pub r2: f64,
    /// Points used.
    pub n: usize,
}

impl RiaziFit {
    /// T at fraction distilled `x` (0 <= x < 1), K. Eq. 3.35.
    pub fn temperature(&self, x: f64) -> f64 {
        if x <= 0.0 {
            return self.to;
        }
        let u = (self.a / self.b) * math::ln(1.0 / (1.0 - x));
        self.to * (1.0 + math::pow(u, 1.0 / self.b))
    }
}

/// Linear regression of Eq. 3.36 at a given To: (C1, C2, R^2). `fixed_b` fixes C2 = 1/B.
fn regress(pts: &[(f64, f64)], to: f64, fixed_b: Option<f64>) -> Option<(f64, f64, f64)> {
    let n = pts.len() as f64;
    let mut xs = Vec::with_capacity(pts.len());
    let mut ys = Vec::with_capacity(pts.len());
    for &(x, t) in pts {
        if !(t > to) {
            return None;
        }
        xs.push(math::ln(math::ln(1.0 / (1.0 - x))));
        ys.push(math::ln((t - to) / to));
    }
    let mx = fs_numerics::sum(&xs) / n;
    let my = fs_numerics::sum(&ys) / n;
    let dx: Vec<f64> = xs.iter().map(|x| x - mx).collect();
    let dy: Vec<f64> = ys.iter().map(|y| y - my).collect();
    let sxx = fs_numerics::sum(&dx.iter().map(|d| d * d).collect::<Vec<_>>());
    let syy = fs_numerics::sum(&dy.iter().map(|d| d * d).collect::<Vec<_>>());
    let sxy = fs_numerics::sum(&dx.iter().zip(&dy).map(|(a, b)| a * b).collect::<Vec<_>>());
    if let Some(b) = fixed_b {
        let c2 = 1.0 / b;
        let c1 = my - c2 * mx;
        let res: Vec<f64> = xs
            .iter()
            .zip(&ys)
            .map(|(x, y)| (y - c1 - c2 * x) * (y - c1 - c2 * x))
            .collect();
        let sse = fs_numerics::sum(&res);
        // Criterion with B fixed: least squares in Y, reported as 1 - SSE/Syy (0 when Syy = 0).
        let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 - sse };
        return Some((c1, c2, r2));
    }
    if !(sxx > 0.0) || !(syy > 0.0) {
        return None;
    }
    let c2 = sxy / sxx;
    let c1 = my - c2 * mx;
    Some((c1, c2, sxy * sxy / (sxx * syy)))
}

/// Eq. 3.35 at a given To: A and B from the regression.
fn fit_at(pts: &[(f64, f64)], to: f64, fixed_b: Option<f64>) -> Option<RiaziFit> {
    let (c1, c2, r2) = regress(pts, to, fixed_b)?;
    if !(c2 > 0.0) {
        return None;
    }
    let b = 1.0 / c2;
    let a = b * math::exp(c1 * b);
    (a.is_finite() && a > 0.0 && r2.is_finite()).then_some(RiaziFit {
        to,
        a,
        b,
        r2,
        n: pts.len(),
    })
}

/// Fits Eq. 3.35 at a given To (used by V062 to reproduce the book's regression at its printed To).
pub fn riazi_fit_at(points: &[(f64, f64)], to: f64, fixed_b: Option<f64>) -> Result<RiaziFit, AssayError> {
    let pts = fit_points(points, fixed_b)?;
    fit_at(&pts, to, fixed_b).ok_or(AssayError::EndFit {
        reason: "no regression at this To",
    })
}

/// The points Eq. 3.35 is fitted to: fraction strictly between 0 and 1 (Riazi p. 108: the measured IBP is not
/// used; at 100 % X is infinite).
fn fit_points(points: &[(f64, f64)], fixed_b: Option<f64>) -> Result<Vec<(f64, f64)>, AssayError> {
    let pts: Vec<(f64, f64)> = points
        .iter()
        .filter(|(p, _)| *p > 0.0 && *p < 100.0)
        .map(|&(p, t)| (p / 100.0, t))
        .collect();
    let need = if fixed_b.is_some() { 2 } else { 3 };
    if pts.len() < need {
        return Err(AssayError::TooFewPoints {
            what: "points strictly between 0 and 100 % for the end fit (Riazi Eq. 3.35)",
            need,
            got: pts.len(),
        });
    }
    Ok(pts)
}

/// Fits Eq. 3.35: To maximises R^2 of Eq. 3.36 on (TO_SEARCH_LOW T1, T1), coarse scan then golden section.
/// `fixed_b` = Some(1.5) for an open-ended residue. Deterministic.
pub fn riazi_fit(points: &[(f64, f64)], fixed_b: Option<f64>) -> Result<RiaziFit, AssayError> {
    let pts = fit_points(points, fixed_b)?;
    let t1 = pts[0].1;
    let lo = TO_SEARCH_LOW * t1;
    let score = |to: f64| fit_at(&pts, to, fixed_b).map_or(f64::NEG_INFINITY, |f| f.r2);
    // Coarse scan on the open interval (lo, t1).
    let h = (t1 - lo) / TO_SCAN_POINTS as f64;
    let mut best_i = 1;
    let mut best = f64::NEG_INFINITY;
    for i in 1..TO_SCAN_POINTS {
        let s = score(lo + h * i as f64);
        if s > best {
            best = s;
            best_i = i;
        }
    }
    if !best.is_finite() {
        return Err(AssayError::EndFit {
            reason: "no To below the first point gives a regression",
        });
    }
    if best_i == 1 {
        return Err(AssayError::EndFit {
            reason: "the given points do not follow the equation (the best To lies at the lower end of the search, 0.5 T of \
                     the first point), so it cannot give the ends. Give a 0 % and a 100 % point; or give a 0 % point, \
                     set the ends option to asGiven and give the residue's SG (what boils above the last point becomes \
                     one pseudo-component)",
        });
    }
    // Golden section on the bracket around the best grid point.
    let g = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut a, mut b) = (lo + h * (best_i - 1) as f64, lo + h * (best_i + 1) as f64);
    let mut c = b - g * (b - a);
    let mut d = a + g * (b - a);
    let (mut fc, mut fd) = (score(c), score(d));
    for _ in 0..GOLDEN_ITERATIONS {
        if fc >= fd {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            fc = score(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            fd = score(d);
        }
    }
    let to = if fc >= fd { c } else { d };
    fit_at(&pts, to, fixed_b).ok_or(AssayError::EndFit {
        reason: "the regression failed at the optimum To",
    })
}

/// Monotone piecewise-cubic Hermite interpolant (Fritsch-Carlson 1980).
#[derive(Debug, Clone, PartialEq)]
pub struct MonotoneCubic {
    x: Vec<f64>,
    y: Vec<f64>,
    m: Vec<f64>,
}

impl MonotoneCubic {
    /// `x` strictly rising, `y` strictly rising, at least 2 points.
    pub fn new(x: &[f64], y: &[f64]) -> Result<Self, AssayError> {
        let n = x.len();
        if n < 2 || y.len() != n {
            return Err(AssayError::TooFewPoints {
                what: "knots of the working curve",
                need: 2,
                got: n,
            });
        }
        let mut d = Vec::with_capacity(n - 1);
        for k in 0..n - 1 {
            let h = x[k + 1] - x[k];
            let dy = y[k + 1] - y[k];
            if !(h > 0.0) || !(dy > 0.0) {
                return Err(AssayError::NotRising {
                    index: k + 1,
                    percent: x[k + 1],
                    temperature: y[k + 1],
                });
            }
            d.push(dy / h);
        }
        // Step 1: three-point initial slopes (average of the secants), one-sided at the ends.
        let mut m = vec![0.0; n];
        m[0] = d[0];
        m[n - 1] = d[n - 2];
        for k in 1..n - 1 {
            m[k] = 0.5 * (d[k - 1] + d[k]);
        }
        // Step 2: limit to the monotonicity region alpha^2 + beta^2 <= 9 (Fritsch-Carlson Eq. 9 and section 4).
        for k in 0..n - 1 {
            let al = m[k] / d[k];
            let be = m[k + 1] / d[k];
            let s = al * al + be * be;
            if s > 9.0 {
                let tau = 3.0 / s.sqrt();
                m[k] = tau * al * d[k];
                m[k + 1] = tau * be * d[k];
            }
        }
        Ok(Self {
            x: x.to_vec(),
            y: y.to_vec(),
            m,
        })
    }

    pub fn x_min(&self) -> f64 {
        self.x[0]
    }

    pub fn x_max(&self) -> f64 {
        self.x[self.x.len() - 1]
    }

    /// Value at `x` inside [x_min, x_max]; `None` outside.
    pub fn eval(&self, x: f64) -> Option<f64> {
        if !(x >= self.x_min() && x <= self.x_max()) {
            return None;
        }
        let n = self.x.len();
        let mut k = 0;
        while k + 2 < n && x > self.x[k + 1] {
            k += 1;
        }
        let h = self.x[k + 1] - self.x[k];
        let t = (x - self.x[k]) / h;
        // At t = 0 and t = 1 the basis functions are exactly 0 and 1, so the knots are returned exactly.
        let t2 = t * t;
        let t3 = t2 * t;
        let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        let h10 = t3 - 2.0 * t2 + t;
        let h01 = -2.0 * t3 + 3.0 * t2;
        let h11 = t3 - t2;
        Some(h00 * self.y[k] + h10 * h * self.m[k] + h01 * self.y[k + 1] + h11 * h * self.m[k + 1])
    }
}

/// Whether the working curve is extended beyond the given points (D151 Q-C10, Q-C11).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Ends {
    /// Default: the curve spans the given points only. An assay without its 0 % or end point is refused for
    /// cutting (M5A-2), naming the missing end.
    #[default]
    AsGiven,
    /// On explicit request: Riazi Eq. 3.35 beyond the outermost given points, shifted by a constant to meet them
    /// (its own shape, continuous). Graded estimated; refused when the fit degenerates. V063 measured its
    /// out-of-sample error (see [`RIAZI_ENDS_WARNING`]).
    Riazi,
}

/// Warning attached to every curve whose ends were extrapolated by Eq. 3.35 (D151 Q-C11; the V063 numbers).
pub const RIAZI_ENDS_WARNING: &str = "the curve ends are extrapolated by Riazi Eq. 3.35 (requested option): out of \
     sample on short published curves (V063) the extrapolated end missed by up to 58 K (mean about 18 K); treat the \
     ends as estimates";

/// One extrapolated end: Eq. 3.35 plus `offset` (K) for percents beyond `from`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct ShiftedEnd {
    from: f64,
    offset: f64,
}

/// A distillation curve's working representation: T (K) against percent distilled on its basis.
#[derive(Debug, Clone, PartialEq)]
pub struct WorkingCurve {
    cubic: MonotoneCubic,
    /// The Eq. 3.35 fit used for the ends (`Ends::Riazi` only).
    pub end_fit: Option<RiaziFit>,
    /// True when the lower end (0 %) was extrapolated.
    pub start_extrapolated: bool,
    /// True when the upper end (99 %) was extrapolated.
    pub end_extrapolated: bool,
    low: Option<ShiftedEnd>,
    high: Option<ShiftedEnd>,
    start: f64,
    end: f64,
}

/// Which end of a curve is missing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MissingEnd {
    Start,
    End,
}

impl WorkingCurve {
    /// Builds the working curve from points (percent, K), strictly rising in both. `residue` fixes B = 1.5 in the
    /// Eq. 3.35 fit (used only with `Ends::Riazi`).
    pub fn build(points: &[(f64, f64)], ends: Ends, residue: bool) -> Result<Self, AssayError> {
        if points.len() < 3 {
            return Err(AssayError::TooFewPoints {
                what: "distillation points",
                need: 3,
                got: points.len(),
            });
        }
        let first = points[0];
        let last = points[points.len() - 1];
        let extend = ends == Ends::Riazi;
        let need_start = extend && first.0 > 0.0;
        let need_end = extend && last.0 < OPEN_END_FRACTION * 100.0;
        let end_fit = if need_start || need_end {
            Some(riazi_fit(points, residue.then_some(RESIDUE_B))?)
        } else {
            None
        };
        let (mut low, mut high) = (None, None);
        if let (true, Some(fit)) = (need_start, end_fit) {
            let offset = first.1 - fit.temperature(first.0 / 100.0);
            if !(fit.to + offset > 0.0) {
                return Err(AssayError::EndFit {
                    reason: "the shifted initial point is not above 0 K",
                });
            }
            low = Some(ShiftedEnd { from: first.0, offset });
        }
        if let (true, Some(fit)) = (need_end, end_fit) {
            high = Some(ShiftedEnd {
                from: last.0,
                offset: last.1 - fit.temperature(last.0 / 100.0),
            });
        }
        let x: Vec<f64> = points.iter().map(|p| p.0).collect();
        let y: Vec<f64> = points.iter().map(|p| p.1).collect();
        let cubic = MonotoneCubic::new(&x, &y)?;
        let start = if need_start { 0.0 } else { first.0 };
        let end = if need_end { OPEN_END_FRACTION * 100.0 } else { last.0 };
        Ok(Self {
            cubic,
            end_fit,
            start_extrapolated: need_start,
            end_extrapolated: need_end,
            low,
            high,
            start,
            end,
        })
    }

    /// The percents where the curve's pieces join (the given points and the start and end), rising: the integrals of
    /// M5A-2 split there so each piece is a single smooth function.
    pub fn knots(&self) -> Vec<f64> {
        let mut k = vec![self.start];
        k.extend(self.cubic.x.iter().copied().filter(|&x| x > self.start && x < self.end));
        k.push(self.end);
        k
    }

    /// Lowest percent of the curve.
    pub fn start(&self) -> f64 {
        self.start
    }

    /// The last given point (percent, K): above it the curve is an extrapolation.
    pub fn last_given(&self) -> (f64, f64) {
        let k = self.cubic.x.len() - 1;
        (self.cubic.x[k], self.cubic.y[k])
    }

    /// Highest percent of the curve.
    pub fn end(&self) -> f64 {
        self.end
    }

    /// The ends a curve lacks for cutting (D151 Q-C11): no 0 % point, or an end below 100 % (99 % for an
    /// extrapolated open-ended curve is accepted, Q-A7).
    pub fn missing_ends(&self) -> Vec<MissingEnd> {
        let mut m = Vec::new();
        if self.start > 0.0 {
            m.push(MissingEnd::Start);
        }
        if self.end < 100.0 && !self.end_extrapolated {
            m.push(MissingEnd::End);
        }
        m
    }

    /// T (K) at `percent`; `None` outside the curve.
    pub fn temperature(&self, percent: f64) -> Option<f64> {
        if !(percent >= self.start && percent <= self.end) {
            return None;
        }
        if let (Some(e), Some(fit)) = (self.low, self.end_fit)
            && percent < e.from
        {
            return Some(fit.temperature(percent / 100.0) + e.offset);
        }
        if let (Some(e), Some(fit)) = (self.high, self.end_fit)
            && percent > e.from
        {
            return Some(fit.temperature(percent / 100.0) + e.offset);
        }
        self.cubic.eval(percent)
    }

    /// The curve tabulated every `step` percent from start to end (the end is always included).
    pub fn tabulate(&self, step: f64) -> Vec<(f64, f64)> {
        let mut out = Vec::new();
        if !(step > 0.0) {
            return out;
        }
        let (s, e) = (self.start(), self.end());
        let n = ((e - s) / step).floor() as usize;
        for i in 0..=n {
            let p = s + step * i as f64;
            if let Some(t) = self.temperature(p) {
                out.push((p, t));
            }
        }
        if out.last().is_none_or(|&(p, _)| p < e)
            && let Some(t) = self.temperature(e)
        {
            out.push((e, t));
        }
        out
    }
}

#[cfg(test)]
#[allow(
    clippy::float_cmp,
    reason = "exactness of the interpolant at its knots is the point of these tests"
)]
mod tests {
    use super::*;

    #[test]
    fn cubic_is_exact_at_knots_and_monotone() {
        let x = [0.0, 10.0, 30.0, 50.0, 70.0, 90.0, 100.0];
        let y = [300.0, 301.0, 380.0, 381.0, 500.0, 501.0, 700.0];
        let c = MonotoneCubic::new(&x, &y).unwrap();
        for (a, b) in x.iter().zip(&y) {
            assert_eq!(c.eval(*a).unwrap(), *b);
        }
        let mut prev = f64::NEG_INFINITY;
        for i in 0..=10_000 {
            let t = c.eval(i as f64 / 100.0).unwrap();
            assert!(t >= prev, "{i}");
            prev = t;
        }
        assert!(c.eval(-0.1).is_none() && c.eval(100.1).is_none());
    }

    #[test]
    fn cubic_refuses_flat_or_falling() {
        assert!(MonotoneCubic::new(&[0.0, 1.0, 2.0], &[1.0, 2.0, 2.0]).is_err());
        assert!(MonotoneCubic::new(&[0.0, 1.0, 1.0], &[1.0, 2.0, 3.0]).is_err());
    }

    #[test]
    fn riazi_fit_recovers_its_own_curve() {
        let f = RiaziFit {
            to: 500.0,
            a: 0.02,
            b: 1.7,
            r2: 1.0,
            n: 0,
        };
        let pts: Vec<(f64, f64)> = [5.0, 20.0, 50.0, 80.0, 95.0]
            .iter()
            .map(|&p| (p, f.temperature(p / 100.0)))
            .collect();
        let g = riazi_fit(&pts, None).unwrap();
        assert!((g.to - 500.0).abs() < 1e-3, "{g:?}");
        assert!((g.b - 1.7).abs() < 1e-5 && (g.a / 0.02 - 1.0).abs() < 1e-4, "{g:?}");
    }

    #[test]
    fn working_curve_honours_points_and_extends() {
        let pts = [
            (10.0, 534.8),
            (30.0, 543.2),
            (50.0, 552.6),
            (70.0, 562.6),
            (90.0, 580.4),
        ];
        let w = WorkingCurve::build(&pts, Ends::Riazi, false).unwrap();
        for &(p, t) in &pts {
            assert_eq!(w.temperature(p).unwrap(), t);
        }
        assert!(w.start_extrapolated && w.end_extrapolated);
        assert_eq!(w.start(), 0.0);
        assert_eq!(w.end(), 99.0);
        assert!(w.temperature(0.0).unwrap() < 534.8 && w.temperature(99.0).unwrap() > 580.4);
        assert!(w.missing_ends().is_empty());
        let g = WorkingCurve::build(&pts, Ends::AsGiven, false).unwrap();
        assert_eq!((g.start(), g.end()), (10.0, 90.0));
        assert_eq!(g.missing_ends(), vec![MissingEnd::Start, MissingEnd::End]);
        assert!(g.temperature(5.0).is_none());
    }

    #[test]
    fn degenerate_fit_is_refused() {
        // Riazi Table 3.6 naphtha-kerosene D86 10-90 % (K): the best To runs to the lower bound (V063).
        let pts = [
            (10.0, 352.55),
            (30.0, 418.75),
            (50.0, 474.85),
            (70.0, 508.75),
            (90.0, 543.75),
        ];
        assert!(matches!(
            WorkingCurve::build(&pts, Ends::Riazi, false),
            Err(AssayError::EndFit { .. })
        ));
    }

    #[test]
    fn grid_step_sensitivity() {
        // The VABP-like mean of T over the curve changes by less than 0.01 K between the 0.1 % grid and a 0.01 %
        // grid (trapezoid rule), so the grid constant does not drive results.
        let pts = [
            (0.0, 300.0),
            (10.0, 340.0),
            (30.0, 400.0),
            (50.0, 450.0),
            (70.0, 510.0),
            (90.0, 600.0),
            (100.0, 680.0),
        ];
        let w = WorkingCurve::build(&pts, Ends::AsGiven, false).unwrap();
        let mean = |step: f64| {
            let t = w.tabulate(step);
            let s: Vec<f64> = t
                .windows(2)
                .map(|q| 0.5 * (q[0].1 + q[1].1) * (q[1].0 - q[0].0))
                .collect();
            fs_numerics::sum(&s) / (w.end() - w.start())
        };
        assert!((mean(GRID_STEP_PCT) - mean(0.01)).abs() < 0.01);
    }
}
