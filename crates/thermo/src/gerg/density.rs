//! Density roots of GERG-2008 at T, P, x (D184; docs/PACKAGES-DESIGN.md 4.3).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Between the spinodal of the gas and that of the liquid the pressure of such an equation swings by orders of magnitude and
//! rises on false branches. So a root counts on the two outer branches first: from delta = 0 up to the first dP/drho = 0, and
//! from a dense liquid down to the first dP/drho = 0. On each, P rises all the way, so there is one root or none.
//!
//! The walk along a branch takes the smallest of three steps: Newton's for P, which from the outer side does not pass the
//! root; Newton's for the slope, which does not pass a spinodal as long as the slope curves upwards; and a fixed limit. Every
//! step is checked: a slope that has fallen to zero, at its end or in a dip between, ends the branch there.
//!
//! **Between the branches.** The gas branch of a mixture can end below the pressure at which its liquid branch begins. At a
//! pressure between them P must rise through the target once more on the way from one to the other. That root is taken when
//! neither branch has one and it is the only one ([`Roots::middle`]; ruling in D184); with several there is none. This happens
//! beside the critical region (T / T_r 0.96 to 0.99 in every case found). Below T / T_r = 0.9 it is not looked for: far below
//! freezing the dense side can end on a false branch, and the root between is false too.

use super::terms::Isotherm;

/// The liquid search starts here (1.1 times 3.2), and higher when P is not reached there.
const DENSE: f64 = 3.52;
const RAISE: f64 = 1.1;
const RAISES: u32 = 8;
/// The gas search starts at the ideal gas, but not above this delta.
const THIN: f64 = 0.02;
/// Longest step in delta: `STEP` times the slope s, within these bounds. A slope far from zero is far from a spinodal.
const STEP: f64 = 0.15;
const STEPS: (f64, f64) = (0.05, 0.5);
/// The largest tau at which a root between the branches is looked for.
const COLD: f64 = 1.0 / 0.9;
/// Shortest step in delta between the branches.
const SHORT: f64 = 0.005;
/// Shortest step, relative, when the slope is close to zero: it then steps over the spinodal.
const CREEP: f64 = 1e-2;
const MAX_STEPS: u32 = 2000;

/// delta (P / (rho R T)) - target and its slopes.
#[derive(Debug, Clone, Copy)]
struct Point {
    delta: f64,
    f: f64,
    /// d(delta Z)/d delta = dP/drho / (R T).
    s: f64,
    /// ds/d delta.
    ds: f64,
}

/// The search did not end within [`MAX_STEPS`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct NotConverged;

/// Both roots as delta; the liquid only when it is another root than the gas.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Roots {
    pub vapour: Option<f64>,
    pub liquid: Option<f64>,
    /// Both searches ended at the same root: P rises all the way, there is no gas and no liquid branch.
    pub joined: bool,
    /// The only rising root between the branches, when neither branch has one.
    pub middle: Option<f64>,
}

/// What a branch gave.
#[derive(Debug, Clone, Copy)]
enum Branch {
    Root(f64),
    /// It ends without reaching P: a point near its end, where P rises and the target is still ahead.
    End(Point),
    /// It has no beginning in the range searched.
    None,
}

impl Branch {
    fn root(self) -> Option<f64> {
        match self {
            Self::Root(d) => Some(d),
            _ => None,
        }
    }
}

struct Search<'a> {
    iso: &'a Isotherm,
    /// P / (rho_r R T).
    target: f64,
    /// T_r / T.
    tau: f64,
}

impl Search<'_> {
    fn at(&self, delta: f64) -> Point {
        let [_, a, b, c] = self.iso.at(delta);
        Point {
            delta,
            f: delta * (1.0 + a) - self.target,
            s: 1.0 + a + b,
            ds: (b + c) / delta,
        }
    }

    /// The branch ends between `a` (slope positive) and `b` (not), on the way `way`: `Ok` a point before its end that has
    /// the root behind it, or `Err` the last point tried when P does not reach the target before the slope is zero.
    fn end(&self, mut a: Point, b: Point, way: f64) -> Result<Point, Point> {
        let mut far = b.delta;
        for _ in 0..200 {
            let gap = (far - a.delta).abs();
            // The slope falls all the way, so P rises by less than s times the distance.
            let falls = way * a.ds < 0.0;
            if gap <= 4.0 * f64::EPSILON * a.delta || (falls && way * a.f + a.s * gap < 0.0) {
                return Err(a);
            }
            // Newton for the slope from the outer side stays before the end; else the middle.
            let newton = a.delta - a.s / a.ds;
            let next = if falls && (newton - a.delta).abs() < gap && (newton - a.delta).abs() > 1e-3 * gap {
                newton
            } else {
                0.5 * (a.delta + far)
            };
            let m = self.at(next);
            if m.s > 0.0 {
                a = m;
                if way * a.f >= 0.0 {
                    return Ok(a);
                }
            } else {
                far = next;
            }
        }
        Err(a)
    }

    /// Whether the slope reaches zero between two points where it has the sign `sign`; then a point where it has.
    fn dip(&self, mut a: Point, mut b: Point, sign: f64) -> Option<Point> {
        // For a positive slope: falling on the way from a, rising on the way into b.
        let way = sign * (b.delta - a.delta).signum();
        for _ in 0..60 {
            if !(a.ds * way < 0.0 && b.ds * way > 0.0) {
                return None;
            }
            // Where the two tangents meet lies below a slope that curves upwards.
            let x = (b.s - a.s + a.ds * a.delta - b.ds * b.delta) / (a.ds - b.ds);
            if sign * (a.s + a.ds * (x - a.delta)) > 0.0 {
                return None;
            }
            let m = self.at(0.5 * (a.delta + b.delta));
            if !(sign * m.s > 0.0) {
                return Some(m);
            }
            if m.ds * way < 0.0 {
                a = m;
            } else {
                b = m;
            }
        }
        None
    }

    /// Newton in ln rho inside (lo, hi), where P rises, from `start`; the middle when a step leaves.
    fn polish(&self, mut lo: f64, mut hi: f64, start: Point) -> Result<f64, NotConverged> {
        let mut a = start;
        for _ in 0..200 {
            if a.f < 0.0 {
                lo = lo.max(a.delta);
            } else {
                hi = hi.min(a.delta);
            }
            if a.f == 0.0 || hi - lo <= 2.0 * f64::EPSILON * hi {
                return Ok(a.delta);
            }
            let step = -a.f / (a.delta * a.s);
            let next = a.delta * fs_numerics::math::exp(step);
            if a.s > 0.0 && next > lo && next < hi {
                // The error left is about step^2 / 2 times the curvature.
                if step * step * (1.0 + (a.ds * a.delta / a.s).abs()) < 1e-16 {
                    return Ok(next);
                }
                a = self.at(next);
            } else if a.s > 0.0 && step.abs() <= 1e-15 {
                return Ok(a.delta);
            } else {
                a = self.at(0.5 * (lo + hi));
            }
        }
        Err(NotConverged)
    }

    /// The root on the branch that begins at `a` and is walked in the direction `way` (1 up, -1 down), with P on the near
    /// side of the target and rising at `a`.
    fn walk(&self, mut a: Point, way: f64) -> Result<Branch, NotConverged> {
        let inside = |a: &Point, b: &Point| {
            let (lo, hi) = (a.delta.min(b.delta), a.delta.max(b.delta));
            self.polish(lo, hi, *a)
        };
        for _ in 0..MAX_STEPS {
            // Distances along the way.
            let newton = -way * a.f / a.s;
            let falling = -way * a.ds;
            let slope = if falling > 0.0 { a.s / falling } else { f64::INFINITY };
            let h = newton
                .min(slope.max(CREEP * a.delta))
                .min((STEP * a.s).clamp(STEPS.0, STEPS.1).min(a.delta));
            let mut b = self.at(a.delta + way * h);
            if !((b.delta - a.delta).abs() > 0.0) {
                return Ok(Branch::Root(a.delta));
            }
            if b.s > 0.0
                && let Some(m) = self.dip(a, b, 1.0)
            {
                b = m;
            }
            if !(b.s > 0.0) {
                return match self.end(a, b, way) {
                    Ok(end) => inside(&a, &end).map(Branch::Root),
                    Err(end) => Ok(Branch::End(end)),
                };
            }
            if way * b.f >= 0.0 {
                return inside(&a, &b).map(Branch::Root);
            }
            // Close enough for Newton alone: the next step is below the square of this one.
            if h >= newton && h < 1e-3 * a.delta && b.s > 0.5 * a.s {
                let reach = b.delta + 4.0 * way * (b.f / b.s).abs();
                let c = self.at(reach);
                if c.s > 0.0 && way * c.f >= 0.0 {
                    let (lo, hi) = (b.delta.min(reach), b.delta.max(reach));
                    return self.polish(lo, hi, b).map(Branch::Root);
                }
            }
            a = b;
        }
        Err(NotConverged)
    }

    fn vapour(&self) -> Result<Branch, NotConverged> {
        let a = self.at(self.target.min(THIN));
        // Below THIN the second virial coefficient rules: if P no longer rises here, it has passed a maximum below R T rho,
        // which is not above the target.
        if !(a.s > 0.0) {
            return Ok(Branch::End(a));
        }
        if a.f >= 0.0 {
            return self.polish(0.0, a.delta, a).map(Branch::Root);
        }
        self.walk(a, 1.0)
    }

    fn liquid(&self) -> Result<Branch, NotConverged> {
        let mut a = self.at(DENSE);
        for _ in 0..RAISES {
            if a.s > 0.0 && a.f > 0.0 {
                return self.walk(a, -1.0);
            }
            a = self.at(a.delta * RAISE);
        }
        Ok(Branch::None)
    }

    /// The only root where P rises between the ends of the two branches, `a` of the gas (P below the target there) and `b` of
    /// the liquid (above); `None` when there are several. The walk is checked as that along a branch, for falling parts too.
    fn between(&self, a: Point, b: Point) -> Result<Option<f64>, NotConverged> {
        // Where the slope changes sign, in order; the first and the last part rise. When P falls already at `a`, the first
        // part is empty.
        let mut turns: Vec<Point> = if a.s > 0.0 { vec![a] } else { vec![a, a] };
        let mut from = a;
        let mut steps = 0;
        while from.delta < b.delta {
            steps += 1;
            if steps > MAX_STEPS {
                return Err(NotConverged);
            }
            let h = (STEP * from.s.abs()).clamp(SHORT, STEPS.0);
            let to = if from.delta + h < b.delta {
                self.at(from.delta + h)
            } else {
                b
            };
            // Pieces still to look at, the nearest last.
            let mut open = vec![to];
            while let Some(&next) = open.last() {
                let sign = if from.s > 0.0 { 1.0 } else { -1.0 };
                if sign * next.s > 0.0 {
                    if let Some(m) = self.dip(from, next, sign) {
                        open.push(m);
                        continue;
                    }
                } else {
                    turns.push(self.turn(from, next));
                }
                from = next;
                open.pop();
            }
        }
        turns.push(b);
        let mut found = None;
        for (k, pair) in turns.windows(2).enumerate() {
            let (p, q) = (pair[0], pair[1]);
            // Even parts rise.
            if k % 2 == 0 && p.f < 0.0 && q.f >= 0.0 {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some(self.polish(p.delta, q.delta, self.at(0.5 * (p.delta + q.delta)))?);
            }
        }
        Ok(found)
    }

    /// The point between `a` and `b` where the slope changes its sign.
    fn turn(&self, mut a: Point, mut b: Point) -> Point {
        let rising = a.s > 0.0;
        while (b.delta - a.delta).abs() > 4.0 * f64::EPSILON * b.delta {
            let m = self.at(0.5 * (a.delta + b.delta));
            if m.delta <= a.delta.min(b.delta) || m.delta >= a.delta.max(b.delta) {
                break;
            }
            if (m.s > 0.0) == rising {
                a = m;
            } else {
                b = m;
            }
        }
        a
    }

    fn roots(&self) -> Result<Roots, NotConverged> {
        let (gas, dense) = (self.vapour()?, self.liquid()?);
        let middle = match (gas, dense) {
            (Branch::End(a), Branch::End(b)) if self.tau <= COLD => self.between(a, b)?,
            _ => None,
        };
        let vapour = gas.root();
        let (mut liquid, mut joined) = (dense.root(), false);
        if let (Some(v), Some(l)) = (vapour, liquid) {
            let gap = l - v;
            // Two roots on rising branches have a falling part between them; close together it lies at their middle.
            let same = gap <= 1e-12 * l || (gap <= 1e-4 * l && self.at(0.5 * (v + l)).s > 0.0);
            if same {
                liquid = None;
                joined = true;
            }
        }
        Ok(Roots {
            vapour,
            liquid,
            joined,
            middle,
        })
    }
}

/// The roots at P, given as `target` = P / (rho_r R T), at `tau` = T_r / T.
pub(super) fn roots(iso: &Isotherm, target: f64, tau: f64) -> Result<Roots, NotConverged> {
    Search { iso, target, tau }.roots()
}
