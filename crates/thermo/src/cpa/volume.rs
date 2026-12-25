//! Volume roots of the CPA model at T, P, x (task K1, D182; THERMO-DESIGN 1.7).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The unknown is q = b / (v - b). With it the repulsive pressure R T q / b is linear and P(q) first bends down
//! (attraction, bonds) and then up. Newton from below stays below the vapour root on the first part, Newton from above
//! stays above the liquid root on the second, so each end finds its own root or meets a slope that is not positive:
//! then that phase has none. Both starting points are bounds, not guesses: attraction and bonds only lower P, so
//! q = b P / (R T) lies at or below every root; and the attraction is at most a / (2 b^2), the bonds take at most
//! R T y N / (2 b (1 - K y)) with N sites per mole and y = b / v < 1, so [`upper`] lies at or above every root.

use super::sites::{Bonding, K, Network};
use crate::ThermoError;

const MAX_STEPS: usize = 200;
/// A step below this, relative to q, is the last (Newton: the next would be of the order of its square).
const STEP_TOL: f64 = 1e-13;

/// What the pressure of one mole needs.
pub(super) struct Isotherm<'a> {
    pub rt: f64,
    pub a: f64,
    pub b: f64,
    pub net: &'a Network<'a>,
    /// Moles of sites per mole of mixture.
    pub sites: f64,
}

struct Point {
    /// P(q) - P and its slope.
    f: f64,
    df: f64,
    /// Sum of the magnitudes of the terms of `f`.
    size: f64,
    bonds: Bonding,
    d_u: Vec<f64>,
}

/// The largest and the smallest volume root, m3/mol, with their site fractions; `None` in the second place when they
/// are the same root.
pub(super) struct Roots {
    pub vapour: (f64, Bonding),
    pub liquid: Option<(f64, Bonding)>,
}

struct Found {
    q: f64,
    bonds: Bonding,
}

impl Isotherm<'_> {
    fn volume(&self, q: f64) -> f64 {
        self.b + self.b / q
    }

    /// 1 / (v - K b).
    fn u(&self, q: f64) -> f64 {
        q / (self.b * (1.0 + (1.0 - K) * q))
    }

    fn at(&self, q: f64, p: f64, near: Option<&Point>) -> Result<Point, ThermoError> {
        let (rt, a, b) = (self.rt, self.a, self.b);
        let u = self.u(q);
        let start = near.map(|n| self.net.predict(&n.bonds, &n.d_u, u - n.bonds.u));
        let bonds = self.net.solve(u, start)?;
        let (d_u, w_u) = self.net.by_u(&bonds);
        let u2 = u * u;
        let den = b * b * (1.0 + q) * (1.0 + 2.0 * q) / (q * q);
        let (repulsion, attraction, bond) = (rt * q / b, a / den, rt * u2 * bonds.w);
        let v = self.volume(q);
        let dp_dv = -rt * q * q / (b * b) + a * (2.0 * v + b) / (den * den) + rt * u2 * u * (2.0 * bonds.w + u * w_u);
        Ok(Point {
            f: repulsion - attraction - bond - p,
            df: -dp_dv * b / (q * q),
            size: repulsion + attraction + bond + p,
            bonds,
            d_u,
        })
    }

    fn lower(&self, p: f64) -> f64 {
        self.b * p / self.rt
    }

    fn upper(&self, p: f64) -> f64 {
        self.lower(p) + self.a / (2.0 * self.b * self.rt) + 0.5 * self.sites / (1.0 - K)
    }

    /// Newton from one end of the bracket (`from_below`: the lower end). With `whole`, a slope that is not positive is
    /// bisected past instead of ending the search. `Ok(None)`: no root on this side.
    fn search(&self, p: f64, from_below: bool, whole: bool) -> Result<Option<Found>, ThermoError> {
        // The bounds hold exactly; the margin is for their rounding.
        let (mut lo, mut hi) = (self.lower(p) * (1.0 - 1e-12), self.upper(p) * (1.0 + 1e-12));
        let mut q = if from_below { lo } else { hi };
        let mut pt = self.at(q, p, None)?;
        for _ in 0..MAX_STEPS {
            if !(pt.f.is_finite() && pt.df.is_finite()) {
                return Err(ThermoError::InvalidInput {
                    what: "CPA pressure (not finite)",
                    value: pt.f,
                });
            }
            if pt.f.abs() <= 4.0 * f64::EPSILON * pt.size {
                return Ok(Some(Found { q, bonds: pt.bonds }));
            }
            let below = pt.f < 0.0;
            if !whole && below == from_below && !(pt.df > 0.0) {
                return Ok(None);
            }
            if below {
                lo = lo.max(q);
            } else {
                hi = hi.min(q);
            }
            let mut next = q - pt.f / pt.df;
            if !(pt.df > 0.0 && next > lo && next < hi) {
                next = (lo * hi).sqrt();
            }
            let step = (next - q).abs();
            q = next;
            pt = self.at(q, p, Some(&pt))?;
            if step <= STEP_TOL * q {
                return Ok(Some(Found { q, bonds: pt.bonds }));
            }
        }
        Err(ThermoError::InvalidInput {
            what: "CPA volume (not converged), residual in Pa",
            value: pt.f,
        })
    }

    /// Whether two found values belong to different roots. Two roots on rising parts of P have a falling part between
    /// them; close together, P is a cubic there and falls at their midpoint.
    fn distinct(&self, p: f64, low: f64, high: f64) -> Result<bool, ThermoError> {
        let gap = high - low;
        if gap <= 1e-12 * high {
            return Ok(false);
        }
        if gap > 1e-3 * high {
            return Ok(true);
        }
        Ok(self.at(0.5 * (low + high), p, None)?.df < 0.0)
    }

    pub fn roots(&self, p: f64) -> Result<Roots, ThermoError> {
        let liquid = self.search(p, false, false)?;
        let vapour = self.search(p, true, false)?;
        let done = |f: Found| (self.volume(f.q), f.bonds);
        match (vapour, liquid) {
            (Some(v), Some(l)) => {
                if self.distinct(p, v.q, l.q)? {
                    return Ok(Roots {
                        vapour: done(v),
                        liquid: Some(done(l)),
                    });
                }
                Ok(Roots {
                    vapour: done(v),
                    liquid: None,
                })
            }
            (Some(f), None) | (None, Some(f)) => Ok(Roots {
                vapour: done(f),
                liquid: None,
            }),
            // Not met by an isotherm of the shape above; P still changes sign inside the bracket.
            (None, None) => match self.search(p, false, true)? {
                Some(f) => Ok(Roots {
                    vapour: done(f),
                    liquid: None,
                }),
                None => Err(ThermoError::NoRoot {
                    t: self.rt / fs_numerics::consts::R,
                    p,
                }),
            },
        }
    }
}
