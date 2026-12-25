//! The sums of Eq. 14 and 15 of Kunz and Wagner (2012) and their derivatives (D184).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Every term is n delta^d tau^t g(delta), and only 15 functions g occur in the whole model ([`shape`]). So at one T and x
//! all terms of all compounds with the same g and d are added once ([`Isotherm`]); a pressure then costs the same for 3
//! compounds and for 21. Derivatives are taken by u = ln delta and v = ln tau: with w = d ln g / du, w1 = dw/du and
//! w2 = dw1/du, a term's derivatives by u are p = d + w, p^2 + w1 and p^3 + 3 p w1 + w2 times the term, and by v powers of t.

use super::tables::{BELLS, DepartureTerm, Term};
use fs_numerics::math;

/// The number of functions g: 1, exp(-delta^c) for c = 1, 2, 3, 5, 6, and the nine of [`BELLS`].
pub const GROUPS: usize = 6 + BELLS.len();
/// One more than the highest power d of the model.
const DEGREES: usize = 8;

/// delta^0 to delta^7.
fn powers(delta: f64) -> [f64; DEGREES] {
    let mut p = [1.0; DEGREES];
    for d in 1..DEGREES {
        p[d] = p[d - 1] * delta;
    }
    p
}

/// What the functions g share at one delta: its powers, and the factors of the bells. With y = delta - 1/2 a bell is
/// exp(-y^2 / 8)^(8 eta) exp(-y / 4)^(4 beta), and 8 eta and 4 beta are whole numbers from 0 to 12.
struct Common {
    p: [f64; DEGREES],
    squares: [f64; 13],
    lines: [f64; 13],
}

impl Common {
    fn new(delta: f64, used: &[bool; GROUPS]) -> Self {
        let (mut squares, mut lines) = ([1.0; 13], [1.0; 13]);
        if used[6..].contains(&true) {
            let y = delta - 0.5;
            let (a, b) = (math::exp(-0.125 * y * y), math::exp(-0.25 * y));
            for k in 1..13 {
                squares[k] = squares[k - 1] * a;
                lines[k] = lines[k - 1] * b;
            }
        }
        Self {
            p: powers(delta),
            squares,
            lines,
        }
    }
}

/// g, w, w1 and w2 of a group.
#[derive(Debug, Clone, Copy, Default)]
struct Shape {
    g: f64,
    w: f64,
    w1: f64,
    w2: f64,
}

fn shape(group: usize, c: &Common) -> Shape {
    let p = &c.p;
    let power = |c: usize| {
        let (cf, u) = (c as f64, p[c]);
        Shape {
            g: math::exp(-u),
            w: -cf * u,
            w1: -cf * cf * u,
            w2: -cf * cf * cf * u,
        }
    };
    match group {
        0 => Shape {
            g: 1.0,
            ..Shape::default()
        },
        1..=3 => power(group),
        4 | 5 => power(group + 1),
        _ => {
            // exp[-eta (delta - 1/2)^2 - beta (delta - 1/2)].
            let (eta, beta) = BELLS[group - 6];
            let (x, y) = (p[1], p[1] - 0.5);
            Shape {
                g: c.squares[(8.0 * eta) as usize] * c.lines[(4.0 * beta) as usize],
                w: -x * (2.0 * eta * y + beta),
                w1: -x * (2.0 * eta * (2.0 * x - 0.5) + beta),
                w2: -x * (2.0 * eta * (4.0 * x - 0.5) + beta),
            }
        }
    }
}

/// tau to every power the model has.
#[derive(Debug, Clone)]
pub(super) struct TauPowers {
    whole: [f64; 32],
    eighths: [f64; 8],
    /// tau^(k / 20); empty when no departure function is wanted.
    twentieths: Vec<f64>,
}

impl TauPowers {
    pub fn new(tau: f64, departures: bool) -> Self {
        let mut whole = [1.0; 32];
        for k in 1..32 {
            whole[k] = whole[k - 1] * tau;
        }
        let half = tau.sqrt();
        let quarter = half.sqrt();
        let eighth = quarter.sqrt();
        let mut twentieths = Vec::new();
        if departures {
            let ln = math::ln(tau);
            twentieths = (0..20).map(|k| math::exp(f64::from(k) / 20.0 * ln)).collect();
        }
        Self {
            whole,
            eighths: [
                1.0,
                eighth,
                quarter,
                quarter * eighth,
                half,
                half * eighth,
                half * quarter,
                half * quarter * eighth,
            ],
            twentieths,
        }
    }
}

/// n tau^t of one term, with what the sums need besides.
#[derive(Debug, Clone, Copy)]
pub(super) struct Coefficient {
    c: f64,
    t: f64,
    d: usize,
    group: usize,
}

pub(super) fn pure(terms: &[Term], tau: &TauPowers, out: &mut Vec<Coefficient>) {
    out.extend(terms.iter().map(|k| Coefficient {
        c: k.n * tau.whole[usize::from(k.t8 / 8)] * tau.eighths[usize::from(k.t8 % 8)],
        t: f64::from(k.t8) / 8.0,
        d: usize::from(k.d),
        group: usize::from(k.group),
    }));
}

pub(super) fn departure(terms: &[DepartureTerm], tau: &TauPowers) -> Vec<Coefficient> {
    terms
        .iter()
        .map(|k| {
            let (whole, part) = (k.t20.div_euclid(20), k.t20.rem_euclid(20));
            let w = if whole < 0 {
                1.0 / tau.whole[whole.unsigned_abs() as usize]
            } else {
                tau.whole[whole as usize]
            };
            Coefficient {
                c: k.n * w * tau.twentieths[part as usize],
                t: f64::from(k.t20) / 20.0,
                d: usize::from(k.d),
                group: usize::from(k.group),
            }
        })
        .collect()
}

/// A function of (u, v) = (ln delta, ln tau) and its derivatives.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Reduced {
    pub f: f64,
    pub u: f64,
    pub v: f64,
    pub uu: f64,
    pub uv: f64,
    pub vv: f64,
}

impl Reduced {
    pub(super) fn add(&mut self, k: f64, o: &Self) {
        self.f += k * o.f;
        self.u += k * o.u;
        self.v += k * o.v;
        self.uu += k * o.uu;
        self.uv += k * o.uv;
        self.vv += k * o.vv;
    }
}

/// delta^d g of every group in use, with the factors p and p^2 + w1.
#[derive(Debug, Clone)]
pub(super) struct Basis {
    rows: [[(f64, f64, f64); DEGREES]; GROUPS],
}

impl Basis {
    pub fn new(delta: f64, used: &[bool; GROUPS]) -> Self {
        let c = Common::new(delta, used);
        let mut rows = [[(0.0, 0.0, 0.0); DEGREES]; GROUPS];
        for (group, row) in rows.iter_mut().enumerate().filter(|(g, _)| used[*g]) {
            let s = shape(group, &c);
            for (d, cell) in row.iter_mut().enumerate() {
                let q = d as f64 + s.w;
                *cell = (c.p[d] * s.g, q, q * q + s.w1);
            }
        }
        Self { rows }
    }

    pub fn sum(&self, terms: &[Coefficient]) -> Reduced {
        let mut r = Reduced::default();
        for k in terms {
            let (e, p, pp) = self.rows[k.group][k.d];
            let f = k.c * e;
            r.f += f;
            r.u += f * p;
            r.v += f * k.t;
            r.uu += f * pp;
            r.uv += f * p * k.t;
            r.vv += f * k.t * k.t;
        }
        r
    }

    /// As [`Self::sum`] without the second derivatives.
    pub fn first(&self, terms: &[Coefficient]) -> Reduced {
        let mut r = Reduced::default();
        for k in terms {
            let (e, p, _) = self.rows[k.group][k.d];
            let f = k.c * e;
            r.f += f;
            r.u += f * p;
            r.v += f * k.t;
        }
        r
    }
}

/// alpha^r of a mixture at one T and x as a function of delta alone.
#[derive(Debug, Clone)]
pub(super) struct Isotherm {
    c: [[f64; DEGREES]; GROUPS],
    used: [bool; GROUPS],
    /// One more than the highest power of each group with a coefficient; 0: the group adds nothing.
    top: [usize; GROUPS],
}

impl Isotherm {
    pub fn new() -> Self {
        Self {
            c: [[0.0; DEGREES]; GROUPS],
            used: [false; GROUPS],
            top: [0; GROUPS],
        }
    }

    pub fn used(&self) -> &[bool; GROUPS] {
        &self.used
    }

    /// Adds `k` times the terms; with `by_v` their derivative by v instead.
    pub fn add(&mut self, k: f64, terms: &[Coefficient], by_v: bool) {
        for q in terms {
            self.c[q.group][q.d] += if by_v { k * q.c * q.t } else { k * q.c };
            self.used[q.group] = true;
            self.top[q.group] = self.top[q.group].max(q.d + 1);
        }
    }

    /// Marks the groups of `terms` as used, for a [`Basis`].
    pub fn mark(&mut self, terms: &[Coefficient]) {
        for q in terms {
            self.used[q.group] = true;
        }
    }

    /// The function and its first three derivatives by u.
    pub fn at(&self, delta: f64) -> [f64; 4] {
        let common = Common::new(delta, &self.used);
        let p = &common.p;
        let mut out = [0.0; 4];
        for (group, c) in self.c.iter().enumerate().filter(|(g, _)| self.top[*g] > 0) {
            let (mut m0, mut m1, mut m2, mut m3) = (0.0, 0.0, 0.0, 0.0);
            for d in 1..self.top[group] {
                let (df, a) = (d as f64, c[d] * p[d]);
                m0 += a;
                m1 += df * a;
                m2 += df * df * a;
                m3 += df * df * df * a;
            }
            let Shape { g, w, w1, w2 } = shape(group, &common);
            out[0] += g * m0;
            out[1] += g * (m1 + w * m0);
            out[2] += g * (m2 + 2.0 * w * m1 + (w * w + w1) * m0);
            out[3] += g * (m3 + 3.0 * w * m2 + 3.0 * (w * w + w1) * m1 + (w * w * w + 3.0 * w * w1 + w2) * m0);
        }
        out
    }
}
