//! A stream's TBP curve from its components, the inverse of cutting (task M5A-5, D157).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! A cut's Tb is the mean of T over the cut (D150 Q-A8), so with the cuts in order of Tb the integral of T over the
//! liquid volume distilled is known exactly at every cut boundary. The curve is built on that:
//! - T at an interior boundary is the slope there of the polynomial through the integral at the nearest boundaries
//!   (up to two on each side); where that is not strictly between the two cuts' Tb, the straight line between the
//!   cuts' mid-volumes is used.
//! - Inside a cut: the parabola with the two boundary temperatures and the cut's mean where it is monotone, else
//!   the power law `T = Tl + (Tr - Tl) s^((Tr - Tb) / (Tb - Tl))`, which has the same ends and mean.
//! - The outer end of the first and last cut closes the mean linearly, `2 Tb - T(inner)`: an estimate (Q-I4).
//!
//! The curve never falls and returns every cut's Tb. No constant is fitted.
//!
//! Database compounds are plateaus at their Tb (Q-I3), put into the cuts' curve where it reaches that temperature:
//! the volume distilled below T is the sum over the stream's materials, so a trace compound inside a cut's range
//! leaves the cut's own curve as it was. The curve is built on liquid volume; mass and mole percents convert the
//! axis with each component's SG and M, constant inside a cut.

use super::bulk::{self, BulkPart};
use super::{AssayError, Basis};
use fs_numerics::math;

/// Method id of the reconstructed TBP.
pub const M_STREAM_TBP: &str = "stream-tbp-mean-preserving-d157";
/// Widest implied boiling span (K) of the first or last cut inside which points are reported (D157 Q-I4). A
/// reporting limit chosen by the M5 coordinator: it has no literature source and is not a correlation.
pub const END_SPAN_MAX_K: f64 = 100.0;
/// Percents of the reported TBP (Flowstead's grid, `Assays.cs` `StreamProperties`).
pub const TBP_PCTS: [f64; 13] = [
    0.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 95.0, 100.0,
];
/// Two amounts closer than this share of the total are the same point of the percent axis.
const AXIS_TOL: f64 = 1e-12;
/// Bisection steps to find a temperature inside a cut (more than the bits of an f64).
const BISECTIONS: usize = 80;

/// What a component is on the curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PartKind {
    /// A database compound: a plateau. `light_end` marks it for the unstabilised-stream warning (Q-I7).
    Compound { light_end: bool },
    /// A pseudo-component: a boiling range whose mean is its Tb.
    Cut,
}

/// One component of the stream: normal boiling point K, molar mass kg/kmol, SG 60 F / 60 F, moles (any scale).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StreamPart {
    pub tb: f64,
    pub molar_mass: f64,
    pub sg: f64,
    pub moles: f64,
    pub kind: PartKind,
}

/// Amounts on the three bases (volume = mass / SG).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
struct Amount {
    volume: f64,
    mass: f64,
    mole: f64,
}

impl Amount {
    fn of(p: &StreamPart) -> Self {
        let mass = p.moles * p.molar_mass;
        Self {
            volume: mass / p.sg,
            mass,
            mole: p.moles,
        }
    }
    fn add(self, o: Self) -> Self {
        Self {
            volume: self.volume + o.volume,
            mass: self.mass + o.mass,
            mole: self.mole + o.mole,
        }
    }
    fn scale(self, f: f64) -> Self {
        Self {
            volume: self.volume * f,
            mass: self.mass * f,
            mole: self.mole * f,
        }
    }
    fn on(&self, b: Basis) -> f64 {
        match b {
            Basis::Volume => self.volume,
            Basis::Mass => self.mass,
            Basis::Mole => self.mole,
        }
    }
}

/// T over one cut: from `tl` to `tr` with mean `tb`, `s` in [0, 1] the cut's distilled fraction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    pub tl: f64,
    pub tr: f64,
    pub tb: f64,
}

impl Cell {
    pub fn temperature(&self, s: f64) -> f64 {
        let d = self.tr - self.tl;
        if !(d > 0.0) || !(self.tb > self.tl) || !(self.tb < self.tr) {
            return self.tb;
        }
        // The parabola tl + s (d + c (1 - s)) has mean tb and is monotone when |c| <= d.
        let c = 6.0 * (self.tb - 0.5 * (self.tl + self.tr));
        if c.abs() <= d {
            return self.tl + s * (d + c * (1.0 - s));
        }
        self.tl + d * math::pow(s, (self.tr - self.tb) / (self.tb - self.tl))
    }

    /// The fraction at which the cell reaches `t` (inside its ends).
    fn fraction_at(&self, t: f64) -> f64 {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (lo + hi);
            if self.temperature(mid) < t {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

/// Which end of the cuts' curve a cut is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CurveEnd {
    Light,
    Heavy,
    /// The stream's only cut: nothing fixes its boiling range.
    Only,
}

/// A stretch of the stream's curve: a plateau, or part of a cut between its fractions `s0` and `s1`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Piece {
    Plateau { t: f64, light_end: bool },
    Part { cell: usize, s0: f64, s1: f64 },
}

/// Two neighbouring cuts far apart, by their Tb (K): the curve slopes between them, where a real gap in the boiling
/// range would show as a step (D157, the coordinator's ruling on gaps).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gap {
    pub below: f64,
    pub above: f64,
}

/// One point of the curve, with what it rests on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurvePoint {
    /// On a plateau or inside an interior cut.
    Inside { t: f64, light_end: bool, gap: Option<Gap> },
    /// Inside an end cut: an estimate. `low` and `high` are the bounds a rising curve with the cut's mean and
    /// inner boundary temperature allows (`None`: no bound on that side).
    End {
        t: f64,
        end: CurveEnd,
        low: Option<f64>,
        high: Option<f64>,
        gap: Option<Gap>,
    },
    /// Inside an end cut whose implied span is above the limit: not reported (Q-I4).
    LeftOut { end: CurveEnd },
}

impl CurvePoint {
    pub fn temperature(&self) -> Option<f64> {
        match self {
            Self::Inside { t, .. } | Self::End { t, .. } => Some(*t),
            Self::LeftOut { .. } => None,
        }
    }

    /// Set where the point is an estimate because the cuts around it are far apart.
    pub fn gap(&self) -> Option<Gap> {
        match self {
            Self::Inside { gap, .. } | Self::End { gap, .. } => *gap,
            Self::LeftOut { .. } => None,
        }
    }
}

/// The stream's TBP curve.
#[derive(Debug, Clone, PartialEq)]
pub struct StreamTbp {
    /// The cuts' own curve in order of Tb (cuts of equal Tb joined).
    pub cells: Vec<Cell>,
    pieces: Vec<(Piece, Amount)>,
    total: Amount,
    light_ends: Amount,
    end_span_max: f64,
    /// Bulk properties of the curve's material: molar mass kg/kmol, SG, mean average boiling point K.
    pub molar_mass: f64,
    pub sg: f64,
    pub meabp: f64,
}

/// Slope at `x[k]` of the polynomial through the points (Lagrange form).
fn slope_at(x: &[f64], g: &[f64], k: usize) -> f64 {
    let mut terms = Vec::with_capacity(x.len());
    let mut own = Vec::with_capacity(x.len());
    for j in 0..x.len() {
        if j == k {
            continue;
        }
        own.push(1.0 / (x[k] - x[j]));
        let mut l = 1.0 / (x[j] - x[k]);
        for m in 0..x.len() {
            if m != j && m != k {
                l *= (x[k] - x[m]) / (x[j] - x[m]);
            }
        }
        terms.push(l * g[j]);
    }
    terms.push(fs_numerics::sum(&own) * g[k]);
    fs_numerics::sum(&terms)
}

/// The cuts' curve: `cuts` are (Tb, volume) with Tb strictly rising and volumes positive.
fn cells(cuts: &[(f64, f64)]) -> Vec<Cell> {
    let n = cuts.len();
    if n < 2 {
        return cuts.iter().map(|&(tb, _)| Cell { tl: tb, tr: tb, tb }).collect();
    }
    // The integral of T - Tb(first) over volume, at the n + 1 boundaries.
    let (mut x, mut g) = (vec![0.0], vec![0.0]);
    for &(tb, v) in cuts {
        x.push(x[x.len() - 1] + v);
        g.push(g[g.len() - 1] + (tb - cuts[0].0) * v);
    }
    let mut edge = vec![0.0; n + 1];
    for i in 1..n {
        let (a, b) = (i.saturating_sub(2), (i + 2).min(n));
        let t = cuts[0].0 + slope_at(&x[a..=b], &g[a..=b], i - a);
        let ((t0, h0), (t1, h1)) = (cuts[i - 1], cuts[i]);
        edge[i] = if t > t0 && t < t1 {
            t
        } else {
            (t0 * h1 + t1 * h0) / (h0 + h1)
        };
    }
    edge[0] = 2.0 * cuts[0].0 - edge[1];
    edge[n] = 2.0 * cuts[n - 1].0 - edge[n - 1];
    cuts.iter()
        .enumerate()
        .map(|(i, &(tb, _))| Cell {
            tl: edge[i],
            tr: edge[i + 1],
            tb,
        })
        .collect()
}

impl StreamTbp {
    /// Builds the curve. The parts may come in any order. `end_span_max`: [`END_SPAN_MAX_K`].
    pub fn build(parts: &[StreamPart], end_span_max: f64) -> Result<Self, AssayError> {
        for p in parts {
            for (what, v) in [
                ("normal boiling point, K", p.tb),
                ("molar mass, kg/kmol", p.molar_mass),
                ("specific gravity", p.sg),
            ] {
                if !(v.is_finite() && v > 0.0) {
                    return Err(AssayError::Invalid { what, value: v });
                }
            }
            if !(p.moles.is_finite() && p.moles >= 0.0) {
                return Err(AssayError::Invalid {
                    what: "amount",
                    value: p.moles,
                });
            }
        }
        // One order for every order of the input, so no sum depends on it (D157 Q-I2, Q-I11).
        let mut p: Vec<StreamPart> = parts.iter().copied().filter(|p| p.moles > 0.0).collect();
        if p.is_empty() {
            return Err(AssayError::Missing {
                what: "a component to distil",
            });
        }
        let rank = |k: PartKind| match k {
            PartKind::Compound { light_end: true } => 0,
            PartKind::Compound { light_end: false } => 1,
            PartKind::Cut => 2,
        };
        p.sort_by(|a, b| {
            a.tb.total_cmp(&b.tb)
                .then(rank(a.kind).cmp(&rank(b.kind)))
                .then(a.sg.total_cmp(&b.sg))
                .then(a.molar_mass.total_cmp(&b.molar_mass))
                .then(a.moles.total_cmp(&b.moles))
        });
        // Cuts and plateaus, each joined where the Tb are equal.
        let mut cuts: Vec<(f64, Amount)> = Vec::new();
        let mut flats: Vec<(f64, bool, Amount)> = Vec::new();
        for q in &p {
            let a = Amount::of(q);
            match q.kind {
                PartKind::Cut => match cuts.last_mut() {
                    Some(l) if l.0.total_cmp(&q.tb).is_eq() => l.1 = l.1.add(a),
                    _ => cuts.push((q.tb, a)),
                },
                PartKind::Compound { light_end } => match flats.last_mut() {
                    Some(l) if l.0.total_cmp(&q.tb).is_eq() => {
                        l.1 |= light_end;
                        l.2 = l.2.add(a);
                    }
                    _ => flats.push((q.tb, light_end, a)),
                },
            }
        }
        let cells = cells(&cuts.iter().map(|c| (c.0, c.1.volume)).collect::<Vec<_>>());

        // Merge: each plateau at the point where the cuts' curve reaches its temperature.
        let mut pieces: Vec<(Piece, Amount)> = Vec::new();
        let mut next = flats.iter().peekable();
        let flat = |f: &(f64, bool, Amount)| (Piece::Plateau { t: f.0, light_end: f.1 }, f.2);
        for (k, (c, (_, amount))) in cells.iter().zip(&cuts).enumerate() {
            let mut s0 = 0.0;
            while let Some(f) = next.next_if(|f| f.0 < c.tr) {
                if f.0 > c.tl {
                    let s = c.fraction_at(f.0).max(s0);
                    if s > s0 {
                        pieces.push((Piece::Part { cell: k, s0, s1: s }, amount.scale(s - s0)));
                    }
                    s0 = s;
                }
                pieces.push(flat(f));
            }
            if s0 < 1.0 {
                pieces.push((Piece::Part { cell: k, s0, s1: 1.0 }, amount.scale(1.0 - s0)));
            }
        }
        pieces.extend(next.map(flat));

        let total = p.iter().fold(Amount::default(), |s, q| s.add(Amount::of(q)));
        let light_ends = flats.iter().filter(|f| f.1).fold(Amount::default(), |s, f| s.add(f.2));
        let bulk: Vec<BulkPart> = p
            .iter()
            .map(|q| BulkPart {
                tb: q.tb,
                moles: q.moles,
                volume: Amount::of(q).volume,
            })
            .collect();
        Ok(Self {
            cells,
            pieces,
            total,
            light_ends,
            end_span_max,
            molar_mass: total.mass / total.mole,
            sg: total.mass / total.volume,
            meabp: bulk::meabp(&bulk).ok_or(AssayError::Missing {
                what: "the mean average boiling point",
            })?,
        })
    }

    /// Light ends' share of the curve's material on a basis, percent.
    pub fn light_ends_percent(&self, basis: Basis) -> f64 {
        100.0 * self.light_ends.on(basis) / self.total.on(basis)
    }

    /// Which end cut a cell is (`None`: interior).
    pub fn end_of(&self, cell: usize) -> Option<CurveEnd> {
        match (cell == 0, cell + 1 == self.cells.len()) {
            (true, true) => Some(CurveEnd::Only),
            (true, false) => Some(CurveEnd::Light),
            (false, true) => Some(CurveEnd::Heavy),
            (false, false) => None,
        }
    }

    /// The cuts a point at `t` inside cell `k` lies between, when their Tb differ by more than the span limit or, for
    /// an interior cut, its own implied span is above it.
    fn gap_at(&self, k: usize, t: f64) -> Option<Gap> {
        let c = &self.cells[k];
        let (a, b) = if t < c.tb { (k.checked_sub(1)?, k) } else { (k, k + 1) };
        let (below, above) = (self.cells[a].tb, self.cells.get(b)?.tb);
        let wide = self.end_of(k).is_none() && c.tr - c.tl > self.end_span_max;
        (wide || above - below > self.end_span_max).then_some(Gap { below, above })
    }

    fn point_in(&self, piece: Piece, u: f64) -> CurvePoint {
        let (k, s0, s1) = match piece {
            Piece::Plateau { t, light_end } => {
                return CurvePoint::Inside {
                    t,
                    light_end,
                    gap: None,
                };
            }
            Piece::Part { cell, s0, s1 } => (cell, s0, s1),
        };
        let c = self.cells[k];
        let s = if u >= 1.0 { s1 } else { s0 + u * (s1 - s0) };
        let t = c.temperature(s);
        let gap = self.gap_at(k, t);
        let inside = CurvePoint::Inside {
            t,
            light_end: false,
            gap,
        };
        let Some(end) = self.end_of(k) else {
            return inside;
        };
        // The inner boundary is the interior curve's own point; the rest of an end cut is an estimate.
        match end {
            CurveEnd::Heavy if s <= 0.0 => return inside,
            CurveEnd::Light if s >= 1.0 => return inside,
            CurveEnd::Only => return CurvePoint::LeftOut { end },
            _ => {}
        }
        if c.tr - c.tl > self.end_span_max {
            return CurvePoint::LeftOut { end };
        }
        // Inner boundary T0, mean M, fraction f from the inner side: a rising curve has T <= T0 + (M - T0)/(1 - f)
        // at the heavy end, and the mirror image at the light end (D157 Q-I4).
        let (low, high) = match end {
            CurveEnd::Heavy => (Some(c.tl), (s < 1.0).then(|| c.tl + (c.tb - c.tl) / (1.0 - s))),
            _ => ((s > 0.0).then(|| c.tr - (c.tr - c.tb) / s), Some(c.tr)),
        };
        CurvePoint::End { t, end, low, high, gap }
    }

    /// The curve at `percent` distilled on `basis`; at a jump between two stretches, the mean of its two sides
    /// (Q-I3).
    pub fn at(&self, basis: Basis, percent: f64) -> Result<CurvePoint, AssayError> {
        if !(percent.is_finite() && (0.0..=100.0).contains(&percent)) {
            return Err(AssayError::Invalid {
                what: "percent distilled (0 to 100)",
                value: percent,
            });
        }
        let total = self.total.on(basis);
        let tol = AXIS_TOL * total;
        let x = percent / 100.0 * total;
        let mut x0 = 0.0;
        let last = self.pieces.len() - 1;
        for (i, (piece, a)) in self.pieces.iter().enumerate() {
            let w = a.on(basis);
            let x1 = x0 + w;
            if i == 0 && percent <= 0.0 {
                return Ok(self.point_in(*piece, 0.0));
            }
            if i == last {
                let u = if percent >= 100.0 {
                    1.0
                } else {
                    ((x - x0) / w).clamp(0.0, 1.0)
                };
                return Ok(self.point_in(*piece, u));
            }
            if x < x1 - tol {
                return Ok(self.point_in(*piece, ((x - x0) / w).clamp(0.0, 1.0)));
            }
            if x <= x1 + tol {
                let (a, b) = (self.point_in(*piece, 1.0), self.point_in(self.pieces[i + 1].0, 0.0));
                return Ok(match (a.temperature(), b.temperature()) {
                    (Some(ta), Some(tb)) if ta.total_cmp(&tb).is_ne() => CurvePoint::Inside {
                        t: 0.5 * (ta + tb),
                        light_end: matches!(a, CurvePoint::Inside { light_end: true, .. }),
                        gap: a.gap().or(b.gap()),
                    },
                    (None, Some(_)) => b,
                    (Some(_), Some(_)) if a.gap().is_none() && b.gap().is_some() => b,
                    _ => a,
                });
            }
            x0 = x1;
        }
        Err(AssayError::Missing {
            what: "a component to distil",
        })
    }

    /// Percent on `basis` distilled below the inner side of each cut boundary, with the boundary's temperature
    /// (the same boundaries on every basis; used by the basis-consistency check).
    pub fn boundaries(&self, basis: Basis) -> Vec<(f64, f64)> {
        let total = self.total.on(basis);
        let mut x = 0.0;
        let mut out = Vec::new();
        for (piece, a) in &self.pieces {
            x += a.on(basis);
            if let Piece::Part { cell, s1, .. } = piece
                && *s1 >= 1.0
                && cell + 1 < self.cells.len()
            {
                out.push((100.0 * x / total, self.cells[*cell].tr));
            }
        }
        out
    }
}
