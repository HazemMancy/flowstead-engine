//! Measured viscosities of a petroleum fluid carried by its pseudo-components (D176).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Each cut's line W = ln ln Z against ln T ([T85] Eqs. 17 to 22) gets a correction dW(T), kept with the cut as knots (T, dW): linear
//! in ln T between them, constant outside. Defined compounds keep their own viscosity.
//! - One measured point: one dW for every cut, a common multiplier on ln Z. The form is that of Motahhari (PhD thesis, Calgary 2013)
//!   Eq. 7.1, p. 151, and Ramos-Pallares (PhD thesis, Calgary 2017) sect. 7.8, p. 205: one multiplier on a viscosity parameter of all
//!   pseudo-components, from one point at 1 atm. On Twu's Z it is this project's arrangement; no constant is fitted.
//! - More: between neighbours the change of every cut's W is multiplied by one common factor above 0, so that every point is returned
//!   and no cut rises with T. Outside the points each cut keeps Twu's slope.

use super::{Blend, blend_ln, ln_v_of, ln_z, petroleum, twu_line};
use crate::liquid_viscosity::{HEAVY_OIL_DEFAULT_API_MIN, LiquidComponent};
use crate::{PhaseState, TransportComponent};
use fs_numerics::math;

/// Knots (T K, dW), T rising. Empty: no correction.
pub type Correction = Vec<(f64, f64)>;

/// The farthest a measured point below API 20 was tested one by one on several crudes, K (D176).
pub const TESTED_DISTANCE: f64 = 33.0;
/// Hotter than the measured points by more than this, K: warned (two crudes below API 20 at 60 and 61 K).
pub const HOT_WARN_DISTANCE: f64 = 60.0;
/// Colder than the measured points by more than this, K, an oil below API 20 is refused by the default method: the farthest tested, on two
/// crudes (60 and 61 K; the coordinator's choice).
pub const COLD_LIMIT: f64 = 60.0;
/// Least share of the petroleum volume that must carry measured viscosities for an oil below API 20: the coordinator's choice, not from
/// a source. Up to one minus this share a phase is treated as one without any.
pub const MEASURED_SHARE_MIN: f64 = 0.9;

/// dW at `t`.
pub fn correction_at(knots: &[(f64, f64)], t: f64) -> f64 {
    let Some(first) = knots.first() else { return 0.0 };
    if t <= first.0 {
        return first.1;
    }
    for k in knots.windows(2) {
        let ((t0, w0), (t1, w1)) = (k[0], k[1]);
        if t <= t1 {
            return w0 + (w1 - w0) * (math::ln(t / t0) / math::ln(t1 / t0));
        }
    }
    knots[knots.len() - 1].1
}

/// ln cSt of a corrected cut.
pub(super) fn corrected_ln_v(tb: f64, sg: f64, t: f64, knots: &[(f64, f64)]) -> f64 {
    ln_v_of(math::exp(twu_line(tb, sg, false).at(t) + correction_at(knots, t)))
}

/// W of a cut, its correction in it.
fn line_at(c: &TransportComponent, t: f64) -> Option<f64> {
    Some(twu_line(c.tb?, c.sg?, false).at(t) + correction_at(&c.viscosity_correction, t))
}

/// Is a given correction usable: finite, T rising, and the viscosity of the cut falling with T everywhere?
pub fn check(tb: f64, sg: f64, knots: &[(f64, f64)]) -> Result<(), String> {
    if knots.iter().any(|k| !(k.0.is_finite() && k.0 > 0.0 && k.1.is_finite())) {
        return Err("a temperature or value is not valid".into());
    }
    let line = twu_line(tb, sg, false);
    for k in knots.windows(2) {
        if !(k[1].0 > k[0].0) {
            return Err(format!(
                "the temperatures do not rise ({} K, then {} K)",
                k[0].0, k[1].0
            ));
        }
        if !(line.at(k[1].0) + k[1].1 < line.at(k[0].0) + k[0].1) {
            return Err(format!(
                "with it the viscosity does not fall from {} to {} K",
                k[0].0, k[1].0
            ));
        }
    }
    Ok(())
}

/// A measured viscosity: the phase it belongs to (mole fractions `x`) and its value, Pa s.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    pub t: f64,
    pub p: f64,
    pub x: Vec<f64>,
    pub viscosity: f64,
}

/// The corrections of all components (empty for defined compounds), and per pair of neighbouring points the common factor on the slopes.
#[derive(Debug, Clone, PartialEq)]
pub struct Tuned {
    pub corrections: Vec<Correction>,
    pub slope_factors: Vec<f64>,
}

/// Why the points cannot be used: `point` is the index of the one that fails (with the one before it, unless it is the first).
#[derive(Debug, Clone, PartialEq)]
pub struct NotTuned {
    pub point: usize,
    pub why: String,
}

/// Viscosity, Pa s, by the cut-by-cut method whatever the API gravity, with the components' corrections.
pub fn viscosity_of_cuts(components: &[TransportComponent], t: f64, p: f64, x: &[f64]) -> Result<f64, String> {
    let liquid: Vec<LiquidComponent> = components
        .iter()
        .map(|c| LiquidComponent {
            tc: c.tc,
            pc: c.pc,
            molar_mass: c.molar_mass,
            vc: c.vc,
        })
        .collect();
    // The method takes no density.
    let state = PhaseState {
        t,
        p,
        x,
        components,
        density: 1.0,
        molar_mass: 1.0,
    };
    petroleum(&state, &liquid).map(|v| v.value).map_err(|e| e.text())
}

/// The correction that returns `points` (T rising), on top of the one the components already carry.
pub fn tune(components: &[TransportComponent], points: &[Point]) -> Result<Tuned, NotTuned> {
    /// Largest |dW| tried: ln Z times or over 20.
    const DW_MAX: f64 = 3.0;
    /// Largest and smallest slope factor tried.
    const FACTOR: (f64, f64) = (1e-6, 64.0);
    let cut = |c: &TransportComponent| c.hypothetical && c.tb.is_some() && c.sg.is_some();
    // ln(calculated / measured) of point `j` with `dw(i)` added to the W that component i has at its temperature.
    let error = |j: usize, dw: &dyn Fn(usize) -> f64| -> Result<f64, NotTuned> {
        let pt = &points[j];
        let mut c = components.to_vec();
        for (i, c) in c.iter_mut().enumerate().filter(|(_, c)| cut(c)) {
            c.viscosity_correction = vec![(pt.t, correction_at(&c.viscosity_correction, pt.t) + dw(i))];
        }
        viscosity_of_cuts(&c, pt.t, pt.p, &pt.x)
            .map(|v| math::ln(v / pt.viscosity))
            .map_err(|why| NotTuned { point: j, why })
    };
    let w = |i: usize, t: f64| line_at(&components[i], t).unwrap_or(0.0);
    if !components.iter().any(cut) {
        return Err(NotTuned {
            point: 0,
            why: "the sample has no pseudo-component".into(),
        });
    }
    // dW added at each point, per component.
    let mut added: Vec<Vec<f64>> = Vec::new();
    let mut slope_factors = Vec::new();
    for (j, pt) in points.iter().enumerate() {
        if j == 0 {
            let e0 = error(0, &|_| 0.0)?;
            let sign = if e0 > 0.0 { -1.0 } else { 1.0 };
            let root = find(e0, sign * 0.05, sign * DW_MAX, |k| error(0, &|_| k))?.ok_or_else(|| NotTuned {
                point: 0,
                why: "no correction of the cuts gives a viscosity so far from the calculated one".into(),
            })?;
            added.push(vec![root; components.len()]);
            continue;
        }
        let t0 = points[j - 1].t;
        let before = added[j - 1].clone();
        let dw = |f: f64, i: usize| before[i] + (f - 1.0) * (w(i, pt.t) - w(i, t0));
        let none = NotTuned {
            point: j,
            why: format!("the viscosity does not fall enough from {t0} to {} K", pt.t),
        };
        // A larger factor is a steeper fall.
        if !(error(j, &|i| dw(FACTOR.0, i))? > 0.0) {
            return Err(none);
        }
        let e1 = error(j, &|i| dw(1.0, i))?;
        let (step, end) = if e1 > 0.0 {
            (0.5, FACTOR.1 - 1.0)
        } else {
            (-0.5, FACTOR.0 - 1.0)
        };
        let root = find(e1, step, end, |d| error(j, &|i| dw(1.0 + d, i)))?.ok_or_else(|| NotTuned {
            point: j,
            why: format!("the viscosity falls too steeply from {t0} to {} K", pt.t),
        })?;
        slope_factors.push(1.0 + root);
        added.push((0..components.len()).map(|i| dw(1.0 + root, i)).collect());
    }
    // The knots of a component: its own and the points.
    let corrections = components
        .iter()
        .enumerate()
        .map(|(i, c)| {
            if !cut(c) {
                return Vec::new();
            }
            let add = |t: f64| -> f64 {
                let after = points.iter().position(|p| t <= p.t);
                match after {
                    Some(0) => added[0][i],
                    Some(j) if t.to_bits() != points[j].t.to_bits() => {
                        added[j - 1][i] + (slope_factors[j - 1] - 1.0) * (w(i, t) - w(i, points[j - 1].t))
                    }
                    Some(j) => added[j][i],
                    None => added[points.len() - 1][i],
                }
            };
            let ts = points
                .iter()
                .map(|p| p.t)
                .chain(c.viscosity_correction.iter().map(|k| k.0));
            knots_at(ts, |t| correction_at(&c.viscosity_correction, t) + add(t))
        })
        .collect();
    Ok(Tuned {
        corrections,
        slope_factors,
    })
}

/// Knots at the temperatures `ts`, each once, rising.
fn knots_at(ts: impl Iterator<Item = f64>, f: impl Fn(f64) -> f64) -> Correction {
    let mut ts: Vec<f64> = ts.collect();
    ts.sort_by(f64::total_cmp);
    ts.dedup_by(|a, b| a.to_bits() == b.to_bits());
    ts.into_iter().map(|t| (t, f(t))).collect()
}

/// Root of `f` (monotone, value `f0` at 0) from 0 towards `end`, in steps that double from `step`; `None` without one. Far from the
/// root the blend can leave the numbers: a value that is not finite, or moves away again, is taken as past the root.
fn find(f0: f64, step: f64, end: f64, f: impl Fn(f64) -> Result<f64, NotTuned>) -> Result<Option<f64>, NotTuned> {
    if f0 == 0.0 {
        return Ok(Some(0.0));
    }
    let past = |v: f64, last: f64| !v.is_finite() || (v > 0.0) != (f0 > 0.0) || v.abs() > last.abs();
    let (mut near, mut last, mut far) = (0.0, f0, step);
    loop {
        far = if far.abs() >= end.abs() { end } else { far };
        let v = f(far)?;
        if v == 0.0 {
            return Ok(Some(far));
        }
        if past(v, last) {
            break;
        }
        if far.to_bits() == end.to_bits() {
            return Ok(None);
        }
        (near, last, far) = (far, v, 2.0 * far);
    }
    for _ in 0..200 {
        let m = 0.5 * (near + far);
        if m.to_bits() == near.to_bits() || m.to_bits() == far.to_bits() {
            break;
        }
        let v = f(m)?;
        if past(v, last) {
            far = m;
        } else {
            (near, last) = (m, v);
        }
    }
    Ok(Some(near))
}

/// W whose viscosity by [T85] Eq. 19 is `ln_v`. Eq. 18 gives it too, but the two are inverse to about 1e-3 only, so it is the start.
fn w_of(ln_v: f64) -> f64 {
    let start = math::ln(ln_z(ln_v));
    let (mut lo, mut hi) = (start - 0.1, start + 0.1);
    loop {
        let m = 0.5 * (lo + hi);
        if !(m > lo && m < hi) {
            return m;
        }
        if ln_v_of(math::exp(m)) < ln_v {
            lo = m;
        } else {
            hi = m;
        }
    }
}

/// The correction of a pseudo-component that stands for several, `pieces` of (volume, component), as a blend of assays makes them: at
/// each of their knots W of their Chevron blend with the corrections less W of it without. Empty when no piece has one.
pub fn merged(pieces: &[(f64, &TransportComponent)]) -> Correction {
    let knots = pieces
        .iter()
        .flat_map(|(_, c)| c.viscosity_correction.iter().map(|k| k.0));
    knots_at(knots, |t| {
        let blend = |with: bool| {
            let parts: Vec<(f64, f64, f64)> = pieces
                .iter()
                .filter_map(|(v, c)| {
                    let own = if with {
                        0.0
                    } else {
                        correction_at(&c.viscosity_correction, t)
                    };
                    Some((*v, *v, ln_v_of(math::exp(line_at(c, t)? - own))))
                })
                .collect();
            w_of(blend_ln(Blend::Chevron, &parts))
        };
        blend(true) - blend(false)
    })
}

/// The measured viscosities behind the petroleum part of a phase.
#[derive(Debug, Clone, PartialEq)]
pub struct Measured {
    t: f64,
    /// Per corrected cut: its share of the petroleum volume, its coldest and hottest measured temperature, K.
    cuts: Vec<(f64, f64, f64)>,
    /// Share of the petroleum volume that is corrected.
    share: f64,
    /// SG of the rest.
    rest_sg: Option<f64>,
}

impl Measured {
    /// `None` when no pseudo-component present carries a correction.
    pub fn of(state: &PhaseState) -> Option<Self> {
        let (mut cuts, mut all, mut with, mut rest) = (Vec::new(), 0.0, 0.0, (0.0, 0.0));
        for (x, c) in state.x.iter().zip(state.components) {
            let (true, Some(sg)) = (c.hypothetical && *x > 0.0, c.sg) else {
                continue;
            };
            let mass = x * c.molar_mass;
            let volume = mass / sg;
            all += volume;
            match (c.viscosity_correction.first(), c.viscosity_correction.last()) {
                (Some(a), Some(b)) => {
                    with += volume;
                    cuts.push((volume, a.0, b.0));
                }
                _ => rest = (rest.0 + mass, rest.1 + volume),
            }
        }
        cuts.iter_mut().for_each(|c| c.0 /= all);
        (!cuts.is_empty()).then(|| Self {
            t: state.t,
            cuts,
            share: with / all,
            rest_sg: (rest.1 > 0.0).then(|| rest.0 / rest.1),
        })
    }

    /// Are measured viscosities behind (nearly) all of the petroleum?
    pub(crate) fn covers(&self) -> bool {
        self.share >= MEASURED_SHARE_MIN
    }

    /// How far the state is hotter and colder than the measured points, K: the farthest corrected cut.
    fn distances(&self) -> (f64, f64) {
        let far = |f: &dyn Fn(&(f64, f64, f64)) -> f64| self.cuts.iter().map(f).fold(0.0, f64::max);
        (far(&|c| self.t - c.2), far(&|c| c.1 - self.t))
    }

    /// Below API 20: may the default method answer (true), is the phase one without measured viscosities to speak of (false), or why
    /// is it refused?
    pub(crate) fn answers_heavy_oil(&self, t: f64) -> Result<bool, String> {
        let reached: f64 = (self.cuts.iter())
            .filter(|c| c.1 - t <= COLD_LIMIT)
            .fold(0.0, |s, c| s + c.0);
        let light_rest = self
            .rest_sg
            .is_some_and(|sg| 141.5 / sg - 131.5 >= HEAVY_OIL_DEFAULT_API_MIN);
        if reached >= MEASURED_SHARE_MIN || (light_rest && self.share - reached <= 1.0 - MEASURED_SHARE_MIN) {
            return Ok(true);
        }
        if self.share <= 1.0 - MEASURED_SHARE_MIN {
            return Ok(false);
        }
        let colder = self.distances().1;
        Err(if colder > COLD_LIMIT {
            format!(
                "it is {colder:.0} K colder than the coldest measured temperature, and beyond {COLD_LIMIT} K nothing was tested while \
                 the viscosity rises steeply"
            )
        } else {
            format!(
                "only {:.0} % of the petroleum volume carries measured viscosities; {:.0} % is needed",
                self.share * 100.0,
                MEASURED_SHARE_MIN * 100.0
            )
        })
    }

    /// What the user should know about a value with these corrections.
    pub(super) fn messages(&self, name: &str, heavy: bool, warnings: &mut Vec<String>, info: &mut Vec<String>) {
        let lo = self.cuts.iter().map(|c| c.1).fold(f64::INFINITY, f64::min);
        let hi = self.cuts.iter().map(|c| c.2).fold(0.0, f64::max);
        let at = if hi > lo {
            format!("{lo:.1} to {hi:.1} K")
        } else {
            format!("{lo:.1} K")
        };
        let tested = if heavy {
            "on 33 measured crudes below API 20 one point gave the viscosity at others, up to 33 K away, within a factor of 1.5 in 94 % of 85 cases"
        } else {
            "on 231 measured crudes of API 20 and above, above their pour points, one point gave the viscosity at others, up to 33 K away, within a \
             factor of 1.5 in 88 % and of 2 in 94 % of 769 cases"
        };
        info.push(format!(
            "{name}: each cut from its boiling point and specific gravity (Twu 1985), corrected to the viscosity measured at {at}, blended by \
             the Chevron index; {tested} (D176)"
        ));
        if self.share < 1.0 - 1e-9 {
            warnings.push(format!(
                "{name}: measured viscosities are behind {:.1} % of the petroleum volume; the rest is calculated without any",
                self.share * 100.0
            ));
        }
        let (hotter, colder) = self.distances();
        if hotter > HOT_WARN_DISTANCE {
            warnings.push(format!(
                "{name}: {hotter:.0} K hotter than the hottest measured temperature; tested to 33 K, and at 60 to 90 K on a few crudes (all within \
                 a factor of 2)"
            ));
        } else if hotter > TESTED_DISTANCE {
            info.push(format!(
                "{name}: {hotter:.0} K hotter than the hottest measured temperature; tested to 33 K, and at 60 K and more on a few crudes"
            ));
        }
        if colder > TESTED_DISTANCE {
            warnings.push(format!(
                "{name}: {colder:.0} K colder than the coldest measured temperature, where the viscosity rises steeply and wax can form; below API 20 it \
                 was tested to 33 K on 4 crudes and at 60 K on 2, not between"
            ));
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::float_cmp)]
mod tests {
    use super::*;

    fn cut(tb: f64, sg: f64, correction: Correction) -> TransportComponent {
        let mut c = TransportComponent::from_compound(fs_components::Database::builtin().find("n-decane").unwrap());
        (c.hypothetical, c.tb, c.sg, c.viscosity_correction) = (true, Some(tb), Some(sg), correction);
        c
    }

    #[test]
    fn w_of_is_the_inverse_of_the_equation_used() {
        for k in 0..60 {
            let l = -1.2 + 0.5 * f64::from(k);
            assert!(
                (ln_v_of(math::exp(w_of(l))) - l).abs() < 1e-12 * l.abs().max(1.0),
                "{l}"
            );
        }
    }

    #[test]
    fn knots() {
        let k = [(300.0, 0.1), (400.0, 0.3)];
        assert_eq!((correction_at(&k, 200.0), correction_at(&k, 300.0)), (0.1, 0.1));
        assert_eq!((correction_at(&k, 400.0), correction_at(&k, 900.0)), (0.3, 0.3));
        assert!((correction_at(&k, 120_000_f64.sqrt()) - 0.2).abs() < 1e-14);
        assert_eq!(correction_at(&[], 300.0), 0.0);
        assert_eq!(
            merged(&[(1.0, &cut(500.0, 0.8, vec![])), (2.0, &cut(600.0, 0.9, vec![]))]),
            vec![]
        );
    }

    /// Below API 20: who gets an answer from the default method, by the share of the petroleum with measured viscosities behind it.
    #[test]
    fn heavy_oil_by_share() {
        let known = |sg| cut(800.0, sg, vec![(330.0, 0.1)]);
        let answers = |x: f64, a: TransportComponent, b: TransportComponent, t: f64| {
            let c = [a, b];
            // Equal molar masses: volumes in proportion to x / SG.
            let state = PhaseState {
                t,
                p: 1e5,
                x: &[x, 1.0 - x],
                components: &c,
                density: 900.0,
                molar_mass: 0.14,
            };
            Measured::of(&state).map(|m| m.answers_heavy_oil(t))
        };
        let (heavy, light) = (cut(850.0, 1.0, vec![]), cut(500.0, 0.85, vec![]));
        assert_eq!(answers(1.0, known(1.0), heavy.clone(), 330.0), Some(Ok(true)));
        assert_eq!(answers(0.91, known(1.0), heavy.clone(), 330.0), Some(Ok(true)));
        assert!(answers(0.89, known(1.0), heavy.clone(), 330.0).unwrap().is_err());
        assert!(answers(0.11, known(1.0), heavy.clone(), 330.0).unwrap().is_err());
        // A trace does not take the present answer away.
        assert_eq!(answers(0.09, known(1.0), heavy.clone(), 330.0), Some(Ok(false)));
        assert_eq!(answers(0.0, known(1.0), heavy, 330.0), None);
        // The rest alone is one the method takes.
        assert_eq!(answers(0.5, known(1.0), light.clone(), 330.0), Some(Ok(true)));
        // Colder than the points.
        assert_eq!(
            answers(1.0, known(1.0), light.clone(), 330.0 - COLD_LIMIT),
            Some(Ok(true))
        );
        assert!(answers(1.0, known(1.0), light, 329.0 - COLD_LIMIT).unwrap().is_err());
    }
}
