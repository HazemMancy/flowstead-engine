//! Bubble and dew points of a solved stream by an equation of state (docs/M6-DESIGN.md 7.1; D191). For the stream's report only: no unit
//! asks for them.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use super::FluidState;
use super::eos::EosFluid;
use crate::notice::{Notice, NoticeCode, Reason, ReasonCode};
use crate::stream::PhaseKey;
use fs_flash::{FlashError, FlashOptions, SaturationOptions, SaturationResult, WaterDewOptions, WaterHandling};

pub const BUBBLE_T: &str = "bubblePointTemperature";
pub const DEW_T: &str = "dewPointTemperature";
pub const BUBBLE_P: &str = "bubblePointPressure";
pub const DEW_P: &str = "dewPointPressure";
/// The four, in the order they are calculated.
pub const SATURATION: [&str; 4] = [BUBBLE_T, DEW_T, BUBBLE_P, DEW_P];

/// One of [`SATURATION`] with its number, K or Pa, or the reason.
pub type Point = (&'static str, Result<f64, Reason>);

pub(super) fn is_temperature(key: &str) -> bool {
    key == BUBBLE_T || key == DEW_T
}

/// How a point of [`SATURATION`] is called in a message, what is given, and the unit of the value.
fn describe(key: &str) -> (&'static str, &'static str, &'static str) {
    match key {
        BUBBLE_T => ("bubble point", "pressure", "K"),
        DEW_T => ("dew point", "pressure", "K"),
        BUBBLE_P => ("bubble point", "temperature", "Pa"),
        _ => ("dew point", "temperature", "Pa"),
    }
}

/// Relative distance from a point at which the PT flash is asked whether it is one.
const BESIDE: f64 = 1e-4;

fn has_vapour(s: &FluidState) -> bool {
    s.phase(PhaseKey::Vapour).is_some()
}

fn liquids(s: &FluidState) -> usize {
    s.phases.iter().filter(|p| p.key != PhaseKey::Vapour).count()
}

/// Whether the stream's own state contradicts a point: with vapour and liquid at T and P, its dew temperature is not below T, its
/// dew pressure not above P, its bubble pressure not below P. A bubble temperature above T is no contradiction: at high pressure
/// heating can end the two-phase region in a liquid (methane 0.8, n-decane 0.2 at 27.58 MPa: 469.66 K; D191).
fn contradicts(s: &FluidState, key: &str, v: f64) -> bool {
    /// Relative room for a stream that lies on its own saturation line.
    const ROOM: f64 = 1e-6;
    has_vapour(s)
        && liquids(s) > 0
        && match key {
            BUBBLE_T => false,
            DEW_T => v < s.t * (1.0 - ROOM),
            BUBBLE_P => v < s.p * (1.0 - ROOM),
            _ => v > s.p * (1.0 + ROOM),
        }
}

/// Why there is no number. The flash's own text is passed on unless the stream's state shows that it cannot hold.
fn absent(s: &FluidState, key: &str, text: &str) -> String {
    let (what, given, _) = describe(key);
    if (key == BUBBLE_T || key == BUBBLE_P) && has_vapour(s) && liquids(s) > 1 {
        return format!(
            "no {what} calculated at this {given}: the stream has two liquids beside its vapour, and a bubble point with three \
             phases is not available"
        );
    }
    if has_vapour(s) && liquids(s) > 0 {
        return format!("no {what} found at this {given}, though the stream has vapour and liquid");
    }
    text.to_string()
}

impl EosFluid {
    /// The water dew point of a wet stream where the vapour-fraction flash has none (it follows the hydrocarbon dew line), if the PT
    /// flash confirms it: one phase just outside, more just inside (D191, Q2).
    fn wet_dew_point(&self, s: &FluidState, key: &str) -> Option<f64> {
        let (pkg, z) = (&self.pkg, &s.z);
        let wet = self.water_components().any(|i| z[i] > 0.0);
        if !wet || self.water != WaterHandling::Rigorous {
            return None;
        }
        let o = WaterDewOptions::default();
        let phases = |t: f64, p: f64| {
            fs_flash::flash_pt(&pkg.eos, t, p, z, &FlashOptions::default())
                .ok()
                .map(|r| r.phases.len())
        };
        let (v, outside, inside) = if key == DEW_T {
            let t = fs_flash::water_dew_t(pkg, s.p, z, self.water, &o).ok()?.dew.t;
            (t, phases(t * (1.0 + BESIDE), s.p), phases(t * (1.0 - BESIDE), s.p))
        } else {
            let p = fs_flash::water_dew_p(pkg, s.t, z, self.water, &o).ok()?.dew.p;
            (p, phases(s.t, p * (1.0 - BESIDE)), phases(s.t, p * (1.0 + BESIDE)))
        };
        (outside == Some(1) && inside.is_some_and(|n| n >= 2) && !contradicts(s, key, v)).then_some(v)
    }

    /// Whether the PT flash shows that a free-water point is none: the same number of phases just below and just above it. A pure fluid
    /// has one on both sides of its saturation state and is not asked, and a refusal proves nothing.
    fn refuted_free_water(&self, s: &FluidState, is_t: bool, v: f64) -> bool {
        if s.z.iter().filter(|x| **x > 0.0).count() < 2 {
            return false;
        }
        let phases = |f: f64| {
            let (t, p) = if is_t { (v * f, s.p) } else { (s.t, v * f) };
            fs_flash::flash_pt_water(&self.pkg, t, p, &s.z, &FlashOptions::default(), self.water)
                .ok()
                .map(|r| r.phases.len())
        };
        matches!((phases(1.0 - BESIDE), phases(1.0 + BESIDE)), (Some(a), Some(b)) if a == b)
    }

    /// The bubble and dew points of a stream, from its T, P and composition. Other solutions (D11) are info messages.
    pub fn saturation(&self, s: &FluidState) -> (Vec<Point>, Vec<Notice>) {
        let (t, p, z) = (s.t, s.p, &s.z[..]);
        type Found = Result<(f64, Vec<f64>), FlashError>;
        let rigorous = |key: &'static str, r: Result<SaturationResult, FlashError>| -> (&'static str, Found) {
            let of = |q: &fs_flash::SaturationPoint| if is_temperature(key) { q.t } else { q.p };
            (key, r.map(|r| (of(&r.primary), r.others.iter().map(of).collect())))
        };
        let found: Vec<(&'static str, Found)> = match self.water {
            WaterHandling::Rigorous => {
                let q = fs_flash::saturation_points(&self.pkg.eos, t, p, z, &SaturationOptions::default());
                vec![
                    rigorous(BUBBLE_T, q.bubble_t),
                    rigorous(DEW_T, q.dew_t),
                    rigorous(BUBBLE_P, q.bubble_p),
                    rigorous(DEW_P, q.dew_p),
                ]
            }
            // Of the whole stream, its free water included (D114).
            WaterHandling::FreeWater => SATURATION
                .into_iter()
                .map(|key| {
                    let vf = if key == BUBBLE_T || key == BUBBLE_P { 0.0 } else { 1.0 };
                    let o = FlashOptions::default();
                    let f = if is_temperature(key) {
                        fs_flash::flash_p_vf_free_water(&self.pkg, p, vf, z, &o).map(|f| f.t)
                    } else {
                        fs_flash::flash_t_vf_free_water(&self.pkg, t, vf, z, &o).map(|f| f.p)
                    };
                    (key, f.map(|v| (v, Vec::new())))
                })
                .collect(),
        };
        let mut notices = Vec::new();
        let mut say = |text: String| notices.push(Notice::info(NoticeCode::Saturation, text));
        let points = found
            .into_iter()
            .map(|(key, point)| {
                let (what, given, unit) = describe(key);
                let why = match point {
                    Ok((v, _))
                        if self.water == WaterHandling::FreeWater
                            && self.refuted_free_water(s, is_temperature(key), v) =>
                    {
                        format!(
                            "no {what} reported at this {given}: the free-water flash gave {v:.6} {unit}, but no phase appears or goes there"
                        )
                    }
                    Ok((v, others)) if !contradicts(s, key, v) => {
                        for o in others {
                            say(format!(
                                "{key}: another {what} at the same {given} is at {o:.6} {unit} (the one reported follows D11)"
                            ));
                        }
                        return (key, Ok(v));
                    }
                    Ok((v, _)) => format!(
                        "no {what} reported at this {given}: the one found, {v:.6} {unit}, lies on the far side of the stream's own state \
                         ({t:.4} K, {p:.3} Pa, with vapour and liquid)"
                    ),
                    Err(e) => absent(s, key, &e.to_string()),
                };
                if (key == DEW_T || key == DEW_P)
                    && let Some(v) = self.wet_dew_point(s, key)
                {
                    say(format!(
                        "{key}: the water dew point; no hydrocarbon dew point is stable at this {given}"
                    ));
                    return (key, Ok(v));
                }
                (key, Err(Reason::new(ReasonCode::OutOfRange, why)))
            })
            .collect();
        (points, notices)
    }
}
