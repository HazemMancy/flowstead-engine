//! The stream keys of docs/M6-DESIGN.md 7.1 (D191): molar enthalpy, Cv, Cp/Cv, kinematic viscosity, standard liquid volume, bubble and dew
//! points.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Every key has a number or a reason (D20). The first five are made of values the stream already reports; only the bubble and dew
//! points need flashes. Task M6-1B moves this file behind the `Fluid` interface.

use crate::contract::{Flowsheet, MessageLevel, ObjectResult, Reason, ReasonCode, SolverMessage};
use crate::{Model, NO_FLOW, SINGLE_PHASE, message, reason};
use fs_components::ComponentSet;
use fs_flash::{FlashError, FlashOptions, SaturationOptions, SaturationResult, WaterDewOptions, WaterHandling};
use fs_thermo::density::ideal_liquid_density_60f;
use std::collections::{BTreeMap, BTreeSet};

type Numbers = BTreeMap<String, f64>;
type Reasons = BTreeMap<String, Reason>;

pub(crate) const BUBBLE_T: &str = "bubblePointTemperature";
pub(crate) const DEW_T: &str = "dewPointTemperature";
pub(crate) const BUBBLE_P: &str = "bubblePointPressure";
pub(crate) const DEW_P: &str = "dewPointPressure";
/// The four, in the order they are calculated.
pub(crate) const SATURATION: [&str; 4] = [BUBBLE_T, DEW_T, BUBBLE_P, DEW_P];

/// Ideal-liquid molar volume at 60 F of each compound, m3/mol; its name where the engine has no density for it.
pub(crate) fn std_molar_volumes(set: &ComponentSet) -> Vec<Result<f64, String>> {
    set.iter()
        .map(|c| match ideal_liquid_density_60f(c) {
            Some((rho, _)) => Ok(c.molar_mass.value / rho),
            None => Err(c.name.to_string()),
        })
        .collect()
}

/// `stdLiquidVolumeFlow` of `n` mol/s of composition `x`: `n sum x_i M_i / rho_i`, m3/s.
pub(crate) fn put_std_volume(
    props: &mut Numbers,
    reasons: &mut Reasons,
    volumes: &[Result<f64, String>],
    n: Option<f64>,
    x: &[f64],
) {
    const KEY: &str = "stdLiquidVolumeFlow";
    let Some(n) = n else {
        reasons.insert(KEY.into(), reason(ReasonCode::NotSpecified, NO_FLOW));
        return;
    };
    let mut v = 0.0;
    for (vi, &xi) in volumes.iter().zip(x) {
        if xi > 0.0 {
            match vi {
                Ok(vi) => v += xi * vi,
                Err(name) => {
                    reasons.insert(
                        KEY.into(),
                        reason(
                            ReasonCode::MissingData,
                            &format!("not calculated: {name} has no liquid density at 60 F"),
                        ),
                    );
                    return;
                }
            }
        }
    }
    props.insert(KEY.into(), n * v);
}

/// `massHeatCapacityCv` and `heatCapacityRatio` of a phase, J/(kg K) and -; `missing`: why the heat capacities are not calculated (D81).
pub(crate) fn put_cv(props: &mut Numbers, reasons: &mut Reasons, cp: f64, cv: f64, missing: Option<&str>) {
    for (key, v) in [("massHeatCapacityCv", cv), ("heatCapacityRatio", cp / cv)] {
        match missing {
            Some(why) => {
                reasons.insert(
                    key.into(),
                    reason(ReasonCode::MissingData, &format!("not calculated: {why}")),
                );
            }
            None if v.is_finite() && cv > 0.0 => {
                props.insert(key.into(), v);
            }
            None => {
                reasons.insert(
                    key.into(),
                    reason(ReasonCode::NotFinite, "not a finite number at this state"),
                );
            }
        }
    }
}

/// `kinematicViscosity` of a phase, m2/s, once its `viscosity` and `density` are written: their ratio, or the reason of the viscosity.
pub(crate) fn put_kinematic(props: &mut Numbers, reasons: &mut Reasons) {
    const KEY: &str = "kinematicViscosity";
    match (props.get("viscosity"), props.get("density")) {
        (Some(mu), Some(rho)) => {
            let nu = mu / rho;
            props.insert(KEY.into(), nu);
        }
        _ => {
            if let Some(r) = reasons.get("viscosity").cloned() {
                reasons.insert(KEY.into(), r);
            }
        }
    }
}

/// The keys that belong to one phase, as reasons of the overall stream.
pub(crate) fn overall_single_phase(reasons: &mut Reasons) {
    for k in ["massHeatCapacityCv", "heatCapacityRatio", "kinematicViscosity"] {
        reasons.insert(k.into(), reason(ReasonCode::SinglePhaseProperty, SINGLE_PHASE));
    }
}

/// Which streams `saturationFor` asks for, and a warning for each id that is none (D191).
pub(crate) fn requested(
    fs: &Flowsheet,
    solved: &BTreeSet<&str>,
    messages: &mut Vec<SolverMessage>,
) -> Option<BTreeSet<String>> {
    let list = fs.saturation_for.as_ref()?;
    for id in list {
        if !solved.contains(id.as_str()) {
            messages.push(message(
                MessageLevel::Warning,
                format!("saturationFor: '{id}' is not a solved material stream"),
                None,
            ));
        }
    }
    Some(list.iter().cloned().collect())
}

/// The four keys as `notRequested`.
pub(crate) fn not_requested(reasons: &mut Reasons) {
    for k in SATURATION {
        reasons.insert(
            k.into(),
            reason(
                ReasonCode::NotRequested,
                "not asked for: the stream is not in the request's saturationFor",
            ),
        );
    }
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

/// The stream a point is asked for, and what its own flash found.
struct Stream<'a> {
    t: f64,
    p: f64,
    z: &'a [f64],
    vapour: bool,
    liquids: usize,
}

impl Stream<'_> {
    /// Whether the stream's own state contradicts a point: with vapour and liquid at T and P, its dew temperature is not below T, its
    /// dew pressure not above P, its bubble pressure not below P. A bubble temperature above T is no contradiction: at high pressure
    /// heating can end the two-phase region in a liquid (methane 0.8, n-decane 0.2 at 27.58 MPa: 469.66 K; D191).
    fn contradicts(&self, key: &str, v: f64) -> bool {
        /// Relative room for a stream that lies on its own saturation line.
        const ROOM: f64 = 1e-6;
        self.vapour
            && self.liquids > 0
            && match key {
                BUBBLE_T => false,
                DEW_T => v < self.t * (1.0 - ROOM),
                BUBBLE_P => v < self.p * (1.0 - ROOM),
                _ => v > self.p * (1.0 + ROOM),
            }
    }
}

/// The water dew point of a wet stream where the vapour-fraction flash has none (it follows the hydrocarbon dew line), if the PT flash
/// confirms it: one phase just outside, more just inside (D191, Q2).
fn water_dew(model: &Model, s: &Stream<'_>, key: &str) -> Option<f64> {
    let wet = (0..s.z.len()).any(|i| s.z[i] > 0.0 && model.pkg.eos.constants(i).water);
    if !wet || model.water != WaterHandling::Rigorous {
        return None;
    }
    let o = WaterDewOptions::default();
    let phases = |t: f64, p: f64| {
        fs_flash::flash_pt(&model.pkg.eos, t, p, s.z, &FlashOptions::default())
            .ok()
            .map(|r| r.phases.len())
    };
    let (v, outside, inside) = if key == DEW_T {
        let t = fs_flash::water_dew_t(&model.pkg, s.p, s.z, model.water, &o).ok()?.dew.t;
        (t, phases(t * (1.0 + BESIDE), s.p), phases(t * (1.0 - BESIDE), s.p))
    } else {
        let p = fs_flash::water_dew_p(&model.pkg, s.t, s.z, model.water, &o).ok()?.dew.p;
        (p, phases(s.t, p * (1.0 - BESIDE)), phases(s.t, p * (1.0 + BESIDE)))
    };
    (outside == Some(1) && inside.is_some_and(|n| n >= 2) && !s.contradicts(key, v)).then_some(v)
}

/// Relative distance from a point at which the PT flash is asked whether it is one.
const BESIDE: f64 = 1e-4;

/// Whether the PT flash shows that a free-water point is none: the same number of phases just below and just above it. A pure fluid has one
/// on both sides of its saturation state and is not asked, and a refusal proves nothing.
fn refuted_free_water(model: &Model, s: &Stream<'_>, is_t: bool, v: f64) -> bool {
    if s.z.iter().filter(|x| **x > 0.0).count() < 2 {
        return false;
    }
    let phases = |f: f64| {
        let (t, p) = if is_t { (v * f, s.p) } else { (s.t, v * f) };
        fs_flash::flash_pt_water(&model.pkg, t, p, s.z, &FlashOptions::default(), model.water)
            .ok()
            .map(|r| r.phases.len())
    };
    matches!((phases(1.0 - BESIDE), phases(1.0 + BESIDE)), (Some(a), Some(b)) if a == b)
}

/// Why there is no number. The flash's own text is passed on unless the stream's state shows that it cannot hold.
fn absent(s: &Stream<'_>, key: &str, text: &str) -> String {
    let (what, given, _) = describe(key);
    if (key == BUBBLE_T || key == BUBBLE_P) && s.vapour && s.liquids > 1 {
        return format!(
            "no {what} calculated at this {given}: the stream has two liquids beside its vapour, and a bubble point with three \
             phases is not available"
        );
    }
    if s.vapour && s.liquids > 0 {
        return format!("no {what} found at this {given}, though the stream has vapour and liquid");
    }
    text.to_string()
}

/// The bubble and dew points of one solved stream (`r`), from its T, P and composition. Other solutions (D11) are info messages.
pub(crate) fn put_saturation(
    model: &Model,
    id: &str,
    (t, p, z): (f64, f64, &[f64]),
    r: &mut ObjectResult,
    messages: &mut Vec<SolverMessage>,
) {
    let has = |k: &str| r.phases.as_ref().is_some_and(|ph| ph.contains_key(k));
    let s = Stream {
        t,
        p,
        z,
        vapour: has("vapour"),
        liquids: ["liquid1", "liquid2", "liquid3"].into_iter().filter(|k| has(k)).count(),
    };
    let is_t = |key: &str| key == BUBBLE_T || key == DEW_T;
    type Point = Result<(f64, Vec<f64>), FlashError>;
    let rigorous = |key: &'static str, r: Result<SaturationResult, FlashError>| -> (&'static str, Point) {
        let of = |q: &fs_flash::SaturationPoint| if is_t(key) { q.t } else { q.p };
        (key, r.map(|r| (of(&r.primary), r.others.iter().map(of).collect())))
    };
    let points: Vec<(&'static str, Point)> = match model.water {
        WaterHandling::Rigorous => {
            let q = fs_flash::saturation_points(&model.pkg.eos, t, p, z, &SaturationOptions::default());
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
                let f = if is_t(key) {
                    fs_flash::flash_p_vf_free_water(&model.pkg, p, vf, z, &o).map(|f| f.t)
                } else {
                    fs_flash::flash_t_vf_free_water(&model.pkg, t, vf, z, &o).map(|f| f.p)
                };
                (key, f.map(|v| (v, Vec::new())))
            })
            .collect(),
    };
    for (key, point) in points {
        let (what, given, unit) = describe(key);
        let why = match point {
            Ok((v, _)) if model.water == WaterHandling::FreeWater && refuted_free_water(model, &s, is_t(key), v) => {
                format!(
                    "no {what} reported at this {given}: the free-water flash gave {v:.6} {unit}, but no phase appears or goes there"
                )
            }
            Ok((v, others)) if !s.contradicts(key, v) => {
                for o in others {
                    messages.push(message(
                        MessageLevel::Info,
                        format!("{key}: another {what} at the same {given} is at {o:.6} {unit} (the one reported follows D11)"),
                        Some(id),
                    ));
                }
                r.properties.insert(key.into(), v);
                continue;
            }
            Ok((v, _)) => format!(
                "no {what} reported at this {given}: the one found, {v:.6} {unit}, lies on the far side of the stream's own state \
                 ({t:.4} K, {p:.3} Pa, with vapour and liquid)"
            ),
            Err(e) => absent(&s, key, &e.to_string()),
        };
        if (key == DEW_T || key == DEW_P)
            && let Some(v) = water_dew(model, &s, key)
        {
            messages.push(message(
                MessageLevel::Info,
                format!("{key}: the water dew point; no hydrocarbon dew point is stable at this {given}"),
                Some(id),
            ));
            r.properties.insert(key.into(), v);
            continue;
        }
        r.reasons.insert(key.into(), reason(ReasonCode::OutOfRange, &why));
    }
}

/// The bubble and dew points of pure water by IAPWS-IF97 Region 4: one saturation line, so both are the same number.
pub(crate) fn put_saturation_if97(t: f64, p: f64, r: &mut ObjectResult) {
    use fs_thermo::if97;
    /// The critical point (IAPWS R7-97(2012), Eq. 26 to 28): the end of Region 4.
    const TC: f64 = 647.096;
    const PC: f64 = 22.064e6;
    let at_p = (p >= if97::psat_min() && p <= PC).then(|| if97::tsat(p));
    let at_t = (273.15..=TC).contains(&t).then(|| if97::psat(t));
    for (keys, v, why) in [
        (
            [BUBBLE_T, DEW_T],
            at_p,
            "no saturation state at this pressure: IAPWS-IF97 Region 4 runs from the triple point's 611 Pa to the critical 22.064 MPa",
        ),
        (
            [BUBBLE_P, DEW_P],
            at_t,
            "no saturation state at this temperature: IAPWS-IF97 Region 4 runs from 273.15 K to the critical 647.096 K",
        ),
    ] {
        for k in keys {
            match v {
                Some(v) => {
                    r.properties.insert(k.into(), v);
                }
                None => {
                    r.reasons.insert(k.into(), reason(ReasonCode::OutOfRange, why));
                }
            }
        }
    }
}
