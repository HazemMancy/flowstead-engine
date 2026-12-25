//! The measured viscosities of an assay correct its pseudo-components (D176; the method is `fs_transport::cut_viscosity::tuning`).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! What is matched is what `solve` reports: viscosity over density of the liquid of a PT flash of the whole sample at the measured
//! temperature and 101.325 kPa, in Peng-Robinson.

use crate::contract::{
    AssayRequest, AssayResult, Flowsheet, KinematicViscosityPoint, ViscosityCheck, ViscosityCorrectionPoint,
};
use fs_components::assay::Basis;
use fs_components::assay::blend::BlendResult;
use fs_transport::TransportComponent;
use fs_transport::cut_viscosity::tuning;

const P: f64 = 101_325.0;
/// Below it a crude may hold wax (D162), and a point be measured on a gel, K.
const T_WAX: f64 = 303.15;
/// Below it a single point of an oil of API 20 or above does not predict other temperatures better than none (V078), K.
const T_NO_GAIN: f64 = 288.15;
/// 95 % of 516 measured viscosities, at 15 C and above and above the pour point, of 284 crudes of API 20 and above lie within this factor
/// of the calculated one (ADIOS, D176).
const FAR_FROM_UNTUNED: f64 = 3.3;
/// The 5th and 95th percentile of the common slope factor over 291 pairs of measured points (ADIOS, D176).
const SLOPE_FACTORS: (f64, f64) = (0.70, 2.27);
/// A used point is returned within this, relative; further off is said.
const RETURNED: f64 = 1e-6;

/// The points must be numbers, each temperature once.
pub(super) fn check(points: &[KinematicViscosityPoint]) -> Result<(), String> {
    for (k, v) in points.iter().enumerate() {
        if !(v.temperature.is_finite() && v.temperature > 0.0 && v.value.is_finite() && v.value > 0.0) {
            return Err(format!(
                "assay: kinematic viscosity {} m2/s at {} K is not valid",
                v.value, v.temperature
            ));
        }
        if points[..k]
            .iter()
            .any(|o| o.temperature.to_bits() == v.temperature.to_bits())
        {
            return Err(format!("assay: two kinematic viscosities at {} K", v.temperature));
        }
    }
    Ok(())
}

/// The result as a flowsheet of one stream at `t`.
fn sample(out: &AssayResult, t: f64) -> Result<Flowsheet, String> {
    serde_json::from_value(serde_json::json!({
        "propertyPackage": "pr",
        "compounds": out.composition.keys().collect::<Vec<_>>(),
        "hypotheticals": out.hypotheticals,
        "objects": [{
            "id": "sample", "type": "material_stream",
            "specs": { "temperature": { "si": t }, "pressure": { "si": P }, "molarFlow": { "si": 1.0 } },
            "composition": out.composition
        }],
        "connections": [],
        "saturationFor": []
    }))
    .map_err(|e| format!("flowsheet: {e}"))
}

/// The liquid of the sample at a measured temperature.
struct Liquid {
    /// Mole fractions in the order of the composition's keys.
    x: Vec<f64>,
    density: f64,
    /// Mole fraction of the sample.
    fraction: Option<f64>,
    /// Pa s, or why not.
    viscosity: Result<f64, String>,
}

fn liquid(out: &AssayResult, t: f64) -> Result<Liquid, String> {
    let r = crate::solve(&sample(out, t)?);
    let o = r.objects.get("sample").ok_or("the sample was not solved")?;
    if let Some(e) = &o.error {
        return Err(e.clone());
    }
    let l =
        (o.phases.as_ref().and_then(|p| p.get("liquid1"))).ok_or("no liquid at this temperature and 101.325 kPa")?;
    let density = l.properties.get("density").copied().filter(|d| *d > 0.0);
    Ok(Liquid {
        x: (out.composition.keys())
            .map(|k| l.composition.get(k).copied().unwrap_or(0.0))
            .collect(),
        density: density.ok_or("the liquid has no density")?,
        fraction: l.properties.get("phaseMoleFraction").copied(),
        viscosity: l.properties.get("viscosity").copied().ok_or_else(|| {
            (l.reasons.get("viscosity")).map_or_else(|| "no liquid viscosity".to_string(), |r| r.text.clone())
        }),
    })
}

/// Corrects the pseudo-components of `out` to the measured `points` and reports each point; `assay` names the assay of a blend. A
/// viscosity never stops an assay: what cannot be used is said.
pub(super) fn use_points(points: &[KinematicViscosityPoint], assay: Option<&str>, out: &mut AssayResult) {
    if points.is_empty() {
        return;
    }
    let of = assay.map_or(String::new(), |n| format!("assay '{n}': "));
    let mut points = points.to_vec();
    points.sort_by(|a, b| a.temperature.total_cmp(&b.temperature));
    let liquids: Vec<Result<Liquid, String>> = points.iter().map(|v| liquid(out, v.temperature)).collect();
    let components = sample(out, points[0].temperature)
        .and_then(|fs| crate::build::build_model(&fs, &mut Vec::new()))
        .map(|m| m.transport_components);
    let untuned: Vec<Option<f64>> = (points.iter().zip(&liquids))
        .map(|(v, l)| {
            let (l, c) = (l.as_ref().ok()?, components.as_ref().ok()?);
            let mu = tuning::viscosity_of_cuts(c, v.temperature, P, &l.x).ok()?;
            Some(mu / l.density)
        })
        .collect();

    let tuned = components.and_then(|c| tuned(&points, &liquids, &c));
    let mut why_none = None;
    match &tuned {
        Ok(t) => {
            for (name, knots) in out.composition.keys().zip(&t.corrections) {
                if let Some(h) = out.hypotheticals.iter_mut().find(|h| h.name == *name) {
                    h.viscosity_correction = (knots.iter())
                        .map(|k| ViscosityCorrectionPoint {
                            temperature: k.0,
                            value: k.1,
                        })
                        .collect();
                }
            }
        }
        Err(why) => why_none = Some(why.clone()),
    }

    let heavy = out.specific_gravity > 141.5 / 151.5;
    let used = liquids.iter().filter(|l| l.is_ok()).count();
    for ((v, before), untuned) in points.iter().zip(&liquids).zip(untuned) {
        let mut c = ViscosityCheck {
            temperature: v.temperature,
            measured: v.value,
            engine: None,
            relative_difference: None,
            liquid_fraction: before.as_ref().ok().and_then(|l| l.fraction),
            untuned,
            used: why_none.is_none() && before.is_ok(),
            assay: assay.map(str::to_string),
            reason: (before.as_ref().err().cloned()).or_else(|| why_none.clone()),
        };
        // The calculated value as the caller gets it: from a new solve once the cuts are corrected.
        let after = if c.used { &liquid(out, v.temperature) } else { before };
        match after.as_ref().map(|l| (&l.viscosity, l.density)) {
            Ok((Ok(mu), rho)) => {
                let nu = mu / rho;
                c.engine = Some(nu);
                c.relative_difference = Some((nu - v.value) / v.value);
            }
            Ok((Err(why), _)) | Err(why) => {
                c.reason.get_or_insert_with(|| why.clone());
            }
        }
        let at = format!("{of}measured {:.4e} m2/s at {:.2} K", v.value, v.temperature);
        let calculated = untuned.map_or_else(
            || "without it the cut-by-cut method gives no value".to_string(),
            |u| format!("calculated without it {u:.4e} ({:+.1} %)", 100.0 * (u / v.value - 1.0)),
        );
        if !c.used {
            let why = c.reason.as_deref().unwrap_or("no reason known");
            out.warnings.push(format!(
                "bulk-viscosity-not-used: {at} is not used: {why}; {calculated} (D176)"
            ));
            out.viscosity_checks.push(c);
            continue;
        }
        out.warnings.push(format!(
            "bulk-viscosity-used: {at}: the pseudo-components are corrected to return it; {calculated} (D176)"
        ));
        if c.relative_difference.is_none_or(|d| d.abs() > RETURNED) {
            let got = c
                .engine
                .map_or_else(|| c.reason.clone().unwrap_or_default(), |e| format!("{e:.4e} m2/s"));
            out.warnings.push(format!(
                "bulk-viscosity-not-returned: {at}: with the correction the stream gives {got}, since not only the pseudo-components' \
                 viscosities enter there (D176)"
            ));
        }
        if c.liquid_fraction.is_some_and(|l| l < 1.0) {
            out.warnings.push(format!(
                "bulk-viscosity-two-phase: {at}: {:.1} mol % of the sample is vapour there in the calculation; the value is taken for the liquid \
                 (D176)",
                100.0 * (1.0 - c.liquid_fraction.unwrap_or(1.0))
            ));
        }
        if !heavy && used == 1 && v.temperature < T_NO_GAIN {
            out.warnings.push(format!(
                "bulk-viscosity-cold: {at}: a single point below {T_NO_GAIN} K does not predict the viscosity of an oil of API 20 or above at other \
                 temperatures better than no point (eight measured crudes, 0 and 15 C: a factor of 1.78 against 1.71), because wax may be forming \
                 even above the pour point; give a second point, or one at 30 C or above. The value is used as given (D176)"
            ));
        } else if v.temperature < T_WAX {
            out.warnings.push(format!(
                "bulk-viscosity-cold: {at}: below {T_WAX} K a crude can hold wax: the point may be measured below the pour point, as a gel; \
                 the value is used as given (D176)"
            ));
        }
        if let Some(u) =
            untuned.filter(|u| !heavy && (v.value / u > FAR_FROM_UNTUNED || u / v.value > FAR_FROM_UNTUNED))
        {
            out.warnings.push(format!(
                "bulk-viscosity-far: {at} differs from the calculated {u:.4e} m2/s by more than a factor of {FAR_FROM_UNTUNED}, within which 95 % \
                 of 516 measured points of crudes of API 20 and above lie: it may be measured below the pour point, as a gel, or be a typing \
                 error; the value is used as given (D176)"
            ));
        }
        out.viscosity_checks.push(c);
    }
    if let Ok(t) = &tuned {
        let used: Vec<f64> = (points.iter().zip(&liquids))
            .filter(|(_, l)| l.is_ok())
            .map(|(v, _)| v.temperature)
            .collect();
        for (pair, f) in used.windows(2).zip(&t.slope_factors) {
            if !(SLOPE_FACTORS.0..=SLOPE_FACTORS.1).contains(f) {
                out.warnings.push(format!(
                    "bulk-viscosity-slope: {of}between {} and {} K the measured viscosity falls {f:.2} times as steeply as calculated; 90 % of 291 \
                     measured pairs lie between {} and {}: wax, or a typing error, is possible; the values are used as given (D176)",
                    pair[0], pair[1], SLOPE_FACTORS.0, SLOPE_FACTORS.1
                ));
            }
        }
        out.methods.push(format!(
            "{of}viscosity: the pseudo-components' viscosities (Twu 1985, D166) are corrected to the measured ones: {} (D176)",
            if t.slope_factors.is_empty() {
                "one common multiplier on ln Z, each cut keeps its slope with temperature"
            } else {
                "every point is returned, one common factor on the slopes between neighbouring points, the calculated slopes outside them"
            }
        ));
    }
    say_it_travels(out);
}

/// A caller that drops the field loses the correction without a sign.
fn say_it_travels(out: &mut AssayResult) {
    const TRAVELS: &str = "viscosity-correction-on-hypotheticals: the measured viscosities act through viscosityCorrection of the \
                           hypotheticals: send it back with them, or streams of this oil are calculated without the measurements (D176)";
    let corrected = out.hypotheticals.iter().any(|h| !h.viscosity_correction.is_empty());
    if corrected && !out.warnings.iter().any(|w| w == TRAVELS) {
        out.warnings.push(TRAVELS.into());
    }
}

/// The corrections of the components for the points that have a liquid, or why there are none.
fn tuned(
    points: &[KinematicViscosityPoint],
    liquids: &[Result<Liquid, String>],
    components: &[TransportComponent],
) -> Result<tuning::Tuned, String> {
    for p in points.windows(2) {
        if !(p[1].value < p[0].value) {
            return Err(format!(
                "the measured points contradict each other: {:.4e} m2/s at {} K and {:.4e} at {} K, and a viscosity falls with temperature; \
                 none of the points is used",
                p[0].value, p[0].temperature, p[1].value, p[1].temperature
            ));
        }
    }
    let list: Vec<tuning::Point> = (points.iter().zip(liquids))
        .filter_map(|(v, l)| {
            let l = l.as_ref().ok()?;
            Some(tuning::Point {
                t: v.temperature,
                p: P,
                x: l.x.clone(),
                viscosity: v.value * l.density,
            })
        })
        .collect();
    if list.is_empty() {
        return Err("no measured point has a liquid".into());
    }
    tuning::tune(components, &list).map_err(|e| {
        format!(
            "the point at {} K cannot be returned: {}; none of the points is used",
            list[e.point].t, e.why
        )
    })
}

/// The corrections of a blend's cuts, from the measured viscosities given with its assays.
pub(super) fn blended(req: &AssayRequest, b: &BlendResult, out: &mut AssayResult) -> Result<(), String> {
    if req.blend.iter().all(|p| p.assay.kinematic_viscosities.is_empty()) {
        return Ok(());
    }
    // Each assay's cuts, corrected as the assay was cut for the blend.
    let mut parts: Vec<Vec<TransportComponent>> = Vec::new();
    for (p, r) in req.blend.iter().zip(&b.parts) {
        let name = p.assay.name.trim();
        let points = &p.assay.kinematic_viscosities;
        check(points).map_err(|e| format!("{e} (assay '{name}')"))?;
        let mut own = super::result(
            &[],
            (String::new(), Vec::new()),
            &[],
            Basis::Volume,
            r,
            p.assay.light_ends.keys(),
        );
        own.warnings.clear();
        own.methods.clear();
        use_points(points, Some(name), &mut own);
        let cuts = r.cuts.iter().zip(&own.hypotheticals).map(|(c, h)| {
            let mut t = TransportComponent::from_compound(&c.compound);
            (t.tb, t.sg) = (Some(c.tb), Some(c.sg));
            t.viscosity_correction = (h.viscosity_correction.iter())
                .map(|k| (k.temperature, k.value))
                .collect();
            t
        });
        parts.push(cuts.collect());
        out.viscosity_checks.append(&mut own.viscosity_checks);
        out.methods.append(&mut own.methods);
        out.warnings.extend(
            own.warnings
                .into_iter()
                .filter(|w| !w.starts_with("viscosity-correction-on-hypotheticals")),
        );
    }
    for (h, pieces) in out.hypotheticals.iter_mut().zip(&b.pieces) {
        let made_of: Vec<(f64, &TransportComponent)> =
            (pieces.iter()).map(|p| (p.volume, &parts[p.part][p.cut])).collect();
        h.viscosity_correction = tuning::merged(&made_of)
            .into_iter()
            .map(|(temperature, value)| ViscosityCorrectionPoint { temperature, value })
            .collect();
    }
    out.methods.push(
        "viscosity of a blend's cuts: that of the assays' cuts in each, blended by the Chevron index, with their corrections, less the same \
         without them, is added to the calculated one (D176)"
            .into(),
    );
    say_it_travels(out);
    Ok(())
}
