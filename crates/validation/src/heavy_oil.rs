//! V073 (D162): the Pedersen liquid viscosity of characterised petroleum fluids, with the heavy-oil correlation of
//! Pedersen et al. 2024 sect. 10.1.2, against measured oils.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::fluids_in_use::{Source, api_fluid, package_of};
use crate::targets::Outputs;
use fs_flash::{FlashOptions, flash_pt};
use fs_numerics::math;
use fs_transport::liquid_viscosity::{
    HeavyOilForm, LiquidComponent, LiquidViscosityError, ViscosityPart, heavy_oil, pedersen_characterised,
    pedersen_cs_unbounded,
};
use fs_transport::{LiquidViscosity, PhaseKind, PhaseState, TransportComponent, TransportConfig, viscosity};
use serde::Deserialize;
use serde_json::{Value, json};

/// The two forms by name, with their key in the outputs.
const FORMS: [(&str, HeavyOilForm, LiquidViscosity); 2] = [
    (
        "pedersen2024",
        HeavyOilForm::Pedersen2024,
        LiquidViscosity::PedersenCsPedersen2024,
    ),
    (
        "lindeloff2004",
        HeavyOilForm::Lindeloff2004,
        LiquidViscosity::PedersenCsLindeloff2004,
    ),
];

/// One state: T K, P Pa and, when known, the measured viscosity, mPa s.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Point {
    t: f64,
    p: f64,
    #[serde(default)]
    measured: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct HeavyInput {
    fluid: Source,
    package: String,
    /// The whole fluid taken as one liquid (a dead crude); otherwise flashed at T, P.
    single_liquid: bool,
    /// Keep only the components boiling at or above this, K: a residue of the crude. Its states may be outside the
    /// range the engine takes, so the correlation itself is evaluated (`heavy_only`) and compared.
    #[serde(default)]
    residue_from: Option<f64>,
    points: Vec<Point>,
}

/// RMS, bias and largest |ln ratio| of calculated / measured.
#[derive(Default)]
struct Score {
    logs: Vec<f64>,
}

impl Score {
    fn add(&mut self, ratio: f64) {
        self.logs.push(math::ln(ratio));
    }

    fn mean(&self, f: impl Fn(f64) -> f64) -> f64 {
        self.logs.iter().map(|l| f(*l)).fold(0.0, |a, b| a + b) / self.logs.len() as f64
    }

    /// `rms_factor`, `bias_factor` (geometric mean) and `worst_factor`, each keyed by `key`.
    fn write(&self, key: &str, out: &mut Outputs) {
        if self.logs.is_empty() {
            return;
        }
        out.insert(format!("rms_factor({key})"), self.rms());
        out.insert(format!("bias_factor({key})"), math::exp(self.mean(|l| l)));
        let worst = self.logs.iter().fold(0.0_f64, |a, l| a.max(l.abs()));
        out.insert(format!("worst_factor({key})"), math::exp(worst));
    }

    fn rms(&self) -> f64 {
        math::exp(self.mean(|l| l * l).sqrt())
    }
}

/// Per state `(T, P)`: `t0`, the methane reference temperature, K; `cs_weight`, 1 for corresponding states, 0 for the
/// heavy-oil correlation; `mn` and `mw_over_mn` of the oil phase; `pseudo_sg` and `pseudo_watson_k`, SG 60 F / 60 F and
/// Watson K (MeABP) of its pseudo-components. Per state and form: `viscosity`, mPa s, by
/// `fs_transport::viscosity`; with a measured value `ratio`, calculated / measured, and `factor`, the larger of it and
/// its inverse. Per form the [`Score`]. `min_pseudo_mass_fraction`: least mass fraction of pseudo-components in the
/// oil phases. `default_gives_a_value`: 1, or 0 where the default method refuses. A state a named form refuses gives `refused` = 1; for a residue `heavy_only` is the correlation alone,
/// and the ratios are its. The oil phase of a flash is the one of largest molar mass, not the one labelled liquid (D163).
pub fn viscosity_of_oil(input: &Value) -> Result<Outputs, String> {
    let inp = HeavyInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut f = api_fluid(&inp.fluid, &inp.package)?;
    let pkg = package_of(&f)?;
    if let Some(from) = inp.residue_from {
        for (z, c) in f.z.iter_mut().zip(pkg.set.iter()) {
            if c.tb.is_none_or(|tb| tb.value < from) {
                *z = 0.0;
            }
        }
        let s: f64 = f.z.iter().sum();
        if s <= 0.0 {
            return Err(format!("nothing boils above {from} K"));
        }
        f.z.iter_mut().for_each(|z| *z /= s);
    }
    let comps: Vec<TransportComponent> = pkg.set.iter().map(TransportComponent::from_compound).collect();
    let lc: Vec<LiquidComponent> = comps
        .iter()
        .map(|c| LiquidComponent {
            tc: c.tc,
            pc: c.pc,
            molar_mass: c.molar_mass,
            vc: c.vc,
        })
        .collect();
    let mass = |x: &[f64]| -> f64 { x.iter().zip(&comps).map(|(a, c)| a * c.molar_mass).sum() };
    let mut out = Outputs::new();
    let mut scores: [Score; 2] = Default::default();
    let mut least = 1.0_f64;
    for pt in &inp.points {
        let (t, p) = (pt.t, pt.p);
        let at = format!("T {t} K, P {p} Pa");
        let x = if inp.single_liquid {
            f.z.clone()
        } else {
            let r = flash_pt(&pkg.eos, t, p, &f.z, &FlashOptions::default()).map_err(|e| format!("{at}: {e:?}"))?;
            r.phases
                .iter()
                .map(|ph| &ph.x)
                .max_by(|a, b| mass(a).total_cmp(&mass(b)))
                .ok_or("no phase")?
                .clone()
        };
        let m = mass(&x);
        let pseudo: f64 = x
            .iter()
            .zip(&comps)
            .filter(|(_, c)| c.hypothetical)
            .map(|(a, c)| a * c.molar_mass)
            .sum();
        least = least.min(pseudo / m);
        let m2: f64 = x.iter().zip(&comps).map(|(a, c)| a * c.molar_mass * c.molar_mass).sum();
        out.insert(format!("mn({at})"), m * 1e3);
        out.insert(format!("mw_over_mn({at})"), m2 / (m * m));
        let st = PhaseState {
            t,
            p,
            x: &x,
            components: &comps,
            // Not read by this method (D144 Q4).
            density: 1.0,
            molar_mass: m,
        };
        if let Some((sg, k)) = st.pseudo_gravity_and_watson_k() {
            out.insert(format!("pseudo_sg({at})"), sg);
            out.insert(format!("pseudo_watson_k({at})"), k);
        }
        let default = viscosity(&TransportConfig::default(), PhaseKind::Liquid, &st);
        out.insert(
            format!("default_gives_a_value({at})"),
            f64::from(u8::from(default.is_ok())),
        );
        for ((name, form, method), score) in FORMS.iter().zip(&mut scores) {
            let key = format!("{name}, {at}");
            let cfg = TransportConfig {
                liquid_viscosity: *method,
                ..Default::default()
            };
            let mu = match pedersen_characterised(*form, t, p, &x, &lc, None) {
                Ok(d) => {
                    let v = viscosity(&cfg, PhaseKind::Liquid, &st).map_err(|e| format!("{at}: {}", e.text()))?;
                    if d.value.to_bits() != v.value.to_bits() {
                        return Err(format!("{at}: the phase did not take the characterised-fluid scheme"));
                    }
                    out.insert(format!("viscosity({key})"), v.value * 1e3);
                    out.insert(format!("t0({at})"), d.t0);
                    let w = match d.part {
                        ViscosityPart::CorrespondingStates => 1.0,
                        ViscosityPart::Blend { cs_weight } => cs_weight,
                        ViscosityPart::HeavyOil => 0.0,
                    };
                    out.insert(format!("cs_weight({at})"), w);
                    v.value * 1e3
                }
                Err(LiquidViscosityError::HeavyOilOutOfRange { t0, .. }) if inp.residue_from.is_some() => {
                    out.insert(format!("refused({at})"), 1.0);
                    out.insert(format!("t0({at})"), t0);
                    let h = heavy_oil(*form, t, p, &x, &lc).map_err(|e| e.text())? * 1e3;
                    out.insert(format!("heavy_only({key})"), h);
                    h
                }
                Err(e) => return Err(format!("{at}: {}", e.text())),
            };
            if let Some(e) = pt.measured {
                out.insert(format!("ratio({key})"), mu / e);
                out.insert(format!("factor({key})"), (mu / e).max(e / mu));
                score.add(mu / e);
            }
        }
    }
    for ((name, ..), score) in FORMS.iter().zip(&scores) {
        score.write(name, &mut out);
    }
    out.insert("min_pseudo_mass_fraction".into(), least);
    Ok(out)
}

/// A stabilised oil known by its molar mass, g/mol, and density at 15 C, kg/m3 ([R93] Tables I and VI).
#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct StabilisedOil {
    name: String,
    mw: f64,
    rho15: f64,
    /// (T K, measured mPa s) at 1 atm.
    points: Vec<(f64, f64)>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct StabilisedInput {
    package: String,
    oils: Vec<StabilisedOil>,
}

/// Stabilised oils, each characterised as one C7+ fraction (its approximation: no lighter part is printed). Per form:
/// the [`Score`] over the oils (each oil's RMS counts once; the bias by point), and `max_m_over_mn` / `min_m_over_mn`, the average
/// molar mass of the base equation over the number average it was fitted with; `oil_rms(<form>, <oil>)`,
/// `oil_bias(<form>, <oil>)` and `pseudo_watson_k(<oil>)`.
pub fn stabilised_oils(input: &Value) -> Result<Outputs, String> {
    let inp = StabilisedInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut out = Outputs::new();
    for (name, form, _) in FORMS {
        let (mut by_oil, mut points) = (Score::default(), Score::default());
        let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
        for o in &inp.oils {
            let one = json!({
                "fluid": { "characterizeFluid": { "propertyPackage": inp.package, "fluids": [{
                    "name": o.name, "defined": [], "carbonNumbers": [],
                    "plus": { "carbonNumber": 7, "amount": 1.0, "molecularWeight": o.mw, "density15c": o.rho15 }
                }] } },
                "package": inp.package,
                "singleLiquid": true,
                "points": o.points.iter().map(|(t, e)| json!({ "t": t, "p": 101_325.0, "measured": e })).collect::<Vec<_>>(),
            });
            let r = viscosity_of_oil(&one).map_err(|e| format!("oil {}: {e}", o.name))?;
            let get = |k: String| r.get(&k).copied().ok_or_else(|| format!("oil {}: no {k}", o.name));
            let first = o.points.first().map_or(0.0, |q| q.0);
            let kw = get(format!("pseudo_watson_k(T {first} K, P 101325 Pa)"))?;
            out.insert(format!("pseudo_watson_k({})", o.name), kw);
            let rms = get(format!("rms_factor({name})"))?;
            out.insert(format!("oil_rms({name}, {})", o.name), rms);
            out.insert(
                format!("oil_bias({name}, {})", o.name),
                get(format!("bias_factor({name})"))?,
            );
            by_oil.add(rms);
            for (t, _) in &o.points {
                let at = format!("T {t} K, P 101325 Pa");
                points.add(get(format!("ratio({name}, {at})"))?);
                let mn = get(format!("mn({at})"))?;
                let q = form.molar_mass(mn, mn * get(format!("mw_over_mn({at})"))?, *t) / mn;
                lo = lo.min(q);
                hi = hi.max(q);
            }
        }
        points.write(name, &mut out);
        out.insert(format!("rms_factor({name})"), by_oil.rms());
        out.insert(format!("min_m_over_mn({name})"), lo);
        out.insert(format!("max_m_over_mn({name})"), hi);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct ScoreInput {
    fluid: Source,
    package: String,
    points: Vec<f64>,
}

/// One fluid of `score-viscosity`, as one liquid at 1 atm.
pub fn score_fluid(input: &Value) -> Result<Vec<Value>, String> {
    let inp = ScoreInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let f = api_fluid(&inp.fluid, &inp.package)?;
    let pkg = package_of(&f)?;
    let comps: Vec<TransportComponent> = pkg.set.iter().map(TransportComponent::from_compound).collect();
    let lc: Vec<LiquidComponent> = comps
        .iter()
        .map(|c| LiquidComponent {
            tc: c.tc,
            pc: c.pc,
            molar_mass: c.molar_mass,
            vc: c.vc,
        })
        .collect();
    let p = 101_325.0;
    let m: f64 = f.z.iter().zip(&comps).map(|(a, c)| a * c.molar_mass).sum();
    let m2: f64 =
        f.z.iter()
            .zip(&comps)
            .map(|(a, c)| a * c.molar_mass * c.molar_mass)
            .sum();
    let gravity = PhaseState {
        t: 288.15,
        p,
        x: &f.z,
        components: &comps,
        density: 1.0,
        molar_mass: m,
    }
    .pseudo_gravity_and_watson_k();
    inp.points
        .iter()
        .map(|&t| {
            let mut o = json!({
                "t": t, "mn": m * 1e3, "mwOverMn": m2 / (m * m),
                "sg": gravity.map(|g| g.0), "watsonK": gravity.map(|g| g.1),
                "cs": pedersen_cs_unbounded(t, p, &f.z, &lc).map_err(|e| e.text())? * 1e3,
            });
            for (key, form) in [
                ("l04", HeavyOilForm::Lindeloff2004),
                ("p24", HeavyOilForm::Pedersen2024),
            ] {
                match pedersen_characterised(form, t, p, &f.z, &lc, None) {
                    Ok(v) => {
                        o[key] = json!(v.value * 1e3);
                        o["t0"] = json!(v.t0);
                        o["csWeight"] = json!(match v.part {
                            ViscosityPart::CorrespondingStates => 1.0,
                            ViscosityPart::Blend { cs_weight } => cs_weight,
                            ViscosityPart::HeavyOil => 0.0,
                        });
                    }
                    Err(e) => o["refused"] = json!(e.text()),
                }
            }
            Ok(o)
        })
        .collect()
}
