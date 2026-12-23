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
    /// T K, or (T K, P Pa); 1 atm without P.
    points: Vec<Value>,
    /// Flash each point and take the phase of largest molar mass; otherwise the whole fluid is one liquid.
    #[serde(default)]
    flash: bool,
    /// As `residueFrom` of V073.
    #[serde(default)]
    residue_from: Option<f64>,
    /// Mole fractions of methane to dissolve in the liquid (D166).
    #[serde(default)]
    methane: Vec<f64>,
    /// Another compound to dissolve in its place.
    #[serde(default)]
    solute: Option<String>,
    /// Instead of the points: the monotonicity sweep on the whole fluid.
    #[serde(default)]
    sweep: Option<Sweep>,
}

/// The heaviest pseudo-component of a phase as two of equal volume, 100 K apart, at its Watson K (D166 Q7).
fn split_heaviest(x: &[f64], comps: &[TransportComponent]) -> Option<(Vec<f64>, Vec<TransportComponent>)> {
    let k = (0..comps.len())
        .filter(|k| comps[*k].hypothetical && x[*k] > 0.0)
        .max_by(|a, b| comps[*a].tb.unwrap_or(0.0).total_cmp(&comps[*b].tb.unwrap_or(0.0)))?;
    let (tb, sg) = (comps[k].tb?, comps[k].sg?);
    let (mut y, mut c) = (x.to_vec(), comps.to_vec());
    let of = |t: f64| sg * math::cbrt(t / tb);
    let (lo, hi) = (tb - 50.0, tb + 50.0);
    let total = of(lo) + of(hi);
    // Equal volumes: mass, and with one molar mass moles, in proportion to SG.
    y[k] = x[k] * of(lo) / total;
    y.push(x[k] * of(hi) / total);
    let mut upper = comps[k].clone();
    upper.tb = Some(hi);
    upper.sg = Some(of(hi));
    c[k].tb = Some(lo);
    c[k].sg = Some(of(lo));
    c.push(upper);
    Some((y, c))
}

/// Grid of the monotonicity sweep of D166.
#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Sweep {
    /// K, Pa, mole fraction of the solute.
    t: Vec<f64>,
    p: Vec<f64>,
    fraction: Vec<f64>,
    solutes: Vec<String>,
    /// Ends of the hand-over to corresponding states to compare; negative: averaged in ln viscosity.
    ends: Vec<f64>,
    /// Count only the states that the engine's flash finds to be one liquid.
    #[serde(default)]
    liquid_only: bool,
}

/// Over the grid, per solute and end: and region: the largest rise with T and with the solute and the largest fall with P, each as the
/// difference of ln viscosity between neighbours and with its place, and the largest slope of ln viscosity in the fraction.
fn sweep(grid: &Sweep, inp: &ScoreInput) -> Result<Vec<Value>, String> {
    use fs_transport::cut_viscosity::{Blend, Gas, cs_weight, cut_by_cut};
    let mut out = Vec::new();
    for solute in &grid.solutes {
        let (f, place) = api_fluid(&inp.fluid, &inp.package)?.with_solute(solute);
        let pkg = package_of(&f)?;
        let x = &f.z;
        let c: Vec<TransportComponent> = pkg.set.iter().map(TransportComponent::from_compound).collect();
        let l: Vec<LiquidComponent> = c
            .iter()
            .map(|c| LiquidComponent {
                tc: c.tc,
                pc: c.pc,
                molar_mass: c.molar_mass,
                vc: c.vc,
            })
            .collect();
        // Can the state be one liquid, by the engine's own flash?
        let is_liquid = |t: f64, p: f64, y: &[f64]| {
            flash_pt(&pkg.eos, t, p, y, &FlashOptions::default())
                .is_ok_and(|r| r.phases.len() == 1 && r.phases[0].label == fs_thermo::PhaseLabel::Liquid)
        };
        let (nt, np, ng) = (grid.t.len(), grid.p.len(), grid.fraction.len());
        // ln viscosity by [end][fraction][p][t].
        let mut v = vec![vec![0.0; ng * np * nt]; grid.ends.len()];
        let mut weights: Vec<Vec<f64>> = Vec::new();
        let mut possible = vec![true; ng * np * nt];
        for (ig, g) in grid.fraction.iter().enumerate() {
            let mut y: Vec<f64> = x.iter().map(|v| v * (1.0 - g)).collect();
            y[place] += g;
            for (ip, p) in grid.p.iter().enumerate() {
                for (it, t) in grid.t.iter().enumerate() {
                    let st = PhaseState {
                        t: *t,
                        p: *p,
                        x: &y,
                        components: &c,
                        density: 700.0,
                        molar_mass: 0.2,
                    };
                    let w: Vec<f64> = grid.ends.iter().map(|e| cs_weight(&st, e.abs())).collect();
                    if weights.len() == ig {
                        weights.push(w.clone());
                    }
                    let new = cut_by_cut(&st, Blend::Chevron, Gas::BelowPropane)?.value;
                    let cs = if w.iter().any(|w| *w > 0.0) {
                        pedersen_cs_unbounded(*t, *p, &y, &l).map_err(|e| e.text())? * 1e3
                    } else {
                        0.0
                    };
                    possible[(ig * np + ip) * nt + it] = !grid.liquid_only || is_liquid(*t, *p, &y);
                    for (k, w) in w.iter().enumerate() {
                        v[k][(ig * np + ip) * nt + it] = if grid.ends[k] > 0.0 {
                            math::ln(w * cs + (1.0 - w) * new)
                        } else if *w > 0.0 {
                            w * math::ln(cs) + (1.0 - w) * math::ln(new)
                        } else {
                            math::ln(new)
                        };
                    }
                }
            }
        }
        for (k, end) in grid.ends.iter().enumerate() {
            // NaN where the state is not one liquid: no comparison with it counts.
            let at = |g: usize, p: usize, t: usize| {
                let i = (g * np + p) * nt + t;
                if possible[i] { v[k][i] } else { f64::NAN }
            };
            // Region: the cuts alone, the hand-over, corresponding states alone (a pair of neighbours in two of them is in the hand-over).
            let weight: Vec<f64> = weights.iter().map(|w| w[k]).collect();
            let region = |a: usize, b: usize| match (weight[a], weight[b]) {
                (x, y) if x <= 0.0 && y <= 0.0 => 0,
                (x, y) if x >= 1.0 && y >= 1.0 => 2,
                _ => 1,
            };
            let mut worst = [[(0.0, [0.0; 3]); 4]; 3];
            for g in 0..ng {
                for p in 0..np {
                    for t in 0..nt {
                        let place = [grid.fraction[g], grid.p[p], grid.t[t]];
                        let mut note = |r: usize, i: usize, d: f64| {
                            if d > worst[r][i].0 {
                                worst[r][i] = (d, place);
                            }
                        };
                        if t > 0 {
                            note(region(g, g), 0, at(g, p, t) - at(g, p, t - 1));
                        }
                        if g > 0 {
                            let d = at(g, p, t) - at(g - 1, p, t);
                            note(region(g - 1, g), 1, d);
                            note(region(g - 1, g), 3, d.abs() / (grid.fraction[g] - grid.fraction[g - 1]));
                        }
                        if p > 0 {
                            note(region(g, g), 2, at(g, p - 1, t) - at(g, p, t));
                        }
                    }
                }
            }
            for (r, w) in ["cuts", "handOver", "correspondingStates"].iter().zip(&worst) {
                out.push(json!({"solute": solute, "end": end, "region": r, "riseWithT": w[0], "riseWithGas": w[1], "fallWithP": w[2],
                                "slope": w[3], "liquids": possible.iter().filter(|p| **p).count()}));
            }
        }
    }
    Ok(out)
}

/// One fluid of `score-viscosity`.
pub fn score_fluid(input: &Value) -> Result<Vec<Value>, String> {
    use fs_transport::cut_viscosity::{Blend, Gas, cs_weight, cut_by_cut};
    let inp = ScoreInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let mut f = api_fluid(&inp.fluid, &inp.package)?;
    let pkg = package_of(&f)?;
    if let Some(from) = inp.residue_from {
        for (z, c) in f.z.iter_mut().zip(pkg.set.iter()) {
            if c.tb.is_none_or(|tb| tb.value < from) {
                *z = 0.0;
            }
        }
        let s: f64 = f.z.iter().sum();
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
    if let Some(grid) = &inp.sweep {
        return sweep(grid, &inp);
    }
    inp.points
        .iter()
        .map(|pt| {
            let (t, p) = match pt {
                Value::Array(a) => (a[0].as_f64().ok_or("T")?, a[1].as_f64().ok_or("P")?),
                v => (v.as_f64().ok_or("T")?, 101_325.0),
            };
            let x = if inp.flash {
                let r = flash_pt(&pkg.eos, t, p, &f.z, &FlashOptions::default()).map_err(|e| format!("{e:?}"))?;
                let phases = r.phases.iter().map(|ph| &ph.x);
                phases
                    .max_by(|a, b| mass(a).total_cmp(&mass(b)))
                    .ok_or("no phase")?
                    .clone()
            } else {
                f.z.clone()
            };
            let m = mass(&x);
            let m2: f64 = x.iter().zip(&comps).map(|(a, c)| a * c.molar_mass * c.molar_mass).sum();
            let state = PhaseState {
                t,
                p,
                x: &x,
                components: &comps,
                density: 1.0,
                molar_mass: m,
            };
            let gravity = state.pseudo_gravity_and_watson_k();
            let mut o = json!({
                "t": t, "p": p, "mn": m * 1e3, "mwOverMn": m2 / (m * m),
                "sg": gravity.map(|g| g.0), "watsonK": gravity.map(|g| g.1),
                "cs": pedersen_cs_unbounded(t, p, &x, &lc).map_err(|e| e.text())? * 1e3,
                "default": viscosity(&TransportConfig::default(), PhaseKind::Liquid, &state).ok().map(|v| v.value * 1e3),
            });
            for (key, form) in [("l04", HeavyOilForm::Lindeloff2004), ("p24", HeavyOilForm::Pedersen2024)] {
                match pedersen_characterised(form, t, p, &x, &lc, None) {
                    Ok(v) => {
                        o[key] = json!(v.value * 1e3);
                        o["t0"] = json!(v.t0);
                        o["csWeight"] = json!(match v.part {
                            ViscosityPart::CorrespondingStates => 1.0,
                            ViscosityPart::Blend { cs_weight } => cs_weight,
                            ViscosityPart::HeavyOil => 0.0,
                        });
                    }
                    Err(LiquidViscosityError::HeavyOilOutOfRange { t0, why }) => {
                        o["refused"] = json!(why);
                        o["t0"] = json!(t0);
                    }
                    Err(e) => o["refused"] = json!(e.text()),
                }
            }
            for (key, rule) in [
                ("cut", Blend::Chevron),
                ("cutWaltherVolume", Blend::WaltherVolume),
                ("cutWaltherMass", Blend::WaltherMass),
            ] {
                let v = cut_by_cut(&state, rule, Gas::BelowPropane)?;
                o[key] = json!(v.value);
                if rule == Blend::Chevron {
                    o["cutDead"] = json!(v.dead);
                    o["glr"] = json!(v.glr);
                    o["gasFraction"] = json!(v.gas_fraction);
                    o["shareAbove1800R"] = json!(v.share_above_range);
                }
            }
            o["cutC3C4Gas"] = json!(cut_by_cut(&state, Blend::Chevron, Gas::BelowPentane)?.value);
            o["gasWeight"] = json!(cs_weight(&state, 0.9));
            if !inp.methane.is_empty() {
                // The same oil with methane dissolved, as one liquid.
                let ch4 = fs_components::Database::builtin()
                    .find(inp.solute.as_deref().unwrap_or("methane"))
                    .ok_or("no such solute")?;
                let mut c = comps.clone();
                c.push(TransportComponent::from_compound(ch4));
                let mut l = lc.clone();
                l.push(LiquidComponent {
                    tc: ch4.tc.value,
                    pc: ch4.pc.value,
                    molar_mass: ch4.molar_mass.value,
                    vc: None,
                });
                // Per solute content: [cuts, corresponding states, its weight for an end of the hand-over at 0.8, 0.9 and 0.95].
                let mut sweep = Vec::new();
                for g in &inp.methane {
                    let mut y: Vec<f64> = x.iter().map(|v| v * (1.0 - g)).collect();
                    y.push(*g);
                    let st = PhaseState {
                        x: &y,
                        components: &c,
                        ..state
                    };
                    sweep.push([
                        cut_by_cut(&st, Blend::Chevron, Gas::BelowPropane)?.value,
                        pedersen_cs_unbounded(t, p, &y, &l).map_err(|e| e.text())? * 1e3,
                        cs_weight(&st, 0.8),
                        cs_weight(&st, 0.9),
                        cs_weight(&st, 0.95),
                    ]);
                }
                o["sweep"] = json!(sweep);
            }
            if let Some((y, c)) = split_heaviest(&x, &comps) {
                let st = PhaseState {
                    x: &y,
                    components: &c,
                    ..state
                };
                o["cutSplit"] = json!(cut_by_cut(&st, Blend::Chevron, Gas::BelowPropane)?.value);
            }
            Ok(o)
        })
        .collect()
}

/// V076 (D166): the same oils as V073 through the default method and `pedersenCsTwu1985`. Per state: `default` and `twu1985`, mPa s
/// (`default_refused` = 1 where the default gives none); with a measured value `default_ratio` and `twu1985_ratio`; `gas`, mole
/// fraction of dissolved gas; `share_above_1000_k`, volume share. Over the measured states `rms_factor`, `bias_factor` and
/// `worst_factor` of each.
pub fn petroleum_viscosity(input: &Value) -> Result<Outputs, String> {
    use fs_transport::cut_viscosity::{Blend, Gas, cut_by_cut};
    let inp = HeavyInput::deserialize(input).map_err(|e| format!("input: {e}"))?;
    let f = api_fluid(&inp.fluid, &inp.package)?;
    let pkg = package_of(&f)?;
    let comps: Vec<TransportComponent> = pkg.set.iter().map(TransportComponent::from_compound).collect();
    let mass = |x: &[f64]| -> f64 { x.iter().zip(&comps).map(|(a, c)| a * c.molar_mass).sum() };
    let mut z = f.z.clone();
    if let Some(from) = inp.residue_from {
        for (z, c) in z.iter_mut().zip(pkg.set.iter()) {
            if c.tb.is_none_or(|tb| tb.value < from) {
                *z = 0.0;
            }
        }
        let s: f64 = z.iter().sum();
        z.iter_mut().for_each(|z| *z /= s);
    }
    let mut out = Outputs::new();
    let mut scores: [Score; 2] = Default::default();
    for pt in &inp.points {
        let (t, p) = (pt.t, pt.p);
        let at = format!("T {t} K, P {p} Pa");
        let x = if inp.single_liquid {
            z.clone()
        } else {
            let r = flash_pt(&pkg.eos, t, p, &z, &FlashOptions::default()).map_err(|e| format!("{at}: {e:?}"))?;
            let phases = r.phases.iter().map(|ph| &ph.x);
            phases
                .max_by(|a, b| mass(a).total_cmp(&mass(b)))
                .ok_or("no phase")?
                .clone()
        };
        let st = PhaseState {
            t,
            p,
            x: &x,
            components: &comps,
            density: 1.0,
            molar_mass: mass(&x),
        };
        let cuts = cut_by_cut(&st, Blend::Chevron, Gas::BelowPropane).map_err(|e| format!("{at}: {e}"))?;
        out.insert(format!("gas({at})"), cuts.gas_fraction);
        out.insert(format!("share_above_1000_k({at})"), cuts.share_above_range);
        for ((name, method), score) in [
            ("default", LiquidViscosity::PedersenCs),
            ("twu1985", LiquidViscosity::PedersenCsTwu1985),
        ]
        .iter()
        .zip(&mut scores)
        {
            let cfg = TransportConfig {
                liquid_viscosity: *method,
                ..Default::default()
            };
            match viscosity(&cfg, PhaseKind::Liquid, &st) {
                Ok(v) => {
                    out.insert(format!("{name}({at})"), v.value * 1e3);
                    if let Some(e) = pt.measured {
                        out.insert(format!("{name}_ratio({at})"), v.value * 1e3 / e);
                        score.add(v.value * 1e3 / e);
                    }
                }
                Err(_) if *name == "default" => {
                    out.insert(format!("default_refused({at})"), 1.0);
                }
                Err(e) => return Err(format!("{at}: {}", e.text())),
            }
        }
    }
    scores[0].write("default", &mut out);
    scores[1].write("twu1985", &mut out);
    Ok(out)
}
