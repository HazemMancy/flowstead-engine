//! Gas viscosity targets (task M5-1, D143): V055 pure gases against CoolProp 8.0.0, V056 natural gases against
//! Lee, Gonzalez and Eakin (1966) measured data, V061 (gas part) identities of Chung's method.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::{ComponentSet, Database};
use fs_thermo::{CubicEos, EosFamily, RootChoice};
use fs_transport::gas_viscosity::{self, ChungComponent};
use fs_transport::{PhaseState, TransportComponent, TransportError, Transported};
use serde::Deserialize;
use serde_json::Value;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

fn components(names: &[&str]) -> Result<Vec<TransportComponent>, String> {
    let set = ComponentSet::from_names(Database::builtin(), names).map_err(|e| e.to_string())?;
    Ok(set.iter().map(TransportComponent::from_compound).collect())
}

fn method(name: &str, st: &PhaseState) -> Result<Result<Transported, TransportError>, String> {
    match name {
        "chung" => Ok(gas_viscosity::chung_phase(st)),
        "leeGonzalezEakin" => Ok(gas_viscosity::lge_phase(st)),
        m => Err(format!("unknown method '{m}'")),
    }
}

/// Mean absolute and mean signed deviation, %, and the count.
fn stats(dev: &[f64]) -> (f64, f64, f64) {
    let n = dev.len() as f64;
    if dev.is_empty() {
        return (0.0, 0.0, 0.0);
    }
    (
        dev.iter().map(|d| d.abs()).sum::<f64>() / n,
        dev.iter().sum::<f64>() / n,
        n,
    )
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct PureInput {
    compound: String,
    method: String,
    /// C88 Table III range of the compound: K and bar.
    range_k: [f64; 2],
    range_bar: [f64; 2],
    /// [T K, P Pa, reference molar density mol/m3, reference viscosity Pa s].
    points: Vec<[f64; 4]>,
}

/// V055: the method fed the reference density (D143 Q10), AAD inside and outside C88 Table III's range; and, report
/// only, the method fed the engine's Peng-Robinson density. A refusal (missing data, or Chung's dense-term singularity,
/// D153 Q-D6) is the output `refused` = 1.
pub fn pure(input: &Value) -> Result<Outputs, String> {
    let inp: PureInput = parse(input)?;
    let comps = components(&[inp.compound.as_str()])?;
    let set = ComponentSet::from_names(Database::builtin(), &[inp.compound.as_str()]).map_err(|e| e.to_string())?;
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let m = comps[0].molar_mass;
    let (mut din, mut dout, mut deng) = (Vec::new(), Vec::new(), Vec::new());
    for &[t, p, rho, eta] in &inp.points {
        let st = PhaseState {
            t,
            p,
            x: &[1.0],
            components: &comps,
            density: rho * m,
            molar_mass: m,
        };
        let v = match method(&inp.method, &st)? {
            Ok(v) => v.value,
            Err(TransportError::MissingData { .. } | TransportError::Refused(_)) => {
                return Ok(Outputs::from([("refused".to_string(), 1.0)]));
            }
            Err(e) => return Err(e.text()),
        };
        let dev = 100.0 * (v / eta - 1.0);
        let pb = p * 1e-5;
        if (inp.range_k[0]..=inp.range_k[1]).contains(&t) && (inp.range_bar[0]..=inp.range_bar[1]).contains(&pb) {
            din.push(dev);
        } else {
            dout.push(dev);
        }
        let s = eos
            .solve(t, p, &[1.0], RootChoice::MinGibbs)
            .map_err(|e| e.to_string())?;
        let st = PhaseState { density: m / s.v, ..st };
        if let Ok(Ok(v)) = method(&inp.method, &st) {
            deng.push(100.0 * (v.value / eta - 1.0));
        }
    }
    let (aad_in, bias_in, n_in) = stats(&din);
    let (aad_out, bias_out, n_out) = stats(&dout);
    let (aad_eng, _, n_eng) = stats(&deng);
    let max_in = din.iter().fold(0.0_f64, |a, d| a.max(d.abs()));
    Ok(Outputs::from([
        ("aad_in".to_string(), aad_in),
        ("bias_in".to_string(), bias_in),
        ("max_in".to_string(), max_in),
        ("n_in".to_string(), n_in),
        ("aad_out".to_string(), aad_out),
        ("bias_out".to_string(), bias_out),
        ("n_out".to_string(), n_out),
        ("aad_engine_density".to_string(), aad_eng),
        ("n_engine_density".to_string(), n_eng),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct DataInput {
    method: String,
    /// Database names, in the order of each gas's mole fractions.
    compounds: Vec<String>,
    /// Gas label -> mole fractions (normalised here).
    gases: std::collections::BTreeMap<String, Vec<f64>>,
    /// [gas, T K, P Pa, density, measured viscosity Pa s, flagged (1) or not (0)]; the density in kg/m3, or in mol/m3
    /// when `molarDensity` is true (Schley et al. 2004 tabulate mol/L).
    points: Vec<(String, f64, f64, f64, f64, u8)>,
    #[serde(default)]
    molar_density: bool,
    /// Also report the points inside the method's stated domain (no warning), `aad_in_domain` and its count.
    #[serde(default)]
    in_domain: bool,
}

/// V056: the method fed the measured density; AAD and bias over all points and over the unflagged ones (D143), per
/// gas and overall.
pub fn data(input: &Value) -> Result<Outputs, String> {
    let inp: DataInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = components(&names)?;
    let mut out = Outputs::new();
    let (mut all, mut clean, mut domain) = (Vec::new(), Vec::new(), Vec::new());
    for (gas, z) in &inp.gases {
        let s: f64 = z.iter().sum();
        let x: Vec<f64> = z.iter().map(|v| v / s).collect();
        let m: f64 = x.iter().zip(&comps).map(|(x, c)| x * c.molar_mass).sum();
        let (mut ga, mut gc) = (Vec::new(), Vec::new());
        for (g, t, p, rho, mu, flag) in &inp.points {
            if g != gas {
                continue;
            }
            let st = PhaseState {
                t: *t,
                p: *p,
                x: &x,
                components: &comps,
                density: if inp.molar_density { *rho * m } else { *rho },
                molar_mass: m,
            };
            let r = method(&inp.method, &st)?.map_err(|e| e.text())?;
            let dev = 100.0 * (r.value / mu - 1.0);
            ga.push(dev);
            if *flag == 0 {
                gc.push(dev);
                // Inside the method's stated domain: it raises no warning (D143 Q7).
                if r.warnings.is_empty() {
                    domain.push(dev);
                }
            }
        }
        let (a, b, n) = stats(&ga);
        out.insert(format!("aad[{gas}]"), a);
        out.insert(format!("bias[{gas}]"), b);
        out.insert(format!("n[{gas}]"), n);
        all.extend(ga);
        clean.extend(gc);
    }
    let (a, b, n) = stats(&all);
    let (ac, bc, nc) = stats(&clean);
    if inp.in_domain {
        let (ad, bd, nd) = stats(&domain);
        out.insert("aad_in_domain".into(), ad);
        out.insert("bias_in_domain".into(), bd);
        out.insert("n_in_domain".into(), nd);
    }
    out.insert("aad".into(), a);
    out.insert("bias".into(), b);
    out.insert("n".into(), n);
    out.insert("aad_unflagged".into(), ac);
    out.insert("bias_unflagged".into(), bc);
    out.insert("n_unflagged".into(), nc);
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct IdentityInput {
    compounds: Vec<String>,
    /// Mole fractions, one composition per row.
    compositions: Vec<Vec<f64>>,
    /// [T K, molar density mol/m3] states.
    states: Vec<[f64; 2]>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MixtureInput {
    compounds: Vec<String>,
    /// Mole fractions, in the order of `compounds`.
    composition: Vec<f64>,
    /// [T K, molar density mol/m3] states.
    states: Vec<[f64; 2]>,
}

/// D153 Q-D6: Chung's vapour viscosity of one mixture composition at the given states, through the engine's phase
/// function (with its singularity guard). Outputs `n`, `refused` (states refused, with any reason) and `computed`.
pub fn mixture_refusal(input: &Value) -> Result<Outputs, String> {
    let inp: MixtureInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = components(&names)?;
    if inp.composition.len() != comps.len() {
        return Err("input: composition and compounds differ in length".into());
    }
    let m: f64 = comps.iter().zip(&inp.composition).map(|(c, x)| c.molar_mass * x).sum();
    let (mut refused, mut computed) = (0.0, 0.0);
    for &[t, rho] in &inp.states {
        let st = PhaseState {
            t,
            p: rho * 8.314_462_618 * t,
            x: &inp.composition,
            components: &comps,
            density: rho * m,
            molar_mass: m,
        };
        match gas_viscosity::chung_phase(&st) {
            Ok(v) if v.value.is_finite() && v.value > 0.0 => computed += 1.0,
            Ok(v) => return Err(format!("computed a non-positive viscosity {:e}", v.value)),
            Err(_) => refused += 1.0,
        }
    }
    Ok(Outputs::from([
        ("n".to_string(), inp.states.len() as f64),
        ("refused".to_string(), refused),
        ("computed".to_string(), computed),
    ]))
}

fn chung_components(c: &[TransportComponent]) -> Vec<ChungComponent> {
    c.iter()
        .map(|c| ChungComponent {
            tc: c.tc,
            vc: c.vc.unwrap_or(f64::NAN),
            omega: c.omega,
            molar_mass: c.molar_mass,
            dipole: c.dipole.unwrap_or(0.0),
            kappa: c.chung_kappa.unwrap_or(0.0),
        })
        .collect()
}

/// V061 (gas part): Chung's pure limit, component-order invariance, the dilute limit at 1 Pa against the dilute-gas
/// equation ([C88] Eq. 6, the [C84] dilute gas), and positivity, over the given compositions and states.
pub fn identities(input: &Value) -> Result<Outputs, String> {
    let inp: IdentityInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = chung_components(&components(&names)?);
    let n = comps.len();
    let (mut pure, mut order, mut dilute, mut bad) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0);
    for &[t, rho] in &inp.states {
        for i in 0..n {
            let mut x = vec![0.0; n];
            x[i] = 1.0;
            // The mixture code with one present component against the pure fluid alone.
            let a = gas_viscosity::chung(&x, &comps, t, rho);
            let b = gas_viscosity::chung(&[1.0], &comps[i..=i], t, rho);
            pure = pure.max((a / b - 1.0).abs());
        }
        for z in &inp.compositions {
            let a = gas_viscosity::chung(z, &comps, t, rho);
            let (rz, rc): (Vec<f64>, Vec<ChungComponent>) = z.iter().copied().zip(comps.iter().copied()).rev().unzip();
            let b = gas_viscosity::chung(&rz, &rc, t, rho);
            order = order.max((a / b - 1.0).abs());
            if !(a.is_finite() && a > 0.0) {
                bad += 1.0;
            }
            let p = gas_viscosity::chung_mix(z, &comps);
            let rho1 = 1.0 / (8.314_462_618 * t); // 1 Pa, ideal gas, mol/m3
            let d = 0.1 * gas_viscosity::chung_dilute_poise(&p, t);
            dilute = dilute.max((gas_viscosity::chung(z, &comps, t, rho1) / d - 1.0).abs());
        }
    }
    Ok(Outputs::from([
        ("pure_limit".to_string(), pure),
        ("order".to_string(), order),
        ("dilute_limit".to_string(), dilute),
        ("not_positive_finite".to_string(), bad),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct JumpInput {
    compounds: Vec<String>,
    x: Vec<f64>,
    /// [T K, P Pa] states; the density is the engine's Peng-Robinson root of least Gibbs energy.
    states: Vec<[f64; 2]>,
}

/// V061 (D141 Q3, report-only): the jump where the vapour / liquid label changes, Chung (vapour default) against
/// Pedersen corresponding states (liquid default, M5-2) at the same T, P, composition and density.
pub fn vapour_liquid_jump(input: &Value) -> Result<Outputs, String> {
    let inp: JumpInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = components(&names)?;
    let set = ComponentSet::from_names(Database::builtin(), &names).map_err(|e| e.to_string())?;
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let m: f64 = inp.x.iter().zip(&comps).map(|(x, c)| x * c.molar_mass).sum();
    let cfg = fs_transport::TransportConfig::default();
    let mut jumps = Vec::new();
    for &[t, p] in &inp.states {
        let s = eos
            .solve(t, p, &inp.x, RootChoice::MinGibbs)
            .map_err(|e| e.to_string())?;
        let st = PhaseState {
            t,
            p,
            x: &inp.x,
            components: &comps,
            density: m / s.v,
            molar_mass: m,
        };
        let v = fs_transport::viscosity(&cfg, fs_transport::PhaseKind::Vapour, &st).map_err(|e| e.text())?;
        let l = fs_transport::viscosity(&cfg, fs_transport::PhaseKind::Liquid, &st).map_err(|e| e.text())?;
        jumps.push(100.0 * (v.value / l.value - 1.0));
    }
    let (aad, bias, n) = stats(&jumps);
    let max = jumps.iter().fold(0.0_f64, |a, d| a.max(d.abs()));
    Ok(Outputs::from([
        ("jump_mean_abs".to_string(), aad),
        ("jump_mean".to_string(), bias),
        ("jump_max_abs".to_string(), max),
        ("n".to_string(), n),
    ]))
}
