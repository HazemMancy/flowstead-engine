//! Thermal conductivity targets (task M5-3, D146): V059 pure fluids against CoolProp 8.0.0, V061 (conductivity part)
//! identities of Chung's method.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::{ComponentSet, Database};
use fs_thermo::{CubicEos, EosFamily, RootChoice};
use fs_transport::gas_viscosity::{ChungComponent, chung_mix};
use fs_transport::thermal_conductivity::{self as tcond, chung_dilute_cal};
use fs_transport::{PhaseState, TransportComponent, TransportError};
use serde::Deserialize;
use serde_json::{Value, json};

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

fn components(names: &[&str]) -> Result<Vec<TransportComponent>, String> {
    let set = ComponentSet::from_names(Database::builtin(), names).map_err(|e| e.to_string())?;
    Ok(set.iter().map(TransportComponent::from_compound).collect())
}

/// Mean absolute and mean signed deviation, %, and the count.
fn stats(dev: &[f64]) -> (f64, f64, f64) {
    if dev.is_empty() {
        return (0.0, 0.0, 0.0);
    }
    let n = dev.len() as f64;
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
    /// "chung" (default) or "pedersenCs" (D146 step 2: no density enters, so no engine-density outputs).
    #[serde(default)]
    method: Option<String>,
    /// "vapour" (engine density: Peng-Robinson) or "liquid" (engine density: COSTALD, D141 Q4).
    phase: String,
    /// C88 Table V range of the compound: K and bar.
    range_k: [f64; 2],
    range_bar: [f64; 2],
    /// The blocking filter (D146 Q7): a point counts when CoolProp's critical-enhancement part is below this fraction
    /// of its total; a point whose model does not separate it (fraction < 0) counts.
    critical_fraction_max: f64,
    /// [T K, P Pa, reference molar density mol/m3, reference conductivity W/(m K), critical fraction (-1 when not
    /// separated), saturated liquid (1) or not (0)]. A saturated point at or below 1 bar counts as 1 bar (D146 Q7).
    points: Vec<[f64; 6]>,
}

/// V059: Chung fed the reference density, or Pedersen corresponding states (T and P only); AAD over the blocking set (inside Table V's range and below the critical
/// filter), over every in-range point, and outside the range; report-only, Chung fed the engine's density. A refusal
/// (missing data) is the output `refused` = 1.
pub fn pure(input: &Value) -> Result<Outputs, String> {
    use fs_transport::liquid_viscosity::methane;
    let inp: PureInput = parse(input)?;
    let comps = components(&[inp.compound.as_str()])?;
    let m = comps[0].molar_mass;
    let liquid = match inp.phase.as_str() {
        "vapour" => false,
        "liquid" => true,
        p => return Err(format!("unknown phase '{p}'")),
    };
    let set = ComponentSet::from_names(Database::builtin(), &[inp.compound.as_str()]).map_err(|e| e.to_string())?;
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let pedersen = match inp.method.as_deref() {
        None | Some("chung") => false,
        Some("pedersenCs") => true,
        Some(m) => return Err(format!("unknown method '{m}'")),
    };
    let eval = |st: &PhaseState| {
        if pedersen {
            // The phase's methane root (D146 step 2b, Q3).
            let root = if liquid {
                methane::Root::Densest
            } else {
                methane::Root::Lightest
            };
            tcond::pedersen_phase(st, root)
        } else {
            tcond::chung_phase(st)
        }
    };
    let (mut din, mut dall, mut dout, mut deng) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for &[t, p, rho, lambda, crit, sat] in &inp.points {
        let st = PhaseState {
            t,
            p,
            x: &[1.0],
            components: &comps,
            density: rho * m,
            molar_mass: m,
        };
        let v = match eval(&st) {
            Ok(v) => v.value,
            Err(TransportError::MissingData { .. } | TransportError::Refused(_)) => {
                return Ok(Outputs::from([("refused".to_string(), 1.0)]));
            }
            Err(e) => return Err(e.text()),
        };
        let dev = 100.0 * (v / lambda - 1.0);
        #[allow(clippy::float_cmp, reason = "sat is a 0 / 1 flag from the case file")]
        let pb = if sat == 1.0 && p <= 1e5 { 1.0 } else { p * 1e-5 };
        let in_range =
            (inp.range_k[0]..=inp.range_k[1]).contains(&t) && (inp.range_bar[0]..=inp.range_bar[1]).contains(&pb);
        if in_range {
            dall.push(dev);
            if crit < inp.critical_fraction_max {
                din.push(dev);
            }
        } else {
            dout.push(dev);
        }
        if pedersen {
            continue;
        }
        let rho_eng = if liquid {
            let d = crate::targets::thermo_liquid_density(&json!({
                "model": { "eos": "PR", "kij": [] },
                "components": [{ "name": inp.compound }],
                "composition": [1.0],
                "state": { "t": t, "p": p },
                "root": "liquid",
            }))?;
            d.get("density_costald").copied().ok_or("no COSTALD density")?
        } else {
            let s = eos
                .solve(t, p, &[1.0], RootChoice::MinGibbs)
                .map_err(|e| e.to_string())?;
            m / s.v
        };
        if let Ok(v) = tcond::chung_phase(&PhaseState { density: rho_eng, ..st }) {
            deng.push(100.0 * (v.value / lambda - 1.0));
        }
    }
    let (aad_in, bias_in, n_in) = stats(&din);
    let (aad_all, _, n_all) = stats(&dall);
    let (aad_out, bias_out, n_out) = stats(&dout);
    let (aad_eng, _, n_eng) = stats(&deng);
    let max_in = din.iter().fold(0.0_f64, |a, d| a.max(d.abs()));
    Ok(Outputs::from([
        ("aad_in".to_string(), aad_in),
        ("bias_in".to_string(), bias_in),
        ("max_in".to_string(), max_in),
        ("n_in".to_string(), n_in),
        ("aad_in_all".to_string(), aad_all),
        ("n_in_all".to_string(), n_all),
        ("aad_out".to_string(), aad_out),
        ("bias_out".to_string(), bias_out),
        ("n_out".to_string(), n_out),
        ("aad_engine_density".to_string(), aad_eng),
        ("n_engine_density".to_string(), n_eng),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct IdentityInput {
    compounds: Vec<String>,
    /// Mole fractions, one composition per row.
    compositions: Vec<Vec<f64>>,
    /// [T K, molar density mol/m3, ideal-gas Cv/R] states.
    states: Vec<[f64; 3]>,
}

/// V061 (conductivity part): Chung's pure limit, component-order invariance, the dilute limit at 1 Pa against
/// [C88] Eq. 9, and positivity, over the given compositions and states.
pub fn identities(input: &Value) -> Result<Outputs, String> {
    let inp: IdentityInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps: Vec<ChungComponent> = components(&names)?
        .iter()
        .map(|c| ChungComponent {
            tc: c.tc,
            vc: c.vc.unwrap_or(f64::NAN),
            omega: c.omega,
            molar_mass: c.molar_mass,
            dipole: c.dipole.unwrap_or(0.0),
            kappa: c.chung_kappa.unwrap_or(0.0),
        })
        .collect();
    let n = comps.len();
    let (mut pure, mut order, mut dilute, mut bad) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0);
    for &[t, rho, cv] in &inp.states {
        for i in 0..n {
            let mut x = vec![0.0; n];
            x[i] = 1.0;
            let a = tcond::chung(&x, &comps, t, rho, cv);
            let b = tcond::chung(&[1.0], &comps[i..=i], t, rho, cv);
            pure = pure.max((a / b - 1.0).abs());
        }
        for z in &inp.compositions {
            let a = tcond::chung(z, &comps, t, rho, cv);
            let (rz, rc): (Vec<f64>, Vec<ChungComponent>) = z.iter().copied().zip(comps.iter().copied()).rev().unzip();
            let b = tcond::chung(&rz, &rc, t, rho, cv);
            order = order.max((a / b - 1.0).abs());
            if !(a.is_finite() && a > 0.0) {
                bad += 1.0;
            }
            let rho1 = 1.0 / (8.314_462_618 * t); // 1 Pa, ideal gas, mol/m3
            let d = 418.4 * chung_dilute_cal(&chung_mix(z, &comps), t, cv);
            dilute = dilute.max((tcond::chung(z, &comps, t, rho1, cv) / d - 1.0).abs());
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
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct MethaneInput {
    /// Rows at and above this temperature, K, are the near-critical rows (critical term not built, D146 C11).
    t_critical_from: f64,
    /// [T K, density mol/L, conductivity mW/(m K)], [HMH75] Table 3 (p. 415).
    points: Vec<[f64; 3]>,
}

/// V059 (D146 C12a): the methane reference of the Pedersen model against [HMH75] Table 3 at the table's densities:
/// the largest absolute deviation, %, below and at or above `tCriticalFrom`.
pub fn methane_reference(input: &Value) -> Result<Outputs, String> {
    let inp: MethaneInput = parse(input)?;
    let (mut lo, mut hi, mut nlo, mut nhi) = (0.0_f64, 0.0_f64, 0.0, 0.0);
    for &[t, rho, lambda] in &inp.points {
        let v = tcond::methane_conductivity::lambda(rho * 16.043e-3, t);
        let d = (100.0 * (v / lambda - 1.0)).abs();
        if t < inp.t_critical_from {
            lo = lo.max(d);
            nlo += 1.0;
        } else {
            hi = hi.max(d);
            nhi += 1.0;
        }
    }
    Ok(Outputs::from([
        ("max_abs_pct".to_string(), lo),
        ("n".to_string(), nlo),
        ("max_abs_pct_near_critical".to_string(), hi),
        ("n_near_critical".to_string(), nhi),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CsIdentityInput {
    compounds: Vec<String>,
    compositions: Vec<Vec<f64>>,
    /// [T K, P Pa] states.
    states: Vec<[f64; 2]>,
}

/// V061 (D146 C12d): Pedersen corresponding states, pure limit, component-order invariance, the model on a component
/// with methane's reference constants equal to the methane reference, positivity.
pub fn cs_identities(input: &Value) -> Result<Outputs, String> {
    use fs_transport::liquid_viscosity::methane;
    use tcond::{CsComponent, pedersen_cs_parts};
    let inp: CsIdentityInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let tc = components(&names)?;
    let comps: Vec<CsComponent> = tc
        .iter()
        .map(|c| CsComponent {
            tc: c.tc,
            pc: c.pc,
            molar_mass: c.molar_mass,
        })
        .collect();
    let cps: Vec<_> = tc
        .iter()
        .map(|c| c.cp_ig.ok_or(format!("{} has no cp_ig", c.name)))
        .collect::<Result<_, _>>()?;
    let ch4 = components(&["Methane"])?[0].cp_ig.ok_or("methane has no cp_ig")?;
    // As the engine: [SW91] below the database range (D146 step 2b, Q4).
    let lo = ch4.range().0;
    let cp_ch4 = |t: f64| if t < lo { tcond::methane_cp0::cp(t) } else { ch4.cp(t) };
    let cpm = |z: &[f64], t: f64| -> f64 { z.iter().zip(&cps).map(|(x, f)| x * f.cp(t)).sum() };
    let n = comps.len();
    let (mut pure, mut order, mut reference, mut bad) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0);
    let reference_ch4 = CsComponent {
        tc: methane::TC,
        pc: methane::PC_ATM * 101_325.0,
        molar_mass: methane::M * 1e-3,
    };
    for &[t, p] in &inp.states {
        for i in 0..n {
            let mut x = vec![0.0; n];
            x[i] = 1.0;
            let a = pedersen_cs_parts(t, p, &x, &comps, cps[i].cp(t), &cp_ch4, methane::Root::Densest)
                .map_err(|e| e.text())?
                .value;
            let b = pedersen_cs_parts(
                t,
                p,
                &[1.0],
                &comps[i..=i],
                cps[i].cp(t),
                &cp_ch4,
                methane::Root::Densest,
            )
            .map_err(|e| e.text())?
            .value;
            pure = pure.max((a / b - 1.0).abs());
        }
        for z in &inp.compositions {
            let a = pedersen_cs_parts(t, p, z, &comps, cpm(z, t), &cp_ch4, methane::Root::Densest)
                .map_err(|e| e.text())?
                .value;
            let (rz, rc): (Vec<f64>, Vec<CsComponent>) = z.iter().copied().zip(comps.iter().copied()).rev().unzip();
            let cp_rev: f64 = rz.iter().zip(cps.iter().rev()).map(|(x, f)| x * f.cp(t)).sum();
            let b = pedersen_cs_parts(t, p, &rz, &rc, cp_rev, &cp_ch4, methane::Root::Densest)
                .map_err(|e| e.text())?
                .value;
            order = order.max((a / b - 1.0).abs());
            if !(a.is_finite() && a > 0.0) {
                bad += 1.0;
            }
        }
        let r = pedersen_cs_parts(
            t,
            p,
            &[1.0],
            &[reference_ch4],
            cp_ch4(t),
            &cp_ch4,
            methane::Root::Densest,
        )
        .map_err(|e| e.text())?;
        let rho = methane::density(t, p / 101_325.0).map_err(|e| e.text())? * methane::M * 1e-3;
        let direct = tcond::methane_conductivity::lambda(rho, t) * 1e-3;
        reference = reference.max((r.value / direct - 1.0).abs());
    }
    Ok(Outputs::from([
        ("pure_limit".to_string(), pure),
        ("order".to_string(), order),
        ("methane_reference".to_string(), reference),
        ("not_positive_finite".to_string(), bad),
    ]))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct JumpInput {
    compounds: Vec<String>,
    x: Vec<f64>,
    /// [T K, P Pa]; the density is the engine's Peng-Robinson root of least Gibbs energy.
    states: Vec<[f64; 2]>,
}

/// V061 (D146 step 2, report-only): the conductivity jump where the vapour / liquid label changes, Chung on the vapour
/// against Pedersen corresponding states on the liquid, both chosen explicitly (no default, M5-3a), at the same T, P,
/// composition and density.
pub fn jump(input: &Value) -> Result<Outputs, String> {
    let inp: JumpInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = components(&names)?;
    let set = ComponentSet::from_names(Database::builtin(), &names).map_err(|e| e.to_string())?;
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let m: f64 = inp.x.iter().zip(&comps).map(|(x, c)| x * c.molar_mass).sum();
    let cfg = fs_transport::TransportConfig {
        thermal_conductivity: fs_transport::Conductivity::Chung,
        liquid_thermal_conductivity: fs_transport::LiquidConductivity::PedersenCs,
        ..Default::default()
    };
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
        let v = fs_transport::thermal_conductivity(&cfg, fs_transport::PhaseKind::Vapour, &st).map_err(|e| e.text())?;
        let l = fs_transport::thermal_conductivity(&cfg, fs_transport::PhaseKind::Liquid, &st).map_err(|e| e.text())?;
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

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct WaterCondInput {
    /// [T K, rho kg/m3]: lambda0 lambda1 (Eq. (2) with lambda2 = 0), mW/(m K), and lambda0, lambda1.
    #[serde(default)]
    background: Vec<[f64; 2]>,
    /// [p MPa, T K]: the industrial form with this engine's IF97 (Regions 1 and 2).
    #[serde(default)]
    if97: Vec<[f64; 2]>,
    /// [T K, rho kg/m3, cp kJ/(kg K), cv kJ/(kg K), (d rho/d p)_T kg/(m3 MPa), mu uPa s]: the industrial form fed a
    /// table's own printed thermodynamic inputs (IF97 Region 3, not in this engine).
    #[serde(default)]
    given: Vec<[f64; 6]>,
}

fn put_parts(out: &mut Outputs, key: &str, p: &fs_transport::water_iapws::CondParts) {
    out.insert(format!("{key}.lambda"), p.value * 1e3);
    out.insert(format!("{key}.lambda0"), p.lambda0);
    out.insert(format!("{key}.lambda1"), p.lambda1);
    out.insert(format!("{key}.lambda2"), p.lambda2);
    out.insert(format!("{key}.drho_dp_tr"), p.drho_dp_tr);
    out.insert(format!("{key}.xi"), p.xi_nm);
    out.insert(format!("{key}.z"), p.z);
}

/// V053 (D146): the IAPWS 2011 water conductivity against the verification tables of Huber et al. 2012, in the
/// tables' units (mW/(m K), kg/m3, kJ/(kg K), kg/(m3 MPa), nm, uPa s).
pub fn water(input: &Value) -> Result<Outputs, String> {
    use fs_thermo::if97;
    use fs_transport::water_iapws as w;
    let inp: WaterCondInput = parse(input)?;
    let mut out = Outputs::new();
    for (i, &[t, rho]) in inp.background.iter().enumerate() {
        let tb = t / 647.096;
        let (l0, l1) = (w::cond_lambda0(tb), w::cond_lambda1(tb, rho / 322.0));
        out.insert(format!("background[{i}].lambda"), l0 * l1);
        out.insert(format!("background[{i}].lambda0"), l0);
        out.insert(format!("background[{i}].lambda1"), l1);
    }
    for (i, &[p_mpa, t]) in inp.if97.iter().enumerate() {
        let props = if97::props_pt(t, p_mpa * 1e6).map_err(|e| e.to_string())?;
        let rho = props.density();
        let ci = w::CondInputs {
            cp: props.cp,
            cv: props.cv,
            drho_dp: props.cp / props.cv / (props.w * props.w),
            mu: w::viscosity_t_rho(t, rho),
        };
        let parts = w::conductivity_parts(t, rho, &ci);
        let key = format!("if97[{i}]");
        put_parts(&mut out, &key, &parts);
        out.insert(format!("{key}.rho"), rho);
        out.insert(format!("{key}.drho_dp"), ci.drho_dp * 1e6);
        out.insert(format!("{key}.cp"), ci.cp * 1e-3);
        out.insert(format!("{key}.cv"), ci.cv * 1e-3);
        out.insert(format!("{key}.mu"), ci.mu * 1e6);
        let checked = w::conductivity_checked(&props).map_err(|e| e.text())?;
        out.insert(
            format!("{key}.checked_equal"),
            if checked.to_bits() == parts.value.to_bits() {
                1.0
            } else {
                0.0
            },
        );
    }
    for (i, &[t, rho, cp, cv, d, mu]) in inp.given.iter().enumerate() {
        let ci = w::CondInputs {
            cp: cp * 1e3,
            cv: cv * 1e3,
            drho_dp: d * 1e-6,
            mu: mu * 1e-6,
        };
        put_parts(&mut out, &format!("given[{i}]"), &w::conductivity_parts(t, rho, &ci));
        out.insert(format!("given[{i}].mu_r12"), w::viscosity_t_rho(t, rho) * 1e6);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MixtureInput {
    compounds: Vec<String>,
    x: Vec<f64>,
    /// [T K, P Pa (0: the zero-density limit), measured conductivity W/(m K), counted (1) or set aside (0) by the case's
    /// written enhancement rule].
    points: Vec<[f64; 4]>,
}

/// V059 mixtures (D146, report-only): Chung (fed the engine's Peng-Robinson vapour density; zero density at P = 0) and
/// Pedersen corresponding states (at 100 Pa for P = 0) against measured mixture conductivities: AAD and bias, %, over
/// every point and over the counted points.
pub fn mixture(input: &Value) -> Result<Outputs, String> {
    let inp: MixtureInput = parse(input)?;
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = components(&names)?;
    let set = ComponentSet::from_names(Database::builtin(), &names).map_err(|e| e.to_string())?;
    let eos = CubicEos::from_set(&set, EosFamily::PengRobinson).map_err(|e| e.to_string())?;
    let m: f64 = inp.x.iter().zip(&comps).map(|(x, c)| x * c.molar_mass).sum();
    let (mut c_all, mut c_in, mut p_all, mut p_in) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for &[t, p, lambda, counted] in &inp.points {
        let density = if p == 0.0 {
            0.0
        } else {
            m / eos
                .solve(t, p, &inp.x, RootChoice::MinGibbs)
                .map_err(|e| e.to_string())?
                .v
        };
        let st = PhaseState {
            t,
            p: if p == 0.0 { 100.0 } else { p },
            x: &inp.x,
            components: &comps,
            density,
            molar_mass: m,
        };
        let c = 100.0 * (tcond::chung_phase(&st).map_err(|e| e.text())?.value / lambda - 1.0);
        let s = 100.0
            * (tcond::pedersen_phase(&st, fs_transport::liquid_viscosity::methane::Root::Lightest)
                .map_err(|e| e.text())?
                .value
                / lambda
                - 1.0);
        c_all.push(c);
        p_all.push(s);
        #[allow(clippy::float_cmp, reason = "counted is a 0 / 1 flag from the case file")]
        if counted == 1.0 {
            c_in.push(c);
            p_in.push(s);
        }
    }
    let mut out = Outputs::new();
    for (k, d) in [
        ("chung", &c_all),
        ("chung_counted", &c_in),
        ("pedersen", &p_all),
        ("pedersen_counted", &p_in),
    ] {
        let (aad, bias, n) = stats(d);
        out.insert(format!("{k}.aad"), aad);
        out.insert(format!("{k}.bias"), bias);
        out.insert(format!("{k}.n"), n);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct MixturePrintedInput {
    compounds: Vec<String>,
    x: Vec<f64>,
    /// The source's critical molar density of the mixture, mol/m3: the Pedersen CS methane root is the densest above
    /// it and the lightest at or below it (M5-3b NBSIR rule 3).
    rhoc: f64,
    /// [T K, P Pa, printed molar density mol/m3, measured conductivity W/(m K), counted (1) or set aside (0) by the
    /// case's written enhancement rule].
    points: Vec<[f64; 5]>,
    /// One citation per point: table, report page and run-point.
    cite: Vec<String>,
}

/// V059 mixtures with the source's printed density (M5-3b, report-only): Chung and Pedersen corresponding states fed
/// the printed density, against the measured conductivity: AAD and bias, %, over every point and over the counted
/// points.
pub fn mixture_printed(input: &Value) -> Result<Outputs, String> {
    use fs_transport::liquid_viscosity::methane::Root;
    let inp: MixturePrintedInput = parse(input)?;
    if inp.cite.len() != inp.points.len() {
        return Err("one citation per point".into());
    }
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = components(&names)?;
    let m: f64 = inp.x.iter().zip(&comps).map(|(x, c)| x * c.molar_mass).sum();
    let (mut c_all, mut c_in, mut p_all, mut p_in) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    // Counted points split at RHOC: [Chung gas, Chung dense, Pedersen gas, Pedersen dense].
    let mut split: [Vec<f64>; 4] = Default::default();
    for &[t, p, rho, lambda, counted] in &inp.points {
        let st = PhaseState {
            t,
            p,
            x: &inp.x,
            components: &comps,
            density: rho * m,
            molar_mass: m,
        };
        let root = if rho > inp.rhoc { Root::Densest } else { Root::Lightest };
        let c = 100.0 * (tcond::chung_phase(&st).map_err(|e| e.text())?.value / lambda - 1.0);
        let s = 100.0 * (tcond::pedersen_phase(&st, root).map_err(|e| e.text())?.value / lambda - 1.0);
        c_all.push(c);
        p_all.push(s);
        #[allow(clippy::float_cmp, reason = "counted is a 0 / 1 flag from the case file")]
        if counted == 1.0 {
            c_in.push(c);
            p_in.push(s);
            let dense = usize::from(rho > inp.rhoc);
            split[dense].push(c);
            split[2 + dense].push(s);
        }
    }
    let mut out = Outputs::new();
    for (k, d) in [
        ("chung", &c_all),
        ("chung_counted", &c_in),
        ("pedersen", &p_all),
        ("pedersen_counted", &p_in),
        ("chung_counted_gas", &split[0]),
        ("chung_counted_dense", &split[1]),
        ("pedersen_counted_gas", &split[2]),
        ("pedersen_counted_dense", &split[3]),
    ] {
        let (aad, bias, n) = stats(d);
        out.insert(format!("{k}.aad"), aad);
        out.insert(format!("{k}.bias"), bias);
        out.insert(format!("{k}.n"), n);
    }
    Ok(out)
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RiceTejaInput {
    compounds: Vec<String>,
    x: Vec<f64>,
    /// [T K, P Pa, reference or measured conductivity W/(m K), counted (1) or not (0)].
    points: Vec<[f64; 4]>,
    /// One citation per point, where the source is a table of measurements.
    #[serde(default)]
    cite: Vec<String>,
}

/// V059 Rice-Teja (M5-3b stage 2, D148): the liquid method over the reference library from T, P and composition, on
/// the leave-one-out path (Q-RT13: a pure fluid takes its pair, never its own reference). AAD, bias and largest deviation, %, over the counted
/// points the method answers, and the count it refuses.
pub fn rice_teja(input: &Value) -> Result<Outputs, String> {
    let inp: RiceTejaInput = parse(input)?;
    if !inp.cite.is_empty() && inp.cite.len() != inp.points.len() {
        return Err("one citation per point".into());
    }
    let names: Vec<&str> = inp.compounds.iter().map(String::as_str).collect();
    let comps = components(&names)?;
    let m: f64 = inp.x.iter().zip(&comps).map(|(x, c)| x * c.molar_mass).sum();
    let (mut dev, mut refused) = (Vec::new(), 0.0);
    for &[t, p, lambda, counted] in &inp.points {
        #[allow(clippy::float_cmp, reason = "counted is a 0 / 1 flag from the case file")]
        if counted != 1.0 {
            continue;
        }
        // Rice-Teja takes no density; the phase density is not read.
        let st = PhaseState {
            t,
            p,
            x: &inp.x,
            components: &comps,
            density: 0.0,
            molar_mass: m,
        };
        match fs_transport::rice_teja::rice_teja_leave_one_out(&st) {
            Ok(v) => dev.push(100.0 * (v.value / lambda - 1.0)),
            Err(TransportError::Refused(_)) => refused += 1.0,
            Err(e) => return Err(e.text()),
        }
    }
    let (aad, bias, n) = stats(&dev);
    let max = dev.iter().fold(0.0_f64, |a, d| a.max(d.abs()));
    Ok(Outputs::from([
        ("aad".to_string(), aad),
        ("bias".to_string(), bias),
        ("max".to_string(), max),
        ("n".to_string(), n),
        ("n_refused".to_string(), refused),
    ]))
}
