//! Targets of the plus-fraction characterisation cases V065 (split), V066 (lumping) and V067 (mixing and
//! weaving), task M5A-3 (D152): the engine against Pedersen, Christensen and Shaikh (2024) Tables 5.8, 5.9 and
//! 5.12 (consistency: the book's own calculated tables).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use fs_components::PedersenSet;
use fs_components::fluid::{CharacterisedFluid, FluidSpec, characterise_fluid, mix_fluids, weave_fluids};
use fs_components::plus_fraction::{PlusSpec, ScnMolarMass, ScnSpec, SplitSpec};
use serde::Deserialize;
use serde_json::Value;

const KELVIN: f64 = 273.15;

fn parse<T: for<'de> Deserialize<'de>>(input: &Value) -> Result<T, String> {
    T::deserialize(input).map_err(|e| format!("input: {e}"))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Scn {
    n: u32,
    amount: f64,
    /// g/mol.
    molar_mass: f64,
    /// g/cm3 at 15 C.
    rho15: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Fluid {
    #[serde(default)]
    name: String,
    /// (database name, amount).
    #[serde(default)]
    defined: Vec<(String, f64)>,
    scns: Vec<Scn>,
    plus: Scn,
    #[serde(default)]
    fraction: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Input {
    fluids: Vec<Fluid>,
    c_max: u32,
    molar_mass: String,
    eos: String,
    #[serde(default)]
    groups: Option<usize>,
    /// "single", "mix" or "weave".
    #[serde(default)]
    blend: Option<String>,
}

fn eos(s: &str) -> Result<PedersenSet, String> {
    match s {
        "srk" => Ok(PedersenSet::Srk),
        "pr" => Ok(PedersenSet::PengRobinson),
        o => Err(format!("eos '{o}' (srk, pr)")),
    }
}

fn spec(f: &Fluid, inp: &Input) -> Result<FluidSpec, String> {
    let rule = match inp.molar_mass.as_str() {
        "table-2.3-then-eq-5.22" => ScnMolarMass::Table23ThenEq522,
        "eq-5.22" => ScnMolarMass::Eq522,
        o => return Err(format!("molarMass '{o}'")),
    };
    Ok(FluidSpec {
        name: f.name.clone(),
        defined: f.defined.clone(),
        split: SplitSpec {
            scns: f
                .scns
                .iter()
                .map(|s| ScnSpec {
                    carbon_number: s.n,
                    amount: s.amount,
                    molar_mass: s.molar_mass,
                    rho15: Some(s.rho15 * 1000.0),
                })
                .collect(),
            plus: PlusSpec {
                carbon_number: f.plus.n,
                amount: f.plus.amount,
                molar_mass: f.plus.molar_mass,
                rho15: f.plus.rho15 * 1000.0,
            },
            c_max: inp.c_max,
            molar_mass: rule,
            generalized_density: None,
        },
    })
}

/// The characterised fluid of a case's `input` (used by the V065-V067 cases and by tests on their fluids).
pub fn fluid_of_input(input: &Value) -> Result<CharacterisedFluid, String> {
    build(&parse(input)?)
}

fn build(inp: &Input) -> Result<CharacterisedFluid, String> {
    let set = eos(&inp.eos)?;
    let specs: Vec<(f64, FluidSpec)> = inp
        .fluids
        .iter()
        .map(|f| Ok((f.fraction.unwrap_or(1.0), spec(f, inp)?)))
        .collect::<Result<_, String>>()?;
    let r = match inp.blend.as_deref() {
        None | Some("single") => match specs.as_slice() {
            [(_, s)] => characterise_fluid(s, set, inp.groups),
            _ => return Err("blend 'single' takes one fluid".into()),
        },
        Some("mix") => mix_fluids(&specs, set, inp.groups),
        Some("weave") => weave_fluids(&specs, set, inp.groups),
        Some(o) => return Err(format!("blend '{o}'")),
    };
    r.map_err(|e| e.to_string())
}

/// Mole percent, weight percent, molar mass, density, Tc (C and K), Pc (bar), omega of every pseudo-component, by
/// name; the defined compounds' mole and weight percent.
fn report(f: &CharacterisedFluid) -> Outputs {
    let mut out = Outputs::new();
    let mw: Vec<f64> = f.set.iter().map(|c| c.molar_mass.value * 1e3).collect();
    let mass: Vec<f64> = f.z.iter().zip(&mw).map(|(z, m)| z * m).collect();
    let total = fs_numerics::sum(&mass);
    for (i, c) in f.set.iter().enumerate() {
        let name = f.set.requested_name(i).unwrap_or(&c.name).to_owned();
        out.insert(format!("{name}.molPercent"), f.z[i] * 100.0);
        out.insert(format!("{name}.weightPercent"), mass[i] / total * 100.0);
        if let Some(p) = i.checked_sub(f.n_defined).and_then(|k| f.pseudos.get(k)) {
            out.insert(format!("{name}.molarMass"), p.molar_mass);
            out.insert(format!("{name}.rho15"), p.rho15 / 1000.0);
            out.insert(format!("{name}.tcC"), p.tc - KELVIN);
            out.insert(format!("{name}.tcK"), p.tc);
            out.insert(format!("{name}.pcBar"), p.pc / 1e5);
            out.insert(format!("{name}.omega"), p.omega);
        }
    }
    let z: f64 = fs_numerics::sum(&f.z);
    out.insert("sumMolPercent".into(), z * 100.0);
    out
}

/// V065, V066, V067 (characterised columns): split, optionally lump, mix or weave; report every component.
pub fn characterise(input: &Value) -> Result<Outputs, String> {
    let inp: Input = parse(input)?;
    Ok(report(&build(&inp)?))
}

/// V067 identities: (1) the weave's mole amounts equal the fluid fractions times each fluid's own characterised
/// amounts (Table 5.12's construction); (2) mixing a fluid with itself returns it; (3) mixed-then-lumped and
/// weaved blends carry the same total C7+ mass per mole of blend; (4) mixing conserves moles of every SCN.
pub fn blend_identities(input: &Value) -> Result<Outputs, String> {
    let inp: Input = parse(input)?;
    if inp.fluids.len() != 2 {
        return Err("two fluids".into());
    }
    let set = eos(&inp.eos)?;
    let specs: Vec<(f64, FluidSpec)> = inp
        .fluids
        .iter()
        .map(|f| Ok((f.fraction.unwrap_or(1.0), spec(f, &inp)?)))
        .collect::<Result<_, String>>()?;
    let e = |x: fs_components::fluid::FluidError| x.to_string();
    let frac_sum = specs[0].0 + specs[1].0;
    let mut out = Outputs::new();

    // (1) weave against the single fluids.
    let weave = weave_fluids(&specs, set, inp.groups).map_err(e)?;
    let mut worst: f64 = 0.0;
    for (k, (fr, s)) in specs.iter().enumerate() {
        let one = characterise_fluid(s, set, inp.groups).map_err(e)?;
        for (i, p) in weave.pseudos.iter().enumerate() {
            if weave.pseudo_fluid[i] != Some(k) {
                continue;
            }
            let (j, own) = one
                .pseudos
                .iter()
                .enumerate()
                .find(|(_, o)| o.first == p.first && o.last == p.last)
                .ok_or("weave pseudo-component not in its fluid")?;
            let own_z = one.z[one.n_defined + j];
            worst = worst.max((weave.z[weave.n_defined + i] - fr / frac_sum * own_z).abs());
            worst = worst.max((p.tc - own.tc).abs() / own.tc);
        }
    }
    out.insert("weave.maxDeviation".into(), worst);

    // (2) a fluid mixed with itself.
    let a = &specs[0].1;
    let self_mix = mix_fluids(&[(0.3, a.clone()), (0.7, a.clone())], set, inp.groups).map_err(e)?;
    let alone = characterise_fluid(a, set, inp.groups).map_err(e)?;
    let mut dev: f64 = 0.0;
    if self_mix.z.len() != alone.z.len() {
        return Err("self-mix changed the component count".into());
    }
    for (x, y) in self_mix.z.iter().zip(&alone.z) {
        dev = dev.max((x - y).abs());
    }
    for (p, q) in self_mix.pseudos.iter().zip(&alone.pseudos) {
        for (u, v) in [(p.tc, q.tc), (p.pc, q.pc), (p.omega, q.omega), (p.rho15, q.rho15)] {
            dev = dev.max((u - v).abs() / v.abs());
        }
    }
    out.insert("selfMix.maxDeviation".into(), dev);

    // (3) mass per mole of blend, mixed (lumped) against weaved.
    let mix = mix_fluids(&specs, set, inp.groups).map_err(e)?;
    let molar_mass = |f: &CharacterisedFluid| {
        let v: Vec<f64> = f.set.iter().zip(&f.z).map(|(c, z)| c.molar_mass.value * z).collect();
        fs_numerics::sum(&v)
    };
    out.insert(
        "mixVsWeave.molarMassRelative".into(),
        (molar_mass(&mix) / molar_mass(&weave) - 1.0).abs(),
    );

    // (4) unlumped mix: moles of every SCN conserved.
    let mix_scn = mix_fluids(&specs, set, None).map_err(e)?;
    let singles: Vec<CharacterisedFluid> = specs
        .iter()
        .map(|(_, s)| characterise_fluid(s, set, None).map_err(e))
        .collect::<Result<_, _>>()?;
    let mut cons: f64 = 0.0;
    for (k, p) in mix_scn.pseudos.iter().enumerate() {
        let mut want = 0.0;
        for ((fr, _), s) in specs.iter().zip(&singles) {
            if let Some(j) = s.pseudos.iter().position(|q| q.first == p.first) {
                want += fr / frac_sum * s.z[s.n_defined + j];
            }
        }
        cons = cons.max((mix_scn.z[mix_scn.n_defined + k] - want).abs());
    }
    out.insert("mix.scnMolesConserved".into(), cons);
    Ok(out)
}
