//! `characterizeFluid` (task M5A-3, D152; D150 Q-A1 (a)): the compositional route to pseudo-components, returning
//! the `assay` result type.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::contract::{AssayResult, CharacterizeFluidRequest, Hypothetical, PseudoComponentInfo, ReservoirFluid};
use fs_components::assay::bulk::{BulkPart, WATSON_K_MEABP, bulk_watson_k};
use fs_components::fluid::{CharacterisedFluid, FluidSpec, SG_DIVISOR, characterise_fluid, mix_fluids, weave_fluids};
use fs_components::plus_fraction::{C_MAX_DEFAULT, GeneralizedDensity, PlusSpec, ScnMolarMass, ScnSpec, SplitSpec};
use fs_components::{Compound, PedersenSet};
use fs_numerics::sum;
use fs_thermo::EosFamily;
use std::collections::BTreeMap;

/// The Pedersen coefficient set of a property package, and whether the fluid is then taken to PR78 (D152 Q-B10).
fn set_of(package: &str) -> Result<(PedersenSet, bool), String> {
    Ok(match crate::family_of(Some(package))? {
        EosFamily::Srk => (PedersenSet::Srk, false),
        EosFamily::PengRobinson => (PedersenSet::PengRobinson, false),
        EosFamily::PengRobinson78 => (PedersenSet::PengRobinson, true),
    })
}

fn spec(f: &ReservoirFluid, c_max: u32, rule: ScnMolarMass) -> Result<FluidSpec, String> {
    let generalized_density = match f.generalized_density.as_deref() {
        None => None,
        Some("paraffinic") => Some(GeneralizedDensity::Paraffinic),
        Some("aromaticNaphthenic") => Some(GeneralizedDensity::AromaticNaphthenic),
        Some(o) => {
            return Err(format!(
                "characterizeFluid: generalizedDensity '{o}' (paraffinic, aromaticNaphthenic)"
            ));
        }
    };
    let plus_density = f.plus.density_15c.ok_or_else(|| {
        format!(
            "characterizeFluid: fluid '{}': the plus fraction needs density15c",
            f.name
        )
    })?;
    Ok(FluidSpec {
        name: f.name.clone(),
        defined: f.defined.iter().map(|d| (d.compound.clone(), d.amount)).collect(),
        split: SplitSpec {
            scns: f
                .carbon_numbers
                .iter()
                .map(|s| ScnSpec {
                    carbon_number: s.carbon_number,
                    amount: s.amount,
                    molar_mass: s.molecular_weight,
                    rho15: s.density_15c,
                })
                .collect(),
            plus: PlusSpec {
                carbon_number: f.plus.carbon_number,
                amount: f.plus.amount,
                molar_mass: f.plus.molecular_weight,
                rho15: plus_density,
            },
            c_max,
            molar_mass: rule,
            generalized_density,
        },
    })
}

/// The characterised fluid of a request.
pub(crate) fn characterise(req: &CharacterizeFluidRequest) -> Result<CharacterisedFluid, String> {
    let (set, pr78) = set_of(&req.property_package)?;
    let rule = match req.scn_molecular_weight.as_deref() {
        None | Some("table2.3ThenEq5.22") => ScnMolarMass::Table23ThenEq522,
        Some("eq5.22") => ScnMolarMass::Eq522,
        Some(o) => {
            return Err(format!(
                "characterizeFluid: scnMolecularWeight '{o}' (table2.3ThenEq5.22, eq5.22)"
            ));
        }
    };
    let c_max = req.c_max.unwrap_or(C_MAX_DEFAULT);
    let specs: Vec<(f64, FluidSpec)> = req
        .fluids
        .iter()
        .map(|f| Ok((f.fraction.unwrap_or(1.0), spec(f, c_max, rule)?)))
        .collect::<Result<_, String>>()?;
    let r = match (specs.as_slice(), req.blend.as_deref()) {
        ([], _) => return Err("characterizeFluid: no fluid given".into()),
        ([(_, s)], None) => characterise_fluid(s, set, req.groups),
        ([_], Some(_)) => return Err("characterizeFluid: blend needs two or more fluids".into()),
        (_, None | Some("mix")) => mix_fluids(&specs, set, req.groups),
        (_, Some("weave")) => weave_fluids(&specs, set, req.groups),
        (_, Some(o)) => return Err(format!("characterizeFluid: blend '{o}' (mix, weave)")),
    };
    let f = r.map_err(|e| format!("characterizeFluid: {e}"))?;
    if pr78 {
        f.for_pr78().map_err(|e| format!("characterizeFluid: {e}"))
    } else {
        Ok(f)
    }
}

/// The `eosSet` of a characterised fluid's hypotheticals (D156 Q-G2).
pub(crate) fn eos_set(f: &CharacterisedFluid) -> &'static str {
    match (f.eos, f.pr78) {
        (PedersenSet::Srk, _) => "srk",
        (PedersenSet::PengRobinson, false) => "pr",
        (PedersenSet::PengRobinson, true) => "pr78",
    }
}

fn source(c: &Compound) -> BTreeMap<String, String> {
    let mut m = BTreeMap::from([
        ("criticalTemperature".to_string(), c.tc.source.to_string()),
        ("criticalPressure".to_string(), c.pc.source.to_string()),
        ("acentricFactor".to_string(), c.omega.source.to_string()),
    ]);
    for (k, v) in [
        ("normalBoilingPoint", &c.tb),
        ("criticalVolume", &c.vc),
        ("enthalpyOfFormation", &c.hf_ig_298),
        ("parachor", &c.parachor),
        ("carbonNumber", &c.carbon_number),
    ] {
        if let Some(v) = v {
            m.insert(k.to_string(), v.source.to_string());
        }
    }
    if let Some(cp) = &c.cp_ig {
        m.insert("idealGasHeatCapacity".to_string(), cp.source.to_string());
    }
    m
}

/// The `AssayResult` of a characterised fluid: the pseudo-components as hypotheticals (K, Pa, kg/kmol, SG
/// 60 F / 60 F), the whole fluid's mole fractions, and bulk SG, molecular weight and Watson K of the C7+ part.
pub(crate) fn result(f: &CharacterisedFluid) -> AssayResult {
    let mut hypotheticals = Vec::new();
    let mut pseudo_components = Vec::new();
    let mut composition = BTreeMap::new();
    let (mut zs, mut zm, mut vol, mut parts) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (i, c) in f.set.iter().enumerate() {
        let name = f.set.requested_name(i).unwrap_or(&c.name).to_owned();
        composition.insert(name.clone(), f.z[i]);
        let Some(p) = i.checked_sub(f.n_defined).and_then(|k| f.pseudos.get(k)) else {
            continue;
        };
        let sg = p.rho15 / SG_DIVISOR;
        let mass = f.z[i] * p.molar_mass;
        zs.push(f.z[i]);
        zm.push(mass);
        vol.push(mass / p.rho15);
        if let Some(tb) = &c.tb {
            parts.push(BulkPart {
                tb: tb.value,
                moles: f.z[i],
                volume: mass / p.rho15,
            });
        }
        hypotheticals.push(Hypothetical {
            name: name.clone(),
            normal_boiling_point: c.tb.as_ref().map(|v| v.value),
            molecular_weight: Some(p.molar_mass),
            specific_gravity: Some(sg),
            critical_temperature: Some(p.tc),
            critical_pressure: Some(p.pc),
            acentric_factor: Some(p.omega),
            critical_volume: c.vc.as_ref().map(|v| v.value),
            carbon_number: c.carbon_number.as_ref().map(|v| v.value),
            density_15c: Some(p.rho15),
            eos_set: Some(eos_set(f).to_string()),
            viscosity_correction: Vec::new(),
        });
        pseudo_components.push(PseudoComponentInfo {
            name,
            first_carbon_number: Some(p.first),
            last_carbon_number: Some(p.last),
            carbon_number: Some(p.carbon_number),
            density_15c: Some(p.rho15),
            methods: source(c),
            ..Default::default()
        });
    }
    let (z, m) = (sum(&zs), sum(&zm));
    let mut warnings = f.warnings.clone();
    let sg_bulk = if m > 0.0 { m / sum(&vol) / SG_DIVISOR } else { 0.0 };
    let kw = if parts.len() == zm.len() {
        bulk_watson_k(&parts, sg_bulk)
    } else {
        None
    };
    let watson_k = kw.unwrap_or_else(|| {
        warnings.push(
            "Watson K: the C7+ part has no mean average boiling point (no C7+, or a pseudo-component without a \
             normal boiling point); reported as 0"
                .into(),
        );
        0.0
    });
    let mut methods = f.methods.clone();
    methods.push(format!(
        "SG = density at 15 C / {SG_DIVISOR} kg/m3 (Pedersen et al. 2024 pp. 149, 224); Watson K of the C7+ part \
         ({WATSON_K_MEABP}): Riazi 2005 Eq. 2.13 on the MeABP (Eqs. 3.3-3.5, pp. 100-101) and the bulk SG"
    ));
    AssayResult {
        hypotheticals,
        composition,
        cuts: Vec::new(),
        tbp: Vec::new(),
        specific_gravity: sg_bulk,
        molecular_weight: if z > 0.0 { m / z } else { 0.0 },
        watson_k,
        warnings,
        pseudo_components,
        methods,
        ..Default::default()
    }
}

/// `characterizeFluid`.
pub(crate) fn characterize_fluid(params_json: &str) -> Result<AssayResult, (&'static str, String)> {
    let req: CharacterizeFluidRequest = serde_json::from_str(params_json).map_err(|e| {
        (
            "invalid_request",
            format!("characterizeFluid: the request could not be read: {e}"),
        )
    })?;
    characterise(&req)
        .map(|f| result(&f))
        .map_err(|e| ("invalid_request", e))
}
