//! The JSON contract and its entry point.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md sections 4.9, 5, 6; docs/M6-DESIGN.md section 4 (the whole flowsheet contract, D191). Built so far (task M3-7, D64): a minimal `solve` that
//! calculates feed material streams specified by temperature and pressure (PT flash and stream properties) with
//! Peng-Robinson or SRK. Task M3-6 (D71) adds the valve: a valve fed by a solved stream gives its outlet stream
//! by a PH flash at the outlet pressure (isenthalpic). Every other object is reported, per object, as not solvable
//! by this build and why; the flowsheet solver and the other unit operations arrive with milestone 6.

mod assay;
mod characterize;
pub mod contract;
mod hypothetical;
mod packages;
mod petroleum;
mod steam;
mod stream_keys;

use contract::{
    EngineError, Flowsheet, MessageLevel, ObjectResult, ObjectStatus, PhaseResult, Reason, ReasonCode, SimObject,
    SolveResult, SolveStatus, SolverMessage,
};
use fs_components::{ComponentSet, Database};
use fs_flash::{
    EnergyFlashOptions, FlashOptions, StreamProps, WaterHandling, flash_ph_water, flash_pt_water, incomplete_present,
    stream_props, stream_props_without_energy,
};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, LiquidDensityMethod, PhaseLabel, Prop};
use std::collections::BTreeMap;

/// The engine's version, written into every result.
pub const ENGINE_VERSION: &str = env!("CARGO_PKG_VERSION");

/// Methods of the contract (ARCHITECTURE 6) this build does not answer yet: `not_implemented`, never an empty
/// success.
const KNOWN_METHODS: &[&str] = &[
    "propertyPackages",
    "searchCompounds",
    "compoundCatalogue",
    "compoundBasis",
    "estimateHypotheticals",
    "interactionParameters",
    "phaseEnvelope",
    "criticalPoints",
    "propertySweep",
    "comparePackages",
    "binaryDiagram",
    "ternary",
    "pvt",
    "relief",
    "depressuring",
    "pvtRegression",
    "dynamics",
    "assay",
    "structureCompound",
    "regressVle",
    "optimise",
    "findReactions",
];

fn error_doc(code: &str, message: impl Into<String>) -> String {
    let e = EngineError {
        code: code.into(),
        message: message.into(),
    };
    serde_json::json!({ "error": e }).to_string()
}

/// The only entry point both targets use. Never panics; always returns a JSON document: `{"result": ...}` or
/// `{"error": {"code", "message"}}`.
pub fn handle(method: &str, params_json: &str) -> String {
    match method {
        "ping" => serde_json::json!({ "result": {
            "status": "ok", "engineVersion": ENGINE_VERSION, "dwsimVersion": "" } })
        .to_string(),
        "solve" => match serde_json::from_str::<Flowsheet>(params_json) {
            Ok(fs) => serde_json::json!({ "result": solve(&fs) }).to_string(),
            Err(e) => error_doc(
                "invalid_request",
                format!("solve: the flowsheet could not be read: {e}"),
            ),
        },
        "characterizeFluid" => match characterize::characterize_fluid(params_json) {
            Ok(r) => serde_json::json!({ "result": r }).to_string(),
            Err((code, e)) => error_doc(code, e),
        },
        "assay" => match assay::assay(params_json) {
            Ok(r) => serde_json::json!({ "result": r }).to_string(),
            Err((code, e)) => error_doc(code, e),
        },
        "petroleumProperties" => match petroleum::petroleum_properties(params_json) {
            Ok(r) => serde_json::json!({ "result": r }).to_string(),
            Err((code, e)) => error_doc(code, e),
        },
        "exportDwsim" | "importDwsim" => error_doc(
            "unsupported",
            "DWSIM file formats are not read or written by this engine (D19)",
        ),
        m if KNOWN_METHODS.contains(&m) => error_doc("not_implemented", format!("{m} is not implemented yet")),
        m => error_doc("unknown_method", format!("unknown method '{m}'")),
    }
}

fn message(level: MessageLevel, text: impl Into<String>, object: Option<&str>) -> SolverMessage {
    SolverMessage {
        level,
        text: text.into(),
        object_id: object.map(str::to_string),
    }
}

fn invalid(messages: Vec<SolverMessage>, text: String) -> SolveResult {
    let mut messages = messages;
    messages.push(message(MessageLevel::Error, text, None));
    SolveResult {
        status: SolveStatus::Invalid,
        elapsed_ms: 0,
        iterations: None,
        engine_version: ENGINE_VERSION.into(),
        dwsim_version: String::new(),
        messages,
        objects: BTreeMap::new(),
    }
}

/// The cubic equation of a package name (ARCHITECTURE 6).
fn family_of(name: Option<&str>) -> Result<EosFamily, String> {
    match packages::find(name)? {
        packages::Package::Cubic(f) => Ok(f),
        packages::Package::SteamTables => Err("the Steam Tables are not a cubic equation of state".into()),
    }
}

/// What makes a request invalid whatever its package (docs/M6-DESIGN.md 4.2, 4.3; D191).
fn check_request(fs: &Flowsheet) -> Result<(), String> {
    if fs.schema_version != contract::SCHEMA_VERSION {
        return Err(format!(
            "schemaVersion {} is not one this engine reads ({} is)",
            fs.schema_version,
            contract::SCHEMA_VERSION
        ));
    }
    for (k, o) in fs.objects.iter().enumerate() {
        if fs.objects[..k].iter().any(|q| q.id == o.id) {
            return Err(format!("two objects have the id '{}'", o.id));
        }
    }
    if !fs.black_oils.is_empty() {
        return Err("black oils need the Black Oil package, which is not available yet (milestone 6)".into());
    }
    Ok(())
}

struct Model {
    pkg: CubicPackage,
    names: Vec<String>,
    /// `waterHandling` (D105): the PT flash of feed streams only.
    water: WaterHandling,
    /// `waterDew` (D113): the water dew point and content of every solved material stream.
    water_dew: bool,
    /// `waterContentBasis` (D113); the default, wet gas, is decided by HYSYS R15 (D119).
    content_basis: fs_flash::ContentBasis,
    /// `transport` (D142): the transport-property methods.
    transport: fs_transport::TransportConfig,
    /// The component data the transport methods take, in the order of `names` (D143).
    transport_components: Vec<fs_transport::TransportComponent>,
    /// What the user should know about the density of heavy pseudo-components (D164).
    density_warnings: Vec<String>,
    /// Ideal-liquid molar volumes at 60 F (D191).
    std_volumes: Vec<Result<f64, String>>,
    /// The request names its enthalpy basis.
    basis_named: bool,
}

pub(crate) use fs_thermo::density::{RHO_WATER_60F, T_60F};

/// Each hypothetical's density at 15 C for the Pedersen shift, given or 1000 SG (D156 Q-G3); `None` for database
/// compounds.
fn flowsheet_rho15(fs: &Flowsheet, set: &ComponentSet) -> Vec<Option<f64>> {
    let key = |s: &str| s.trim().to_ascii_lowercase();
    set.iter()
        .map(|c| {
            let h = fs.hypotheticals.iter().find(|h| key(&h.name) == key(&c.name))?;
            Some(
                h.density_15c
                    .unwrap_or_else(|| h.specific_gravity.unwrap_or(0.0) * fs_components::fluid::SG_DIVISOR),
            )
        })
        .collect()
}

/// End of the stated range of the density constants' correlation, kg/mol (Riazi 2005, Table 2.16, p. 83).
const DENSITY_CONSTANTS_M_MAX: f64 = 0.700;

/// D164: the pressure effect is too weak for very heavy pseudo-components, and their constants are extrapolated.
fn heavy_density_warning(set: &ComponentSet, data: &[Option<fs_thermo::DensityDatum>]) -> Option<String> {
    let names = |test: &dyn Fn(&fs_components::Compound, f64) -> bool| -> Vec<&str> {
        set.iter()
            .zip(data)
            .filter(|(c, d)| d.is_some_and(|d| test(c, d.constants.map_or(c.omega.value, |k| k.omega))))
            .map(|(c, _)| &*c.name)
            .collect()
    };
    let heavy = names(&|_, omega| omega > fs_thermo::pseudo_density::OMEGA_WARNING);
    if heavy.is_empty() {
        return None;
    }
    let mut text = format!(
        "liquid density: {} {} an acentric factor above 1. A liquid rich in such heavy components becomes denser \
         with pressure more slowly here than it really does: on two measured bitumens the method gave 55 to 79 % \
         of the real increase, a density up to 1.5 % low at 10 MPa. At low pressure it follows the given density \
         (D164)",
        heavy.join(", "),
        if heavy.len() == 1 { "has" } else { "have" }
    );
    let beyond = names(&|c, _| c.molar_mass.value > DENSITY_CONSTANTS_M_MAX);
    if !beyond.is_empty() {
        text += &format!(
            ". The critical constants behind its temperature and pressure effect (Kesler-Lee) are extrapolated for {}: \
             their stated range ends at a molar mass of 700",
            beyond.join(", ")
        );
    }
    Some(text)
}

/// D165: a further hydrocarbon liquid that is mainly, by mass, pseudo-components boiling above
/// [`fs_components::TWU_TB_MAX`]. Such cuts come from the assumed end of a distillation curve, and the EOS separates them
/// from the crude (HYSYS does too, from 400 K, R18). `liquids`: the key and composition of each non-aqueous liquid.
fn heavy_liquid_warnings(set: &ComponentSet, liquids: &[(&str, &[f64])]) -> Vec<String> {
    if liquids.len() < 2 {
        return Vec::new();
    }
    let share = |x: &[f64]| {
        let (mut heavy, mut all) = (0.0, 0.0);
        for (c, &xi) in set.iter().zip(x) {
            let m = xi * c.molar_mass.value;
            all += m;
            if c.origin == fs_components::Origin::Hypothetical
                && c.tb.as_ref().is_some_and(|t| t.value > fs_components::TWU_TB_MAX)
            {
                heavy += m;
            }
        }
        heavy / all
    };
    liquids
        .iter()
        .filter(|(_, x)| share(x) > 0.5)
        .map(|(key, _)| {
            format!(
                "{key}: this separate liquid is mainly pseudo-components boiling above {:.0} K. Their constants are \
                 extrapolated, and often their amounts too (from the assumed end of the distillation curve): no \
                 measurement confirms that it separates (D165)",
                fs_components::TWU_TB_MAX
            )
        })
        .collect()
}

/// The reason text of the free-water aqueous phase's dissolved gas (owner's ruling, D105).
const FREE_WATER_REASON: &str = "dissolved gas not calculated: free-water mode";

/// The flowsheet's thermodynamic package (component set with its hypotheticals, EOS with k_ij, basis, liquid density,
/// volume shift) exactly as `solve` builds it, for checks that take a flowsheet's fluid outside a solve (D156, V068).
pub fn package(fs: &Flowsheet) -> Result<CubicPackage, String> {
    let mut info = Vec::new();
    build_model(fs, &mut info).map(|m| m.pkg)
}

fn build_model(fs: &Flowsheet, info: &mut Vec<String>) -> Result<Model, String> {
    let family = family_of(fs.property_package.as_deref())?;
    let mut completed = fs.clone();
    for h in &mut completed.hypotheticals {
        let (c, estimates) = hypothetical::complete(h)?;
        *h = c;
        info.extend(estimates);
    }
    let fs = &completed;
    let (set, data) = flowsheet_set(fs, family)?;
    let consts: Vec<CubicConstants> = set
        .iter()
        .map(|c| CubicConstants {
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            water: c.family == fs_components::Family::Water,
        })
        .collect();
    let mut cfg = EosConfig::new(family, consts.len());
    // D156: a flowsheet whose hypotheticals are all Pedersen-characterised (`eosSet`) takes Pedersen et al.'s whole
    // k_ij set; assay cuts and ordinary mixtures keep D63; with both kinds of hypothetical, D63 (said in the info).
    let pedersen = fs.hypotheticals.iter().filter(|h| h.eos_set.is_some()).count();
    let hc = if pedersen > 0 && pedersen == fs.hypotheticals.len() {
        fs_thermo::HydrocarbonKij::Pedersen2024 { family }
    } else {
        if pedersen > 0 {
            info.push(
                "k_ij: Pedersen-characterised and other hypotheticals together: the engine's set (D63) for all, not \
                 Pedersen et al. 2024's (D156)"
                    .into(),
            );
        }
        fs_thermo::HydrocarbonKij::default()
    };
    let mut table = fs_thermo::database_kij(&set, hc).map_err(|e| e.to_string())?;
    for bp in &fs.interaction_parameters {
        let (Some(i), Some(j)) = (set.index_of(&bp.a), set.index_of(&bp.b)) else {
            return Err(format!(
                "interaction parameter {} / {}: not a compound of this flowsheet",
                bp.a, bp.b
            ));
        };
        if i == j {
            return Err(format!("interaction parameter {} / {}: the same compound", bp.a, bp.b));
        }
        table.set_request(i, j, bp.kij).map_err(|e| e.to_string())?;
    }
    let count = |f: fn(&fs_thermo::KijSource) -> bool| table.entries.iter().filter(|e| f(&e.source)).count();
    let n_pcs24 = count(|s| matches!(s, fs_thermo::KijSource::Pedersen2024 { .. }));
    if n_pcs24 > 0 {
        info.push(format!(
            "k_ij (D156): {n_pcs24} pair(s) from Pedersen et al. 2024 (p. 138, hydrocarbon pairs zero; Table 4.2 for \
             N2, CO2, H2S, with the CO2-C7+ and PR N2-CO2 misprints corrected); the rest as follows"
        ));
    }
    info.push(format!(
        "k_ij (D63): {} pair(s) Chueh-Prausnitz 1967 n = 1 (HYSYS parity, D25), {} Nishiumi et al. 1988, {} from \
         the request, {} with no source (0)",
        count(|s| matches!(s, fs_thermo::KijSource::ChuehPrausnitz1967 { .. })),
        count(|s| {
            matches!(
                s,
                fs_thermo::KijSource::Nishiumi1988 { .. } | fs_thermo::KijSource::Nishiumi1988Extrapolated { .. }
            )
        }),
        count(|s| matches!(s, fs_thermo::KijSource::Request)),
        count(|s| matches!(s, fs_thermo::KijSource::NotCovered { .. })),
    ));
    if family == EosFamily::Srk && n_pcs24 == 0 {
        info.push("k_ij: the sources were fitted with Peng-Robinson; used for SRK as they are".into());
    }
    // Water pairs (D90, D130): each one with its source, fitted, tested, provisional or a placeholder.
    for e in table.entries.iter().filter(|e| {
        matches!(
            e.source,
            fs_thermo::KijSource::WaterFitted { .. }
                | fs_thermo::KijSource::WaterTested { .. }
                | fs_thermo::KijSource::WaterBelowStandard { .. }
                | fs_thermo::KijSource::WaterCpaListed { .. }
                | fs_thermo::KijSource::WaterPlaceholder { .. }
                | fs_thermo::KijSource::Glycol { .. }
                | fs_thermo::KijSource::SoreideWhitson1992 { .. }
        )
    }) {
        let (a, b) = (
            set.requested_name(e.i).unwrap_or("?"),
            set.requested_name(e.j).unwrap_or("?"),
        );
        // A temperature-dependent pair (k1 or k2 set) has no single value; its label gives the form.
        let (_, d1, _) = table.matrix.at(e.i, e.j, 300.0);
        if d1 == 0.0 {
            info.push(format!("k_ij {a} / {b} = {}: {}", e.k, e.source.label()));
        } else {
            info.push(format!("k_ij {a} / {b} (temperature-dependent): {}", e.source.label()));
        }
    }
    for e in table.not_covered() {
        let (a, b) = (
            set.requested_name(e.i).unwrap_or("?"),
            set.requested_name(e.j).unwrap_or("?"),
        );
        info.push(format!("k_ij {a} / {b}: {}", e.source.label()));
    }
    cfg.kij = table.matrix;
    let eos = CubicEos::new(consts, cfg).map_err(|e| e.to_string())?;
    let mut pkg = CubicPackage::new(set, eos, Basis::default());
    let mut density_warnings = Vec::new();
    if data.iter().any(Option::is_some) {
        let d = fs_thermo::PseudoDensity::new(pkg.set.iter(), &data).map_err(|e| e.to_string())?;
        pkg.liquid_density = LiquidDensityMethod::Costald(d.constants(&pkg.set));
        pkg.pseudo_density = Some(d);
    }
    match fs.liquid_density.as_deref() {
        None | Some("costald") => {
            info.push(
                "liquid density: COSTALD (Hankinson-Thomson 1979), pressure correction Chueh-Prausnitz 1969 with V* \
                 and omega_SRK from the mole-fraction sum of the components' vapour pressures (HYSYS's rule); above a \
                 reduced temperature of 0.95 the equation of state's volume, stretched to meet it; for every phase denser \
                 than the critical volume, whatever its label (D167). Phases of more than half water: from their \
                 bubble pressure (D70)"
                    .into(),
            );
            if pkg.pseudo_density.is_some() {
                info.push(
                    "phases with pseudo-components: COSTALD with each one's characteristic volume from its own \
                     density and the pressure effect of Thomson et al. 1982, in every phase denser than the EOS \
                     critical volume; critical constants for density from its boiling point and SG, not the EOS's \
                     (D164)"
                        .into(),
                );
                density_warnings.extend(heavy_density_warning(&pkg.set, &data));
            }
        }
        Some("costaldHysys") => {
            if let LiquidDensityMethod::Costald(c) = pkg.liquid_density {
                pkg.liquid_density = LiquidDensityMethod::CostaldHysys(c);
            }
            info.push(
                "liquid density: HYSYS's rule at every temperature. Up to a reduced temperature of 0.95 it is the \
                 engine's default; from there it blends to the plain volume of the equation of state at 1.0. In that \
                 range the density can rise with temperature, by up to 14 % with Peng-Robinson and 8 % with SRK, and above \
                 it the volume is that of the equation of state, up to 11 % off for methane at 300 bar (D167)"
                    .into(),
            );
        }
        Some("eos") => {
            pkg.liquid_density = LiquidDensityMethod::Eos;
            pkg.pseudo_density = None;
            info.push("liquid density: from the equation of state".into());
        }
        Some(o) => {
            return Err(format!(
                "liquid density method '{o}' is not available (costald, costaldHysys, eos)"
            ));
        }
    }
    match fs.volume_shift.as_deref() {
        None | Some("none") => info.push("volume shift: none".into()),
        Some(m @ ("pedersen" | "pedersenT")) => {
            let consts: Vec<(f64, f64, f64)> = pkg
                .set
                .iter()
                .map(|c| (c.tc.value, c.pc.value, c.omega.value))
                .collect();
            let mw: Vec<f64> = pkg.set.iter().map(|c| c.molar_mass.value).collect();
            pkg.volume_shift = fs_thermo::VolumeShift::pedersen_c7plus(
                &pkg.eos,
                family != EosFamily::Srk,
                &consts,
                &mw,
                &flowsheet_rho15(fs, &pkg.set),
                m == "pedersenT",
            )
            .map_err(|e| format!("volume shift '{m}': {e}"))?;
            info.push(format!(
                "volume shift: Pedersen et al. (2024) {} for the hypotheticals (density at 15 C, or 1000 SG; applied \
                 to assay cuts as to C7+ fractions), Eq. 4.46 / 4.49 for the database compounds (D156 Q-G3){}",
                if m == "pedersenT" {
                    "Eq. 5.9 (linear in T)"
                } else {
                    "Eq. 5.6"
                },
                if pkg.liquid_density == LiquidDensityMethod::Eos {
                    ""
                } else {
                    "; the liquid density reported is COSTALD's (liquidDensity \"eos\" for the shifted EOS)"
                }
            ));
        }
        Some(o) => {
            return Err(format!(
                "volume shift '{o}' is not available (none, pedersen, pedersenT)"
            ));
        }
    }
    match fs.enthalpy_basis.as_deref() {
        None | Some("formation") => {
            info.push("enthalpy and entropy: formation basis, HYSYS-compatible heats of formation and datum".into())
        }
        Some(o) => return Err(format!("enthalpy basis '{o}' is not available (formation)")),
    }
    let water = match fs.water_handling.as_deref() {
        None | Some("rigorous") => WaterHandling::Rigorous,
        Some("free_water") => {
            info.push(
                "water handling: free water in every flash of feed streams (PT, PH, PS, P-VF, T-VF) and in valve \
                 outlets; vapour fraction of the whole stream; outside the PT flash no aqueous phase where pure \
                 liquid water cannot exist (D105, D114)"
                    .into(),
            );
            WaterHandling::FreeWater
        }
        Some(o) => return Err(format!("water handling '{o}' is not available (rigorous, free_water)")),
    };
    if water == WaterHandling::Rigorous {
        info.push("water handling: rigorous three-phase flash".into());
    }
    let content_basis = match fs.water_content_basis.as_deref() {
        None | Some("wet_gas") => fs_flash::ContentBasis::WetGas,
        Some("dry_gas") => fs_flash::ContentBasis::DryGas,
        Some(o) => return Err(format!("water content basis '{o}' is not available (wet_gas, dry_gas)")),
    };
    let transport = transport_config(fs.transport.as_ref(), fs.vapour_viscosity.as_deref())?;
    let water_dew = fs.water_dew.unwrap_or(false);
    if water_dew {
        info.push(format!(
            "water dew point and water content (D95, D111, D113): {} for every solved material stream; below 0 C \
             against subcooled liquid water (B1) and ice Ih (B2); content {}",
            match water {
                WaterHandling::Rigorous => "rigorous (W1)",
                WaterHandling::FreeWater => "free water",
            },
            content_basis.label(),
        ));
    }
    Ok(Model {
        names: fs.compounds.clone(),
        water,
        water_dew,
        content_basis,
        transport,
        transport_components: transport_components(fs, &pkg.set)?,
        density_warnings,
        std_volumes: stream_keys::std_molar_volumes(&pkg.set),
        basis_named: fs.enthalpy_basis.is_some(),
        pkg,
    })
}

/// The component data of the transport methods, each hypothetical with its viscosity correction (D176).
fn transport_components(fs: &Flowsheet, set: &ComponentSet) -> Result<Vec<fs_transport::TransportComponent>, String> {
    let key = |s: &str| s.trim().to_ascii_lowercase();
    set.iter()
        .map(|c| {
            let mut t = fs_transport::TransportComponent::from_compound(c);
            let given = fs.hypotheticals.iter().find(|h| key(&h.name) == key(&c.name));
            if let Some(h) = given.filter(|h| !h.viscosity_correction.is_empty()) {
                t.viscosity_correction = (h.viscosity_correction.iter())
                    .map(|k| (k.temperature, k.value))
                    .collect();
                if let (Some(tb), Some(sg)) = (t.tb, t.sg) {
                    fs_transport::cut_viscosity::tuning::check(tb, sg, &t.viscosity_correction)
                        .map_err(|why| format!("hypothetical '{}': viscosityCorrection: {why} (D176)", h.name))?;
                }
            }
            Ok(t)
        })
        .collect()
}

/// The flowsheet's compounds in the request's order, database compounds and hypotheticals (D156 Q-G1), with each
/// hypothetical's density datum: at 15 C, or its SG at 60 F (`None` for database compounds).
fn flowsheet_set(
    fs: &Flowsheet,
    family: EosFamily,
) -> Result<(ComponentSet, Vec<Option<fs_thermo::DensityDatum>>), String> {
    let db = Database::builtin();
    if fs.compounds.is_empty() {
        return Err(fs_components::ComponentError::Empty.to_string());
    }
    let key = |s: &str| s.trim().to_ascii_lowercase();
    for (k, h) in fs.hypotheticals.iter().enumerate() {
        if fs.hypotheticals[..k].iter().any(|o| key(&o.name) == key(&h.name)) {
            return Err(format!("hypothetical '{}' is given twice", h.name));
        }
        if !fs.compounds.iter().any(|c| key(c) == key(&h.name)) {
            return Err(format!("hypothetical '{}' is not listed in compounds", h.name));
        }
        if db.find(h.name.trim()).is_some() {
            return Err(format!(
                "hypothetical '{}' has the name of a database compound: rename it",
                h.name
            ));
        }
    }
    let mut set = ComponentSet::new_empty();
    let mut data = Vec::with_capacity(fs.compounds.len());
    let mut index = 0u32;
    for name in &fs.compounds {
        match fs.hypotheticals.iter().find(|h| key(&h.name) == key(name)) {
            Some(h) => {
                let c = hypothetical_compound(h, name, index, family)?;
                index += 1;
                let constants = density_constants(h);
                data.push(Some(match h.density_15c {
                    Some(rho) => fs_thermo::DensityDatum {
                        rho,
                        t: 288.15,
                        constants,
                    },
                    None => fs_thermo::DensityDatum {
                        rho: h.specific_gravity.unwrap_or(0.0) * RHO_WATER_60F,
                        t: T_60F,
                        constants,
                    },
                }));
                set.push_hypothetical(c).map_err(|e| e.to_string())?;
            }
            None => {
                set.push_database(db, name).map_err(|e| e.to_string())?;
                data.push(None);
            }
        }
    }
    Ok((set, data))
}

/// Source id of a flowsheet hypothetical's carbon number (D156 Q-G1).
const CARBON_NUMBER_GIVEN: &str = "flowsheet-hypothetical-given-d156";

/// Tc, Pc and omega of a hypothetical for the density method only: from its boiling point and SG by Kesler-Lee and
/// Lee-Kesler (Watson-K omega above Tbr 0.8, with which the density was tested; D165 changed the EOS default only),
/// whatever constants it was given or characterised with (D164). `None` when the two do not give any: the density
/// then uses its own, with a note.
fn density_constants(h: &contract::Hypothetical) -> Option<fs_thermo::DensityConstants> {
    let spec = fs_components::HypotheticalSpec {
        name: h.name.trim().to_owned(),
        nbp: Some(h.normal_boiling_point?),
        molar_mass: h.molecular_weight,
        sg: Some(h.specific_gravity?),
        ..Default::default()
    };
    let how = fs_components::Characterisation {
        critical: fs_components::PseudoMethod::LeeKesler,
        omega: fs_components::OmegaMethod::LeeKeslerWatson,
    };
    let c = fs_components::characterise(&spec, how, 0).ok()?.compound;
    Some(fs_thermo::DensityConstants {
        tc: c.tc.value,
        pc: c.pc.value,
        omega: c.omega.value,
    })
}

/// A flowsheet hypothetical as a compound: every property given, or estimated and named before this (D156 Q-G1 as amended by D190,
/// D191), the pseudo-component conventions of D150 Q-A17 and the given carbon number.
/// The ideal-gas Cp (Kesler-Lee 1976) and parachor (Pedersen Eq. 10.85) follow from the given MW, NBP, SG and omega
/// by the same functions as on the `assay` and `characterizeFluid` routes, so the compound is the route's own.
fn hypothetical_compound(
    h: &contract::Hypothetical,
    name: &str,
    index: u32,
    family: EosFamily,
) -> Result<fs_components::Compound, String> {
    // `hypothetical::complete` has filled every one of them (D191); a gap here is a fault of this engine.
    let need = |v: Option<f64>, what: &str| v.ok_or_else(|| format!("hypothetical '{}': {what} is missing", h.name));
    let nbp = need(h.normal_boiling_point, "normalBoilingPoint")?;
    let mw = need(h.molecular_weight, "molecularWeight")?;
    let sg = need(h.specific_gravity, "specificGravity")?;
    let tc = need(h.critical_temperature, "criticalTemperature")?;
    let pc = need(h.critical_pressure, "criticalPressure")?;
    let omega = need(h.acentric_factor, "acentricFactor")?;
    let vc = need(h.critical_volume, "criticalVolume")?;
    let cn = need(h.carbon_number, "carbonNumber")?;
    match h.eos_set.as_deref().map(str::trim) {
        None => {}
        Some(s) => {
            let want = match s {
                "srk" => EosFamily::Srk,
                "pr" => EosFamily::PengRobinson,
                "pr78" => EosFamily::PengRobinson78,
                o => return Err(format!("hypothetical '{}': eosSet '{o}' (srk, pr, pr78)", h.name)),
            };
            if want != family {
                return Err(format!(
                    "hypothetical '{}': its critical constants are Pedersen's {s} set, which belongs to another \
                     property package (D156 Q-G2); characterise the fluid for this package",
                    h.name
                ));
            }
        }
    }
    for (what, v) in [("criticalVolume", vc), ("carbonNumber", cn)] {
        if !(v.is_finite() && v > 0.0) {
            return Err(format!("hypothetical '{}': {what} {v} is not valid", h.name));
        }
    }
    if let Some(r) = h.density_15c
        && !(r.is_finite() && r > 0.0)
    {
        return Err(format!("hypothetical '{}': density15c {r} is not valid", h.name));
    }
    let spec = fs_components::HypotheticalSpec {
        name: name.trim().to_owned(),
        nbp: Some(nbp),
        molar_mass: Some(mw),
        sg: Some(sg),
        tc: Some(tc),
        pc: Some(pc),
        omega: Some(omega),
    };
    // Every constant is given, so the method estimates none of them; Kesler-Lee has values at every boiling point.
    let given = fs_components::Characterisation {
        critical: fs_components::PseudoMethod::LeeKesler,
        ..Default::default()
    };
    let mut c = fs_components::characterise(&spec, given, index)
        .map_err(|e| e.to_string())?
        .compound;
    c.vc = Some(fs_components::Sourced {
        value: vc,
        source: "user",
        note: "given with the flowsheet hypothetical (D156 Q-G1)",
        grade: fs_components::Grade::SingleSource,
    });
    fs_components::fluid::pseudo_conventions(
        &mut c,
        fs_components::Sourced {
            value: cn,
            source: CARBON_NUMBER_GIVEN,
            note: "given with the flowsheet hypothetical: the hydrocarbon k_ij family (D152 Q-B6, D156 Q-G1)",
            grade: fs_components::Grade::Estimated,
        },
    );
    Ok(c)
}

/// Solve a flowsheet. Never fails as a whole: a request that cannot be modelled is `invalid` with the reason;
/// otherwise every object gets its own status.
pub fn solve(fs: &Flowsheet) -> SolveResult {
    if let Err(e) = check_request(fs) {
        return invalid(Vec::new(), e);
    }
    // Steam Tables (IAPWS-IF97), pure water (D125).
    if packages::find(fs.property_package.as_deref()) == Ok(packages::Package::SteamTables) {
        return steam::solve(fs);
    }
    let mut info = Vec::new();
    let model = match build_model(fs, &mut info) {
        Ok(m) => m,
        Err(e) => return invalid(Vec::new(), e),
    };
    let mut messages: Vec<SolverMessage> = info.into_iter().map(|t| message(MessageLevel::Info, t, None)).collect();
    messages.extend(
        model
            .density_warnings
            .iter()
            .map(|t| message(MessageLevel::Warning, t.clone(), None)),
    );
    messages.extend(contract::unread::activity_parameters(fs));
    messages.extend(contract::unread::messages(fs));
    let fed: std::collections::BTreeSet<&str> = fs.connections.iter().map(|c| c.to_object.as_str()).collect();
    let mut objects = BTreeMap::new();
    let mut solved: BTreeMap<String, Solved> = BTreeMap::new();
    for o in &fs.objects {
        if o.kind == "material_stream" && !fed.contains(o.id.as_str()) {
            let (r, st) = feed_stream(&model, o, &mut messages);
            if let Some(st) = st {
                solved.insert(o.id.clone(), st);
            }
            objects.insert(o.id.clone(), r);
        }
    }
    // Valves in sequence: each one whose inlet stream is solved (a chain of valves resolves in as many passes).
    for _ in 0..fs.objects.len() {
        let mut progress = false;
        for o in &fs.objects {
            if o.kind != "valve" || objects.contains_key(&o.id) {
                continue;
            }
            let inlet = fs
                .connections
                .iter()
                .find(|c| c.to_object == o.id)
                .map(|c| c.from_object.as_str());
            let Some(feed) = inlet.and_then(|i| solved.get(i)) else {
                continue;
            };
            let outlet = fs
                .connections
                .iter()
                .find(|c| c.from_object == o.id)
                .map(|c| c.to_object.clone());
            let (r, out) = valve(&model, o, feed);
            if let (Some(id), Some((sr, st, notes, transport_warnings))) = (outlet, out) {
                // The free-water notes of the outlet's PH flash (D114): never dropped.
                if model.water == WaterHandling::FreeWater {
                    for n in notes {
                        messages.push(message(MessageLevel::Info, n, Some(&id)));
                    }
                }
                for (level, w) in transport_warnings {
                    messages.push(message(level, w, Some(&id)));
                }
                objects.insert(id.clone(), sr);
                solved.insert(id, st);
            }
            objects.insert(o.id.clone(), r);
            progress = true;
        }
        if !progress {
            break;
        }
    }
    for o in &fs.objects {
        if objects.contains_key(&o.id) {
            continue;
        }
        let refused = ENERGY_UNITS
            .contains(&o.kind.as_str())
            .then(|| {
                fs.connections
                    .iter()
                    .filter(|c| c.to_object == o.id)
                    .find_map(|c| solved.get(&c.from_object).and_then(|st| st.h.as_ref().err()))
            })
            .flatten();
        if let Some(why) = refused {
            objects.insert(o.id.clone(), object_error(format!("energy balance refused: {why}")));
            continue;
        }
        let r = match o.kind.as_str() {
            "material_stream" => not_solved(
                "calculated by the unit upstream of it; that unit is not solved by this build yet (milestone 6)",
            ),
            "valve" => not_solved("the valve's inlet stream is not solved"),
            k => not_solved(&format!("'{k}' is not solved by this build yet (milestone 6)")),
        };
        objects.insert(o.id.clone(), r);
    }
    if model.water_dew {
        for (id, st) in &solved {
            let block = water_dew_block(&model, st, id, &mut messages);
            if let Some(r) = objects.get_mut(id) {
                r.water_dew = Some(block);
            }
        }
    }
    let ids: std::collections::BTreeSet<&str> = solved.keys().map(String::as_str).collect();
    let asked = stream_keys::requested(fs, &ids, &mut messages);
    for (id, st) in &solved {
        if let Some(r) = objects.get_mut(id) {
            if asked.as_ref().is_none_or(|a| a.contains(id)) {
                stream_keys::put_saturation(&model, id, (st.t, st.p, &st.z), r, &mut messages);
            } else {
                stream_keys::not_requested(&mut r.reasons);
            }
        }
    }
    object_errors(fs, &objects, &mut messages);
    let all = objects.values().all(|r| r.status == ObjectStatus::Solved);
    SolveResult {
        status: if all {
            SolveStatus::Converged
        } else {
            SolveStatus::Failed
        },
        elapsed_ms: 0,
        iterations: None,
        engine_version: ENGINE_VERSION.into(),
        dwsim_version: String::new(),
        messages,
        objects,
    }
}

/// The text of every object without a result, in request order: `error` for one that failed, `warning` for one that was not
/// calculated (ruling C8, D191).
fn object_errors(fs: &Flowsheet, objects: &BTreeMap<String, ObjectResult>, messages: &mut Vec<SolverMessage>) {
    for o in &fs.objects {
        if let Some(r) = objects.get(&o.id)
            && let Some(e) = &r.error
        {
            let level = match r.status {
                ObjectStatus::Solved => continue,
                ObjectStatus::Error => MessageLevel::Error,
                ObjectStatus::NotSolved => MessageLevel::Warning,
            };
            messages.push(message(level, e.clone(), Some(&o.id)));
        }
    }
}

fn not_solved(why: &str) -> ObjectResult {
    ObjectResult {
        error: Some(why.into()),
        ..ObjectResult::new(ObjectStatus::NotSolved)
    }
}

fn object_error(why: String) -> ObjectResult {
    ObjectResult {
        error: Some(why),
        ..ObjectResult::new(ObjectStatus::Error)
    }
}

/// Composition in the flowsheet's compound order; unknown names refused; normalised with a warning when the
/// fractions do not sum to one.
fn composition(model: &Model, o: &SimObject, messages: &mut Vec<SolverMessage>) -> Result<Vec<f64>, String> {
    let mut z = vec![0.0; model.names.len()];
    for (name, x) in &o.composition {
        let Some(i) = model.pkg.set.index_of(name) else {
            return Err(format!("composition: '{name}' is not a compound of this flowsheet"));
        };
        if !(x.is_finite() && *x >= 0.0) {
            return Err(format!("composition: {name} = {x} is not a mole fraction"));
        }
        z[i] = *x;
    }
    let sum: f64 = z.iter().sum();
    if !(sum > 0.0) {
        return Err("composition: no compound has a positive fraction".into());
    }
    if (sum - 1.0).abs() > 1e-9 {
        messages.push(message(
            MessageLevel::Warning,
            format!("composition summed to {sum}; normalised"),
            Some(&o.id),
        ));
    }
    Ok(z.into_iter().map(|x| x / sum).collect())
}

/// A solved material stream as a unit downstream needs it: composition, pressure, molar enthalpy, molar flow.
struct Solved {
    z: Vec<f64>,
    t: f64,
    p: f64,
    /// Molar enthalpy, or why it is not calculated (an incomplete compound, D81).
    h: Result<f64, String>,
    flow: Option<f64>,
}

/// Units that need an energy balance (D81 ruling B): fed by a stream without an enthalpy, they fail with the
/// reason and never fall back to anything.
const ENERGY_UNITS: &[&str] = &["valve", "heater", "cooler", "heat_exchanger", "mixer"];

/// An isenthalpic valve (D71): outlet pressure from `outletPressure` or `pressureDrop`; the outlet stream by a PH
/// flash at that pressure with the inlet's composition and molar enthalpy; the molar flow is conserved.
/// The outlet part is (result, state, free-water notes, transport warnings).
type ValveOutlet = (ObjectResult, Solved, Vec<String>, Vec<TransportMessage>);

fn valve(model: &Model, o: &SimObject, feed: &Solved) -> (ObjectResult, Option<ValveOutlet>) {
    let spec = |k: &str| o.specs.get(k).map(|s| s.si);
    let p_out = match (spec("outletPressure"), spec("pressureDrop")) {
        (Some(p), _) => p,
        (None, Some(dp)) => feed.p - dp,
        (None, None) => {
            return (
                object_error("the valve needs outletPressure or pressureDrop".into()),
                None,
            );
        }
    };
    if !(p_out.is_finite() && p_out > 0.0 && p_out <= feed.p) {
        return (
            object_error(format!(
                "outlet pressure {p_out} Pa is not between 0 and the inlet's {} Pa",
                feed.p
            )),
            None,
        );
    }
    let h_in = match &feed.h {
        Ok(h) => *h,
        Err(why) => return (object_error(format!("energy balance refused: {why}")), None),
    };
    let e = match flash_ph_water(
        &model.pkg,
        p_out,
        h_in,
        &feed.z,
        &EnergyFlashOptions::default(),
        model.water,
    ) {
        Ok(e) => e,
        Err(e) => return (object_error(format!("PH flash: {e}")), None),
    };
    let sp = match stream_props(&model.pkg, &e.flash) {
        Ok(s) => s,
        Err(e) => return (object_error(format!("stream properties: {e}")), None),
    };
    let mut props = BTreeMap::new();
    props.insert("outletPressure".into(), p_out);
    props.insert("pressureDrop".into(), feed.p - p_out);
    let vr = ObjectResult {
        properties: props,
        ..ObjectResult::new(ObjectStatus::Solved)
    };
    let (out, transport_warnings) = stream_result(model, &sp, &feed.z, feed.flow, None, e.flash.free_water);
    let st = Solved {
        z: feed.z.clone(),
        t: sp.t,
        p: p_out,
        h: Ok(sp.overall.h),
        flow: feed.flow,
    };
    (vr, Some((out, st, sp.notes.clone(), transport_warnings)))
}

/// The flash that fixes a feed stream from two of its specifications (D73), in this order of precedence:
/// temperature and pressure (PT flash); pressure or temperature with `vapourFraction` (THERMO-DESIGN 8.4; at 0 or 1
/// only the bulk phase is reported); pressure with `massEnthalpy` or `massEntropy` (PH or PS flash, 8.5; the mass
/// value times the feed's molar mass). A specification left over is ignored with a warning.
fn state_flash(
    model: &Model,
    o: &SimObject,
    z: &[f64],
    messages: &mut Vec<SolverMessage>,
) -> Result<fs_flash::PtFlash, String> {
    let spec = |k: &str| o.specs.get(k).map(|s| s.si);
    let (t, p, vf, h, s) = (
        spec("temperature"),
        spec("pressure"),
        spec("vapourFraction"),
        spec("massEnthalpy"),
        spec("massEntropy"),
    );
    let mw: f64 = model.pkg.set.iter().zip(z).map(|(c, x)| x * c.molar_mass.value).sum();
    let used: &[&str] = match (t, p, vf, h, s) {
        (Some(_), Some(_), ..) => &["temperature", "pressure"],
        (_, Some(_), Some(_), ..) => &["pressure", "vapourFraction"],
        (Some(_), None, Some(_), ..) => &["temperature", "vapourFraction"],
        (_, Some(_), None, Some(_), _) => &["pressure", "massEnthalpy"],
        (_, Some(_), None, None, Some(_)) => &["pressure", "massEntropy"],
        _ => {
            let given: Vec<&str> = o.specs.keys().map(String::as_str).collect();
            return Err(format!(
                "a feed stream needs temperature and pressure, pressure or temperature with vapourFraction, or \
                 pressure with massEnthalpy or massEntropy; given: {}",
                given.join(", ")
            ));
        }
    };
    for k in [
        "temperature",
        "pressure",
        "vapourFraction",
        "massEnthalpy",
        "massEntropy",
    ] {
        if !used.contains(&k) && o.specs.contains_key(k) {
            messages.push(message(
                MessageLevel::Warning,
                format!("{k} is ignored: {} already fix the stream", used.join(" and ")),
                Some(&o.id),
            ));
        }
    }
    if let (["temperature", "pressure"], Some(t), Some(l)) = (used, t, fs_flash::alpha_limit(&model.pkg.eos, z))
        && t > l.t
    {
        messages.push(message(
            MessageLevel::Info,
            format!(
                "{t} K is beyond the range where the equation of state is meaningful: {}",
                alpha_text(model, l)
            ),
            Some(&o.id),
        ));
    }
    if !model.basis_named
        && let ["pressure", key @ ("massEnthalpy" | "massEntropy")] = used
    {
        messages.push(message(
            MessageLevel::Warning,
            format!(
                "{key} is read on this engine's basis, heats of formation included, because the request names no enthalpyBasis. A \
                 value from a basis where the ideal gas at 298.15 K has none gives a wrong temperature here; give enthalpyBasis \
                 \"formation\" to confirm this one"
            ),
            Some(&o.id),
        ));
    }
    let eos = &model.pkg.eos;
    let mut sat = |r: Result<fs_flash::SaturationResult, fs_flash::FlashError>, what: &str| {
        let r = r.map_err(|e| saturation_error(model, &o.id, what, &e, messages))?;
        for other in &r.others {
            messages.push(message(
                MessageLevel::Info,
                format!(
                    "{what}: another state has this vapour fraction, at {:.6} K and {:.3} Pa (the primary follows D11)",
                    other.t, other.p
                ),
                Some(&o.id),
            ));
        }
        fs_flash::saturation_state(eos, &r.primary).map_err(|e| format!("{what}: {e}"))
    };
    let ef = |r: Result<fs_flash::EnergyFlash, fs_flash::FlashError>, what: &str| {
        r.map(|e| e.flash).map_err(|e| format!("{what}: {e}"))
    };
    let so = fs_flash::SaturationOptions::default();
    let eo = EnergyFlashOptions::default();
    let fo = FlashOptions::default();
    let fw = model.water == WaterHandling::FreeWater;
    match used {
        ["temperature", "pressure"] => flash_pt_water(
            &model.pkg,
            t.unwrap_or_default(),
            p.unwrap_or_default(),
            z,
            &FlashOptions::default(),
            model.water,
        )
        .map_err(|e| format!("PT flash: {e}")),
        // Free-water mode (D114): the vapour fraction of the whole stream, free water included.
        ["pressure", "vapourFraction"] if fw => {
            fs_flash::flash_p_vf_free_water(&model.pkg, p.unwrap_or_default(), vf.unwrap_or_default(), z, &fo)
                .map_err(|e| saturation_error(model, &o.id, "flash at pressure and vapour fraction", &e, messages))
        }
        ["temperature", "vapourFraction"] if fw => {
            fs_flash::flash_t_vf_free_water(&model.pkg, t.unwrap_or_default(), vf.unwrap_or_default(), z, &fo)
                .map_err(|e| saturation_error(model, &o.id, "flash at temperature and vapour fraction", &e, messages))
        }
        ["pressure", "vapourFraction"] => sat(
            fs_flash::flash_p_vf(eos, p.unwrap_or_default(), vf.unwrap_or_default(), z, &so),
            "flash at pressure and vapour fraction",
        ),
        ["temperature", "vapourFraction"] => sat(
            fs_flash::flash_t_vf(eos, t.unwrap_or_default(), vf.unwrap_or_default(), z, &so),
            "flash at temperature and vapour fraction",
        ),
        ["pressure", "massEnthalpy"] => ef(
            flash_ph_water(
                &model.pkg,
                p.unwrap_or_default(),
                h.unwrap_or_default() * mw,
                z,
                &eo,
                model.water,
            ),
            "PH flash",
        ),
        _ => ef(
            fs_flash::flash_ps_water(
                &model.pkg,
                p.unwrap_or_default(),
                s.unwrap_or_default() * mw,
                z,
                &eo,
                model.water,
            ),
            "PS flash",
        ),
    }
}

/// Which component sets the limit of [`fs_flash::alpha_limit`], and where (D160).
fn alpha_text(model: &Model, l: fs_flash::AlphaLimit) -> String {
    format!(
        "the alpha function of {} (critical temperature {:.1} K) reaches zero at {:.1} K, and the attraction it gives \
         above that is not physical",
        model.pkg.set.requested_name(l.component).unwrap_or("a component"),
        model.pkg.eos.constants(l.component).tc,
        l.t
    )
}

/// The object's error text of a failed flash at a vapour fraction. For a solution past the alpha function's zero
/// (D160) the temperature found and the component go to an info message, so that they do not read as a result.
fn saturation_error(
    model: &Model,
    id: &str,
    what: &str,
    e: &fs_flash::FlashError,
    messages: &mut Vec<SolverMessage>,
) -> String {
    if let fs_flash::FlashError::NoPhysicalSaturation { t, limit, .. } = e {
        messages.push(message(
            MessageLevel::Info,
            format!(
                "{what}: the equations have a solution only at {t:.1} K, which is not reported: {}",
                alpha_text(model, *limit)
            ),
            Some(id),
        ));
    }
    format!("{what}: {e}")
}

/// A flow below zero is an error; zero is a flow (docs/M6-DESIGN.md 5.5, 7.1).
fn negative_flow(o: &SimObject) -> Option<String> {
    ["molarFlow", "massFlow"].into_iter().find_map(|k| {
        let v = o.specs.get(k)?.si;
        (v < 0.0).then(|| format!("{k} {v} is negative: a flow is zero or more"))
    })
}

fn feed_stream(model: &Model, o: &SimObject, messages: &mut Vec<SolverMessage>) -> (ObjectResult, Option<Solved>) {
    let spec = |k: &str| o.specs.get(k).map(|s| s.si);
    if let Some(e) = negative_flow(o) {
        return (object_error(e), None);
    }
    let z = match composition(model, o, messages) {
        Ok(z) => z,
        Err(e) => return (object_error(e), None),
    };
    let r = match state_flash(model, o, &z, messages) {
        Ok(r) => r,
        Err(e) => return (object_error(e), None),
    };
    // A stream fixed by T and P or by a vapour fraction may hold an incomplete compound (D81 ruling B): its
    // volumetric properties are reported and every energy value is marked not calculated, with the reason. A
    // stream fixed by H or S was already refused by its PH or PS flash.
    let missing = incomplete_present(&model.pkg, &r).map(|e| e.to_string());
    let props = match &missing {
        None => stream_props(&model.pkg, &r),
        Some(_) => stream_props_without_energy(&model.pkg, &r),
    };
    let sp = match props {
        Ok(s) => s,
        Err(e) => return (object_error(format!("stream properties: {e}")), None),
    };
    if let Some(why) = &missing {
        messages.push(message(
            MessageLevel::Warning,
            format!("enthalpy, entropy and heat capacity not calculated: {why}"),
            Some(&o.id),
        ));
    }
    // The density warnings among the notes come with the stream's own warnings (`stream_result`).
    for n in sp.notes.iter().filter(|n| !is_warning_note(n)) {
        messages.push(message(MessageLevel::Info, n.clone(), Some(&o.id)));
    }
    let mw = sp.overall.molar_mass;
    let flow = match (spec("molarFlow"), spec("massFlow")) {
        (Some(n), None) => Some(n),
        (None, Some(m)) => Some(m / mw),
        (Some(n), Some(_)) => {
            messages.push(message(
                MessageLevel::Warning,
                "massFlow is ignored: molarFlow already fixes the flow",
                Some(&o.id),
            ));
            Some(n)
        }
        (None, None) => None,
    };
    let st = Solved {
        z: z.clone(),
        t: sp.t,
        p: sp.p,
        h: match &missing {
            None => Ok(sp.overall.h),
            Some(why) => Err(why.clone()),
        },
        flow,
    };
    let (out, transport_warnings) = stream_result(model, &sp, &z, flow, missing.as_deref(), r.free_water);
    for (level, w) in transport_warnings {
        messages.push(message(level, w, Some(&o.id)));
    }
    (out, Some(st))
}

/// Notes of a stream that are warnings to the user: those of the density (D164, D167, D173) and of the glycols (D180).
fn is_warning_note(note: &str) -> bool {
    fs_thermo::pseudo_density::is_warning(note) || fs_flash::is_glycol_warning(note)
}

fn reason(code: ReasonCode, text: &str) -> Reason {
    Reason {
        code,
        text: text.into(),
    }
}

fn put_prop(props: &mut BTreeMap<String, f64>, reasons: &mut BTreeMap<String, Reason>, key: &str, v: &Prop<f64>) {
    match v {
        Prop::Value(x) => {
            props.insert(key.into(), *x);
        }
        Prop::NotApplicable { code } | Prop::NotCalculated { code, .. } => {
            let (c, t) = match code {
                fs_thermo::ReasonCode::ZVapourOnly => {
                    (ReasonCode::ZVapourOnly, "Z is reported for a vapour phase only")
                }
                fs_thermo::ReasonCode::SinglePhaseProperty => (
                    ReasonCode::SinglePhaseProperty,
                    "a single-phase property; the stream has more than one phase",
                ),
                fs_thermo::ReasonCode::NotFinite => (ReasonCode::NotFinite, "not a finite number at this state"),
            };
            reasons.insert(key.into(), reason(c, t));
        }
    }
}

const NO_FLOW: &str = "the stream has no molarFlow or massFlow specification";

/// The `transport` object to the engine's method selection (D142). An unknown value is an error naming the choices.
/// `app`: the flowsheet's own `vapourViscosity`, the app's name for one of them (D191).
fn transport_config(
    sel: Option<&contract::TransportSelection>,
    app: Option<&str>,
) -> Result<fs_transport::TransportConfig, String> {
    use fs_transport::{Conductivity, LiquidConductivity, LiquidViscosity, SurfaceTension, VapourViscosity};
    let mut cfg = fs_transport::TransportConfig::default();
    match app {
        None => {}
        Some("lge") => cfg.vapour_viscosity = VapourViscosity::LeeGonzalezEakin,
        Some(o) => return Err(format!("vapourViscosity '{o}' is not available (lge)")),
    }
    let Some(s) = sel else { return Ok(cfg) };
    if let (Some(a), Some(t)) = (app, s.vapour_viscosity.as_deref())
        && t != "leeGonzalezEakin"
    {
        return Err(format!(
            "vapourViscosity '{a}' and transport.vapourViscosity '{t}' are different methods: give one"
        ));
    }
    match s.vapour_viscosity.as_deref() {
        None => {}
        Some("chung") => cfg.vapour_viscosity = VapourViscosity::Chung,
        Some("leeGonzalezEakin") => cfg.vapour_viscosity = VapourViscosity::LeeGonzalezEakin,
        Some(o) => {
            return Err(format!(
                "transport vapourViscosity '{o}' is not available (chung, leeGonzalezEakin)"
            ));
        }
    }
    match s.liquid_viscosity.as_deref() {
        None | Some("pedersenCs") => cfg.liquid_viscosity = LiquidViscosity::PedersenCs,
        // The heavy-oil form by name (D162); "pedersenCs" takes the default one.
        Some("pedersenCsTwu1985") => cfg.liquid_viscosity = LiquidViscosity::PedersenCsTwu1985,
        Some("pedersenCsPedersen2024") => cfg.liquid_viscosity = LiquidViscosity::PedersenCsPedersen2024,
        Some("pedersenCsLindeloff2004") => cfg.liquid_viscosity = LiquidViscosity::PedersenCsLindeloff2004,
        Some("lbc") => cfg.liquid_viscosity = LiquidViscosity::Lbc,
        Some(o) => {
            return Err(format!(
                "transport liquidViscosity '{o}' is not available (pedersenCs, pedersenCsTwu1985, pedersenCsPedersen2024, pedersenCsLindeloff2004, lbc)"
            ));
        }
    }
    // D148: Chung is the vapour default (Q-D1) and Rice-Teja the hydrocarbon-liquid default (stage 2).
    match s.thermal_conductivity.as_deref() {
        None => cfg.thermal_conductivity = Conductivity::default(),
        Some("chung") => cfg.thermal_conductivity = Conductivity::Chung,
        Some("pedersenCs") => cfg.thermal_conductivity = Conductivity::PedersenCs,
        Some(o) => {
            return Err(format!(
                "transport thermalConductivity '{o}' is not available (chung, pedersenCs)"
            ));
        }
    }
    match s.liquid_thermal_conductivity.as_deref() {
        None => cfg.liquid_thermal_conductivity = LiquidConductivity::default(),
        Some("chung") => cfg.liquid_thermal_conductivity = LiquidConductivity::Chung,
        Some("pedersenCs") => cfg.liquid_thermal_conductivity = LiquidConductivity::PedersenCs,
        Some("riceTeja") => cfg.liquid_thermal_conductivity = LiquidConductivity::RiceTeja,
        Some(o) => {
            return Err(format!(
                "transport liquidThermalConductivity '{o}' is not available (chung, pedersenCs, riceTeja)"
            ));
        }
    }
    match s.surface_tension.as_deref() {
        None | Some("macleodSugden") => cfg.surface_tension = SurfaceTension::MacleodSugden,
        Some(o) => {
            return Err(format!(
                "transport surfaceTension '{o}' is not available (macleodSugden)"
            ));
        }
    }
    Ok(cfg)
}

/// Which phase of a stream a transport property is asked of.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum TransportPhase {
    Overall,
    Vapour,
    Liquid,
    /// The aqueous liquid (liquid2): pure-water IAPWS value, dissolved components neglected and said (D141 Q5); with solvents their solution's viscosity (D179),
    /// the other two refused above 1 mass % of them (D178).
    Aqueous,
    /// A vapour of pure water, x_water = 1 (the only component at x > 0): IAPWS R12-08 and IAPWS 2011 at the IF97
    /// vapour density at its T and P, as the Steam Tables package (D153 Q-D13, THERMO-DESIGN 12A.6).
    WaterVapour,
}

const SINGLE_PHASE: &str = "a single-phase property; ask the phase, not the overall stream";

/// The reason of a transport method's error (D143; codes D145): a method not built is `notImplemented`, a missing
/// datum `missingData`, a refusal (a state the method cannot evaluate) `outOfRange`.
pub(crate) fn transport_error_reason(e: &fs_transport::TransportError) -> Reason {
    use fs_transport::TransportError as E;
    let code = match e {
        E::NotBuilt(_) | E::Pending(_) => ReasonCode::NotImplemented,
        E::MissingData { .. } => ReasonCode::MissingData,
        E::Refused(_) => ReasonCode::OutOfRange,
        E::NotFinite(_) => ReasonCode::NotFinite,
    };
    reason(code, &e.text())
}

/// `viscosity`, `thermalConductivity` and `surfaceTension` of one phase (D141 Q1, Q13; D142). A computed viscosity goes
/// into `properties` in Pa s and its warnings into `warnings` (D143), each prefixed with the property; otherwise each key carries a reason: `NotImplemented` naming the method and the
/// task, or `SinglePhaseProperty` for the overall stream (all three) and for the surface tension of a vapour.
pub(crate) fn transport_reasons(
    properties: &mut BTreeMap<String, f64>,
    reasons: &mut BTreeMap<String, Reason>,
    cfg: &fs_transport::TransportConfig,
    ph: TransportPhase,
    state: Option<(&fs_transport::PhaseState, Option<f64>)>,
    warnings: &mut Vec<TransportMessage>,
) {
    use fs_transport::PhaseKind;
    match ph {
        TransportPhase::Overall => {
            for k in ["viscosity", "thermalConductivity", "surfaceTension"] {
                reasons.insert(k.into(), reason(ReasonCode::SinglePhaseProperty, SINGLE_PHASE));
            }
        }
        TransportPhase::Vapour | TransportPhase::Liquid => {
            let kind = if ph == TransportPhase::Vapour {
                PhaseKind::Vapour
            } else {
                PhaseKind::Liquid
            };
            match state {
                Some((st, w)) => match fs_transport::viscosity_by_density(cfg, kind, st, w) {
                    Ok(v) => {
                        // Pa s (D142 Q-B).
                        properties.insert("viscosity".into(), v.value);
                        // D143 Q8: reported as solver warnings of the stream (the caller names the phase).
                        warnings.extend(leveled(v.warnings, v.info).map(|(l, w)| (l, format!("viscosity: {w}"))));
                    }
                    Err(e) => {
                        reasons.insert("viscosity".into(), transport_error_reason(&e));
                    }
                },
                // A phase without component data: the Steam Tables package (D143 Q9: its text and method are M5-4's).
                None => {
                    reasons.insert(
                        "viscosity".into(),
                        reason(
                            ReasonCode::NotImplemented,
                            "viscosity of the Steam Tables package (IAPWS R12-08): not built; arrives with task M5-4",
                        ),
                    );
                }
            }
            // M5-3 (D146): the chosen method on the vapour and the hydrocarbon liquids, W/(m K); warnings as the
            // viscosity's. Vapour default Chung, liquid default Rice-Teja (D148); a Rice-Teja refusal is outOfRange.
            // A dense fluid by its density, whatever its name (D171).
            // Without a state (the Steam Tables package) it is filled from its own IF97 phase (steam.rs, D146).
            if let Some((st, w)) = state {
                match fs_transport::thermal_conductivity_by_density(cfg, kind, st, w) {
                    Ok(v) => {
                        properties.insert("thermalConductivity".into(), v.value);
                        warnings
                            .extend(leveled(v.warnings, v.info).map(|(l, w)| (l, format!("thermalConductivity: {w}"))));
                    }
                    Err(e) => {
                        reasons.insert("thermalConductivity".into(), transport_error_reason(&e));
                    }
                }
            }
            reasons.insert(
                "surfaceTension".into(),
                if kind == PhaseKind::Vapour {
                    reason(
                        ReasonCode::SinglePhaseProperty,
                        "surface tension is reported for a liquid phase against the vapour",
                    )
                } else {
                    // Replaced by the value when the stream has a vapour phase (M5-4: `put_transport`).
                    reason(NOT_APPLICABLE, fs_transport::NO_VAPOUR)
                },
            );
        }
        TransportPhase::WaterVapour => {
            if let Some((st, _)) = state {
                use fs_transport::water_iapws as w;
                put_water(
                    properties,
                    reasons,
                    "viscosity",
                    w::pure_water_vapour_viscosity(st.t, st.p),
                    "",
                );
                put_water(
                    properties,
                    reasons,
                    "thermalConductivity",
                    w::pure_water_vapour_conductivity(st.t, st.p),
                    "",
                );
            }
            reasons.insert(
                "surfaceTension".into(),
                reason(
                    ReasonCode::SinglePhaseProperty,
                    "surface tension is reported for a liquid phase against the vapour",
                ),
            );
        }
        TransportPhase::Aqueous => {
            // Viscosity and surface tension of pure water at the phase's T and P (M5-4, D145); the Steam Tables pass no
            // state and fill both from their own IF97 phase (steam.rs).
            // Thermal conductivity by IAPWS 2011 (M5-3, D146) likewise.
            if let Some((st, _)) = state {
                match fs_transport::solvents::water_for_solution(st) {
                    Ok(note) => {
                        aqueous_transport(properties, reasons, st.t, st.p);
                        warnings.extend(note.map(|(text, warn)| {
                            let level = if warn {
                                MessageLevel::Warning
                            } else {
                                MessageLevel::Info
                            };
                            (level, text)
                        }));
                    }
                    Err(why) => {
                        for key in ["thermalConductivity", "surfaceTension"] {
                            reasons.insert(key.into(), reason(OUT_OF_RANGE, &why));
                        }
                    }
                }
                // With a solvent in it, the viscosity is that of the solution (D179).
                if let Some(r) = fs_transport::solution_viscosity::viscosity(st, true) {
                    match r {
                        Ok(v) => {
                            reasons.remove("viscosity");
                            properties.insert("viscosity".into(), v.value);
                            warnings.extend(leveled(v.warnings, v.info).map(|(l, w)| (l, format!("viscosity: {w}"))));
                        }
                        Err(e) => {
                            properties.remove("viscosity");
                            reasons.insert("viscosity".into(), transport_error_reason(&e));
                        }
                    }
                }
            }
        }
    }
}

/// Reason code of a transport value that does not apply to the phase (no vapour phase to stand against; D145 Q3c).
const NOT_APPLICABLE: ReasonCode = ReasonCode::NotApplicable;
/// Reason code of a refusal outside a method's or release's range (D141 Q10; D145 Q4).
const OUT_OF_RANGE: ReasonCode = ReasonCode::OutOfRange;

/// A message of a transport method with its level, for `SolveResult.messages`.
type TransportMessage = (MessageLevel, String);

/// The warnings of a transport result, then its information (D166).
fn leveled(warnings: Vec<String>, info: Vec<String>) -> impl Iterator<Item = TransportMessage> {
    let level = |l: MessageLevel| move |w| (l, w);
    (warnings.into_iter().map(level(MessageLevel::Warning))).chain(info.into_iter().map(level(MessageLevel::Info)))
}

/// A transport result into a phase: the value, or the reason (task M5-4, D145). The warnings are returned for
/// `SolveResult.messages` (D143 Q8).
fn put_transport(
    pr: &mut PhaseResult,
    key: &str,
    r: Result<fs_transport::Transported, fs_transport::TransportError>,
) -> Vec<TransportMessage> {
    use fs_transport::TransportError as E;
    match r {
        Ok(v) => {
            pr.reasons.remove(key);
            pr.properties.insert(key.into(), v.value);
            leveled(v.warnings, v.info).collect()
        }
        Err(e) => {
            let code = match &e {
                E::NotBuilt(_) | E::Pending(_) => ReasonCode::NotImplemented,
                E::MissingData { .. } => ReasonCode::MissingData,
                E::Refused(t)
                    if [
                        fs_transport::NO_VAPOUR,
                        fs_transport::LIGHTER_SIDE,
                        fs_transport::NOT_PAIRED,
                    ]
                    .contains(&t.as_str()) =>
                {
                    NOT_APPLICABLE
                }
                E::Refused(_) => OUT_OF_RANGE,
                E::NotFinite(_) => ReasonCode::NotFinite,
            };
            pr.properties.remove(key);
            pr.reasons.insert(key.into(), reason(code, &e.text()));
            Vec::new()
        }
    }
}

/// An IAPWS water value into a phase's maps, or its refusal (D141 Q10).
pub(crate) fn put_water(
    properties: &mut BTreeMap<String, f64>,
    reasons: &mut BTreeMap<String, Reason>,
    key: &str,
    r: Result<f64, fs_transport::water_iapws::WaterRefusal>,
    note: &str,
) {
    match r {
        Ok(v) => {
            reasons.remove(key);
            properties.insert(key.into(), v);
        }
        Err(e) => {
            properties.remove(key);
            reasons.insert(key.into(), reason(OUT_OF_RANGE, &format!("{}{note}", e.text())));
        }
    }
}

/// The aqueous liquid (liquid2) of a mixture: pure-water IAPWS values at the phase's T and P, dissolved components
/// neglected (D141 Q5): viscosity R12-08 with the IF97 liquid density (Q5b), surface tension R1-76(2014) at T, also
/// when the stream has no vapour phase (D145 Q3d).
fn aqueous_transport(properties: &mut BTreeMap<String, f64>, reasons: &mut BTreeMap<String, Reason>, t: f64, p: f64) {
    use fs_transport::water_iapws as w;
    const NOTE: &str = " (aqueous liquid as pure water, dissolved components neglected)";
    put_water(
        properties,
        reasons,
        "viscosity",
        w::aqueous_liquid_viscosity(t, p),
        NOTE,
    );
    put_water(properties, reasons, "surfaceTension", w::surface_tension(t), NOTE);
    // IAPWS 2011 thermal conductivity, industrial form, of pure water with the IF97 liquid (D146).
    put_water(
        properties,
        reasons,
        "thermalConductivity",
        w::aqueous_liquid_conductivity(t, p),
        NOTE,
    );
}

/// Map stream properties to the contract's keys, SI: K, Pa, mol/s, kg/s, m3/s, J/kg, J/(kg K), kg/m3, kg/kmol.
/// `missing`: why the energy values are not calculated (D81 ruling B); they are then left out of the numbers and
/// given as reasons, never as 0 or an empty value. `free_water`: the phase of free-water mode (D105), whose
/// composition gives water alone and whose dissolved gas is a reason, never 0.
fn stream_result(
    model: &Model,
    sp: &StreamProps,
    z: &[f64],
    flow: Option<f64>,
    missing: Option<&str>,
    free_water: Option<usize>,
) -> (ObjectResult, Vec<TransportMessage>) {
    let o = &sp.overall;
    let energy =
        |props: &mut BTreeMap<String, f64>, reasons: &mut BTreeMap<String, Reason>, key: &str, v: f64| match missing {
            None => {
                props.insert(key.into(), v);
            }
            Some(why) => {
                reasons.insert(
                    key.into(),
                    Reason {
                        code: ReasonCode::MissingData,
                        text: format!("not calculated: {why}"),
                    },
                );
            }
        };
    let mw = o.molar_mass;
    let vf: f64 = sp
        .phases
        .iter()
        .filter(|p| p.label == PhaseLabel::Vapour)
        .map(|p| p.fraction)
        // fold from +0.0: an empty f64 sum is -0.0, which would serialise as "-0.0"
        .fold(0.0, |a, b| a + b);
    let comp = |x: &[f64]| -> BTreeMap<String, f64> { model.names.iter().cloned().zip(x.iter().copied()).collect() };
    let mut props = BTreeMap::new();
    let mut reasons = BTreeMap::new();
    props.insert("temperature".into(), sp.t);
    props.insert("pressure".into(), sp.p);
    props.insert("vapourFraction".into(), vf);
    energy(&mut props, &mut reasons, "massEnthalpy", o.h / mw);
    let flows =
        |props: &mut BTreeMap<String, f64>, reasons: &mut BTreeMap<String, Reason>, n: Option<f64>, m: f64, v: f64| {
            match n {
                Some(n) => {
                    props.insert("molarFlow".into(), n);
                    props.insert("massFlow".into(), n * m);
                    props.insert("volumeFlow".into(), n * v);
                }
                None => {
                    for k in ["molarFlow", "massFlow", "volumeFlow"] {
                        reasons.insert(k.into(), reason(ReasonCode::NotSpecified, NO_FLOW));
                    }
                }
            }
        };
    {
        let (mut p2, mut r2) = (BTreeMap::new(), BTreeMap::new());
        flows(&mut p2, &mut r2, flow, mw, o.molar_volume);
        for k in ["molarFlow", "massFlow"] {
            if let Some(v) = p2.get(k) {
                props.insert(k.into(), *v);
            }
            if let Some(r) = r2.remove(k) {
                reasons.insert(k.into(), r);
            }
        }
    }
    let mut phases = BTreeMap::new();
    // Transport warnings, "<phase> <property>: <text>" (D143 Q8); the caller reports them against the stream.
    let mut transport_warnings: Vec<TransportMessage> = sp
        .notes
        .iter()
        .filter(|n| is_warning_note(n))
        .map(|n| (MessageLevel::Warning, n.clone()))
        .collect();
    // Overall.
    let mut op = PhaseResult {
        composition: comp(z),
        ..PhaseResult::default()
    };
    op.properties.insert("temperature".into(), sp.t);
    op.properties.insert("pressure".into(), sp.p);
    op.properties.insert("phaseMoleFraction".into(), 1.0);
    energy(&mut op.properties, &mut op.reasons, "massEnthalpy", o.h / mw);
    energy(&mut op.properties, &mut op.reasons, "massEntropy", o.s / mw);
    // The mole-weighted phase Cp (THERMO-DESIGN 4.1), per kg.
    energy(
        &mut op.properties,
        &mut op.reasons,
        "massHeatCapacity",
        o.cp_mole_weighted / mw,
    );
    op.properties.insert("density".into(), o.density);
    op.properties.insert("molecularWeight".into(), mw * 1e3);
    flows(&mut op.properties, &mut op.reasons, flow, mw, o.molar_volume);
    energy(&mut op.properties, &mut op.reasons, "molarEnthalpy", o.h);
    stream_keys::put_std_volume(&mut op.properties, &mut op.reasons, &model.std_volumes, flow, z);
    stream_keys::overall_single_phase(&mut op.reasons);
    put_prop(&mut op.properties, &mut op.reasons, "compressibilityFactor", &o.z);
    transport_reasons(
        &mut op.properties,
        &mut op.reasons,
        &model.transport,
        TransportPhase::Overall,
        None,
        &mut transport_warnings,
    );
    phases.insert("overall".to_string(), op);
    // D91 as amended by D106 (owner's ruling): an aqueous phase is always liquid2, in both modes: the free-water
    // phase always; otherwise the liquid of most water when its water mole fraction is above 0.5. With two liquids
    // and neither above 0.5, liquid2 is the denser (D91). liquid1 is the hydrocarbon-rich liquid, absent when there
    // is none; with three liquids, liquid1 and liquid3 are the other two by density, the lighter liquid1 (D101).
    let water: Vec<usize> = (0..model.names.len())
        .filter(|&i| model.pkg.eos.constants(i).water)
        .collect();
    let water_fraction = |x: &[f64]| water.iter().map(|&i| x[i]).sum::<f64>();
    let liquids: Vec<usize> = (0..sp.phases.len())
        .filter(|&k| sp.phases[k].label == PhaseLabel::Liquid)
        .collect();
    let wettest = liquids
        .iter()
        .copied()
        .max_by(|&p, &q| water_fraction(&sp.phases[p].x).total_cmp(&water_fraction(&sp.phases[q].x)))
        .filter(|&k| water_fraction(&sp.phases[k].x) > 0.5);
    let densest = || {
        liquids
            .iter()
            .copied()
            .max_by(|&p, &q| sp.phases[p].props.density.total_cmp(&sp.phases[q].props.density))
    };
    let aqueous = free_water
        .filter(|k| liquids.contains(k))
        .or(wettest)
        .or_else(|| if liquids.len() >= 2 { densest() } else { None });
    let third = (liquids.len() == 3)
        .then(|| {
            liquids
                .iter()
                .copied()
                .filter(|&k| Some(k) != aqueous)
                .max_by(|&p, &q| sp.phases[p].props.density.total_cmp(&sp.phases[q].props.density))
        })
        .flatten();
    let mut keys: Vec<(usize, String)> = Vec::new();
    // The water path of the transport properties (D141 Q5) is for an aqueous liquid only: the free-water phase or the
    // liquid of most water above 0.5 (D106). A `liquid2` that is the denser of two hydrocarbon liquids (D91) is not
    // aqueous and takes the hydrocarbon methods (D145).
    let is_water = |k: usize| free_water.filter(|f| liquids.contains(f)).or(wettest) == Some(k);
    for (k, ph) in sp.phases.iter().enumerate() {
        let key = match ph.label {
            PhaseLabel::Vapour => "vapour".to_string(),
            PhaseLabel::Liquid if aqueous == Some(k) => "liquid2".to_string(),
            PhaseLabel::Liquid if third == Some(k) => "liquid3".to_string(),
            PhaseLabel::Liquid => "liquid1".to_string(),
        };
        let q = &ph.props;
        let mut pr = PhaseResult {
            composition: comp(&ph.x),
            ..PhaseResult::default()
        };
        if free_water == Some(k) {
            pr.composition
                .retain(|name, _| water.iter().any(|&i| model.names[i] == *name));
            pr.reasons
                .insert("composition".into(), reason(ReasonCode::FreeWater, FREE_WATER_REASON));
        }
        pr.properties.insert("phaseMoleFraction".into(), ph.fraction);
        energy(&mut pr.properties, &mut pr.reasons, "massEnthalpy", q.h / q.molar_mass);
        energy(&mut pr.properties, &mut pr.reasons, "massEntropy", q.s / q.molar_mass);
        energy(
            &mut pr.properties,
            &mut pr.reasons,
            "massHeatCapacity",
            q.cp / q.molar_mass,
        );
        pr.properties.insert("density".into(), q.density);
        pr.properties.insert("molecularWeight".into(), q.molar_mass * 1e3);
        flows(
            &mut pr.properties,
            &mut pr.reasons,
            flow.map(|n| n * ph.fraction),
            q.molar_mass,
            q.molar_volume,
        );
        energy(&mut pr.properties, &mut pr.reasons, "molarEnthalpy", q.h);
        stream_keys::put_std_volume(
            &mut pr.properties,
            &mut pr.reasons,
            &model.std_volumes,
            flow.map(|n| n * ph.fraction),
            &ph.x,
        );
        stream_keys::put_cv(
            &mut pr.properties,
            &mut pr.reasons,
            q.cp / q.molar_mass,
            q.cv / q.molar_mass,
            missing,
        );
        put_prop(&mut pr.properties, &mut pr.reasons, "compressibilityFactor", &q.z);
        let mut phase_warnings = Vec::new();
        let state = fs_transport::PhaseState {
            t: sp.t,
            p: sp.p,
            x: &ph.x,
            components: &model.transport_components,
            density: q.density,
            molar_mass: q.molar_mass,
        };
        transport_reasons(
            &mut pr.properties,
            &mut pr.reasons,
            &model.transport,
            match key.as_str() {
                // D153 Q-D13: pure water is x_water = 1, i.e. water is the only component at x > 0.
                "vapour"
                    if water_fraction(&ph.x).to_bits() == 1.0_f64.to_bits()
                        && ph.x.iter().enumerate().all(|(i, &x)| x == 0.0 || water.contains(&i)) =>
                {
                    TransportPhase::WaterVapour
                }
                "vapour" => TransportPhase::Vapour,
                _ if is_water(k) => TransportPhase::Aqueous,
                _ => TransportPhase::Liquid,
            },
            Some((
                &state,
                fs_thermo::dense::liquid_weight(&model.pkg.eos, &ph.x, q.eos_volume),
            )),
            &mut phase_warnings,
        );
        stream_keys::put_kinematic(&mut pr.properties, &mut pr.reasons);
        transport_warnings.extend(phase_warnings.into_iter().map(|(l, w)| (l, format!("{key} {w}"))));
        keys.push((k, key.clone()));
        phases.insert(key, pr);
    }
    let oils: Vec<(&str, &[f64])> = keys
        .iter()
        .filter(|(k, key)| key != "vapour" && !is_water(*k))
        .map(|(k, key)| (key.as_str(), sp.phases[*k].x.as_slice()))
        .collect();
    transport_warnings.extend(leveled(heavy_liquid_warnings(&model.pkg.set, &oils), Vec::new()));
    // Surface tension of each non-aqueous phase against the lighter coexisting one, the vapour if present (task M5-4,
    // D145, ruling (b)): it needs both phases, so it is filled here, after every phase has its keys. Aqueous phases
    // have their water values from `transport_reasons`.
    let state_of = |k: usize| fs_transport::PhaseState {
        t: sp.t,
        p: sp.p,
        x: &sp.phases[k].x,
        components: &model.transport_components,
        density: sp.phases[k].props.density,
        molar_mass: sp.phases[k].props.molar_mass,
    };
    let fluid: Vec<&(usize, String)> = keys.iter().filter(|(k, _)| !is_water(*k)).collect();
    let roles = fs_transport::surface_roles(
        &fluid
            .iter()
            .map(|(k, key)| (key == "vapour", sp.phases[*k].props.density))
            .collect::<Vec<_>>(),
    );
    // The aqueous liquid against the vapour, or with none the lightest other phase (D178, amends D141 Q6). Where the phase holds too much
    // solvent, it has been refused above.
    let against = |a: &&&(usize, String), b: &&&(usize, String)| {
        let of = |e: &(usize, String)| (e.1 != "vapour", sp.phases[e.0].props.density);
        let (a, b) = (of(a), of(b));
        a.0.cmp(&b.0).then(a.1.total_cmp(&b.1))
    };
    if let Some((k, key)) = fluid.iter().min_by(against).map(|e| (e.0, &e.1)) {
        for (_, water_key) in keys.iter().filter(|(k, _)| is_water(*k)) {
            let Some(pr) = phases.get_mut(water_key) else { continue };
            if !pr.properties.contains_key("surfaceTension") {
                continue;
            }
            let r =
                fs_transport::water_interface::tension(&state_of(k), if key == "vapour" { "the vapour" } else { key });
            let w = put_transport(pr, "surfaceTension", r);
            transport_warnings.extend(
                w.into_iter()
                    .map(|(l, w)| (l, format!("{water_key} surfaceTension: {w}"))),
            );
        }
    }
    for ((k, key), role) in fluid.iter().map(|e| (e.0, &e.1)).zip(roles) {
        let Some(pr) = phases.get_mut(key) else { continue };
        use fs_transport::SurfaceRole as R;
        let r = match role {
            R::Against(o) => fs_transport::surface_tension(&model.transport, &state_of(k), Some(&state_of(fluid[o].0))),
            R::Alone => fs_transport::surface_tension(&model.transport, &state_of(k), None),
            R::OtherSide if key == "vapour" => continue, // keeps its `singlePhaseProperty` reason
            R::OtherSide => Err(fs_transport::TransportError::Refused(fs_transport::LIGHTER_SIDE.into())),
            R::NotPaired => Err(fs_transport::TransportError::Refused(fs_transport::NOT_PAIRED.into())),
        };
        let w = put_transport(pr, "surfaceTension", r);
        transport_warnings.extend(w.into_iter().map(|(l, w)| (l, format!("{key} surfaceTension: {w}"))));
    }
    (
        ObjectResult {
            properties: props,
            phases: Some(phases),
            reasons,
            ..ObjectResult::new(ObjectStatus::Solved)
        },
        transport_warnings,
    )
}

fn dew_point(d: &fs_flash::WaterDew) -> contract::WaterDewPoint {
    contract::WaterDewPoint {
        basis: dew_basis(d.basis),
        temperature: d.t,
        pressure: d.p,
        notes: d.notes.clone(),
    }
}

fn dew_basis(b: fs_flash::DewBasis) -> contract::DewBasis {
    match b {
        fs_flash::DewBasis::Liquid => contract::DewBasis::Liquid,
        fs_flash::DewBasis::Ice => contract::DewBasis::Ice,
    }
}

fn standard_reference(r: fs_flash::StandardReference) -> contract::StandardReference {
    contract::StandardReference {
        name: r.name.into(),
        temperature: r.t,
        pressure: r.p,
    }
}

fn content(c: &fs_flash::WaterContent) -> contract::WaterContent {
    contract::WaterContent {
        basis: dew_basis(c.basis),
        mole_fraction: c.y,
        content_basis: match c.content_basis {
            fs_flash::ContentBasis::WetGas => contract::ContentBasis::WetGas,
            fs_flash::ContentBasis::DryGas => contract::ContentBasis::DryGas,
        },
        mg_per_sm3: c.mg_per_sm3,
        mg_reference: standard_reference(c.mg_reference),
        lb_per_mmscf: c.lb_per_mmscf,
        lb_reference: standard_reference(c.lb_reference),
        mg_per_nm3: c.mg_per_nm3,
        nm_reference: standard_reference(c.nm_reference),
        notes: c.notes.clone(),
    }
}

/// The `waterDew` block of a solved stream (D113): dew T at its P, dew P at its T, and the saturated content of its
/// dry gas at its T and P, with the flowsheet's water handling (free-water mode inherits its refusals and warnings).
/// A refusal or a root not found is the reason `waterDewFailed` with the engine's text, and a warning.
fn water_dew_block(model: &Model, st: &Solved, id: &str, messages: &mut Vec<SolverMessage>) -> contract::WaterDewBlock {
    let mut b = contract::WaterDewBlock::default();
    let no_water = |b: &mut contract::WaterDewBlock, keys: &[&str], text: &str| {
        for k in keys {
            b.reasons.insert((*k).into(), reason(ReasonCode::NoWater, text));
        }
    };
    let Some(w) = (0..model.names.len()).find(|&i| model.pkg.eos.constants(i).water) else {
        no_water(
            &mut b,
            &["dewPoint", "dewPressure", "content"],
            "water is not a compound of this flowsheet",
        );
        return b;
    };
    let opts = fs_flash::WaterDewOptions {
        content_basis: model.content_basis,
        ..fs_flash::WaterDewOptions::default()
    };
    let mut failed = |b: &mut contract::WaterDewBlock, key: &str, e: fs_flash::FlashError| {
        let text = e.to_string();
        messages.push(message(MessageLevel::Warning, format!("{key}: {text}"), Some(id)));
        b.reasons.insert(
            key.into(),
            Reason {
                code: ReasonCode::WaterDewFailed,
                text,
            },
        );
    };
    if st.z[w] > 0.0 {
        match fs_flash::water_dew_t(&model.pkg, st.p, &st.z, model.water, &opts) {
            Ok(r) => {
                b.dew_point = Some(dew_point(&r.dew));
                b.frost_point = r.frost.as_ref().map(dew_point);
            }
            Err(e) => failed(&mut b, "dewPoint", e),
        }
        match fs_flash::water_dew_p(&model.pkg, st.t, &st.z, model.water, &opts) {
            Ok(r) => {
                b.dew_pressure = Some(dew_point(&r.dew));
                b.frost_pressure = r.frost.as_ref().map(dew_point);
            }
            Err(e) => failed(&mut b, "dewPressure", e),
        }
    } else {
        no_water(&mut b, &["dewPoint", "dewPressure"], "the stream has no water");
    }
    match fs_flash::water_content(&model.pkg, st.t, st.p, &st.z, model.water, &opts) {
        Ok(r) => {
            b.content = Some(content(&r.liquid));
            b.ice_content = r.ice.as_ref().map(content);
        }
        Err(e) => failed(&mut b, "content", e),
    }
    b
}

#[cfg(test)]
mod transport_error_tests {
    use super::*;
    use fs_transport::{NotBuilt, TransportError};

    /// Ruling (b): the lighter side, a middle phase of three with no vapour, and a lone phase are `notApplicable`, each
    /// with its named text (D145).
    #[test]
    fn surface_roles_refusals_are_not_applicable() {
        for text in [
            fs_transport::LIGHTER_SIDE,
            fs_transport::NOT_PAIRED,
            fs_transport::NO_VAPOUR,
        ] {
            let mut pr = PhaseResult::default();
            put_transport(&mut pr, "surfaceTension", Err(TransportError::Refused(text.into())));
            let r = &pr.reasons["surfaceTension"];
            assert_eq!(r.code, ReasonCode::NotApplicable, "{text}");
            assert_eq!(r.text, text);
            assert!(!pr.properties.contains_key("surfaceTension"));
        }
    }

    #[test]
    fn each_transport_error_maps_to_its_reason_code() {
        let nb = transport_error_reason(&TransportError::NotBuilt(NotBuilt {
            method: "m",
            task: "M5-9",
        }));
        assert_eq!(nb.code, ReasonCode::NotImplemented);
        assert_eq!(nb.text, "m: not built; arrives with task M5-9");
        let md = transport_error_reason(&TransportError::MissingData {
            method: "liquid viscosity (Lohrenz-Bray-Clark)",
            compound: "X".into(),
            item: "Vc",
        });
        assert_eq!(md.code, ReasonCode::MissingData);
        assert_eq!(md.text, "liquid viscosity (Lohrenz-Bray-Clark): X has no Vc");
        let rf = transport_error_reason(&TransportError::Refused("no methane reference density".into()));
        assert_eq!(rf.code, ReasonCode::OutOfRange);
        assert_eq!(rf.text, "no methane reference density");
    }
}

#[cfg(test)]
mod hypo_tests;
