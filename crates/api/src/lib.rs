//! The JSON contract and its entry point.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md sections 4.9, 5, 6; docs/M6-DESIGN.md sections 3 and 4 (D191, D192). `solve` reads the request ([`contract`]),
//! builds the fluid, the graph and the units (`build`), solves them (`fs_solver`) and writes the result (`results`). A unit that is not
//! built yet is reported, per object, with the reason.

mod assay;
mod build;
mod characterize;
pub mod contract;
mod hypothetical;
mod packages;
mod petroleum;
mod results;
mod steam;
mod stream_keys;

use contract::{EngineError, Flowsheet, MessageLevel, SolveResult, SolveStatus, SolverMessage};
use fs_solver::SolveOptions;
use fs_thermo::CubicPackage;
use fs_unitops::fluid::Fluid;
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

/// The flowsheet's thermodynamic package (component set with its hypotheticals, EOS with k_ij, basis, liquid density,
/// volume shift) exactly as `solve` builds it, for checks that take a flowsheet's fluid outside a solve (D156, V068).
pub fn package(fs: &Flowsheet) -> Result<CubicPackage, String> {
    let mut info = Vec::new();
    build::build_model(fs, &mut info).map(|m| m.pkg)
}

/// The flowsheet's fluid exactly as `solve` gives it to the units, for checks of a unit or of the fluid itself outside a solve (D192).
pub fn fluid(fs: &Flowsheet) -> Result<Box<dyn Fluid>, String> {
    build::model(fs, &mut Vec::new()).map(|m| match m.package {
        build::Package::Eos(f) => f as Box<dyn Fluid>,
        build::Package::Steam(f) => Box::new(f),
    })
}

/// Solve a flowsheet. Never fails as a whole: a request that cannot be modelled is `invalid` with the reason;
/// otherwise every object gets its own status.
pub fn solve(fs: &Flowsheet) -> SolveResult {
    if let Err(e) = check_request(fs) {
        return invalid(Vec::new(), e);
    }
    let mut messages = Vec::new();
    let model = match build::model(fs, &mut messages) {
        Ok(m) => m,
        Err(e) => return invalid(Vec::new(), e),
    };
    let graph = match build::graph(fs) {
        Ok(g) => g,
        Err(e) => return invalid(Vec::new(), e.to_string()),
    };
    messages.extend(contract::unread::messages(fs));
    let (objects, feeds) = build::objects(fs, &model, &graph);
    let relief = graph.relief.clone();
    let solution = fs_solver::solve(
        &fs_solver::Flowsheet {
            fluid: model.fluid(),
            objects,
            graph,
            p_atm: fs.atmospheric_pressure_pa,
        },
        &SolveOptions::default(),
    );
    results::write(fs, &model, &feeds, &relief, &solution, messages)
}

#[cfg(test)]
mod hypo_tests;
