//! Scores the liquid viscosity of characterised crudes against a list of measured ones (V073, D162): the scheme with
//! each heavy-oil form, and corresponding states alone. Not part of the validation run; the lists come from
//! `validation/reference/v073_adios_scoring.py`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Usage: `score-viscosity INPUT.json OUTPUT.json`. Input: a list of `{ "id", "fluid": <V073 fluid>, "package",
//! "points": [T K] }`, each fluid one liquid at 1 atm. Output, per id: `error`, or `points` of T, `t0`, `csWeight`, `mn`, `mwOverMn`,
//! `sg`, `watsonK`, and mPa s by `l04`, `p24` (null with `refused`) and `cs`.

use fs_validation::heavy_oil::score_fluid;
use fs_validation::parallel::map;
use serde_json::{Value, json};
use std::process::ExitCode;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [input, output] = args.as_slice() else {
        eprintln!("usage: score-viscosity INPUT.json OUTPUT.json");
        return ExitCode::from(2);
    };
    let list: Vec<Value> = match std::fs::read_to_string(input)
        .map_err(|e| e.to_string())
        .and_then(|s| serde_json::from_str(&s).map_err(|e| e.to_string()))
    {
        Ok(v) => v,
        Err(e) => {
            eprintln!("{input}: {e}");
            return ExitCode::from(2);
        }
    };
    let out: Vec<Value> = map(list.len(), |i| match score_fluid(&list[i]) {
        Ok(points) => json!({ "id": list[i]["id"], "points": points }),
        Err(e) => json!({ "id": list[i]["id"], "error": e }),
    });
    if let Err(e) = std::fs::write(output, Value::from(out).to_string()) {
        eprintln!("{output}: {e}");
        return ExitCode::from(2);
    }
    ExitCode::SUCCESS
}
