//! `fit-water-kij`: fits one water / hydrocarbon k_ij per pair with the engine (D90), prints the values and the
//! deviations. Run: `cargo run --release -p fs-validation --bin fit-water-kij`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use fs_validation::water_content::{deviations, fit, load, summary};
use std::path::PathBuf;
use std::process::ExitCode;

fn main() -> ExitCode {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..");
    let path = root
        .join("validation")
        .join("literature")
        .join("water-content")
        .join("water_content_data.csv");
    let points = match load(&path) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::from(2);
        }
    };
    for system in ["methane", "ethane", "propane", "n-butane"] {
        let k = match fit(&points, system) {
            Ok(k) => k,
            Err(e) => {
                eprintln!("{system}: {e}");
                return ExitCode::from(2);
            }
        };
        let s = summary(&deviations(&points, system, k).unwrap_or_default());
        println!(
            "{system}: k {k:.6} ({:.4}); {}/{} solved, AAD {:.2} %, bias {:+.2} %, worst {:+.1} %",
            k, s.solved, s.points, s.aad, s.bias, s.worst
        );
    }
    ExitCode::SUCCESS
}
