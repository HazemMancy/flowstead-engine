//! Reads data/SOURCES.toml and data/compounds/*.toml, refuses any value without an allowed source
//! (docs/DATA_SOURCES.md, DECISIONS D21, D25), and writes the compound table to $OUT_DIR/compounds.rs.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#[path = "build/datafile.rs"]
mod datafile;

use std::path::PathBuf;

fn main() {
    let manifest = PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").unwrap_or_default());
    let data = manifest.join("..").join("..").join("data");
    println!("cargo::rerun-if-changed={}", data.display());
    println!("cargo::rerun-if-changed={}", data.join("compounds").display());
    println!(
        "cargo::rerun-if-changed={}",
        data.join("transport").join("parachor.toml").display()
    );
    println!("cargo::rerun-if-changed=build/datafile.rs");
    if let Ok(rd) = std::fs::read_dir(data.join("compounds")) {
        for e in rd.flatten() {
            println!("cargo::rerun-if-changed={}", e.path().display());
        }
    }
    match datafile::load(&data) {
        Ok(loaded) => {
            let out = PathBuf::from(std::env::var_os("OUT_DIR").unwrap_or_default()).join("compounds.rs");
            if let Err(e) = std::fs::write(&out, datafile::render(&loaded)) {
                eprintln!("cannot write {}: {e}", out.display());
                std::process::exit(1);
            }
        }
        Err(problems) => {
            eprintln!(
                "data/ has {} problem(s); every value needs an allowed source (docs/DATA_SOURCES.md):",
                problems.0.len()
            );
            for p in &problems.0 {
                eprintln!("  data/{p}");
            }
            std::process::exit(1);
        }
    }
}
