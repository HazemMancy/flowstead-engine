//! `fs-validate`: runs validation/cases and writes validation/REPORT.md.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Usage: `fs-validate [--root DIR] [--check] [--write-hash] [--dump FILE]`. `--dump` writes every output, one
//! line each, for comparing two builds (D130). Without `--check` the report is written. With
//! `--check` (CI) it is only compared with the committed file. `--write-hash` also writes
//! `validation/determinism.hash` (ARCHITECTURE section 8, D87); the test `determinism` checks it on every
//! platform. Exit codes: 0 all blocking checks pass; 1 a blocking check fails; 2 a case file is refused or a file cannot be read or written; 3 (`--check`) the committed report is out of date
//! (1 takes precedence).

use std::path::PathBuf;
use std::process::ExitCode;

fn main() -> ExitCode {
    let mut root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..");
    let mut check = false;
    let mut write_hash = false;
    let mut dump: Option<PathBuf> = None;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--check" => check = true,
            "--write-hash" => write_hash = true,
            "--dump" => match args.next() {
                Some(f) => dump = Some(PathBuf::from(f)),
                None => {
                    eprintln!("--dump needs a file");
                    return ExitCode::from(2);
                }
            },
            "--root" => match args.next() {
                Some(r) => root = PathBuf::from(r),
                None => {
                    eprintln!("--root needs a directory");
                    return ExitCode::from(2);
                }
            },
            other => {
                eprintln!(
                    "unknown argument '{other}'; usage: fs-validate [--root DIR] [--check] [--write-hash] [--dump FILE]"
                );
                return ExitCode::from(2);
            }
        }
    }
    let root = root.canonicalize().unwrap_or(root);
    let cases = match fs_validation::case::load(&root, &root.join("validation").join("cases")) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("{} problem(s) in the case files:", e.0.len());
            for p in &e.0 {
                eprintln!("  {p}");
            }
            return ExitCode::from(2);
        }
    };
    if let Some(f) = &dump
        && let Err(e) = std::fs::write(f, fs_validation::determinism::dump(&cases))
    {
        eprintln!("cannot write {}: {e}", f.display());
        return ExitCode::from(2);
    }
    if write_hash {
        let d = fs_validation::determinism::determinism(&cases);
        let path = root.join("validation").join("determinism.hash");
        let text = format!(
            "# FNV-1a 64-bit of the bits of every validation output ({} cases, {} numbers); ARCHITECTURE 8, D87.\n\
             # Written by `cargo run -p fs-validation -- --write-hash`; checked by crates/validation/tests/determinism.rs.\n\
             {}\n",
            d.cases,
            d.numbers,
            d.hex()
        );
        if let Err(e) = std::fs::write(&path, text) {
            eprintln!("cannot write {}: {e}", path.display());
            return ExitCode::from(2);
        }
        println!(
            "determinism hash {} ({} cases, {} numbers)",
            d.hex(),
            d.cases,
            d.numbers
        );
    }
    let results = fs_validation::run(&cases);
    let text = fs_validation::report(&cases, &results);
    let path = root.join("validation").join("REPORT.md");
    let blocking = fs_validation::blocking_failures(&results);
    let failed: Vec<_> = results.iter().filter(|r| r.failed()).collect();
    for r in &failed {
        eprintln!(
            "{} {} {}: ours {:?}, reference {:?}{}",
            if r.check.blocking {
                "FAIL"
            } else {
                "fail (non-blocking)"
            },
            r.case,
            r.check.label(),
            r.ours,
            r.check.expected,
            match &r.outcome {
                fs_validation::Outcome::Error(m) => format!(" ({m})"),
                _ => String::new(),
            }
        );
    }
    println!(
        "{} cases, {} checks, {} failed ({blocking} blocking)",
        cases.len(),
        results.len(),
        failed.len()
    );
    if check {
        let committed = std::fs::read_to_string(&path).unwrap_or_default().replace("\r\n", "\n");
        if committed != text {
            eprintln!(
                "{} is out of date: run `cargo run -p fs-validation` and commit it",
                path.display()
            );
            // A blocking failure is the more important message.
            return ExitCode::from(if blocking > 0 { 1 } else { 3 });
        }
    } else if let Err(e) = std::fs::write(&path, &text) {
        eprintln!("cannot write {}: {e}", path.display());
        return ExitCode::from(2);
    }
    if blocking > 0 {
        ExitCode::from(1)
    } else {
        ExitCode::SUCCESS
    }
}
