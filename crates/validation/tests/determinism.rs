//! The determinism check (ARCHITECTURE section 8, task M3-8): every validation case's outputs, hashed by their
//! bits, equal the committed `validation/determinism.hash` on every platform CI runs: Linux x86-64 and aarch64,
//! macOS, Windows (the `test` job) and wasm32 under Node's WASI (the `wasm-test` job). The same run twice gives the
//! same hash, and so does a run on a second thread (native only: wasm32-wasip1 has no threads).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(clippy::unwrap_used, clippy::panic, clippy::print_stdout, reason = "test file")]

use fs_validation::case;
use fs_validation::determinism::{determinism, parse_committed};
use std::path::PathBuf;

/// The repository root; `FS_VALIDATION_ROOT` overrides it (a WASI runner that maps the repository to another guest
/// path, as on Windows).
fn root() -> PathBuf {
    std::env::var("FS_VALIDATION_ROOT").map_or_else(
        |_| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join(".."),
        PathBuf::from,
    )
}

#[test]
fn same_hash_as_committed() {
    let root = root();
    let cases = case::load(&root, &root.join("validation").join("cases")).unwrap();
    let first = determinism(&cases);
    println!(
        "determinism hash {} ({} cases, {} numbers), target {}",
        first.hex(),
        first.cases,
        first.numbers,
        std::env::consts::ARCH
    );
    assert!(first.numbers > 1000, "{first:?}");
    let second = determinism(&cases);
    assert_eq!(first, second, "two runs in one process differ");
    #[cfg(not(target_family = "wasm"))]
    {
        let c = cases.clone();
        let threaded = std::thread::spawn(move || determinism(&c)).join().unwrap();
        assert_eq!(first, threaded, "a run on a second thread differs");
    }
    let text = std::fs::read_to_string(root.join("validation").join("determinism.hash")).unwrap();
    let committed = parse_committed(&text).unwrap();
    assert_eq!(
        first.hash,
        committed,
        "determinism hash {} differs from the committed {committed:016x}: the platform computed different bits, \
         or an output changed (then run `cargo run -p fs-validation -- --write-hash` and commit the file)",
        first.hex()
    );
}
