//! The determinism check (ARCHITECTURE section 8, task M3-8): every validation case's outputs, hashed by their
//! bits, equal the committed `validation/determinism.hash` on every platform CI runs: Linux x86-64 and aarch64,
//! macOS, Windows (the `test` job) and wasm32 under Node's WASI (the `wasm-test` job). The same run twice gives the
//! same hash, and so does a run on a second thread (native only: wasm32-wasip1 has no threads).
//!
//! wasm32-wasip1 has no threads, so `tools/check-local.sh` shares its cases among processes (`part`): with
//! `FS_VALIDATION_PART=k/n` this test runs the cases k, k + n, k + 2n, ... twice, compares the two runs and writes the
//! bytes to be hashed to the directory `FS_VALIDATION_PARTS`; with `FS_VALIDATION_PART=all/n` it reads the n parts
//! back and checks the hash of all of them, in case order, against the committed one. Without the variable it does
//! everything in one process, as CI does.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(clippy::unwrap_used, clippy::panic, clippy::print_stdout, reason = "test file")]

use fs_validation::case;
use fs_validation::case::Case;
use fs_validation::determinism::{CaseBytes, Determinism, all_bytes, combine, determinism, parse_committed};
use std::path::{Path, PathBuf};

/// The repository root; `FS_VALIDATION_ROOT` overrides it (a WASI runner that maps the repository to another guest
/// path, as on Windows).
fn root() -> PathBuf {
    std::env::var("FS_VALIDATION_ROOT").map_or_else(
        |_| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join(".."),
        PathBuf::from,
    )
}

fn check(root: &Path, found: Determinism) {
    println!(
        "determinism hash {} ({} cases, {} numbers), target {}",
        found.hex(),
        found.cases,
        found.numbers,
        std::env::consts::ARCH
    );
    assert!(found.numbers > 1000, "{found:?}");
    let text = std::fs::read_to_string(root.join("validation").join("determinism.hash")).unwrap();
    let committed = parse_committed(&text).unwrap();
    assert_eq!(
        found.hash,
        committed,
        "determinism hash {} differs from the committed {committed:016x}: the platform computed different bits, \
         or an output changed (then run `cargo run -p fs-validation -- --write-hash` and commit the file)",
        found.hex()
    );
}

/// A part's file: per case, the count of numbers and the length of the bytes (little-endian u64), then the bytes.
fn write_part(file: &Path, cases: &[CaseBytes]) {
    let mut b = Vec::new();
    for c in cases {
        b.extend((c.numbers as u64).to_le_bytes());
        b.extend((c.bytes.len() as u64).to_le_bytes());
        b.extend(&c.bytes);
    }
    std::fs::write(file, b).unwrap();
}

fn read_part(file: &Path) -> Vec<CaseBytes> {
    let b = std::fs::read(file).unwrap_or_else(|e| panic!("{}: {e}", file.display()));
    let word = |at: usize| usize::try_from(u64::from_le_bytes(b[at..at + 8].try_into().unwrap())).unwrap();
    let (mut at, mut v) = (0, Vec::new());
    while at < b.len() {
        let (numbers, len) = (word(at), word(at + 8));
        v.push(CaseBytes {
            bytes: b[at + 16..at + 16 + len].to_vec(),
            numbers,
        });
        at += 16 + len;
    }
    v
}

/// `FS_VALIDATION_PART` (see the top of the file).
fn part(root: &Path, cases: &[Case], which: &str) {
    let dir = PathBuf::from(std::env::var("FS_VALIDATION_PARTS").unwrap());
    let (k, n) = which.split_once('/').unwrap();
    let n: usize = n.parse().unwrap();
    let file = |k: usize| dir.join(format!("part-{k}-of-{n}"));
    if k == "all" {
        let parts: Vec<_> = (0..n).map(|k| read_part(&file(k))).collect();
        assert_eq!(
            parts.iter().map(Vec::len).sum::<usize>(),
            cases.len(),
            "cases in the parts"
        );
        return check(root, combine((0..cases.len()).map(|i| &parts[i % n][i / n])));
    }
    let k: usize = k.parse().unwrap();
    assert!(k < n, "part {which}");
    let mine: Vec<Case> = cases.iter().skip(k).step_by(n).cloned().collect();
    let first = all_bytes(&mine);
    assert!(
        first == all_bytes(&mine),
        "two runs in one process differ (part {which})"
    );
    write_part(&file(k), &first);
}

#[test]
fn same_hash_as_committed() {
    let root = root();
    let cases = case::load(&root, &root.join("validation").join("cases")).unwrap();
    if let Ok(which) = std::env::var("FS_VALIDATION_PART") {
        return part(&root, &cases, &which);
    }
    let first = determinism(&cases);
    let second = determinism(&cases);
    assert_eq!(first, second, "two runs in one process differ");
    #[cfg(not(target_family = "wasm"))]
    {
        let c = cases.clone();
        let threaded = std::thread::spawn(move || determinism(&c)).join().unwrap();
        assert_eq!(first, threaded, "a run on a second thread differs");
    }
    check(&root, first);
}
