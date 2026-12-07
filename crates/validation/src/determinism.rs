//! The determinism hash (ARCHITECTURE section 8, task M3-8): every validation case is run and every number it
//! outputs is hashed by its bits, so one 64-bit value says whether a platform computes exactly what another does.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! FNV-1a, 64-bit, over, in case order: the case label and target, then each output's key and `f64::to_bits`
//! (little-endian) in key order (outputs are a `BTreeMap`). A target that refuses its input hashes its message, a
//! target that is not built yet its task. Expected and tolerance values are not hashed: they are inputs. The
//! committed value is `validation/determinism.hash`; CI checks it on Linux x86-64 and aarch64, macOS, Windows and
//! wasm32 (Node's WASI).

use crate::case::Case;
use crate::targets::{self, Run};

const OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
const PRIME: u64 = 0x0000_0100_0000_01b3;

/// FNV-1a, 64-bit.
#[derive(Debug, Clone, Copy)]
pub struct Fnv1a(u64);

impl Default for Fnv1a {
    fn default() -> Self {
        Self(OFFSET)
    }
}

impl Fnv1a {
    pub fn bytes(&mut self, b: &[u8]) {
        for &x in b {
            self.0 ^= u64::from(x);
            self.0 = self.0.wrapping_mul(PRIME);
        }
    }

    /// A string, with its length first so that concatenations cannot collide.
    pub fn text(&mut self, s: &str) {
        self.bytes(&(s.len() as u64).to_le_bytes());
        self.bytes(s.as_bytes());
    }

    pub fn number(&mut self, x: f64) {
        self.bytes(&x.to_bits().to_le_bytes());
    }

    pub fn finish(self) -> u64 {
        self.0
    }
}

/// What was hashed: the hash, and how many cases and output numbers went into it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Determinism {
    pub hash: u64,
    pub cases: usize,
    pub numbers: usize,
}

impl Determinism {
    /// The form written in `validation/determinism.hash` and printed by CI: 16 lower-case hex digits.
    pub fn hex(&self) -> String {
        format!("{:016x}", self.hash)
    }
}

/// Run every case and hash its outputs.
pub fn determinism(cases: &[Case]) -> Determinism {
    let mut h = Fnv1a::default();
    let mut numbers = 0;
    for c in cases {
        h.text(&c.label());
        h.text(&c.target);
        match targets::run(&c.target, &c.input) {
            Run::Ran(outputs) => {
                h.bytes(b"ran");
                for (key, value) in &outputs {
                    h.text(key);
                    h.number(*value);
                    numbers += 1;
                }
            }
            Run::NotYet { task } => {
                h.bytes(b"not yet");
                h.text(task);
            }
            Run::Failed(message) => {
                h.bytes(b"failed");
                h.text(&message);
            }
        }
    }
    Determinism {
        hash: h.finish(),
        cases: cases.len(),
        numbers,
    }
}

/// Every output of every case, one line each (`label | target | key = value`, or the not-yet / failed text): the
/// same values the hash covers, for a line-by-line comparison of two builds (`fs-validate --dump FILE`, D130).
pub fn dump(cases: &[Case]) -> String {
    use std::fmt::Write as _;
    let mut s = String::new();
    for c in cases {
        let head = format!("{} | {}", c.label(), c.target);
        let _ = match targets::run(&c.target, &c.input) {
            Run::Ran(outputs) => outputs
                .iter()
                .try_for_each(|(key, value)| writeln!(s, "{head} | {key} = {value:e}")),
            Run::NotYet { task } => writeln!(s, "{head} | not yet: {task}"),
            Run::Failed(message) => writeln!(s, "{head} | failed: {message}"),
        };
    }
    s
}

/// The committed hash from the text of `validation/determinism.hash` (the first line; `#` lines are comments).
pub fn parse_committed(text: &str) -> Option<u64> {
    text.lines()
        .map(str::trim)
        .find(|l| !l.is_empty() && !l.starts_with('#'))
        .and_then(|l| u64::from_str_radix(l, 16).ok())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// FNV-1a 64-bit reference values (the published test vectors of the algorithm): "" and "a".
    #[test]
    fn fnv1a_vectors() {
        assert_eq!(Fnv1a::default().finish(), 0xcbf2_9ce4_8422_2325);
        let mut h = Fnv1a::default();
        h.bytes(b"a");
        assert_eq!(h.finish(), 0xaf63_dc4c_8601_ec8c);
        let mut h = Fnv1a::default();
        h.bytes(b"foobar");
        assert_eq!(h.finish(), 0x8594_4171_f739_67e8);
    }

    #[test]
    fn committed_file_format() {
        assert_eq!(parse_committed("# comment\n00000000000000ff\n"), Some(255));
        assert_eq!(parse_committed("# only a comment\n"), None);
    }
}
