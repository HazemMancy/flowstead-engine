//! The determinism hash (ARCHITECTURE section 8, task M3-8): every validation case is run and every number it
//! outputs is hashed by its bits, so one 64-bit value says whether a platform computes exactly what another does.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! FNV-1a, 64-bit, over, in case order: the case label and target, then each output's key and `f64::to_bits`
//! (little-endian) in key order (outputs are a `BTreeMap`). A target that refuses its input hashes its message, a
//! target that is not built yet its task; a target of milestone 6 also the statuses of its objects. Expected and tolerance values are not hashed: they are inputs. The
//! committed value is `validation/determinism.hash`; CI checks it on Linux x86-64 and aarch64, macOS, Windows and
//! wasm32 (Node's WASI).

use crate::case::Case;
use crate::parallel::run_all;
use crate::targets::Run;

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

/// The bytes hashed for one case, and how many output numbers they hold.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CaseBytes {
    pub bytes: Vec<u8>,
    pub numbers: usize,
}

fn case_bytes(c: &Case, run: &Run) -> CaseBytes {
    let mut b = Vec::new();
    // A string, with its length first so that concatenations cannot collide.
    let text = |b: &mut Vec<u8>, s: &str| {
        b.extend((s.len() as u64).to_le_bytes());
        b.extend(s.as_bytes());
    };
    let mut numbers = 0;
    text(&mut b, &c.label());
    text(&mut b, &c.target);
    match run {
        Run::Ran(outputs) => {
            b.extend(b"ran");
            for (key, value) in outputs {
                text(&mut b, key);
                b.extend(value.to_bits().to_le_bytes());
                numbers += 1;
            }
        }
        Run::Answered(a) => {
            b.extend(b"answered");
            for (key, value) in &a.outputs {
                text(&mut b, key);
                b.extend(value.to_bits().to_le_bytes());
                numbers += 1;
            }
            // Statuses too: they are what a failing path ends in (docs/M6-DESIGN.md 12.3).
            for (key, status) in &a.statuses {
                text(&mut b, key);
                text(&mut b, status);
            }
        }
        Run::NotYet { task } => {
            b.extend(b"not yet");
            text(&mut b, task);
        }
        Run::Failed(message) => {
            b.extend(b"failed");
            text(&mut b, message);
        }
    }
    CaseBytes { bytes: b, numbers }
}

/// Run every case (on several threads, [`run_all`]); what is hashed for each, in case order.
pub fn all_bytes(cases: &[Case]) -> Vec<CaseBytes> {
    cases
        .iter()
        .zip(run_all(cases))
        .map(|(c, r)| case_bytes(c, &r))
        .collect()
}

/// The hash of the cases' bytes, in the given order.
pub fn combine<'a>(parts: impl IntoIterator<Item = &'a CaseBytes>) -> Determinism {
    let mut h = Fnv1a::default();
    let (mut cases, mut numbers) = (0, 0);
    for p in parts {
        h.bytes(&p.bytes);
        cases += 1;
        numbers += p.numbers;
    }
    Determinism {
        hash: h.finish(),
        cases,
        numbers,
    }
}

/// Run every case and hash its outputs in case order.
pub fn determinism(cases: &[Case]) -> Determinism {
    combine(&all_bytes(cases))
}

/// Every output of every case, one line each (`label | target | key = value`, or the not-yet / failed text): the
/// same values the hash covers, for a line-by-line comparison of two builds (`fs-validate --dump FILE`, D130).
pub fn dump(cases: &[Case]) -> String {
    use std::fmt::Write as _;
    let mut s = String::new();
    for (c, run) in cases.iter().zip(run_all(cases)) {
        let head = format!("{} | {}", c.label(), c.target);
        let _ = match run {
            Run::Ran(outputs) => outputs
                .iter()
                .try_for_each(|(key, value)| writeln!(s, "{head} | {key} = {value:e}")),
            Run::Answered(a) => a
                .outputs
                .iter()
                .try_for_each(|(key, value)| writeln!(s, "{head} | {key} = {value:e}"))
                .and_then(|()| {
                    a.statuses
                        .iter()
                        .try_for_each(|(key, status)| writeln!(s, "{head} | {key}: {status}"))
                }),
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
