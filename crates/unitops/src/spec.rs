//! Specifications of a unit and the rules for too few and too many of them (docs/M6-DESIGN.md 5.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::notice::{Notice, NoticeCode};
use std::collections::BTreeMap;
use std::fmt;

/// The values the user gave a unit, SI, by the contract's keys.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SpecSet {
    values: BTreeMap<String, f64>,
}

impl SpecSet {
    pub fn new(values: BTreeMap<String, f64>) -> Self {
        Self { values }
    }

    pub fn get(&self, key: &str) -> Option<f64> {
        self.values.get(key).copied()
    }

    /// Used by a Set, an Adjust or a backward specification.
    pub fn set(&mut self, key: &str, value: f64) {
        self.values.insert(key.to_string(), value);
    }

    pub fn iter(&self) -> impl Iterator<Item = (&str, f64)> {
        self.values.iter().map(|(k, v)| (k.as_str(), *v))
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum SpecError {
    /// S1.
    TooFew(String),
    /// S2: a value that cannot be, with the key, the value and the limit.
    Value(String),
    /// S3.
    Disagree(String),
}

impl fmt::Display for SpecError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFew(t) | Self::Value(t) | Self::Disagree(t) => f.write_str(t),
        }
    }
}

/// How closely redundant specifications must agree (S3).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Agreement {
    /// 1e-6 relative.
    Relative,
    /// 1e-4 K.
    Temperature,
}

impl Agreement {
    fn holds(self, a: f64, b: f64) -> bool {
        let limit = match self {
            Self::Relative => 1e-6 * a.abs().max(b.abs()),
            Self::Temperature => 1e-4,
        };
        // NaN does not agree with anything.
        (a - b).abs() <= limit
    }
}

/// One specification that was given: its words ("pressure drop 10 bar") and the value of the unknown that follows from it.
#[derive(Debug, Clone, PartialEq)]
pub struct Candidate {
    pub words: String,
    pub gives: f64,
}

/// Exactly one specification set must be given, or all that are given must agree (S1, S3). The first is used; none is dropped without a
/// word. `needs`: what to say when there is none, "outlet pressure or pressure drop".
pub fn pick_one(needs: &str, given: &[Candidate], how: Agreement) -> Result<(f64, Option<Notice>), SpecError> {
    let [first, others @ ..] = given else {
        return Err(SpecError::TooFew(format!("under-specified: give one of {needs}")));
    };
    if let Some(o) = others.iter().find(|o| !how.holds(first.gives, o.gives)) {
        return Err(SpecError::Disagree(format!(
            "over-specified: {} and {} disagree",
            first.words, o.words
        )));
    }
    let said = (!others.is_empty()).then(|| {
        let names: Vec<&str> = others.iter().map(|o| o.words.as_str()).collect();
        Notice::info(
            NoticeCode::SpecsAgree,
            format!("{} is used; {} agrees with it", first.words, names.join(", ")),
        )
    });
    Ok((first.gives, said))
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    fn c(words: &str, gives: f64) -> Candidate {
        Candidate {
            words: words.into(),
            gives,
        }
    }

    #[test]
    fn one_none_agreeing_and_disagreeing() {
        let r = Agreement::Relative;
        let e = pick_one("a or b", &[], r).unwrap_err();
        assert_eq!(e.to_string(), "under-specified: give one of a or b");
        assert_eq!(pick_one("", &[c("a", 2.0)], r).unwrap(), (2.0, None));
        let (v, n) = pick_one("", &[c("a", 2.0), c("b", 2.0 + 1e-6)], r).unwrap();
        assert!(v == 2.0 && n.is_some_and(|n| n.text.contains("b agrees")));
        let e = pick_one(
            "",
            &[c("outlet pressure 20 bar", 20.0), c("pressure drop 10 bar", 30.0)],
            r,
        )
        .unwrap_err();
        assert_eq!(
            e.to_string(),
            "over-specified: outlet pressure 20 bar and pressure drop 10 bar disagree"
        );
        assert!(pick_one("", &[c("a", 1.0), c("b", f64::NAN)], r).is_err());
        assert!(pick_one("", &[c("a", 300.0), c("b", 300.000_09)], Agreement::Temperature).is_ok());
    }
}
