//! Validation targets of milestone 6 (docs/M6-DESIGN.md 13), one module per task. A task adds its targets to its own list.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::targets::Outputs;
use serde_json::Value;
use std::collections::BTreeMap;

pub mod benchmarks;
pub mod black_oil;
pub mod exchanger;
pub mod fluid;
pub mod loops;
pub mod pipe;
pub mod rotating;
pub mod simple_units;
pub mod vessels;

/// What a target of milestone 6 gives: its numbers, and the statuses of its objects. Both are hashed, so that a path that ends in a
/// failure is proven to be the same on every platform (docs/M6-DESIGN.md 12.3). Iteration counts are numbers.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Answer {
    pub outputs: Outputs,
    pub statuses: BTreeMap<String, String>,
}

pub type Target = (&'static str, fn(&Value) -> Result<Answer, String>);

const TARGETS: [&[Target]; 9] = [
    fluid::TARGETS,
    simple_units::TARGETS,
    vessels::TARGETS,
    rotating::TARGETS,
    exchanger::TARGETS,
    pipe::TARGETS,
    black_oil::TARGETS,
    loops::TARGETS,
    benchmarks::TARGETS,
];

pub fn find(name: &str) -> Option<&'static Target> {
    TARGETS.iter().flat_map(|t| t.iter()).find(|(n, _)| *n == name)
}
