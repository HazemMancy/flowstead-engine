//! Unit operations, streams and the one interface through which a unit sees its fluid.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/M6-DESIGN.md sections 3 and 5 (D190, D192). This file is a list of modules only. A module whose task is not built yet
//! says so by name ([`unit::UnitError::NotBuilt`]).

pub mod balance;
#[cfg(test)]
mod example;
pub mod fluid;
pub mod notice;
pub mod registry;
pub mod spec;
pub mod stream;
pub mod unit;

pub mod component_splitter;
pub mod compressor;
pub mod curve;
pub mod effectiveness;
pub mod expander;
pub mod heat_exchanger;
pub mod heater_cooler;
pub mod mixer;
pub mod orifice;
pub mod pipe;
pub mod polytropic;
pub mod pump;
pub mod separator;
pub mod splitter;
pub mod tank;
pub mod valve;
pub mod valve_cv;
