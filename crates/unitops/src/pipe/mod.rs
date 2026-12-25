//! Pipe segment (docs/M6-DESIGN.md 10.1, 10.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Not built yet: task M6-6.

use crate::registry::Module;
use crate::unit::{Port, UnitError};

pub const MODULE: Module = Module::stub("M6-6", &[Port::inlet(0, "inlet"), Port::outlet(0, "outlet")], |_| {
    Err(UnitError::NotBuilt("M6-6"))
});

pub mod beggs_brill;
pub mod fittings;
pub mod friction;
