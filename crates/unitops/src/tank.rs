//! Tank (docs/M6-DESIGN.md 7.8).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Not built yet: task M6-3.

use crate::registry::Module;
use crate::unit::{Port, UnitError};

pub const MODULE: Module = Module::stub(
    "M6-3",
    &[
        Port::inlet(0, "feed"),
        Port::outlet(0, "vapour"),
        Port::outlet(1, "liquid"),
    ],
    |_| Err(UnitError::NotBuilt("M6-3")),
);
