//! Compressor (docs/M6-DESIGN.md 8.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Not built yet: task M6-4.

use crate::registry::Module;
use crate::unit::{Port, UnitError};

pub const MODULE: Module = Module::stub(
    "M6-4",
    &[
        Port::inlet(0, "inlet"),
        Port::outlet(0, "outlet"),
        Port::energy_in(1, "power"),
    ],
    |_| Err(UnitError::NotBuilt("M6-4")),
);
