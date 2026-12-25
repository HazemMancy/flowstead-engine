//! Heat exchanger (docs/M6-DESIGN.md 9).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Not built yet: task M6-5.

use crate::registry::Module;
use crate::unit::{Port, UnitError};

pub const MODULE: Module = Module::stub(
    "M6-5",
    &[
        Port::inlet(0, "side A in"),
        Port::inlet(1, "side B in"),
        Port::outlet(0, "side A out"),
        Port::outlet(1, "side B out"),
    ],
    |_| Err(UnitError::NotBuilt("M6-5")),
);
