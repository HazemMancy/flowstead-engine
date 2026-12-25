//! Two- and three-phase separator (docs/M6-DESIGN.md 7.8).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Not built yet: task M6-3.

use crate::registry::Module;
use crate::unit::{Port, UnitError};

pub const TWO_PHASE: Module = Module::stub(
    "M6-3",
    &[
        Port::inlet(0, "feed"),
        Port::inlet(1, "feed 2").optional(),
        Port::outlet(0, "vapour"),
        Port::outlet(1, "liquid"),
    ],
    |_| Err(UnitError::NotBuilt("M6-3")),
);

pub const THREE_PHASE: Module = Module::stub(
    "M6-3",
    &[
        Port::inlet(0, "feed"),
        Port::inlet(1, "feed 2").optional(),
        Port::outlet(0, "vapour"),
        Port::outlet(1, "light liquid"),
        Port::outlet(2, "heavy liquid"),
    ],
    |_| Err(UnitError::NotBuilt("M6-3")),
);
