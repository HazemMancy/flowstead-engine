//! Splitter (docs/M6-DESIGN.md 7.4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Not built yet: task M6-2.

use crate::registry::Module;
use crate::unit::{Port, UnitError};

pub const MODULE: Module = Module::stub(
    "M6-2",
    &[
        Port::inlet(0, "inlet"),
        Port::outlet(0, "outlet 1"),
        Port::outlet(1, "outlet 2"),
        Port::outlet(2, "outlet 3").optional(),
    ],
    |_| Err(UnitError::NotBuilt("M6-2")),
);
