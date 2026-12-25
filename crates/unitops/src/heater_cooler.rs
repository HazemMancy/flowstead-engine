//! Heater, cooler and air cooler (docs/M6-DESIGN.md 7.7).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Not built yet: task M6-2.

use crate::registry::Module;
use crate::unit::{Port, UnitError};

pub const HEATER: Module = Module::stub(
    "M6-2",
    &[
        Port::inlet(0, "inlet"),
        Port::outlet(0, "outlet"),
        Port::energy_in(1, "duty"),
    ],
    |_| Err(UnitError::NotBuilt("M6-2")),
);

pub const COOLER: Module = Module::stub(
    "M6-2",
    &[
        Port::inlet(0, "inlet"),
        Port::outlet(0, "outlet"),
        Port::energy_out(1, "duty"),
    ],
    |_| Err(UnitError::NotBuilt("M6-2")),
);

pub const AIR_COOLER: Module = Module::stub("M6-2", &[Port::inlet(0, "inlet"), Port::outlet(0, "outlet")], |_| {
    Err(UnitError::NotBuilt("M6-2"))
});
