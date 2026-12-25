//! The wire contract: serde types of Flowstead's contract (ARCHITECTURE 6, docs/M6-DESIGN.md section 4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Written from `reference/flowstead/contracts/Model.cs` and `Results.cs` (the specification),
//! `shared/openapi.yaml` and the recorded fixtures. camelCase properties, snake_case enum values, nulls omitted on
//! write. A field that is not declared never refuses a flowsheet: it lands in `other` and is named in a message
//! ([`unread`]). Maps are ordered (`BTreeMap`) so a result serialises to the same bytes every time (ARCHITECTURE 8).

mod flowsheet;
mod hypothetical;
pub(crate) mod keys;
mod petroleum;
mod result;
pub(crate) mod unread;

pub use flowsheet::*;
pub use hypothetical::*;
pub use petroleum::*;
pub use result::*;

use serde::Deserialize;

/// A list, map or text where null means empty (D16).
pub(crate) fn null_is_default<'de, D, T>(d: D) -> Result<T, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de> + Default,
{
    Ok(Option::<T>::deserialize(d)?.unwrap_or_default())
}
