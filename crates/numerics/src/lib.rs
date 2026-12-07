//! Deterministic numerics for Flowstead Engine.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md section 4.1; cubic equation: docs/THERMO-DESIGN.md section 1.5.
//! Every transcendental function goes through [`math`] (pure-Rust `libm`), so native and wasm32 builds give the
//! same bits (DECISIONS D3). No allocation in the hot paths except [`DenseMatrix`] construction.

pub mod consts;
mod cubic;
mod error;
mod linalg;
pub mod math;
mod roots;
mod sum;

pub use cubic::{CubicRoots, cubic_real_roots};
pub use error::NumericsError;
pub use linalg::{DenseMatrix, TrustRegionStep, cholesky_solve, lu_solve, modified_cholesky_solve, trust_region_step};
pub use roots::{Root, RootError, RootTol, brent, safeguarded_newton};
pub use sum::sum;
