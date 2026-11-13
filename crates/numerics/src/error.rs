//! Errors of the numerics crate.

use core::fmt;

/// Failure of a linear-algebra routine.
#[derive(Debug, Clone, PartialEq)]
pub enum NumericsError {
    /// Matrix and vector sizes do not agree.
    DimensionMismatch { matrix: usize, vector: usize },
    /// An input contains NaN or an infinity.
    NonFinite,
    /// LU: no usable pivot in this column (the matrix is singular to working precision).
    Singular { column: usize },
    /// Cholesky: the matrix is not positive definite (failed at this column).
    NotPositiveDefinite { column: usize },
    /// Modified Cholesky: no shift up to the limit made the matrix positive definite.
    ShiftLimit { shift: f64 },
}

impl fmt::Display for NumericsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DimensionMismatch { matrix, vector } => {
                write!(f, "matrix of size {matrix} and vector of length {vector} do not match")
            }
            Self::NonFinite => write!(f, "input contains NaN or infinity"),
            Self::Singular { column } => write!(f, "matrix is singular (no pivot in column {column})"),
            Self::NotPositiveDefinite { column } => {
                write!(f, "matrix is not positive definite (failed at column {column})")
            }
            Self::ShiftLimit { shift } => {
                write!(f, "no diagonal shift up to {shift:e} made the matrix positive definite")
            }
        }
    }
}

impl std::error::Error for NumericsError {}
