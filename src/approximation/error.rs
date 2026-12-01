//
// Project : QuYuan (曲院)
// File    : src/approximation/error.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the error of an inner solve
//

//! The error an approximation returns when one of its inner solves fails.

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

/// A failed inner solve of an approximation.
#[derive(Clone, Debug, PartialEq)]
pub struct SolveError {
    /// The auxiliary quantity (`W`, `T`, `D`) or the stage that failed.
    pub quantity: String,
    /// Description of the failure.
    pub message: String,
}

impl Display for SolveError {
    /// The quantity and the description.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{}: {}", self.quantity, self.message)
    }
}

impl Error for SolveError {}
