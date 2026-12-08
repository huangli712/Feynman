//
// Project : QuYuan (曲院)
// File    : src/sigma/error.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the error of an inner solve
//

//! The error an approximation returns when one of its inner solves fails.

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use crate::driver::Vie2Failure;

/// A failed inner solve of an approximation.
#[derive(Clone, Debug, PartialEq)]
pub struct SolveError {
    /// The auxiliary quantity (`W`, `T`, `D`) or the stage that failed.
    pub quantity: String,

    /// Description of the failure.
    pub message: String,
}

impl SolveError {
    /// The error of an auxiliary Matsubara solve whose residual stays
    /// above the threshold `residual_tol` after the solves of
    /// `solve_vie2_mat`.
    pub fn residual(quantity: String, failure: Vie2Failure, tol: f64) -> SolveError {
        let Vie2Failure {
            residual,
            corrections,
            stalled,
        } = failure;
        let state = if stalled {
            "the preconditioned corrections of the matsubara solve do not converge: the residual is"
        } else {
            "matsubara residual is"
        };
        SolveError {
            quantity,
            message: format!(
                "{state} {residual:.6e} after {corrections} preconditioned corrections, above residual_tol {tol:.6e}"
            ),
        }
    }
}

impl Display for SolveError {
    /// The quantity and the description.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{}: {}", self.quantity, self.message)
    }
}

impl Error for SolveError {}
