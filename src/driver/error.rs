//
// Project : QuYuan (曲院)
// File    : src/driver/error.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the failures of the driver
//

//! The error of the driver: an inner solve that failed, a loop that did
//! not converge, or a nonlinear residual above the threshold.

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use super::event::Stage;
use crate::approximation::SolveError;

use super::steps::library_step;

/// A failure of the driver.
#[derive(Clone, Debug, PartialEq)]
pub enum DriverError {
    /// An inner solve of the approximation failed.
    Inner(Stage, i64, SolveError),
    /// A loop did not converge within its maximal number of iterations.
    NotConverged {
        /// The stage of the loop.
        stage: Stage,
        /// The KB step of the failed propagation, `0` for Matsubara and
        /// `k+1` for the start-up block.
        kb_step: i64,
        /// The maximal number of iterations.
        iterations: i64,
        /// The last change of the iterate.
        err: f64,
    },
    /// The nonlinear residual of the accepted iterate is above the
    /// threshold.
    Residual {
        /// The stage that was accepted.
        stage: Stage,
        /// The KB step of the propagation, `0` for Matsubara and `k+1`
        /// for the start-up block.
        kb_step: i64,
        /// The residual.
        residual: f64,
        /// The threshold `residual_tol`.
        tol: f64,
    },
}

impl Display for DriverError {
    /// One line naming the stage, the step and the failure.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            DriverError::Inner(stage, kb, err) => write!(
                f,
                "inner solve failed in the {} stage at KB step {kb}: {err}",
                stage
            ),
            DriverError::NotConverged {
                stage,
                kb_step,
                iterations,
                err,
            } => match stage {
                Stage::Propagate => write!(
                    f,
                    "propagation of KB step {kb_step} (library step {}) did not converge \
                     within {iterations} iterations (error {err:.6e})",
                    library_step(*kb_step)
                ),
                _ => write!(
                    f,
                    "{} loop did not converge within {iterations} iterations (error {err:.6e})",
                    stage
                ),
            },
            DriverError::Residual {
                stage,
                kb_step,
                residual,
                tol,
            } => match stage {
                Stage::Propagate => write!(
                    f,
                    "nonlinear residual of KB step {kb_step} (library step {}) is {residual:.6e}, \
                     above residual_tol {tol:.6e}",
                    library_step(*kb_step)
                ),
                _ => write!(
                    f,
                    "nonlinear residual of the {} stage is {residual:.6e}, above residual_tol {tol:.6e}",
                    stage
                ),
            },
        }
    }
}

impl Error for DriverError {}
