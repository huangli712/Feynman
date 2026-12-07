//
// Project : QuYuan (曲院)
// File    : src/run/error.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the failures of a run
//

//! The error of a run: a model table that does not define a valid model,
//! an approximation that is not defined for the model, a failure of the
//! driver, or an output that could not be written.

use std::error::Error;
use std::fmt::{Display, Formatter, Result as FmtResult};

use crate::driver::DriverError;
use crate::output::WriteError;

/// A failure of a run.
#[derive(Debug)]
pub enum RunError {
    /// The model table does not define a valid model (the message of
    /// the builder).
    Model(String),

    /// The approximation is not defined for the model.
    Unsupported {
        /// The model table.
        model: String,

        /// The name of the approximation.
        approximation: String,
    },

    /// The driver failed.
    Driver(DriverError),

    /// An output file could not be written.
    Output(WriteError),

    /// The output directory could not be created.
    Io(String),

    /// An observable could not be produced (the message names it).
    Observable(String),
}

impl Display for RunError {
    /// One line naming the failure.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            RunError::Model(message) => write!(f, "invalid model: {message}"),
            RunError::Unsupported {
                model,
                approximation,
            } => write!(
                f,
                "approximation `{approximation}` is not defined for the {model} table"
            ),
            RunError::Driver(err) => write!(f, "{err}"),
            RunError::Output(err) => write!(f, "{err}"),
            RunError::Io(message) => write!(f, "{message}"),
            RunError::Observable(message) => write!(f, "observable: {message}"),
        }
    }
}

impl Error for RunError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            RunError::Driver(err) => Some(err),
            RunError::Output(err) => Some(err),
            _ => None,
        }
    }
}

impl From<DriverError> for RunError {
    fn from(err: DriverError) -> RunError {
        RunError::Driver(err)
    }
}

impl From<WriteError> for RunError {
    fn from(err: WriteError) -> RunError {
        RunError::Output(err)
    }
}
