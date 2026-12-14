//
// Project : QuYuan (曲院)
// File    : src/run/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : a run from the typed configuration
//

//! A run from the typed configuration: the model, the grid, the
//! approximation, the driver (the self-consistent loops or the one-shot
//! mode of `solver.mode`), the observables and the output files of the
//! binary `feynman`. [`execute`] resolves nothing by itself: it takes
//! the effective configuration of `config::resolve` and builds
//! everything from it.

mod approximation;
mod cluster;
mod error;
mod execute;
mod grid;
mod holstein;
mod lattice;
pub mod memory;
mod observables;
mod output;
mod probe;
mod statistics;

pub use error::RunError;

pub use execute::{DrudeEstimate, RunReport, execute, execute_with, execute_with_budget};

#[cfg(test)]
pub(crate) use holstein::cross_channel_at;

pub use statistics::Statistics;
