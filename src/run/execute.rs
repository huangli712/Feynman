//
// Project : QuYuan (曲院)
// File    : src/run/execute.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the entry point of a run and its report
//

//! The entry point of a run ([`execute`]): the dispatch to the model of
//! the configuration, the solve in the mode of the configuration and the
//! report of the outcome.

use std::fmt::{Display, Formatter, Result as FmtResult};

use kadanoffbaym::io::fmt_g17;

use crate::config::{Config, Mode, Model};
use crate::driver::{DriverError, LogEvent, SolverContext};
use crate::greens::GreenSet;
use crate::sigma::SelfEnergy;

use crate::run::RunError;

use crate::driver::{solve_one_shot, solve_with_sigma};

use crate::run::{cluster, holstein, lattice};

/// The outcome of a run: the files written and the conservation
/// diagnostics of the series.
#[derive(Clone, Debug)]
pub struct RunReport {
    /// The files written into the output directory, relative to it, in
    /// the order of writing.
    pub files: Vec<String>,

    /// The equilibrium particle number `N^M` of the Matsubara slot
    /// (per cell for a lattice), the normalization of the drifts.
    pub n_matsubara: f64,

    /// `|dN|/N` over `[0, tmax]`: the largest deviation of the particle
    /// number from its Matsubara value, per particle; a diagnostic of
    /// the conservation only for a run without a drive.
    pub drift_n: f64,

    /// `|dE|/N` over `[0, tmax]`: the largest deviation of the total
    /// energy from its value at `t = 0`, per particle; a diagnostic of
    /// the conservation only for a run without a drive and without a
    /// field.
    pub drift_e: f64,

    /// The rows of `double_occupancy_total.txt` when that observable is
    /// enabled: the steps with a uniform, non-zero `U`; `0` when `U = 0`
    /// at every step and no file is written (`None` otherwise).
    pub double_occupancy_total_rows: Option<usize>,
}

impl Display for RunReport {
    /// The report of the binary, one `key = value` line per quantity and
    /// one line per file.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        writeln!(f, "run.n_matsubara = {}", fmt_g17(self.n_matsubara))?;
        writeln!(f, "run.drift_n = {}", fmt_g17(self.drift_n))?;
        writeln!(f, "run.drift_e = {}", fmt_g17(self.drift_e))?;
        if let Some(rows) = self.double_occupancy_total_rows {
            writeln!(f, "run.double_occupancy_total_rows = {rows}")?;
        }
        for file in &self.files {
            writeln!(f, "run.file = {file}")?;
        }
        Ok(())
    }
}

/// Solves the Dyson equation in the mode of the configuration: the
/// self-consistent loops, or the one-shot mode with the free propagator
/// solved into `g0` (`None` in the self-consistent mode).
pub(super) fn drive(
    ctx: &SolverContext,
    approx: &mut dyn SelfEnergy,
    g0: Option<&mut GreenSet>,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    log: &mut dyn FnMut(&LogEvent),
) -> Result<(), DriverError> {
    match g0 {
        Some(g0) => solve_one_shot(approx, ctx, g0, g, sigma, &mut |e| log(e)),
        None => solve_with_sigma(approx, ctx, g, sigma, &mut |e| log(e)),
    }
}

/// Whether the configuration selects the one-shot mode.
pub(super) fn one_shot(config: &Config) -> bool {
    config.solver.mode == Mode::OneShot
}

/// Runs the effective configuration `config`: the model table, the grid
/// and the solver settings, the approximation of the `approximation`
/// key, the observables and the output files of `[output]`. `log`
/// receives the events of the driver (`driver::LogEvent`).
pub fn execute(config: &Config, log: &mut dyn FnMut(&LogEvent)) -> Result<RunReport, RunError> {
    match config.model {
        Model::Cluster => cluster::run(config, false, log),
        Model::Kanamori => cluster::run(config, true, log),
        Model::Lattice => lattice::run(config, log),
        Model::Holstein => holstein::run(config, false, log),
        Model::HubbardHolstein => holstein::run(config, true, log),
    }
}
