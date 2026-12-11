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
use std::time::Instant;

use kadanoffbaym::io::fmt_g17;

use crate::config::{Config, Mode, Model, Solver};
use crate::driver::{Diagnostics, DriverError, LogEvent, SolverContext};
use crate::greens::GreenSet;
use crate::sigma::SelfEnergy;

use crate::run::statistics::Collector;
use crate::run::{RunError, Statistics};

use crate::driver::{
    evaluate_one_shot_diagnostics, solve_one_shot_diagnostics, solve_with_sigma_diagnostics,
};

use crate::run::{cluster, holstein, lattice};

/// The unverified Drude estimate of the report (`drude = true` of the
/// optical conductivity, V11 of the v4 plan): the estimate of the time
/// grid at the damping `eta = 1 / (T h)` and at its half.
#[derive(Clone, Debug, PartialEq)]
pub struct DrudeEstimate {
    /// The probe step `T`.
    pub t: i64,

    /// The Cartesian axis of the response.
    pub axis: usize,

    /// The damping `eta`.
    pub eta: f64,

    /// The estimate `K + Re sum_n g_n e^{ - eta tau_n } chi^R` at `eta`.
    pub value: f64,

    /// The estimate at `eta / 2`: its difference from `value` is a check
    /// of the stability in the damping, not a convergence proof.
    pub half: f64,
}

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

    /// The particle number `N(0)` of the first step of the real axis
    /// (per cell for a lattice); `|N(0) - N^M| / N^M` is the part of
    /// `drift_n` that the start-up leaves.
    pub n_initial: f64,

    /// `|dN|/N` over `[0, tmax]`: the largest deviation of the particle
    /// number from its Matsubara value, `max_t |N(t) - N^M| / N^M` (the
    /// absolute deviation when `N^M <= 0`); a diagnostic of the
    /// conservation only for a run without a drive.
    pub drift_n: f64,

    /// `|dE|/N` over `[0, tmax]`: the largest deviation of the total
    /// energy from its value at `t = 0`, per particle; a diagnostic of
    /// the conservation only for a run without a drive and without a
    /// field.
    pub drift_e: f64,

    /// `|dS^z|/N` over `[0, tmax]`: the largest deviation of the total
    /// spin `S^z = (N_up - N_down) / 2` (per cell for a lattice) from its
    /// value at `t = 0`, per particle, with the normalization of
    /// `drift_e`; `N_up` and `N_down` are conserved under every drive and
    /// every field of the tables, so the line is a residual of the solve
    /// in a driven run as well (`docs/theory/lattice.md`, section 10).
    pub drift_sz: f64,

    /// The probe steps of the FDT whose fit has no solution: they have no
    /// row of `fdt.txt`, empty when the FDT is not requested or every
    /// probe step succeeded; `fdt.txt` is not written when every probe
    /// step is in the list.
    pub fdt_failed: Vec<i64>,

    /// The unverified Drude estimates of the optical conductivity
    /// (`drude = true` of the observable), empty otherwise; one line
    /// `run.drude_estimate` per estimate.
    pub drude_estimates: Vec<DrudeEstimate>,

    /// The probe solves of the conserving optical response
    /// (`response = "conserving"`): two per source step and axis; `0`
    /// otherwise and for the stationary free reference, whose kernel is
    /// the analytic constant.
    pub probe_solves: usize,

    /// The rows of `double_occupancy_total.txt` when that observable is
    /// enabled: the steps with a uniform, non-zero `U`; `0` when `U = 0`
    /// at every step and no file is written (`None` otherwise).
    pub double_occupancy_total_rows: Option<usize>,

    /// The timing and the iteration counts of the stages of the solve
    /// when the diagnostics are on (`execute_with`), `None` otherwise.
    pub statistics: Option<Statistics>,
}

impl Display for RunReport {
    /// The report of the binary, one `key = value` line per quantity and
    /// one line per file.
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        writeln!(f, "run.n_matsubara = {}", fmt_g17(self.n_matsubara))?;
        writeln!(f, "run.n_initial = {}", fmt_g17(self.n_initial))?;
        writeln!(f, "run.drift_n = {}", fmt_g17(self.drift_n))?;
        writeln!(f, "run.drift_e = {}", fmt_g17(self.drift_e))?;
        writeln!(f, "run.drift_sz = {}", fmt_g17(self.drift_sz))?;
        if !self.fdt_failed.is_empty() {
            let steps: Vec<String> = self.fdt_failed.iter().map(i64::to_string).collect();
            writeln!(f, "run.fdt_failed = {}", steps.join(" "))?;
        }
        if let Some(rows) = self.double_occupancy_total_rows {
            writeln!(f, "run.double_occupancy_total_rows = {rows}")?;
        }
        for e in &self.drude_estimates {
            writeln!(
                f,
                "run.drude_estimate = {} {} {} {} {} (unverified)",
                e.t,
                e.axis,
                fmt_g17(e.eta),
                fmt_g17(e.value),
                fmt_g17(e.half)
            )?;
        }
        if self.probe_solves > 0 {
            writeln!(f, "run.optical_probe_solves = {}", self.probe_solves)?;
        }
        if let Some(s) = &self.statistics {
            writeln!(f, "run.time_matsubara = {:.3}", s.time_matsubara)?;
            writeln!(f, "run.time_start = {:.3}", s.time_start)?;
            writeln!(f, "run.time_propagate = {:.3}", s.time_propagate)?;
            writeln!(f, "run.iter_matsubara = {}", s.iter_matsubara)?;
            writeln!(f, "run.iter_start = {}", s.iter_start)?;
            writeln!(f, "run.iter_step_max = {}", s.iter_step_max)?;
            writeln!(f, "run.iter_step_mean = {:.3}", s.iter_step_mean)?;
        }
        for file in &self.files {
            writeln!(f, "run.file = {file}")?;
        }
        Ok(())
    }
}

/// Solves the Dyson equation in the mode of the configuration: the
/// self-consistent loops, or the one-shot mode on the base point in `g0`
/// (`None` in the self-consistent mode). The base point is the free
/// propagator, solved into `g0` here, unless `base_solved` says that a run
/// layer solved it there already ([`solve_base`], a base point named by
/// `solver.base`). Returns the statistics of the evaluation for the report
/// of the diagnostics `diagnostics`; the solve of a named base point is
/// not counted, its events reach `log` alone.
#[allow(clippy::too_many_arguments)]
pub(super) fn drive(
    ctx: &SolverContext,
    approx: &mut dyn SelfEnergy,
    g0: Option<&mut GreenSet>,
    base_solved: bool,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    diagnostics: Diagnostics,
    log: &mut dyn FnMut(&LogEvent),
) -> Result<Statistics, DriverError> {
    let mut collector = Collector::new();
    let mut counted = |event: &LogEvent| {
        collector.event(event);
        log(event);
    };
    let solved = match g0 {
        Some(g0) if base_solved => {
            evaluate_one_shot_diagnostics(approx, ctx, g0, g, sigma, diagnostics, &mut counted)
        }
        Some(g0) => {
            solve_one_shot_diagnostics(approx, ctx, g0, g, sigma, diagnostics, &mut counted)
        }
        None => solve_with_sigma_diagnostics(approx, ctx, g, sigma, diagnostics, &mut counted),
    };
    solved.map(|()| collector.finish(Instant::now()))
}

/// Whether the configuration selects the one-shot mode.
pub(super) fn one_shot(config: &Config) -> bool {
    config.solver.mode == Mode::OneShot
}

/// The base point of the one-shot mode named by `solver.base`: `Some`
/// with the name of the approximation whose self-consistent solution is
/// the base point, `None` for the free propagator.
pub(super) fn base(config: &Config) -> Option<&str> {
    (config.solver.base != Solver::DEFAULT_BASE).then_some(config.solver.base.as_str())
}

/// Solves a base point named by `solver.base` with the loops of the
/// self-consistent driver: the solution of the base approximation `approx`
/// into `g0` and its two-time self-energy into `sigma`. The events of the
/// solve reach `log`; they are not counted in the statistics of the
/// one-shot evaluation that follows.
pub(super) fn solve_base(
    ctx: &SolverContext,
    approx: &mut dyn SelfEnergy,
    g0: &mut GreenSet,
    sigma: &mut GreenSet,
    diagnostics: Diagnostics,
    log: &mut dyn FnMut(&LogEvent),
) -> Result<(), DriverError> {
    let mut relay = |event: &LogEvent| log(event);
    solve_with_sigma_diagnostics(approx, ctx, g0, sigma, diagnostics, &mut relay)
}

/// Runs the effective configuration `config`: the model table, the grid
/// and the solver settings, the approximation of the `approximation`
/// key, the observables and the output files of `[output]`. `log`
/// receives the events of the driver (`driver::LogEvent`). The output
/// directory receives `summary.txt` before the solve; a failed solve
/// leaves `failure.txt` and the Green's blocks of `blocks` there and
/// returns the error.
pub fn execute(config: &Config, log: &mut dyn FnMut(&LogEvent)) -> Result<RunReport, RunError> {
    execute_with(config, log, Diagnostics::default())
}

/// Runs the effective configuration `config` as `execute`, with the
/// diagnostics `diagnostics`: the timing and the iteration counts of the
/// stages in the report, and the equation residual of every tenth
/// propagation step and of the last one among the events of `log`.
pub fn execute_with(
    config: &Config,
    log: &mut dyn FnMut(&LogEvent),
    diagnostics: Diagnostics,
) -> Result<RunReport, RunError> {
    execute_with_budget(config, log, diagnostics, None)
}

/// Runs the effective configuration `config` as `execute_with`, with the
/// memory lines of `summary.txt` at the budget `budget` of the precheck
/// (in bytes; `None` prints no line `memory.budget`), as the binary does
/// with `--memory-budget` or the memory available on the machine.
pub fn execute_with_budget(
    config: &Config,
    log: &mut dyn FnMut(&LogEvent),
    diagnostics: Diagnostics,
    budget: Option<f64>,
) -> Result<RunReport, RunError> {
    match config.model {
        Model::Cluster => cluster::run(config, false, budget, diagnostics, log),
        Model::Kanamori => cluster::run(config, true, budget, diagnostics, log),
        Model::Lattice => lattice::run(config, budget, diagnostics, log),
        Model::Holstein => holstein::run(config, false, budget, diagnostics, log),
        Model::HubbardHolstein => holstein::run(config, true, budget, diagnostics, log),
    }
}
