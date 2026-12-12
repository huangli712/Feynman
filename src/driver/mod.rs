//
// Project : QuYuan (曲院)
// File    : src/driver/mod.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the self-consistent driver: the Matsubara loop, the start-up
//           block and the predictor-corrector propagation
//

//!
//! The self-consistent driver of any `SelfEnergy` implementation, in the
//! three stages of PLAN.md section 4.2, and the equation residuals of the
//! library solvers.
//!
//! *Remarks* : *Stages*
//!
//! 1. The Matsubara loop: `Sigma^M[G^M]` and `dyson_mat` alternate, with
//!    the Anderson acceleration on the base of the linear mixing `mix`
//!    (`anderson.rs`; `anderson = 0` keeps the linear mixing alone),
//!    until the change of `G^M` is below `mats_tol`.
//! 2. The start-up block, the KB steps `1..=k+1` (library steps
//!    `0..=k`): the block is initialized from the Matsubara result with
//!    `from_mat_k`, then `dyson_start` is iterated until the change of
//!    every step is below `start_tol`.
//! 3. The propagation, the KB steps `k+2..=nt+1` (library steps
//!    `k+1..=nt`): `extrapolate_timestep` predicts the row, the corrector
//!    recomputes `Sigma` and calls `dyson_timestep_ws` until the change
//!    of the row is below `step_tol`; the mixing of the row is optional.
//!
//! Every stage ends with the nonlinear residual of the accepted iterate:
//! `Sigma` is evaluated once more from the accepted `G`, the library
//! solver is applied to a copy, and the distance to the accepted `G` must
//! not exceed `residual_tol`. This is the discrete equation of the solver
//! itself, so it holds for every Matsubara method; a loop that does not
//! converge or a residual above the threshold is an error. The
//! instantaneous term is added by the approximation to a copy of `h`
//! (`h_eff`), which the driver refreshes before every call. `reset` is
//! called once, after the Matsubara stage is accepted.
//!
//! *Remarks* : *Step numbering*
//!
//! KB step `0` is the Matsubara axis, real-time KB steps are `1..=nt+1`,
//! and the library step is the KB step minus one. Log events carry both
//! numbers (`steps`).
//!
//! *Remarks* : *Workspaces*
//!
//! One `DysonWorkspace` per chunk of blocks serves the whole propagation
//! (V23b of the v5 plan); the library caches no input blocks in it, so it
//! needs no reset.
//!
//! *Remarks* : *Threads*
//!
//! The blocks of the sets are cut into contiguous chunks, one per thread
//! (`threading.rs`), for the library solvers of the driver and for the
//! k points of a momentum-space approximation; the number of threads is
//! `threads` of the solver settings. A single chunk, the real-space
//! cluster or `threads = 1`, runs inline. Every sum over blocks is taken
//! inside the chunk that owns the result, so the numbers do not depend on
//! the number of threads.
//!

mod anderson;
mod context;
mod diagnostics;
mod error;
mod event;
mod oneshot;
mod residual;
mod solve;
mod steps;
mod threading;

pub use context::SolverContext;
pub use diagnostics::{Diagnostics, RESIDUAL_STEP};
pub use error::DriverError;
pub use event::{LogEvent, Phase, Stage};
pub use residual::{DysonResidual, Rows, Vie2Failure, Vie2Residual};

pub use solve::MATSUBARA_CG_TOL;
pub use steps::KB_MATSUBARA;

pub use oneshot::{
    evaluate_one_shot, evaluate_one_shot_diagnostics, solve_free, solve_one_shot,
    solve_one_shot_diagnostics,
};
pub use residual::{
    dyson_residual, equation_residual, solve_vie2_mat, vie2_mat_residual, vie2_residual,
};
pub use solve::{
    matsubara_stage, prime_matsubara, real_time_stage, solve, solve_with_sigma,
    solve_with_sigma_diagnostics,
};
pub use steps::{kb_step, library_step};
pub use threading::{chunks, for_chunks, for_chunks_with, n_chunks, try_for_chunks_with};
