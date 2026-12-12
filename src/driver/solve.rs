//
// Project : QuYuan (曲院)
// File    : src/driver/solve.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the three self-consistent stages for any SelfEnergy
//

//! The driver loop: the Matsubara loop, the start-up block and the
//! propagation, each closed by the nonlinear residual of the accepted
//! iterate. The library solvers run block by block on the chunks of
//! `threading.rs`: the blocks of a `BlockSet` are cut into contiguous
//! chunks, one per thread, every thread with its own workspace.

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::dyson::DysonWorkspace;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::dyson::{dyson_mat, dyson_start, dyson_timestep_ws};
use kadanoffbaym::equilibrium::from_mat_k;
use kadanoffbaym::math::extrapolate_timestep;

use crate::driver::anderson::Anderson;
use crate::driver::{Diagnostics, DriverError, LogEvent, Phase, Rows, SolverContext, Stage};
use crate::greens::{GreenSet, HamiltonianSet};
use crate::sigma::{SelfEnergy, SolveError};

use crate::driver::KB_MATSUBARA;

use crate::driver::{
    RESIDUAL_STEP, equation_residual, for_chunks, for_chunks_with, library_step, n_chunks,
};

/// Tolerance of the conjugate-gradient Matsubara solver of the library
/// (the fixpoint and Fourier methods take no tolerance).
pub const MATSUBARA_CG_TOL: f64 = 1e-12;

/// The error of an inner solve at the stage and the KB step.
pub(super) fn inner(stage: Stage, kb: i64) -> impl Fn(SolveError) -> DriverError {
    move |err| DriverError::Inner(stage, kb, err)
}

/// Largest distance of the step `tstp` over all blocks.
fn distance_at(a: &GreenSet, b: &GreenSet, tstp: i64) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| x.distance_at(y, tstp))
        .fold(0.0, f64::max)
}

/// Largest distance of the steps `0..=n` over all blocks.
fn distance_up_to(a: &GreenSet, b: &GreenSet, n: i64) -> f64 {
    (0..=n).map(|t| distance_at(a, b, t)).fold(0.0, f64::max)
}

/// `g[tstp] = alpha * g[tstp] + (1 - alpha) old[tstp]`: the solved
/// iterate `g` is mixed with the previous one; `alpha = 1` leaves it
/// unchanged. On exit `old[tstp]` holds `old - g` before the mixing.
fn mix(g: &mut GreenSet, old: &mut GreenSet, tstp: i64, alpha: f64) {
    if alpha < 1.0 {
        let minus = Complex::new(-1.0, 0.0);
        let w = Complex::new(1.0 - alpha, 0.0);
        for (gb, ob) in g.iter_mut().zip(old.iter_mut()) {
            ob.incr_scaled_at(tstp, gb, minus);
            gb.incr_scaled_at(tstp, ob, w);
        }
    }
}

/// `dst[tstp] = src[tstp]` for every block.
fn copy_at(dst: &mut GreenSet, src: &GreenSet, tstp: i64) {
    for (d, s) in dst.iter_mut().zip(src.iter()) {
        d.memcpy_from_at(tstp, s);
    }
}

/// The Matsubara component of `g` as a flat vector, block after block
/// and point after point.
fn matsubara_vector(g: &GreenSet) -> Vec<Complex> {
    let mut v = Vec::new();
    for gb in g.iter() {
        for r in 0..=gb.ntau {
            v.extend_from_slice(gb.mat.block(r));
        }
    }
    v
}

/// Writes the flat vector `v` into the Matsubara component of `g`.
fn set_matsubara_vector(g: &mut GreenSet, v: &[Complex]) {
    let mut i = 0;
    for gb in g.iter_mut() {
        for r in 0..=gb.ntau {
            let n = gb.size1 * gb.size2;
            gb.mat.block_mut(r).copy_from_slice(&v[i..i + n]);
            i += n;
        }
    }
}

/// The step `tstp` of `g` as a flat vector, block after block: the
/// retarded row, the left-mixing row and the lesser column of the step,
/// the parts a time step writes (`step_anderson`).
fn step_vector(g: &GreenSet, tstp: i64) -> Vec<Complex> {
    let mut v = Vec::new();
    for gb in g.iter() {
        for j in 0..=tstp {
            v.extend_from_slice(gb.ret_raw_block(tstp, j));
        }
        let ntau = gb.ntau as i64;
        for m in 0..=ntau {
            v.extend_from_slice(gb.lmix_raw_block(tstp, m));
        }
        for i in 0..=tstp {
            v.extend_from_slice(gb.less_raw_block(i, tstp));
        }
    }
    v
}

/// Writes the flat vector `v` into the step `tstp` of `g`, as
/// [`step_vector`] reads it.
fn set_step_vector(g: &mut GreenSet, v: &[Complex], tstp: i64) {
    let mut i = 0;
    for gb in g.iter_mut() {
        let d = gb.size1 * gb.size2;
        for j in 0..=tstp {
            gb.ret_raw_block_mut(tstp, j).copy_from_slice(&v[i..i + d]);
            i += d;
        }
        let ntau = gb.ntau as i64;
        for m in 0..=ntau {
            gb.lmix_raw_block_mut(tstp, m).copy_from_slice(&v[i..i + d]);
            i += d;
        }
        for t in 0..=tstp {
            gb.less_raw_block_mut(t, tstp).copy_from_slice(&v[i..i + d]);
            i += d;
        }
    }
}

/// `h_eff[t] = h[t]` at the steps `tstps` for every block: the
/// approximation adds its term to the blocks a call is about to write
/// and keeps the terms it wrote at the other steps.
pub(super) fn copy_hamiltonian_at(
    h_eff: &mut HamiltonianSet,
    h: &HamiltonianSet,
    tstps: RangeInclusive<i64>,
) {
    for (dst, src) in h_eff.iter_mut().zip(h.iter()) {
        for t in tstps.clone() {
            dst.block_mut(t).copy_from_slice(src.block(t));
        }
    }
}

/// The event of one iteration.
pub(super) fn iteration(stage: Stage, kb: i64, tstp: i64, t: f64, iter: i64, err: f64) -> LogEvent {
    LogEvent {
        stage,
        phase: Phase::Iteration,
        kb_step: kb,
        step: tstp,
        t,
        iter,
        err,
    }
}

/// The event of a residual check.
fn residual_event(stage: Stage, kb: i64, tstp: i64, t: f64, err: f64) -> LogEvent {
    LogEvent {
        stage,
        phase: Phase::Residual,
        kb_step: kb,
        step: tstp,
        t,
        iter: -1,
        err,
    }
}

/// The event of the equation residual of the diagnostics.
pub(super) fn equation_event(kb: i64, tstp: i64, t: f64, err: f64) -> LogEvent {
    LogEvent {
        stage: Stage::Propagate,
        phase: Phase::EquationResidual,
        kb_step: kb,
        step: tstp,
        t,
        iter: -1,
        err,
    }
}

/// Runs the three stages for `approx` on the grid of `ctx`, in place on
/// `g`; every iteration and every residual is reported through `log`.
pub fn solve(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g: &mut GreenSet,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    let mut sigma = GreenSet::zeros(ctx.contour, g.layout(), g.n_points());
    solve_with_sigma(approx, ctx, g, &mut sigma, log)
}

/// Runs the three stages for `approx` on the grid of `ctx`, in place on
/// `g`, and keeps the two-time self-energy of the last evaluation in
/// `sigma` (zero-initialized with the layout of `g`), for the observables
/// that need it; every iteration and every residual is reported through
/// `log`.
pub fn solve_with_sigma(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    solve_with_sigma_diagnostics(approx, ctx, g, sigma, Diagnostics::default(), log)
}

/// Runs the three stages for `approx` on the grid of `ctx`, in place on
/// `g`, and keeps the two-time self-energy of the last evaluation in
/// `sigma` (zero-initialized with the layout of `g`), for the observables
/// that need it; every iteration and every residual is reported through
/// `log`, and under the diagnostics `diagnostics` also the equation
/// residual of every tenth propagation step and of the last one.
pub fn solve_with_sigma_diagnostics(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    diagnostics: Diagnostics,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    let (layout, nk) = (g.layout(), g.n_points());
    let mut h_eff = HamiltonianSet::new(ctx.contour, layout, nk, Complex::ZERO);
    matsubara_stage(approx, ctx, g, sigma, &mut h_eff, log)?;
    real_time_stage(
        approx,
        ctx,
        g,
        sigma,
        &mut h_eff,
        diagnostics,
        ctx.contour.nt,
        log,
    )
}

/// Stage 1, the Matsubara loop: the linear mixing, accelerated by the
/// memory of the solver, closed by the nonlinear residual of the accepted
/// iterate. On exit `sigma` holds the Matsubara self-energy of the
/// accepted iterate, the Matsubara slot of `h_eff` the one-particle
/// Hamiltonian with the term the approximation adds there, and the
/// approximation is reset: the state [`real_time_stage`] starts from.
pub fn matsubara_stage(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    h_eff: &mut HamiltonianSet,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    let s = ctx.solver;
    let k = s.order;
    let (beta, mu) = (ctx.contour.beta, ctx.mu);
    // the buffer of the previous iterate doubles as the copy of the
    // residual checks once the stage has converged
    let mut g_old = sigma.clone();
    let method = ctx.method();
    let threads = s.threads;
    let mut err = f64::NAN;
    let mut converged;

    // the linear mixing, accelerated
    let mut accelerator = Anderson::new(s.anderson.max(0) as usize);
    converged = false;
    for iter in 0..s.mats_max_iter {
        copy_hamiltonian_at(h_eff, ctx.h, MATSUBARA..=MATSUBARA);
        approx
            .matsubara(ctx, g, sigma, h_eff)
            .map_err(inner(Stage::Matsubara, KB_MATSUBARA))?;
        let (ss, hs) = (sigma.as_slice(), h_eff.as_slice());
        for_chunks(threads, g.as_mut_slice(), |start, chunk| {
            for (i, gb) in chunk.iter_mut().enumerate() {
                dyson_mat(
                    gb,
                    &ss[start + i],
                    mu,
                    &hs[start + i],
                    beta,
                    k,
                    method,
                    true,
                    None,
                    MATSUBARA_CG_TOL,
                );
            }
        });
        err = distance_at(g, &g_old, MATSUBARA);
        log(&iteration(
            Stage::Matsubara,
            KB_MATSUBARA,
            -1,
            0.0,
            iter,
            err,
        ));
        if err < s.mats_tol {
            converged = true;
            break;
        }
        if s.anderson > 0 {
            // the residual of the input iterate and the accelerated step
            let x = matsubara_vector(&g_old);
            let f: Vec<Complex> = matsubara_vector(g)
                .iter()
                .zip(&x)
                .map(|(a, b)| *a - *b)
                .collect();
            set_matsubara_vector(g, &accelerator.next(&x, &f, s.mix));
            copy_at(&mut g_old, g, MATSUBARA);
        } else {
            mix(g, &mut g_old, MATSUBARA, s.mix);
            copy_at(&mut g_old, g, MATSUBARA);
        }
    }
    if !converged {
        return Err(DriverError::NotConverged {
            stage: Stage::Matsubara,
            kb_step: KB_MATSUBARA,
            iterations: s.mats_max_iter,
            err,
        });
    }
    // the nonlinear residual of the accepted iterate
    copy_hamiltonian_at(h_eff, ctx.h, MATSUBARA..=MATSUBARA);
    approx
        .matsubara(ctx, g, sigma, h_eff)
        .map_err(inner(Stage::Matsubara, KB_MATSUBARA))?;
    let (gs, ss, hs) = (g.as_slice(), sigma.as_slice(), h_eff.as_slice());
    for_chunks(threads, g_old.as_mut_slice(), |start, chunk| {
        for (i, rb) in chunk.iter_mut().enumerate() {
            rb.memcpy_from_at(MATSUBARA, &gs[start + i]);
            dyson_mat(
                rb,
                &ss[start + i],
                mu,
                &hs[start + i],
                beta,
                k,
                method,
                true,
                None,
                MATSUBARA_CG_TOL,
            );
        }
    });
    let residual = distance_at(&g_old, g, MATSUBARA);
    log(&residual_event(
        Stage::Matsubara,
        KB_MATSUBARA,
        -1,
        0.0,
        residual,
    ));
    if residual > s.residual_tol {
        return Err(DriverError::Residual {
            stage: Stage::Matsubara,
            kb_step: KB_MATSUBARA,
            residual,
            tol: s.residual_tol,
        });
    }
    approx.reset();
    Ok(())
}

/// Stages 2 and 3, the real-time stages: the start-up block, initialized
/// from the Matsubara component of `g`, and the propagation, up to the
/// library step `t_end` (`ctx.contour.nt` for the whole grid). Every
/// iteration and every residual is reported through `log`, and under the
/// diagnostics also the equation residual of every tenth propagation
/// step and of the last one. The stages start from the state
/// [`matsubara_stage`] leaves, or from [`prime_matsubara`].
#[allow(clippy::too_many_arguments)]
pub fn real_time_stage(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    h_eff: &mut HamiltonianSet,
    diagnostics: Diagnostics,
    t_end: i64,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    let s = ctx.solver;
    let k = s.order;
    let (beta, mu, hstep) = (ctx.contour.beta, ctx.mu, ctx.hstep());
    let n_blocks = g.as_slice().len();
    let threads = s.threads;
    let mut err = f64::NAN;
    let mut residual;
    let mut converged;
    // the buffer of the previous iterate doubles as the copy of the
    // residual checks once a stage has converged
    let mut g_old = sigma.clone();

    // --- 2. the start-up block: initialized from the Matsubara result ---
    let kb_start = k + 1;
    // from_mat_k needs nt larger than its argument
    let initialized = if ctx.contour.nt > k { k } else { k - 1 };
    for_chunks(threads, g.as_mut_slice(), |_, chunk| {
        for gb in chunk {
            from_mat_k(gb, initialized);
        }
    });
    converged = false;
    for iter in 0..s.start_max_iter {
        for n in 0..=k {
            copy_at(&mut g_old, g, n);
        }
        copy_hamiltonian_at(h_eff, ctx.h, 0..=k);
        approx
            .start(ctx, g, sigma, h_eff)
            .map_err(inner(Stage::Start, kb_start))?;
        let (ss, hs) = (sigma.as_slice(), h_eff.as_slice());
        for_chunks(threads, g.as_mut_slice(), |start, chunk| {
            for (i, gb) in chunk.iter_mut().enumerate() {
                dyson_start(gb, mu, &hs[start + i], &ss[start + i], beta, hstep, k);
            }
        });
        err = distance_up_to(g, &g_old, k);
        log(&iteration(
            Stage::Start,
            kb_start,
            k,
            ctx.contour.time(k),
            iter,
            err,
        ));
        if err < s.start_tol {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err(DriverError::NotConverged {
            stage: Stage::Start,
            kb_step: kb_start,
            iterations: s.start_max_iter,
            err,
        });
    }
    copy_hamiltonian_at(h_eff, ctx.h, 0..=k);
    approx
        .start(ctx, g, sigma, h_eff)
        .map_err(inner(Stage::Start, kb_start))?;
    let (gs, ss, hs) = (g.as_slice(), sigma.as_slice(), h_eff.as_slice());
    for_chunks(threads, g_old.as_mut_slice(), |start, chunk| {
        for (i, rb) in chunk.iter_mut().enumerate() {
            rb.memcpy_from(&gs[start + i]);
            dyson_start(rb, mu, &hs[start + i], &ss[start + i], beta, hstep, k);
        }
    });
    residual = distance_up_to(&g_old, g, k);
    log(&residual_event(
        Stage::Start,
        kb_start,
        k,
        ctx.contour.time(k),
        residual,
    ));
    if residual > s.residual_tol {
        return Err(DriverError::Residual {
            stage: Stage::Start,
            kb_step: kb_start,
            residual,
            tol: s.residual_tol,
        });
    }

    // --- 3. the propagation: predictor and corrector ---
    let first = &g.as_slice()[0];
    // one workspace per chunk of blocks: the library keeps nothing of a
    // block in it, so the blocks of a chunk share it (V23b of the v5 plan)
    let mut workspaces: Vec<DysonWorkspace> = (0..n_chunks(threads, n_blocks))
        .map(|_| DysonWorkspace::new(k, first.size1, first.ntau))
        .collect();
    for kb in (k + 2)..=(t_end + 1) {
        let tstp = library_step(kb);
        let t = ctx.contour.time(tstp);
        for_chunks(threads, g.as_mut_slice(), |_, chunk| {
            for gb in chunk {
                extrapolate_timestep(tstp - 1, gb, ctx.integ);
            }
        });
        log(&LogEvent {
            stage: Stage::Propagate,
            phase: Phase::Predictor,
            kb_step: kb,
            step: tstp,
            t,
            iter: -1,
            err: f64::NAN,
        });
        // the acceleration of the corrector loop, with the history of
        // this step alone
        let mut step_accelerator = Anderson::new(s.step_anderson.max(0) as usize);
        converged = false;
        for iter in 0..s.step_max_iter {
            copy_at(&mut g_old, g, tstp);
            copy_hamiltonian_at(h_eff, ctx.h, tstp..=tstp);
            approx
                .step(ctx, tstp, g, sigma, h_eff)
                .map_err(inner(Stage::Propagate, kb))?;
            let (ss, hs) = (sigma.as_slice(), h_eff.as_slice());
            for_chunks_with(
                threads,
                g.as_mut_slice(),
                &mut workspaces,
                |start, chunk, ws| {
                    for (i, gb) in chunk.iter_mut().enumerate() {
                        dyson_timestep_ws(
                            tstp,
                            gb,
                            mu,
                            &hs[start + i],
                            &ss[start + i],
                            beta,
                            hstep,
                            ctx.integ,
                            ws,
                        );
                    }
                },
            );
            err = distance_at(g, &g_old, tstp);
            log(&iteration(Stage::Propagate, kb, tstp, t, iter, err));
            if err < s.step_tol {
                converged = true;
                break;
            }
            if s.step_anderson > 0 {
                // the residual of the input iterate and the accelerated
                // step, as in the Matsubara loop
                let x = step_vector(&g_old, tstp);
                let f: Vec<Complex> = step_vector(g, tstp)
                    .iter()
                    .zip(&x)
                    .map(|(a, b)| *a - *b)
                    .collect();
                set_step_vector(g, &step_accelerator.next(&x, &f, s.step_mix), tstp);
            } else {
                mix(g, &mut g_old, tstp, s.step_mix);
            }
        }
        if !converged {
            return Err(DriverError::NotConverged {
                stage: Stage::Propagate,
                kb_step: kb,
                iterations: s.step_max_iter,
                err,
            });
        }
        // the nonlinear residual of the accepted step: every
        // `residual_stride`-th step from the first propagation step; the
        // self-energy of the step is evaluated for the equation residual
        // of the diagnostics as well
        let checked = s.residual_stride > 0 && (tstp - (k + 1)) % s.residual_stride == 0;
        let probed = diagnostics.on && (tstp % RESIDUAL_STEP == 0 || tstp == t_end);
        if checked || probed {
            copy_hamiltonian_at(h_eff, ctx.h, tstp..=tstp);
            approx
                .step(ctx, tstp, g, sigma, h_eff)
                .map_err(inner(Stage::Propagate, kb))?;
        }
        if checked {
            let (gs, ss, hs) = (g.as_slice(), sigma.as_slice(), h_eff.as_slice());
            for_chunks_with(
                threads,
                g_old.as_mut_slice(),
                &mut workspaces,
                |start, chunk, ws| {
                    for (i, rb) in chunk.iter_mut().enumerate() {
                        rb.memcpy_from(&gs[start + i]);
                        dyson_timestep_ws(
                            tstp,
                            rb,
                            mu,
                            &hs[start + i],
                            &ss[start + i],
                            beta,
                            hstep,
                            ctx.integ,
                            ws,
                        );
                    }
                },
            );
            residual = distance_at(&g_old, g, tstp);
            log(&residual_event(Stage::Propagate, kb, tstp, t, residual));
            if residual > s.residual_tol {
                return Err(DriverError::Residual {
                    stage: Stage::Propagate,
                    kb_step: kb,
                    residual,
                    tol: s.residual_tol,
                });
            }
        }
        // the equation residual of the accepted step, every tenth step and
        // the last one, under the diagnostics
        if probed {
            log(&equation_event(
                kb,
                tstp,
                t,
                equation_residual(ctx, Rows::Step(tstp), g, sigma, h_eff),
            ));
        }
    }
    Ok(())
}

/// Primes a fresh approximation for the real-time stages started from a
/// solved Matsubara component: the state [`matsubara_stage`] leaves on
/// its accepted iterate, namely one evaluation of the Matsubara
/// self-energy of `g` into `sigma` and of the term the approximation
/// adds to the Matsubara slot of the one-particle Hamiltonian of `ctx`,
/// followed by the reset the driver performs after the stage. Returns
/// that Hamiltonian set, the `h_eff` the real-time stages take. The
/// real-time parts of `g` and `sigma` are those of a fresh set, as after
/// stage 1 (`docs/theory/optical.md`, section 12.2).
pub fn prime_matsubara(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
) -> Result<HamiltonianSet, DriverError> {
    let (layout, nk) = (g.layout(), g.n_points());
    let mut h_eff = HamiltonianSet::new(ctx.contour, layout, nk, Complex::ZERO);
    copy_hamiltonian_at(&mut h_eff, ctx.h, MATSUBARA..=MATSUBARA);
    approx
        .matsubara(ctx, g, sigma, &mut h_eff)
        .map_err(inner(Stage::Matsubara, KB_MATSUBARA))?;
    approx.reset();
    Ok(h_eff)
}
