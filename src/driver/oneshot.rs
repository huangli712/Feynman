//
// Project : QuYuan (曲院)
// File    : src/driver/oneshot.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the one-shot evaluation of any SelfEnergy
//

//! The one-shot driver (`docs/theory/oneshot.md`): the self-energy is
//! evaluated once on a base point and the Dyson equation is solved once
//! for every component of the output `G`, without the feedback of the
//! loops of `solve.rs`. The base point, denoted `G0` below, is the free
//! propagator of `h (t)` (`solve_one_shot`) or a solution handed to
//! [`evaluate_one_shot`] (`solver.base`); the approximation reads `G0`
//! only: the base point, the output `G` and the two-time self-energy
//! `Sigma` are separate sets.
//!
//! *Remarks* : *Stages*
//!
//! 1. The base point `G0`: the free propagator is the three stages of the
//!    driver with a zero self-energy, one call of the library solver per
//!    component (`solve_free`); a named base point is the self-consistent
//!    solution of another approximation, solved by the run layer with the
//!    loops of `solve.rs` and given to `evaluate_one_shot` complete on the
//!    grid.
//! 2. The Matsubara component: `Sigma^M [G0^M]` and one `dyson_mat`.
//! 3. The start-up block `0..=k`: `Sigma [G0]` on the block and one
//!    `dyson_start`.
//! 4. The steps `k+1..=nt`: `Sigma [G0]` at the step and one
//!    `dyson_timestep_ws`; `G0` is complete, so the step is known.
//!
//! The instantaneous part is added to a copy of `h` as in the
//! self-consistent driver, `h_eff (t) = h (t) + Sigma^{HF} [ G0 (t) ]`:
//! evaluated at every step from the frozen `G0`, without feedback. No
//! residual is checked (the equation of the output is linear in `G` once
//! `Sigma [G0]` is fixed). The log reports the solves of the output,
//! one `Iteration` event per component and the `Predictor` events, all
//! without an error; the solves of the free propagator are not reported.

use kadanoffbaym::complex::Complex;
use kadanoffbaym::dyson::DysonWorkspace;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::dyson::{dyson_mat, dyson_start, dyson_timestep_ws};
use kadanoffbaym::equilibrium::from_mat_k;
use kadanoffbaym::math::extrapolate_timestep;

use crate::driver::{Diagnostics, DriverError, LogEvent, Phase, Rows, SolverContext, Stage};
use crate::greens::{GreenSet, HamiltonianSet};
use crate::sigma::SelfEnergy;

use crate::driver::{KB_MATSUBARA, MATSUBARA_CG_TOL, RESIDUAL_STEP};

use crate::driver::solve::{copy_hamiltonian_at, equation_event, inner, iteration};
use crate::driver::{equation_residual, for_chunks, for_chunks_with, library_step, n_chunks};

/// The library step up to which `from_mat_k` initializes the start-up
/// block: it needs `nt` larger than its argument.
fn start_size(nt: i64, k: i64) -> i64 {
    if nt > k { k } else { k - 1 }
}

/// Solves the free propagator of `h (t)` on the grid of `ctx` in `g`:
/// the three stages of the driver with a zero self-energy, one call of
/// the library solver per component (the base point `G0` of the one-shot
/// mode, `docs/theory/oneshot.md`, section 1).
pub fn solve_free(ctx: &SolverContext, g: &mut GreenSet) {
    let s = ctx.solver;
    let k = s.order;
    let (nt, beta, mu, hstep) = (ctx.contour.nt, ctx.contour.beta, ctx.mu, ctx.hstep());
    let (layout, nk) = (g.layout(), g.n_points());
    let sigma = GreenSet::zeros(ctx.contour, layout, nk);
    let method = ctx.method();
    let threads = s.threads;
    let (hs, ss) = (ctx.h.as_slice(), sigma.as_slice());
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
    let initialized = start_size(nt, k);
    for_chunks(threads, g.as_mut_slice(), |_, chunk| {
        for gb in chunk {
            from_mat_k(gb, initialized);
        }
    });
    for_chunks(threads, g.as_mut_slice(), |start, chunk| {
        for (i, gb) in chunk.iter_mut().enumerate() {
            dyson_start(gb, mu, &hs[start + i], &ss[start + i], beta, hstep, k);
        }
    });
    let first = &g.as_slice()[0];
    // one workspace per chunk of blocks (V23b of the v5 plan)
    let mut workspaces: Vec<DysonWorkspace> = (0..n_chunks(threads, g.as_slice().len()))
        .map(|_| DysonWorkspace::new(k, first.size1, first.ntau))
        .collect();
    for tstp in (k + 1)..=nt {
        for_chunks(threads, g.as_mut_slice(), |_, chunk| {
            for gb in chunk {
                extrapolate_timestep(tstp - 1, gb, ctx.integ);
            }
        });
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
    }
}

/// Runs the one-shot mode for `approx` on the grid of `ctx`
/// (`docs/theory/oneshot.md`): the free propagator `G0` is solved in
/// `g0`, the self-energy is evaluated once on `G0` per component into
/// `sigma` (zero-initialized with the layout of `g`) and the output `G`
/// is solved in `g`; every solve of the output is reported through `log`.
/// The input `g0`, the output `g` and `sigma` are three separate sets.
pub fn solve_one_shot(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g0: &mut GreenSet,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    solve_one_shot_diagnostics(approx, ctx, g0, g, sigma, Diagnostics::default(), log)
}

/// Runs the one-shot mode for `approx` on the grid of `ctx`, as
/// `solve_one_shot`; under the diagnostics `diagnostics` the equation
/// residual of every tenth propagation step and of the last one is
/// reported through `log` as well. The base point is the free propagator,
/// solved into `g0` by [`solve_free`] first.
pub fn solve_one_shot_diagnostics(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    g0: &mut GreenSet,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    diagnostics: Diagnostics,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    solve_free(ctx, g0);
    evaluate_one_shot_diagnostics(approx, ctx, g0, g, sigma, diagnostics, log)
}

/// Evaluates `approx` once on the base point `base` and solves the output
/// `G` in `g`, as `solve_one_shot` does on the free propagator
/// (`docs/theory/oneshot.md`, section 1): the base point is given, the
/// free propagator or the solution of another approximation, complete on
/// the grid of `ctx`. The approximation reads `base` only; `base`, `g`
/// and `sigma` are three separate sets; every solve of the output is
/// reported through `log`.
pub fn evaluate_one_shot(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    base: &GreenSet,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    evaluate_one_shot_diagnostics(approx, ctx, base, g, sigma, Diagnostics::default(), log)
}

/// Evaluates `approx` once on the base point `base`, as
/// `evaluate_one_shot`; under the diagnostics `diagnostics` the equation
/// residual of every tenth propagation step and of the last one is
/// reported through `log` as well.
pub fn evaluate_one_shot_diagnostics(
    approx: &mut dyn SelfEnergy,
    ctx: &SolverContext,
    base: &GreenSet,
    g: &mut GreenSet,
    sigma: &mut GreenSet,
    diagnostics: Diagnostics,
    log: &mut impl FnMut(&LogEvent),
) -> Result<(), DriverError> {
    let g0 = base;
    let s = ctx.solver;
    let k = s.order;
    let (nt, beta, mu, hstep) = (ctx.contour.nt, ctx.contour.beta, ctx.mu, ctx.hstep());
    let (layout, n_blocks) = (g.layout(), g.as_slice().len());
    let mut h_eff = HamiltonianSet::new(ctx.contour, layout, n_blocks, Complex::ZERO);
    let method = ctx.method();
    let threads = s.threads;

    // --- 1. the Matsubara component: Sigma^M[G0^M] and one solve ---
    copy_hamiltonian_at(&mut h_eff, ctx.h, MATSUBARA..=MATSUBARA);
    approx
        .matsubara(ctx, g0, sigma, &mut h_eff)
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
    log(&iteration(
        Stage::Matsubara,
        KB_MATSUBARA,
        -1,
        0.0,
        0,
        f64::NAN,
    ));
    approx.reset();

    // --- 2. the start-up block: Sigma[G0] on 0..=k and one solve ---
    let kb_start = k + 1;
    let initialized = start_size(nt, k);
    for_chunks(threads, g.as_mut_slice(), |_, chunk| {
        for gb in chunk {
            from_mat_k(gb, initialized);
        }
    });
    copy_hamiltonian_at(&mut h_eff, ctx.h, 0..=k);
    approx
        .start(ctx, g0, sigma, &mut h_eff)
        .map_err(inner(Stage::Start, kb_start))?;
    let (ss, hs) = (sigma.as_slice(), h_eff.as_slice());
    for_chunks(threads, g.as_mut_slice(), |start, chunk| {
        for (i, gb) in chunk.iter_mut().enumerate() {
            dyson_start(gb, mu, &hs[start + i], &ss[start + i], beta, hstep, k);
        }
    });
    log(&iteration(
        Stage::Start,
        kb_start,
        k,
        ctx.contour.time(k),
        0,
        f64::NAN,
    ));

    // --- 3. the steps: Sigma[G0] at the step and one solve ---
    let first = &g.as_slice()[0];
    // one workspace per chunk of blocks (V23b of the v5 plan)
    let mut workspaces: Vec<DysonWorkspace> = (0..n_chunks(threads, n_blocks))
        .map(|_| DysonWorkspace::new(k, first.size1, first.ntau))
        .collect();
    for kb in (k + 2)..=(nt + 1) {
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
        copy_hamiltonian_at(&mut h_eff, ctx.h, tstp..=tstp);
        approx
            .step(ctx, tstp, g0, sigma, &mut h_eff)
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
        log(&iteration(Stage::Propagate, kb, tstp, t, 0, f64::NAN));
        // the equation residual of the step, every tenth step and the
        // last one, under the diagnostics
        if diagnostics.on && (tstp % RESIDUAL_STEP == 0 || tstp == nt) {
            log(&equation_event(
                kb,
                tstp,
                t,
                equation_residual(ctx, Rows::Step(tstp), g, sigma, &h_eff),
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::Contour;
    use kadanoffbaym::weights::Integrator;

    use crate::config::{MatsubaraSolver, Solver};
    use crate::greens::{HamiltonianSet, KPointIdx, SpinLayout};
    use crate::model::{Cluster, Coupling};
    use crate::sigma::SecondBorn;

    use crate::driver::solve_with_sigma;

    use crate::driver::{evaluate_one_shot, solve_free};

    /// The Hubbard atom (`h = 0`, `mu = 0`, one orbital) on a grid of
    /// `nt` steps of `0.2`, the solver order 2, `ntau = 8`: the context
    /// and the sets of the one-shot driver.
    struct Atom {
        contour: Contour,

        integ: Integrator,

        h: HamiltonianSet,

        solver: Solver,
    }

    impl Atom {
        fn new(nt: i64) -> Atom {
            let contour = Contour::new(nt, 8, 4, 4, 0.2, 5.0);
            let layout = SpinLayout::Dense { n_orb: 1 };
            let h = HamiltonianSet::new(&contour, layout, 1, Complex::ZERO);
            let solver = Solver {
                nt,
                ntau: 8,
                tmax: nt as f64 * 0.2,
                beta: 5.0,
                order: 2,
                threads: 1,
                method: MatsubaraSolver::Fixpoint,
                mats_tol: 1e-13,
                mats_max_iter: 200,
                mix: 1.0,
                anderson: 5,
                mode: Solver::DEFAULT_MODE,
                base: Solver::DEFAULT_BASE.to_string(),
                start_tol: 1e-13,
                start_max_iter: 200,
                step_tol: 1e-13,
                step_max_iter: 200,
                step_mix: 1.0,
                residual_tol: 1e-10,
                residual_stride: 1,
                step_anderson: 0,
            };
            Atom {
                contour,
                integ: Integrator::new(2),
                h,
                solver,
            }
        }

        /// The context.
        fn ctx(&self) -> SolverContext<'_> {
            SolverContext {
                contour: &self.contour,
                mu: 0.0,
                h: &self.h,
                integ: &self.integ,
                solver: &self.solver,
            }
        }

        /// The second Born approximation of the atom with the coupling
        /// `u`.
        fn born(&self, u: f64) -> SecondBorn {
            let cluster = Cluster::new(
                1,
                1,
                vec![Coupling::constant(0.0)],
                vec![],
                vec![Coupling::constant(u)],
                vec![],
                Coupling::constant(0.0),
            )
            .unwrap();
            SecondBorn::new(&cluster, self.solver.nt, 0.2)
        }

        /// Three zero sets: `G0`, `G` and `Sigma`.
        fn sets(&self) -> (GreenSet, GreenSet, GreenSet) {
            let layout = SpinLayout::Dense { n_orb: 1 };
            let new = || GreenSet::zeros(&self.contour, layout, 1);
            (new(), new(), new())
        }
    }

    /// The largest element distance of two sets over the four components
    /// and every step.
    fn max_distance(a: &GreenSet, b: &GreenSet) -> f64 {
        a.iter()
            .zip(b.iter())
            .map(|(x, y)| {
                (MATSUBARA..=x.nt as i64)
                    .map(|t| x.distance_at(y, t))
                    .fold(x.distance_mat(y), f64::max)
            })
            .fold(0.0, f64::max)
    }

    /// Case O1: the bare Hubbard atom, one-shot 2B: `Sigma^M = - U^2 / 8`
    /// on the Matsubara axis, `Sigma^< = i U^2 / 8` and
    /// `Sigma^R = - i U^2 / 4` for `t >= t'` (the diagonal included) on
    /// every element (`docs/theory/oneshot.md`, section 4).
    #[test]
    fn o1_bare_atom_is_the_textbook_value() {
        let u = 1.0;
        let atom = Atom::new(6);
        let (mut g0, mut g, mut sigma) = atom.sets();
        let mut born = atom.born(u);
        solve_one_shot(
            &mut born,
            &atom.ctx(),
            &mut g0,
            &mut g,
            &mut sigma,
            &mut |_| {},
        )
        .unwrap();
        let sb = sigma.get(KPointIdx(0), 0);
        let (m, l, r) = (
            Complex::new(-u * u / 8.0, 0.0),
            Complex::new(0.0, u * u / 8.0),
            Complex::new(0.0, -u * u / 4.0),
        );
        let (mut dm, mut dl, mut dr) = (0.0f64, 0.0f64, 0.0f64);
        for a in 0..2 {
            let p = 2 * a + a;
            for t in 0..=sb.ntau {
                dm = dm.max((sb.mat.block(t)[p] - m).abs());
            }
            let nt = sb.nt as i64;
            for t in 0..=nt {
                for s in 0..=t {
                    dl = dl.max((sb.less.block(sb.less.idx(s, t))[p] - l).abs());
                    dr = dr.max((sb.ret.block(sb.ret.idx(t, s))[p] - r).abs());
                }
            }
        }
        eprintln!("O1: Matsubara {dm:.3e}, lesser {dl:.3e}, retarded {dr:.3e}");
        assert!(dm <= 1e-12, "Matsubara {dm:.3e}");
        assert!(dl <= 1e-12, "lesser {dl:.3e}");
        assert!(dr <= 1e-12, "retarded {dr:.3e}");
    }

    /// Case O2: the log has one solve per component and no residual;
    /// `G0` equals the self-consistent solve of a zero self-energy.
    #[test]
    fn o2_one_solve_per_component() {
        let atom = Atom::new(6);
        let (mut g0, mut g, mut sigma) = atom.sets();
        let mut born = atom.born(1.0);
        let mut events = Vec::new();
        solve_one_shot(
            &mut born,
            &atom.ctx(),
            &mut g0,
            &mut g,
            &mut sigma,
            &mut |e: &LogEvent| events.push(*e),
        )
        .unwrap();
        let count = |stage: Stage| {
            events
                .iter()
                .filter(|e| e.stage == stage && e.phase == Phase::Iteration)
                .count()
        };
        assert_eq!(count(Stage::Matsubara), 1);
        assert_eq!(count(Stage::Start), 1);
        assert_eq!(count(Stage::Propagate), 4);
        assert!(events.iter().all(|e| e.phase != Phase::Residual));
        let (mut g0b, _gb, mut sigma_b) = atom.sets();
        let mut free = atom.born(0.0);
        solve_with_sigma(&mut free, &atom.ctx(), &mut g0b, &mut sigma_b, &mut |_| {}).unwrap();
        let d = max_distance(&g0, &g0b);
        eprintln!("O2: |G0 - G(U = 0)| {d:.3e}");
        assert!(d <= 1e-14, "{d:.3e}");
    }

    /// Case O3: every coupling zero leaves the output equal to `G0`.
    #[test]
    fn o3_zero_coupling_is_the_free_solution() {
        let atom = Atom::new(6);
        let (mut g0, mut g, mut sigma) = atom.sets();
        let mut born = atom.born(0.0);
        solve_one_shot(
            &mut born,
            &atom.ctx(),
            &mut g0,
            &mut g,
            &mut sigma,
            &mut |_| {},
        )
        .unwrap();
        let d = max_distance(&g, &g0);
        eprintln!("O3: |G - G0| {d:.3e}");
        assert!(d <= 1e-14, "{d:.3e}");
    }

    /// Case O4 (V7 of the v4 plan): the evaluation on the free propagator
    /// handed to `evaluate_one_shot` is the one-shot solve of
    /// `solve_one_shot`, bit for bit, with the same log.
    #[test]
    fn o4_given_free_base_is_the_one_shot_solve() {
        let atom = Atom::new(6);
        let (mut g0, mut g, mut sigma) = atom.sets();
        let mut born = atom.born(1.0);
        let mut events = Vec::new();
        solve_one_shot(
            &mut born,
            &atom.ctx(),
            &mut g0,
            &mut g,
            &mut sigma,
            &mut |e: &LogEvent| events.push(*e),
        )
        .unwrap();
        let (mut g0b, mut gb, mut sigma_b) = atom.sets();
        let mut born = atom.born(1.0);
        solve_free(&atom.ctx(), &mut g0b);
        let mut given = Vec::new();
        evaluate_one_shot(
            &mut born,
            &atom.ctx(),
            &g0b,
            &mut gb,
            &mut sigma_b,
            &mut |e: &LogEvent| given.push(*e),
        )
        .unwrap();
        let (d0, dg, ds) = (
            max_distance(&g0b, &g0),
            max_distance(&gb, &g),
            max_distance(&sigma_b, &sigma),
        );
        eprintln!("O4: |G0' - G0| {d0:.3e}, |G' - G| {dg:.3e}, |Sigma' - Sigma| {ds:.3e}");
        assert_eq!((d0, dg, ds), (0.0, 0.0, 0.0));
        // the logs agree in order, NaN (no error) being the same in both
        let key = |e: &LogEvent| {
            (
                e.stage,
                e.phase,
                e.kb_step,
                e.step,
                e.t,
                e.iter,
                if e.err.is_nan() { 0.0 } else { e.err },
            )
        };
        let expected: Vec<_> = events.iter().map(key).collect();
        let found: Vec<_> = given.iter().map(key).collect();
        assert_eq!(found, expected);
    }
}
