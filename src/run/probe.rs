//
// Project : QuYuan (曲院)
// File    : src/run/probe.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the probe solves of the conserving optical response
//

//! The probe solves of the conserving optical response
//! (`docs/theory/optical.md`, section 12): for every source step of every
//! observed axis the model is solved again under a step of the vector
//! potential along the axis, once per sign, from the Matsubara component
//! of the solved run up to the last observation; the current along the
//! axis enters the raw kernel of the source, and the table of the raw
//! kernels is the probed kernel the writer takes in place of the bubble.
//!
//! *Remarks* : *The grid*
//!
//! A probe solve runs on the grid of the run: the same step to the
//! rounding, the same start-up block and the same Matsubara component,
//! the propagation stopping after the last observation. Without the step
//! the probe is the real-time stages of the main solve, bit for bit when
//! the steps agree exactly.
//!
//! *Remarks* : *Memory*
//!
//! The probes run after the other outputs of the run, with its
//! self-energy and its approximation released: a probe holds one Green's
//! function, one self-energy and an approximation next to the solved
//! Green's function, one set of Green's functions more than the main
//! solve.

use kadanoffbaym::types::Contour;
use kadanoffbaym::weights::Integrator;

use crate::config::{ObservableKind, Observables, OpticalSpec, Response, Solver, WignerSpec};
use crate::driver::{Diagnostics, DriverError, SolverContext};
use crate::greens::{GreenSet, HamiltonianSet, SpinLayout};
use crate::model::{Cluster, Probe};
use crate::observables::ProbedKernel;
use crate::run::RunError;
use crate::run::approximation::{ClusterApproximation, LatticeApproximation};
use crate::run::grid::{ClusterGrid, LatticeGrid};
use crate::sigma::SelfEnergy;

use crate::driver::{prime_matsubara, real_time_stage};
use crate::model::potential_at;
use crate::observables::{
    cluster_current, cluster_diamagnetic, current_along, diamagnetic, onset_shift,
};

/// The conserving optical response of a run: the Wigner parameters of
/// the observable and its optical ones; `None` at the bubble level or
/// without the observable.
type Conserving<'a> = (&'a WignerSpec, &'a OpticalSpec);

/// The conserving optical response of `observables`.
pub(super) fn conserving(observables: &Observables) -> Option<Conserving<'_>> {
    let spec = observables
        .list
        .iter()
        .find(|spec| spec.kind == ObservableKind::OpticalConductivity)?;
    let optical = spec
        .optical
        .as_ref()
        .filter(|o| o.response == Response::Conserving)?;
    Some((spec.wigner.as_ref()?, optical))
}

/// The plan of the probe solves of one axis (`docs/theory/optical.md`,
/// section 12.2): the sources `first..=last`, `T - S..T` over the probe
/// steps `T` of the axis and their windows `S`, and the step `t_end` the
/// propagation stops after, the furthest observation.
struct ProbePlan {
    /// The Cartesian axis `x` of the current.
    axis: usize,

    /// The first source step: the smallest probe step without its window.
    first: i64,

    /// The last source step: the largest probe step.
    last: i64,

    /// The step the propagation stops after: the largest probe step with
    /// its window.
    t_end: i64,
}

impl ProbePlan {
    /// The plans of the conserving optical response of `observables`: one
    /// per axis, in the order of the axes; empty at the bubble level or
    /// without a probe step.
    fn of(observables: &Observables) -> Vec<ProbePlan> {
        let Some((w, o)) = conserving(observables) else {
            return Vec::new();
        };
        let (Some(&first), Some(&last)) = (w.t.iter().min(), w.t.iter().max()) else {
            return Vec::new();
        };
        let window = w.window as i64;
        o.axes
            .iter()
            .map(|&axis| ProbePlan {
                axis,
                first: first - window,
                last,
                t_end: last + window,
            })
            .collect()
    }
}

/// The failure of one probe solve: the driver, or an approximation that
/// is not defined for the grid.
enum Failure {
    /// A failure outside the driver.
    Run(RunError),

    /// The driver failed.
    Driver(DriverError),
}

impl From<RunError> for Failure {
    fn from(err: RunError) -> Failure {
        Failure::Run(err)
    }
}

/// The probed kernels of the conserving optical response of a lattice and
/// the number of their probe solves: one kernel per axis of the
/// observable. The stationary free reference with decoupled bands takes
/// the analytic kernel, the constant diamagnetic term, without a solve
/// (`docs/theory/optical.md`, section 12.1).
pub(super) fn lattice(
    observables: &Observables,
    grid: &LatticeGrid,
    solver: &Solver,
    g: &GreenSet,
    approximation: &str,
) -> Result<(Vec<ProbedKernel>, usize), RunError> {
    let Some((_, o)) = conserving(observables) else {
        return Ok((Vec::new(), 0));
    };
    let lattice = &grid.lattice;
    let (dt, order) = (grid.grid.hstep(), solver.order);
    let analytic = lattice.is_stationary_free() && lattice.has_decoupled_bands();
    let (mut kernels, mut solves) = (Vec::new(), 0);
    for plan in ProbePlan::of(observables) {
        let k_term = (0..=solver.nt)
            .map(|t| diamagnetic(t, lattice, g, &grid.a_field, dt, plan.axis))
            .collect();
        if analytic {
            kernels.push(ProbedKernel::constant(
                plan.axis, k_term, plan.first, plan.last,
            ));
            continue;
        }
        let (kernel, count) = kernels_of(
            &plan,
            o.eps,
            &grid.grid.integ,
            k_term,
            |source, amplitude, t_end| {
                let contour = probe_contour(solver, dt, t_end);
                let probe = Probe::step(plan.axis, source, amplitude, t_end);
                let a_field = lattice.vector_potential(order, t_end, dt);
                let layout = SpinLayout::Diagonal {
                    n_orb: lattice.n_site_orbitals(),
                };
                let h = HamiltonianSet::from_fn(&contour, layout, lattice.nk(), |c, k, spin| {
                    lattice.hamiltonian_in(k, spin, c, grid.mu, &a_field, Some(&probe))
                });
                let ctx = SolverContext {
                    contour: &contour,
                    mu: grid.mu,
                    h: &h,
                    integ: &grid.grid.integ,
                    solver,
                };
                let mut approx = LatticeApproximation::new(approximation, lattice, t_end, dt)?;
                let mut gp = GreenSet::zeros(&contour, layout, lattice.nk());
                let mut sigma = GreenSet::zeros(&contour, layout, lattice.nk());
                propagate(&ctx, approx.solver(), &mut gp, &mut sigma, g, t_end)
                    .map_err(Failure::Driver)?;
                Ok((0..=t_end)
                    .map(|t| {
                        current_along(t, lattice, &gp, potential_at(&a_field, t, Some(&probe)), dt)
                    })
                    .collect())
            },
        )?;
        kernels.push(kernel);
        solves += count;
    }
    Ok((kernels, solves))
}

/// The probed kernels of the conserving optical response of a cluster and
/// the number of their probe solves: one kernel per axis of the
/// observable, [`lattice`] for the dense block of the cluster.
#[allow(clippy::too_many_arguments)]
pub(super) fn cluster(
    observables: &Observables,
    grid: &ClusterGrid,
    solver: &Solver,
    g: &GreenSet,
    cluster: &Cluster,
    kanamori: bool,
    approximation: &str,
) -> Result<(Vec<ProbedKernel>, usize), RunError> {
    let Some((_, o)) = conserving(observables) else {
        return Ok((Vec::new(), 0));
    };
    let (dt, order) = (grid.grid.hstep(), solver.order);
    let (mut kernels, mut solves) = (Vec::new(), 0);
    for plan in ProbePlan::of(observables) {
        let k_term = (0..=solver.nt)
            .map(|t| cluster_diamagnetic(t, cluster, &grid.h_phys, g, plan.axis))
            .collect();
        let (kernel, count) = kernels_of(
            &plan,
            o.eps,
            &grid.grid.integ,
            k_term,
            |source, amplitude, t_end| {
                let contour = probe_contour(solver, dt, t_end);
                let probe = Probe::step(plan.axis, source, amplitude, t_end);
                let a_field = cluster.vector_potential(order, t_end, dt);
                let layout = SpinLayout::Dense {
                    n_orb: cluster.n_site_orbitals(),
                };
                let h = HamiltonianSet::from_fn(&contour, layout, 1, |c, _, _| {
                    cluster.hamiltonian_in(c, grid.mu, &a_field, Some(&probe))
                });
                let ctx = SolverContext {
                    contour: &contour,
                    mu: grid.mu,
                    h: &h,
                    integ: &grid.grid.integ,
                    solver,
                };
                let mut approx =
                    ClusterApproximation::new(kanamori, approximation, cluster, t_end, dt)?;
                let mut gp = GreenSet::zeros(&contour, layout, 1);
                let mut sigma = GreenSet::zeros(&contour, layout, 1);
                propagate(&ctx, approx.solver(), &mut gp, &mut sigma, g, t_end)
                    .map_err(Failure::Driver)?;
                Ok((0..=t_end)
                    .map(|t| {
                        cluster_current(
                            t,
                            cluster,
                            &gp,
                            potential_at(&a_field, t, Some(&probe)),
                            dt,
                        )
                    })
                    .collect())
            },
        )?;
        kernels.push(kernel);
        solves += count;
    }
    Ok((kernels, solves))
}

/// The raw kernels of the plan and the number of their solves: for every
/// source step the step `- eps` and the step `+ eps` are solved up to
/// `t_end`, `solve (source, amplitude, t_end)` returning the current
/// along the axis on the steps `0..=t_end`, and
/// `raw_s (t) = [ j_- (t) - j_+ (t) ] / (2 eps)`; a failure of the driver
/// names the probe (`RunError::Probe`).
fn kernels_of(
    plan: &ProbePlan,
    eps: f64,
    integ: &Integrator,
    k_term: Vec<f64>,
    solve: impl Fn(i64, f64, i64) -> Result<Vec<f64>, Failure>,
) -> Result<(ProbedKernel, usize), RunError> {
    let mut raw = Vec::new();
    for source in plan.first..=plan.last {
        let mut sides = Vec::new();
        for amplitude in [-eps, eps] {
            let currents =
                solve(source, amplitude, plan.t_end).map_err(|failure| match failure {
                    Failure::Run(err) => err,
                    Failure::Driver(err) => RunError::Probe {
                        axis: plan.axis,
                        source,
                        amplitude,
                        err,
                    },
                })?;
            sides.push(currents);
        }
        raw.push(
            (source..=plan.t_end)
                .map(|t| (sides[0][t as usize] - sides[1][t as usize]) / (2.0 * eps))
                .collect(),
        );
    }
    let solves = 2 * raw.len();
    Ok((
        ProbedKernel::new(plan.axis, onset_shift(integ), k_term, plan.first, raw),
        solves,
    ))
}

/// One probe solve: the real-time stages of the driver on the grid of
/// `ctx`, from the Matsubara component of the solved `g` and with the
/// fresh approximation `approx` primed on it ([`prime_matsubara`]: the
/// state the Matsubara stage leaves on its accepted iterate). The
/// real-time parts of `gp` and `sigma` are those of fresh sets, as after
/// the Matsubara stage.
fn propagate(
    ctx: &SolverContext,
    approx: &mut dyn SelfEnergy,
    gp: &mut GreenSet,
    sigma: &mut GreenSet,
    g: &GreenSet,
    t_end: i64,
) -> Result<(), DriverError> {
    for (gb, sb) in gp.as_mut_slice().iter_mut().zip(g.as_slice()) {
        assert_eq!(
            (gb.ntau, gb.size1, gb.size2),
            (sb.ntau, sb.size1, sb.size2),
            "run::probe: the Matsubara component of the solved run does not fit the grid of the probe"
        );
        for r in 0..=sb.ntau {
            gb.mat.block_mut(r).copy_from_slice(sb.mat.block(r));
        }
    }
    let mut h_eff = prime_matsubara(approx, ctx, gp, sigma)?;
    real_time_stage(
        approx,
        ctx,
        gp,
        sigma,
        &mut h_eff,
        Diagnostics::default(),
        t_end,
        &mut |_| {},
    )
}

/// The contour of the grid of `t_end` steps with the step `h` of the run
/// and its Matsubara parameters: the library takes the step as
/// `tmax / t_end`, so `tmax` is the floating-point value around
/// `h t_end` whose step is the closest to `h`; exactly `h` when one of
/// these values gives it.
fn probe_contour(solver: &Solver, h: f64, t_end: i64) -> Contour {
    let product = h * t_end as f64;
    let tmax = (-2i64..=2)
        .map(|d| f64::from_bits((product.to_bits() as i64 + d) as u64))
        .min_by(|a, b| {
            let (da, db) = (a / t_end as f64 - h, b / t_end as f64 - h);
            da.abs().total_cmp(&db.abs())
        })
        .unwrap();
    Contour::new(t_end, solver.ntau, 4, 4, tmax, solver.beta)
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;

    use crate::config::{MatsubaraSolver, ObservableSpec, WignerSpec};
    use crate::driver::matsubara_stage;
    use crate::driver::solve_with_sigma_diagnostics;
    use crate::model::{Coupling, Lattice, Term};
    use crate::observables::WindowShape;

    use crate::observables::response;

    /// The solver settings of the tests: `nt` steps of `0.1`, `ntau = 32`,
    /// the order 2, one thread.
    fn solver(nt: i64) -> Solver {
        Solver {
            nt,
            ntau: 32,
            tmax: 0.1 * nt as f64,
            beta: 5.0,
            order: 2,
            threads: 1,
            method: MatsubaraSolver::Fixpoint,
            mats_tol: 1e-12,
            mats_max_iter: 200,
            mix: 1.0,
            anderson: 5,
            mode: Solver::DEFAULT_MODE,
            base: Solver::DEFAULT_BASE.to_string(),
            start_tol: 1e-12,
            start_max_iter: 200,
            step_tol: 1e-12,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
            residual_stride: 1,
            step_anderson: 0,
        }
    }

    /// The Hubbard ring of `n` cells with the hopping `- 1` and `U = 1` at
    /// half filling.
    fn ring(n: usize) -> Lattice {
        Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(1.0)],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap()
    }

    /// The observables of the conserving optical response along the axis
    /// `axis`, at the probe steps `t` with the window `window`.
    fn conserving_at(t: Vec<i64>, window: usize, axis: usize) -> Observables {
        Observables {
            list: vec![ObservableSpec {
                kind: ObservableKind::OpticalConductivity,
                wigner: Some(WignerSpec {
                    t,
                    window,
                    nfft: 64,
                    window_shape: WindowShape::Hann,
                    omega_max: None,
                }),
                pade: None,
                two_particle: None,
                optical: Some(OpticalSpec {
                    axes: vec![axis],
                    response: Response::Conserving,
                    ..OpticalSpec::default()
                }),
                ks: Vec::new(),
                orbs: Vec::new(),
            }],
        }
    }

    /// The largest distance of two sets over the Matsubara slot and the
    /// steps `0..=nt`.
    fn distance(a: &GreenSet, b: &GreenSet, nt: i64) -> f64 {
        a.as_slice()
            .iter()
            .zip(b.as_slice())
            .flat_map(|(x, y)| (-1..=nt).map(move |t| (x, y, t)))
            .map(|(x, y, t)| x.distance_at(y, t))
            .fold(0.0, f64::max)
    }

    /// The plan covers the sources `T - S..T` of every probe step of its
    /// axis and stops after the furthest observation; nothing at the
    /// bubble level.
    #[test]
    fn the_plan_covers_the_sources() {
        let plans = ProbePlan::of(&conserving_at(vec![8, 12], 2, 1));
        assert_eq!(plans.len(), 1);
        assert_eq!(
            (plans[0].axis, plans[0].first, plans[0].last, plans[0].t_end),
            (1, 6, 12, 14)
        );
        assert!(ProbePlan::of(&Observables::default()).is_empty());
    }

    /// The grid of a probe is the grid of the run: the step to the
    /// rounding (`tmax / t_end` is `h` exactly when a neighbouring
    /// floating-point value of `tmax` gives it, one unit in the last place
    /// away at worst), the Matsubara parameters unchanged.
    #[test]
    fn the_probe_grid_keeps_the_step() {
        let full = Solver {
            tmax: 3.0,
            nt: 200,
            ..solver(1)
        };
        let h = full.tmax / full.nt as f64;
        for t_end in [1, 7, 64, 137, 200] {
            let contour = probe_contour(&full, h, t_end);
            assert!(
                (contour.dt() - h).abs() <= 2.0 * f64::EPSILON * h,
                "t_end {t_end}: {} against {h}",
                contour.dt()
            );
            assert_eq!((contour.nt, contour.ntau, contour.beta), (t_end, 32, 5.0));
        }
        assert_eq!(probe_contour(&full, h, 200).dt(), h);
    }

    /// Without its step the probe is the real-time stages of the main
    /// solve, bit for bit: the second Born on the ring of four cells.
    #[test]
    fn the_unperturbed_probe_is_the_main_solve() {
        let solver = solver(10);
        let lattice = ring(4);
        let grid = LatticeGrid::new(&solver, &lattice);
        let (mut g, mut sigma) = (grid.greens(), grid.greens());
        let mut h_eff =
            HamiltonianSet::new(&grid.grid.contour, g.layout(), g.n_points(), Complex::ZERO);
        let ctx = grid.ctx(&solver);
        let mut approx =
            LatticeApproximation::new("2b", &lattice, solver.nt, grid.grid.hstep()).unwrap();
        matsubara_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            &mut |_| {},
        )
        .unwrap();
        real_time_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            Diagnostics::default(),
            solver.nt,
            &mut |_| {},
        )
        .unwrap();
        // the probe of a vanishing step on the grid of the run
        let t_end = solver.nt;
        let contour = probe_contour(&solver, grid.grid.hstep(), t_end);
        let probe = Probe::step(0, 0, 0.0, t_end);
        let a_field = lattice.vector_potential(solver.order, t_end, grid.grid.hstep());
        let layout = g.layout();
        let h = HamiltonianSet::from_fn(&contour, layout, lattice.nk(), |c, k, spin| {
            lattice.hamiltonian_in(k, spin, c, grid.mu, &a_field, Some(&probe))
        });
        let ctx = SolverContext {
            contour: &contour,
            mu: grid.mu,
            h: &h,
            integ: &grid.grid.integ,
            solver: &solver,
        };
        let mut approx =
            LatticeApproximation::new("2b", &lattice, t_end, grid.grid.hstep()).unwrap();
        let mut gp = GreenSet::zeros(&contour, layout, lattice.nk());
        let mut sigma = GreenSet::zeros(&contour, layout, lattice.nk());
        propagate(&ctx, approx.solver(), &mut gp, &mut sigma, &g, t_end).unwrap();
        assert_eq!(distance(&gp, &g, t_end), 0.0);
    }

    /// The same for a cluster: the second Born dimer.
    #[test]
    fn the_unperturbed_probe_is_the_main_solve_of_a_cluster() {
        let solver = solver(10);
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(-1.0))],
            vec![Coupling::constant(1.0); 2],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        let grid = ClusterGrid::new(&solver, &cluster);
        let (mut g, mut sigma) = (grid.greens(), grid.greens());
        let mut h_eff =
            HamiltonianSet::new(&grid.grid.contour, g.layout(), g.n_points(), Complex::ZERO);
        let ctx = grid.ctx(&solver);
        let mut approx =
            ClusterApproximation::new(false, "2b", &cluster, solver.nt, grid.grid.hstep()).unwrap();
        matsubara_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            &mut |_| {},
        )
        .unwrap();
        real_time_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            Diagnostics::default(),
            solver.nt,
            &mut |_| {},
        )
        .unwrap();
        let t_end = solver.nt;
        let contour = probe_contour(&solver, grid.grid.hstep(), t_end);
        let probe = Probe::step(0, 0, 0.0, t_end);
        let a_field = cluster.vector_potential(solver.order, t_end, grid.grid.hstep());
        let layout = g.layout();
        let h = HamiltonianSet::from_fn(&contour, layout, 1, |c, _, _| {
            cluster.hamiltonian_in(c, grid.mu, &a_field, Some(&probe))
        });
        let ctx = SolverContext {
            contour: &contour,
            mu: grid.mu,
            h: &h,
            integ: &grid.grid.integ,
            solver: &solver,
        };
        let mut approx =
            ClusterApproximation::new(false, "2b", &cluster, t_end, grid.grid.hstep()).unwrap();
        let mut gp = GreenSet::zeros(&contour, layout, 1);
        let mut sigma = GreenSet::zeros(&contour, layout, 1);
        propagate(&ctx, approx.solver(), &mut gp, &mut sigma, &g, t_end).unwrap();
        assert_eq!(distance(&gp, &g, t_end), 0.0);
    }

    /// The probed kernels of a run: one per axis, the sources of the plan
    /// with two solves each, finite samples within the plan; nothing at
    /// the bubble level.
    #[test]
    fn the_kernels_of_a_run() {
        let solver = solver(10);
        let model = ring(4);
        let grid = LatticeGrid::new(&solver, &model);
        let (mut g, mut sigma) = (grid.greens(), grid.greens());
        let mut h_eff =
            HamiltonianSet::new(&grid.grid.contour, g.layout(), g.n_points(), Complex::ZERO);
        let ctx = grid.ctx(&solver);
        let mut approx =
            LatticeApproximation::new("2b", &model, solver.nt, grid.grid.hstep()).unwrap();
        matsubara_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            &mut |_| {},
        )
        .unwrap();
        real_time_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            Diagnostics::default(),
            solver.nt,
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(
            lattice(&Observables::default(), &grid, &solver, &g, "2b").unwrap(),
            (Vec::new(), 0)
        );
        // `U = 1`: the ring is not the stationary free reference, so every source is probed
        let (kernels, solves) =
            lattice(&conserving_at(vec![6], 1, 0), &grid, &solver, &g, "2b").unwrap();
        assert_eq!(solves, 4);
        assert_eq!(kernels.len(), 1);
        let kernel = &kernels[0];
        assert_eq!((kernel.axis, kernel.first, kernel.raw.len()), (0, 5, 2));
        assert!((kernel.shift - 0.5).abs() < 1e-9);
        // the samples the plan covers: a source and its successor
        for (t, s) in [(5, 5), (6, 5), (6, 6), (7, 5)] {
            assert!(kernel.sample(t, s).is_finite(), "({t}, {s})");
        }
    }

    /// The reference cell of `docs/theory/optical.md` (section 6) as a
    /// lattice: two sites of a cell at `0` and `1`, the levels `- 0.4` and
    /// `0.3`, the hopping `- 0.6` at `mu = 0`.
    fn cell() -> Lattice {
        Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0], vec![1.0]],
            1,
            vec![Coupling::constant(-0.4), Coupling::constant(0.3)],
            vec![Term {
                a: 0,
                b: 1,
                r: vec![0],
                c: Coupling::constant(-0.6),
            }],
            vec![Coupling::constant(0.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The main solve of the lattice of `grid` with the approximation
    /// `name`: the stages 1 to 3; the solved Green's functions.
    fn solved_lattice(solver: &Solver, grid: &LatticeGrid, name: &str) -> GreenSet {
        let (mut g, mut sigma) = (grid.greens(), grid.greens());
        let mut h_eff =
            HamiltonianSet::new(&grid.grid.contour, g.layout(), g.n_points(), Complex::ZERO);
        let ctx = grid.ctx(solver);
        let mut approx =
            LatticeApproximation::new(name, &grid.lattice, solver.nt, grid.grid.hstep()).unwrap();
        matsubara_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            &mut |_| {},
        )
        .unwrap();
        real_time_stage(
            approx.solver(),
            &ctx,
            &mut g,
            &mut sigma,
            &mut h_eff,
            Diagnostics::default(),
            solver.nt,
            &mut |_| {},
        )
        .unwrap();
        g
    }

    /// The errors of the probe kernel against the bubble kernel of the
    /// same free run at the window samples of the probe step: the raw
    /// kernel against the bubble kernel at the source, against the middle
    /// between the bubble kernel at the source and at the step before (the
    /// raw kernel half a step early), and the combined kernel against the
    /// bubble kernel; with the change of the bubble kernel per step.
    fn against_the_bubble(nt: i64, t: i64, window: usize) -> [f64; 4] {
        let full = Solver {
            tmax: 2.5,
            ..solver(nt)
        };
        let model = cell();
        let grid = LatticeGrid::new(&full, &model);
        let g = solved_lattice(&full, &grid, "hf");
        let (kernels, _) =
            lattice(&conserving_at(vec![t], window, 0), &grid, &full, &g, "hf").unwrap();
        let kernel = &kernels[0];
        let h = grid.grid.hstep();
        let bubble =
            |x: i64, s: i64| response(x, s, &model, &g, &grid.a_field, h, 0, &grid.grid.integ).re;
        let mut worst = [0.0_f64; 4];
        for l in 1..=window as i64 {
            let (x, s) = (t + l, t - l);
            let (here, before) = (bubble(x, s), bubble(x, s - 1));
            let raw = kernel.raw[(s - kernel.first) as usize][(x - s) as usize];
            worst[0] = worst[0].max((raw - here).abs());
            worst[1] = worst[1].max((raw - 0.5 * (here + before)).abs());
            worst[2] = worst[2].max((kernel.sample(x, s) - here).abs());
            worst[3] = worst[3].max((here - before).abs());
        }
        worst
    }

    /// At `U = 0` the probe kernel stands against the bubble kernel of the
    /// same free run (`docs/theory/optical.md`, section 12.4, item 1): a
    /// raw kernel is the bubble kernel half a step early, so it misses the
    /// bubble kernel at its source by half the change of the bubble kernel
    /// per step, first order in the step; the combination of two raw
    /// kernels cancels almost all of it and is second order. Measured on
    /// the reference cell at the order 2: the raw kernel misses by `0.490`
    /// of the change per step on `h = 0.05` and by `0.495` on `h / 2`;
    /// the error of the combined kernel is `1.4` per cent of that of the
    /// raw kernel on `h` (`3.6e-4` against `2.5e-2`) and `0.8` per cent on
    /// `h / 2`, shrinking by `3.6` under the halving (the raw error by
    /// `2.0`). Frozen: the raw error within `[0.45, 0.55]` of the change
    /// per step and first order, the combined error at most `5` per cent
    /// of it and shrinking by at least `2.5`.
    #[test]
    fn the_raw_kernels_sit_half_a_step_early() {
        let coarse = against_the_bubble(50, 25, 6);
        let fine = against_the_bubble(100, 50, 12);
        eprintln!(
            "on h: raw {:.3e}, shifted {:.3e}, combined {:.3e}, per step {:.3e}; on h / 2: raw {:.3e}, shifted {:.3e}, combined {:.3e}, per step {:.3e}",
            coarse[0], coarse[1], coarse[2], coarse[3], fine[0], fine[1], fine[2], fine[3]
        );
        // the raw kernel misses by half a step: the ratio to the change of
        // the bubble kernel per step, and the first order in the step
        for [raw, _, _, step] in [coarse, fine] {
            assert!((0.45..0.55).contains(&(raw / step)), "{:.3}", raw / step);
        }
        assert!(
            (1.8..2.2).contains(&(coarse[0] / fine[0])),
            "{:.3}",
            coarse[0] / fine[0]
        );
        // half a step early: the remainder is second order
        assert!(coarse[1] / fine[1] >= 3.0, "{:.3}", coarse[1] / fine[1]);
        // the combined kernel: a few per cent of the raw error, second order
        assert!(
            coarse[2] <= 0.05 * coarse[0],
            "{:.3}",
            coarse[2] / coarse[0]
        );
        assert!(
            (2.5..5.0).contains(&(coarse[2] / fine[2])),
            "{:.3}",
            coarse[2] / fine[2]
        );
    }

    /// The stages of the driver are the entry point (V14 of the v4 plan):
    /// `matsubara_stage` followed by `real_time_stage` is
    /// `solve_with_sigma_diagnostics` on the same inputs, bit for bit (a
    /// Hartree lattice and a second Born lattice).
    #[test]
    fn the_stages_are_the_entry_point() {
        let full = solver(10);
        let model = ring(4);
        let grid = LatticeGrid::new(&full, &model);
        let ctx = grid.ctx(&full);
        for name in ["hf", "2b"] {
            let g = solved_lattice(&full, &grid, name);
            let (mut entered, mut sigma) = (grid.greens(), grid.greens());
            let mut approx =
                LatticeApproximation::new(name, &grid.lattice, full.nt, grid.grid.hstep()).unwrap();
            solve_with_sigma_diagnostics(
                approx.solver(),
                &ctx,
                &mut entered,
                &mut sigma,
                Diagnostics::default(),
                &mut |_| {},
            )
            .unwrap();
            assert_eq!(distance(&entered, &g, full.nt), 0.0, "{name}");
        }
    }
}
