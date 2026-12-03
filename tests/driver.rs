//
// Project : QuYuan (曲院)
// File    : tests/driver.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : integration tests of the self-consistent driver
//

//! The acceptance cases of the P1 case table (`docs/acceptance/p1-cases.md`)
//! run through the public API: the driver against the direct calls of the
//! library, the start-up and propagation boundaries, the given
//! self-energy, the reset, the convergence thresholds, the mixing
//! invariants, the Anderson acceleration of the Matsubara loop, the
//! error exits and the inner residual, and the convergence towards the
//! independent reference `from_ham_cf`.

// the shared helpers of `util` are used in full by the other test binaries
#![allow(dead_code, unused_imports)]

mod util;

use kadanoffbaym::base::MatsubaraMethod;
use kadanoffbaym::complex::Complex;
use kadanoffbaym::dyson::DysonWorkspace;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::dyson::{dyson_mat, dyson_start, dyson_timestep_ws};
use kadanoffbaym::equilibrium::{from_ham, from_ham_cf};
use kadanoffbaym::math::extrapolate_timestep;

use feynman::config::{MatsubaraSolver, Solver};
use feynman::driver::{DriverError, LogEvent, Phase, SolverContext, Stage};
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use feynman::sigma::{SelfEnergy, SolveError};

use feynman::driver::{library_step, solve};

use util::TestGrid;
use util::{
    AuxiliarySelfEnergy, GivenSelfEnergy, InstantaneousSelfEnergy, NonConvergingSelfEnergy,
    ZeroSelfEnergy,
};

use util::{
    HSTEP, MU, ham_a, max_abs_difference, test_grid, test_sigma, time_dependent_hamiltonian,
};

/// One k point with one dense block of two spin-orbitals.
const LAYOUT: SpinLayout = SpinLayout::Dense { n_orb: 1 };

/// The index of the only k point.
const K: KPointIdx = KPointIdx(0);

/// A run: the grid, the Hamiltonian `H(t)` of the common input, the
/// integrator and the solver settings.
struct Fixture {
    /// The grid of the run.
    contour: Contour,

    /// `H(t)` on the grid.
    h: HamiltonianSet,

    /// The integrator of the solver order.
    integ: Integrator,

    /// The solver settings.
    solver: Solver,
}

impl Fixture {
    /// A run of the solver order `order` on the test profile, or on the
    /// grid with `nt` steps of `HSTEP` when `nt` is given.
    fn new(order: i64, nt: Option<i64>) -> Fixture {
        let nt = nt.unwrap_or(test_grid().nt);
        Fixture::with_hstep(order, nt, HSTEP)
    }

    /// A run of the solver order `order` on the grid with `nt` steps of
    /// `hstep`, the Matsubara grid of the test profile.
    fn with_hstep(order: i64, nt: i64, hstep: f64) -> Fixture {
        let TestGrid { ntau, beta, .. } = test_grid();
        let tmax = nt as f64 * hstep;
        let contour = Contour::new(nt, ntau, 2, 2, tmax, beta);
        let h = HamiltonianSet::from_fn(&contour, LAYOUT, 1, |c, _, _| {
            time_dependent_hamiltonian(c.nt, hstep)
        });
        Fixture {
            contour,
            h,
            integ: Integrator::new(order),
            solver: Solver {
                nt,
                ntau,
                tmax,
                beta,
                order,
                threads: 1,
                method: MatsubaraSolver::Fixpoint,
                mats_tol: 1e-13,
                mats_max_iter: 200,
                mix: 1.0,
                anderson: 5,
                mode: Solver::DEFAULT_MODE,
                start_tol: 1e-13,
                start_max_iter: 200,
                step_tol: 1e-13,
                step_max_iter: 200,
                step_mix: 1.0,
                residual_tol: 1e-10,
            },
        }
    }

    /// The solver context of the run.
    fn ctx(&self) -> SolverContext<'_> {
        SolverContext {
            contour: &self.contour,
            mu: MU,
            h: &self.h,
            integ: &self.integ,
            solver: &self.solver,
        }
    }

    /// The real time step of the run.
    fn hstep(&self) -> f64 {
        self.contour.dt()
    }

    /// Zero Green's functions on the grid.
    fn greens(&self) -> GreenSet {
        GreenSet::zeros(&self.contour, LAYOUT, 1)
    }

    /// The given self-energy `0.3 G0[Hb]` on the block.
    fn given_sigma(&self) -> GreenSet {
        GreenSet::from_fn(&self.contour, LAYOUT, 1, |c, _, _| test_sigma(c))
    }

    /// The free propagator of `Ha` on the block, the source `Q` of the
    /// auxiliary tests.
    fn source(&self) -> GreenSet {
        GreenSet::from_fn(&self.contour, LAYOUT, 1, |c, _, _| {
            let mut q = ContourGreen::new(c, Sign::Fermi, Complex::ZERO);
            from_ham(&mut q, MU, &ham_a(), c.beta, c.dt());
            q
        })
    }
}

/// Largest absolute element difference of two sets.
fn set_difference(a: &GreenSet, b: &GreenSet) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| max_abs_difference(x, y))
        .fold(0.0, f64::max)
}

/// The solution of the library for a given self-energy: `dyson_mat`,
/// `dyson_start` and every time step, with the predictor before each
/// step when `predict` is set.
fn library_solution(f: &Fixture, sigma: &GreenSet, predict: bool) -> GreenSet {
    let k = f.solver.order;
    let mut g = f.greens();
    let sb = sigma.get(K, 0);
    let hb = f.h.get(K, 0);
    let gb = g.get_mut(K, 0);
    dyson_mat(
        gb,
        sb,
        MU,
        hb,
        f.contour.beta,
        k,
        MatsubaraMethod::Fixpoint,
        true,
        None,
        1e-12,
    );
    dyson_start(gb, MU, hb, sb, f.contour.beta, f.hstep(), k);
    let mut ws = DysonWorkspace::new(k, 2, f.contour.ntau as usize);
    for tstp in (k + 1)..=f.contour.nt {
        if predict {
            extrapolate_timestep(tstp - 1, gb, &f.integ);
        }
        dyson_timestep_ws(
            tstp,
            gb,
            MU,
            hb,
            sb,
            f.contour.beta,
            f.hstep(),
            &f.integ,
            &mut ws,
        );
    }
    g
}

/// Runs the driver and returns its result and the events.
fn run(
    f: &Fixture,
    approx: &mut dyn SelfEnergy,
    g: &mut GreenSet,
) -> (Result<(), DriverError>, Vec<LogEvent>) {
    let mut events = Vec::new();
    let result = solve(approx, &f.ctx(), g, &mut |event| events.push(*event));
    (result, events)
}

/// Delegates to an approximation and records the order of the calls.
struct Recorder<A: SelfEnergy> {
    /// The delegated approximation.
    inner: A,

    /// The calls so far.
    calls: Vec<&'static str>,
}

impl<A: SelfEnergy> SelfEnergy for Recorder<A> {
    fn name(&self) -> &'static str {
        self.inner.name()
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.calls.push("matsubara");
        self.inner.matsubara(ctx, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.calls.push("start");
        self.inner.start(ctx, g, sigma, h_eff)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.calls.push("step");
        self.inner.step(ctx, tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {
        self.calls.push("reset");
        self.inner.reset();
    }
}

/// The change of every iteration of the loop, in order.
fn iteration_errors(events: &[LogEvent], stage: Stage, kb_step: i64) -> Vec<f64> {
    events
        .iter()
        .filter(|e| e.stage == stage && e.phase == Phase::Iteration && e.kb_step == kb_step)
        .map(|e| e.err)
        .collect()
}

/// The events follow the order of the stages: Matsubara iterations and
/// residual, start-up iterations and residual, then per KB step the
/// predictor, the corrector iterations and the residual, with both step
/// numbers; every residual is finite and below `1e-10`.
fn assert_events_follow_the_stages(events: &[LogEvent], k: i64, nt: i64) {
    let stages = events.iter().map(|e| e.stage).collect::<Vec<_>>();
    let first_start = stages.iter().position(|s| *s == Stage::Start).unwrap();
    let first_propagate = stages
        .iter()
        .position(|s| *s == Stage::Propagate)
        .unwrap_or(stages.len());
    assert!(stages[..first_start].iter().all(|s| *s == Stage::Matsubara));
    assert!(
        stages[first_start..first_propagate]
            .iter()
            .all(|s| *s == Stage::Start)
    );
    assert!(
        stages[first_propagate..]
            .iter()
            .all(|s| *s == Stage::Propagate)
    );
    assert_eq!(events[first_start - 1].phase, Phase::Residual);
    assert_eq!(events[first_start - 1].kb_step, 0);
    assert_eq!(events[first_propagate - 1].phase, Phase::Residual);
    assert_eq!(
        events[first_propagate - 1].kb_step,
        k + 1,
        "the start-up residual carries the last KB step of the block"
    );

    // the propagation: predictor, iterations, residual, step by step
    let mut rest = &events[first_propagate..];
    for kb in (k + 2)..=(nt + 1) {
        assert_eq!(rest[0].phase, Phase::Predictor);
        assert_eq!((rest[0].kb_step, rest[0].step), (kb, library_step(kb)));
        rest = &rest[1..];
        let iterations = rest
            .iter()
            .take_while(|e| e.phase == Phase::Iteration)
            .count();
        assert!(iterations >= 1, "kb={kb}");
        let residual = &rest[iterations];
        assert_eq!(residual.phase, Phase::Residual);
        assert_eq!(residual.kb_step, kb);
        rest = &rest[iterations + 1..];
    }
    assert!(rest.is_empty());
    for e in events.iter().filter(|e| e.phase == Phase::Residual) {
        assert!(e.err.is_finite() && e.err <= 1e-10, "{e:?}");
    }
}

/// `(1 + factor) * sigma`, block by block.
fn scaled(sigma: &GreenSet, factor: f64) -> GreenSet {
    let mut s = sigma.clone();
    for sb in s.iter_mut() {
        sb.smul(Complex::new(1.0 + factor, 0.0));
    }
    s
}

/// Case A: with `Sigma = 0` the driver reproduces the direct calls of
/// the library component by component for every order, whether or not
/// the predictor runs.
#[test]
fn zero_sigma_matches_library() {
    for k in 1..=5i64 {
        let f = Fixture::new(k, None);
        let want = library_solution(&f, &f.greens(), false);
        let predicted = library_solution(&f, &f.greens(), true);
        assert!(set_difference(&want, &predicted) <= 1e-14, "k={k}");

        let mut g = f.greens();
        let (result, events) = run(&f, &mut ZeroSelfEnergy, &mut g);
        result.unwrap();
        let err = set_difference(&g, &want);
        assert!(err <= 1e-12, "k={k}: {err:e}");
        assert_events_follow_the_stages(&events, k, f.contour.nt);
    }
}

/// Case C: the boundaries of the start-up and the propagation, no step
/// and exactly one step, for every order.
#[test]
fn start_and_propagation_boundaries() {
    for k in 1..=5i64 {
        for nt in [k, k + 1] {
            let f = Fixture::new(k, Some(nt));
            let want = library_solution(&f, &f.greens(), false);
            let mut g = f.greens();
            let (result, events) = run(&f, &mut ZeroSelfEnergy, &mut g);
            result.unwrap();
            assert!(set_difference(&g, &want) <= 1e-12, "k={k} nt={nt}");
            assert_events_follow_the_stages(&events, k, nt);
        }
    }
}

/// Case D: a given self-energy is solved exactly like the library, and
/// every loop converges at its second iteration (the first solves, the
/// second confirms).
#[test]
fn given_sigma_matches_library() {
    for k in 1..=5i64 {
        let f = Fixture::new(k, None);
        let sigma = f.given_sigma();
        let want = library_solution(&f, &sigma, false);
        let mut approx = GivenSelfEnergy {
            sigma: sigma.clone(),
        };
        let mut g = f.greens();
        let (result, events) = run(&f, &mut approx, &mut g);
        result.unwrap();
        assert!(set_difference(&g, &want) <= 1e-12, "k={k}");
        assert_eq!(iteration_errors(&events, Stage::Matsubara, 0).len(), 2);
        assert_eq!(iteration_errors(&events, Stage::Start, k + 1).len(), 2);
        for kb in (k + 2)..=(f.contour.nt + 1) {
            assert_eq!(
                iteration_errors(&events, Stage::Propagate, kb).len(),
                2,
                "kb={kb}"
            );
        }
        assert_events_follow_the_stages(&events, k, f.contour.nt);
    }
}

/// Case E: `reset` is called exactly once, after the Matsubara stage was
/// accepted and before the first self-energy of the start-up block.
#[test]
fn reset_after_matsubara() {
    let f = Fixture::new(3, None);
    let mut recorder = Recorder {
        inner: ZeroSelfEnergy,
        calls: Vec::new(),
    };
    let mut g = f.greens();
    run(&f, &mut recorder, &mut g).0.unwrap();
    let calls = &recorder.calls;
    let resets: Vec<usize> = calls
        .iter()
        .enumerate()
        .filter(|(_, c)| **c == "reset")
        .map(|(i, _)| i)
        .collect();
    assert_eq!(resets.len(), 1);
    let reset = resets[0];
    assert_eq!(calls[reset - 1], "matsubara");
    assert_eq!(calls[reset + 1], "start");
    assert!(calls[..reset].iter().all(|c| *c == "matsubara"));
    assert!(calls[reset + 1..].iter().all(|c| *c != "matsubara"));
}

/// Case F: with a self-energy that depends on `g`, every loop stops at
/// the first iteration whose change is below the threshold, the earlier
/// ones are above it, and every residual is below `residual_tol`.
#[test]
fn convergence_threshold_stops_loop() {
    let f = Fixture::new(3, None);
    let mut approx = AuxiliarySelfEnergy::new(&f.contour, LAYOUT, 1, 3, 0.2, f.source(), 6);
    let mut g = f.greens();
    let (result, events) = run(&f, &mut approx, &mut g);
    result.unwrap();
    let mut loops = vec![(Stage::Matsubara, 0i64), (Stage::Start, 4)];
    loops.extend((5..=f.contour.nt + 1).map(|kb| (Stage::Propagate, kb)));
    for (stage, kb) in loops {
        let errs = iteration_errors(&events, stage, kb);
        assert!(errs.len() >= 2, "{stage:?} kb={kb}: {errs:?}");
        assert!(
            errs[..errs.len() - 1].iter().all(|e| *e >= 1e-13),
            "{stage:?} kb={kb}: {errs:?}"
        );
        assert!(errs.last().unwrap() < &1e-13, "{stage:?} kb={kb}: {errs:?}");
    }
    for e in events.iter().filter(|e| e.phase == Phase::Residual) {
        assert!(e.err <= f.solver.residual_tol, "{e:?}");
    }
    assert_events_follow_the_stages(&events, 3, f.contour.nt);
}

/// Case G: a mixed row keeps the equal-time relations of a solver row,
/// and the linear mixing of the Matsubara component (`anderson = 0`) at
/// `mix = 0.5` is the arithmetic mean of the two iterates.
#[test]
fn mixing_preserves_equal_time_constraints() {
    let f = Fixture::new(3, Some(12));
    let sigma = f.given_sigma();

    // the propagation row after two mixed corrector iterations
    let mut slow = Fixture::new(3, Some(12));
    slow.solver.step_max_iter = 2;
    slow.solver.step_mix = 0.5;
    let mut approx = NonConvergingSelfEnergy::new(Stage::Propagate, 1e-3, sigma.clone());
    let mut g = slow.greens();
    let error = run(&slow, &mut approx, &mut g).0.unwrap_err();
    assert!(matches!(
        &error,
        DriverError::NotConverged {
            stage: Stage::Propagate,
            kb_step: 5,
            iterations: 2,
            ..
        }
    ));
    let gb = g.get(K, 0);
    let n = 4;
    for a in 0..2 {
        assert!((gb.get_ret(n, n, a, a) - Complex::new(0.0, -1.0)).abs() <= 1e-14);
    }
    let lmix = DenseMat::from_slice(2, 2, gb.lmix_raw_block(n, 0)).adjoint();
    let mut worst = 0.0f64;
    for (x, y) in gb.less_raw_block(0, n).iter().zip(lmix.raw()) {
        worst = worst.max((*x + *y).abs());
    }
    assert!(worst <= 1e-14, "{worst:e}");

    // the Matsubara component after two mixed iterations: half of the
    // second solution and a quarter of the first (the first iterate was
    // already the mean of the first solution and zero)
    let mut mats = Fixture::new(3, Some(12));
    mats.solver.mats_max_iter = 2;
    mats.solver.mix = 0.5;
    // the linear mixing alone
    mats.solver.anderson = 0;
    let mut approx = NonConvergingSelfEnergy::new(Stage::Matsubara, 1e-2, sigma.clone());
    let mut g = mats.greens();
    let error = run(&mats, &mut approx, &mut g).0.unwrap_err();
    assert!(matches!(
        &error,
        DriverError::NotConverged {
            stage: Stage::Matsubara,
            kb_step: 0,
            iterations: 2,
            ..
        }
    ));
    let solved_with = |calls: f64| {
        let s = scaled(&sigma, 1e-2 * calls);
        let mut x = ContourGreen::new(&mats.contour, Sign::Fermi, Complex::ZERO);
        dyson_mat(
            &mut x,
            s.get(K, 0),
            MU,
            mats.h.get(K, 0),
            mats.contour.beta,
            3,
            MatsubaraMethod::Fixpoint,
            true,
            None,
            1e-12,
        );
        x
    };
    let (g1, g2) = (solved_with(1.0), solved_with(2.0));
    let got = g.get(K, 0);
    for m in 0..=mats.contour.ntau {
        for i in 0..4 {
            let want = g1.mat_raw_block(m)[i] * Complex::new(0.25, 0.0)
                + g2.mat_raw_block(m)[i] * Complex::new(0.5, 0.0);
            assert!(
                (got.mat_raw_block(m)[i] - want).abs() <= 1e-15,
                "m={m} i={i}"
            );
        }
    }
}

/// Case M: the Anderson acceleration of the Matsubara loop. On the
/// instantaneous self-energy `Sigma_h = 4 rho` of the partner densities
/// the linear mixing at `mix = 0.5` alone (`anderson = 0`) needs at least
/// 40 iterations (its `1 - mix` tail, or no convergence at all), the
/// acceleration (`anderson = 5`) reaches `mats_tol` in at most 25 (about
/// one decade per iteration) and the residual of the accepted iterate
/// passes. The runs are cut at the start-up block (`start_max_iter = 0`)
/// to isolate the Matsubara stage.
#[test]
fn anderson_accelerates_the_matsubara_loop() {
    let attempt = |anderson: i64| -> (Result<(), DriverError>, Vec<LogEvent>) {
        let mut f = Fixture::new(3, Some(12));
        f.solver.mix = 0.5;
        f.solver.anderson = anderson;
        f.solver.mats_max_iter = 100;
        f.solver.start_max_iter = 0;
        let mut approx = InstantaneousSelfEnergy { c: 4.0 };
        let mut g = f.greens();
        run(&f, &mut approx, &mut g)
    };

    let (_, plain_events) = attempt(0);
    let plain_errs = iteration_errors(&plain_events, Stage::Matsubara, 0);
    assert!(plain_errs.len() >= 40, "{:?}", &plain_errs[..4]);

    let (accelerated, events) = attempt(5);
    assert!(matches!(
        accelerated,
        Err(DriverError::NotConverged {
            stage: Stage::Start,
            iterations: 0,
            ..
        })
    ));
    let errs = iteration_errors(&events, Stage::Matsubara, 0);
    assert!(errs.len() <= 25, "{errs:?}");
    assert!(errs.last().unwrap() < &1e-13, "{errs:?}");
    let residual = events
        .iter()
        .find(|e| e.stage == Stage::Matsubara && e.phase == Phase::Residual)
        .unwrap();
    assert!(residual.err <= 1e-10, "{residual:?}");
}

/// Case H: a loop that never converges is an error that names the stage,
/// the step and the iteration count, in each of the three stages.
#[test]
fn max_iterations_error_exit() {
    let cases = [
        (
            Stage::Matsubara,
            0,
            "matsubara loop did not converge within 2 iterations",
        ),
        (
            Stage::Start,
            3,
            "start loop did not converge within 2 iterations",
        ),
        (
            Stage::Propagate,
            4,
            "propagation of KB step 4 (library step 3) did not converge within 2 iterations",
        ),
    ];
    for (stage, kb, message) in cases {
        let mut slow = Fixture::new(2, Some(8));
        slow.solver.mats_max_iter = 2;
        slow.solver.start_max_iter = 2;
        slow.solver.step_max_iter = 2;
        let mut approx = NonConvergingSelfEnergy::new(stage, 1e-2, slow.given_sigma());
        let mut g = slow.greens();
        let (result, _) = run(&slow, &mut approx, &mut g);
        let error = result.unwrap_err();
        assert!(
            matches!(
                &error,
                DriverError::NotConverged {
                    stage: s,
                    kb_step: k,
                    iterations: 2,
                    ..
                } if *s == stage && *k == kb
            ),
            "{error}"
        );
        assert!(error.to_string().starts_with(message), "{error}");
    }
}

/// Case K: an auxiliary solve whose residual exceeds the threshold is an
/// error that names the quantity and the stage, and the converged solve
/// passes.
#[test]
fn auxiliary_residual_over_limit() {
    let f = Fixture::new(3, Some(12));
    let mut bad = AuxiliarySelfEnergy::new(&f.contour, LAYOUT, 1, 3, 0.2, f.source(), 0);
    let mut g = f.greens();
    let error = run(&f, &mut bad, &mut g).0.unwrap_err();
    match &error {
        DriverError::Inner(stage, kb, err) => {
            assert_eq!((*stage, *kb), (Stage::Matsubara, 0));
            assert_eq!(err.quantity, "X");
            assert!(
                err.message.starts_with("Matsubara residual")
                    && err.message.ends_with("exceeds residual_tol 1.000000e-10"),
                "{}",
                err.message
            );
        }
        other => panic!("{other}"),
    }
    assert!(error.to_string().starts_with(
        "inner solve failed in the matsubara stage at KB step 0: X: Matsubara residual"
    ));

    let mut good = AuxiliarySelfEnergy::new(&f.contour, LAYOUT, 1, 3, 0.2, f.source(), 6);
    let mut g = f.greens();
    let (result, events) = run(&f, &mut good, &mut g);
    result.unwrap();
    assert_events_follow_the_stages(&events, 3, f.contour.nt);
}

/// Case B: towards the independent reference `from_ham_cf` the error
/// decreases with the step at a fixed `tmax`, for every order; the
/// observed order is at least 80% of the smaller of the solver order and
/// the propagator order. The absolute thresholds are frozen in the case
/// table.
#[test]
fn zero_sigma_converges_to_from_ham_cf() {
    let TestGrid { nt, beta, .. } = test_grid();
    for k in 1..=5i64 {
        let mut errors = Vec::new();
        for factor in [1, 2, 4] {
            let f = Fixture::with_hstep(k, nt * factor, HSTEP / factor as f64);
            let mut g = f.greens();
            run(&f, &mut ZeroSelfEnergy, &mut g).0.unwrap();
            let mut reference = ContourGreen::new(&f.contour, Sign::Fermi, Complex::ZERO);
            let mut ham = time_dependent_hamiltonian(f.contour.nt, f.hstep());
            from_ham_cf(&mut reference, MU, &mut ham, beta, f.hstep(), true, k, 4);
            errors.push(max_abs_difference(g.get(K, 0), &reference));
        }
        eprintln!("k={k} from_ham_cf errors {errors:?}");
        assert!(
            errors[0] > errors[1] && errors[1] > errors[2],
            "k={k}: {errors:?}"
        );
        let observed = (errors[0] / errors[2]).log2() / 2.0;
        assert!(
            observed >= 0.8 * k.min(4) as f64,
            "k={k}: observed order {observed:.2}, errors {errors:?}"
        );
    }
}
