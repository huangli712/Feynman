//
// Project : QuYuan (曲院)
// File    : tests/util/cluster.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the run harness of the cluster acceptance cases
//

//! The run harness shared by the cluster acceptance cases: the grid of
//! the active test profile, a run (the contour, the Hamiltonians, the
//! integrator and the solver settings) and the observables of a solved
//! run over time.

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, TimeFunction};
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use feynman::config::{MatsubaraSolver, Solver};
use feynman::driver::SolverContext;
use feynman::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use feynman::model::Cluster;
use feynman::sigma::SelfEnergy;

use super::input::{HSTEP, is_release};

use feynman::driver::solve_with_sigma;
use feynman::observables::{drift, energy, particle_number};

/// The index of the only k point.
pub const K: KPointIdx = KPointIdx(0);

/// Numerical parameters of a run.
pub struct Grid {
    /// Real-time steps.
    pub nt: i64,

    /// Matsubara intervals.
    pub ntau: i64,

    /// Inverse temperature; the reference values of the case tables use 5.
    pub beta: f64,
}

/// The grid of the active test profile.
pub fn grid() -> Grid {
    if is_release() {
        Grid {
            nt: 40,
            ntau: 64,
            beta: 5.0,
        }
    } else {
        Grid {
            nt: 20,
            ntau: 24,
            beta: 5.0,
        }
    }
}

/// A run: the grid, the Hamiltonians (`h` as the solvers receive it,
/// `h_phys` without the chemical-potential shift), the integrator and the
/// solver settings.
pub struct Run {
    /// The contour.
    pub contour: Contour,

    /// `h(t)` for the solvers, with the `-(mu(t) - mu0)` shift.
    pub h: HamiltonianSet,

    /// The physical `h(t)`, for the kinetic energy.
    pub h_phys: TimeFunction,

    /// The integrator of the solver order.
    pub integ: Integrator,

    /// The solver settings.
    pub solver: Solver,

    /// The fixed chemical potential `mu0`.
    pub mu: f64,
}

impl Run {
    /// A run on a refined grid: the same `tmax` as `new` with the step
    /// `hstep` (a divisor of `HSTEP`), the Matsubara grid of the profile.
    pub fn refined(cluster: &Cluster, order: i64, mix: f64, hstep: f64) -> Run {
        let Grid { ntau, beta, .. } = grid();
        let nt = (grid().nt as f64 * HSTEP / hstep) as i64;
        Run::with_grid(cluster, order, mix, nt, ntau, beta, hstep)
    }

    /// A run of the solver order `order` for `cluster`; the Matsubara
    /// loop mixes with `mix`.
    pub fn new(cluster: &Cluster, order: i64, mix: f64) -> Run {
        let Grid { nt, ntau, beta } = grid();
        Run::with_grid(cluster, order, mix, nt, ntau, beta, HSTEP)
    }

    /// A run on the given grid.
    pub fn with_grid(
        cluster: &Cluster,
        order: i64,
        mix: f64,
        nt: i64,
        ntau: i64,
        beta: f64,
        hstep: f64,
    ) -> Run {
        let tmax = nt as f64 * hstep;
        let contour = Contour::new(nt, ntau, 4, 4, tmax, beta);
        let layout = SpinLayout::Dense {
            n_orb: cluster.n_site_orbitals(),
        };
        let mu = cluster.mu(-1.0);
        let h = HamiltonianSet::from_fn(&contour, layout, 1, |c, _, _| cluster.hamiltonian(c, mu));
        let h_phys = cluster.one_particle(&contour);
        let solver = Solver {
            nt,
            ntau,
            tmax,
            beta,
            order,
            threads: 1,
            method: MatsubaraSolver::Fixpoint,
            mats_tol: 1e-13,
            mats_max_iter: 500,
            mix,
            anderson: 5,
            mode: Solver::DEFAULT_MODE,
            start_tol: 1e-13,
            start_max_iter: 200,
            // the corrector of a long run stalls at the round-off of the
            // step, about 1e-13 on the finest refined grid
            step_tol: 1e-12,
            step_max_iter: 200,
            step_mix: 1.0,
            residual_tol: 1e-10,
        };
        Run {
            contour,
            h,
            h_phys,
            integ: Integrator::new(order),
            solver,
            mu,
        }
    }

    /// The solver context.
    pub fn ctx(&self) -> SolverContext<'_> {
        SolverContext {
            contour: &self.contour,
            mu: self.mu,
            h: &self.h,
            integ: &self.integ,
            solver: &self.solver,
        }
    }

    /// Zero Green's functions on the block.
    pub fn greens(&self) -> GreenSet {
        GreenSet::zeros(
            &self.contour,
            SpinLayout::Dense {
                n_orb: self.h.block_size() / 2,
            },
            1,
        )
    }

    /// Solves `cluster` with `approx`: `G` and the two-time self-energy
    /// of the last evaluation.
    pub fn solve(&self, approx: &mut dyn SelfEnergy) -> (GreenSet, GreenSet) {
        let mut g = self.greens();
        let mut sigma = self.greens();
        solve_with_sigma(approx, &self.ctx(), &mut g, &mut sigma, &mut |_| {}).unwrap();
        (g, sigma)
    }
}

/// The observables of one run over time.
pub struct Solved {
    /// `N(t)`.
    pub n: Vec<f64>,

    /// `E_kin(t)`.
    pub ekin: Vec<f64>,

    /// `E_pot(t)`: the instantaneous and the two-time self-energy.
    pub epot: Vec<f64>,

    /// `E_tot(t)`.
    pub etot: Vec<f64>,

    /// `N^M`.
    pub n_m: f64,
}

impl Solved {
    /// The series of the library steps `0..=nt` of the run, from `G`,
    /// the two-time self-energy `sigma` and the instantaneous blocks
    /// `sigma_h(tstp)`.
    pub fn new(
        run: &Run,
        g: &GreenSet,
        sigma: &GreenSet,
        sigma_h: &dyn Fn(i64) -> DenseMat,
    ) -> Solved {
        let gb = g.get(K, 0);
        let sb = sigma.get(K, 0);
        let nt = run.contour.nt;
        let (beta, dt) = (run.contour.beta, run.contour.dt());
        let mut s = Solved {
            n: vec![0.0; nt as usize + 1],
            ekin: vec![0.0; nt as usize + 1],
            epot: vec![0.0; nt as usize + 1],
            etot: vec![0.0; nt as usize + 1],
            n_m: 0.0,
        };
        let rho = density_matrix(gb, MATSUBARA);
        s.n_m = particle_number(&rho);
        for tstp in 0..=nt {
            let rho = density_matrix(gb, tstp);
            let (ekin, epot, etot) = energy(
                tstp,
                gb,
                sb,
                &sigma_h(tstp),
                run.h_phys.block(tstp),
                &rho,
                &run.integ,
                beta,
                dt,
            );
            s.n[tstp as usize] = particle_number(&rho);
            s.ekin[tstp as usize] = ekin;
            s.epot[tstp as usize] = epot;
            s.etot[tstp as usize] = etot;
        }
        s
    }

    /// The conservation drifts, per particle: `|dN|/N` from `N^M` over
    /// `[0, tmax]` and `|dE|/N` of the total energy from the first step
    /// after the drive at `t_drive`.
    pub fn conservation(&self, hstep: f64, t_drive: f64) -> (f64, f64) {
        (
            drift(&self.n, 0, self.n_m),
            drift(&self.etot, (t_drive / hstep) as usize, self.n_m),
        )
    }
}
