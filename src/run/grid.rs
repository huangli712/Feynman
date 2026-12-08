//
// Project : QuYuan (曲院)
// File    : src/run/grid.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the grid and the Hamiltonians of a run
//

//! The grid of a run from the solver settings (the contour and the
//! integrator) and the Hamiltonians of the two representations: a
//! cluster is one dense block of the two spins, a lattice has one block
//! per k point and spin (`greens::SpinLayout`), with the Peierls phase of
//! the vector potential on the KB steps.

use kadanoffbaym::types::{Contour, TimeFunction};
use kadanoffbaym::weights::Integrator;

use crate::config::Solver;
use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, SpinLayout};
use crate::model::{Cluster, Lattice};

/// The contour and the integrator of the solver settings.
pub(super) struct Grid {
    /// The contour of the run.
    pub contour: Contour,

    /// The integrator of the solver order.
    pub integ: Integrator,
}

impl Grid {
    /// The grid of the solver settings.
    pub fn new(solver: &Solver) -> Grid {
        Grid {
            contour: Contour::new(solver.nt, solver.ntau, 4, 4, solver.tmax, solver.beta),
            integ: Integrator::new(solver.order),
        }
    }

    /// The real-time step `tmax / nt`.
    pub fn hstep(&self) -> f64 {
        self.contour.tmax() / self.contour.nt as f64
    }

    /// The imaginary-time step `beta / ntau`.
    pub fn dtau(&self) -> f64 {
        self.contour.beta / self.contour.ntau as f64
    }
}

/// The grid and the Hamiltonians of a cluster: `h` as the solvers
/// receive it (with the chemical-potential shift) and `h_phys`, the
/// physical one-particle Hamiltonian of the energy and the bond current;
/// both carry the Peierls phase of the pulse of the cluster, if any.
pub(super) struct ClusterGrid {
    /// The grid.
    pub grid: Grid,

    /// `h(t)` for the solvers.
    pub h: HamiltonianSet,

    /// The physical `h(t)`.
    pub h_phys: TimeFunction,

    /// The fixed chemical potential `mu0`.
    pub mu: f64,
}

impl ClusterGrid {
    /// The grid and the Hamiltonians of `cluster`.
    pub fn new(solver: &Solver, cluster: &Cluster) -> ClusterGrid {
        let grid = Grid::new(solver);
        let layout = SpinLayout::Dense {
            n_orb: cluster.n_site_orbitals(),
        };
        let mu = cluster.mu(-1.0);
        // the Peierls phase of the cluster, when it carries a pulse
        let a_field = cluster.vector_potential(solver.order, solver.nt, grid.hstep());
        let h = HamiltonianSet::from_fn(&grid.contour, layout, 1, |c, _, _| {
            cluster.hamiltonian_in_field(c, mu, &a_field)
        });
        let h_phys = cluster.one_particle_in_field(&grid.contour, &a_field);
        ClusterGrid {
            grid,
            h,
            h_phys,
            mu,
        }
    }

    /// Zero Green's functions on the block.
    pub fn greens(&self) -> GreenSet {
        GreenSet::zeros(
            &self.grid.contour,
            SpinLayout::Dense {
                n_orb: self.h.block_size() / 2,
            },
            1,
        )
    }

    /// The solver context.
    pub fn ctx<'a>(&'a self, solver: &'a Solver) -> SolverContext<'a> {
        SolverContext {
            contour: &self.grid.contour,
            mu: self.mu,
            h: &self.h,
            integ: &self.grid.integ,
            solver,
        }
    }
}

/// The grid and the Hamiltonians of a lattice: `h` as the solvers
/// receive it, with the Peierls phase of the vector potential `a_field`
/// on the KB steps (the Matsubara slot first).
pub(super) struct LatticeGrid {
    /// The grid.
    pub grid: Grid,

    /// The lattice.
    pub lattice: Lattice,

    /// The vector potential `A(t)` on the KB steps.
    pub a_field: Vec<f64>,

    /// `h_k(t)` for the solvers.
    pub h: HamiltonianSet,

    /// The fixed chemical potential `mu0`.
    pub mu: f64,
}

impl LatticeGrid {
    /// The grid and the Hamiltonians of `lattice`.
    pub fn new(solver: &Solver, lattice: &Lattice) -> LatticeGrid {
        let grid = Grid::new(solver);
        let a_field = lattice.vector_potential(solver.order, solver.nt, grid.hstep());
        let layout = SpinLayout::Diagonal {
            n_orb: lattice.n_site_orbitals(),
        };
        let mu = lattice.mu(-1.0);
        let h = HamiltonianSet::from_fn(&grid.contour, layout, lattice.nk(), |c, k, spin| {
            lattice.hamiltonian(k, spin, c, mu, &a_field)
        });
        LatticeGrid {
            grid,
            lattice: lattice.clone(),
            a_field,
            h,
            mu,
        }
    }

    /// Zero Green's functions, two blocks per k point.
    pub fn greens(&self) -> GreenSet {
        GreenSet::zeros(
            &self.grid.contour,
            SpinLayout::Diagonal {
                n_orb: self.h.block_size(),
            },
            self.lattice.nk(),
        )
    }

    /// The solver context.
    pub fn ctx<'a>(&'a self, solver: &'a Solver) -> SolverContext<'a> {
        SolverContext {
            contour: &self.grid.contour,
            mu: self.mu,
            h: &self.h,
            integ: &self.grid.integ,
            solver,
        }
    }
}
