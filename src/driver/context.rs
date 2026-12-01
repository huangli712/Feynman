//
// Project : QuYuan (曲院)
// File    : src/driver/context.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : what an approximation needs to know about the run
//

//! The solver context handed to every entry of a `SelfEnergy`.

use kadanoffbaym::base::MatsubaraMethod;
use kadanoffbaym::types::Contour;
use kadanoffbaym::weights::Integrator;

use crate::config::typed::{MatsubaraSolver, Solver};
use crate::greens::HamiltonianSet;

/// Everything an approximation needs to know about the run.
#[derive(Clone, Copy)]
pub struct SolverContext<'a> {
    /// The grid: `nt`, `ntau`, `tmax`, `beta`.
    pub contour: &'a Contour,

    /// Chemical potential `mu`.
    pub mu: f64,

    /// The model Hamiltonians `h_k(t)`.
    pub h: &'a HamiltonianSet,

    /// The integrator; its order is the solver order.
    pub integ: &'a Integrator,

    /// The effective solver settings.
    pub solver: &'a Solver,
}

impl SolverContext<'_> {
    /// The solver order `k`.
    pub fn order(&self) -> i64 {
        self.solver.order
    }

    /// The real time step.
    pub fn hstep(&self) -> f64 {
        self.contour.dt()
    }

    /// The threshold of the nonlinear residual.
    pub fn residual_tol(&self) -> f64 {
        self.solver.residual_tol
    }

    /// The Matsubara solver of the library selected by the configuration.
    pub fn method(&self) -> MatsubaraMethod {
        match self.solver.method {
            MatsubaraSolver::Fixpoint => MatsubaraMethod::Fixpoint,
            MatsubaraSolver::Cg => MatsubaraMethod::Cg,
            MatsubaraSolver::Fourier => MatsubaraMethod::Fourier,
        }
    }
}
