//
// Project : QuYuan (曲院)
// File    : src/approximation/energy.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the self-energy trait
//

//! The self-energy trait shared by every approximation.

use crate::approximation::SolveError;
use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};

/// An approximation: the self-energy mapping `G -> Sigma` together with
/// the instantaneous term it adds to the Hamiltonian.
pub trait SelfEnergy {
    /// Name of the approximation, for logs and errors.
    fn name(&self) -> &'static str;

    /// Updates the instantaneous term of the Matsubara slot of `h_eff`
    /// and the Matsubara component of `sigma` from the Matsubara
    /// component of `g`.
    ///
    /// `ctx` carries the grid and the solver settings, `g` is the input,
    /// `sigma` the output self-energy and `h_eff` the output effective
    /// Hamiltonian, a copy of `h` on entry.
    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError>;

    /// Writes `sigma` on the whole start-up block, the library steps
    /// `0..=k`, and the instantaneous term of those steps of `h_eff`,
    /// from the same block of `g`.
    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError>;

    /// Writes the row and the column `tstp` of `sigma` (a library step,
    /// `tstp > k`; the KB step is `tstp + 1`) and the instantaneous term
    /// of the step `tstp` of `h_eff`, from `g`.
    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError>;

    /// Drops everything the approximation cached from the Matsubara part
    /// of the input; called by the driver once the Matsubara stage is
    /// accepted.
    fn reset(&mut self);
}
