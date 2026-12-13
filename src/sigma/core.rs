//
// Project : QuYuan (曲院)
// File    : src/sigma/core.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the self-energy trait
//

//! The self-energy trait shared by every approximation.

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::sigma::{Auxiliary, SolveError};

/// An approximation: the self-energy mapping `G -> Sigma` together with
/// the instantaneous term it adds to the Hamiltonian.
///
/// The driver resets `h_eff` to `h` only at the blocks a call is about to
/// write: the Matsubara slot for [`SelfEnergy::matsubara`], the steps
/// `0..=k` for [`SelfEnergy::start`] and the step `tstp` for
/// [`SelfEnergy::step`]. The instantaneous terms written at the other
/// steps are kept, so an instantaneous self-energy (one that depends on
/// `g` through the densities at the same step only) lives in `h_eff` at
/// every step and needs no two-time `sigma`.
pub trait SelfEnergy {
    /// Name of the approximation, for logs and errors.
    fn name(&self) -> &'static str;

    /// Updates the instantaneous term of the Matsubara slot of `h_eff`
    /// and the Matsubara component of `sigma` from the Matsubara
    /// component of `g`.
    ///
    /// `ctx` carries the grid and the solver settings, `g` is the input,
    /// `sigma` the output self-energy and `h_eff` the output effective
    /// Hamiltonian, whose Matsubara slot is a copy of `h` on entry.
    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError>;

    /// Writes `sigma` on the whole start-up block, the library steps
    /// `0..=k`, and the instantaneous term of those steps of `h_eff`,
    /// from the same block of `g`; on entry those steps of `h_eff` are
    /// copies of `h`.
    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError>;

    /// Writes the row and the column `tstp` of `sigma` (a library step,
    /// `tstp > k`; the KB step is `tstp + 1`) and the instantaneous term
    /// of the step `tstp` of `h_eff`, from `g`; on entry that step of
    /// `h_eff` is a copy of `h`.
    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError>;

    /// The auxiliary two-time blocks the approximation keeps after its
    /// entries, for the observable `two_particle` (V6e of the v4 plan):
    /// the solution `chi` of its ladder or GW equation and the screened
    /// interaction, per channel and per block; none by default.
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        Vec::new()
    }

    /// Lets the approximation resolve the interaction energy by channel
    /// from now on (`docs/theory/channels.md`, V20b of the v5 plan): the
    /// run calls it before the solve when the model has a bond and an
    /// observable needs the channel. A model without a bond keeps the
    /// channel unresolved: its potential energy is the channel itself.
    fn resolve_channels(&mut self) {}

    /// The interaction energy of the Hubbard channel of the library steps
    /// `0..=nt`, then the Matsubara slot,
    /// `E_U(t) = U(t) sum_i < n_{i up} n_{i down} >` of the latest
    /// evaluation (`docs/theory/channels.md`, section 2); `None` unless
    /// [`SelfEnergy::resolve_channels`] was called on a model with a bond.
    fn hubbard_channel(&self) -> Option<&[f64]> {
        None
    }

    /// Drops what the approximation cached for the Matsubara stage alone;
    /// called by the driver once the Matsubara stage is accepted. Every
    /// approximation keeps the workspace the propagation reuses, so the
    /// implementations are empty.
    fn reset(&mut self);
}
