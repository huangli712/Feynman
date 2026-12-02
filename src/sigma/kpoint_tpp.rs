//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_tpp.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the T-matrix approximation in the particle-particle channel in momentum space
//

//!
//! The T-matrix approximation of the lattice in momentum space in the
//! particle-particle channel (`docs/theory/kpoint_ladder.md`): the pair
//! bubble `Phi_q = -i sum_k w_k G_{k sigma}(1, 2) G_{q - k, -sigma}(1, 2)`
//! with the two spins, the ladder `T = (1 + Phi U)^{-1} Phi` solved by
//! the VIE2 of the library through `kpoint_ladder.rs` (the sign of the
//! channel is positive, the on-site `U` returns the pair to itself),
//! `W = U T U`, and the self-energy `Sigma_k = i sum_q w_q W_q(1, 2)
//! G_{q - k, -sigma}(2, 1)` with the opposite-spin line at the reversed
//! arguments. The Hartree term is the only instantaneous part and goes
//! into `h_eff` as the momentum-space Hartree-Fock. A lattice with a
//! non-local `V` term is rejected: its ladder channel is not delivered.
//!
//! *Remarks* : *Cluster*
//!
//! On a translation-invariant cluster the equations are those of the
//! cluster `TMatrixPP` (`tpp.rs`) in the site basis, related by the
//! Fourier transform (`tests/lattice.rs`).
//!

use kadanoffbaym::linalg::DenseMat;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::Lattice;
use crate::sigma::kpoint_ladder::{Channel, Ladder};
use crate::sigma::{SelfEnergy, SolveError};

/// The T-matrix approximation in the particle-particle channel in
/// momentum space: the Hartree-Fock term and the self-energy
/// `i [U T U] G`.
pub struct KPointTPP {
    /// The ladder of the particle-particle channel.
    ladder: Ladder,
}

impl KPointTPP {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the lattice has a non-local `V`
    /// term.
    pub fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KPointTPP {
        KPointTPP {
            ladder: Ladder::new(lattice, nt, hstep, Channel::Pair, "KPointTPP"),
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        self.ladder.sigma_at(tstp, k, spin)
    }
}

impl SelfEnergy for KPointTPP {
    fn name(&self) -> &'static str {
        "tpp (k)"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.ladder.matsubara(ctx, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.ladder.start(ctx, g, sigma, h_eff)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.ladder.step(ctx, tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::{Coupling, Term};

    /// A lattice with a non-local `V` term is rejected: the ladder
    /// channel of `V` is not delivered.
    #[test]
    #[should_panic(expected = "KPointTPP: the lattice has a non-local V term")]
    fn rejects_a_lattice_with_v() {
        let lattice = Lattice::new(
            vec![2],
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
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(0.5),
            }],
            Coupling::constant(0.0),
        )
        .unwrap();
        let _ = KPointTPP::new(&lattice, 1, 0.05);
    }
}
