//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_tph.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the T-matrix approximation in the particle-hole channel in momentum space
//

//!
//! The T-matrix approximation of the lattice in momentum space in the
//! particle-hole channel (`docs/theory/kpoint_ladder.md`): with the
//! on-site `U` alone the particle-hole bubble
//! `Psi_q = -i sum_k w_k G_{k sigma}(1, 2) G_{k - q, -sigma}(2, 1)` with
//! the two spins, the ladder `T = (1 + Psi U)^{-1} Psi`, the alternating
//! series, solved by the VIE2 of the library through `kpoint_ladder.rs`
//! (the sign of the channel is positive, as in `tph.rs`; the on-site
//! `U` is diagonal in the spin), `W = U T U`, and the self-energy
//! `Sigma_k = i sum_q w_q W_q(1, 2) G_{k - q, -sigma}(1, 2)` with the
//! opposite-spin line at the same arguments; with non-local bonds the
//! ladder in the pair basis of the bonds (`kpoint_pairs.rs`, section 6 of
//! the theory document), the Fourier transform of the cluster `TMatrixPH`
//! in the pair basis. The Hartree-Fock block is the only instantaneous part
//! and goes into `h_eff` as in the momentum-space second Born.
//!
//! *Remarks* : *Cluster*
//!
//! On a translation-invariant cluster the equations are those of the
//! cluster `TMatrixPH` (`tph.rs`) in the site basis, related by the
//! Fourier transform (`tests/lattice.rs`, `tests/lattice_bonds.rs`).
//!

use kadanoffbaym::linalg::DenseMat;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::model::Lattice;
use crate::sigma::kpoint_ladder::{Channel, Ladder};
use crate::sigma::kpoint_pairs::PairLadder;
use crate::sigma::{Auxiliary, SelfEnergy, SolveError};

/// The equations of the approximation: the on-site ladder, or the pair
/// basis in momentum space for a lattice with non-local bonds.
enum Equations {
    /// The on-site `U` alone.
    Onsite(Ladder),

    /// The pair basis of the on-site `U` and the bonds, or of the
    /// Kanamori lists.
    Pairs(PairLadder),
}

/// The T-matrix approximation in the particle-hole channel in momentum
/// space: the Hartree-Fock term and the self-energy `i [V T V] G`.
pub struct KPointTPH {
    /// The equations of the particle-hole channel.
    ladder: Equations,
}

impl KPointTPH {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps of `hstep`: the on-site ladder, or the ladder in the pair
    /// basis of a non-local `V` (`docs/theory/kpoint_ladder.md`, section
    /// 6).
    pub fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KPointTPH {
        Self::build(lattice, nt, hstep, false)
    }

    /// The approximation for a run whose Green's function is symmetric
    /// in the two spins, the solve of the driver: the same as `new`,
    /// except that the ladder in the pair basis solves the types whose
    /// first member carries the spin up alone on a lattice without a
    /// Zeeman field (`docs/theory/kpoint-kanamori.md`, section 13).
    pub fn new_spin_symmetric(lattice: &Lattice, nt: i64, hstep: f64) -> KPointTPH {
        Self::build(lattice, nt, hstep, true)
    }

    /// The number of pair types the ladder in the pair basis solves, the
    /// size of its blocks; `None` for the on-site ladder.
    pub fn block_size(&self) -> Option<usize> {
        match &self.ladder {
            Equations::Onsite(_) => None,
            Equations::Pairs(ladder) => Some(ladder.block_size()),
        }
    }

    /// The approximation of `new`, the pair basis folded when
    /// `symmetric`.
    fn build(lattice: &Lattice, nt: i64, hstep: f64, symmetric: bool) -> KPointTPH {
        let name = "KPointTPH";
        let ladder = if lattice.has_v() || lattice.has_kanamori() {
            Equations::Pairs(if symmetric {
                PairLadder::folded(lattice, nt, hstep, Channel::Hole, name)
            } else {
                PairLadder::new(lattice, nt, hstep, Channel::Hole, name)
            })
        } else {
            Equations::Onsite(Ladder::new(lattice, nt, hstep, Channel::Hole, name))
        };
        KPointTPH { ladder }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        match &self.ladder {
            Equations::Onsite(ladder) => ladder.sigma_at(tstp, k, spin),
            Equations::Pairs(ladder) => ladder.sigma_at(tstp, k, spin),
        }
    }
}

impl SelfEnergy for KPointTPH {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        match &self.ladder {
            Equations::Onsite(ladder) => ladder.auxiliaries(),
            Equations::Pairs(ladder) => ladder.auxiliaries(),
        }
    }
    fn name(&self) -> &'static str {
        "tph (k)"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        match &mut self.ladder {
            Equations::Onsite(ladder) => ladder.matsubara(ctx, g, sigma, h_eff),
            Equations::Pairs(ladder) => ladder.matsubara(ctx, g, sigma, h_eff),
        }
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        match &mut self.ladder {
            Equations::Onsite(ladder) => ladder.start(ctx, g, sigma, h_eff),
            Equations::Pairs(ladder) => ladder.start(ctx, g, sigma, h_eff),
        }
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        match &mut self.ladder {
            Equations::Onsite(ladder) => ladder.step(ctx, tstp, g, sigma, h_eff),
            Equations::Pairs(ladder) => ladder.step(ctx, tstp, g, sigma, h_eff),
        }
    }

    fn resolve_channels(&mut self) {
        if let Equations::Pairs(ladder) = &mut self.ladder {
            ladder.resolve_channels();
        }
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        match &self.ladder {
            Equations::Onsite(_) => None,
            Equations::Pairs(ladder) => ladder.hubbard_channel(),
        }
    }

    fn reset(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;

    use kadanoffbaym::types::MATSUBARA;

    use crate::model::{Coupling, Term};

    /// A lattice with a non-local `V` term takes the pair basis: the
    /// approximation is built, and the Hartree-Fock block is zero before
    /// the first entry.
    #[test]
    fn takes_a_lattice_with_v() {
        let lattice = Lattice::new(
            vec![3],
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
        let approx = KPointTPH::new(&lattice, 1, 0.05);
        assert_eq!(approx.name(), "tph (k)");
        assert_eq!(approx.sigma_at(MATSUBARA, 0, 0).get(0, 0), Complex::ZERO);
    }

    /// V30 (`docs/theory/kpoint-kanamori.md`, section 13): the ladder in
    /// the pair basis of the approximation of a spin-symmetric run solves
    /// the types whose first member carries the spin up alone on a
    /// lattice without a Zeeman field, six for the two orbitals of a cell
    /// where the general approximation solves twelve; under a field the
    /// two are the same.
    #[test]
    fn the_spin_symmetric_approximation_folds_without_a_field() {
        let c = Coupling::constant;
        let atom = Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0]],
            2,
            vec![c(0.0); 2],
            Vec::new(),
            vec![c(2.0); 2],
            Vec::new(),
            c(0.0),
        )
        .unwrap()
        .with_kanamori(vec![c(0.3); 2], vec![c(1.2); 2])
        .unwrap();
        assert_eq!(KPointTPH::new(&atom, 1, 0.05).block_size(), Some(12));
        assert_eq!(
            KPointTPH::new_spin_symmetric(&atom, 1, 0.05).block_size(),
            Some(6)
        );
        let field = atom.with_zeeman(vec![c(0.2); 2]).unwrap();
        assert_eq!(
            KPointTPH::new_spin_symmetric(&field, 1, 0.05).block_size(),
            Some(12)
        );
    }
}
