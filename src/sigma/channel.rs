//
// Project : QuYuan (曲院)
// File    : src/sigma/channel.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the interaction energy of the Hubbard channel of a cluster approximation
//

//! The record of the interaction energy of the Hubbard channel of a
//! cluster approximation with bonds (`docs/theory/channels.md`): the two
//! tagged self-energies of a step and `E_U` per library step.
//!
//! *Remarks* : *Channel*
//!
//! The channel energy of a step is the Hartree-Fock part, the
//! Hartree-Fock block of the on-site couplings with the density matrix of
//! the step, plus the Galitskii term of the pair `Sigma^L`, `Sigma^R`:
//! the self-energy of the approximation with the vertex at its first, at
//! its second time argument replaced by the on-site part. The tagged
//! self-energy is not its own hermitian-conjugate partner, so the
//! convolution of the energy takes the two
//! (`convolution_density_matrix`); the contraction of a step writes the
//! row and the column of that step of each, and the energies of the
//! steps of the start-up block are taken after the contractions of the
//! whole block.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, Sign};

use kadanoffbaym::convolution::convolution_density_matrix;
use kadanoffbaym::observables::density_matrix;

use crate::driver::SolverContext;
use crate::model::{hartree_fock, index};
use crate::observables::hf_potential_energy;

use crate::sigma::ladder::block_contour;

/// The record of the Hubbard channel of a cluster approximation with
/// bonds (`docs/theory/channels.md`, section 5); allocated at the first
/// entry of a run that resolves the channel.
#[derive(Clone, Debug)]
pub(crate) struct Channel {
    /// `Sigma^L` of the step: the vertex at the first time argument
    /// replaced by its on-site part.
    left: ContourGreen,

    /// `Sigma^R` of the step: the vertex at the second time argument
    /// replaced by its on-site part, the hermitian-conjugate partner of
    /// `Sigma^L`.
    right: ContourGreen,

    /// The screened interaction of the step with the vertex replaced at
    /// the left (`W^{(L)}`) and at the right (`W^{(R)}`).
    pub screened: [ContourGreen; 2],

    /// `E_U` of the library steps `0..=nt`, then the Matsubara slot.
    energy: Vec<f64>,
}

impl Channel {
    /// The record on the grid of `ctx` for a block of `d` spin-orbitals
    /// and a channel vertex of `m` elements.
    pub(crate) fn new(ctx: &SolverContext, d: usize, m: usize) -> Channel {
        let set =
            |s: usize, sign| ContourGreen::new(&block_contour(ctx.contour, s), sign, Complex::ZERO);
        Channel {
            left: set(d, Sign::Fermi),
            right: set(d, Sign::Fermi),
            screened: [set(m, Sign::Bose), set(m, Sign::Bose)],
            energy: vec![0.0; ctx.contour.nt as usize + 2],
        }
    }

    /// Writes the two tagged self-energies of the step `tstp` from `g` by
    /// the contraction `self_energy` of the approximation: from
    /// `W^{(L)}` into `Sigma^L` and from `W^{(R)}` into `Sigma^R`.
    pub(crate) fn tag(
        &mut self,
        tstp: i64,
        g: &ContourGreen,
        self_energy: &dyn Fn(i64, &ContourGreen, &ContourGreen, &mut ContourGreen),
    ) {
        let Channel {
            left,
            right,
            screened,
            ..
        } = self;
        self_energy(tstp, g, &screened[0], left);
        self_energy(tstp, g, &screened[1], right);
    }

    /// Writes the Hartree-Fock part of the step, the Hartree-Fock block
    /// of the on-site part `onsite` of the vertex with the density matrix
    /// of the step of `gb`; the entry of the step starts from it.
    pub(crate) fn write_hartree_fock(&mut self, tstp: i64, onsite: &DenseMat, gb: &ContourGreen) {
        let rho = density_matrix(gb, tstp);
        *self.entry(tstp) = hf_potential_energy(&hartree_fock(onsite, &rho), &rho);
    }

    /// Adds the Galitskii term of the pair to the step,
    /// `1/2 Re Tr[ -i ( Sigma^L * G )^< ] (t, t)`, with `Sigma^R` as the
    /// hermitian-conjugate partner of `Sigma^L`.
    pub(crate) fn add_correlation(&mut self, ctx: &SolverContext, tstp: i64, gb: &ContourGreen) {
        let rho = convolution_density_matrix(
            tstp,
            &self.left,
            &self.right,
            None,
            gb,
            gb,
            ctx.integ,
            ctx.solver.beta,
            ctx.hstep(),
        );
        let mut tr = Complex::ZERO;
        for i in 0..rho.nrows() {
            tr += rho.get(i, i);
        }
        *self.entry(tstp) += 0.5 * tr.re;
    }

    /// `E_U` of the library steps `0..=nt`, then the Matsubara slot.
    pub(crate) fn energy(&self) -> &[f64] {
        &self.energy
    }

    /// The entry of the step `tstp` (`MATSUBARA` for the Matsubara slot).
    fn entry(&mut self, tstp: i64) -> &mut f64 {
        let i = index(tstp, self.energy.len());
        &mut self.energy[i]
    }
}
