//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_channel.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the interaction energy of the Hubbard channel of a lattice approximation
//

//! The tagged self-energies of a lattice approximation with bonds and
//! the record of `E_U` (`docs/theory/channels.md`, section 5): two
//! fermionic sets in the layout of `sigma`, and per step the
//! Hartree-Fock part from the cell densities and the Galitskii terms of
//! the pair.
//!
//! *Remarks* : *Thread equivalence*
//!
//! The Galitskii term of a step is the sum over the k points and the
//! spins of the terms of the blocks: the terms are computed in parallel,
//! one per `(k, spin)`, and summed in the order of the indices, so the
//! entry does not depend on the number of threads.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::convolution::convolution_density_matrix;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, KPointIdx};
use crate::model::index;
use crate::sigma::kpoint_hf::Core;

use crate::greens::SPIN;

use crate::driver::for_chunks;

/// The channel of the interaction energy of a lattice approximation with
/// bonds (`docs/theory/channels.md`): the two tagged self-energies and
/// `E_U` per library step; allocated at the first entry of a run that
/// resolves the channel.
#[derive(Clone, Debug)]
pub(crate) struct Tagged {
    /// `Sigma^L`: the vertex at the first time argument replaced by its
    /// on-site part, per `(k, spin)`, in the gauge of the solver.
    pub left: GreenSet,

    /// `Sigma^R`: the vertex at the second time argument replaced by its
    /// on-site part, the hermitian-conjugate partner of `Sigma^L`.
    pub right: GreenSet,

    /// `E_U` of the library steps `0..=nt`, then the Matsubara slot.
    energy: Vec<f64>,

    /// The Galitskii term of the step of every `(k, spin)`.
    parts: Vec<f64>,
}

impl Tagged {
    /// The tagged pair with the layout of `g`, on the grid of `ctx`.
    pub(crate) fn new(ctx: &SolverContext, g: &GreenSet) -> Tagged {
        let zeros = || GreenSet::zeros(ctx.contour, g.layout(), g.n_points());
        Tagged {
            left: zeros(),
            right: zeros(),
            energy: vec![0.0; ctx.contour.nt as usize + 2],
            parts: vec![0.0; SPIN * g.n_points()],
        }
    }

    /// The two tagged self-energies of the step `tstp`: `contract` writes
    /// the side `0` into `Sigma^L` and the side `1` into `Sigma^R`, in
    /// the cell-periodic gauge of the contraction; the gauge of the
    /// solver is restored on each.
    pub(crate) fn tag(
        &mut self,
        core: &Core,
        threads: usize,
        tstp: i64,
        contract: impl Fn(usize, &mut GreenSet),
    ) {
        contract(0, &mut self.left);
        core.restore_step(tstp, threads, &mut self.left);
        contract(1, &mut self.right);
        core.restore_step(tstp, threads, &mut self.right);
    }

    /// Writes the Hartree-Fock part of the step,
    /// `sum_a U_a n_{a up} n_{a down}` from the cell densities of `g` and
    /// the on-site couplings of the step; the entry of the step starts
    /// from it.
    pub(crate) fn write_hartree_fock(
        &mut self,
        core: &Core,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
    ) {
        let rho = core.rho_all(ctx.solver.threads, g, tstp);
        let n = core.densities(&rho);
        let i = index(tstp, self.energy.len());
        self.energy[i] = hartree_onsite(core, ctx, tstp, &n);
    }

    /// Adds the Galitskii term of the pair to the step,
    /// `sum_{k sigma} w_k 1/2 Re Tr[ -i ( Sigma^L * G )^< ] (t, t)` with
    /// `Sigma^R` as the hermitian-conjugate partner of `Sigma^L`.
    pub(crate) fn add_correlation(
        &mut self,
        ctx: &SolverContext,
        core: &Core,
        tstp: i64,
        g: &GreenSet,
    ) {
        let (integ, beta, h) = (ctx.integ, ctx.solver.beta, ctx.hstep());
        for_chunks(
            ctx.solver.threads,
            self.parts.as_mut_slice(),
            |start, chunk| {
                for (i, part) in chunk.iter_mut().enumerate() {
                    let (k, spin) = (KPointIdx((start + i) / SPIN), (start + i) % SPIN);
                    let rho = convolution_density_matrix(
                        tstp,
                        self.left.get(k, spin),
                        self.right.get(k, spin),
                        None,
                        g.get(k, spin),
                        g.get(k, spin),
                        integ,
                        beta,
                        h,
                    );
                    let mut tr = Complex::ZERO;
                    for a in 0..rho.nrows() {
                        tr += rho.get(a, a);
                    }
                    *part = 0.5 * tr.re;
                }
            },
        );
        let i = index(tstp, self.energy.len());
        self.energy[i] += core.weight() * self.parts.iter().sum::<f64>();
    }

    /// `E_U` of the library steps `0..=nt`, then the Matsubara slot.
    pub(crate) fn energy(&self) -> &[f64] {
        &self.energy
    }
}

/// The Hartree-Fock part of the channel energy of the step,
/// `sum_a U_a n_{a up} n_{a down}` from the cell densities `n` and the
/// on-site couplings of the step (`docs/theory/channels.md`, section 3).
pub(crate) fn hartree_onsite(
    core: &Core,
    ctx: &SolverContext,
    tstp: i64,
    n: &[DenseMat; SPIN],
) -> f64 {
    let lattice = core.lattice();
    (0..lattice.n_site_orbitals())
        .map(|a| {
            let u = if tstp == MATSUBARA {
                lattice.u_initial(a)
            } else {
                lattice.u_at(a, tstp as f64 * ctx.hstep())
            };
            u * n[0].get(a, a).re * n[1].get(a, a).re
        })
        .sum()
}
