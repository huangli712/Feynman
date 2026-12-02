//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_born2.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second Born approximation in momentum space
//

//!
//! The second Born approximation of the lattice in momentum space
//! (`docs/theory/lattice.md`, section 5), the on-site `U` only:
//!
//! ```math
//! P^sigma_q(1, 2) = -i sum_k w_k G_{k - q, sigma}(1, 2) G_{k sigma}(2, 1),
//! W^{(2), sigma}_q = U(1) U(2) P^{-sigma}_q,
//! Sigma^{(2)}_{k sigma}(1, 2) = i sum_q w_q sum_c G_{k - q, sigma}^{a c}(1, 2) W^{c b}_{q}(1, 2),
//! ```
//!
//! the two momentum sums factorized by the transferred momentum `q`; the
//! instantaneous part is the Hartree-Fock block of `kpoint_hf`.
//!
//! *Remarks* : *Workspace*
//!
//! Two bosonic sets, one block per k point, are allocated at the first
//! entry: after the polarization the set of the spin `sigma` holds
//! `W^{(2), -sigma}` (the vertex scaling is done in place), and the
//! contraction of the spin `sigma` reads the other set.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, Sign};

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use crate::kernels::Pair;
use crate::model::Lattice;
use crate::sigma::kpoint_hf::Core;
use crate::sigma::{SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::for_chunks;
use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step};
use crate::model::index;
use crate::sigma::kpoint_hf::{add_blocks, check_layout};
use crate::sigma::ladder::{block_mut, step_blocks};

/// The second Born approximation of the lattice in momentum space.
#[derive(Clone, Debug)]
pub struct KPointSecondBorn {
    /// The shared core.
    core: Core,

    /// The on-site `U` of the library steps `0..=nt`, then the initial
    /// values, per site-orbital.
    u: Vec<Vec<f64>>,

    /// The bosonic sets per k point; allocated at the first entry.
    sets: Option<[GreenSet; SPIN]>,

    /// The step blocks of `g` in the cell-periodic gauge; allocated at
    /// the first entry.
    cell: Option<GreenSet>,

    /// The orbital pairs of the polarization.
    polarization: Vec<Pair>,

    /// The orbital pairs of the self-energy contraction.
    contraction: Vec<Pair>,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara
    /// slot, per `(k, spin)`; recorded for the energy observables.
    sigma_h: Vec<Vec<DenseMat>>,
}

impl KPointSecondBorn {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps of `hstep`; panics when the lattice carries a non-local
    /// bond, which this channel does not take.
    pub fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KPointSecondBorn {
        assert!(nt >= 1, "KPointSecondBorn: at least one real-time step");
        assert!(
            !lattice.has_v(),
            "KPointSecondBorn: the second Born in momentum space takes the on-site U only"
        );
        let s = lattice.n_site_orbitals();
        let mut u: Vec<Vec<f64>> = (0..=nt)
            .map(|tstp| {
                (0..s)
                    .map(|a| lattice.u_at(a, tstp as f64 * hstep))
                    .collect()
            })
            .collect();
        u.push((0..s).map(|a| lattice.u_initial(a)).collect());
        let mut polarization = Vec::with_capacity(s * s);
        for a in 0..s {
            for b in 0..s {
                polarization.push(Pair {
                    c1: a,
                    c2: b,
                    a1: a,
                    a2: b,
                    b1: a,
                    b2: b,
                });
            }
        }
        // elementwise in the orbital indices: the second Born of the
        // on-site interaction has no sum over an intermediate orbital
        let mut contraction = Vec::with_capacity(s * s);
        for a in 0..s {
            for b in 0..s {
                contraction.push(Pair {
                    c1: a,
                    c2: b,
                    a1: a,
                    a2: b,
                    b1: a,
                    b2: b,
                });
            }
        }
        KPointSecondBorn {
            core: Core::new(lattice),
            u,
            sets: None,
            cell: None,
            polarization,
            contraction,
            sigma_h: vec![vec![DenseMat::zeros(s); SPIN * lattice.nk()]; nt as usize + 2],
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())][k * SPIN + spin]
    }

    /// The two bosonic sets of the k points on a block contour of the
    /// site-orbitals.
    fn sets(ctx: &SolverContext, core: &Core) -> [GreenSet; SPIN] {
        let build = |_| {
            GreenSet::from_fn(
                ctx.contour,
                SpinLayout::Bosonic {
                    n_orb: core.lattice().n_site_orbitals(),
                },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        [build(()), build(())]
    }

    /// The Matsubara entry and a propagation step on `tstp`.
    fn write_one(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        check_layout(&self.core, g, "KPointSecondBorn");
        if self.sets.is_none() {
            self.sets = Some(Self::sets(ctx, &self.core));
        }
        let KPointSecondBorn {
            core,
            u,
            sets,
            cell,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let sets = sets.as_mut().expect("the bosonic sets are allocated");
        let cell = cell.get_or_insert_with(|| core.cell_set(ctx.contour));
        core.cell_periodic_step(tstp, ctx.solver.threads, g, cell);
        polarize(tstp, ctx.solver.threads, core, u, polarization, cell, sets);
        contract(
            tstp,
            ctx.solver.threads,
            core,
            contraction,
            cell,
            sigma,
            sets,
        );
        core.restore_step(tstp, ctx.solver.threads, sigma);
        let (blocks, _) = core.hartree_fock_of_step(ctx, g, tstp);
        add_blocks(h_eff, &blocks, tstp);
        let i = index(tstp, sigma_h.len());
        sigma_h[i] = blocks;
        Ok(())
    }
}

impl SelfEnergy for KPointSecondBorn {
    fn name(&self) -> &'static str {
        "2b (k)"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write_one(ctx, MATSUBARA, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        check_layout(&self.core, g, "KPointSecondBorn");
        if self.sets.is_none() {
            self.sets = Some(Self::sets(ctx, &self.core));
        }
        let KPointSecondBorn {
            core,
            u,
            sets,
            cell,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let sets = sets.as_mut().expect("the bosonic sets are allocated");
        let cell = cell.get_or_insert_with(|| core.cell_set(ctx.contour));
        for tstp in 0..=ctx.order() {
            core.cell_periodic_step(tstp, ctx.solver.threads, g, cell);
            polarize(tstp, ctx.solver.threads, core, u, polarization, cell, sets);
            contract(
                tstp,
                ctx.solver.threads,
                core,
                contraction,
                cell,
                sigma,
                sets,
            );
            core.restore_step(tstp, ctx.solver.threads, sigma);
            let (blocks, _) = core.hartree_fock_of_step(ctx, g, tstp);
            add_blocks(h_eff, &blocks, tstp);
            let i = index(tstp, sigma_h.len());
            sigma_h[i] = blocks;
        }
        Ok(())
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write_one(ctx, tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {}
}

/// The polarization of every k point and spin on the step `tstp`:
/// `sets[sigma][q] = P^sigma_q = -i sum_k w_k G_{k, sigma}(1, 2) G_{k - q, sigma}(2, 1)`,
/// then the vertex scaling in place, so that the set of the spin `sigma`
/// holds `W^{(2), -sigma}`.
fn polarize(
    tstp: i64,
    threads: usize,
    core: &Core,
    u: &[Vec<f64>],
    pairs: &[Pair],
    g: &GreenSet,
    sets: &mut [GreenSet; SPIN],
) {
    let (nk, w) = (core.nk(), core.weight());
    for (spin, set) in sets.iter_mut().enumerate() {
        // the k points `q` in parallel; the sum over `k` stays in order
        for_chunks(threads, set.as_mut_slice(), |q0, chunk| {
            for (offset, p) in chunk.iter_mut().enumerate() {
                let q = q0 + offset;
                clear_step(tstp, p);
                for k in 0..nk {
                    let kq = core.difference(k, q);
                    // `G_k(1, 2) G_{k - q}(2, 1)`: the first line at `k`
                    let a = g.get(KPointIdx(k), spin);
                    let b = g.get(KPointIdx(kq), spin);
                    bubble1_step(tstp, p, a, a, b, b, pairs, Complex::new(-w, 0.0));
                }
                scale_vertex_step(tstp, p, u);
            }
        });
    }
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`:
/// `Sigma^{a b}_{k sigma} = i sum_q w_q G^{a b}_{k - q, sigma} W^{a b, sigma}_q`
/// elementwise in the orbital indices, with `W^{sigma}` in the set
/// `1 - sigma`.
fn contract(
    tstp: i64,
    threads: usize,
    core: &Core,
    pairs: &[Pair],
    g: &GreenSet,
    sigma: &mut GreenSet,
    sets: &[GreenSet; SPIN],
) {
    let (nk, w) = (core.nk(), core.weight());
    let gs = g.as_slice();
    // the `(k, spin)` in parallel; the sum over `q` stays in order
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            clear_step(tstp, sb);
            for q in 0..nk {
                let kq = core.difference(k, q);
                let gb = &gs[kq * SPIN + spin];
                let wq = sets[1 - spin].get(KPointIdx(q), 0);
                bubble2_lines_step(tstp, sb, gb, gb, wq, wq, pairs, Complex::new(w, 0.0));
            }
        }
    });
}

/// Scales the elements of the step `tstp` of `g` by the on-site vertex
/// `U_a(first) U_b(second)` of the two time arguments of every block;
/// `u` holds `U` per step record (the last entry the initial values).
fn scale_vertex_step(tstp: i64, g: &mut ContourGreen, u: &[Vec<f64>]) {
    let (d1, d2) = (g.size1, g.size2);
    for (c, k, first, second) in step_blocks(tstp, g, u.len() - 1) {
        let blk = block_mut(g, c, k);
        let (uf, us) = (&u[first], &u[second]);
        for a in 0..d1 {
            for b in 0..d2 {
                blk[a * d2 + b] *= Complex::new(uf[a] * us[b], 0.0);
            }
        }
    }
}
