//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_kanamori.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the second Born self-energy of the Kanamori lists in momentum space
//

//! The second Born self-energy of the Kanamori lists in momentum space
//! (`docs/theory/kpoint-kanamori.md`, section 4): the tuple contraction of
//! the vertex of the cell on three k points,
//!
//! ```math
//! Sigma^{(2)}_k(1, 2) = sum_{q_1, q_2} w_{q_1} w_{q_2} \, Sigma^{(2)}[G_{q_1}, G_{q_2}, G_{q_1 + q_2 - k}](1, 2),
//! ```
//!
//! taken in two stages (section 14, design B; `sunset_k.rs`): two of the
//! three lines of every pair of tuples close into an object of one
//! transfer momentum, built for one time element and read by every k
//! point, and the third line carries the output; the kernel on three k
//! points, `sunset_k_step`, is the reference of the tests. Every term of
//! the vertex is contracted by its tuples, the density direct term and its
//! exchange, `J^2`, `J'^2` and the mixed pairs alike; with one k point the
//! equations are those of the cluster `KanamoriSecondBorn`
//! (`kanamori.rs`). `KPointSecondBorn` delegates its entries to this piece
//! under the lists.
//!
//! *Remarks* : *Cost*
//!
//! The work of a step grows with the square of the number of k points
//! instead of its cube (section 12): `n_k^2` visits of the pairs per k
//! point against `n_k^3` on three k points. The objects live in a
//! scratch of `4 n_k sum n^labels` complex numbers per chunk of blocks,
//! rebuilt for every time element of the chunk, so the numbers do not
//! depend on the chunks; the result differs from the contraction on three
//! k points by the order of the operations alone.
//

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet};
use crate::kernels::{MomentumGrid, SunsetClosed};
use crate::model::{BareVertex, Lattice, Tuple};
use crate::sigma::SolveError;
use crate::sigma::kpoint_hf::Core;

use crate::greens::SPIN;

use crate::driver::{for_chunks_with, n_chunks};
use crate::kernels::clear_step;
use crate::model::index;
use crate::sigma::kanamori::SECOND_ORDER;
use crate::sigma::kpoint_hf::{cell_vertex, check_layout, instantaneous};
use crate::sigma::kpoint_pairs::total;

/// The name of the approximation in the messages.
const NAME: &str = "KPointKanamoriSecondBorn";

/// The second Born self-energy of the lattice in momentum space under the
/// Kanamori lists, the piece of `KPointSecondBorn` of such a lattice.
#[derive(Clone, Debug)]
pub(crate) struct KanamoriBorn {
    /// The shared core.
    core: Core,

    /// The vertex of the cell.
    vertex: BareVertex,

    /// The pairs of the tuples of the vertex and the closed objects they
    /// read (`SunsetClosed`).
    closed: SunsetClosed,

    /// The sums and the differences of the k points of the grid.
    grid: MomentumGrid,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone (allocated at the first entry): with
    /// coincident positions the kernel reads `g` itself (V23 of the v5
    /// plan).
    cell: Option<GreenSet>,

    /// The scratch of the objects, one per chunk of blocks (allocated at
    /// the first entry).
    scratch: Vec<Vec<Complex>>,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara
    /// slot, per `(k, spin)`; recorded for the energy observables.
    sigma_h: Vec<Vec<DenseMat>>,
}

impl KanamoriBorn {
    /// The approximation for `lattice` under the Kanamori lists on a grid
    /// with `nt` real-time steps of `hstep`.
    pub(crate) fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KanamoriBorn {
        assert!(nt >= 1, "{NAME}: at least one real-time step");
        let core = Core::new(lattice);
        let vertex = cell_vertex(lattice, nt, hstep, NAME);
        let n = lattice.n_site_orbitals();
        // the index `2 m + sigma` of the cluster on the spin structure
        // `sigma n + m` of the blocks of the k points
        let stack = |i: usize| (i % SPIN) * n + i / SPIN;
        let tuples: Vec<Tuple> = vertex
            .tuples()
            .iter()
            .map(|t| Tuple {
                a: stack(t.a),
                b: stack(t.b),
                c: stack(t.c),
                d: stack(t.d),
            })
            .collect();
        let closed = SunsetClosed::new(&tuples, n);
        let grid = MomentumGrid::new(
            core.nk(),
            |a, b| total(&core, a, b),
            |a, b| core.difference(a, b),
        );
        KanamoriBorn {
            core,
            vertex,
            closed,
            grid,
            cell: None,
            scratch: Vec::new(),
            sigma_h: vec![vec![DenseMat::zeros(n); SPIN * lattice.nk()]; nt as usize + 2],
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub(crate) fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())][k * SPIN + spin]
    }

    /// The steps `tstps` of a run: the second-order self-energy of every
    /// `(k, spin)` through the closed objects, the restoration of the
    /// gauge, then the instantaneous part of the whole vertex. Every chunk
    /// of blocks builds the objects of a time element in its own scratch
    /// and reads them for each of its blocks: the sum of a block is taken
    /// by one thread in one order.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        check_layout(&self.core, g, NAME);
        let threads = ctx.solver.threads;
        self.core
            .fill_cell_steps(tstps.clone(), threads, g, &mut self.cell, ctx.contour);
        let cell = self.core.cell_view(g, &self.cell);
        let blocks = cell.as_slice();
        let ntau = blocks[0].ntau as i64;
        // the scratch of the objects, one per chunk of blocks
        let chunks = n_chunks(threads, sigma.as_slice().len());
        let length = self.closed.scratch_len(self.grid.nk);
        self.scratch.resize_with(chunks, Vec::new);
        for scratch in &mut self.scratch {
            scratch.resize(length, Complex::ZERO);
        }
        // one weight of a k point in the objects of a time element, one
        // with the remaining lines, the second-order factor with it
        let k_weight = self.core.weight();
        let (object, line) = (
            Complex::new(k_weight, 0.0),
            Complex::new(SECOND_ORDER * k_weight, 0.0),
        );
        let (closed, grid, values) = (&self.closed, &self.grid, self.vertex.values());
        for tstp in tstps {
            for sb in sigma.as_mut_slice() {
                clear_step(tstp, sb);
            }
            for_chunks_with(
                threads,
                sigma.as_mut_slice(),
                &mut self.scratch[..],
                |start, chunk, scratch| {
                    contract(
                        closed,
                        grid,
                        tstp,
                        ntau,
                        start,
                        chunk,
                        blocks,
                        values,
                        object,
                        line,
                        scratch.as_mut_slice(),
                    );
                },
            );
            self.core.restore_step(tstp, threads, sigma);
            instantaneous(
                &self.core,
                Some(&self.vertex),
                ctx,
                tstp,
                g,
                h_eff,
                &mut self.sigma_h,
            );
        }
        Ok(())
    }

    /// The Matsubara entry.
    pub(crate) fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, MATSUBARA..=MATSUBARA, g, sigma, h_eff)
    }

    /// The start-up steps `0..=k`.
    pub(crate) fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, 0..=ctx.order(), g, sigma, h_eff)
    }

    /// A propagation step.
    pub(crate) fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, tstp..=tstp, g, sigma, h_eff)
    }
}

/// Writes the second-order self-energy of the blocks `chunk`, the block
/// `start` the first, at the step `tstp`: for every time element the
/// objects are built in `scratch` for each transfer momentum, with the
/// weight `object` of a k point, then read by every block of the chunk
/// with the weight `line` of its remaining line; at the Matsubara slot
/// the Matsubara blocks alone, otherwise the real-time blocks `(tstp, m)`
/// and the mixing rows.
#[allow(clippy::too_many_arguments)]
fn contract(
    closed: &SunsetClosed,
    grid: &MomentumGrid,
    tstp: i64,
    ntau: i64,
    start: usize,
    chunk: &mut [ContourGreen],
    blocks: &[ContourGreen],
    values: &[Vec<f64>],
    object: Complex,
    line: Complex,
    scratch: &mut [Complex],
) {
    let last = if tstp == MATSUBARA { ntau } else { tstp };
    for m in 0..=last {
        if tstp == MATSUBARA {
            closed.build_mat(m, blocks, grid, object, scratch);
        } else {
            closed.build_real(tstp, m, blocks, grid, object, scratch);
        }
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            if tstp == MATSUBARA {
                closed.contract_mat(m, k, spin, sb, blocks, grid, values, line, scratch);
            } else {
                closed.contract_real(tstp, m, k, spin, sb, blocks, grid, values, line, scratch);
            }
        }
    }
    if tstp == MATSUBARA {
        return;
    }
    for m in 0..=ntau {
        closed.build_mix(tstp, m, blocks, grid, object, scratch);
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            closed.contract_mix(tstp, m, k, spin, sb, blocks, grid, values, line, scratch);
        }
    }
}
