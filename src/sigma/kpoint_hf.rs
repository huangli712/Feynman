//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_hf.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the Hartree-Fock approximation in momentum space and the shared core of the momentum-space approximations
//

//!
//! The Hartree-Fock approximation of the lattice in momentum space
//! (`docs/theory/lattice.md`, section 4) and the pieces every
//! momentum-space approximation shares (`Core`): the lattice with its k
//! vectors, the couplings of a step, the cell densities and the
//! Hartree-Fock blocks of every k point and spin. `kpoint_born2` and
//! `kpoint_gw` add their two-time self-energy to the blocks of `Core`.
//!
//! *Remarks* : *Index*
//!
//! The Green's functions of a k point are two `n_so x n_so` blocks, one
//! per spin (`SpinLayout::Diagonal`); the flat index of a block is
//! `k * 2 + spin`, and so is the index of the blocks `Core` returns.
//!

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::{Contour, ContourGreen, Sign};

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::density_matrix;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, QPointIdx, SpinLayout};
use crate::model::{BareVertex, Coupling, Lattice};
use crate::sigma::kpoint_channel::hartree_onsite;
use crate::sigma::{SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::for_chunks;
use crate::model::index;
use crate::model::lattice_vertex;
use crate::sigma::ladder::{block, block_mut, step_blocks};

/// The shared pieces of the momentum-space approximations.
#[derive(Clone, Debug)]
pub(crate) struct Core {
    /// The lattice.
    lattice: Lattice,

    /// The k vectors, in the order of the k points.
    kvecs: Vec<Vec<f64>>,

    /// The k point `- q` of every `q`.
    opposite: Vec<u32>,

    /// The k point `k - q` of every pair, at `k * nk + q`, when the table
    /// fits in `2^22` entries (`nk <= 2048`); `None` otherwise, the index
    /// is computed from the lattice.
    difference: Option<Vec<u32>>,
}

impl Core {
    /// The core of `lattice`.
    pub(crate) fn new(lattice: &Lattice) -> Core {
        let (nk, grid) = (lattice.nk(), lattice.grid());
        let kvecs = (0..nk).map(|k| lattice.k_point(KPointIdx(k))).collect();
        let opposite: Vec<u32> = (0..nk)
            .map(|q| grid.opposite(QPointIdx(q)).raw() as u32)
            .collect();
        let difference = (nk <= (1 << 11)).then(|| {
            (0..nk)
                .flat_map(|k| {
                    (0..nk).map(move |q| grid.difference(KPointIdx(k), QPointIdx(q)).raw() as u32)
                })
                .collect()
        });
        Core {
            lattice: lattice.clone(),
            kvecs,
            opposite,
            difference,
        }
    }

    /// The lattice.
    pub(crate) fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// Number of k points.
    pub(crate) fn nk(&self) -> usize {
        self.kvecs.len()
    }

    /// The weight of a k point.
    pub(crate) fn weight(&self) -> f64 {
        self.lattice.weight()
    }

    /// The k vector of the k point `k`.
    pub(crate) fn kvec(&self, k: usize) -> &[f64] {
        &self.kvecs[k]
    }

    /// The k point `k - q`.
    pub(crate) fn difference(&self, k: usize, q: usize) -> usize {
        match &self.difference {
            Some(table) => table[k * self.nk() + q] as usize,
            None => self
                .lattice
                .grid()
                .difference(KPointIdx(k), QPointIdx(q))
                .raw(),
        }
    }

    /// The k point `- q`: the partner of the line `G_{k - q}` in the
    /// electron self-energies of the phonon modes (`migdal.md`, section
    /// 4).
    pub(crate) fn opposite(&self, q: usize) -> usize {
        self.opposite[q] as usize
    }

    /// An empty set of the layout of the Green's functions of the solver,
    /// for the step blocks in the cell-periodic gauge.
    pub(crate) fn cell_set(&self, contour: &Contour) -> GreenSet {
        GreenSet::from_fn(
            contour,
            SpinLayout::Diagonal {
                n_orb: self.lattice.n_site_orbitals(),
            },
            self.nk(),
            |c, _, _| ContourGreen::new(c, Sign::Fermi, Complex::ZERO),
        )
    }

    /// Writes the step `tstp` of `g` into `out` in the cell-periodic
    /// gauge, `e^{i k . (tau_a - tau_b)} G^{a b}_k` element by element: the
    /// gauge in which the blocks are periodic in `k`, so that a momentum
    /// sum over the folded difference `k - q` is the Fourier transform of
    /// an elementwise product in real space (trivial for one site per
    /// cell).
    pub(crate) fn cell_periodic_step(
        &self,
        tstp: i64,
        threads: usize,
        g: &GreenSet,
        out: &mut GreenSet,
    ) {
        let s = self.lattice.n_site_orbitals();
        let gs = g.as_slice();
        for_chunks(threads, out.as_mut_slice(), |start, chunk| {
            for (i, dst) in chunk.iter_mut().enumerate() {
                let phase = self.cell_phase((start + i) / SPIN);
                let src = &gs[start + i];
                for (c, j, _, _) in step_blocks(tstp, src, 0) {
                    let (x, y) = (block(src, c, j), block_mut(dst, c, j));
                    for a in 0..s {
                        for b in 0..s {
                            y[a * s + b] = phase.get(a, b) * x[a * s + b];
                        }
                    }
                }
            }
        });
    }

    /// Whether the cell-periodic gauge is the identity: every site of
    /// the basis at the position of the first one, so the phase of every
    /// k point is `1`.
    pub(crate) fn gauge_is_identity(&self) -> bool {
        let tau = self.lattice.basis();
        tau.iter().all(|t| t == &tau[0])
    }

    /// Writes the steps `tstps` of `g` into the cell-periodic copy `cell`
    /// of an approximation, allocated when it is absent; nothing is
    /// written when the gauge is the identity, where the approximation
    /// reads `g` itself through `cell_view` (V23 of the v5 plan: no copy
    /// is allocated then).
    pub(crate) fn fill_cell_steps(
        &self,
        tstps: RangeInclusive<i64>,
        threads: usize,
        g: &GreenSet,
        cell: &mut Option<GreenSet>,
        contour: &Contour,
    ) {
        if !self.gauge_is_identity() {
            let cell = cell.get_or_insert_with(|| self.cell_set(contour));
            for tstp in tstps {
                self.cell_periodic_step(tstp, threads, g, cell);
            }
        }
    }

    /// The steps of `g` in the cell-periodic gauge: `g` itself when the
    /// gauge is the identity, the copy of the approximation otherwise.
    pub(crate) fn cell_view<'a>(
        &self,
        g: &'a GreenSet,
        cell: &'a Option<GreenSet>,
    ) -> &'a GreenSet {
        if self.gauge_is_identity() {
            g
        } else {
            cell.as_ref().expect("the cell-periodic copy is allocated")
        }
    }

    /// Scales the step `tstp` of every block of `sigma` by the inverse
    /// cell-periodic phases, back into the gauge of the solver.
    pub(crate) fn restore_step(&self, tstp: i64, threads: usize, sigma: &mut GreenSet) {
        let s = self.lattice.n_site_orbitals();
        for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
            for (i, dst) in chunk.iter_mut().enumerate() {
                let phase = self.cell_phase((start + i) / SPIN);
                for (c, j, _, _) in step_blocks(tstp, dst, 0) {
                    let y = block_mut(dst, c, j);
                    for a in 0..s {
                        for b in 0..s {
                            y[a * s + b] = phase.get(a, b).conj() * y[a * s + b];
                        }
                    }
                }
            }
        });
    }

    /// The phases `e^{i k . (tau_a - tau_b)}` of the k point `k` on the
    /// site-orbitals, `tau_a` the position of the site of the site-orbital
    /// `a` (`alpha n_o + m`): the orbitals of one site share their phase.
    fn cell_phase(&self, k: usize) -> DenseMat {
        let (tau, kv) = (self.lattice.basis(), self.kvec(k));
        let n_orb = self.lattice.n_orb();
        let s = self.lattice.n_site_orbitals();
        let mut p = DenseMat::zeros(s);
        for a in 0..s {
            for b in 0..s {
                let theta: f64 = kv
                    .iter()
                    .zip(tau[a / n_orb].iter().zip(tau[b / n_orb].iter()))
                    .map(|(x, (ta, tb))| x * (ta - tb))
                    .sum();
                p.set(a, b, Complex::new(theta.cos(), theta.sin()));
            }
        }
        p
    }

    /// The couplings of the library step `tstp`: the initial values in
    /// the Matsubara slot, otherwise the values at `tstp h`.
    pub(crate) fn at(&self, tstp: i64, h: f64) -> impl Fn(&Coupling) -> f64 + '_ {
        move |c: &Coupling| {
            if tstp == MATSUBARA {
                c.initial()
            } else {
                c.value(tstp as f64 * h)
            }
        }
    }

    /// `V(q)` of every k point at the step `tstp`.
    pub(crate) fn v_all(&self, tstp: i64, h: f64) -> Vec<DenseMat> {
        let at = self.at(tstp, h);
        self.kvecs
            .iter()
            .map(|q| self.lattice.v_q(q, &at))
            .collect()
    }

    /// The density matrices of every `(k, spin)` of the step `tstp` of
    /// `g`.
    pub(crate) fn rho_all(&self, threads: usize, g: &GreenSet, tstp: i64) -> Vec<DenseMat> {
        let gs = g.as_slice();
        let mut rho = vec![DenseMat::zeros(self.lattice.n_site_orbitals()); SPIN * self.nk()];
        for_chunks(threads, rho.as_mut_slice(), |start, chunk| {
            for (r, gb) in chunk.iter_mut().zip(gs[start..].iter()) {
                *r = density_matrix(gb, tstp);
            }
        });
        rho
    }

    /// The cell densities `n_sigma = sum_k w_k rho_{k sigma}` of the
    /// density matrices of every `(k, spin)`.
    pub(crate) fn densities(&self, rho: &[DenseMat]) -> [DenseMat; SPIN] {
        let s = self.lattice.n_site_orbitals();
        let mut n = [DenseMat::zeros(s), DenseMat::zeros(s)];
        let w = self.weight();
        for k in 0..self.nk() {
            for spin in 0..SPIN {
                let rho_k = &rho[k * SPIN + spin];
                for a in 0..s {
                    for b in 0..s {
                        let x = n[spin].get(a, b) + rho_k.get(a, b).scale(w);
                        n[spin].set(a, b, x);
                    }
                }
            }
        }
        n
    }

    /// The Hartree-Fock blocks `Sigma^H + Sigma^F_k` of every `(k, spin)`
    /// of the step `tstp` (section 4 of the theory document), from the
    /// density matrices `rho[k * 2 + spin]` and the cell densities `n`: the
    /// Hartree field is diagonal in the site-orbitals, the Fock term
    /// `- sum_q w_q V_ab(q) rho~_ab(k - q)` is taken in the cell-periodic
    /// gauge and transformed back by the inverse phases.
    pub(crate) fn hartree_fock(
        &self,
        tstp: i64,
        h: f64,
        threads: usize,
        rho: &[DenseMat],
        n: &[DenseMat; SPIN],
    ) -> Vec<DenseMat> {
        let s = self.lattice.n_site_orbitals();
        let t = tstp as f64 * h;
        let u = |a: usize| {
            if tstp == MATSUBARA {
                self.lattice.u_initial(a)
            } else {
                self.lattice.u_at(a, t)
            }
        };
        let at = self.at(tstp, h);
        let v0 = self.lattice.v_q(&vec![0.0; self.lattice.dim()], at);
        let v = self.v_all(tstp, h);
        let phases: Vec<DenseMat> = (0..self.nk()).map(|k| self.cell_phase(k)).collect();
        let w = self.weight();
        let mut out = vec![DenseMat::zeros(s); SPIN * self.nk()];
        for_chunks(threads, out.as_mut_slice(), |start, chunk| {
            for (i, block) in chunk.iter_mut().enumerate() {
                let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
                // the Hartree field: U_a n_{-sigma, a} + sum_b V_ab(0) n_b
                for a in 0..s {
                    let mut field = u(a) * n[1 - spin].get(a, a).re;
                    for b in 0..s {
                        field += v0.get(a, b).re * (n[0].get(b, b).re + n[1].get(b, b).re);
                    }
                    block.set(a, a, Complex::new(field, 0.0));
                }
                // the Fock term: -sum_q w_q V_ab(q) rho~_ab(k - q, sigma)
                // with rho~_ab = e^{i (k - q) . (tau_a - tau_b)} rho_ab the
                // cell-periodic density, in its hermitian part (the density
                // of an iterate is hermitian to the accuracy of the iterate
                // only, and the blocks of `h_eff` must be hermitian at every
                // iteration), back to the gauge of the solver by
                // e^{-i k . (tau_a - tau_b)}
                for (q, vq) in v.iter().enumerate() {
                    let kq = self.difference(k, q);
                    let (rho_kq, phase) = (&rho[kq * SPIN + spin], &phases[kq]);
                    for a in 0..s {
                        for b in 0..s {
                            let cell = phase.get(a, b) * rho_kq.get(a, b);
                            let swap = phase.get(b, a) * rho_kq.get(b, a);
                            let herm = (cell + swap.conj()).scale(0.5);
                            let fock = Complex::new(-w, 0.0) * vq.get(a, b) * herm;
                            let x = block.get(a, b) + phases[k].get(a, b).conj() * fock;
                            block.set(a, b, x);
                        }
                    }
                }
            }
        });
        out
    }

    /// The Hartree-Fock blocks of every `(k, spin)` of the step `tstp`
    /// of `g`, and the density matrices they were built from.
    pub(crate) fn hartree_fock_of_step(
        &self,
        ctx: &SolverContext,
        g: &GreenSet,
        tstp: i64,
    ) -> (Vec<DenseMat>, Vec<DenseMat>) {
        let threads = ctx.solver.threads;
        let rho = self.rho_all(threads, g, tstp);
        let n = self.densities(&rho);
        (self.hartree_fock(tstp, ctx.hstep(), threads, &rho, &n), rho)
    }

    /// The Hartree-Fock blocks of every `(k, spin)` of the step `tstp` of
    /// `g` and the density matrices they were built from: those of the
    /// whole Kanamori vertex under a `vertex` of the lists
    /// (`kanamori_hartree_fock`), otherwise those of the on-site `U` and
    /// the bonds.
    pub(crate) fn blocks_of_step(
        &self,
        vertex: Option<&BareVertex>,
        ctx: &SolverContext,
        g: &GreenSet,
        tstp: i64,
    ) -> (Vec<DenseMat>, Vec<DenseMat>) {
        let threads = ctx.solver.threads;
        let rho = self.rho_all(threads, g, tstp);
        let blocks = match vertex {
            Some(vertex) => self.kanamori_hartree_fock(vertex, tstp, threads, &rho),
            None => {
                let n = self.densities(&rho);
                self.hartree_fock(tstp, ctx.hstep(), threads, &rho, &n)
            }
        };
        (blocks, rho)
    }

    /// The Hartree-Fock blocks of the whole Kanamori vertex of every
    /// `(k, spin)` of the step `tstp` (`docs/theory/kpoint-kanamori.md`,
    /// section 10) from the density matrices `rho[k * 2 + spin]`: the cell
    /// density matrices in the cell-periodic gauge,
    /// `rho~_ab = e^{i k . (tau_a - tau_b)} rho_ab`, summed over the k
    /// points; the contraction `BareVertex::hartree_fock` on the
    /// spin-orbitals `2 m + sigma` of the cell, the same block at every k
    /// point; back to the gauge of the solver by the conjugate phases, as
    /// the Fock term of `hartree_fock` does.
    pub(crate) fn kanamori_hartree_fock(
        &self,
        vertex: &BareVertex,
        tstp: i64,
        threads: usize,
        rho: &[DenseMat],
    ) -> Vec<DenseMat> {
        let (s, nk) = (self.lattice.n_site_orbitals(), self.nk());
        let phases: Vec<DenseMat> = (0..nk).map(|k| self.cell_phase(k)).collect();
        let w = self.weight();
        let mut cell = DenseMat::zeros(SPIN * s);
        for k in 0..nk {
            for spin in 0..SPIN {
                let (r, p) = (&rho[k * SPIN + spin], &phases[k]);
                for a in 0..s {
                    for b in 0..s {
                        let x = p.get(a, b) * r.get(a, b).scale(w);
                        let (i, j) = (SPIN * a + spin, SPIN * b + spin);
                        cell.set(i, j, cell.get(i, j) + x);
                    }
                }
            }
        }
        let sigma = vertex.hartree_fock(tstp, &cell);
        let mut out = vec![DenseMat::zeros(s); SPIN * nk];
        for_chunks(threads, out.as_mut_slice(), |start, chunk| {
            for (i, block) in chunk.iter_mut().enumerate() {
                let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
                for a in 0..s {
                    for b in 0..s {
                        let x = phases[k].get(a, b).conj()
                            * sigma.get(SPIN * a + spin, SPIN * b + spin);
                        block.set(a, b, x);
                    }
                }
            }
        });
        out
    }
}

/// The Hartree-Fock approximation of the lattice in momentum space.
#[derive(Clone, Debug)]
pub struct KPointHartreeFock {
    /// The shared core.
    core: Core,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara slot,
    /// per `(k, spin)`.
    sigma: Vec<Vec<DenseMat>>,

    /// `E_U` of the library steps `0..=nt`, then the Matsubara slot, of a
    /// run that resolves the channel (`docs/theory/channels.md`);
    /// `None` otherwise.
    energy: Option<Vec<f64>>,

    /// The vertex of the cell under the Kanamori lists of the lattice
    /// (`docs/theory/kpoint-kanamori.md`), built at the first entry;
    /// `None` for a density-density lattice.
    kanamori: Option<BareVertex>,
}

impl KPointHartreeFock {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps.
    pub fn new(lattice: &Lattice, nt: i64) -> KPointHartreeFock {
        assert!(nt >= 1, "KPointHartreeFock: at least one real-time step");
        let s = lattice.n_site_orbitals();
        KPointHartreeFock {
            core: Core::new(lattice),
            sigma: vec![vec![DenseMat::zeros(s); SPIN * lattice.nk()]; nt as usize + 2],
            energy: None,
            kanamori: None,
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        &self.sigma[index(tstp, self.sigma.len())][k * SPIN + spin]
    }

    /// Writes the Hartree-Fock blocks of the step into `h_eff`, records
    /// them and zeroes `sigma`.
    fn write(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
        tstp: i64,
    ) -> Result<(), SolveError> {
        check_layout(&self.core, g, "KPointHartreeFock");
        // the vertex of the Kanamori lists is built at the first entry,
        // where the step of the grid is known
        if self.kanamori.is_none() && self.core.lattice().has_kanamori() {
            let lattice = self.core.lattice();
            self.kanamori = Some(cell_vertex(
                lattice,
                ctx.contour.nt,
                ctx.hstep(),
                "KPointHartreeFock",
            ));
        }
        let (blocks, rho) = self
            .core
            .blocks_of_step(self.kanamori.as_ref(), ctx, g, tstp);
        add_blocks(h_eff, &blocks, tstp);
        // the channel of the interaction energy: the Hartree-Fock part
        // alone
        if let Some(energy) = self.energy.as_mut() {
            let n = self.core.densities(&rho);
            let i = index(tstp, energy.len());
            energy[i] = hartree_onsite(&self.core, ctx, tstp, &n);
        }
        let i = index(tstp, self.sigma.len());
        self.sigma[i] = blocks;
        for sb in sigma.iter_mut() {
            sb.set_zero();
        }
        Ok(())
    }
}

impl SelfEnergy for KPointHartreeFock {
    fn name(&self) -> &'static str {
        "hf (k)"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, g, sigma, h_eff, MATSUBARA)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        for tstp in 0..=ctx.order() {
            self.write(ctx, g, sigma, h_eff, tstp)?;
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
        self.write(ctx, g, sigma, h_eff, tstp)
    }

    fn resolve_channels(&mut self) {
        if self.core.lattice().has_v() {
            self.energy
                .get_or_insert_with(|| vec![0.0; self.sigma.len()]);
        }
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        self.energy.as_deref()
    }

    fn reset(&mut self) {}
}

/// The vertex of the cell of `lattice` under its Kanamori lists
/// (`docs/theory/kpoint-kanamori.md`, section 1), `None` for a
/// density-density lattice.
pub(crate) fn kanamori_vertex(
    lattice: &Lattice,
    nt: i64,
    hstep: f64,
    name: &str,
) -> Option<BareVertex> {
    lattice
        .has_kanamori()
        .then(|| cell_vertex(lattice, nt, hstep, name))
}

/// The vertex of the cell of `lattice` (`Lattice::cell`), with or
/// without the Kanamori lists. The cell must fit a cluster: a larger one
/// panics (library API, the configuration refuses it).
pub(crate) fn cell_vertex(lattice: &Lattice, nt: i64, hstep: f64, name: &str) -> BareVertex {
    lattice_vertex(lattice, nt, hstep)
        .unwrap_or_else(|error| panic!("{name}: the cell of the lattice is not a cluster: {error}"))
}

/// Adds the blocks of every `(k, spin)` to `h_eff[tstp]`.
pub(crate) fn add_blocks(h_eff: &mut HamiltonianSet, blocks: &[DenseMat], tstp: i64) {
    for (hb, s) in h_eff.iter_mut().zip(blocks) {
        for (x, y) in hb.block_mut(tstp).iter_mut().zip(s.raw()) {
            *x += *y;
        }
    }
}

/// The instantaneous part of a step of an approximation with the
/// Hartree-Fock block only (GW, the ladders): the blocks of every
/// `(k, spin)` into `h_eff[tstp]` and the record `sigma_h` (the library
/// steps `0..=nt`, then the Matsubara slot); under the Kanamori lists the
/// blocks of the whole vertex (`kanamori_vertex`).
pub(crate) fn instantaneous(
    core: &Core,
    kanamori: Option<&BareVertex>,
    ctx: &SolverContext,
    tstp: i64,
    g: &GreenSet,
    h_eff: &mut HamiltonianSet,
    sigma_h: &mut [Vec<DenseMat>],
) {
    let (blocks, _) = core.blocks_of_step(kanamori, ctx, g, tstp);
    add_blocks(h_eff, &blocks, tstp);
    let i = index(tstp, sigma_h.len());
    sigma_h[i] = blocks;
}

/// Checks that `g` carries the layout of the lattice: two `n_so x n_so`
/// blocks per k point, one per spin; panics otherwise (library API).
pub(crate) fn check_layout(core: &Core, g: &GreenSet, name: &str) {
    assert!(
        g.layout()
            == (SpinLayout::Diagonal {
                n_orb: core.lattice().n_site_orbitals(),
            })
            && g.n_points() == core.nk(),
        "{name}: the Green's functions must be two n_so x n_so blocks per k point of the lattice"
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::Term;

    /// The Hartree-Fock block of the Kanamori vertex on a cell of two
    /// orbitals with a density matrix of complex elements is the formula
    /// of `docs/theory/kanamori.md`, section 3: the Fock term takes the
    /// density in the orientation of the self-energy, the spin flip
    /// `J rho_{(m down)(m' down)}` and the pair hopping
    /// `J' rho_{(m' down)(m down)}` theirs
    /// (`docs/theory/kpoint-kanamori.md`, section 10, R34 of the v5 plan).
    #[test]
    fn kanamori_hartree_fock_is_the_formula_of_the_cluster() {
        let lattice = Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0]],
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(2.0); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(0.3); 2],
            vec![Coupling::constant(1.2); 2],
        )
        .unwrap()
        .with_pair_hopping(vec![Coupling::constant(0.2); 2], vec![])
        .unwrap();
        let vertex = cell_vertex(&lattice, 1, 0.1, "test");
        let core = Core::new(&lattice);
        // hermitian density matrices `rho_ab = < c^dag_b c_a >` of complex
        // elements, per spin
        let rho = [
            DenseMat::from_slice(
                2,
                2,
                &[
                    Complex::new(0.7, 0.0),
                    Complex::new(0.0, 0.37),
                    Complex::new(0.0, -0.37),
                    Complex::new(0.4, 0.0),
                ],
            ),
            DenseMat::from_slice(
                2,
                2,
                &[
                    Complex::new(0.6, 0.0),
                    Complex::new(0.0, -0.74),
                    Complex::new(0.0, 0.74),
                    Complex::new(0.5, 0.0),
                ],
            ),
        ];
        let blocks = core.kanamori_hartree_fock(&vertex, MATSUBARA, 1, &rho);
        let (ru, rd) = (&rho[0], &rho[1]);
        let (u, up, j, jp) = (2.0, 1.2, 0.3, 0.2);
        // `(up 0, up 0)`: the Hartree field of the three densities
        let diagonal = Complex::new(
            u * rd.get(0, 0).re + up * rd.get(1, 1).re + (up - j) * ru.get(1, 1).re,
            0.0,
        );
        // `(up 0, up 1)`: the Fock term, the pair hopping, the spin flip
        let off = ru.get(0, 1).scale(j - up) + rd.get(1, 0).scale(jp) + rd.get(0, 1).scale(j);
        for (got, expected) in [(blocks[0].get(0, 0), diagonal), (blocks[0].get(0, 1), off)] {
            assert!(
                (got.re - expected.re).abs() < 1e-13 && (got.im - expected.im).abs() < 1e-13,
                "{} + {} i against {} + {} i",
                got.re,
                got.im,
                expected.re,
                expected.im
            );
        }
        // the transposed density of the Fock term would give another element
        let transposed =
            ru.get(1, 0).scale(j - up) + rd.get(1, 0).scale(jp) + rd.get(0, 1).scale(j);
        assert!((transposed.im - off.im).abs() > 1e-2);
        // so would the spin flip and the pair hopping exchanged
        let exchanged = ru.get(0, 1).scale(j - up) + rd.get(1, 0).scale(j) + rd.get(0, 1).scale(jp);
        assert!((exchanged.im - off.im).abs() > 1e-2);
    }

    /// A lattice with the k grid `dims`, one site with one orbital and
    /// the nearest-neighbour hopping `-1` along every axis.
    fn lattice(dims: Vec<usize>) -> Lattice {
        let dim = dims.len();
        let vectors: Vec<Vec<f64>> = (0..dim)
            .map(|i| (0..dim).map(|j| f64::from(i == j)).collect())
            .collect();
        Lattice::new(
            dims,
            vectors,
            vec![vec![0.0; dim]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1; dim],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The k point `k - q` by the formulas of the grid: the multi-indices
    /// and the folded index.
    fn reference(lattice: &Lattice, k: usize, q: usize) -> usize {
        let grid = lattice.grid();
        let minus: Vec<i64> = grid
            .multi(KPointIdx(k))
            .iter()
            .zip(grid.multi(KPointIdx(q)))
            .map(|(a, b)| a - b)
            .collect();
        grid.index(&minus).raw()
    }

    /// Case D1 (V4d of the v4 plan): the cached indices of the core equal
    /// the formulas of the grid on several grids, `k - q` for every pair
    /// and `-q` for every `q`, with the table (`nk <= 2048`) and without
    /// it (`nk = 2049`); `multi_into` writes what `multi` returns.
    #[test]
    fn cached_indices_equal_the_formulas_of_the_grid() {
        for dims in [
            vec![1],
            vec![4],
            vec![4, 4],
            vec![2, 3, 4],
            vec![5, 7],
            vec![3, 3, 3, 3],
        ] {
            let lattice = lattice(dims.clone());
            let core = Core::new(&lattice);
            assert!(core.difference.is_some(), "{dims:?}");
            let nk = lattice.nk();
            for k in 0..nk {
                for q in 0..nk {
                    assert_eq!(
                        core.difference(k, q),
                        reference(&lattice, k, q),
                        "{dims:?}: {k} {q}"
                    );
                }
            }
            for q in 0..nk {
                assert_eq!(core.opposite(q), reference(&lattice, 0, q), "{dims:?}: {q}");
            }
        }

        // beyond the table the index comes from the lattice
        let big = lattice(vec![2049]);
        let core = Core::new(&big);
        assert!(core.difference.is_none());
        for (k, q) in [(0, 0), (0, 1), (1, 0), (7, 2000), (2048, 2048)] {
            assert_eq!(core.difference(k, q), reference(&big, k, q), "{k} {q}");
        }

        // `multi_into` writes what `multi` returns
        let grid = lattice(vec![2, 3, 4]).grid().clone();
        let mut out = vec![0i64; grid.dims().len()];
        for idx in 0..grid.len() {
            grid.multi_into(KPointIdx(idx), &mut out);
            assert_eq!(out, grid.multi(KPointIdx(idx)));
        }
    }
}
