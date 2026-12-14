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
//! instantaneous part is the Hartree-Fock block of `kpoint_hf`. With
//! non-local bonds the vertex `V(q, t) + U(t) delta_{sigma, -sigma'}`
//! carries the bonds between every pair of spins,
//!
//! ```math
//! W^{tau sigma}_q(1, 2) = sum_b [V(q, 1) + U(1) delta_{tau, -b}] P^b_q(1, 2) [V(q, 2) + U(2) delta_{b, -sigma}],
//! Sigma^{(2), a b}_{k sigma}(1, 2) = i sum_q w_q G^{a b}_{k - q, sigma}(1, 2) W^{sigma sigma, a b}_q(1, 2) - E^{a b}_{k sigma}(1, 2),
//! E^{a b}_{k sigma}(1, 2) = sum_{c, d} sum_{k_1, k_2} w_{k_1} w_{k_2} V^{a c}(k - k_1, 1) V^{b d}(k_2 - k, 2) G^{a d}_{k_1 sigma}(1, 2) G^{c b}_{k_2 sigma}(1, 2) G^{d c}_{k_1 + k_2 - k, sigma}(2, 1),
//! ```
//!
//! the exchange term vanishing with `V` (the on-site `U` couples
//! opposite spins only).
//!
//! *Remarks* : *Workspace*
//!
//! The polarization of a step is written and read within that step
//! alone: it is a buffer of the chunk of k points, and the lines of the
//! step are kept per k point and spin for the contraction, which sums
//! over `q` and reads every k point (V23b of the v5 plan). Without bonds
//! the set of the spin `sigma` holds `W^{(2), -sigma}` after the vertex
//! scaling in place. With bonds the polarization stays unscaled and the
//! screened `W^{sigma sigma}` are built from it in the same pass: the
//! external line is spin-diagonal, so the blocks of two different spins
//! are never read and are not built (V23 of the v5 plan).
//!

use std::array::from_fn;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign};

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx};
use crate::kernels::{Pair, StepLines};
use crate::model::Lattice;
use crate::sigma::kpoint_hf::Core;
use crate::sigma::kpoint_kanamori::KanamoriBorn;
use crate::sigma::{SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::{for_chunks, for_chunks_with, n_chunks};
use crate::kernels::{bubble1_step, bubble2_lines_of, clear_step, exchange_with};
use crate::model::index;
use crate::sigma::kpoint_channel::Tagged;
use crate::sigma::kpoint_hf::{add_blocks, check_layout};
use crate::sigma::kpoint_pairs::{bond_vertex, total};
use crate::sigma::ladder::{block, block_mut, step_blocks};

/// The second Born approximation of the lattice in momentum space.
#[derive(Clone, Debug)]
pub struct KPointSecondBorn {
    /// The shared core.
    core: Core,

    /// The on-site `U` of the library steps `0..=nt`, then the initial
    /// values, per site-orbital.
    u: Vec<Vec<f64>>,

    /// The lines of the step of the bosonic sets per k point and spin,
    /// the spin set following the k point: the vertex-scaled polarization
    /// without bonds, the screened interaction with them; allocated at
    /// the first entry (V23b of the v5 plan).
    lines: Option<Vec<StepLines>>,

    /// The tools of every chunk of k points; allocated at the first
    /// entry.
    tools: Option<Vec<Tools>>,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone (allocated at the first entry): with
    /// coincident positions the approximation reads `g` itself (V23 of
    /// the v5 plan).
    cell: Option<GreenSet>,

    /// The orbital pairs of the polarization.
    polarization: Vec<Pair>,

    /// The orbital pairs of the self-energy contraction.
    contraction: Vec<Pair>,

    /// The bond terms; `Some` for a lattice with non-local bonds.
    bonds: Option<Bonds>,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara
    /// slot, per `(k, spin)`; recorded for the energy observables.
    sigma_h: Vec<Vec<DenseMat>>,

    /// Whether the run asked for the channel
    /// (`SelfEnergy::resolve_channels`).
    resolved: bool,

    /// The tagged self-energies and `E_U`; allocated at the first entry
    /// of a run that resolves the channel.
    tagged: Option<Tagged>,

    /// The lines of the step of the tagged screened interactions, the
    /// left and the right, per `(q, spin)`; with the channel alone.
    tagged_lines: Option<[Vec<StepLines>; 2]>,

    /// The tuple contraction of the Kanamori lists
    /// (`docs/theory/kpoint-kanamori.md`, section 4), to which the entries
    /// delegate; `Some` under the lists.
    kanamori: Option<Box<KanamoriBorn>>,
}

/// The tools of one chunk of k points (V23b of the v5 plan): the
/// polarization of the step, and with bonds the screened interaction of
/// the step, per spin; every k point of the chunk reuses them.
#[derive(Clone, Debug)]
struct Tools {
    /// The polarizations `P^sigma` of the step.
    polarization: [ContourGreen; SPIN],

    /// The screened interactions `W^{sigma sigma}` of the step, with
    /// bonds alone.
    screened: Option<[ContourGreen; SPIN]>,

    /// The tagged screened interactions of the step, the vertex replaced
    /// by its on-site part at the left and at the right; with the channel
    /// resolved alone.
    tagged: Option<[[ContourGreen; SPIN]; 2]>,
}

impl Tools {
    /// The tools of a solve on the grid of `ctx`, with the screened
    /// blocks for a lattice with bonds alone.
    fn new(ctx: &SolverContext, core: &Core, bonds: bool, channel: bool) -> Tools {
        let n = core.lattice().n_site_orbitals();
        // the grid of the solver with the block of the site-orbitals
        let block = Contour::new(
            ctx.contour.nt,
            ctx.contour.ntau,
            n as i64,
            n as i64,
            ctx.contour.tmax(),
            ctx.contour.beta,
        );
        let set = |_: usize| ContourGreen::new(&block, Sign::Bose, Complex::ZERO);
        Tools {
            polarization: from_fn(set),
            screened: bonds.then(|| from_fn(set)),
            tagged: if channel {
                Some([(); 2].map(|()| from_fn(set)))
            } else {
                None
            },
        }
    }
}

impl KPointSecondBorn {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps of `hstep`: the on-site `U` alone or with the bonds of a
    /// non-local `V`.
    pub fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KPointSecondBorn {
        assert!(nt >= 1, "KPointSecondBorn: at least one real-time step");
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
            lines: None,
            tools: None,
            cell: None,
            polarization,
            contraction,
            bonds: lattice.has_v().then(|| Bonds::new(lattice, nt, hstep)),
            resolved: false,
            tagged: None,
            tagged_lines: None,
            kanamori: lattice
                .has_kanamori()
                .then(|| Box::new(KanamoriBorn::new(lattice, nt, hstep))),
            sigma_h: vec![vec![DenseMat::zeros(s); SPIN * lattice.nk()]; nt as usize + 2],
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        if let Some(kanamori) = &self.kanamori {
            return kanamori.sigma_at(tstp, k, spin);
        }
        &self.sigma_h[index(tstp, self.sigma_h.len())][k * SPIN + spin]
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
        self.allocate(ctx, g);
        self.evaluate(ctx, tstp, g, sigma, h_eff)?;
        self.add_channel_energies(ctx, tstp..=tstp, g);
        Ok(())
    }

    /// Allocates the lines and the tools at the first entry.
    fn allocate(&mut self, ctx: &SolverContext, g: &GreenSet) {
        if self.lines.is_none() {
            let nk = self.core.nk();
            let channel = self.resolved && self.bonds.is_some();
            self.tagged = channel.then(|| Tagged::new(ctx, g));
            self.tagged_lines = channel
                .then(|| [(); 2].map(|()| (0..SPIN * nk).map(|_| StepLines::new()).collect()));
            let lines = (0..SPIN * nk)
                .map(|_| StepLines::new())
                .collect::<Vec<StepLines>>();
            let tools = (0..n_chunks(ctx.solver.threads, nk))
                .map(|_| Tools::new(ctx, &self.core, self.bonds.is_some(), self.resolved))
                .collect::<Vec<Tools>>();
            self.lines = Some(lines);
            self.tools = Some(tools);
        }
    }

    /// The polarization of the step `tstp`, the screening and the
    /// self-energy (the vertex scaling in place without bonds, the bond
    /// terms otherwise), then the restoration of the gauge and the
    /// instantaneous part.
    fn evaluate(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        let KPointSecondBorn {
            core,
            u,
            lines,
            tools,
            cell,
            polarization,
            contraction,
            tagged,
            tagged_lines,
            resolved: _,
            sigma_h,
            bonds,
            kanamori: _,
        } = self;
        let threads = ctx.solver.threads;
        let lines = lines.as_mut().expect("the lines are allocated");
        let tools = tools.as_mut().expect("the tools are allocated");
        core.fill_cell_steps(tstp..=tstp, threads, g, cell, ctx.contour);
        let cell = core.cell_view(g, cell);
        polarize(
            tstp,
            threads,
            core,
            u,
            polarization,
            cell,
            bonds.as_ref(),
            lines,
            tagged_lines.as_mut(),
            tools,
        );
        match bonds.as_mut() {
            Some(b) => {
                contract_bonds(tstp, threads, core, contraction, cell, sigma, lines);
                exchange_bonds(tstp, threads, core, cell, sigma, b);
            }
            None => contract(tstp, threads, core, contraction, cell, sigma, lines),
        }
        core.restore_step(tstp, threads, sigma);
        let (blocks, _) = core.hartree_fock_of_step(ctx, g, tstp);
        add_blocks(h_eff, &blocks, tstp);
        let i = index(tstp, sigma_h.len());
        sigma_h[i] = blocks;
        // the channel of the interaction energy: the two tagged
        // self-energies, the gauge of the solver restored, and the
        // Hartree-Fock part
        if let Some(tagged) = tagged.as_mut() {
            let tagged_lines = tagged_lines
                .as_mut()
                .expect("the tagged lines are allocated with the channel");
            tagged.tag(core, threads, tstp, |side, set| {
                contract_bonds(
                    tstp,
                    threads,
                    core,
                    contraction,
                    cell,
                    set,
                    &tagged_lines[side],
                )
            });
            tagged.write_hartree_fock(core, ctx, tstp, g);
        }
        Ok(())
    }
    /// The Galitskii terms of the tagged pair added to `E_U` of the
    /// steps `tstps` (`docs/theory/channels.md`, section 5); nothing for
    /// a run that does not resolve the channel.
    fn add_channel_energies(
        &mut self,
        ctx: &SolverContext,
        tstps: std::ops::RangeInclusive<i64>,
        g: &GreenSet,
    ) {
        if let Some(tagged) = self.tagged.as_mut() {
            for tstp in tstps {
                tagged.add_correlation(ctx, &self.core, tstp, g);
            }
        }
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
        if let Some(kanamori) = &mut self.kanamori {
            return kanamori.matsubara(ctx, g, sigma, h_eff);
        }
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
        if let Some(kanamori) = &mut self.kanamori {
            return kanamori.start(ctx, g, sigma, h_eff);
        }
        self.allocate(ctx, g);
        for tstp in 0..=ctx.order() {
            self.evaluate(ctx, tstp, g, sigma, h_eff)?;
        }
        self.add_channel_energies(ctx, 0..=ctx.order(), g);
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
        if let Some(kanamori) = &mut self.kanamori {
            return kanamori.step(ctx, tstp, g, sigma, h_eff);
        }
        self.write_one(ctx, tstp, g, sigma, h_eff)
    }

    fn resolve_channels(&mut self) {
        self.resolved = self.bonds.is_some();
    }

    fn hubbard_channel(&self) -> Option<&[f64]> {
        self.tagged.as_ref().map(Tagged::energy)
    }

    fn reset(&mut self) {}
}

/// The polarization of every k point and spin on the step `tstp`:
/// `sets[sigma][q] = P^sigma_q = -i sum_k w_k G_{k, sigma}(1, 2) G_{k - q, sigma}(2, 1)`,
/// then the vertex scaling in place, so that the set of the spin `sigma`
/// holds `W^{(2), -sigma}`; with bonds the scaling is the unit and the
/// screened interaction of every spin is built from the raw polarization
/// in the same pass. The lines of the step are kept per k point and spin.
#[allow(clippy::too_many_arguments)]
fn polarize(
    tstp: i64,
    threads: usize,
    core: &Core,
    u: &[Vec<f64>],
    pairs: &[Pair],
    g: &GreenSet,
    bonds: Option<&Bonds>,
    lines: &mut [StepLines],
    tagged: Option<&mut [Vec<StepLines>; 2]>,
    tools: &mut [Tools],
) {
    let (nk, w) = (core.nk(), core.weight());
    // without bonds the polarization is scaled in place; with bonds it
    // stays raw (the unit record) and the screening follows
    let scale = bonds.map_or(u, |b| &b.ones[..]);
    // the k points `q` in parallel, with the tools of the chunk; the sum
    // over `k` stays in order
    // the tagged lines of every k point: none for a run that does not
    // resolve the channel
    let tagged: Vec<Option<(&mut [StepLines], &mut [StepLines])>> = match tagged {
        Some(tagged) => {
            let [left, right] = tagged.each_mut();
            left.chunks_mut(SPIN)
                .zip(right.chunks_mut(SPIN))
                .map(Some)
                .collect()
        }
        None => (0..nk).map(|_| None).collect(),
    };
    let mut sets = lines.chunks_mut(SPIN).zip(tagged).collect::<Vec<_>>();
    for_chunks_with(threads, &mut sets, tools, |q0, chunk, tools| {
        let Tools {
            polarization,
            screened,
            tagged: tagged_buf,
        } = tools;
        for (offset, (lines, tagged)) in chunk.iter_mut().enumerate() {
            let q = q0 + offset;
            for (spin, p) in polarization.iter_mut().enumerate() {
                clear_step(tstp, p);
                for k in 0..nk {
                    let kq = core.difference(k, q);
                    // `G_k(1, 2) G_{k - q}(2, 1)`: the first line at `k`
                    let a = g.get(KPointIdx(k), spin);
                    let b = g.get(KPointIdx(kq), spin);
                    bubble1_step(tstp, p, a, a, b, b, pairs, Complex::new(-w, 0.0));
                }
                scale_vertex_step(tstp, p, scale);
            }
            if let Some(b) = bonds {
                let screened = screened
                    .as_mut()
                    .expect("the screened blocks are allocated with bonds");
                screen_bonds(tstp, u, &b.vertex, q, polarization, screened);
                for (sigma, w) in screened.iter_mut().enumerate() {
                    lines[sigma].take(tstp, w);
                }
                // the channel of the interaction energy: `U P [V + U]`
                // and `[V + U] P U`, the on-site part of the vertex at
                // the left and at the right
                if let (Some(buf), Some((left, right))) = (tagged_buf.as_mut(), tagged.as_mut()) {
                    for (side, at_right) in [false, true].into_iter().enumerate() {
                        let lines = if at_right { &mut **right } else { &mut **left };
                        for (sigma, w) in buf[side].iter_mut().enumerate() {
                            screen_bonds_tagged(
                                tstp,
                                u,
                                &b.vertex,
                                q,
                                sigma,
                                polarization,
                                w,
                                at_right,
                            );
                            lines[sigma].take(tstp, w);
                        }
                    }
                }
            } else {
                for (spin, p) in polarization.iter_mut().enumerate() {
                    lines[spin].take(tstp, p);
                }
            }
        }
    });
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`:
/// `Sigma^{a b}_{k sigma} = i sum_q w_q G^{a b}_{k - q, sigma} W^{a b, sigma}_q`
/// elementwise in the orbital indices, with `W^{sigma}` in the lines of
/// the spin `1 - sigma`.
fn contract(
    tstp: i64,
    threads: usize,
    core: &Core,
    pairs: &[Pair],
    g: &GreenSet,
    sigma: &mut GreenSet,
    lines: &[StepLines],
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
                let wq = &lines[q * SPIN + (SPIN - 1 - spin)];
                bubble2_lines_of(tstp, sb, gb, gb, wq, pairs, Complex::new(w, 0.0));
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

/// The bond terms of the second Born in momentum space: the vertex
/// records per k point, the exchange pairs of the site-orbitals, and the
/// unit record that leaves the polarization unscaled.
#[derive(Clone, Debug)]
struct Bonds {
    /// `V(q, t)` per step record (the steps `0..=nt`, then the initial
    /// values) and k point.
    vertex: Vec<Vec<DenseMat>>,

    /// The exchange pairs: the output element `(a, b)` and the lines
    /// `(a, d)`, `(c, b)` over the bonded site-orbitals.
    exchange: Vec<Pair>,

    /// `1` per step record and site-orbital.
    ones: Vec<Vec<f64>>,
}

impl Bonds {
    /// The terms of the bonds of `lattice` on a grid of `nt` steps of
    /// `hstep`.
    fn new(lattice: &Lattice, nt: i64, hstep: f64) -> Bonds {
        let core = Core::new(lattice);
        let s = lattice.n_site_orbitals();
        let vertex: Vec<Vec<DenseMat>> = (0..=nt)
            .chain([MATSUBARA])
            .map(|tstp| {
                let at = core.at(tstp, hstep);
                (0..lattice.nk())
                    .map(|q| bond_vertex(lattice, core.kvec(q), &at))
                    .collect()
            })
            .collect();
        let mut bonded = vec![vec![false; s]; s];
        for record in &vertex {
            for v in record {
                for (a, row) in bonded.iter_mut().enumerate() {
                    for (b, flag) in row.iter_mut().enumerate() {
                        *flag |= v.get(a, b) != Complex::ZERO;
                    }
                }
            }
        }
        let mut exchange = Vec::new();
        for a in 0..s {
            for b in 0..s {
                for (c, _) in bonded[a].iter().enumerate().filter(|(_, x)| **x) {
                    for (d, _) in bonded[b].iter().enumerate().filter(|(_, x)| **x) {
                        exchange.push(Pair {
                            c1: a,
                            c2: b,
                            a1: a,
                            a2: d,
                            b1: c,
                            b2: b,
                        });
                    }
                }
            }
        }
        Bonds {
            vertex,
            exchange,
            ones: vec![vec![1.0; s]; nt as usize + 2],
        }
    }
}

/// The diagonal matrix of the couplings `v`.
fn diagonal(v: &[f64]) -> DenseMat {
    let mut d = DenseMat::zeros(v.len());
    for (i, x) in v.iter().enumerate() {
        d.set(i, i, Complex::new(*x, 0.0));
    }
    d
}

/// The screened interaction of the k point `q` on the step `tstp`:
/// `W^{sigma sigma}_q = sum_b [V(1) + U(1) delta_{sigma, -b}] P^b_q(1, 2)
/// [V(2) + U(2) delta_{b, -sigma}]`, the matrix products over the
/// site-orbitals and the vertex at the two time arguments of every block,
/// from the unscaled polarization `p` of the two spins; the blocks of two
/// different spins have no reader (the external line is spin-diagonal)
/// and are not built.
fn screen_bonds(
    tstp: i64,
    u: &[Vec<f64>],
    vertex: &[Vec<DenseMat>],
    q: usize,
    p: &[ContourGreen; SPIN],
    screened: &mut [ContourGreen; SPIN],
) {
    let s = p[0].size1;
    let initial = u.len() - 1;
    for (sigma, w) in screened.iter_mut().enumerate() {
        clear_step(tstp, w);
        for (c, k, first, second) in step_blocks(tstp, w, initial) {
            let of = |g: &ContourGreen| DenseMat::from_slice(s, s, block(g, c, k));
            let (up, down) = (of(&p[0]), of(&p[1]));
            // P^{-sigma}
            let p_sigma = if sigma == 0 { &down } else { &up };
            let (v1, v2) = (&vertex[first][q], &vertex[second][q]);
            let (u1, u2) = (diagonal(&u[first]), diagonal(&u[second]));
            let sum: Vec<Complex> = up
                .raw()
                .iter()
                .zip(down.raw())
                .map(|(x, y)| *x + *y)
                .collect();
            let mut x = v1.mat_mul(&DenseMat::from_slice(s, s, &sum)).mat_mul(v2);
            x.axpy(1.0, &v1.mat_mul(p_sigma).mat_mul(&u2));
            x.axpy(1.0, &u1.mat_mul(p_sigma).mat_mul(v2));
            x.axpy(1.0, &u1.mat_mul(p_sigma).mat_mul(&u2));
            block_mut(w, c, k).copy_from_slice(x.raw());
        }
    }
}

/// The tagged screened interaction of the k point `q` on the step `tstp`
/// (`docs/theory/channels.md`, section 3): with `right` false
/// `U(1) P^{-sigma}_q (1, 2) [ V(2) + U(2) ]`, with `right` true
/// `[ V(1) + U(1) ] P^{-sigma}_q (1, 2) U(2)`, the on-site part of the
/// vertex at the left and at the right, from the unscaled polarization
/// `p`; the exchange term carries the bond vertex alone.
#[allow(clippy::too_many_arguments)]
fn screen_bonds_tagged(
    tstp: i64,
    u: &[Vec<f64>],
    vertex: &[Vec<DenseMat>],
    q: usize,
    sigma: usize,
    p: &[ContourGreen; SPIN],
    screened: &mut ContourGreen,
    right: bool,
) {
    let s = p[0].size1;
    let initial = u.len() - 1;
    clear_step(tstp, screened);
    for (c, k, first, second) in step_blocks(tstp, screened, initial) {
        let of = |g: &ContourGreen| DenseMat::from_slice(s, s, block(g, c, k));
        let (up, down) = (of(&p[0]), of(&p[1]));
        // P^{-sigma}
        let p_sigma = if sigma == 0 { &down } else { &up };
        let (u1, u2) = (diagonal(&u[first]), diagonal(&u[second]));
        let mut x = u1.mat_mul(p_sigma).mat_mul(&u2);
        if right {
            x.axpy(1.0, &vertex[first][q].mat_mul(p_sigma).mat_mul(&u2));
        } else {
            x.axpy(1.0, &u1.mat_mul(p_sigma).mat_mul(&vertex[second][q]));
        }
        block_mut(screened, c, k).copy_from_slice(x.raw());
    }
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`
/// without the exchange term:
/// `Sigma^{a b}_{k sigma} = i sum_q w_q G^{a b}_{k - q, sigma}(1, 2)
/// W^{sigma sigma, a b}_q(1, 2)`, elementwise in the orbital indices: the
/// external line is spin-diagonal, so the screened interaction of its own
/// spin enters, kept as the lines of the step.
fn contract_bonds(
    tstp: i64,
    threads: usize,
    core: &Core,
    pairs: &[Pair],
    g: &GreenSet,
    sigma: &mut GreenSet,
    lines: &[StepLines],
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
                let wq = &lines[q * SPIN + spin];
                bubble2_lines_of(tstp, sb, gb, gb, wq, pairs, Complex::new(w, 0.0));
            }
        }
    });
}

/// The exchange term of every `(k, spin)` on the step `tstp`:
/// `E^{a b}_{k sigma} = sum_{c, d} sum_{k_1, k_2} w_{k_1} w_{k_2}
/// V^{a c}(k - k_1, 1) V^{b d}(k_2 - k, 2) G^{a d}_{k_1 sigma}(1, 2)
/// G^{c b}_{k_2 sigma}(1, 2) G^{d c}_{k_1 + k_2 - k, sigma}(2, 1)`, the
/// exchange kernel of `kernels::exchange` on three k points.
#[allow(clippy::too_many_arguments)]
fn exchange_bonds(
    tstp: i64,
    threads: usize,
    core: &Core,
    g: &GreenSet,
    sigma: &mut GreenSet,
    bonds: &Bonds,
) {
    let (nk, w) = (core.nk(), core.weight());
    let gs = g.as_slice();
    let initial = bonds.vertex.len() - 1;
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            for k1 in 0..nk {
                let ga = &gs[k1 * SPIN + spin];
                let phi_b = core.difference(k, k1);
                for k2 in 0..nk {
                    // `k_3 = k_1 + k_2 - k` and `V(k_2 - k)` of the second end
                    let k3 = core.difference(total(core, k1, k2), k);
                    let phi_g = core.difference(k2, k);
                    let (gb, gc) = (&gs[k2 * SPIN + spin], &gs[k3 * SPIN + spin]);
                    let factor = |p: &Pair, first: usize, second: usize| {
                        bonds.vertex[first][phi_b].get(p.c1, p.b1)
                            * bonds.vertex[second][phi_g].get(p.c2, p.a2)
                    };
                    exchange_with(
                        tstp,
                        sb,
                        ga,
                        gb,
                        gc,
                        &bonds.exchange,
                        initial,
                        factor,
                        Complex::new(-w * w, 0.0),
                    );
                }
            }
        }
    });
}
