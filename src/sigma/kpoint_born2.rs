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
//! Two bosonic sets, one block per k point, are allocated at the first
//! entry: after the polarization the set of the spin `sigma` holds
//! `W^{(2), -sigma}` (the vertex scaling is done in place), and the
//! contraction of the spin `sigma` reads the other set. With bonds the
//! polarization stays unscaled and four screened sets `W^{tau sigma}` are
//! allocated beside it.
//!

use std::array::from_fn;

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
use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step, exchange_with};
use crate::model::index;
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

    /// The bosonic sets per k point; allocated at the first entry.
    sets: Option<[GreenSet; SPIN]>,

    /// The step blocks of `g` in the cell-periodic gauge; allocated at
    /// the first entry.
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
            sets: None,
            cell: None,
            polarization,
            contraction,
            bonds: lattice.has_v().then(|| Bonds::new(lattice, nt, hstep)),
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
        self.allocate(ctx);
        self.evaluate(ctx, tstp, g, sigma, h_eff)
    }

    /// Allocates the bosonic sets, the screened blocks of the bonds and
    /// the cell-periodic copy at the first entry.
    fn allocate(&mut self, ctx: &SolverContext) {
        if self.sets.is_none() {
            self.sets = Some(Self::sets(ctx, &self.core));
            if let Some(bonds) = self.bonds.as_mut() {
                bonds.screened = Some(Bonds::screened(ctx, &self.core));
            }
        }
        if self.cell.is_none() {
            self.cell = Some(self.core.cell_set(ctx.contour));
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
            sets,
            cell,
            polarization,
            contraction,
            sigma_h,
            bonds,
        } = self;
        let threads = ctx.solver.threads;
        let sets = sets.as_mut().expect("the bosonic sets are allocated");
        let cell = cell.as_mut().expect("the cell-periodic copy is allocated");
        core.cell_periodic_step(tstp, threads, g, cell);
        // without bonds the polarization is scaled in place; with bonds it
        // stays raw (the unit record) and the screening follows
        let scale = bonds.as_ref().map_or(&u[..], |b| &b.ones[..]);
        polarize(tstp, threads, core, scale, polarization, cell, sets);
        match bonds.as_mut() {
            Some(b) => {
                screen_bonds(tstp, core, u, sets, b);
                contract_bonds(tstp, threads, core, contraction, cell, sigma, b);
                exchange_bonds(tstp, threads, core, cell, sigma, b);
            }
            None => contract(tstp, threads, core, contraction, cell, sigma, sets),
        }
        core.restore_step(tstp, threads, sigma);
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
        self.allocate(ctx);
        for tstp in 0..=ctx.order() {
            self.evaluate(ctx, tstp, g, sigma, h_eff)?;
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

/// The bond terms of the second Born in momentum space: the vertex
/// records per k point, the exchange pairs of the site-orbitals, the
/// screened blocks `W^{tau sigma}_q` and the unit record that leaves the
/// polarization unscaled.
#[derive(Clone, Debug)]
struct Bonds {
    /// `V(q, t)` per step record (the steps `0..=nt`, then the initial
    /// values) and k point.
    vertex: Vec<Vec<DenseMat>>,

    /// The exchange pairs: the output element `(a, b)` and the lines
    /// `(a, d)`, `(c, b)` over the bonded site-orbitals.
    exchange: Vec<Pair>,

    /// The screened interaction `W^{tau sigma}_q` of every pair of spins;
    /// allocated at the first entry.
    screened: Option<[GreenSet; SPIN * SPIN]>,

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
            screened: None,
            ones: vec![vec![1.0; s]; nt as usize + 2],
        }
    }

    /// The screened blocks on the block contour of the site-orbitals.
    fn screened(ctx: &SolverContext, core: &Core) -> [GreenSet; SPIN * SPIN] {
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
        from_fn(|_| build(()))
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

/// The screened interaction of every k point on the step `tstp`:
/// `W^{tau sigma}_q = sum_b [V(1) + U(1) delta_{tau, -b}] P^b_q(1, 2)
/// [V(2) + U(2) delta_{b, -sigma}]`, the matrix products over the
/// site-orbitals and the vertex at the two time arguments of every block,
/// from the unscaled polarization of `sets`.
fn screen_bonds(
    tstp: i64,
    core: &Core,
    u: &[Vec<f64>],
    sets: &[GreenSet; SPIN],
    bonds: &mut Bonds,
) {
    let s = core.lattice().n_site_orbitals();
    let initial = u.len() - 1;
    let screened = bonds
        .screened
        .as_mut()
        .expect("the screened blocks are allocated");
    for q in 0..core.nk() {
        let p: Vec<&ContourGreen> = sets.iter().map(|set| set.get(KPointIdx(q), 0)).collect();
        for tau in 0..SPIN {
            for sigma in 0..SPIN {
                let w = screened[tau * SPIN + sigma].get_mut(KPointIdx(q), 0);
                clear_step(tstp, w);
                for (c, k, first, second) in step_blocks(tstp, w, initial) {
                    let of = |g: &ContourGreen| DenseMat::from_slice(s, s, block(g, c, k));
                    let (up, down) = (of(p[0]), of(p[1]));
                    // P^{-sigma} and P^{-tau}
                    let p_sigma = if sigma == 0 { &down } else { &up };
                    let p_tau = if tau == 0 { &down } else { &up };
                    let (v1, v2) = (&bonds.vertex[first][q], &bonds.vertex[second][q]);
                    let (u1, u2) = (diagonal(&u[first]), diagonal(&u[second]));
                    let sum: Vec<Complex> = up
                        .raw()
                        .iter()
                        .zip(down.raw())
                        .map(|(x, y)| *x + *y)
                        .collect();
                    let mut x = v1.mat_mul(&DenseMat::from_slice(s, s, &sum)).mat_mul(v2);
                    x.axpy(1.0, &v1.mat_mul(p_sigma).mat_mul(&u2));
                    x.axpy(1.0, &u1.mat_mul(p_tau).mat_mul(v2));
                    if tau == sigma {
                        x.axpy(1.0, &u1.mat_mul(p_sigma).mat_mul(&u2));
                    }
                    block_mut(w, c, k).copy_from_slice(x.raw());
                }
            }
        }
    }
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`
/// without the exchange term:
/// `Sigma^{a b}_{k sigma} = i sum_q w_q G^{a b}_{k - q, sigma}(1, 2)
/// W^{sigma sigma, a b}_q(1, 2)`, elementwise in the orbital indices: the
/// external line is spin-diagonal, so the screened block of its own spin
/// enters.
#[allow(clippy::too_many_arguments)]
fn contract_bonds(
    tstp: i64,
    threads: usize,
    core: &Core,
    pairs: &[Pair],
    g: &GreenSet,
    sigma: &mut GreenSet,
    bonds: &Bonds,
) {
    let (nk, w) = (core.nk(), core.weight());
    let gs = g.as_slice();
    let screened = bonds
        .screened
        .as_ref()
        .expect("the screened blocks are allocated");
    // the `(k, spin)` in parallel; the sum over `q` stays in order
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            clear_step(tstp, sb);
            for q in 0..nk {
                let kq = core.difference(k, q);
                let gb = &gs[kq * SPIN + spin];
                let wq = screened[spin * SPIN + spin].get(KPointIdx(q), 0);
                bubble2_lines_step(tstp, sb, gb, gb, wq, wq, pairs, Complex::new(w, 0.0));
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
