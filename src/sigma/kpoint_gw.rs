//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_gw.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the GW approximation in momentum space
//

//!
//! The GW approximation of the lattice in momentum space
//! (`docs/theory/lattice.md`, section 6), the explicit-spin density
//! channel in its spin-symmetric form. With `P_q = -i sum_k w_k G_{k - q} G_k`
//! (the same polarization as the second Born, the mean over the two spin
//! channels) the susceptibility `chi = P + P V chi` of the `2 x 2` spin
//! structure decouples into the spin-summed and the spin-difference
//! channels,
//!
//! ```math
//! S_q = P_q + P_q tilde{V}_q * S_q,  D_q = P_q - P_q U * D_q,  tilde{V}_q(t) = U(t) + 2 V(q, t),
//! ```
//!
//! two VIE2 of the library; with `x = (S + D) / 2` and `y = (S - D) / 2`
//! the screened interaction of a spin channel is
//!
//! ```math
//! W_q = V x V + V y (V + U) + (V + U) y V + (V + U) x (V + U),
//! Sigma^{a b}_{k sigma}(1, 2) = i sum_q w_q G^{a b}_{k - q, sigma}(1, 2) W^{a b}_{q}(1, 2),
//! ```
//!
//! elementwise in the site-orbitals, as the cluster GW (`gw.rs`). For the
//! on-site `U` alone `x = P / (1 - U^2 P * P)`: the second Born plus its
//! `U^4` correction, no `U^3` term. The spin-summed channel `S` is the
//! susceptibility of the `gw` example of KadanoffBaym, whose screened
//! interaction `tilde{V} S tilde{V}` differs from `W` at the order `U^3`
//! for the on-site interaction (`docs/theory/lattice.md`, section 6).
//!
//! *Remarks* : *Workspace*
//!
//! Eight bosonic sets, one block per k point: the polarization, the
//! kernels and the solutions of the two channels and the screened
//! interaction. The time stepping of a k point needs the whole history of
//! its own kernel and solution, so nothing is shared between the k
//! points: the k points run in parallel, one chunk per thread with its
//! own VIE2 workspace of the library (`threading.rs`), reset before every
//! propagation solve.
//!

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{ContourGreen, Sign};
use kadanoffbaym::vie2::Vie2Workspace;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::vie2::{vie2_start, vie2_timestep_ws};

use crate::driver::SolverContext;
use crate::driver::Vie2Failure;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use crate::kernels::Pair;
use crate::model::{Coupling, Lattice};
use crate::sigma::kpoint_hf::Core;
use crate::sigma::{AuxBasis, AuxChannel, AuxQuantity, Auxiliary, SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::{for_chunks, n_chunks, try_for_chunks_with};

use crate::driver::solve_vie2_mat;
use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step};
use crate::model::index;
use crate::sigma::kpoint_hf::{check_layout, instantaneous};
use crate::sigma::ladder::{block, block_mut, kernels, step_blocks};

/// The stage of the two VIE2 solves.
#[derive(Clone, Copy)]
enum Solve {
    /// The Matsubara component.
    Matsubara,

    /// The start-up block `0..=k`.
    Start,

    /// A propagation step.
    Step,
}

/// The bosonic sets of every k point: the polarization, the kernels and
/// the solutions of the two channels and the screened interaction.
struct Workspace {
    /// The polarization `P`, one block per k point.
    p: GreenSet,

    /// The kernel `F = -P tilde{V}` of the spin-summed channel.
    fs: GreenSet,

    /// The partner `F^cc = -tilde{V} P` of the kernel of the spin-summed channel.
    fccs: GreenSet,

    /// The solution `S` of the spin-summed channel.
    s: GreenSet,

    /// The kernel `F = P U` of the spin-difference channel.
    fd: GreenSet,

    /// The partner `F^cc = U P` of the kernel of the spin-difference channel.
    fccd: GreenSet,

    /// The solution `D` of the spin-difference channel.
    d: GreenSet,

    /// The screened interaction `W_q`.
    w: GreenSet,

    /// The VIE2 workspaces of the library, one per chunk of k points.
    vie2: Vec<Vie2Workspace>,

    /// The step blocks of `g` in the cell-periodic gauge.
    cell: GreenSet,
}

impl Workspace {
    /// The sets on a block contour of the site-orbitals of the lattice.
    fn new(ctx: &SolverContext, core: &Core) -> Workspace {
        let build = || {
            GreenSet::from_fn(
                ctx.contour,
                SpinLayout::Bosonic {
                    n_orb: core.lattice().n_site_orbitals(),
                },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        let vie2 = || {
            Vie2Workspace::new(
                ctx.order(),
                core.lattice().n_site_orbitals(),
                ctx.contour.ntau as usize,
            )
        };
        Workspace {
            p: build(),
            fs: build(),
            fccs: build(),
            s: build(),
            fd: build(),
            fccd: build(),
            d: build(),
            w: build(),
            vie2: (0..n_chunks(ctx.solver.threads, core.nk()))
                .map(|_| vie2())
                .collect(),
            cell: core.cell_set(ctx.contour),
        }
    }

    /// The polarization and the two kernels of the step `tstp` and the
    /// solve of the stage, for every k point in parallel; `tstps` are the
    /// steps whose polarization and kernels are built before the solve,
    /// and `screen` lists the steps whose screened interaction is
    /// written after it (the start-up block builds `0..=k` and screens
    /// all of them; a propagation step does both for its step alone). On
    /// the Matsubara stage every solve is repeated until its residual meets
    /// `residual_tol` (`solve_vie2_mat`).
    #[allow(clippy::too_many_arguments)]
    fn channels(
        &mut self,
        tstps: RangeInclusive<i64>,
        stage: Solve,
        ctx: &SolverContext,
        core: &Core,
        pairs: &[Pair],
        vertex: &[Vec<DenseMat>],
        vertex_u: &[DenseMat],
        v: &[Vec<DenseMat>],
        u: &[Vec<f64>],
    ) -> Result<(), SolveError> {
        let Workspace {
            p,
            fs,
            fccs,
            s,
            fd,
            fccd,
            d,
            w,
            vie2,
            cell,
        } = self;
        let (cell, threads) = (&*cell, ctx.solver.threads);
        // the eight bosonic blocks of every k point, k point by k point
        let mut blocks: Vec<_> = p
            .as_mut_slice()
            .iter_mut()
            .zip(fs.as_mut_slice())
            .zip(fccs.as_mut_slice())
            .zip(s.as_mut_slice())
            .zip(fd.as_mut_slice())
            .zip(fccd.as_mut_slice())
            .zip(d.as_mut_slice())
            .zip(w.as_mut_slice())
            .collect();
        let tol = ctx.solver.residual_tol;
        try_for_chunks_with(threads, &mut blocks, vie2, |q0, chunk, vie2| {
            for (offset, (((((((p, fs), fccs), s), fd), fccd), d), w)) in
                chunk.iter_mut().enumerate()
            {
                let q = q0 + offset;
                for tstp in tstps.clone() {
                    self_polarize(tstp, core, pairs, cell, p, q);
                    kernels(tstp, p, &vertex[q], -1.0, fs, fccs);
                    kernels(tstp, p, vertex_u, 1.0, fd, fccd);
                }
                solve_both(*tstps.end(), ctx, stage, s, d, fs, fccs, fd, fccd, p, vie2).map_err(
                    |(failure, channel)| {
                        SolveError::residual(format!("chi (q = {q}, {channel})"), failure, tol)
                    },
                )?;
                for tstp in tstps.clone() {
                    screen(tstp, s, d, &v[q], u, w);
                }
            }
            Ok(())
        })?;
        Ok(())
    }
}

/// The GW approximation of the lattice in momentum space.
pub struct KPointGW {
    /// The shared core.
    core: Core,

    /// The channel vertex `tilde{V}_q(t) = U(t) + 2 V(q, t)` per k point
    /// and step record (the library steps `0..=nt`, then the initial
    /// values).
    vertex: Vec<Vec<DenseMat>>,

    /// The on-site vertex `U(t)` of the spin-difference channel per step
    /// record, a diagonal block.
    vertex_u: Vec<DenseMat>,

    /// The non-local vertex `V(q, t)` per k point and step record.
    v: Vec<Vec<DenseMat>>,

    /// The on-site `U(t)` per step record, per site-orbital.
    u: Vec<Vec<f64>>,

    /// The shared blocks; allocated at the first entry.
    workspace: Option<Workspace>,

    /// The orbital pairs of the polarization.
    polarization: Vec<Pair>,

    /// The orbital pairs of the self-energy contraction.
    contraction: Vec<Pair>,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara
    /// slot, per `(k, spin)`; recorded for the energy observables.
    sigma_h: Vec<Vec<DenseMat>>,
}

impl KPointGW {
    /// The approximation for `lattice` on a grid with `nt` real-time
    /// steps of `hstep`.
    pub fn new(lattice: &Lattice, nt: i64, hstep: f64) -> KPointGW {
        assert!(nt >= 1, "KPointGW: at least one real-time step");
        let core = Core::new(lattice);
        let s = lattice.n_site_orbitals();
        let steps = (0..=nt).chain([MATSUBARA]);
        let u: Vec<Vec<f64>> = steps
            .clone()
            .map(|tstp| {
                (0..s)
                    .map(|a| {
                        if tstp == MATSUBARA {
                            lattice.u_initial(a)
                        } else {
                            lattice.u_at(a, tstp as f64 * hstep)
                        }
                    })
                    .collect()
            })
            .collect();
        let mut v = Vec::with_capacity(lattice.nk());
        let mut vertex = Vec::with_capacity(lattice.nk());
        for q in 0..lattice.nk() {
            let kvec = core.kvec(q).to_vec();
            let mut vq = Vec::with_capacity(nt as usize + 2);
            let mut vtilde = Vec::with_capacity(nt as usize + 2);
            for (i, tstp) in steps.clone().enumerate() {
                let at = |c: &Coupling| {
                    if tstp == MATSUBARA {
                        c.initial()
                    } else {
                        c.value(tstp as f64 * hstep)
                    }
                };
                let v_t = lattice.v_q(&kvec, at);
                vq.push(v_t.clone());
                vtilde.push(channel_vertex(&v_t, &u[i], s));
            }
            v.push(vq);
            vertex.push(vtilde);
        }
        let vertex_u: Vec<DenseMat> = u
            .iter()
            .map(|ut| {
                let mut d = DenseMat::zeros(s);
                for (a, ua) in ut.iter().enumerate() {
                    d.set(a, a, Complex::new(*ua, 0.0));
                }
                d
            })
            .collect();
        // elementwise in the orbital indices: `Sigma = i G W` of the
        // cluster GW is elementwise in the sites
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
        KPointGW {
            core,
            vertex,
            vertex_u,
            v,
            u,
            workspace: None,
            polarization,
            contraction,
            sigma_h: vec![vec![DenseMat::zeros(s); SPIN * lattice.nk()]; nt as usize + 2],
        }
    }

    /// The channel vertex `tilde{V}_q(t)` of the k point `q` at the
    /// library step `tstp` (`MATSUBARA` for the initial values).
    pub fn vertex_at(&self, tstp: i64, q: usize) -> &DenseMat {
        &self.vertex[q][index(tstp, self.vertex[q].len())]
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())][k * SPIN + spin]
    }

    /// Allocates the workspace at the first entry.
    fn prepare(&mut self, ctx: &SolverContext, g: &GreenSet) {
        check_layout(&self.core, g, "KPointGW");
        if self.workspace.is_none() {
            self.workspace = Some(Workspace::new(ctx, &self.core));
        }
    }

    /// The Matsubara entry.
    fn matsubara_entry(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.prepare(ctx, g);
        let KPointGW {
            core,
            vertex,
            vertex_u,
            v,
            u,
            workspace,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        core.cell_periodic_step(MATSUBARA, threads, g, &mut ws.cell);
        ws.channels(
            MATSUBARA..=MATSUBARA,
            Solve::Matsubara,
            ctx,
            core,
            polarization,
            vertex.as_slice(),
            vertex_u,
            v.as_slice(),
            u,
        )?;
        contract(
            MATSUBARA,
            core,
            threads,
            contraction,
            &ws.cell,
            sigma,
            &ws.w,
        );
        core.restore_step(MATSUBARA, threads, sigma);
        instantaneous(core, ctx, MATSUBARA, g, h_eff, sigma_h);
        Ok(())
    }

    /// The start-up steps `0..=k`.
    fn start_entry(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.prepare(ctx, g);
        let k = ctx.order();
        let KPointGW {
            core,
            vertex,
            vertex_u,
            v,
            u,
            workspace,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        for tstp in 0..=k {
            core.cell_periodic_step(tstp, threads, g, &mut ws.cell);
        }
        ws.channels(
            0..=k,
            Solve::Start,
            ctx,
            core,
            polarization,
            vertex.as_slice(),
            vertex_u,
            v.as_slice(),
            u,
        )?;
        for tstp in 0..=k {
            contract(tstp, core, threads, contraction, &ws.cell, sigma, &ws.w);
            core.restore_step(tstp, threads, sigma);
            instantaneous(core, ctx, tstp, g, h_eff, sigma_h);
        }
        Ok(())
    }

    /// A propagation step.
    fn step_entry(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.prepare(ctx, g);
        let KPointGW {
            core,
            vertex,
            vertex_u,
            v,
            u,
            workspace,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        core.cell_periodic_step(tstp, threads, g, &mut ws.cell);
        ws.channels(
            tstp..=tstp,
            Solve::Step,
            ctx,
            core,
            polarization,
            vertex.as_slice(),
            vertex_u,
            v.as_slice(),
            u,
        )?;
        contract(tstp, core, threads, contraction, &ws.cell, sigma, &ws.w);
        core.restore_step(tstp, threads, sigma);
        instantaneous(core, ctx, tstp, g, h_eff, sigma_h);
        Ok(())
    }
}

impl SelfEnergy for KPointGW {
    fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.workspace.as_ref() else {
            return Vec::new();
        };
        // one block per q point, independent of the spin: the spin-summed
        // and the spin-difference susceptibility, and the screened `W`
        let mut out = Vec::new();
        let blocks =
            ws.s.as_slice()
                .iter()
                .zip(ws.d.as_slice())
                .zip(ws.w.as_slice());
        for (q, ((s, d), w)) in blocks.enumerate() {
            out.push(Auxiliary::new(
                AuxQuantity::Chi,
                Some(AuxChannel::Charge),
                Some(q),
                None,
                AuxBasis::SiteOrbital,
                s,
            ));
            out.push(Auxiliary::new(
                AuxQuantity::Chi,
                Some(AuxChannel::Spin),
                Some(q),
                None,
                AuxBasis::SiteOrbital,
                d,
            ));
            out.push(Auxiliary::new(
                AuxQuantity::Screened,
                Some(AuxChannel::Gw),
                Some(q),
                None,
                AuxBasis::SiteOrbital,
                w,
            ));
        }
        out
    }
    fn name(&self) -> &'static str {
        "gw (k)"
    }

    fn matsubara(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.matsubara_entry(ctx, g, sigma, h_eff)
    }

    fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.start_entry(ctx, g, sigma, h_eff)
    }

    fn step(
        &mut self,
        ctx: &SolverContext,
        tstp: i64,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.step_entry(ctx, tstp, g, sigma, h_eff)
    }

    fn reset(&mut self) {}
}

/// The polarization `-i sum_k w_k G_k(1, 2) G_{k - q}(2, 1)` of the k
/// point `q` on the step `tstp`, the mean over the two spins, into `p`.
fn self_polarize(
    tstp: i64,
    core: &Core,
    pairs: &[Pair],
    g: &GreenSet,
    p: &mut ContourGreen,
    q: usize,
) {
    let w = -0.5 * core.weight();
    clear_step(tstp, p);
    for k in 0..core.nk() {
        let kq = core.difference(k, q);
        for spin in 0..SPIN {
            // `G_k(1, 2) G_{k - q}(2, 1)`: the first line at `k`
            let a = g.get(KPointIdx(k), spin);
            let b = g.get(KPointIdx(kq), spin);
            bubble1_step(tstp, p, a, a, b, b, pairs, Complex::new(w, 0.0));
        }
    }
}

/// Solves the two channels of the step: `S` from `(F_s, F_s^cc)` and `D`
/// from `(F_d, F_d^cc)`, both with the source `p`; on the Matsubara stage
/// they are the fixed-point solves of `solve_vie2_mat`, whose failure is
/// returned with the name of the channel.
#[allow(clippy::too_many_arguments)]
fn solve_both(
    tstp: i64,
    ctx: &SolverContext,
    stage: Solve,
    s: &mut ContourGreen,
    d: &mut ContourGreen,
    fs: &ContourGreen,
    fccs: &ContourGreen,
    fd: &ContourGreen,
    fccd: &ContourGreen,
    p: &ContourGreen,
    vie2: &mut Vie2Workspace,
) -> Result<(), (Vie2Failure, &'static str)> {
    let (beta, h) = (ctx.solver.beta, ctx.hstep());
    match stage {
        Solve::Matsubara => {
            let (integ, tol) = (ctx.integ, ctx.solver.residual_tol);
            solve_vie2_mat(s, fs, fccs, p, integ, beta, tol).map_err(|f| (f, "charge"))?;
            solve_vie2_mat(d, fd, fccd, p, integ, beta, tol).map_err(|f| (f, "spin"))
        }
        Solve::Start => {
            vie2_start(s, fs, fccs, p, tstp, beta, h);
            vie2_start(d, fd, fccd, p, tstp, beta, h);
            Ok(())
        }
        Solve::Step => {
            vie2.reset();
            vie2_timestep_ws(tstp, s, fs, fccs, p, ctx.integ, beta, h, vie2);
            vie2.reset();
            vie2_timestep_ws(tstp, d, fd, fccd, p, ctx.integ, beta, h, vie2);
            Ok(())
        }
    }
}

/// `W = V x V + V y (V + U) + (V + U) y V + (V + U) x (V + U)` of the
/// step from `S` and `D` (`x = (S + D) / 2`, `y = (S - D) / 2`), the
/// vertices at the two time arguments of every block; `v` and `u` are
/// the vertex records of the k point and the on-site `U`.
fn screen(
    tstp: i64,
    s: &ContourGreen,
    d: &ContourGreen,
    v: &[DenseMat],
    u: &[Vec<f64>],
    w: &mut ContourGreen,
) {
    let (n, n2) = (s.size1, s.size2);
    for (c, k, first, second) in step_blocks(tstp, s, v.len() - 1) {
        let (sf, ss) = (&v[first], &v[second]);
        let (uf, us) = (&u[first], &u[second]);
        let xb = {
            let a = DenseMat::from_slice(n, n2, block(s, c, k));
            let b = DenseMat::from_slice(n, n2, block(d, c, k));
            let mut x = DenseMat::zeros(n);
            let mut y = DenseMat::zeros(n);
            for i in 0..n {
                for j in 0..n2 {
                    x.set(i, j, (a.get(i, j) + b.get(i, j)) * Complex::new(0.5, 0.0));
                    y.set(i, j, (a.get(i, j) - b.get(i, j)) * Complex::new(0.5, 0.0));
                }
            }
            (x, y)
        };
        let (x, y) = xb;
        let vuf = add_diagonal(sf, uf, n);
        let vus = add_diagonal(ss, us, n);
        let terms = [
            sf.mat_mul(&x).mat_mul(ss),
            sf.mat_mul(&y).mat_mul(&vus),
            vuf.mat_mul(&y).mat_mul(ss),
            vuf.mat_mul(&x).mat_mul(&vus),
        ];
        let mut wb = DenseMat::zeros(n);
        for t in &terms {
            for i in 0..n {
                for j in 0..n2 {
                    wb.set(i, j, wb.get(i, j) + t.get(i, j));
                }
            }
        }
        block_mut(w, c, k).copy_from_slice(wb.raw());
    }
}

/// `v + diag(u)` of `n` rows.
fn add_diagonal(v: &DenseMat, u: &[f64], n: usize) -> DenseMat {
    let mut out = v.clone();
    for (a, ua) in u.iter().enumerate().take(n) {
        out.set(a, a, out.get(a, a) + Complex::new(*ua, 0.0));
    }
    out
}

/// The channel vertex `tilde{V} = 2 V + diag(u)` of `n` rows.
fn channel_vertex(v: &DenseMat, u: &[f64], n: usize) -> DenseMat {
    let mut out = v.clone();
    for (a, ua) in u.iter().enumerate().take(n) {
        for b in 0..n {
            out.set(a, b, out.get(a, b) * Complex::new(2.0, 0.0));
        }
        out.set(a, a, out.get(a, a) + Complex::new(*ua, 0.0));
    }
    out
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`:
/// `Sigma^{a b}_{k sigma} = i sum_q w_q G^{a b}_{k - q, sigma} W^{a b}_q`,
/// elementwise in the orbital indices as the cluster GW; the `(k, spin)`
/// in parallel.
fn contract(
    tstp: i64,
    core: &Core,
    threads: usize,
    pairs: &[Pair],
    g: &GreenSet,
    sigma: &mut GreenSet,
    w: &GreenSet,
) {
    let (nk, weight) = (core.nk(), core.weight());
    let gs = g.as_slice();
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            clear_step(tstp, sb);
            for q in 0..nk {
                let kq = core.difference(k, q);
                let gb = &gs[kq * SPIN + spin];
                let wq = w.get(KPointIdx(q), 0);
                bubble2_lines_step(tstp, sb, gb, gb, wq, wq, pairs, Complex::new(weight, 0.0));
            }
        }
    });
}
