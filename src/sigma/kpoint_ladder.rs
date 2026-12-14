//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_ladder.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the shared core of the momentum-space T-matrix approximations
//

//!
//! The shared core of the T-matrix approximations in momentum space
//! (`docs/theory/kpoint_ladder.md`): the particle-particle and the
//! particle-hole ladders of the on-site interaction, written in terms of
//! one channel (the bubble, the sign of the ladder equation and the
//! self-energy contraction). With the momentum-space Green's function
//! in the cell-periodic gauge, the bubbles at the momentum `q` of spin
//! `sigma` are
//!
//! ```math
//! Phi_{q sigma} = -i sum_k w_k G_{k sigma}(1, 2) G_{q - k, -sigma}(1, 2),  (pp)
//! Psi_{q sigma} = -i sum_k w_k G_{k sigma}(1, 2) G_{k - q, -sigma}(2, 1),  (ph)
//! ```
//!
//! the ladder `T + s Q U T = Q` of the sign `s` (`s = + 1` for both
//! channels, the alternating chain `T = Q - Q U T`) solved by the VIE2 of
//! the library through the kernels and the screening of `ladder.rs` (the
//! same functions as the cluster ladders), `W = U T U`, and the self-energy
//!
//! ```math
//! Sigma_{k sigma} = i sum_q w_q W_{q sigma}(1, 2) G_{q - k, -sigma}(2, 1),  (pp)
//! Sigma_{k sigma} = i sum_q w_q W_{q sigma}(1, 2) G_{k - q, -sigma}(1, 2),  (ph)
//! ```
//!
//! elementwise in the site-orbitals of the cell. The instantaneous part
//! is the Hartree-Fock block of the momentum-space Hartree-Fock.
//!
//! *Remarks* : *Workspace*
//!
//! Four bosonic sets, one block per `(q, spin)`: the kernel, its
//! partner, the solution, and the lines of the step of the screened
//! ladder, and the cell-periodic copy of the step. The time stepping of a
//! `(q, spin)` needs the whole history of its own kernel and solution,
//! so nothing is shared between the channels: the k points run in
//! parallel, one chunk per thread with its own bubble, its own screened
//! block and its own VIE2 workspace of the library (`threading.rs`),
//! reset before every propagation solve. The bubble is written and read
//! within one step alone, and the screened ladder is read by the
//! self-energy of every k point in the same step alone: the first is a
//! buffer of the chunk, the second is kept as the lines of the step
//! (`kernels::StepRecords`), and as whole blocks it is built from the
//! solution at the first call of `auxiliaries` (V23b of the v5 plan).
//!
//! The on-site `U` alone: a lattice with non-local bonds takes the pair
//! basis of `kpoint_pairs.rs`, which shares the solve of the VIE2.
//!

use std::ops::RangeInclusive;
use std::sync::OnceLock;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign};
use kadanoffbaym::vie2::Vie2Workspace;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::vie2::{vie2_start, vie2_timestep_ws};

use crate::driver::SolverContext;
use crate::driver::Vie2Failure;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use crate::kernels::{Pair, StepRecords};
use crate::model::Lattice;
use crate::sigma::kpoint_hf::Core;
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, SolveError};

use crate::greens::SPIN;

use crate::driver::{for_chunks, n_chunks, try_for_chunks_with};

use crate::driver::solve_vie2_mat;
use crate::kernels::{bubble1_step, bubble2_lines_of, bubble2_lines_step, clear_step};
use crate::model::index;
use crate::sigma::kpoint_hf::{check_layout, instantaneous};
use crate::sigma::ladder::{kernels, screen};

use crate::sigma::channel_pair;

/// The stage of the VIE2 solve.
#[derive(Clone, Copy)]
pub(crate) enum Solve {
    /// The Matsubara component.
    Matsubara,

    /// The start-up block `0..=k`.
    Start,

    /// A propagation step.
    Step,
}

/// The ladder channel of an approximation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Channel {
    /// The particle-particle channel: the pair bubble, the sign `+1`.
    Pair,

    /// The particle-hole channel: the particle-hole bubble, the sign `+1`
    /// as the particle-particle one (`tph.rs`).
    Hole,
}

impl Channel {
    /// The sign of the ladder kernel `F = s Q U`: `+1` for the
    /// particle-particle channel and for the particle-hole one (`tph.rs`).
    pub(crate) fn sign(self) -> f64 {
        match self {
            Channel::Pair => 1.0,
            Channel::Hole => 1.0,
        }
    }
}

/// The bosonic sets of every `(q, spin)`, the tools of every chunk of
/// blocks, and the cell-periodic copy of the step.
struct Workspace {
    /// The kernel `F = s Q U`.
    kernel: GreenSet,

    /// The partner `F^cc = s U Q` of the kernel.
    kernel_cc: GreenSet,

    /// The solution `T` of the ladder equation.
    solution: GreenSet,

    /// The lines of the step records of the screened ladder `W = U T U`
    /// per `(q, spin)`, the spin block following the k point (V23b of the
    /// v5 plan).
    screened: Vec<StepRecords>,

    /// The bubble, the screened block of the step and the VIE2 workspace
    /// of the library, one of each per chunk of `(q, spin)` blocks (V23b
    /// of the v5 plan).
    tools: Vec<Tools>,

    /// The contour of the grid, for the blocks of `auxiliaries`.
    contour: Contour,

    /// The screened ladder of every step record: unset until the first
    /// call of `auxiliaries` (V23b of the v5 plan).
    blocks: OnceLock<GreenSet>,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone: with coincident positions
    /// (`Core::gauge_is_identity`) the approximation reads `g` itself and
    /// allocates no copy (V23 of the v5 plan).
    cell: Option<GreenSet>,
}

/// The tools of one chunk of `(q, spin)` blocks: the bubble is written
/// and read within one step alone, and the screened block of the step is
/// copied into the lines, so every block of the chunk reuses them.
struct Tools {
    /// The VIE2 workspace of the library.
    vie2: Vie2Workspace,

    /// The bubble `Q`, the source of the ladder equation.
    source: ContourGreen,

    /// The screened ladder `W = U T U` of the step.
    screened: ContourGreen,
}

impl Workspace {
    /// The sets on a block contour of the site-orbitals of the lattice.
    fn new(ctx: &SolverContext, core: &Core) -> Workspace {
        let n = core.lattice().n_site_orbitals();
        let build = || {
            GreenSet::from_fn(
                ctx.contour,
                SpinLayout::Diagonal { n_orb: n },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        // the grid of the solver with the block of the site-orbitals
        let block = Contour::new(
            ctx.contour.nt,
            ctx.contour.ntau,
            n as i64,
            n as i64,
            ctx.contour.tmax(),
            ctx.contour.beta,
        );
        let tools = || Tools {
            vie2: Vie2Workspace::new(ctx.order(), n, ctx.contour.ntau as usize),
            source: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            screened: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
        };
        Workspace {
            kernel: build(),
            kernel_cc: build(),
            solution: build(),
            screened: (0..SPIN * core.nk())
                .map(|_| StepRecords::new(ctx.order()))
                .collect(),
            tools: (0..n_chunks(ctx.solver.threads, SPIN * core.nk()))
                .map(|_| tools())
                .collect(),
            contour: ctx.contour.clone(),
            blocks: OnceLock::new(),
            cell: None,
        }
    }

    /// The screened ladder of every `(q, spin)` built from the solution:
    /// `W = U T U` of every step record, that `auxiliaries` exposes.
    fn screened_of(&self, vertex: &[DenseMat]) -> GreenSet {
        let nk = self.solution.n_points();
        let n = self.solution.get(KPointIdx(0), 0).size1;
        let mut set = GreenSet::from_fn(
            &self.contour,
            SpinLayout::Diagonal { n_orb: n },
            nk,
            |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
        );
        {
            let w = set.as_mut_slice();
            for (i, t) in self.solution.as_slice().iter().enumerate() {
                for tstp in (MATSUBARA..=MATSUBARA).chain(0..=self.contour.nt) {
                    screen(tstp, t, vertex, &mut w[i]);
                }
            }
        }
        set
    }

    /// The bubble and the kernel of the steps `tstps` and the solve of
    /// the stage, then the screened ladder of the steps, for every
    /// `(q, spin)` in parallel (the start-up block builds `0..=k` and
    /// screens all of them; a propagation step does both for its step
    /// alone). On the Matsubara stage every solve is repeated until its
    /// residual meets `residual_tol` (`solve_vie2_mat`).
    #[allow(clippy::too_many_arguments)]
    fn channels(
        &mut self,
        tstps: RangeInclusive<i64>,
        stage: Solve,
        ctx: &SolverContext,
        core: &Core,
        channel: Channel,
        pairs: &[Pair],
        vertex: &[DenseMat],
        g: &GreenSet,
    ) -> Result<(), SolveError> {
        let Workspace {
            kernel,
            kernel_cc,
            solution,
            screened,
            tools,
            cell,
            ..
        } = self;
        let cell = core.cell_view(g, cell);
        let threads = ctx.solver.threads;
        // the three bosonic blocks and the lines of every `(q, spin)`,
        // channel by channel
        let mut blocks: Vec<_> = kernel
            .as_mut_slice()
            .iter_mut()
            .zip(kernel_cc.as_mut_slice())
            .zip(solution.as_mut_slice())
            .zip(screened.iter_mut())
            .collect();
        let tol = ctx.solver.residual_tol;
        try_for_chunks_with(threads, &mut blocks, tools, |q0, chunk, tools| {
            let Tools {
                vie2,
                source,
                screened: w,
            } = tools;
            for (offset, (((f, fcc), t), lines)) in chunk.iter_mut().enumerate() {
                let i = q0 + offset;
                let (q, spin) = (i / SPIN, i % SPIN);
                for tstp in tstps.clone() {
                    bubble(tstp, core, channel, pairs, cell, source, q, spin);
                    kernels(tstp, source, vertex, channel.sign(), f, fcc);
                }
                solve(*tstps.end(), ctx, stage, t, f, fcc, source, vie2).map_err(|failure| {
                    SolveError::residual(format!("T (q = {q}, spin = {spin})"), failure, tol)
                })?;
                for tstp in tstps.clone() {
                    screen(tstp, t, vertex, w);
                    lines.take(tstp, w);
                }
            }
            Ok(())
        })?;
        Ok(())
    }
}

/// The T-matrix approximation of the channel `channel` in momentum
/// space; the approximations `kpoint_tpp.rs` and `kpoint_tph.rs` wrap
/// it.
pub(crate) struct Ladder {
    /// The shared core.
    core: Core,

    /// The ladder channel.
    channel: Channel,

    /// The name of the approximation in the messages.
    name: &'static str,

    /// The on-site vertex `U(t)`, a diagonal block per step record (the
    /// library steps `0..=nt`, then the initial values).
    vertex: Vec<DenseMat>,

    /// The elementwise pairs of the site-orbitals of the bubbles and of
    /// the self-energy contraction.
    pairs: Vec<Pair>,

    /// The bosonic sets; allocated at the first entry.
    workspace: Option<Workspace>,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara
    /// slot, per `(k, spin)`; recorded for the energy observables.
    sigma_h: Vec<Vec<DenseMat>>,
}

impl Ladder {
    /// The auxiliary blocks of the solved ladder (V6e of the v4 plan):
    /// `chi`, the solution, and `screened`, of every `(q, spin)` block on
    /// the site-orbitals.
    pub(crate) fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.workspace.as_ref() else {
            return Vec::new();
        };
        let channel = match self.channel {
            Channel::Pair => AuxChannel::Pair,
            Channel::Hole => AuxChannel::Hole,
        };
        // the screened ladder is built from the solution at the first call
        // (V23b of the v5 plan); the spin block follows the q point in the
        // flat index
        let screened = ws.blocks.get_or_init(|| ws.screened_of(&self.vertex));
        ws.solution
            .as_slice()
            .iter()
            .zip(screened.as_slice())
            .enumerate()
            .flat_map(|(i, (solution, screened))| {
                channel_pair(
                    channel,
                    Some(i / SPIN),
                    Some(i % SPIN),
                    AuxBasis::SiteOrbital,
                    solution,
                    screened,
                )
            })
            .collect()
    }
    /// The core for `lattice` on a grid with `nt` real-time steps of
    /// `hstep`: the on-site ladder alone; panics when the lattice has a
    /// non-local `V` term, whose ladder is the pair basis of
    /// `kpoint_pairs.rs`.
    pub(crate) fn new(
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
        channel: Channel,
        name: &'static str,
    ) -> Ladder {
        assert!(nt >= 1, "{name}: at least one real-time step");
        assert!(
            !lattice.has_v(),
            "{name}: the lattice has a non-local V term; its ladder is the pair basis of docs/theory/kpoint_ladder.md, section 6 (kpoint_pairs.rs)"
        );
        let core = Core::new(lattice);
        let s = lattice.n_site_orbitals();
        Ladder {
            core,
            channel,
            name,
            vertex: vertex(lattice, nt, hstep),
            pairs: pairs(s),
            workspace: None,
            sigma_h: vec![vec![DenseMat::zeros(s); SPIN * lattice.nk()]; nt as usize + 2],
        }
    }

    /// The block of `Sigma^HF` of the k point `k` and the spin `spin`
    /// written for the library step `tstp` (`MATSUBARA` for the
    /// Matsubara slot) by the latest entry.
    pub(crate) fn sigma_at(&self, tstp: i64, k: usize, spin: usize) -> &DenseMat {
        &self.sigma_h[index(tstp, self.sigma_h.len())][k * SPIN + spin]
    }

    /// Allocates the workspace at the first entry.
    fn prepare(&mut self, ctx: &SolverContext, g: &GreenSet) {
        check_layout(&self.core, g, self.name);
        if self.workspace.is_none() {
            self.workspace = Some(Workspace::new(ctx, &self.core));
        }
    }

    /// The entries of a run in terms of the steps whose cell-periodic
    /// copy is made before the solve (`tstps`) and the stage: the
    /// channels, then the self-energy contraction of every step, the
    /// restoration of the gauge and the instantaneous part.
    fn write(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        stage: Solve,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.prepare(ctx, g);
        let Ladder {
            core,
            channel,
            vertex,
            pairs,
            workspace,
            sigma_h,
            ..
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        core.fill_cell_steps(tstps.clone(), threads, g, &mut ws.cell, ctx.contour);
        ws.channels(tstps.clone(), stage, ctx, core, *channel, pairs, vertex, g)?;
        let cell = core.cell_view(g, &ws.cell);
        for tstp in tstps {
            contract(
                tstp,
                core,
                threads,
                *channel,
                pairs,
                cell,
                sigma,
                &ws.screened,
            );
            core.restore_step(tstp, threads, sigma);
            instantaneous(core, None, ctx, tstp, g, h_eff, sigma_h);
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
        self.write(
            ctx,
            MATSUBARA..=MATSUBARA,
            Solve::Matsubara,
            g,
            sigma,
            h_eff,
        )
    }

    /// The start-up steps `0..=k`.
    pub(crate) fn start(
        &mut self,
        ctx: &SolverContext,
        g: &GreenSet,
        sigma: &mut GreenSet,
        h_eff: &mut HamiltonianSet,
    ) -> Result<(), SolveError> {
        self.write(ctx, 0..=ctx.order(), Solve::Start, g, sigma, h_eff)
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
        self.write(ctx, tstp..=tstp, Solve::Step, g, sigma, h_eff)
    }
}

/// The on-site vertex `U(t)` of the lattice per step record (the
/// library steps `0..=nt`, then the initial values): a diagonal block of
/// the site-orbitals of the cell per record.
pub(crate) fn vertex(lattice: &Lattice, nt: i64, hstep: f64) -> Vec<DenseMat> {
    let s = lattice.n_site_orbitals();
    (0..=nt)
        .chain([MATSUBARA])
        .map(|tstp| {
            let mut d = DenseMat::zeros(s);
            for a in 0..s {
                let ua = if tstp == MATSUBARA {
                    lattice.u_initial(a)
                } else {
                    lattice.u_at(a, tstp as f64 * hstep)
                };
                d.set(a, a, Complex::new(ua, 0.0));
            }
            d
        })
        .collect()
}

/// The elementwise pairs of the site-orbitals of a cell of `s`
/// site-orbitals: the element `(a, b)` of every line.
pub(crate) fn pairs(s: usize) -> Vec<Pair> {
    let mut pairs = Vec::with_capacity(s * s);
    for a in 0..s {
        for b in 0..s {
            pairs.push(Pair {
                c1: a,
                c2: b,
                a1: a,
                a2: b,
                b1: a,
                b2: b,
            });
        }
    }
    pairs
}

/// The bubble of the channel at the k point `q` and the spin `spin` on
/// the step `tstp`: `-i sum_k w_k G_{k spin}(1, 2)` times the
/// opposite-spin line at `(q - k, (1, 2))` (particle-particle) or at
/// `(k - q, (2, 1))` (particle-hole), into `b`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bubble(
    tstp: i64,
    core: &Core,
    channel: Channel,
    pairs: &[Pair],
    cell: &GreenSet,
    b: &mut ContourGreen,
    q: usize,
    spin: usize,
) {
    clear_step(tstp, b);
    let alpha = Complex::new(-core.weight(), 0.0);
    for k in 0..core.nk() {
        let other = match channel {
            Channel::Pair => core.difference(q, k),
            Channel::Hole => core.difference(k, q),
        };
        let a = cell.get(KPointIdx(k), spin);
        let c = cell.get(KPointIdx(other), SPIN - 1 - spin);
        match channel {
            Channel::Pair => bubble2_lines_step(tstp, b, a, a, c, c, pairs, alpha),
            Channel::Hole => bubble1_step(tstp, b, a, a, c, c, pairs, alpha),
        }
    }
}

/// The solution `T` of the step: one VIE2 of the library; on the
/// Matsubara stage it is the fixed-point solve of `solve_vie2_mat`, whose
/// failure is returned.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve(
    tstp: i64,
    ctx: &SolverContext,
    stage: Solve,
    t: &mut ContourGreen,
    f: &ContourGreen,
    fcc: &ContourGreen,
    b: &ContourGreen,
    vie2: &mut Vie2Workspace,
) -> Result<(), Vie2Failure> {
    let (beta, h) = (ctx.solver.beta, ctx.hstep());
    match stage {
        Solve::Matsubara => solve_vie2_mat(t, f, fcc, b, ctx.integ, beta, ctx.solver.residual_tol),
        Solve::Start => {
            vie2_start(t, f, fcc, b, tstp, beta, h);
            Ok(())
        }
        Solve::Step => {
            vie2.reset();
            vie2_timestep_ws(tstp, t, f, fcc, b, ctx.integ, beta, h, vie2);
            Ok(())
        }
    }
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`:
/// `i sum_q w_q W_{q sigma}(1, 2)` times the opposite-spin line at
/// `(q - k, (2, 1))` (particle-particle) or at `(k - q, (1, 2))`
/// (particle-hole), elementwise in the site-orbitals; the `(k, spin)`
/// in parallel.
#[allow(clippy::too_many_arguments)]
pub(crate) fn contract(
    tstp: i64,
    core: &Core,
    threads: usize,
    channel: Channel,
    pairs: &[Pair],
    cell: &GreenSet,
    sigma: &mut GreenSet,
    screened: &[StepRecords],
) {
    let (nk, weight) = (core.nk(), core.weight());
    let gs = cell.as_slice();
    let alpha = Complex::new(weight, 0.0);
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            clear_step(tstp, sb);
            for q in 0..nk {
                let other = match channel {
                    Channel::Pair => core.difference(q, k),
                    Channel::Hole => core.difference(k, q),
                };
                let gb = &gs[other * SPIN + (SPIN - 1 - spin)];
                let wq = screened[q * SPIN + spin].lines(tstp);
                match channel {
                    Channel::Pair => bubble1_step(tstp, sb, wq, wq, gb, gb, pairs, alpha),
                    Channel::Hole => bubble2_lines_of(tstp, sb, gb, gb, wq, pairs, alpha),
                }
            }
        }
    });
}
