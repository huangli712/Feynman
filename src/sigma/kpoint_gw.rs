//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_gw.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the GW approximation in momentum space
//

//!
//! The GW approximation of the lattice in momentum space
//! (`docs/theory/lattice.md`, section 6) in its explicit-spin form. With
//! the polarization of every spin channel,
//! `P_{q sigma} = -i sum_k w_k G_{k - q, sigma} G_{k sigma}`, on the
//! diagonal of the spin structure (`P^{sigma sigma'} = delta_{sigma sigma'} P_{q sigma}`),
//! and the vertex `cal{V}_q` of the spin structure (`V_q(t)` between
//! every two spins, the on-site `U(t)` between opposite spins alone),
//!
//! ```math
//! cal{P}_q = [[P_{q up}, 0], [0, P_{q down}]],  cal{V}_q = [[V_q, V_q + U], [V_q + U, V_q]],  chi_q = cal{P}_q + cal{P}_q * cal{V}_q * chi_q,
//! ```
//!
//! the susceptibility `chi` is one VIE2 of the library on the
//! `2 n x 2 n` blocks (the spin, then the site-orbital); the screened
//! interaction and the self-energy are
//!
//! ```math
//! W_q = cal{V}_q * chi_q * cal{V}_q,  Sigma^{a b}_{k sigma}(1, 2) = i sum_q w_q G^{a b}_{k - q, sigma}(1, 2) W^{sigma sigma, a b}_{q}(1, 2),
//! ```
//!
//! elementwise in the site-orbitals as the cluster GW (`gw.rs`): a spin
//! scatters through the diagonal spin block of its channel. For a
//! spin-independent Green's function the spin blocks of `chi` are `x`
//! (equal spins) and `y` (opposite spins); their sum and their difference
//! are the spin-summed and the spin-difference susceptibilities of the
//! spin-symmetric form,
//!
//! ```math
//! S_q = P_q + P_q tilde{V}_q * S_q,  D_q = P_q - P_q U * D_q,  x = (S + D) / 2,  y = (S - D) / 2,
//! ```
//!
//! with `P_q = P_{q up} = P_{q down}` and
//! `tilde{V}_q(t) = U(t) + 2 V(q, t)`, and `W^{sigma sigma}` is their
//! screened interaction `V x V + V y (V + U) + (V + U) y V + (V + U) x (V + U)`.
//! For the on-site `U` alone `x = P + (P U) * (P U) * x` with
//! `(P U)(t, t') = P(t, t') U(t')` (`P / (1 - U^2 P * P)` for a constant
//! `U`): the second Born plus its `U^4` correction, no `U^3` term. The
//! spin-summed channel `S` is the susceptibility of the `gw` example of
//! KadanoffBaym up to the momentum convention of its polarization (the
//! line `k - q` first, `P_{-q}` here); its screened interaction
//! `tilde{V} S tilde{V}` differs from `W^{sigma sigma}` at the order `U^3`
//! for the on-site interaction and at the second order with bonds
//! (`docs/theory/lattice.md`, section 6).
//!
//! *Remarks* : *Workspace*
//!
//! Three bosonic sets on the `2 n x 2 n` blocks, one per k point: the
//! kernel, its partner and the solution. The time stepping of a k point
//! needs the whole history of its own kernel and solution, so nothing of
//! them is shared between the k points: the k points run in parallel,
//! one chunk per thread with its own polarization, its own screened
//! blocks and its own VIE2 workspace of the library (`threading.rs`),
//! reset before every propagation solve. The polarization is written and
//! read within one step alone, and the screened interaction
//! `W^{sigma sigma}` is read by the self-energy of every k point in the
//! same step alone: the first is a buffer of the chunk, the second is
//! kept as the lines of the step (`kernels::StepRecords`), and the two
//! susceptibilities `chi^{sigma sigma}` and `chi^{sigma -sigma}` and the
//! screened interaction as whole blocks are built from the solution at
//! the first call of `auxiliaries` (V23b of the v5 plan).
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
use crate::model::{Coupling, Lattice};
use crate::sigma::kpoint_hf::Core;
use crate::sigma::{AuxBasis, AuxChannel, AuxQuantity, Auxiliary, SelfEnergy, SolveError};

use crate::greens::SPIN;

use crate::driver::{for_chunks, n_chunks, try_for_chunks_with};

use crate::driver::solve_vie2_mat;
use crate::kernels::{bubble1_step, bubble2_lines_of, clear_step};
use crate::model::index;
use crate::sigma::kpoint_hf::{check_layout, instantaneous};
use crate::sigma::ladder::{block, block_mut, kernels, step_blocks};

/// The stage of the VIE2 solve.
#[derive(Clone, Copy)]
enum Solve {
    /// The Matsubara component.
    Matsubara,

    /// The start-up block `0..=k`.
    Start,

    /// A propagation step.
    Step,
}

/// The bosonic sets of every k point: the kernel and its partner and
/// the solution on the `2 n x 2 n` blocks of the spin structure, and the
/// lines of the step of the screened interaction; the tools of every
/// chunk of k points.
struct Workspace {
    /// The kernel `F = -P cal{V}`.
    f: GreenSet,

    /// The partner `F^cc = -cal{V} P` of the kernel.
    fcc: GreenSet,

    /// The solution `chi`, the four spin blocks.
    chi: GreenSet,

    /// The lines of the step of the screened interaction `W^{sigma sigma}`
    /// per `(q, spin)`, the spin block following the k point (V23b of the
    /// v5 plan).
    w: Vec<StepRecords>,

    /// The polarization, the screened blocks and the VIE2 workspace of the
    /// library, one of each per chunk of k points (V23b of the v5 plan).
    tools: Vec<Tools>,

    /// The contour of the grid, for the blocks of `auxiliaries`.
    contour: Contour,

    /// The susceptibilities `chi^{sigma sigma}` and `chi^{sigma -sigma}`
    /// per `(q, spin)`: unset until the first call of `auxiliaries`,
    /// which builds them from the solution (V23b of the v5 plan).
    spins: OnceLock<(GreenSet, GreenSet)>,

    /// The screened interaction `W^{sigma sigma}` of every step record:
    /// unset until the first call of `auxiliaries` (V23b of the v5 plan).
    screened: OnceLock<GreenSet>,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone: with coincident positions
    /// (`Core::gauge_is_identity`) the approximation reads `g` itself and
    /// allocates no copy (V23 of the v5 plan).
    cell: Option<GreenSet>,
}

/// The tools of one chunk of k points: the polarization is written and
/// read within one step alone, and the screened blocks of the step are
/// copied into the lines, so every k point of the chunk reuses them.
struct Tools {
    /// The VIE2 workspace of the library.
    vie2: Vie2Workspace,

    /// The polarization `P`, the spin channels on the diagonal.
    p: ContourGreen,

    /// The screened interaction of the step, per spin.
    w: [ContourGreen; SPIN],
}

impl Workspace {
    /// The sets on a block contour of the lattice.
    fn new(ctx: &SolverContext, core: &Core) -> Workspace {
        let n = core.lattice().n_site_orbitals();
        let stacked = || {
            GreenSet::from_fn(
                ctx.contour,
                SpinLayout::Bosonic { n_orb: SPIN * n },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        // the grid of the solver with the block of the site-orbitals, and
        // with that of the stacked spin structure
        let contour = |s: usize| {
            Contour::new(
                ctx.contour.nt,
                ctx.contour.ntau,
                s as i64,
                s as i64,
                ctx.contour.tmax(),
                ctx.contour.beta,
            )
        };
        let (spin, block) = (contour(n), contour(SPIN * n));
        let tools = || Tools {
            vie2: Vie2Workspace::new(ctx.order(), SPIN * n, ctx.contour.ntau as usize),
            p: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            w: [(); SPIN].map(|()| ContourGreen::new(&spin, Sign::Bose, Complex::ZERO)),
        };
        Workspace {
            f: stacked(),
            fcc: stacked(),
            chi: stacked(),
            w: (0..SPIN * core.nk())
                .map(|_| StepRecords::new(ctx.order()))
                .collect(),
            tools: (0..n_chunks(ctx.solver.threads, core.nk()))
                .map(|_| tools())
                .collect(),
            contour: ctx.contour.clone(),
            spins: OnceLock::new(),
            screened: OnceLock::new(),
            cell: None,
        }
    }

    /// The susceptibilities of every `(q, spin)` built from the solution:
    /// the blocks `chi^{sigma sigma}` and `chi^{sigma -sigma}` of every
    /// step record, those `auxiliaries` exposes.
    fn spins_of(&self, vertex: &[Vec<DenseMat>]) -> (GreenSet, GreenSet) {
        let nk = self.chi.n_points();
        let n = self.chi.get(KPointIdx(0), 0).size1 / SPIN;
        let spin = || {
            GreenSet::from_fn(
                &self.contour,
                SpinLayout::Diagonal { n_orb: n },
                nk,
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        let (mut same, mut opp) = (spin(), spin());
        let initial = vertex[0].len() - 1;
        {
            let (same, _) = same.as_mut_slice().as_chunks_mut::<SPIN>();
            let (opp, _) = opp.as_mut_slice().as_chunks_mut::<SPIN>();
            for (q, chi) in self.chi.as_slice().iter().enumerate() {
                for tstp in (MATSUBARA..=MATSUBARA).chain(0..=self.contour.nt) {
                    split(tstp, chi, initial, &mut same[q], &mut opp[q]);
                }
            }
        }
        (same, opp)
    }

    /// The screened interaction of every `(q, spin)` built from the
    /// solution: `W^{sigma sigma}` of every step record, that
    /// `auxiliaries` exposes.
    fn screened_of(&self, vertex: &[Vec<DenseMat>]) -> GreenSet {
        let nk = self.chi.n_points();
        let n = self.chi.get(KPointIdx(0), 0).size1 / SPIN;
        let mut set = GreenSet::from_fn(
            &self.contour,
            SpinLayout::Diagonal { n_orb: n },
            nk,
            |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
        );
        {
            let (w, _) = set.as_mut_slice().as_chunks_mut::<SPIN>();
            for (q, chi) in self.chi.as_slice().iter().enumerate() {
                for tstp in (MATSUBARA..=MATSUBARA).chain(0..=self.contour.nt) {
                    screen(tstp, chi, &vertex[q], &mut w[q]);
                }
            }
        }
        set
    }

    /// The polarization and the kernel of the steps `tstps`, the solve
    /// of the stage and the screened interaction of those steps, for
    /// every k point in parallel (the start-up block solves `0..=k`
    /// after building all of its steps; a propagation step does both for
    /// its step alone). On the Matsubara stage every solve is repeated
    /// until its residual meets `residual_tol` (`solve_vie2_mat`).
    #[allow(clippy::too_many_arguments)]
    fn channels(
        &mut self,
        tstps: RangeInclusive<i64>,
        stage: Solve,
        ctx: &SolverContext,
        core: &Core,
        pairs: &[Vec<Pair>],
        vertex: &[Vec<DenseMat>],
        g: &GreenSet,
    ) -> Result<(), SolveError> {
        let Workspace {
            f,
            fcc,
            chi,
            w,
            tools,
            cell,
            ..
        } = self;
        let cell = core.cell_view(g, cell);
        let threads = ctx.solver.threads;
        // the three bosonic blocks of every k point, k point by k point
        let mut blocks: Vec<Blocks> = f
            .as_mut_slice()
            .iter_mut()
            .zip(fcc.as_mut_slice())
            .zip(chi.as_mut_slice())
            .zip(w.chunks_mut(SPIN))
            .map(|(((f, fcc), chi), w)| Blocks { f, fcc, chi, w })
            .collect();
        let tol = ctx.solver.residual_tol;
        try_for_chunks_with(threads, &mut blocks, tools, |q0, chunk, tools| {
            let Tools { vie2, p, w: buf } = tools;
            for (offset, b) in chunk.iter_mut().enumerate() {
                let q = q0 + offset;
                let Blocks { f, fcc, chi, w } = &mut *b;
                for tstp in tstps.clone() {
                    self_polarize(tstp, core, pairs, cell, p, q);
                    kernels(tstp, p, &vertex[q], -1.0, f, fcc);
                }
                solve(*tstps.end(), ctx, stage, chi, f, fcc, p, vie2).map_err(|failure| {
                    SolveError::residual(format!("chi (q = {q})"), failure, tol)
                })?;
                for tstp in tstps.clone() {
                    screen(tstp, chi, &vertex[q], buf);
                    for (lines, g) in w.iter_mut().zip(buf.iter()) {
                        lines.take(tstp, g);
                    }
                }
            }
            Ok(())
        })?;
        Ok(())
    }
}

/// The blocks of one k point, the pieces of the parallel loop.
struct Blocks<'a> {
    /// The kernel.
    f: &'a mut ContourGreen,

    /// The partner of the kernel.
    fcc: &'a mut ContourGreen,

    /// The solution.
    chi: &'a mut ContourGreen,

    /// `W^{sigma sigma}`, per spin.
    w: &'a mut [StepRecords],
}

/// The GW approximation of the lattice in momentum space.
pub struct KPointGW {
    /// The shared core.
    core: Core,

    /// The vertex `cal{V}_q(t)` of the spin structure per k point and
    /// step record (the library steps `0..=nt`, then the initial
    /// values), a `2 n x 2 n` block on the spin, then the site-orbital.
    vertex: Vec<Vec<DenseMat>>,

    /// The shared blocks; allocated at the first entry.
    workspace: Option<Workspace>,

    /// The orbital pairs of the polarization per spin: the element
    /// `(a, b)` of the spin channel on the stacked index.
    polarization: Vec<Vec<Pair>>,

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
        let mut vertex = Vec::with_capacity(lattice.nk());
        for q in 0..lattice.nk() {
            let kvec = core.kvec(q).to_vec();
            let mut vq = Vec::with_capacity(nt as usize + 2);
            for tstp in steps.clone() {
                let at = |c: &Coupling| {
                    if tstp == MATSUBARA {
                        c.initial()
                    } else {
                        c.value(tstp as f64 * hstep)
                    }
                };
                let u_at = |a: usize| {
                    if tstp == MATSUBARA {
                        lattice.u_initial(a)
                    } else {
                        lattice.u_at(a, tstp as f64 * hstep)
                    }
                };
                vq.push(stacked_vertex(&lattice.v_q(&kvec, at), u_at, s));
            }
            vertex.push(vq);
        }
        // elementwise in the orbital indices: `Sigma = i G W` of the
        // cluster GW is elementwise in the sites
        let polarization = (0..SPIN)
            .map(|spin| {
                (0..s)
                    .flat_map(|a| {
                        (0..s).map(move |b| Pair {
                            c1: spin * s + a,
                            c2: spin * s + b,
                            a1: a,
                            a2: b,
                            b1: a,
                            b2: b,
                        })
                    })
                    .collect()
            })
            .collect();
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
            workspace: None,
            polarization,
            contraction,
            sigma_h: vec![vec![DenseMat::zeros(s); SPIN * lattice.nk()]; nt as usize + 2],
        }
    }

    /// The vertex `cal{V}_q` of the spin structure of the k point `q`
    /// at the library step `tstp` (`MATSUBARA` for the initial values).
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
            workspace,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        core.fill_cell_steps(MATSUBARA..=MATSUBARA, threads, g, &mut ws.cell, ctx.contour);
        ws.channels(
            MATSUBARA..=MATSUBARA,
            Solve::Matsubara,
            ctx,
            core,
            polarization,
            vertex.as_slice(),
            g,
        )?;
        let cell = core.cell_view(g, &ws.cell);
        contract(MATSUBARA, core, threads, contraction, cell, sigma, &ws.w);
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
            workspace,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        core.fill_cell_steps(0..=k, threads, g, &mut ws.cell, ctx.contour);
        ws.channels(
            0..=k,
            Solve::Start,
            ctx,
            core,
            polarization,
            vertex.as_slice(),
            g,
        )?;
        let cell = core.cell_view(g, &ws.cell);
        for tstp in 0..=k {
            contract(tstp, core, threads, contraction, cell, sigma, &ws.w);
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
            workspace,
            polarization,
            contraction,
            sigma_h,
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        core.fill_cell_steps(tstp..=tstp, threads, g, &mut ws.cell, ctx.contour);
        ws.channels(
            tstp..=tstp,
            Solve::Step,
            ctx,
            core,
            polarization,
            vertex.as_slice(),
            g,
        )?;
        let cell = core.cell_view(g, &ws.cell);
        contract(tstp, core, threads, contraction, cell, sigma, &ws.w);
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
        // the susceptibilities are built from the solution at the first
        // call (V23b of the v5 plan)
        let (chi_same, chi_opp) = ws.spins.get_or_init(|| ws.spins_of(&self.vertex));
        let screened = ws.screened.get_or_init(|| ws.screened_of(&self.vertex));
        // per q point and spin: `chi^{sigma sigma}` as `charge` and
        // `chi^{sigma -sigma}` as `spin`, and the screened `W^{sigma sigma}`
        let mut out = Vec::new();
        for q in 0..self.core.nk() {
            for spin in 0..SPIN {
                let k = KPointIdx(q);
                out.push(Auxiliary::new(
                    AuxQuantity::Chi,
                    Some(AuxChannel::Charge),
                    Some(q),
                    Some(spin),
                    AuxBasis::SiteOrbital,
                    chi_same.get(k, spin),
                ));
                out.push(Auxiliary::new(
                    AuxQuantity::Chi,
                    Some(AuxChannel::Spin),
                    Some(q),
                    Some(spin),
                    AuxBasis::SiteOrbital,
                    chi_opp.get(k, spin),
                ));
                out.push(Auxiliary::new(
                    AuxQuantity::Screened,
                    Some(AuxChannel::Gw),
                    Some(q),
                    Some(spin),
                    AuxBasis::SiteOrbital,
                    screened.get(k, spin),
                ));
            }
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

/// The polarization `-i sum_k w_k G_k(1, 2) G_{k - q}(2, 1)` of every
/// spin channel of the k point `q` on the step `tstp`: the spin channel
/// `sigma` into the diagonal spin block `sigma` of `p`, elementwise in
/// the orbitals through the pairs of the spin.
fn self_polarize(
    tstp: i64,
    core: &Core,
    pairs: &[Vec<Pair>],
    g: &GreenSet,
    p: &mut ContourGreen,
    q: usize,
) {
    let w = -core.weight();
    clear_step(tstp, p);
    for k in 0..core.nk() {
        let kq = core.difference(k, q);
        for (spin, pairs_spin) in pairs.iter().enumerate() {
            // `G_k(1, 2) G_{k - q}(2, 1)`: the first line at `k`
            let a = g.get(KPointIdx(k), spin);
            let b = g.get(KPointIdx(kq), spin);
            bubble1_step(tstp, p, a, a, b, b, pairs_spin, Complex::new(w, 0.0));
        }
    }
}

/// Solves the susceptibility of the step: `chi` from `(F, F^cc)` with
/// the source `p`; on the Matsubara stage it is the fixed-point solve of
/// `solve_vie2_mat`, whose failure is returned.
#[allow(clippy::too_many_arguments)]
fn solve(
    tstp: i64,
    ctx: &SolverContext,
    stage: Solve,
    chi: &mut ContourGreen,
    f: &ContourGreen,
    fcc: &ContourGreen,
    p: &ContourGreen,
    vie2: &mut Vie2Workspace,
) -> Result<(), Vie2Failure> {
    let (beta, h) = (ctx.solver.beta, ctx.hstep());
    match stage {
        Solve::Matsubara => {
            solve_vie2_mat(chi, f, fcc, p, ctx.integ, beta, ctx.solver.residual_tol)
        }
        Solve::Start => {
            vie2_start(chi, f, fcc, p, tstp, beta, h);
            Ok(())
        }
        Solve::Step => {
            vie2.reset();
            vie2_timestep_ws(tstp, chi, f, fcc, p, ctx.integ, beta, h, vie2);
            Ok(())
        }
    }
}

/// Screens the solution of the step, `W = cal{V} chi cal{V}` of the step
/// into the diagonal spin block `w[sigma]`; the vertices at the two time
/// arguments of every block.
fn screen(tstp: i64, chi: &ContourGreen, vertex: &[DenseMat], w: &mut [ContourGreen]) {
    let (d, d2) = (chi.size1, chi.size2);
    let n = d / SPIN;
    let initial = vertex.len() - 1;
    for (c, k, first, second) in step_blocks(tstp, chi, initial) {
        let xb = DenseMat::from_slice(d, d2, block(chi, c, k));
        let wb = vertex[first].mat_mul(&xb).mat_mul(&vertex[second]);
        for (s, w) in w.iter_mut().enumerate() {
            block_mut(w, c, k).copy_from_slice(part(&wb, n, s, s).raw());
        }
    }
}

/// Splits the solution of the step into its spin blocks, per spin
/// `chi^{sigma sigma}` into `same[sigma]` and `chi^{sigma -sigma}` into
/// `opp[sigma]`.
fn split(
    tstp: i64,
    chi: &ContourGreen,
    initial: usize,
    same: &mut [ContourGreen],
    opp: &mut [ContourGreen],
) {
    let (d, d2) = (chi.size1, chi.size2);
    let n = d / SPIN;
    for (c, k, _, _) in step_blocks(tstp, chi, initial) {
        let xb = DenseMat::from_slice(d, d2, block(chi, c, k));
        for s in 0..SPIN {
            let o = SPIN - 1 - s;
            block_mut(&mut same[s], c, k).copy_from_slice(part(&xb, n, s, s).raw());
            block_mut(&mut opp[s], c, k).copy_from_slice(part(&xb, n, s, o).raw());
        }
    }
}

/// The spin block `(s0, s1)`, `n x n`, of a `2 n x 2 n` block on the
/// spin, then the site-orbital.
fn part(m: &DenseMat, n: usize, s0: usize, s1: usize) -> DenseMat {
    let mut out = DenseMat::zeros(n);
    for a in 0..n {
        for b in 0..n {
            out.set(a, b, m.get(s0 * n + a, s1 * n + b));
        }
    }
    out
}

/// The vertex `cal{V}` of the spin structure, a `2 n x 2 n` block on the
/// spin, then the site-orbital: `v` between every two spins and the
/// on-site `u` of a site-orbital between opposite spins alone.
fn stacked_vertex(v: &DenseMat, u: impl Fn(usize) -> f64, n: usize) -> DenseMat {
    let mut out = DenseMat::zeros(SPIN * n);
    for s in 0..SPIN {
        for t in 0..SPIN {
            for a in 0..n {
                for b in 0..n {
                    let mut x = v.get(a, b);
                    if s != t && a == b {
                        x += Complex::new(u(a), 0.0);
                    }
                    out.set(s * n + a, t * n + b, x);
                }
            }
        }
    }
    out
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`:
/// `Sigma^{a b}_{k sigma} = i sum_q w_q G^{a b}_{k - q, sigma} W^{sigma sigma, a b}_q`,
/// elementwise in the orbital indices as the cluster GW; the `(k, spin)`
/// in parallel.
fn contract(
    tstp: i64,
    core: &Core,
    threads: usize,
    pairs: &[Pair],
    g: &GreenSet,
    sigma: &mut GreenSet,
    w: &[StepRecords],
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
                let wq = w[q * SPIN + spin].lines(tstp);
                bubble2_lines_of(tstp, sb, gb, gb, wq, pairs, Complex::new(weight, 0.0));
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Term;

    /// The vertex `cal{V}` of the spin structure: `V(q)` between every
    /// two spins, the on-site `U` of a site-orbital between opposite
    /// spins alone, on the stacked index `spin * n + a`; and the spin
    /// block of a `2 n x 2 n` block.
    #[test]
    fn vertex_in_the_spin_structure() {
        let c = Coupling::constant;
        let lattice = Lattice::new(
            vec![2],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![c(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: c(-1.0),
            }],
            vec![c(2.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: c(0.5),
            }],
            c(0.0),
        )
        .unwrap();
        let gw = KPointGW::new(&lattice, 4, 0.1);
        for q in 0..2 {
            let v = lattice.v_q(gw.core.kvec(q), Coupling::initial).get(0, 0).re;
            let m = gw.vertex_at(0, q);
            assert_eq!(
                (
                    m.get(0, 0).re,
                    m.get(1, 1).re,
                    m.get(0, 1).re,
                    m.get(1, 0).re
                ),
                (v, v, v + 2.0, v + 2.0)
            );
        }
        let mut m = DenseMat::zeros(4);
        for i in 0..4 {
            for j in 0..4 {
                m.set(i, j, Complex::new((i * 4 + j) as f64, 0.0));
            }
        }
        assert_eq!(part(&m, 2, 1, 0).get(0, 1).re, 9.0);
        assert_eq!(part(&m, 2, 0, 1).get(1, 1).re, 7.0);
    }
}
