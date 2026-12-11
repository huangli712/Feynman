//
// Project : QuYuan (曲院)
// File    : src/sigma/cross.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the cross diagram of the Hubbard-Holstein approximation
//

//!
//! The cross diagram of the Hubbard-Holstein approximation
//! (`docs/theory/migdal.md`, section 4): the second-order term of the
//! mixed skeleton functional with one on-site `U` vertex and one phonon
//! line, of the order `U g^2`, on a lattice of `s` site-orbitals per
//! cell. With the pairwise bubbles of the spin `s` at the transfer `Q`,
//! in the convention of the second Born self-energy (`lattice.md`),
//!
//! ```math
//! P^{s, a b}_Q (1, 2) = - i sum_k w_k G^{a b}_{k s} (1, 2) G^{b a}_{k - Q, s} (2, 1),
//! ```
//!
//! the electron self-energy is
//!
//! ```math
//! Sigma^{cross, a b}_{k sigma} (1, 2) = i sum_q w_q G^{a b}_{k - q, sigma} (1, 2)
//!     [ U_a (1) g_{-q}^2 sum_c ( P^{-sigma, a c}_q * D_{-q} ) (1, 2)
//!     + U_b (2) g_{-q}^2 sum_c ( D_{-q} * P^{-sigma, c b}_q ) (1, 2) ],
//! ```
//!
//! the convolutions element by element with the screened propagator
//! `S_{-q} = g_{-q} g_{-q} D_{-q}` on the diagonal, the row `a` of the
//! first (the site-orbital of `U` at the first argument) and the column
//! `b` of the second (the site-orbital of `U` at the second argument);
//! the line `G_{k - q}` goes with the mode `-q` because the vertex at
//! the first argument of `D_q` carries the density `n_q` (the two
//! pairings agree on a lattice with inversion symmetry); and the cross
//! polarization, `- 2` times the derivative of the same functional with
//! respect to `D_q`, is added to the polarization `Pi_q` of the Migdal
//! part before the phonon propagator is solved:
//!
//! ```math
//! Pi^{cross}_q (1, 2) = g_q (1) g_q (2) sum_s sum_{c d} ( P^{-s}_{-q} * U * P^s_{-q} )^{c d} (1, 2),
//! ```
//!
//! the total sum of the elements of the matrix convolution, `U` at the
//! internal argument. For one site-orbital per cell the bubbles are
//! scalar and the equations are those of `migdal.md`; a lattice with
//! inversion symmetry has `P_{-q} = P_q` there. The sign is fixed by the
//! exact diagonalization: on the atom off half filling the error of the
//! density per `U g^2` is `-1.5` without the diagram and zero within
//! `2e-2` with it (`tests/holstein.rs`, case H11).
//!
//! The energy of the diagram splits between the two interaction columns:
//! `E_ep` of the Migdal part is evaluated with the total polarization and
//! so carries `E_ep^{cross} = i sum_q w_q ( D_q * Pi^{cross}_q )^< (t, t)`
//! (`KPointMigdal::extra_correlation_at`), and the equations of motion
//! give `Re Tr[ Sigma^{cross} G ] = 2 E_U^{cross} + E_ep^{cross}`, so the
//! Hubbard column takes the Galitskii term `1 / 2 Re Tr[ Sigma^{cross} G ]`
//! (the library's `correlation_energy`) less one half of `E_ep^{cross}`
//! (`src/run/holstein.rs`).
//!
//! *Remarks* : *Limits*
//!
//! `U = 0` or `g = 0` gives zero. The instantaneous part is zero.
//

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::convolution::ConvWorkspace;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::convolution::{conv_mat, convolution_timestep};

use crate::driver::SolverContext;
use crate::greens::{GreenSet, KPointIdx, SpinLayout};
use crate::kernels::Pair;
use crate::model::Holstein;
use crate::sigma::SolveError;
use crate::sigma::kpoint_hf::Core;

use crate::driver::{for_chunks, for_chunks_with, n_chunks};
use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step};
use crate::sigma::kpoint_hf::check_layout;
use crate::sigma::ladder::{block, block_mut, step_blocks};

use crate::greens::SPIN;

/// The bosonic sets of the bubbles of one spin, per q point.
struct SpinSets {
    /// The bubbles `P_q` (the transfer `q`), the operands of the
    /// self-energy.
    bubble: GreenSet,

    /// The bubbles `P_{-q}` (the transfer `-q`), the operands of the
    /// polarization.
    mirror: GreenSet,

    /// The Matsubara component of `mirror` scaled by the initial `U` on
    /// the rows, `U^{M} P_{-q}`: the operand of the Matsubara
    /// polarization convolution. It is written on the Matsubara entry
    /// alone, so it lives on a contour of one real-time step (V23 of the
    /// v5 plan).
    scaled: GreenSet,

    /// The polarization convolutions `P^{-s}_{-q} * U * P^s_{-q}` of
    /// `prepare`, then the convolutions `P_q * S_{-q}` of `add`.
    forward: GreenSet,

    /// The convolutions `S_{-q} * P_q` of `add`.
    backward: GreenSet,

    /// The brackets `U (1)` times the row sums of `forward` plus
    /// `U (2)` times the column sums of `backward`.
    combined: GreenSet,
}

/// The convolution workspaces of the library for one chunk of q points.
struct Tools {
    /// The convolution workspace of the first operand.
    forward: ConvWorkspace,

    /// The convolution workspace of the second operand.
    backward: ConvWorkspace,
}

/// The bosonic sets of every q point and the cell-periodic copy of the
/// step.
struct Workspace {
    /// The sets of the bubbles of spin up and of spin down.
    spins: [SpinSets; SPIN],

    /// The screened propagators `S_{-q} = g_{-q} g_{-q} D_{-q}` on the
    /// diagonal.
    screened: GreenSet,

    /// The workspaces of the library, one group per chunk of q points.
    tools: Vec<Tools>,

    /// The step blocks of `g` in the cell-periodic gauge, for a basis of
    /// several positions alone: with coincident positions
    /// (`Core::gauge_is_identity`) the approximation reads `g` itself and
    /// allocates no copy (V23 of the v5 plan).
    cell: Option<GreenSet>,

    /// The cross polarizations `Pi^{cross}_q`, one scalar per q point.
    mixed: GreenSet,
}

impl Workspace {
    /// The sets on the contour of the solver for `s` site-orbitals.
    fn new(ctx: &SolverContext, core: &Core, s: usize) -> Workspace {
        let build = |n_orb: usize| {
            GreenSet::from_fn(
                ctx.contour,
                SpinLayout::Bosonic { n_orb },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        // the scaled Matsubara operand on a contour of one real-time step:
        // only its Matsubara component is ever written or read
        let mat_only = Contour::new(
            1,
            ctx.contour.ntau,
            s as i64,
            s as i64,
            ctx.contour.tmax(),
            ctx.contour.beta,
        );
        let sets = || SpinSets {
            bubble: build(s),
            mirror: build(s),
            scaled: GreenSet::from_fn(
                &mat_only,
                SpinLayout::Bosonic { n_orb: s },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            ),
            forward: build(s),
            backward: build(s),
            combined: build(s),
        };
        let tools = (0..n_chunks(ctx.solver.threads, core.nk()))
            .map(|_| Tools {
                forward: ConvWorkspace::new(s, s, s, s),
                backward: ConvWorkspace::new(s, s, s, s),
            })
            .collect();
        Workspace {
            spins: [sets(), sets()],
            screened: build(s),
            tools,
            cell: None,
            mixed: build(1),
        }
    }

    /// The mutable blocks of every q point: the cross polarization, the
    /// screened propagator, then per spin the bubble, the mirrored
    /// bubble, the scaled Matsubara operand, the two convolutions and the
    /// bracket; the states of the chunking.
    fn blocks<'a>(
        spins: &'a mut [SpinSets; SPIN],
        screened: &'a mut GreenSet,
        mixed: &'a mut GreenSet,
    ) -> Vec<Box<[&'a mut ContourGreen; 14]>> {
        let [up, down] = spins;
        let SpinSets {
            bubble: b_up,
            mirror: m_up,
            scaled: s_up,
            forward: f_up,
            backward: k_up,
            combined: c_up,
        } = up;
        let SpinSets {
            bubble: b_down,
            mirror: m_down,
            scaled: s_down,
            forward: f_down,
            backward: k_down,
            combined: c_down,
        } = down;
        mixed
            .as_mut_slice()
            .iter_mut()
            .zip(screened.as_mut_slice().iter_mut())
            .zip(b_up.as_mut_slice().iter_mut())
            .zip(m_up.as_mut_slice().iter_mut())
            .zip(s_up.as_mut_slice().iter_mut())
            .zip(f_up.as_mut_slice().iter_mut())
            .zip(k_up.as_mut_slice().iter_mut())
            .zip(c_up.as_mut_slice().iter_mut())
            .zip(b_down.as_mut_slice().iter_mut())
            .zip(m_down.as_mut_slice().iter_mut())
            .zip(s_down.as_mut_slice().iter_mut())
            .zip(f_down.as_mut_slice().iter_mut())
            .zip(k_down.as_mut_slice().iter_mut())
            .zip(c_down.as_mut_slice().iter_mut())
            .map(
                |(
                    ((((((((((((m, scr), b0), n0), s0), f0), k0), c0), b1), n1), s1), f1), k1),
                    c1,
                )| {
                    Box::new([m, scr, b0, n0, s0, f0, k0, c0, b1, n1, s1, f1, k1, c1])
                        as Box<[&'a mut ContourGreen; 14]>
                },
            )
            .collect()
    }
}

/// The bubble `P_q` of the spin `spin` on the step `tstp`,
/// `- i w sum_k G^{a b}_{k} (1, 2) G^{b a}_{k - q} (2, 1)` for every pair
/// `(a, b)` of site-orbitals (the convention of the second Born
/// self-energy), from the cell-periodic copy `cell`; with `mirror` the
/// bubble `P_{-q}` at the transfer `-q`, the line at `k - q` carrying
/// the first argument.
#[allow(clippy::too_many_arguments)]
fn polarize(
    tstp: i64,
    core: &Core,
    pairs: &[Pair],
    cell: &[ContourGreen],
    spin: usize,
    q: usize,
    mirror: bool,
    p: &mut ContourGreen,
) {
    clear_step(tstp, p);
    let alpha = Complex::new(-core.weight(), 0.0);
    for k in 0..core.nk() {
        let kmq = core.difference(k, q);
        let (first, second) = if mirror {
            (&cell[kmq * SPIN + spin], &cell[k * SPIN + spin])
        } else {
            (&cell[k * SPIN + spin], &cell[kmq * SPIN + spin])
        };
        bubble1_step(tstp, p, first, first, second, second, pairs, alpha);
    }
}

/// Writes `y = g_q g_q x` of the step `tstp` on the diagonal in the
/// site-orbitals, the vertex product at the two time arguments of every
/// block (`g` per step record, the last record the initial values).
fn screen(tstp: i64, x: &ContourGreen, g: &[Vec<f64>], q: usize, s: usize, y: &mut ContourGreen) {
    let initial = g.len() - 1;
    for (c, k, first, second) in step_blocks(tstp, x, initial) {
        let v = Complex::new(g[first][q] * g[second][q], 0.0) * block(x, c, k)[0];
        for a in 0..s {
            block_mut(y, c, k)[a * s + a] = v;
        }
    }
}

/// Writes the Matsubara component of `x` scaled by the initial `U_a` on
/// the row `a` into `y` (`u` per step record, the last record the
/// initial values).
fn scale_rows(tstp: i64, x: &ContourGreen, u: &[Vec<f64>], s: usize, y: &mut ContourGreen) {
    let initial = u.len() - 1;
    for (c, k, first, _) in step_blocks(tstp, x, initial) {
        let src = block(x, c, k);
        let out = block_mut(y, c, k);
        for a in 0..s {
            let ua = Complex::new(u[first][a], 0.0);
            for b in 0..s {
                out[a * s + b] = ua * src[a * s + b];
            }
        }
    }
}

/// Adds `g_q g_q` times the sum of the elements of the blocks of `x` of
/// the step `tstp` to the scalar block of `y`, the vertex product at the
/// two time arguments of the block (`g` per step record, the last record
/// the initial values).
fn add_total(tstp: i64, x: &ContourGreen, g: &[Vec<f64>], q: usize, y: &mut ContourGreen) {
    let initial = g.len() - 1;
    for ((cx, kx, first, second), (cy, ky, _, _)) in step_blocks(tstp, x, initial)
        .into_iter()
        .zip(step_blocks(tstp, y, 0))
    {
        let v = Complex::new(g[first][q] * g[second][q], 0.0);
        let total = block(x, cx, kx)
            .iter()
            .fold(Complex::ZERO, |acc, z| acc + *z);
        block_mut(y, cy, ky)[0] += v * total;
    }
}

/// The convolution `c = a * b` of the step `tstp`: the Matsubara
/// component by `conv_mat`, a real time step by `convolution_timestep`
/// after clearing the step (each operand its own hermitian-conjugate
/// partner).
fn convolve(
    tstp: i64,
    ctx: &SolverContext,
    a: &ContourGreen,
    b: &ContourGreen,
    c: &mut ContourGreen,
    ws: &mut ConvWorkspace,
) {
    let (beta, h, integ) = (ctx.solver.beta, ctx.hstep(), ctx.integ);
    if tstp == MATSUBARA {
        conv_mat(&mut c.mat, &a.mat, &b.mat, integ, beta, Sign::Bose);
    } else {
        clear_step(tstp, c);
        convolution_timestep(tstp, c, a, a, None, b, b, integ, beta, h, Some(ws));
    }
}

/// The convolution `c = a * U * b` of the step `tstp` with the on-site
/// `U` at the internal argument: `a * ( U^{M} b )` by `conv_mat` on the
/// Matsubara component, `U^{M}` the initial values written into `scaled`;
/// `convolution_timestep` with the interpolating `u` on a real time step
/// (each operand its own hermitian-conjugate partner).
#[allow(clippy::too_many_arguments)]
fn convolve_vertex(
    tstp: i64,
    ctx: &SolverContext,
    a: &ContourGreen,
    b: &ContourGreen,
    scaled: &mut ContourGreen,
    u: &[Vec<f64>],
    vertex: &TimeFunction,
    s: usize,
    c: &mut ContourGreen,
    ws: &mut ConvWorkspace,
) {
    let (beta, h, integ) = (ctx.solver.beta, ctx.hstep(), ctx.integ);
    if tstp == MATSUBARA {
        scale_rows(tstp, b, u, s, scaled);
        conv_mat(&mut c.mat, &a.mat, &scaled.mat, integ, beta, Sign::Bose);
    } else {
        clear_step(tstp, c);
        convolution_timestep(tstp, c, a, a, Some(vertex), b, b, integ, beta, h, Some(ws));
    }
}

/// The bracket of the step `tstp` for `s` site-orbitals: the element
/// `(a, b)` is `U_a (1)` times the sum over `c` of the elements
/// `(a, c)` of `f` plus `U_b (2)` times the sum over `c` of the elements
/// `(c, b)` of `bwd`, the site-orbital of `U` being the row of the first
/// bubble and the column of the second (`U` per step record, the last
/// record the initial values).
fn combine(
    tstp: i64,
    u: &[Vec<f64>],
    s: usize,
    f: &ContourGreen,
    bwd: &ContourGreen,
    c: &mut ContourGreen,
) {
    let initial = u.len() - 1;
    for (comp, k, first, second) in step_blocks(tstp, f, initial) {
        let (f, bwd) = (block(f, comp, k), block(bwd, comp, k));
        let out = block_mut(c, comp, k);
        for a in 0..s {
            let forward = (0..s).fold(Complex::ZERO, |acc, x| acc + f[a * s + x]);
            let first_term = Complex::new(u[first][a], 0.0) * forward;
            for b in 0..s {
                let backward = (0..s).fold(Complex::ZERO, |acc, x| acc + bwd[x * s + b]);
                out[a * s + b] = first_term + Complex::new(u[second][b], 0.0) * backward;
            }
        }
    }
}

/// The cross self-energy of every `(k, sigma)` of the spin `SPIN - 1 -
/// spin_of` on the step `tstp`:
/// `i sum_q w_q C_q^{a b} G^{a b}_{k - q, sigma}` elementwise,
/// accumulated into `sigma`; the `(k, sigma)` in parallel.
#[allow(clippy::too_many_arguments)]
fn contract(
    tstp: i64,
    core: &Core,
    threads: usize,
    pairs: &[Pair],
    cell: &GreenSet,
    combined: &GreenSet,
    spin_of: usize,
    sigma: &mut GreenSet,
) {
    let gs = cell.as_slice();
    let alpha = Complex::new(core.weight(), 0.0);
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            if SPIN - 1 - spin != spin_of {
                continue;
            }
            for q in 0..core.nk() {
                let kmq = core.difference(k, q);
                let gb = &gs[kmq * SPIN + spin];
                let cb = combined.get(KPointIdx(q), 0);
                bubble2_lines_step(tstp, sb, cb, cb, gb, gb, pairs, alpha);
            }
        }
    });
}

/// The cross diagram of the Hubbard-Holstein approximation in momentum
/// space: the term of the order `U g^2` of the mixed skeleton functional
/// with one on-site `U` vertex and the phonon propagator of the Migdal
/// part, its cross polarization and its self-energy.
pub struct Cross {
    /// The shared core of the electrons.
    core: Core,

    /// The couplings `g_q` per step record: the library steps `0..=nt`,
    /// then the initial values.
    g: Vec<Vec<f64>>,

    /// The on-site `U` per site-orbital per step record: the library
    /// steps `0..=nt`, then the initial values.
    u: Vec<Vec<f64>>,

    /// The pairs of site-orbitals of the bubbles and of the contraction,
    /// every `(a, b)`.
    pairs: Vec<Pair>,

    /// The on-site `U` at the internal argument of the polarization, per
    /// library step, the initial values on Matsubara.
    vertex: TimeFunction,

    /// The bosonic sets; allocated at the first entry.
    workspace: Option<Workspace>,

    /// The cross self-energy of the latest entry; allocated at the first
    /// entry.
    sigma: Option<GreenSet>,
}

impl Cross {
    /// The diagram for `model` on a grid with `nt` real-time steps of
    /// `hstep`.
    pub fn new(model: &Holstein, nt: i64, hstep: f64) -> Cross {
        assert!(nt >= 1, "Cross: at least one real-time step");
        let core = Core::new(model.lattice());
        let lattice = core.lattice();
        let (s, nq) = (lattice.n_site_orbitals(), core.nk());
        let mut g: Vec<Vec<f64>> = (0..=nt)
            .map(|tstp| {
                (0..nq)
                    .map(|q| model.g_at(q, tstp as f64 * hstep))
                    .collect()
            })
            .collect();
        g.push((0..nq).map(|q| model.g_initial(q)).collect());
        let mut u: Vec<Vec<f64>> = (0..=nt)
            .map(|tstp| {
                (0..s)
                    .map(|a| lattice.u_at(a, tstp as f64 * hstep))
                    .collect()
            })
            .collect();
        u.push((0..s).map(|a| lattice.u_initial(a)).collect());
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
        let mut vertex = TimeFunction::new(nt as usize, s, s, Complex::ZERO);
        for (tstp, values) in u.iter().take(nt as usize + 1).enumerate() {
            for (a, value) in values.iter().enumerate() {
                vertex.set(tstp as i64, a, a, Complex::new(*value, 0.0));
            }
        }
        let initial = u.len() - 1;
        for (a, value) in u[initial].iter().enumerate() {
            vertex.set(MATSUBARA, a, a, Complex::new(*value, 0.0));
        }
        Cross {
            core,
            g,
            u,
            pairs,
            vertex,
            workspace: None,
            sigma: None,
        }
    }

    /// The cross polarization `g_q (1) g_q (2) sum_s sum_{c d} (
    /// P^{-s}_{-q} * U * P^s_{-q} )^{c d}` of the latest entry, one
    /// scalar bosonic block per q point, to be added to the polarization
    /// of the Migdal part.
    pub fn polarization(&self) -> &GreenSet {
        &self
            .workspace
            .as_ref()
            .expect("Cross: no entry has been called")
            .mixed
    }

    /// The cross self-energy of the latest entry.
    pub fn sigma(&self) -> &GreenSet {
        self.sigma
            .as_ref()
            .expect("Cross: no entry has been called")
    }

    /// The first stage of an entry: the bubbles of both spins at the two
    /// transfers and the cross polarization of the steps `tstps`, from
    /// the input `g`; the polarization is read by the Migdal part of the
    /// same entry before [`Cross::add`] runs.
    pub(crate) fn prepare(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        g: &GreenSet,
    ) -> Result<(), SolveError> {
        check_layout(&self.core, g, "Cross");
        if self.workspace.is_none() {
            let s = self.core.lattice().n_site_orbitals();
            self.workspace = Some(Workspace::new(ctx, &self.core, s));
        }
        let Cross {
            core,
            g: couplings,
            u,
            pairs,
            vertex,
            ..
        } = self;
        let ws = self.workspace.as_mut().expect("the workspace is allocated");
        let (s, threads) = (core.lattice().n_site_orbitals(), ctx.solver.threads);
        core.fill_cell_steps(tstps.clone(), threads, g, &mut ws.cell, ctx.contour);
        let Workspace {
            spins,
            screened,
            tools,
            cell,
            mixed,
        } = ws;
        let cell = core.cell_view(g, cell);
        let cell = cell.as_slice();
        let mut blocks = Workspace::blocks(spins, screened, mixed);
        for_chunks_with(threads, &mut blocks, tools, |q0, chunk, tools| {
            for (offset, row) in chunk.iter_mut().enumerate() {
                let q = q0 + offset;
                let [
                    mixed,
                    _scr,
                    b0,
                    n0,
                    s0,
                    f0,
                    _k0,
                    _c0,
                    b1,
                    n1,
                    s1,
                    f1,
                    _k1,
                    _c1,
                ] = &mut **row;
                // the bubbles of the whole block first: the start-up
                // convolution of a step below the order reads the bubbles
                // at the step of the order
                for tstp in tstps.clone() {
                    polarize(tstp, core, pairs, cell, 0, q, false, b0);
                    polarize(tstp, core, pairs, cell, 1, q, false, b1);
                    polarize(tstp, core, pairs, cell, 0, q, true, n0);
                    polarize(tstp, core, pairs, cell, 1, q, true, n1);
                }
                for tstp in tstps.clone() {
                    // the two spin orderings of `P^{-s}_{-q} * U * P^s_{-q}`
                    for (a, b, scaled, c, ws) in [
                        (&**n1, &**n0, &mut **s0, &mut **f0, &mut tools.forward),
                        (&**n0, &**n1, &mut **s1, &mut **f1, &mut tools.backward),
                    ] {
                        convolve_vertex(tstp, ctx, a, b, scaled, u, vertex, s, c, ws);
                    }
                    clear_step(tstp, mixed);
                    add_total(tstp, f0, couplings, q, mixed);
                    add_total(tstp, f1, couplings, q, mixed);
                }
            }
        });
        drop(blocks);
        Ok(())
    }

    /// The second stage of an entry: the cross self-energy of the steps
    /// `tstps` from the bubbles of [`Cross::prepare`], the input `g` and
    /// the phonon propagators `phonons` of the Migdal part (the set of
    /// the `D_q`), stored and added into `sigma`.
    pub(crate) fn add(
        &mut self,
        ctx: &SolverContext,
        tstps: RangeInclusive<i64>,
        g: &GreenSet,
        phonons: &GreenSet,
        sigma: &mut GreenSet,
    ) -> Result<(), SolveError> {
        if self.sigma.is_none() {
            self.sigma = Some(GreenSet::zeros(ctx.contour, g.layout(), g.n_points()));
        }
        let Cross {
            core,
            g: couplings,
            u,
            pairs,
            workspace,
            sigma: stored,
            ..
        } = self;
        let stored = stored.as_mut().expect("the cross self-energy is allocated");
        for tstp in tstps.clone() {
            for s in stored.iter_mut() {
                clear_step(tstp, s);
            }
        }
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let (s, threads) = (core.lattice().n_site_orbitals(), ctx.solver.threads);
        let Workspace {
            spins,
            screened,
            tools,
            mixed,
            ..
        } = ws;
        let mut blocks = Workspace::blocks(spins, screened, mixed);
        for_chunks_with(threads, &mut blocks, tools, |q0, chunk, tools| {
            for (offset, row) in chunk.iter_mut().enumerate() {
                let q = q0 + offset;
                let [
                    _mixed,
                    scr,
                    b0,
                    _n0,
                    _s0,
                    f0,
                    k0,
                    c0,
                    b1,
                    _n1,
                    _s1,
                    f1,
                    k1,
                    c1,
                ] = &mut **row;
                let mode = core.opposite(q);
                let d = phonons.get(KPointIdx(mode), 0);
                for tstp in tstps.clone() {
                    screen(tstp, d, couplings, mode, s, scr);
                }
                for (b, f, k, c) in [(b0, f0, k0, c0), (b1, f1, k1, c1)] {
                    for tstp in tstps.clone() {
                        convolve(tstp, ctx, b, scr, f, &mut tools.forward);
                        convolve(tstp, ctx, scr, b, k, &mut tools.backward);
                        combine(tstp, u, s, f, k, c);
                    }
                }
            }
        });
        drop(blocks);
        let cell = core.cell_view(g, &ws.cell);
        for tstp in tstps.clone() {
            for (spin_of, set) in ws.spins.iter().enumerate() {
                contract(
                    tstp,
                    core,
                    threads,
                    pairs,
                    cell,
                    &set.combined,
                    spin_of,
                    stored,
                );
            }
            core.restore_step(tstp, threads, stored);
        }
        // the steps of `sigma` are owned by the entry: they are added afresh
        for tstp in tstps {
            for (dst, src) in sigma.iter_mut().zip(stored.iter()) {
                dst.incr_scaled_at(tstp, src, Complex::ONE);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::Contour;

    /// The element `(a, b)` of the bracket takes the row `a` of the
    /// forward convolutions and the column `b` of the backward
    /// convolutions: the site-orbital of `U` is the row of the first
    /// bubble and the column of the second. Until the review of
    /// 2026-12-05 the second term took the row `b`.
    #[test]
    fn combine_takes_the_row_of_the_first_and_the_column_of_the_second() {
        let contour = Contour::new(1, 2, 2, 2, 0.1, 5.0);
        let zero = || ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        let (mut f, mut bwd, mut c) = (zero(), zero(), zero());
        // a linear congruential generator: every element its own value
        let mut state = 1u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            Complex::new(
                (state >> 33) as f64 / 2.0f64.powi(31) - 0.5,
                (state >> 11 & 0x7fffffff) as f64 / 2.0f64.powi(31) - 0.5,
            )
        };
        for m in 0..=2usize {
            for (x, y) in f
                .mat
                .block_mut(m)
                .iter_mut()
                .zip(bwd.mat.block_mut(m).iter_mut())
            {
                *x = next();
                *y = next();
            }
        }
        let u = vec![vec![0.0, 0.0], vec![0.0, 0.0], vec![1.0, 2.0]];
        combine(MATSUBARA, &u, 2, &f, &bwd, &mut c);
        for m in 0..=2usize {
            let (f, b, o) = (f.mat.block(m), bwd.mat.block(m), c.mat.block(m));
            for a in 0..2 {
                for d in 0..2 {
                    let forward = (0..2).fold(Complex::ZERO, |acc, x| acc + f[a * 2 + x]);
                    let backward = (0..2).fold(Complex::ZERO, |acc, x| acc + b[x * 2 + d]);
                    let want = Complex::new(u[2][a], 0.0) * forward
                        + Complex::new(u[2][d], 0.0) * backward;
                    assert!(
                        (o[a * 2 + d] - want).abs() <= 1.0e-14,
                        "block {m}, element ({a}, {d})"
                    );
                }
            }
        }
    }
}
