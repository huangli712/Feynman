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
//! (`src/run/holstein.rs`). A run that resolves the interaction energy by
//! channel (`Cross::resolve_channels`) has the diagram keep besides the
//! cross self-energy and the cross polarization of the on-site `U` alone,
//! the tagged objects of its Hubbard channel (`docs/theory/channels.md`,
//! section 4).
//!
//! *Remarks* : *Limits*
//!
//! `U = 0` or `g = 0` gives zero. The instantaneous part is zero.
//

use std::ops::RangeInclusive;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::convolution::ConvWorkspace;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign, TimeFunction};

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::convolution::{conv_mat, convolution_timestep};

use crate::driver::SolverContext;
use crate::greens::{GreenSet, KPointIdx, SpinLayout};
use crate::kernels::{Pair, StepLines, StepRecords};
use crate::model::Holstein;
use crate::sigma::SolveError;
use crate::sigma::kpoint_hf::Core;

use crate::driver::{for_chunks, for_chunks_with, n_chunks};
use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step};
use crate::sigma::kpoint_hf::check_layout;
use crate::sigma::kpoint_pairs::bond_vertex;
use crate::sigma::ladder::Component;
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

    /// The brackets of the bond vertex `V (q, t)` of `add`, on the row
    /// `a` at the first argument and on the column `b` at the second;
    /// allocated with bonds alone (V21b of the v5 plan).
    bonded: Option<GreenSet>,
}

/// The convolution workspaces of the library for one chunk of q points.
struct Tools {
    /// The convolution workspace of the first operand.
    forward: ConvWorkspace,

    /// The convolution workspace of the second operand.
    backward: ConvWorkspace,
}

/// The bond terms of the cross diagram: the vertex `V (q, t)` per step
/// record (the steps `0..=nt`, then the initial values) and q point, and
/// per q point the vertices at the transfer `- q` of the polarization
/// convolutions as interpolating functions, the bond vertex with the
/// on-site `U` on the diagonal for the opposite spins and alone for the
/// same spins (V21b of the v5 plan).
struct Bonds {
    /// `V (q, t)` per step record and q point.
    vertex: Vec<Vec<DenseMat>>,

    /// `V (-q, t) + U (t)` on the diagonal, per q point.
    full: Vec<TimeFunction>,

    /// `V (-q, t)` alone, per q point.
    bare: Vec<TimeFunction>,

    /// The pairs of the matrix product of the composite bubbles of the
    /// exchange term, those of `B_X` then those of `B_X'`.
    pairs: [Vec<Pair>; 2],
}

impl Bonds {
    /// The terms of the bonds of the lattice on a grid of `nt` steps of
    /// `hstep`, the on-site `U` per step record (`u`, the last record the
    /// initial values).
    fn new(core: &Core, u: &[Vec<f64>], nt: i64, hstep: f64) -> Bonds {
        let lattice = core.lattice();
        let (s, nk) = (lattice.n_site_orbitals(), core.nk());
        let vertex: Vec<Vec<DenseMat>> = (0..=nt)
            .chain([MATSUBARA])
            .map(|tstp| {
                let at = core.at(tstp, hstep);
                (0..nk)
                    .map(|q| bond_vertex(lattice, core.kvec(q), &at))
                    .collect()
            })
            .collect();
        let initial = u.len() - 1;
        // the vertex at the transfer `- q` of the q point `q`, the on-site
        // `U` on the diagonal added or not
        let build = |diag: bool| -> Vec<TimeFunction> {
            (0..nk)
                .map(|q| {
                    let opposite = core.opposite(q);
                    let mut f = TimeFunction::new(nt as usize, s, s, Complex::ZERO);
                    for (tstp, values) in u.iter().take(nt as usize + 1).enumerate() {
                        set_vertex(&mut f, tstp as i64, &vertex[tstp][opposite], values, diag);
                    }
                    set_vertex(
                        &mut f,
                        MATSUBARA,
                        &vertex[initial][opposite],
                        &u[initial],
                        diag,
                    );
                    f
                })
                .collect()
        };
        let (full, bare) = (build(true), build(false));
        Bonds {
            vertex,
            full,
            bare,
            pairs: [composite_pairs(s, false), composite_pairs(s, true)],
        }
    }
}

/// Writes the matrix `v`, the on-site `u` added on the diagonal or not,
/// into the vertex `f` at the step `tstp`.
fn set_vertex(f: &mut TimeFunction, tstp: i64, v: &DenseMat, u: &[f64], diag: bool) {
    for a in 0..u.len() {
        for b in 0..u.len() {
            let mut x = v.get(a, b);
            if diag && a == b {
                x += Complex::new(u[a], 0.0);
            }
            f.set(tstp, a, b, x);
        }
    }
}

/// The pairs of the matrix product of the composite bubbles of the
/// exchange term: the element `(x, y)` of `B_X` takes the line `(x, z)`
/// with the reverse line `(z, y)` over the site-orbitals `z`, that of
/// `B_X'` the line `(z, y)` with the reverse line `(x, z)`.
fn composite_pairs(s: usize, transposed: bool) -> Vec<Pair> {
    let mut pairs = Vec::with_capacity(s * s * s);
    for x in 0..s {
        for y in 0..s {
            for z in 0..s {
                pairs.push(if transposed {
                    Pair {
                        c1: x,
                        c2: y,
                        a1: z,
                        a2: y,
                        b1: z,
                        b2: x,
                    }
                } else {
                    Pair {
                        c1: x,
                        c2: y,
                        a1: x,
                        a2: z,
                        b1: y,
                        b2: z,
                    }
                });
            }
        }
    }
    pairs
}

/// The sets of the exchange term of the cross diagram with bonds
/// (`docs/theory/migdal.md`, section 4.2): the lines of the steps of the
/// convolutions `B_X * S_{- Q}` and `S_{- Q} * B_X` of the composite
/// bubble `B_X` of every spin and pair `(k1, k3)`, the two orders of the
/// same bubble and the same phonon line; every k point of the step reads
/// them after the loop that wrote them.
struct Exchange {
    /// `B_X * S_{- Q}` per spin and pair: the index
    /// `spin n_k^2 + k1 n_k + k3`.
    forward: Vec<StepRecords>,

    /// `S_{- Q} * B_X` per spin and pair, the adjoint partner of
    /// `forward`: the index `spin n_k^2 + k1 n_k + k3`.
    backward: Vec<StepRecords>,

    /// The pairs of the contraction of the bracket with the line `G_{k2}`:
    /// the element `(a, b)` takes the bracket `(a, x)` with the line
    /// `(x, b)` over the site-orbitals `x`.
    pairs: Vec<Pair>,
}

impl Exchange {
    /// The sets of `count` pairs of both spins for `s` site-orbitals, no
    /// step taken yet.
    fn new(order: i64, count: usize, s: usize) -> Exchange {
        let mut pairs = Vec::with_capacity(s * s * s);
        for a in 0..s {
            for b in 0..s {
                for x in 0..s {
                    pairs.push(Pair {
                        c1: a,
                        c2: b,
                        a1: a,
                        a2: x,
                        b1: x,
                        b2: b,
                    });
                }
            }
        }
        Exchange {
            forward: (0..count).map(|_| StepRecords::new(order)).collect(),
            backward: (0..count).map(|_| StepRecords::new(order)).collect(),
            pairs,
        }
    }
}

/// The scratch of the exchange term for one chunk of pairs: the
/// composite bubble with its history and its convolution with the
/// phonon line.
struct XTools {
    /// The composite bubble.
    bubble: ContourGreen,

    /// The convolution of the bubble with the phonon line.
    conv: ContourGreen,

    /// The bracket of one pair of the step, `V (1) C + V (2) C'` per
    /// block, the operand of the contraction with the line `G_{k2}`.
    bracket: ContourGreen,

    /// The convolution workspace of the library.
    ws: ConvWorkspace,
}

impl XTools {
    /// The scratch on the contour of the solver for `s` site-orbitals.
    fn new(ctx: &SolverContext, s: usize) -> XTools {
        let block = Contour::new(
            ctx.contour.nt,
            ctx.contour.ntau,
            s as i64,
            s as i64,
            ctx.contour.tmax(),
            ctx.contour.beta,
        );
        XTools {
            bubble: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            conv: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            bracket: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            ws: ConvWorkspace::new(s, s, s, s),
        }
    }
}

/// A bond of the ring between a site-orbital and itself: the
/// site-orbital at the inner time and the displacement of the bond.
struct Bond {
    /// The site-orbital of both ends.
    a: usize,

    /// The displacement of the bond.
    d: Vec<f64>,
}

/// The constants of the ring of the polarization of the exchange term
/// (`docs/theory/migdal.md`, section 4.2): the bonds, the pairs of
/// their scalar half rings, their amplitudes as interpolating vertices
/// and the number of items of one q point (both spins and every bond).
struct RingConfig {
    /// The bonds.
    bonds: Vec<Bond>,

    /// The pairs of the half rings per bond: the scalar block takes
    /// `(z, a)` of the line `k - q` with `(a, z)` of the line `k`, the
    /// site-orbital `a` of the bond, the sum over `z`.
    pairs: Vec<Vec<Pair>>,

    /// The amplitude of every bond per library step.
    vertex: Vec<TimeFunction>,

    /// The items of one q point.
    per_q: usize,
}

/// The ring of the polarization of the exchange term, per q point and
/// item: the scalar half rings with their history and the lines of the
/// steps of the convolution of the item, read into the cross
/// polarization of the q point. The bond phase `e^{i (p + q - k) . d}`
/// of the vertex is carried by the half rings as the weights
/// `cos (k . d)` and `sin (k . d)` of the lines `k`: the two half rings
/// `a` and `b` of an item are their own hermitian-conjugate partners
/// (the partners the convolution of the library assumes), and the
/// convolution of the item is `2 ( a * v * a + b * v * b )`.
struct Ring {
    /// The constants of the ring.
    config: RingConfig,

    /// The half ring `a`, the cosines of `k . d`, per item: the index
    /// `q per_q + item`.
    x: GreenSet,

    /// The half ring `b`, the sines of `k . d`, per item.
    y: GreenSet,

    /// The lines of the steps of the convolution of the item.
    lines: Vec<StepRecords>,
}

impl Ring {
    /// The ring of the bonds of the lattice on the grid of the solver;
    /// every bond joins a site-orbital to itself (`Cross::new`).
    fn new(ctx: &SolverContext, core: &Core) -> Ring {
        let lattice = core.lattice();
        let (s, nk, nt, h) = (
            lattice.n_site_orbitals(),
            core.nk(),
            ctx.contour.nt,
            ctx.hstep(),
        );
        let terms = lattice.bonds();
        let bonds: Vec<Bond> = terms
            .iter()
            .map(|term| Bond {
                a: term.a,
                d: lattice.cartesian(&term.r),
            })
            .collect();
        let pairs: Vec<Vec<Pair>> = bonds
            .iter()
            .map(|bond| {
                (0..s)
                    .map(|z| Pair {
                        c1: 0,
                        c2: 0,
                        a1: z,
                        a2: bond.a,
                        b1: z,
                        b2: bond.a,
                    })
                    .collect()
            })
            .collect();
        let vertex = terms
            .iter()
            .map(|term| {
                let coupling = &term.c;
                let mut f = TimeFunction::new(nt as usize, 1, 1, Complex::ZERO);
                for tstp in 0..=nt {
                    f.set(tstp, 0, 0, Complex::new(core.at(tstp, h)(coupling), 0.0));
                }
                f.set(
                    MATSUBARA,
                    0,
                    0,
                    Complex::new(core.at(MATSUBARA, h)(coupling), 0.0),
                );
                f
            })
            .collect();
        let per_q = SPIN * bonds.len();
        let count = nk * per_q;
        let scalar = |c: &Contour, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO);
        Ring {
            config: RingConfig {
                bonds,
                pairs,
                vertex,
                per_q,
            },
            x: GreenSet::from_fn(ctx.contour, SpinLayout::Bosonic { n_orb: 1 }, count, scalar),
            y: GreenSet::from_fn(ctx.contour, SpinLayout::Bosonic { n_orb: 1 }, count, scalar),
            lines: (0..count)
                .map(|_| StepRecords::new(ctx.solver.order))
                .collect(),
        }
    }

    /// The items of the ring.
    fn len(&self) -> usize {
        self.x.n_points()
    }
}

/// The scratch of the ring for one chunk of items: the Matsubara
/// operand scaled by the bond amplitude, the two convolutions and the
/// convolution workspace of the library.
struct RTools {
    /// The Matsubara component of the second operand scaled by the
    /// initial amplitude.
    scaled: ContourGreen,

    /// The convolution `a * v * a`.
    conv: ContourGreen,

    /// The convolution `b * v * b`.
    conv2: ContourGreen,

    /// The convolution workspace of the library.
    ws: ConvWorkspace,
}

impl RTools {
    /// The scratch of blocks of one site-orbital on the contour of the
    /// solver; the scaled operand lives on a contour of one real-time
    /// step (its Matsubara component alone is written).
    fn new(ctx: &SolverContext) -> RTools {
        let mat_only = Contour::new(
            1,
            ctx.contour.ntau,
            1,
            1,
            ctx.contour.tmax(),
            ctx.contour.beta,
        );
        let scalar = Contour::new(
            ctx.contour.nt,
            ctx.contour.ntau,
            1,
            1,
            ctx.contour.tmax(),
            ctx.contour.beta,
        );
        RTools {
            scaled: ContourGreen::new(&mat_only, Sign::Bose, Complex::ZERO),
            conv: ContourGreen::new(&scalar, Sign::Bose, Complex::ZERO),
            conv2: ContourGreen::new(&scalar, Sign::Bose, Complex::ZERO),
            ws: ConvWorkspace::new(1, 1, 1, 1),
        }
    }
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

    /// The sets of the exchange term, with bonds alone (V21b of the v5
    /// plan).
    exchange: Option<Exchange>,

    /// The scratch of the exchange term, one group per chunk of pairs.
    xtools: Vec<XTools>,

    /// The ring of the polarization of the exchange term, with bonds
    /// alone (V21b of the v5 plan).
    ring: Option<Ring>,

    /// The scratch of the ring, one group per chunk of items.
    rtools: Vec<RTools>,

    /// The tagged cross polarization `Pi^{x, U}_q`, the part of `mixed`
    /// that carries the on-site `U` alone, with the coupling at its two
    /// times; allocated when the run resolves the Hubbard channel of the
    /// diagram (V29 of the v5 plan).
    tagged: Option<GreenSet>,
}

impl Workspace {
    /// The sets on the contour of the solver for `s` site-orbitals.
    fn new(ctx: &SolverContext, core: &Core, s: usize, bonded: bool, channel: bool) -> Workspace {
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
            bonded: None,
        };
        let tools = (0..n_chunks(ctx.solver.threads, core.nk()))
            .map(|_| Tools {
                forward: ConvWorkspace::new(s, s, s, s),
                backward: ConvWorkspace::new(s, s, s, s),
            })
            .collect();
        let mut workspace = Workspace {
            spins: [sets(), sets()],
            screened: build(s),
            tools,
            cell: None,
            mixed: build(1),
            exchange: None,
            xtools: Vec::new(),
            ring: None,
            rtools: Vec::new(),
            tagged: channel.then(|| build(1)),
        };
        // the exchange term and the brackets of the bond vertex, with
        // bonds alone
        if bonded {
            let count = SPIN * core.nk() * core.nk();
            workspace.exchange = Some(Exchange::new(ctx.solver.order, count, s));
            workspace.xtools = (0..n_chunks(ctx.solver.threads, count))
                .map(|_| XTools::new(ctx, s))
                .collect();
            workspace.ring = Some(Ring::new(ctx, core));
            let items = core.nk() * workspace.ring.as_ref().map_or(0, Ring::len);
            workspace.rtools = (0..n_chunks(ctx.solver.threads, items))
                .map(|_| RTools::new(ctx))
                .collect();
            for set in workspace.spins.iter_mut() {
                set.bonded = Some(build(s));
            }
        }
        workspace
    }

    /// The blocks of the brackets of the bonds: per spin the forward and
    /// the backward convolution and the bracket of the bonds, for every q
    /// point; the states of the chunking.
    fn bond_blocks<'a>(spins: &'a mut [SpinSets; SPIN]) -> Vec<Box<[&'a mut ContourGreen; 6]>> {
        let [up, down] = spins;
        let missing = "Cross: the brackets of the bonds are allocated with bonds alone";
        let (f0, k0, c0) = (
            &mut up.forward,
            &mut up.backward,
            up.bonded.as_mut().expect(missing),
        );
        let (f1, k1, c1) = (
            &mut down.forward,
            &mut down.backward,
            down.bonded.as_mut().expect(missing),
        );
        c0.as_mut_slice()
            .iter_mut()
            .zip(f0.as_mut_slice().iter_mut())
            .zip(k0.as_mut_slice().iter_mut())
            .zip(c1.as_mut_slice().iter_mut())
            .zip(f1.as_mut_slice().iter_mut())
            .zip(k1.as_mut_slice().iter_mut())
            .map(|(((((c0, f0), k0), c1), f1), k1)| {
                Box::new([f0, k0, c0, f1, k1, c1]) as Box<[&'a mut ContourGreen; 6]>
            })
            .collect()
    }

    /// The blocks of the tagged cross polarization: per q point its
    /// scalar block, the two mirrored bubbles, the two scaled Matsubara
    /// operands and the forward set of the two spins; the states of the
    /// chunking.
    fn tagged_blocks<'a>(
        spins: &'a mut [SpinSets; SPIN],
        tagged: &'a mut GreenSet,
    ) -> Vec<Box<[&'a mut ContourGreen; 7]>> {
        let [up, down] = spins;
        let SpinSets {
            mirror: n0,
            scaled: s0,
            forward: f0,
            ..
        } = up;
        let SpinSets {
            mirror: n1,
            scaled: s1,
            forward: f1,
            ..
        } = down;
        tagged
            .as_mut_slice()
            .iter_mut()
            .zip(n0.as_mut_slice().iter_mut())
            .zip(n1.as_mut_slice().iter_mut())
            .zip(s0.as_mut_slice().iter_mut())
            .zip(s1.as_mut_slice().iter_mut())
            .zip(f0.as_mut_slice().iter_mut())
            .zip(f1.as_mut_slice().iter_mut())
            .map(|((((((out, n0), n1), s0), s1), f0), f1)| {
                Box::new([out, n0, n1, s0, s1, f0, f1]) as Box<[&'a mut ContourGreen; 7]>
            })
            .collect()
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
            ..
        } = up;
        let SpinSets {
            bubble: b_down,
            mirror: m_down,
            scaled: s_down,
            forward: f_down,
            backward: k_down,
            combined: c_down,
            ..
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

/// Writes the Matsubara component of `x` multiplied by the matrix `w` on
/// the left into `y` (`s` site-orbitals).
fn scale_matrix(tstp: i64, x: &ContourGreen, w: &DenseMat, s: usize, y: &mut ContourGreen) {
    for ((cx, kx, _, _), (cy, ky, _, _)) in step_blocks(tstp, x, 0)
        .into_iter()
        .zip(step_blocks(tstp, y, 0))
    {
        let product = w.mat_mul(&DenseMat::from_slice(s, s, block(x, cx, kx)));
        block_mut(y, cy, ky).copy_from_slice(product.raw());
    }
}

/// The convolution `c = a * W * b` of the step `tstp` with the matrix
/// vertex `W` at the internal argument, the bond vertex with the on-site
/// `U` on the diagonal (the opposite spins) or alone (the same spins):
/// `a * ( W^{M} b )` by `conv_mat` on the Matsubara component, `W^{M}`
/// read from the vertex; `convolution_timestep` with the interpolating
/// vertex on a real time step (each operand its own hermitian-conjugate
/// partner).
#[allow(clippy::too_many_arguments)]
fn convolve_matrix(
    tstp: i64,
    ctx: &SolverContext,
    a: &ContourGreen,
    b: &ContourGreen,
    scaled: &mut ContourGreen,
    vertex: &TimeFunction,
    s: usize,
    c: &mut ContourGreen,
    ws: &mut ConvWorkspace,
) {
    let (beta, h, integ) = (ctx.solver.beta, ctx.hstep(), ctx.integ);
    if tstp == MATSUBARA {
        scale_matrix(
            tstp,
            b,
            &DenseMat::from_slice(s, s, vertex.block(MATSUBARA)),
            s,
            scaled,
        );
        conv_mat(&mut c.mat, &a.mat, &scaled.mat, integ, beta, Sign::Bose);
    } else {
        clear_step(tstp, c);
        convolution_timestep(tstp, c, a, a, Some(vertex), b, b, integ, beta, h, Some(ws));
    }
}

/// The bracket of the bonds of the step `tstp` for `s` site-orbitals at
/// the q point `q`: the element `(a, b)` is the sum over `c` of
/// `V^{a c}_q (1)` times the row sum of `f` plus the column sum of `bwd`
/// times `V^{c b}_q (2)`, the bond vertex on the row `a` at the first
/// argument of the self-energy and on the column `b` at the second (the
/// vertex per step record, the last record the initial values).
fn combine_bonds(
    tstp: i64,
    vertex: &[Vec<DenseMat>],
    s: usize,
    q: usize,
    f: &ContourGreen,
    bwd: &ContourGreen,
    c: &mut ContourGreen,
) {
    let initial = vertex.len() - 1;
    for (comp, k, first, second) in step_blocks(tstp, f, initial) {
        let (f, bwd) = (block(f, comp, k), block(bwd, comp, k));
        let (v1, v2) = (&vertex[first][q], &vertex[second][q]);
        let out = block_mut(c, comp, k);
        let row = |x: usize| (0..s).fold(Complex::ZERO, |acc, d| acc + f[x * s + d]);
        let column = |x: usize| (0..s).fold(Complex::ZERO, |acc, d| acc + bwd[d * s + x]);
        for a in 0..s {
            for b in 0..s {
                out[a * s + b] = (0..s).fold(Complex::ZERO, |acc, x| {
                    acc + v1.get(a, x) * row(x) + column(x) * v2.get(x, b)
                });
            }
        }
    }
}

/// The composite bubble of the exchange term on the step `tstp`,
/// `- i G_f (1, 2) G_r (2, 1)` with the matrix product over the
/// site-orbitals (`pairs`), of the forward line `f` and the reverse line
/// `r`, written into `b`.
fn composite(
    tstp: i64,
    b: &mut ContourGreen,
    forward: &ContourGreen,
    reverse: &ContourGreen,
    pairs: &[Pair],
) {
    clear_step(tstp, b);
    bubble1_step(
        tstp,
        b,
        forward,
        forward,
        reverse,
        reverse,
        pairs,
        Complex::new(-1.0, 0.0),
    );
}

/// The lines of the steps `tstps` of the convolution of the composite
/// bubble of the lines `f` and `r` with the phonon line `line`: the
/// bubble is written with its history from the Matsubara component to
/// the last step of the block first (the convolution of a step of the
/// start-up block below the order reads it at the step of the order, and
/// every convolution reads the whole history), `B_X * S` with
/// `forward`, `S * B_X'` without, and the lines of the convolution of
/// every step are taken into `record`.
#[allow(clippy::too_many_arguments)]
fn exchange_lines(
    tstps: &RangeInclusive<i64>,
    ctx: &SolverContext,
    f: &ContourGreen,
    r: &ContourGreen,
    pairs: &[Pair],
    line: &ContourGreen,
    forward: bool,
    tools: &mut XTools,
    record: &mut StepRecords,
) {
    let XTools {
        bubble, conv, ws, ..
    } = tools;
    composite(MATSUBARA, bubble, f, r, pairs);
    for step in 0..=*tstps.end() {
        composite(step, bubble, f, r, pairs);
    }
    for tstp in tstps.clone() {
        if forward {
            convolve(tstp, ctx, bubble, line, conv, ws);
        } else {
            convolve(tstp, ctx, line, bubble, conv, ws);
        }
        record.take(tstp, conv);
    }
}

/// The index of the block of the component `c` of the step `tstp` that
/// [`step_blocks`] addresses with `m`: the Matsubara block `m`, the
/// retarded `(tstp, m)`, the lesser `(m, tstp)` or the left-mixing
/// `(tstp, m)`.
fn block_index(g: &ContourGreen, c: Component, tstp: i64, m: usize) -> usize {
    match c {
        Component::Mat => m,
        Component::Ret => g.ret.idx(tstp, m as i64),
        Component::Less => g.less.idx(m as i64, tstp),
        Component::Lmix => g.lmix.idx(tstp, m as i64),
    }
}

/// The block of the lines that corresponds to the block `m` of the
/// component `c` of the step `tstp`.
fn lines_block(lines: &StepLines, c: Component, tstp: i64, m: usize) -> &[Complex] {
    match c {
        Component::Mat => lines.mat(m),
        Component::Ret => lines.ret(tstp, m as i64),
        Component::Less => lines.less(m as i64, tstp),
        Component::Lmix => lines.lmix(tstp, m as i64),
    }
}

/// Adds the exchange term of the cross diagram with bonds
/// (`docs/theory/migdal.md`, section 4.2) to the self-energy block `sb`
/// of `(k, spin)` on the step `tstp`: per pair `(k1, k3)` the bracket
/// `V^{a x} (1) C^{a x} + V^{a x} (2) C'^{a x}` of the lines of the step
/// of the two orders of the convolution of its composite bubble,
/// `C = B_X * S_{- Q}` and `C' = S_{- Q} * B_X`, the bond vertex
/// `V (k - k1)` at the first and at the second argument (the last record
/// the initial values), is contracted with the line `G_{k2}` of the
/// cell-periodic copy `cell`, `k2 = k - k1 + k3`, by the kernel of the
/// two-bubble term with the weight `- w^2`.
#[allow(clippy::too_many_arguments)]
fn contract_exchange(
    tstp: i64,
    sb: &mut ContourGreen,
    k: usize,
    spin: usize,
    core: &Core,
    cell: &[ContourGreen],
    vertex: &[Vec<DenseMat>],
    s: usize,
    exchange: &Exchange,
    tools: &mut XTools,
) {
    let nk = core.nk();
    let weight = Complex::new(-(core.weight() * core.weight()), 0.0);
    let initial = vertex.len() - 1;
    let ntau = sb.ntau as i64;
    let count = nk * nk;
    // the blocks of the step with the positions of the vertex at the first
    // and at the second argument of the self-energy
    let mut blocks = Vec::new();
    if tstp == MATSUBARA {
        for m in 0..=ntau {
            blocks.push((Component::Mat, m as usize, initial, initial));
        }
    } else {
        for m in 0..=tstp {
            blocks.push((Component::Ret, m as usize, tstp as usize, m as usize));
            blocks.push((Component::Less, m as usize, m as usize, tstp as usize));
        }
        for m in 0..=ntau {
            blocks.push((Component::Lmix, m as usize, tstp as usize, initial));
        }
    }
    let Exchange {
        forward,
        backward,
        pairs,
    } = exchange;
    let bracket = &mut tools.bracket;
    for k1 in 0..nk {
        let q = core.difference(k, k1);
        for k3 in 0..nk {
            let k2 = core.difference(k, core.difference(k1, k3));
            let (lines, lines_p) = (
                forward[spin * count + k1 * nk + k3].lines(tstp),
                backward[spin * count + k1 * nk + k3].lines(tstp),
            );
            for (c, m, first, second) in &blocks {
                let at = block_index(sb, *c, tstp, *m);
                let out = block_mut(bracket, *c, at);
                let (cx, cy) = (
                    lines_block(lines, *c, tstp, *m),
                    lines_block(lines_p, *c, tstp, *m),
                );
                let (v1, v2) = (&vertex[*first][q], &vertex[*second][q]);
                for a in 0..s {
                    for z in 0..s {
                        let x = v1.get(a, z) * cx[a * s + z];
                        let y = v2.get(a, z) * cy[a * s + z];
                        out[a * s + z] = x + y;
                    }
                }
            }
            let gb = &cell[k2 * SPIN + spin];
            bubble2_lines_step(tstp, sb, bracket, bracket, gb, gb, pairs, weight);
        }
    }
}

/// The lines of the steps `tstps` of the convolution of the ring for the
/// item `i`, from the cell-periodic copy `cell`: the scalar half rings
/// `a` and `b` are written from the Matsubara component with their
/// history to the last step of the block first (the convolution of a
/// step of the start-up block below the order reads them at the step of
/// the order), then the convolution `2 ( a * v * a + b * v * b )`, the
/// amplitude of the bond at the inner time, of every step is taken into
/// `record`.
#[allow(clippy::too_many_arguments)]
fn ring_lines(
    tstps: &RangeInclusive<i64>,
    ctx: &SolverContext,
    core: &Core,
    cell: &[ContourGreen],
    config: &RingConfig,
    i: usize,
    x: &mut ContourGreen,
    y: &mut ContourGreen,
    record: &mut StepRecords,
    tools: &mut RTools,
) {
    let nk = core.nk();
    let (q, rest) = (i / config.per_q, i % config.per_q);
    let (spin, dir) = (rest / config.bonds.len(), rest % config.bonds.len());
    let bond = &config.bonds[dir];
    let theta = |k: usize| -> f64 {
        core.kvec(k)
            .iter()
            .zip(&bond.d)
            .map(|(ki, di)| ki * di)
            .sum()
    };
    let weight = Complex::new(-core.weight(), 0.0);
    // the half rings of the item: `a` with the cosines, `b` with the sines
    // of `k . d`
    let pairs = &config.pairs[dir];
    for tstp in MATSUBARA..=*tstps.end() {
        clear_step(tstp, x);
        clear_step(tstp, y);
        for k in 0..nk {
            let kmq = core.difference(k, q);
            let (gk, gq) = (&cell[k * SPIN + spin], &cell[kmq * SPIN + spin]);
            let t = theta(k);
            bubble1_step(
                tstp,
                x,
                gq,
                gq,
                gk,
                gk,
                pairs,
                Complex::new(t.cos(), 0.0) * weight,
            );
            bubble1_step(
                tstp,
                y,
                gq,
                gq,
                gk,
                gk,
                pairs,
                Complex::new(t.sin(), 0.0) * weight,
            );
        }
    }
    let RTools {
        scaled,
        conv,
        conv2,
        ws,
    } = tools;
    let (beta, h, integ) = (ctx.solver.beta, ctx.hstep(), ctx.integ);
    let ntau = ctx.contour.ntau;
    let two = Complex::new(2.0, 0.0);
    for tstp in tstps.clone() {
        if tstp == MATSUBARA {
            let v = config.vertex[dir].block(MATSUBARA)[0];
            for m in 0..=ntau as usize {
                scaled.mat.block_mut(m)[0] = v * x.mat.block(m)[0];
            }
            conv_mat(&mut conv.mat, &x.mat, &scaled.mat, integ, beta, Sign::Bose);
            for m in 0..=ntau as usize {
                scaled.mat.block_mut(m)[0] = v * y.mat.block(m)[0];
            }
            conv_mat(&mut conv2.mat, &y.mat, &scaled.mat, integ, beta, Sign::Bose);
            for m in 0..=ntau as usize {
                conv.mat.block_mut(m)[0] = two * (conv.mat.block(m)[0] + conv2.mat.block(m)[0]);
            }
        } else {
            clear_step(tstp, conv);
            convolution_timestep(
                tstp,
                conv,
                x,
                x,
                Some(&config.vertex[dir]),
                x,
                x,
                integ,
                beta,
                h,
                Some(ws),
            );
            clear_step(tstp, conv2);
            convolution_timestep(
                tstp,
                conv2,
                y,
                y,
                Some(&config.vertex[dir]),
                y,
                y,
                integ,
                beta,
                h,
                Some(ws),
            );
            for m in 0..=tstp {
                let v = conv2.ret.block(conv2.ret.idx(tstp, m))[0];
                conv.ret.block_mut(conv.ret.idx(tstp, m))[0] += v;
                let v = conv2.less.block(conv2.less.idx(m, tstp))[0];
                conv.less.block_mut(conv.less.idx(m, tstp))[0] += v;
            }
            for m in 0..=ntau {
                let v = conv2.lmix.block(conv2.lmix.idx(tstp, m))[0];
                conv.lmix.block_mut(conv.lmix.idx(tstp, m))[0] += v;
            }
            conv.smul_at(tstp, two);
        }
        record.take(tstp, conv);
    }
}

/// Adds the lines of the step `tstp` of the convolution `C` of one
/// item of the ring into the scalar cross polarization `y` of the q
/// point `q`: `- g (1) g (2) C (1, 2)`, the coupling at the two time
/// arguments of every block.
fn ring_add(tstp: i64, lines: &StepLines, couplings: &[Vec<f64>], q: usize, y: &mut ContourGreen) {
    let initial = couplings.len() - 1;
    let ntau = y.ntau as i64;
    let sign = -1.0;
    let scale = |first: usize, second: usize| {
        Complex::new(sign * couplings[first][q] * couplings[second][q], 0.0)
    };
    if tstp == MATSUBARA {
        for m in 0..=ntau {
            y.mat.block_mut(m as usize)[0] += scale(initial, initial) * lines.mat(m as usize)[0];
        }
        return;
    }
    for m in 0..=tstp {
        let v = lines.ret(tstp, m)[0];
        y.ret.block_mut(y.ret.idx(tstp, m))[0] += scale(tstp as usize, m as usize) * v;
        let v = lines.less(m, tstp)[0];
        y.less.block_mut(y.less.idx(m, tstp))[0] += scale(m as usize, tstp as usize) * v;
    }
    for m in 0..=ntau {
        y.lmix.block_mut(y.lmix.idx(tstp, m))[0] +=
            scale(tstp as usize, initial) * lines.lmix(tstp, m)[0];
    }
}

/// The cross self-energy of every `(k, sigma)` of the spin `spin_of`
/// (`same`) or of the opposite spin on the step `tstp`:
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
    same: bool,
    spin_of: usize,
    sigma: &mut GreenSet,
) {
    let gs = cell.as_slice();
    let alpha = Complex::new(core.weight(), 0.0);
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            let target = if same { spin_of } else { SPIN - 1 - spin_of };
            if spin != target {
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

    /// The bond terms; `None` without bonds.
    bonds: Option<Bonds>,

    /// The bosonic sets; allocated at the first entry.
    workspace: Option<Workspace>,

    /// The cross self-energy of the latest entry; allocated at the first
    /// entry.
    sigma: Option<GreenSet>,

    /// Whether the run resolves the Hubbard channel of the diagram
    /// (`resolve_channels`), set before the solve.
    channel: bool,

    /// The tagged cross self-energy `Sigma^{x, U}`, the contraction of the
    /// on-site bracket alone; allocated at the first entry when the run
    /// resolves the channel.
    tagged_sigma: Option<GreenSet>,
}

impl Cross {
    /// The diagram for `model` on a grid with `nt` real-time steps of
    /// `hstep`.
    pub fn new(model: &Holstein, nt: i64, hstep: f64) -> Cross {
        assert!(nt >= 1, "Cross: at least one real-time step");
        let core = Core::new(model.lattice());
        let lattice = core.lattice();
        assert!(
            lattice.bonds().iter().all(|term| term.a == term.b),
            "Cross: the exchange term and the ring of the polarization take a bond of a site-orbital to itself alone"
        );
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
        let bonds = lattice.has_v().then(|| Bonds::new(&core, &u, nt, hstep));
        Cross {
            core,
            g,
            u,
            pairs,
            vertex,
            bonds,
            workspace: None,
            sigma: None,
            channel: false,
            tagged_sigma: None,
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

    /// Lets the entries build the objects of the Hubbard channel of the
    /// diagram (`docs/theory/channels.md`, section 4): the tagged cross
    /// polarization and the tagged cross self-energy, the parts that carry
    /// the on-site `U` alone. To call before the solve.
    pub fn resolve_channels(&mut self) {
        self.channel = true;
    }

    /// The tagged cross polarization `Pi^{x, U}_q` of the latest entry,
    /// when the run resolves the channel.
    pub fn tagged_polarization(&self) -> Option<&GreenSet> {
        self.workspace.as_ref()?.tagged.as_ref()
    }

    /// The tagged cross self-energy `Sigma^{x, U}` of the latest entry,
    /// when the run resolves the channel.
    pub fn tagged_sigma(&self) -> Option<&GreenSet> {
        self.tagged_sigma.as_ref()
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
            let bonded = self.bonds.is_some();
            self.workspace = Some(Workspace::new(ctx, &self.core, s, bonded, self.channel));
        }
        let Cross {
            core,
            g: couplings,
            u,
            pairs,
            vertex,
            bonds,
            ..
        } = self;
        let bonds = bonds.as_ref();
        let ws = self.workspace.as_mut().expect("the workspace is allocated");
        let (s, threads) = (core.lattice().n_site_orbitals(), ctx.solver.threads);
        core.fill_cell_steps(tstps.clone(), threads, g, &mut ws.cell, ctx.contour);
        let Workspace {
            spins,
            screened,
            tools,
            cell,
            mixed,
            tagged,
            ring,
            rtools,
            ..
        } = ws;
        let cell = core.cell_view(g, cell);
        let cell = cell.as_slice();
        // the ring of the exchange term: the lines of the convolutions of
        // every item
        if let Some(ring) = ring.as_mut() {
            let Ring {
                config,
                x,
                y,
                lines,
            } = ring;
            let mut rows: Vec<(&mut ContourGreen, &mut ContourGreen, &mut StepRecords)> = x
                .as_mut_slice()
                .iter_mut()
                .zip(y.as_mut_slice().iter_mut())
                .zip(lines.iter_mut())
                .map(|((x, y), record)| (x, y, record))
                .collect();
            let config = &*config;
            for_chunks_with(threads, &mut rows, rtools, |start, chunk, tools| {
                for (offset, row) in chunk.iter_mut().enumerate() {
                    let (x, y, record) = (&mut row.0, &mut row.1, &mut row.2);
                    ring_lines(
                        &tstps,
                        ctx,
                        core,
                        cell,
                        config,
                        start + offset,
                        x,
                        y,
                        record,
                        tools,
                    );
                }
            });
        }
        let ring = ring.as_ref();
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
                    // the two spin orderings of `P^{-s}_{-q} * V * P^s_{-q}`:
                    // the on-site `U` alone, with bonds the bond vertex added
                    match bonds {
                        Some(bonds) => {
                            let full = &bonds.full[q];
                            convolve_matrix(tstp, ctx, n1, n0, s0, full, s, f0, &mut tools.forward);
                            convolve_matrix(
                                tstp,
                                ctx,
                                n0,
                                n1,
                                s1,
                                full,
                                s,
                                f1,
                                &mut tools.backward,
                            );
                        }
                        None => {
                            convolve_vertex(
                                tstp,
                                ctx,
                                n1,
                                n0,
                                s0,
                                u,
                                vertex,
                                s,
                                f0,
                                &mut tools.forward,
                            );
                            convolve_vertex(
                                tstp,
                                ctx,
                                n0,
                                n1,
                                s1,
                                u,
                                vertex,
                                s,
                                f1,
                                &mut tools.backward,
                            );
                        }
                    }
                    clear_step(tstp, mixed);
                    add_total(tstp, f0, couplings, q, mixed);
                    add_total(tstp, f1, couplings, q, mixed);
                    // the two same-spin orderings, through the bonds alone
                    if let Some(bonds) = bonds {
                        let bare = &bonds.bare[q];
                        convolve_matrix(tstp, ctx, n0, n0, s0, bare, s, f0, &mut tools.forward);
                        convolve_matrix(tstp, ctx, n1, n1, s1, bare, s, f1, &mut tools.backward);
                        add_total(tstp, f0, couplings, q, mixed);
                        add_total(tstp, f1, couplings, q, mixed);
                    }
                    // the ring of the exchange term
                    if let Some(ring) = ring {
                        let base = q * ring.config.per_q;
                        for record in &ring.lines[base..base + ring.config.per_q] {
                            ring_add(tstp, record.lines(tstp), couplings, q, mixed);
                        }
                    }
                }
            }
        });
        drop(blocks);
        // the tagged cross polarization in a second pass of the chunks,
        // through the forward set of the two spins (V29 of the v5 plan):
        // with bonds the two orderings of the on-site vertex alone, without
        // bonds a copy of the whole polarization
        if let Some(tagged) = tagged.as_mut() {
            let mut rows = Workspace::tagged_blocks(spins, tagged);
            for_chunks_with(threads, &mut rows, tools, |q0, chunk, tools| {
                for (offset, row) in chunk.iter_mut().enumerate() {
                    let q = q0 + offset;
                    let [out, n0, n1, s0, s1, f0, f1] = &mut **row;
                    for tstp in tstps.clone() {
                        clear_step(tstp, out);
                        if bonds.is_some() {
                            convolve_vertex(
                                tstp,
                                ctx,
                                n1,
                                n0,
                                s0,
                                u,
                                vertex,
                                s,
                                f0,
                                &mut tools.forward,
                            );
                            convolve_vertex(
                                tstp,
                                ctx,
                                n0,
                                n1,
                                s1,
                                u,
                                vertex,
                                s,
                                f1,
                                &mut tools.backward,
                            );
                            add_total(tstp, f0, couplings, q, out);
                            add_total(tstp, f1, couplings, q, out);
                        } else {
                            out.incr_scaled_at(tstp, mixed.get(KPointIdx(q), 0), Complex::ONE);
                        }
                    }
                }
            });
        }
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
        if self.channel && self.tagged_sigma.is_none() {
            self.tagged_sigma = Some(GreenSet::zeros(ctx.contour, g.layout(), g.n_points()));
        }
        let Cross {
            core,
            g: couplings,
            u,
            pairs,
            bonds,
            workspace,
            sigma: stored,
            tagged_sigma,
            ..
        } = self;
        let bonds = bonds.as_ref();
        let stored = stored.as_mut().expect("the cross self-energy is allocated");
        for tstp in tstps.clone() {
            for s in stored.iter_mut() {
                clear_step(tstp, s);
            }
            if let Some(tagged) = tagged_sigma.as_mut() {
                for s in tagged.iter_mut() {
                    clear_step(tstp, s);
                }
            }
        }
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let (s, threads) = (core.lattice().n_site_orbitals(), ctx.solver.threads);
        let Workspace {
            spins,
            screened,
            tools,
            mixed,
            cell,
            exchange,
            xtools,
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
        // the brackets of the bond vertex `V (q, t)` of the two spins
        if let Some(bonds) = bonds {
            let mut rows = Workspace::bond_blocks(spins);
            for_chunks_with(threads, &mut rows, tools, |q0, chunk, _| {
                for (offset, row) in chunk.iter_mut().enumerate() {
                    let q = q0 + offset;
                    let [f0, k0, c0, f1, k1, c1] = &mut **row;
                    for tstp in tstps.clone() {
                        combine_bonds(tstp, &bonds.vertex, s, q, f0, k0, c0);
                        combine_bonds(tstp, &bonds.vertex, s, q, f1, k1, c1);
                    }
                }
            });
            drop(rows);
        }
        // the exchange term: the lines of the convolutions of every pair
        // of k points, `B_X * S_{- Q}` then `S_{Q'} * B_X'`
        if let (Some(bonds), Some(exchange)) = (bonds, exchange.as_mut()) {
            let view = core.cell_view(g, cell).as_slice();
            let lines = &*screened;
            let nk = core.nk();
            let count = nk * nk;
            for_chunks_with(
                threads,
                &mut exchange.forward[..],
                xtools,
                |start, chunk, tools| {
                    for (offset, record) in chunk.iter_mut().enumerate() {
                        let i = start + offset;
                        let (spin, k1, k3) = (i / count, (i / nk) % nk, i % nk);
                        let (f, r) = (&view[k1 * SPIN + spin], &view[k3 * SPIN + spin]);
                        let line = lines.get(KPointIdx(core.difference(k1, k3)), 0);
                        exchange_lines(
                            &tstps,
                            ctx,
                            f,
                            r,
                            &bonds.pairs[0],
                            line,
                            true,
                            tools,
                            record,
                        );
                    }
                },
            );
            for_chunks_with(
                threads,
                &mut exchange.backward[..],
                xtools,
                |start, chunk, tools| {
                    for (offset, record) in chunk.iter_mut().enumerate() {
                        let i = start + offset;
                        let (spin, k1, k3) = (i / count, (i / nk) % nk, i % nk);
                        let (f, r) = (&view[k1 * SPIN + spin], &view[k3 * SPIN + spin]);
                        let line = lines.get(KPointIdx(core.difference(k1, k3)), 0);
                        exchange_lines(
                            &tstps,
                            ctx,
                            f,
                            r,
                            &bonds.pairs[0],
                            line,
                            false,
                            tools,
                            record,
                        );
                    }
                },
            );
        }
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
                    false,
                    spin_of,
                    stored,
                );
                // the tagged cross self-energy: the on-site bracket alone
                if let Some(tagged) = tagged_sigma.as_mut() {
                    contract(
                        tstp,
                        core,
                        threads,
                        pairs,
                        cell,
                        &set.combined,
                        false,
                        spin_of,
                        tagged,
                    );
                }
                if let Some(bonded) = set.bonded.as_ref() {
                    contract(
                        tstp, core, threads, pairs, cell, bonded, false, spin_of, stored,
                    );
                    contract(
                        tstp, core, threads, pairs, cell, bonded, true, spin_of, stored,
                    );
                }
            }
            if let Some(exchange) = ws.exchange.as_ref() {
                let vertex = &bonds
                    .map(|bonds| &bonds.vertex)
                    .expect("Cross: the exchange term goes with the bonds");
                let view = cell.as_slice();
                for_chunks_with(
                    threads,
                    stored.as_mut_slice(),
                    xtools,
                    |start, chunk, tools| {
                        for (i, sb) in chunk.iter_mut().enumerate() {
                            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
                            contract_exchange(
                                tstp, sb, k, spin, core, view, vertex, s, exchange, tools,
                            );
                        }
                    },
                );
            }
            core.restore_step(tstp, threads, stored);
            if let Some(tagged) = tagged_sigma.as_mut() {
                core.restore_step(tstp, threads, tagged);
            }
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
