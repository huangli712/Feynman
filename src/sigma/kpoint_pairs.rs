//
// Project : QuYuan (曲院)
// File    : src/sigma/kpoint_pairs.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the pair basis of the T-matrix channels in momentum space
//

//! The pair basis of the T-matrix channels in momentum space
//! (`docs/theory/kpoint_ladder.md`, section 6): the ladders `tpp` and
//! `tph` of a lattice with non-local bonds, the Fourier transform of the
//! pair-basis equations of the cluster (`vertex.md`, section 5), in the
//! convention `F_{X X'} = sum_Q w_Q e^{i Q . (X - X')}` of the Green's
//! functions. A pair of the basis is a type and a cell, `tau = (a, b, r;
//! s, t)`: the spin-orbital `(a, s)` of the cell `X` and `(b, t)` of the
//! cell `X + r`; the on-site pairs carry the rung `U_a`, the pairs of a
//! bond of `V` its amplitude, and `d = r` is the relative vector. The
//! bubbles read
//!
//! ```math
//! Phi^{p p}_{tau tau'}(Q) = -i sum_k w_k G^{a a'}_{k s}(1, 2) G^{b b'}_{Q - k, t}(1, 2) e^{i (Q - k) . (d - d')},
//! Phi^{p p}_{tau tau'}(Q) = +i sum_k w_k G^{a b'}_{k s}(1, 2) G^{b a'}_{Q - k, t}(1, 2) e^{i Q . d} e^{-i k . (d + d')},
//! Phi^{p h}_{tau tau'}(Q) = -i sum_k w_k G^{a a'}_{k s}(1, 2) G^{b' b}_{k - Q, t}(2, 1) e^{i (k - Q) . (d' - d)},
//! ```
//!
//! the first and the third for `(s, t) = (s', t')`, the second for
//! `(s', t') = (t, s)`. The ladder `T = Phi - Phi V T` is an `m x m`
//! block per `Q` over the `m` types, solved and screened as the on-site
//! ladder (`kpoint_ladder.rs`), and the self-energies
//!
//! ```math
//! Sigma^{a a'}_{k sigma}(1, 2) = i sum_{tau, tau'} sigma_p sigma_q sum_Q w_Q W_{tau tau'}(Q)(1, 2) e^{i Q . [(1 - pi_q) d' - (1 - pi_p) d]} e^{i k . [2 d' pi_q - 2 d pi_p - (d' - d)]} G^{b' b}_{Q - k, t}(2, 1),
//! Sigma^{a a'}_{k sigma}(1, 2) = i sum_{tau, tau'} sum_Q w_Q W_{tau tau'}(Q)(1, 2) e^{i (k - Q) . (d - d')} G^{b b'}_{k - Q, t}(1, 2),
//! ```
//!
//! the external line the first member of its pair (`pi = 0`,
//! `sigma = 1`) or the second (`pi = 1`, `sigma = -1`), `b` and `b'` the
//! partners of the spins `t`; the phases vanish with the bonds and the
//! on-site equations of `kpoint_ladder.md` are recovered.
//!
//! *Remarks* : *Groups*
//!
//! The contractions of one momentum sum with the same lines, the same
//! sign and the same phase exponents form one group and one call of a
//! pairwise kernel per momentum.
//!
//! *Remarks* : *Scope*
//!
//! Each unordered pair of spin-orbitals is one oriented instance of its
//! type. A bond between one site-orbital and itself whose cell vector
//! and its reverse join the same two cells (the nearest-neighbour bond
//! of a ring of two sites) has no such pair basis and is rejected by
//! `PairLadder::new`; a bond between two site-orbitals is covered also
//! then, the coupling of the pair being twice its amplitude.
//!
//! *Remarks* : *The folded ladder*
//!
//! In the particle-hole channel a pair is a type in both orientations.
//! The rung is diagonal and the bubble couples two types of one spin
//! pair `(s, t)` alone, so the ladder is block diagonal in the spin
//! pair; without a Zeeman field the Green's function is the same for the
//! two spins, and the blocks of spin down are the blocks of spin up under
//! the flip of both spins. `PairLadder::folded` solves the types whose
//! first member carries the spin up alone and closes the spin down on
//! their flips (`docs/theory/kpoint-kanamori.md`, section 13); the
//! two-particle blocks are rebuilt on the unfolded types.
//!

use std::ops::RangeInclusive;
use std::sync::OnceLock;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::{Contour, ContourGreen, Sign};
use kadanoffbaym::vie2::Vie2Workspace;

use kadanoffbaym::types::MATSUBARA;

use crate::driver::SolverContext;
use crate::greens::{GreenSet, HamiltonianSet, KPointIdx, SpinLayout};
use crate::kernels::{Operand, Pair, StepRecords};
use crate::model::{BareVertex, Coupling, Lattice};
use crate::sigma::kpoint_hf::Core;
use crate::sigma::kpoint_ladder::{Channel, Solve};
use crate::sigma::pairs::{Channel as PairChannel, PairBasis};
use crate::sigma::{AuxBasis, AuxChannel, Auxiliary, SolveError};

use crate::greens::SPIN;

use crate::driver::{for_chunks, n_chunks, try_for_chunks_with};
use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step};
use crate::model::index;
use crate::sigma::kpoint_hf::{check_layout, instantaneous, kanamori_vertex};
use crate::sigma::kpoint_ladder::solve;

use crate::sigma::channel_pair;
use crate::sigma::kpoint_channel::Tagged;
use crate::sigma::ladder::{block, block_mut, kernels, screen, screen_with, step_blocks};
use crate::sigma::pairs::{density_vertex, rung_pp};

/// The phase `exp(i k . e)` of the vector `k` along the exponent `e`.
fn phase(k: &[f64], e: &[f64]) -> Complex {
    let theta: f64 = k.iter().zip(e).map(|(ki, ei)| ki * ei).sum();
    Complex::new(theta.cos(), theta.sin())
}

/// The difference `a - b` of two vectors.
fn minus(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

/// The sum `a + b` of two vectors.
fn plus(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x + y).collect()
}

/// The k point `a + b`, the components folded into the grid.
pub(crate) fn total(core: &Core, a: usize, b: usize) -> usize {
    let grid = core.lattice().grid();
    let multi: Vec<i64> = grid
        .multi(KPointIdx(a))
        .iter()
        .zip(grid.multi(KPointIdx(b)))
        .map(|(x, y)| x + y)
        .collect();
    grid.index(&multi).raw()
}

/// The bond vertex `V(q, t)` of the cell-periodic gauge: every bond adds
/// its amplitude times `e^{i q . R} + e^{-i q . R}` at `(a, b)` and at
/// `(b, a)`, `Lattice::v_q` without the positions of the basis (the same
/// for one site-orbital per cell).
pub(crate) fn bond_vertex(lattice: &Lattice, q: &[f64], at: impl Fn(&Coupling) -> f64) -> DenseMat {
    let s = lattice.n_site_orbitals();
    let mut v = DenseMat::zeros(s);
    for term in lattice.bonds() {
        let d = lattice.cartesian(&term.r);
        let theta: f64 = q.iter().zip(&d).map(|(qi, di)| qi * di).sum();
        let x = Complex::new(2.0 * at(&term.c) * theta.cos(), 0.0);
        v.set(term.a, term.b, v.get(term.a, term.b) + x);
        if term.a != term.b {
            v.set(term.b, term.a, v.get(term.b, term.a) + x);
        }
    }
    v
}

/// One pair type: the spin-orbital `(a, s)` of the cell `X`, the first
/// member, and `(b, t)` of the cell `X + r`, the second member.
#[derive(Clone, Debug)]
struct Type {
    /// The site-orbital of the first member.
    a: usize,

    /// The site-orbital of the second member.
    b: usize,

    /// The spin of the first member.
    s: usize,

    /// The spin of the second member.
    t: usize,

    /// The bond type of `Types`; `None` for an on-site pair, whose rung
    /// is `U_a`.
    bond: Option<usize>,

    /// The relative vector `d = r` of the cell of the second member.
    d: Vec<f64>,
}

/// One bond type: the canonical orientation of the pairs that the bonds
/// of the lattice join.
#[derive(Clone, Debug)]
struct Bond {
    /// The site-orbital of the first member.
    a: usize,

    /// The site-orbital of the second member.
    b: usize,

    /// The lattice vector to the cell of the second member, as listed.
    r: Vec<i64>,

    /// The same vector folded into the grid, the identity of the type.
    cell: Vec<i64>,

    /// The bonds of the lattice that join the pairs, with their
    /// multiplicity: the rung is the sum of the multiplicities times the
    /// amplitudes.
    terms: Vec<(usize, f64)>,
}

/// The pair types of a channel of a lattice.
#[derive(Clone, Debug)]
struct Types {
    /// The channel.
    channel: Channel,

    /// The types: the on-site pairs of every site-orbital, then the pairs
    /// of every bond type.
    types: Vec<Type>,

    /// The bond types.
    bonds: Vec<Bond>,
}
/// The number of types of the pair basis of `channel` for `lattice`, the
/// block size of the ladder in that basis: the count of the memory
/// estimate (`run::memory`).
pub(crate) fn n_types(lattice: &Lattice, channel: Channel) -> usize {
    types_of(lattice, channel).len()
}

/// The number of types of the pair basis that the ladder of `channel`
/// solves for `lattice` in a run of the driver: those of `n_types`,
/// unless the particle-hole ladder folds them, on a lattice without a
/// Zeeman field (`docs/theory/kpoint-kanamori.md`, section 13). The
/// count of the memory estimate (`run::memory`) for a run.
pub(crate) fn n_types_of_run(lattice: &Lattice, channel: Channel) -> usize {
    if channel == Channel::Hole && lattice.zeeman_is_zero() {
        types_of(lattice, channel).folded(0).0.len()
    } else {
        n_types(lattice, channel)
    }
}

/// The types of `channel` of `lattice`: those of its on-site pairs and its
/// bonds and, under the Kanamori lists, the pairs of the site-orbitals of
/// one site besides (`docs/theory/kpoint-kanamori.md`, sections 3 and
/// 11). The one rule of the constructors and of the count of the memory
/// estimate (R34 of the v5 plan).
fn types_of(lattice: &Lattice, channel: Channel) -> Types {
    let extra = kanamori_pairs(lattice);
    Types::with_pairs(
        lattice,
        channel,
        if lattice.has_kanamori() {
            extra.as_slice()
        } else {
            &[]
        },
    )
}

/// The pairs `(a, b)`, `a < b`, of the site-orbitals of one site of
/// `lattice`.
fn kanamori_pairs(lattice: &Lattice) -> Vec<(usize, usize)> {
    let (n, orb) = (lattice.n_site_orbitals(), lattice.n_orb());
    (0..n)
        .flat_map(|a| (a + 1..n).map(move |b| (a, b)))
        .filter(|(a, b)| a / orb == b / orb)
        .collect()
}
impl Types {
    /// The types of `channel` of `lattice`: the on-site pairs `(a, a, 0;
    /// up, down)` of every site-orbital and, in the particle-hole channel,
    /// their reverses; the pairs `(a, b, r; s, t)` of every bond type for
    /// the two spins and, in the particle-hole channel, their reverses
    /// `(b, a, -r; t, s)`, as the pair basis of the cluster.
    ///
    /// A bond `(a, b, r, v)` of the lattice joins the pairs
    /// `(R, a) - (R + r, b)`, the real-space image of `v_q`: for two
    /// different site-orbitals also the pairs `(R, a) - (R - r, b)`, the
    /// same pairs when `2 r = 0` (twice the amplitude); for one
    /// site-orbital the same pairs (once), unless `2 r = 0` (twice). Each
    /// unordered pair is one oriented type, the canonical orientation of
    /// `(a, b, r)` and its reverse `(b, a, -r)`.
    ///
    /// The pairs `extra` of two site-orbitals of one site, of cell vector
    /// zero, join the bonds as types without a bond term: the types of
    /// the Kanamori vertex, whose rung is built apart (`rungs_of`).
    fn with_pairs(lattice: &Lattice, channel: Channel, extra: &[(usize, usize)]) -> Types {
        let both = channel == Channel::Hole;
        let grid = lattice.grid();
        let zero = vec![0.0; lattice.dim()];
        let mut types = Vec::new();
        for a in 0..lattice.n_site_orbitals() {
            types.push(Type {
                a,
                b: a,
                s: 0,
                t: 1,
                bond: None,
                d: zero.clone(),
            });
            if both {
                types.push(Type {
                    a,
                    b: a,
                    s: 1,
                    t: 0,
                    bond: None,
                    d: zero.clone(),
                });
            }
        }
        let fold = |r: &[i64]| grid.multi(grid.index(r));
        let mut bonds: Vec<Bond> = Vec::new();
        let mut join = |a: usize, b: usize, vector: &[i64], term: Option<usize>| {
            let back: Vec<i64> = vector.iter().map(|x| -x).collect();
            let (cell, back_cell) = (fold(vector), fold(&back));
            // the canonical orientation of the pair and its reverse
            let (x, y, listed, folded) = if (a, b, &cell) <= (b, a, &back_cell) {
                (a, b, vector.to_vec(), cell)
            } else {
                (b, a, back, back_cell)
            };
            let found = bonds
                .iter_mut()
                .find(|bond| bond.a == x && bond.b == y && bond.cell == folded);
            match found {
                Some(bond) => bond.terms.extend(term.map(|term| (term, 1.0))),
                None => bonds.push(Bond {
                    a: x,
                    b: y,
                    r: listed,
                    cell: folded,
                    terms: term.iter().map(|term| (*term, 1.0)).collect(),
                }),
            }
        };
        for (term, listed) in lattice.bonds().iter().enumerate() {
            join(listed.a, listed.b, &listed.r, Some(term));
            let back: Vec<i64> = listed.r.iter().map(|x| -x).collect();
            if listed.a != listed.b || fold(&listed.r) == fold(&back) {
                join(listed.a, listed.b, &back, Some(term));
            }
        }
        for &(a, b) in extra {
            join(a, b, &vec![0; lattice.dim()], None);
        }
        for (bond, kind) in bonds.iter().enumerate() {
            let d = lattice.cartesian(&kind.r);
            let e = lattice.cartesian(&kind.r.iter().map(|x| -x).collect::<Vec<i64>>());
            for s in 0..SPIN {
                for t in 0..SPIN {
                    types.push(Type {
                        a: kind.a,
                        b: kind.b,
                        s,
                        t,
                        bond: Some(bond),
                        d: d.clone(),
                    });
                    if both {
                        types.push(Type {
                            a: kind.b,
                            b: kind.a,
                            s: t,
                            t: s,
                            bond: Some(bond),
                            d: e.clone(),
                        });
                    }
                }
            }
        }
        Types {
            channel,
            types,
            bonds,
        }
    }

    /// The number of types, the block size of the channel.
    fn len(&self) -> usize {
        self.types.len()
    }

    /// The on-site part of the rung per step record: the entries of the
    /// on-site pair types alone, those of the bond types zero
    /// (`docs/theory/channels.md`, section 3).
    fn onsite_rung(&self, rung: &[DenseMat]) -> Vec<DenseMat> {
        rung.iter()
            .map(|r| {
                let mut out = r.clone();
                for (k, ty) in self.types.iter().enumerate() {
                    if ty.bond.is_some() {
                        out.set(k, k, Complex::ZERO);
                    }
                }
                out
            })
            .collect()
    }

    /// The basis of the indices of a block of the types (V6e of the v4
    /// plan): the label `(a, s; b, t; r)` of every pair type, the
    /// site-orbitals and the spins of its two members and the cell vector
    /// of the second one.
    fn aux_basis(&self) -> AuxBasis {
        AuxBasis::Pairs(
            self.types
                .iter()
                .map(|t| {
                    let r: Vec<String> = t.d.iter().map(|x| format!("{x}")).collect();
                    format!("({},{};{},{};{})", t.a, t.s, t.b, t.t, r.join(","))
                })
                .collect(),
        )
    }

    /// The rung per step record (the library steps `0..=nt`, then the
    /// initial values): `U_a(t)` of an on-site type and the amplitude of
    /// its bond type otherwise, on the diagonal.
    fn rungs(&self, core: &Core, nt: i64, hstep: f64) -> Vec<DenseMat> {
        (0..=nt)
            .chain([MATSUBARA])
            .map(|tstp| {
                let at = core.at(tstp, hstep);
                let mut r = DenseMat::zeros(self.len());
                for (k, ty) in self.types.iter().enumerate() {
                    let u = |a: usize| {
                        if tstp == MATSUBARA {
                            core.lattice().u_initial(a)
                        } else {
                            core.lattice().u_at(a, tstp as f64 * hstep)
                        }
                    };
                    let v = match ty.bond {
                        None => u(ty.a),
                        Some(bond) => self.bonds[bond]
                            .terms
                            .iter()
                            .map(|(term, times)| times * at(&core.lattice().bonds()[*term].c))
                            .sum(),
                    };
                    r.set(k, k, Complex::new(v, 0.0));
                }
                r
            })
            .collect()
    }

    /// The rung per step record under the Kanamori lists, from the vertex
    /// of the cell (`docs/theory/kpoint-kanamori.md`): in the particle-hole
    /// channel the density part of the vertex on the diagonal,
    /// `\bar v_{(a s)(b t), (a s)(b t)}` of the type `(a, b; s, t)`
    /// (section 3: `U' - J` between equal spins, `U'` between opposite
    /// spins, the on-site `U`); in the particle-particle channel the whole
    /// vertex between the pairs of the types, `v_{[a s][b t]}`, the spin
    /// flip and the pair hopping included (section 11).
    fn rungs_of(&self, vertex: &BareVertex) -> Vec<DenseMat> {
        match self.channel {
            Channel::Hole => density_vertex(vertex)
                .into_iter()
                .map(|d| {
                    let mut r = DenseMat::zeros(self.len());
                    for (k, ty) in self.types.iter().enumerate() {
                        r.set(k, k, d.get(SPIN * ty.a + ty.s, SPIN * ty.b + ty.t));
                    }
                    r
                })
                .collect(),
            Channel::Pair => {
                let basis = PairBasis::connected(vertex, PairChannel::ParticleParticle);
                // the pair of a type on the spin-orbitals `2 a + s` of the
                // cell, in the order of the cluster
                let position = |ty: &Type| {
                    let (x, y) = (SPIN * ty.a + ty.s, SPIN * ty.b + ty.t);
                    basis
                        .position(x.min(y), x.max(y))
                        .map(|(k, _)| k)
                        .expect("the pair of a type is in the basis of the vertex")
                };
                let positions: Vec<usize> = self.types.iter().map(position).collect();
                rung_pp(vertex, &basis)
                    .into_iter()
                    .map(|v| {
                        let mut r = DenseMat::zeros(self.len());
                        for (i, p) in positions.iter().enumerate() {
                            for (j, q) in positions.iter().enumerate() {
                                r.set(i, j, v.get(*p, *q));
                            }
                        }
                        r
                    })
                    .collect()
            }
        }
    }

    /// The types whose first member carries the spin `s`, the table of
    /// the solve of a folded ladder of the particle-hole channel
    /// (`docs/theory/kpoint-kanamori.md`, section 13), and, for every
    /// type of `self`, the type of that table that stands for it: the
    /// type itself, or its flip `(a, b, r; 1 - s, 1 - t)`.
    fn folded(&self, s: usize) -> (Types, Vec<usize>) {
        assert!(
            self.channel == Channel::Hole,
            "the folded table is that of the particle-hole channel"
        );
        let same =
            |x: &Type, y: &Type| x.a == y.a && x.b == y.b && x.s == y.s && x.t == y.t && x.d == y.d;
        let types: Vec<Type> = self.types.iter().filter(|ty| ty.s == s).cloned().collect();
        let mirror = self
            .types
            .iter()
            .map(|ty| {
                let mut flip = ty.clone();
                flip.s = SPIN - 1 - ty.s;
                flip.t = SPIN - 1 - ty.t;
                types
                    .iter()
                    .position(|kept| same(kept, if ty.s == s { ty } else { &flip }))
                    .expect("the flip of a type of the particle-hole channel is a type")
            })
            .collect();
        (
            Types {
                channel: self.channel,
                types,
                bonds: self.bonds.clone(),
            },
            mirror,
        )
    }
}

/// The kind of the pairwise contraction of a group.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    /// `bubble1`: the second line at the reversed arguments.
    Reversed,

    /// `bubble2`: the second line at the same arguments.
    Parallel,
}

/// The contractions of one momentum sum: the pairs, the spins of the two
/// lines, the kind, the sign and the exponents `q` and `e` of the phase
/// `e^{i Q . q} e^{i k . e}` of the weight.
#[derive(Clone, Debug, PartialEq)]
struct Group {
    /// The pairs of the group.
    pairs: Vec<Pair>,

    /// The spin of the first line.
    spin_a: usize,

    /// The spin of the second line.
    spin_b: usize,

    /// The kind of the contraction.
    kind: Kind,

    /// The sign of the weight.
    sign: f64,

    /// The exponent of `Q`.
    q: Vec<f64>,

    /// The exponent of `k`.
    e: Vec<f64>,
}

/// Inserts a pair into the group of its lines, kind, sign and exponents.
#[allow(clippy::too_many_arguments)]
fn insert(
    groups: &mut Vec<Group>,
    pair: Pair,
    spin_a: usize,
    spin_b: usize,
    kind: Kind,
    sign: f64,
    q: Vec<f64>,
    e: Vec<f64>,
) {
    let found = groups.iter_mut().find(|g| {
        g.spin_a == spin_a
            && g.spin_b == spin_b
            && g.kind == kind
            && g.sign == sign
            && g.q == q
            && g.e == e
    });
    match found {
        Some(g) => g.pairs.push(pair),
        None => groups.push(Group {
            pairs: vec![pair],
            spin_a,
            spin_b,
            kind,
            sign,
            q,
            e,
        }),
    }
}

/// The groups of the bubble of the channel: for every pair of types the
/// direct contraction and, in the particle-particle channel, the exchange
/// contraction.
fn bubbles(types: &Types) -> Vec<Group> {
    let zero = vec![0.0; types.types[0].d.len()];
    let mut groups = Vec::new();
    for (i, x) in types.types.iter().enumerate() {
        for (j, y) in types.types.iter().enumerate() {
            let direct = x.s == y.s && x.t == y.t;
            let exchange = types.channel == Channel::Pair && x.s == y.t && x.t == y.s;
            if direct {
                // the weight -w_k e^{i (Q - k) . (d - d')} (pp) or
                // -w_k e^{i (k - Q) . (d' - d)} (ph): the same exponents
                insert(
                    &mut groups,
                    Pair {
                        c1: i,
                        c2: j,
                        a1: x.a,
                        a2: y.a,
                        b1: x.b,
                        b2: y.b,
                    },
                    x.s,
                    x.t,
                    if types.channel == Channel::Pair {
                        Kind::Parallel
                    } else {
                        Kind::Reversed
                    },
                    -1.0,
                    minus(&x.d, &y.d),
                    minus(&y.d, &x.d),
                );
            }
            if exchange {
                // the weight +w_k e^{i Q . d} e^{-i k . (d + d')}
                insert(
                    &mut groups,
                    Pair {
                        c1: i,
                        c2: j,
                        a1: x.a,
                        a2: y.b,
                        b1: x.b,
                        b2: y.a,
                    },
                    x.s,
                    x.t,
                    Kind::Parallel,
                    1.0,
                    x.d.clone(),
                    minus(&zero, &plus(&x.d, &y.d)),
                );
            }
        }
    }
    groups
}

/// The unfolded table of a folded ladder: what rebuilds its two-particle
/// blocks (`PairLadder::auxiliaries`).
struct Folded {
    /// The types of the unfolded table, the basis of the indices of the
    /// blocks.
    full: Types,

    /// For every type of `full`, the type of the solve that stands for
    /// it: the type itself when its first member carries the spin up, its
    /// flip otherwise.
    mirror: Vec<usize>,

    /// The rung per step record on the unfolded types, the rung of the
    /// type that stands for each one.
    rung: Vec<DenseMat>,
}

/// The groups of the self-energy of spin down of a folded ladder: those
/// of spin up with the spin of the partner line flipped, `t -> 1 - t`
/// (`docs/theory/kpoint-kanamori.md`, section 13).
fn flipped(groups: &[Group]) -> Vec<Group> {
    groups
        .iter()
        .map(|g| Group {
            spin_a: SPIN - 1 - g.spin_a,
            spin_b: SPIN - 1 - g.spin_b,
            ..g.clone()
        })
        .collect()
}

/// Copies the step `tstp` of the solution `t` of a folded ladder into
/// the step of `out` on the unfolded types (`docs/theory/kpoint-kanamori.md`,
/// section 13): the block of two types of one spin pair is the block of
/// the types of the solve that stand for them, any other block zero.
fn expand(tstp: i64, t: &ContourGreen, folded: &Folded, out: &mut ContourGreen) {
    let Folded { full, mirror, .. } = folded;
    let (m, big) = (t.size1, out.size1);
    for (c, k, _, _) in step_blocks(tstp, t, 0) {
        let tb = DenseMat::from_slice(m, m, block(t, c, k));
        let ob = block_mut(out, c, k);
        ob.fill(Complex::ZERO);
        for (i, x) in full.types.iter().enumerate() {
            for (j, y) in full.types.iter().enumerate() {
                if (x.s, x.t) == (y.s, y.t) {
                    ob[big * i + j] = tb.get(mirror[i], mirror[j]);
                }
            }
        }
    }
}

/// The groups of the self-energy of every spin of the external line: the
/// pairs the types form with the external line as their first member
/// (`pi = 0`, the sign `+1`) and, in the particle-particle channel, as
/// their second member (`pi = 1`, the sign `-1`), the partner spins equal.
fn closings(types: &Types) -> [Vec<Group>; SPIN] {
    let mut out = [Vec::new(), Vec::new()];
    for (spin, target) in out.iter_mut().enumerate() {
        // (type, orbital of the external line, orbital of the partner,
        // spin of the partner, sign, pi)
        let roles: Vec<(usize, usize, usize, usize, f64, f64)> = types
            .types
            .iter()
            .enumerate()
            .flat_map(|(i, x)| {
                let first = (x.s == spin).then_some((i, x.a, x.b, x.t, 1.0, 0.0));
                let second = (types.channel == Channel::Pair && x.t == spin)
                    .then_some((i, x.b, x.a, x.s, -1.0, 1.0));
                [first, second].into_iter().flatten()
            })
            .collect();
        for (i, a, b, t, si, pi) in &roles {
            for (j, a2, b2, t2, sj, pj) in &roles {
                if t != t2 {
                    continue;
                }
                let (x, y) = (&types.types[*i], &types.types[*j]);
                // the phases of section 6:
                // e^{i Q . [(1 - pi_q) d' - (1 - pi_p) d]}
                // e^{i k . [2 d' pi_q - 2 d pi_p - (d' - d)]} (pp) or
                // e^{i (k - Q) . (d - d')} (ph)
                let scaled = |v: &[f64], f: f64| -> Vec<f64> { v.iter().map(|x| f * x).collect() };
                let (kind, sign, q, e) = match types.channel {
                    Channel::Pair => (
                        Kind::Reversed,
                        si * sj,
                        minus(&scaled(&y.d, 1.0 - pj), &scaled(&x.d, 1.0 - pi)),
                        minus(
                            &plus(&scaled(&y.d, 2.0 * pj), &scaled(&x.d, -2.0 * pi)),
                            &minus(&y.d, &x.d),
                        ),
                    ),
                    // the phase e^{i (k - Q) . (d - d')}: Q along d' - d, k along d - d'
                    Channel::Hole => (Kind::Parallel, 1.0, minus(&y.d, &x.d), minus(&x.d, &y.d)),
                };
                insert(
                    target,
                    Pair {
                        c1: *a,
                        c2: *a2,
                        a1: *i,
                        a2: *j,
                        b1: *b,
                        b2: *b2,
                    },
                    *t,
                    *t,
                    kind,
                    sign,
                    q,
                    e,
                );
            }
        }
    }
    out
}

/// The bosonic sets of every k point, one `m x m` block of the pair
/// types, the tools of every chunk of k points, and the cell-periodic
/// copy of the step.
struct Workspace {
    /// The kernel `F = Phi V`.
    kernel: GreenSet,

    /// The partner `F^cc = V Phi` of the kernel.
    kernel_cc: GreenSet,

    /// The solution `T` of the ladder equation.
    solution: GreenSet,

    /// The lines of the step records of the screened ladder `W = V T V`
    /// per k point (V23b of the v5 plan).
    screened: Vec<StepRecords>,

    /// The lines of the step records of the tagged screened ladders
    /// `W^{(L)}` and `W^{(R)}` per k point (`docs/theory/channels.md`,
    /// section 3); empty for a run that does not resolve the channel.
    tagged: [Vec<StepRecords>; 2],

    /// The bubble, the screened block of the step and the VIE2 workspace
    /// of the library, one of each per chunk of k points (V23b of the
    /// v5 plan).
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

    /// The solution and the screened ladder of every k point rebuilt on
    /// the unfolded types of a folded ladder; unset until the first call
    /// of `auxiliaries` (V30 of the v5 plan).
    rebuilt: OnceLock<Box<(GreenSet, GreenSet)>>,
}

/// The tools of one chunk of k points: the bubble is written and read
/// within one step alone, and the screened block of the step is copied
/// into the lines, so every k point of the chunk reuses them.
struct Tools {
    /// The VIE2 workspace of the library.
    vie2: Vie2Workspace,

    /// The bubble `Phi`, the source of the ladder equation.
    source: ContourGreen,

    /// The screened ladder `W = V T V` of the step.
    screened: ContourGreen,

    /// The tagged screened ladders of the step, the rung replaced by its
    /// on-site part at the left and at the right; with the channel
    /// resolved alone.
    tagged: Option<[ContourGreen; 2]>,
}

impl Workspace {
    /// The sets on a block contour of `m` pair types.
    fn new(ctx: &SolverContext, core: &Core, m: usize, channel: bool) -> Workspace {
        let build = || {
            GreenSet::from_fn(
                ctx.contour,
                SpinLayout::Bosonic { n_orb: m },
                core.nk(),
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        // the grid of the solver with the block of the pair types
        let block = Contour::new(
            ctx.contour.nt,
            ctx.contour.ntau,
            m as i64,
            m as i64,
            ctx.contour.tmax(),
            ctx.contour.beta,
        );
        let tools = |channel: bool| Tools {
            vie2: Vie2Workspace::new(ctx.order(), m, ctx.contour.ntau as usize),
            source: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            screened: ContourGreen::new(&block, Sign::Bose, Complex::ZERO),
            tagged: if channel {
                Some([(); 2].map(|()| ContourGreen::new(&block, Sign::Bose, Complex::ZERO)))
            } else {
                None
            },
        };
        Workspace {
            kernel: build(),
            kernel_cc: build(),
            solution: build(),
            screened: (0..core.nk())
                .map(|_| StepRecords::new(ctx.order()))
                .collect(),
            tagged: [(); 2].map(|()| {
                if channel {
                    (0..core.nk())
                        .map(|_| StepRecords::new(ctx.order()))
                        .collect()
                } else {
                    Vec::new()
                }
            }),
            tools: (0..n_chunks(ctx.solver.threads, core.nk()))
                .map(|_| tools(channel))
                .collect(),
            contour: ctx.contour.clone(),
            blocks: OnceLock::new(),
            cell: None,
            rebuilt: OnceLock::new(),
        }
    }

    /// The screened ladder of every k point built from the solution:
    /// `W = V T V` of every step record, that `auxiliaries` exposes.
    fn screened_of(&self, rung: &[DenseMat]) -> GreenSet {
        let nk = self.solution.n_points();
        let m = self.solution.get(KPointIdx(0), 0).size1;
        let mut set = GreenSet::from_fn(
            &self.contour,
            SpinLayout::Bosonic { n_orb: m },
            nk,
            |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
        );
        for (q, t) in self.solution.as_slice().iter().enumerate() {
            let w = set.get_mut(KPointIdx(q), 0);
            for tstp in (MATSUBARA..=MATSUBARA).chain(0..=self.contour.nt) {
                screen(tstp, t, rung, w);
            }
        }
        set
    }

    /// The solution and the screened ladder of every k point on the
    /// unfolded types of a folded ladder, from the solution of the solve
    /// (`docs/theory/kpoint-kanamori.md`, section 13).
    fn rebuilt_of(&self, folded: &Folded) -> Box<(GreenSet, GreenSet)> {
        let nk = self.solution.n_points();
        let build = || {
            GreenSet::from_fn(
                &self.contour,
                SpinLayout::Bosonic {
                    n_orb: folded.full.len(),
                },
                nk,
                |c, _, _| ContourGreen::new(c, Sign::Bose, Complex::ZERO),
            )
        };
        let (mut chi, mut screened) = (build(), build());
        for (q, t) in self.solution.as_slice().iter().enumerate() {
            let (x, w) = (
                chi.get_mut(KPointIdx(q), 0),
                screened.get_mut(KPointIdx(q), 0),
            );
            for tstp in (MATSUBARA..=MATSUBARA).chain(0..=self.contour.nt) {
                expand(tstp, t, folded, x);
                screen(tstp, x, &folded.rung, w);
            }
        }
        Box::new((chi, screened))
    }

    /// The bubble and the kernel of the steps `tstps` and the solve of
    /// the stage, then the screened ladder of the steps, for every k
    /// point in parallel (the start-up block builds `0..=k` and screens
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
        groups: &[Group],
        rung: &[DenseMat],
        onsite: &[DenseMat],
        g: &GreenSet,
    ) -> Result<(), SolveError> {
        let Workspace {
            kernel,
            kernel_cc,
            solution,
            screened,
            tagged,
            tools,
            cell,
            ..
        } = self;
        let cell = core.cell_view(g, cell);
        let threads = ctx.solver.threads;
        // the tagged records of every k point: none for a run that does
        // not resolve the channel
        let resolved = !tagged[0].is_empty();
        let [left, right] = tagged.each_mut();
        let records: Vec<Option<(&mut StepRecords, &mut StepRecords)>> = if resolved {
            left.iter_mut().zip(right.iter_mut()).map(Some).collect()
        } else {
            (0..core.nk()).map(|_| None).collect()
        };
        // the three bosonic blocks and the lines of every k point
        let mut blocks: Vec<_> = kernel
            .as_mut_slice()
            .iter_mut()
            .zip(kernel_cc.as_mut_slice())
            .zip(solution.as_mut_slice())
            .zip(screened.iter_mut())
            .zip(records)
            .collect();
        let tol = ctx.solver.residual_tol;
        try_for_chunks_with(threads, &mut blocks, tools, |q0, chunk, tools| {
            let Tools {
                vie2,
                source,
                screened: w,
                tagged: tagged_buf,
            } = tools;
            for (offset, ((((f, fcc), t), lines), tagged)) in chunk.iter_mut().enumerate() {
                let q = q0 + offset;
                for tstp in tstps.clone() {
                    bubble(tstp, core, groups, cell, source, q);
                    kernels(tstp, source, rung, 1.0, f, fcc);
                }
                solve(*tstps.end(), ctx, stage, t, f, fcc, source, vie2).map_err(|failure| {
                    SolveError::residual(format!("T (q = {q})"), failure, tol)
                })?;
                for tstp in tstps.clone() {
                    screen(tstp, t, rung, w);
                    lines.take(tstp, w);
                    // the channel of the interaction energy: `U T V` and
                    // `V T U`, the rung of the on-site pair types alone
                    if let (Some((left, right)), Some(buf)) = (tagged.as_mut(), tagged_buf.as_mut())
                    {
                        screen_with(tstp, t, onsite, rung, &mut buf[0]);
                        left.take(tstp, &buf[0]);
                        screen_with(tstp, t, rung, onsite, &mut buf[1]);
                        right.take(tstp, &buf[1]);
                    }
                }
            }
            Ok(())
        })?;
        Ok(())
    }
}

/// The bubble block of the k point `q` on the step `tstp`: every group as
/// one momentum sum, the lines of the group with the phases of the pair
/// types, into the cleared step of `b`.
fn bubble(
    tstp: i64,
    core: &Core,
    groups: &[Group],
    cell: &GreenSet,
    b: &mut ContourGreen,
    q: usize,
) {
    clear_step(tstp, b);
    let (nk, w) = (core.nk(), core.weight());
    let qv = core.kvec(q);
    let gs = cell.as_slice();
    for k in 0..nk {
        let kv = core.kvec(k);
        for g in groups {
            let weight = Complex::new(g.sign * w, 0.0) * phase(qv, &g.q) * phase(kv, &g.e);
            let a = &gs[k * SPIN + g.spin_a];
            // the second line at `q - k` (particle-particle) or at `k - q`
            // (particle-hole)
            let other = match g.kind {
                Kind::Parallel => core.difference(q, k),
                Kind::Reversed => core.difference(k, q),
            };
            let c = &gs[other * SPIN + g.spin_b];
            contract(tstp, g, a, c, b, weight);
        }
    }
}

/// The contraction of a group at the step `tstp` with the weight; `a`
/// is a block of a contour or the lines of the step.
fn contract<A: Operand>(
    tstp: i64,
    g: &Group,
    a: &A,
    c: &ContourGreen,
    out: &mut ContourGreen,
    weight: Complex,
) {
    match g.kind {
        Kind::Reversed => bubble1_step(tstp, out, a, a, c, c, &g.pairs, weight),
        Kind::Parallel => bubble2_lines_step(tstp, out, a, a, c, c, &g.pairs, weight),
    }
}

/// The two-time self-energy of every `(k, spin)` on the step `tstp`:
/// `i sum_Q w_Q W_{tau tau'}(Q)(1, 2)` times the line of the partner spin
/// at `Q - k` (particle-particle) or at `k - Q` (particle-hole), with the
/// phases of the pair types; the `(k, spin)` in parallel.
#[allow(clippy::too_many_arguments)]
fn close(
    tstp: i64,
    core: &Core,
    threads: usize,
    channel: Channel,
    closings: &[Vec<Group>; SPIN],
    cell: &GreenSet,
    sigma: &mut GreenSet,
    screened: &[StepRecords],
) {
    let weight = core.weight();
    let gs = cell.as_slice();
    for_chunks(threads, sigma.as_mut_slice(), |start, chunk| {
        for (i, sb) in chunk.iter_mut().enumerate() {
            let (k, spin) = ((start + i) / SPIN, (start + i) % SPIN);
            clear_step(tstp, sb);
            for (q, records) in screened.iter().enumerate() {
                let wq = records.lines(tstp);
                let qv = core.kvec(q);
                for g in &closings[spin] {
                    let weight = Complex::new(g.sign * weight, 0.0)
                        * phase(qv, &g.q)
                        * phase(core.kvec(k), &g.e);
                    let other = match channel {
                        Channel::Pair => core.difference(q, k),
                        Channel::Hole => core.difference(k, q),
                    };
                    let gb = &gs[other * SPIN + g.spin_a];
                    contract(tstp, g, wq, gb, sb, weight);
                }
            }
        }
    });
}

/// The channel of the steps `tstps` (`docs/theory/channels.md`, section
/// 5): the two tagged self-energies of each step from the tagged lines,
/// the gauge of the solver restored, and the Hartree-Fock part, then the
/// Galitskii terms; nothing for a run that does not resolve the channel.
#[allow(clippy::too_many_arguments)]
fn channel_of(
    tagged: &mut Option<Box<Tagged>>,
    channel: Channel,
    closings: &[Vec<Group>; SPIN],
    ctx: &SolverContext,
    core: &Core,
    ws: &Workspace,
    tstps: RangeInclusive<i64>,
    cell: &GreenSet,
    g: &GreenSet,
) {
    let Some(tagged) = tagged.as_mut() else {
        return;
    };
    let threads = ctx.solver.threads;
    let lines = &ws.tagged;
    for tstp in tstps.clone() {
        tagged.tag(core, threads, tstp, |side, set| {
            close(
                tstp,
                core,
                threads,
                channel,
                closings,
                cell,
                set,
                &lines[side],
            )
        });
        tagged.write_hartree_fock(core, ctx, tstp, g);
    }
    for tstp in tstps {
        tagged.add_correlation(ctx, core, tstp, g);
    }
}

/// The T-matrix approximation of a channel in the pair basis in momentum
/// space; `kpoint_tpp.rs` and `kpoint_tph.rs` wrap it for a lattice with
/// non-local bonds or the Kanamori lists (`docs/theory/kpoint-kanamori.md`).
pub(crate) struct PairLadder {
    /// The shared core.
    core: Core,

    /// The ladder channel.
    channel: Channel,

    /// The name of the approximation in the messages.
    name: &'static str,

    /// The number of pair types, the block size of the channel.
    m: usize,

    /// The rung per step record (the library steps `0..=nt`, then the
    /// initial values).
    rung: Vec<DenseMat>,

    /// The vertex of the cell under the Kanamori lists of the lattice
    /// (`docs/theory/kpoint-kanamori.md`), whose rung and Hartree-Fock
    /// block the ladder takes; `None` for a density-density lattice,
    /// boxed to keep the ladder small.
    kanamori: Option<Box<BareVertex>>,

    /// The groups of the bubble.
    bubbles: Vec<Group>,

    /// The groups of the self-energy, per spin of the external line.
    closings: [Vec<Group>; SPIN],

    /// The pair types, the basis of the indices of a block.
    types: Box<Types>,

    /// The bosonic sets; allocated at the first entry.
    workspace: Option<Workspace>,

    /// `Sigma^HF` of the library steps `0..=nt`, then the Matsubara
    /// slot, per `(k, spin)`; recorded for the energy observables.
    sigma_h: Vec<Vec<DenseMat>>,

    /// The on-site part of the rung per step record, the entries of the
    /// on-site pair types alone, for the channel of the interaction
    /// energy (`docs/theory/channels.md`, section 3).
    onsite: Vec<DenseMat>,

    /// Whether the run asked for the channel
    /// (`SelfEnergy::resolve_channels`).
    resolved: bool,

    /// The tagged self-energies and `E_U`, boxed to keep the ladder
    /// small; allocated at the first entry of a run that resolves the
    /// channel.
    tagged: Option<Box<Tagged>>,

    /// The unfolded table of a folded ladder, the particle-hole channel
    /// on a lattice without a Zeeman field
    /// (`docs/theory/kpoint-kanamori.md`, section 13): `types` is then
    /// the table of the solve, the types whose first member carries the
    /// spin up; `None` for an unfolded ladder.
    folded: Option<Box<Folded>>,
}

impl PairLadder {
    /// The auxiliary blocks of the solved ladder (V6e of the v4 plan):
    /// `chi`, the solution, and `screened`, of every q point on the pair
    /// types; the spin is part of a pair type.
    pub(crate) fn auxiliaries(&self) -> Vec<Auxiliary<'_>> {
        let Some(ws) = self.workspace.as_ref() else {
            return Vec::new();
        };
        let channel = match self.channel {
            Channel::Pair => AuxChannel::Pair,
            Channel::Hole => AuxChannel::Hole,
        };
        // the screened ladder is built from the solution at the first call
        // (V23b of the v5 plan); a folded ladder rebuilds the solution and
        // the screened ladder on the unfolded types (V30 of the v5 plan)
        let (solution, screened, basis) = match &self.folded {
            None => {
                let screened = ws.blocks.get_or_init(|| ws.screened_of(&self.rung));
                (
                    ws.solution.as_slice(),
                    screened.as_slice(),
                    self.types.aux_basis(),
                )
            }
            Some(folded) => {
                let rebuilt = ws.rebuilt.get_or_init(|| ws.rebuilt_of(folded));
                (
                    rebuilt.0.as_slice(),
                    rebuilt.1.as_slice(),
                    folded.full.aux_basis(),
                )
            }
        };
        solution
            .iter()
            .zip(screened)
            .enumerate()
            .flat_map(|(q, (solution, screened))| {
                channel_pair(channel, Some(q), None, basis.clone(), solution, screened)
            })
            .collect()
    }
    /// The ladder of `channel` for `lattice` on a grid with `nt`
    /// real-time steps of `hstep`: every pair of the channel in the
    /// orientations the channel takes.
    pub(crate) fn new(
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
        channel: Channel,
        name: &'static str,
    ) -> PairLadder {
        Self::build(lattice, nt, hstep, channel, name, false)
    }

    /// The ladder of `channel` for a run whose Green's function is
    /// symmetric in the two spins: in the particle-hole channel on a
    /// lattice without a Zeeman field the types whose first member
    /// carries the spin up alone are solved, and the spin down closes on
    /// their flips (`docs/theory/kpoint-kanamori.md`, section 13). Any
    /// other lattice, and any other channel, gives the ladder of `new`.
    pub(crate) fn folded(
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
        channel: Channel,
        name: &'static str,
    ) -> PairLadder {
        Self::build(lattice, nt, hstep, channel, name, true)
    }

    /// The number of pair types of the solve, the size of the blocks of
    /// the ladder.
    pub(crate) fn block_size(&self) -> usize {
        self.m
    }

    /// The ladder of `channel`, folded when `fold` is asked and the
    /// symmetry allows it.
    fn build(
        lattice: &Lattice,
        nt: i64,
        hstep: f64,
        channel: Channel,
        name: &'static str,
        fold: bool,
    ) -> PairLadder {
        assert!(nt >= 1, "{name}: at least one real-time step");
        // a bond between a site-orbital and itself whose cell vector and its
        // reverse join the same two cells (the nearest-neighbour bond of a
        // ring of two sites): its two oriented instances are the same pair,
        // which the pair basis would count twice
        let grid = lattice.grid();
        let folded = |r: &[i64]| grid.multi(grid.index(r));
        assert!(
            !lattice.bonds().iter().any(|term| {
                let back: Vec<i64> = term.r.iter().map(|x| -x).collect();
                term.a == term.b && folded(&term.r) == folded(&back)
            }),
            "{name}: a bond between a site-orbital and itself whose cell vector and its reverse join the same two cells has no pair basis (docs/theory/kpoint_ladder.md, section 6)"
        );
        let core = Core::new(lattice);
        let full = types_of(lattice, channel);
        // the folded table: the particle-hole channel alone, on a lattice
        // without a Zeeman field
        let folded = (fold && channel == Channel::Hole && lattice.zeeman_is_zero())
            .then(|| Box::new(full.folded(0)));
        let (types, folded) = match folded {
            None => (full, None),
            Some(boxed) => {
                let (kept, mirror) = *boxed;
                (
                    kept,
                    Some(Box::new(Folded {
                        full,
                        mirror,
                        rung: Vec::new(),
                    })),
                )
            }
        };
        let kanamori = kanamori_vertex(lattice, nt, hstep, name).map(Box::new);
        let rung = match &kanamori {
            Some(vertex) => types.rungs_of(vertex),
            None => types.rungs(&core, nt, hstep),
        };
        let onsite = types.onsite_rung(&rung);
        // the rung on the unfolded types: the rung of the type that stands
        // for each one, the rung being invariant under the spin flip
        let folded = folded.map(|mut folded| {
            let rung: Vec<DenseMat> = rung
                .iter()
                .map(|r| {
                    let mut big = DenseMat::zeros(folded.full.len());
                    for (i, p) in folded.mirror.iter().enumerate() {
                        big.set(i, i, r.get(*p, *p));
                    }
                    big
                })
                .collect();
            folded.rung = rung;
            folded
        });
        // the spin down closes on the flip of the types of spin up
        let mut closings = closings(&types);
        if folded.is_some() {
            closings[1] = flipped(&closings[0]);
        }
        PairLadder {
            core,
            channel,
            name,
            m: types.len(),
            rung,
            kanamori,
            bubbles: bubbles(&types),
            closings,
            types: Box::new(types),
            workspace: None,
            onsite,
            resolved: false,
            tagged: None,
            folded,
            sigma_h: vec![
                vec![DenseMat::zeros(lattice.n_site_orbitals()); SPIN * lattice.nk()];
                nt as usize + 2
            ],
        }
    }

    /// Lets the ladder resolve the channel of the interaction energy
    /// (`docs/theory/channels.md`) from now on: the trait method
    /// `SelfEnergy::resolve_channels` of the approximation that wraps it.
    pub(crate) fn resolve_channels(&mut self) {
        self.resolved = true;
    }

    /// `E_U` of the library steps `0..=nt`, then the Matsubara slot, of a
    /// run that resolves the channel; `None` otherwise.
    pub(crate) fn hubbard_channel(&self) -> Option<&[f64]> {
        self.tagged.as_deref().map(Tagged::energy)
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
            self.tagged = self.resolved.then(|| Box::new(Tagged::new(ctx, g)));
            self.workspace = Some(Workspace::new(ctx, &self.core, self.m, self.resolved));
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
        let PairLadder {
            core,
            channel,
            m: _,
            rung,
            kanamori,
            onsite,
            bubbles,
            closings,
            tagged,
            resolved: _,
            workspace,
            sigma_h,
            ..
        } = self;
        let ws = workspace.as_mut().expect("the workspace is allocated");
        let threads = ctx.solver.threads;
        core.fill_cell_steps(tstps.clone(), threads, g, &mut ws.cell, ctx.contour);
        ws.channels(tstps.clone(), stage, ctx, core, bubbles, rung, onsite, g)?;
        let cell = core.cell_view(g, &ws.cell);
        for tstp in tstps.clone() {
            close(
                tstp,
                core,
                threads,
                *channel,
                closings,
                cell,
                sigma,
                &ws.screened,
            );
            core.restore_step(tstp, threads, sigma);
            instantaneous(core, kanamori.as_deref(), ctx, tstp, g, h_eff, sigma_h);
        }
        channel_of(tagged, *channel, closings, ctx, core, ws, tstps, cell, g);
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

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::Term;
    use crate::sigma::kpoint_hf::cell_vertex;

    /// The ring of `n` sites with a nearest-neighbour bond of amplitude
    /// `v`: one site per cell, the hopping `t`, the on-site `u`.
    fn ring(n: usize, t: f64, u: Coupling, v: Coupling) -> Lattice {
        Lattice::new(
            vec![n],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(t),
            }],
            vec![u],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: v,
            }],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The types of the ring: the on-site pair and the four pairs of the
    /// bond in the particle-particle channel, both orders of each in the
    /// particle-hole one; the rung is `U` on the on-site type and the
    /// bond amplitude on the others.
    #[test]
    fn types_of_the_ring() {
        let (u, v) = (Coupling::constant(2.0), Coupling::constant(0.5));
        let lattice = ring(4, -1.0, u, v);
        let core = Core::new(&lattice);
        for (channel, m) in [(Channel::Pair, 5), (Channel::Hole, 10)] {
            let types = types_of(&lattice, channel);
            assert_eq!(types.len(), m);
            let rung = types.rungs(&core, 1, 0.05);
            assert_eq!(rung.len(), 3);
            // the on-site types carry `U`, the bond types the amplitude
            let onsite = if channel == Channel::Pair { 1 } else { 2 };
            for r in &rung {
                for k in 0..m {
                    let want = if k < onsite { 2.0 } else { 0.5 };
                    assert_eq!(r.get(k, k).re, want);
                }
            }
        }
    }

    /// The bond vertex of the cell-periodic gauge is `v_q` on the ring
    /// and differs from it by the positions of the basis in a cell of two
    /// site-orbitals.
    #[test]
    fn bond_vertex_is_v_q_on_the_ring() {
        let lattice = ring(4, -1.0, Coupling::constant(1.0), Coupling::constant(0.5));
        let core = Core::new(&lattice);
        for q in 0..core.nk() {
            let at = |c: &Coupling| c.value(0.0);
            let a = bond_vertex(&lattice, core.kvec(q), at);
            let b = lattice.v_q(core.kvec(q), at);
            assert_eq!(a.get(0, 0), b.get(0, 0));
        }
    }

    /// The groups of the ring with the nearest-neighbour bond: twelve of
    /// the particle-particle bubble and ten of the self-energy of a spin.
    #[test]
    fn groups_of_the_ring() {
        let lattice = ring(4, -1.0, Coupling::constant(1.0), Coupling::constant(0.5));
        let types = types_of(&lattice, Channel::Pair);
        assert_eq!(bubbles(&types).len(), 12);
        let closing = closings(&types);
        assert_eq!(closing[0].len(), 10);
        assert_eq!(closing[1].len(), 10);
    }

    /// A bond between one site-orbital and itself whose cell vector and
    /// its reverse join the same two cells (the nearest-neighbour bond of
    /// a ring of two sites) has no pair basis: the ladder is not built.
    #[test]
    #[should_panic(expected = "has no pair basis")]
    fn rejects_the_bond_of_a_ring_of_two_sites() {
        let lattice = ring(2, -1.0, Coupling::constant(1.0), Coupling::constant(0.5));
        let _ = PairLadder::new(&lattice, 1, 0.05, Channel::Pair, "test");
    }

    /// V24 (`docs/theory/kpoint-kanamori.md`, sections 3 and 11): the rung
    /// of a cell with two orbitals under the Kanamori lists is the vertex
    /// between the pairs. In the particle-particle channel the two-electron
    /// levels `U' - J` (the parallel spins of the two orbitals), `U'` and
    /// `U` (the double occupancies), the spin flip `- J` and the pair
    /// hopping `+ J'` between them, `J'` apart from `J`; in the
    /// particle-hole channel the density part alone, on the diagonal.
    #[test]
    fn kanamori_rung_is_the_two_electron_vertex() {
        let c = Coupling::constant;
        let lattice = Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0]],
            2,
            vec![c(0.0); 2],
            Vec::new(),
            vec![c(2.0); 2],
            Vec::new(),
            c(0.0),
        )
        .unwrap()
        .with_kanamori(vec![c(0.3); 2], vec![c(1.2); 2])
        .unwrap()
        .with_pair_hopping(vec![c(0.1); 2], Vec::new())
        .unwrap();
        let vertex = cell_vertex(&lattice, 1, 0.05, "test");
        let types = types_of(&lattice, Channel::Pair);
        // the position of the type `(a, b; s, t)`
        let at = |a: usize, b: usize, s: usize, t: usize| {
            types
                .types
                .iter()
                .position(|ty| ty.a == a && ty.b == b && ty.s == s && ty.t == t)
                .expect("the type of the cell")
        };
        let rung = &types.rungs_of(&vertex)[0];
        assert_eq!(types.len(), 6);
        // the diagonal: `U` on the double occupancies, `U' - J` between
        // the parallel spins of the two orbitals, `U'` between the
        // opposite ones
        let diagonal = |ty: &Type| {
            if ty.a == ty.b {
                2.0
            } else if ty.s == ty.t {
                1.2 - 0.3
            } else {
                1.2
            }
        };
        for k in 0..types.len() {
            let want = diagonal(&types.types[k]);
            assert!(
                (rung.get(k, k) - want).abs() < 1e-14,
                "{k}: {}",
                rung.get(k, k)
            );
        }
        // the spin flip `- J` between `(0, 1; up, down)` and
        // `(0, 1; down, up)`, the pair hopping `+ J'` between `(0, 0)` and
        // `(1, 1)`; every other element off the diagonal vanishes
        let (flip, hop) = (
            [at(0, 1, 0, 1), at(0, 1, 1, 0)],
            [at(0, 0, 0, 1), at(1, 1, 0, 1)],
        );
        for i in 0..types.len() {
            for j in 0..types.len() {
                let want = if flip == [i, j] || flip == [j, i] {
                    -0.3
                } else if hop == [i, j] || hop == [j, i] {
                    0.1
                } else if i == j {
                    continue;
                } else {
                    0.0
                };
                assert!(
                    (rung.get(i, j) - want).abs() < 1e-14,
                    "({i}, {j}): {}",
                    rung.get(i, j)
                );
            }
        }
        // the particle-hole channel: the density part alone
        let hole = types_of(&lattice, Channel::Hole);
        let rung = &hole.rungs_of(&vertex)[0];
        for k in 0..hole.len() {
            let ty = &hole.types[k];
            let want = if ty.a == ty.b {
                2.0
            } else if ty.s == ty.t {
                1.2 - 0.3
            } else {
                1.2
            };
            assert!(
                (rung.get(k, k) - want).abs() < 1e-14,
                "{k}: {}",
                rung.get(k, k)
            );
            for j in 0..hole.len() {
                assert!(j == k || rung.get(k, j).abs() < 1e-14, "({k}, {j})");
            }
        }
    }

    /// The cell of two orbitals under the Kanamori lists, `U = 2`,
    /// `U' = 1.2`, `J = 0.3`.
    fn kanamori_atom() -> Lattice {
        let c = Coupling::constant;
        Lattice::new(
            vec![1],
            vec![vec![1.0]],
            vec![vec![0.0]],
            2,
            vec![c(0.0); 2],
            Vec::new(),
            vec![c(2.0); 2],
            Vec::new(),
            c(0.0),
        )
        .unwrap()
        .with_kanamori(vec![c(0.3); 2], vec![c(1.2); 2])
        .unwrap()
    }

    /// V30 (`docs/theory/kpoint-kanamori.md`, section 13): the folded
    /// ladder solves the types whose first member carries the spin up,
    /// six for the two orbitals of a cell against twelve, five on the
    /// ring with a bond against ten; a lattice with a Zeeman field and
    /// the particle-particle channel are not folded. The mirror sends
    /// every type of spin down to its flip, the two spins exchanged; the
    /// rung on the unfolded types is the density part of each type; the
    /// self-energy of spin down closes on the groups of spin up with the
    /// spins of the lines flipped.
    #[test]
    fn the_folded_ladder_solves_the_types_of_spin_up() {
        let atom = kanamori_atom();
        let unfolded = PairLadder::new(&atom, 1, 0.05, Channel::Hole, "test");
        let folded = PairLadder::folded(&atom, 1, 0.05, Channel::Hole, "test");
        assert_eq!((unfolded.block_size(), folded.block_size()), (12, 6));
        assert!(unfolded.folded.is_none());
        let table = folded.folded.as_ref().expect("the ladder is folded");
        assert_eq!(table.full.len(), 12);
        // the solve: the types of spin up alone, in the order of the table
        assert!(folded.types.types.iter().all(|ty| ty.s == 0));
        // the mirror: the type itself for spin up, its flip for spin down
        for (i, ty) in table.full.types.iter().enumerate() {
            let kept = &folded.types.types[table.mirror[i]];
            assert_eq!(kept.s, 0, "{i}");
            assert_eq!(kept.d, ty.d, "{i}");
            assert_eq!(
                (kept.a, kept.b, kept.t),
                (ty.a, ty.b, if ty.s == 0 { ty.t } else { SPIN - 1 - ty.t }),
                "{i}"
            );
        }
        // the rung on the unfolded types: the density part of each type
        let rung = &table.rung[0];
        for (i, ty) in table.full.types.iter().enumerate() {
            let want = if ty.a == ty.b {
                2.0
            } else if ty.s == ty.t {
                1.2 - 0.3
            } else {
                1.2
            };
            assert!(
                (rung.get(i, i).re - want).abs() < 1e-14,
                "{i}: {}",
                rung.get(i, i)
            );
            for j in 0..table.full.len() {
                assert!(j == i || rung.get(i, j).abs() < 1e-14, "({i}, {j})");
            }
        }
        // the closing of spin down: the groups of spin up, the lines of
        // the flipped spins
        assert_eq!(folded.closings[1].len(), folded.closings[0].len());
        for (down, up) in folded.closings[1].iter().zip(&folded.closings[0]) {
            assert_eq!(
                (down.spin_a, down.spin_b),
                (SPIN - 1 - up.spin_a, SPIN - 1 - up.spin_b)
            );
            assert_eq!(down.pairs, up.pairs);
            assert_eq!(down.q, up.q);
            assert_eq!(down.e, up.e);
        }
        // the unfolded ladder closes both spins on their own types
        assert!(!unfolded.closings[0].is_empty() && !unfolded.closings[1].is_empty());
        // the ring with a bond: five types against ten
        let bonded = ring(4, -1.0, Coupling::constant(1.0), Coupling::constant(0.5));
        let (a, b) = (
            PairLadder::new(&bonded, 1, 0.05, Channel::Hole, "test"),
            PairLadder::folded(&bonded, 1, 0.05, Channel::Hole, "test"),
        );
        assert_eq!((a.block_size(), b.block_size()), (10, 5));
        assert_eq!(n_types_of_run(&bonded, Channel::Hole), 5);
        assert_eq!(n_types(&bonded, Channel::Hole), 10);
        // a Zeeman field and the particle-particle channel: not folded
        let field = atom
            .clone()
            .with_zeeman(vec![Coupling::constant(0.2); 2])
            .unwrap();
        let in_field = PairLadder::folded(&field, 1, 0.05, Channel::Hole, "test");
        assert_eq!(in_field.block_size(), 12);
        assert!(in_field.folded.is_none());
        assert_eq!(n_types_of_run(&field, Channel::Hole), 12);
        let pair = PairLadder::folded(&atom, 1, 0.05, Channel::Pair, "test");
        assert_eq!(pair.block_size(), 6);
        assert!(pair.folded.is_none());
        assert_eq!(n_types_of_run(&atom, Channel::Pair), 6);
    }
}
