//
// Project : QuYuan (曲院)
// File    : src/sigma/pairs.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the pair basis of the T-matrix channels
//

//!
//! The pair basis of the T-matrix channels under a general two-body vertex
//! (`docs/theory/vertex.md`, section 5): the pairs that carry a bond, the
//! rung matrices per time step and the contraction lists of the bubbles
//! and the self-energies of the two channels,
//!
//! ```math
//! \Phi^{p p}_{[a b], [c d]}(1, 2) = -i \big[ G_{a c}(1, 2)\, G_{b d}(1, 2) - G_{a d}(1, 2)\, G_{b c}(1, 2) \big],
//! \qquad
//! \Sigma_{p q}(1, 2) = i \sum_{b, h} s_{p b}\, s_{q h}\, W_{[p b], [q h]}(1, 2)\, G_{h b}(2, 1),
//! ```
//!
//! ```math
//! \Phi^{p h}_{(p r), (q s)}(1, 2) = -i\, G_{p q}(1, 2)\, G_{s r}(2, 1),
//! \qquad
//! \Sigma_{p q}(1, 2) = i \sum_{r, s} W_{(p r), (q s)}(1, 2)\, G_{r s}(1, 2).
//! ```
//!
//! *Remarks* : *Elements*
//!
//! The lists cross the block sizes: the output element of a bubble is an
//! element of the `m x m` block of the pair basis and the lines are read
//! from the `d x d` block of `G`, through the pairwise kernels of
//! `crate::kernels`: the particle-particle bubble as two `bubble2`
//! contractions with the weights `-1` and `+1`, the particle-hole bubble
//! as a `bubble1` contraction with the weight `-1`; the particle-particle
//! self-energy as two `bubble1` contractions with the weights `+1` and
//! `-1`, the particle-hole self-energy as a `bubble2` contraction with
//! the weight `+1`.
//!
//! *Remarks* : *Rungs*
//!
//! The rung of the density-density vertex is diagonal, the entry `V_{a b}`
//! of the pair. The particle-particle rung of an antisymmetrized vertex is
//! the matrix element `v_{[a b], [c d]} = \bar v_{a b, c d}` of `H_int`
//! between the pair states `a < b` and `c < d`: the four antisymmetric
//! images of a tuple are one and the same operator, so the rung takes the
//! tuples in the order of their pairs only. The particle-hole rung is the
//! diagonal of the density part, `v_{(p r), (q s)} = W_{p r} delta_{p q} delta_{r s}`
//! with `W_{a b} = \bar v_{a b, a b}` (`docs/theory/kanamori.md`, section 6).
//!
//! *Remarks* : *Index*
//!
//! The spin-orbital `a = (i, sigma)` is at `2 i + sigma`, `i` the
//! site-orbital, as everywhere in the dense block of a cluster.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use crate::kernels::Pair;
use crate::model::{BareVertex, Cluster};
use crate::sigma::AuxBasis;

use crate::greens::SPIN;

use crate::kernels::{bubble1_step, bubble2_lines_step, clear_step};

/// The channel of a pair basis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Channel {
    /// The particle-particle pairs `c^dag_a c^dag_b |0>`, `a < b`.
    ParticleParticle,

    /// The particle-hole pairs `c^dag_p c_r`, `p != r`.
    ParticleHole,
}

/// The pairs of one channel, in the order they are built.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct PairBasis {
    /// The channel.
    channel: Channel,

    /// The pairs: `(a, b)` with `a < b`, or `(p, r)` with `p != r`.
    pairs: Vec<(usize, usize)>,
}

impl PairBasis {
    /// The pairs that carry a bond of the density-density vertex of
    /// `cluster`: the on-site pairs of every site-orbital and the pairs
    /// of every `V_ij` bond.
    pub fn bonded(cluster: &Cluster, channel: Channel) -> PairBasis {
        let mut pairs = Vec::new();
        let both = channel == Channel::ParticleHole;
        for i in 0..cluster.n_site_orbitals() {
            insert(&mut pairs, channel, (SPIN * i, SPIN * i + 1));
            if both {
                insert(&mut pairs, channel, (SPIN * i + 1, SPIN * i));
            }
        }
        for (i, j, _) in cluster.v_bonds() {
            for s in 0..SPIN {
                for t in 0..SPIN {
                    let (a, b) = (SPIN * i + s, SPIN * j + t);
                    insert(&mut pairs, channel, (a, b));
                    if both {
                        insert(&mut pairs, channel, (b, a));
                    }
                }
            }
        }
        PairBasis { channel, pairs }
    }

    /// The pairs the tuples of the bare vertex connect: every pair a tuple
    /// creates or annihilates in the particle-particle channel, every pair
    /// with a diagonal density element `\bar v_{p r, p r}` in the
    /// particle-hole channel.
    pub fn connected(bare: &BareVertex, channel: Channel) -> PairBasis {
        let mut pairs = Vec::new();
        for t in bare.tuples() {
            match channel {
                Channel::ParticleParticle => {
                    insert(&mut pairs, channel, (t.a, t.b));
                    insert(&mut pairs, channel, (t.c, t.d));
                }
                Channel::ParticleHole => {
                    if t.a == t.c && t.b == t.d {
                        insert(&mut pairs, channel, (t.a, t.b));
                    }
                }
            }
        }
        PairBasis { channel, pairs }
    }

    /// The particle-hole pairs of the full antisymmetrized kernel
    /// `v_{(p r), (q s)} = \bar v_{p s, q r}`: the pairs `(a, d)` and
    /// `(c, b)` of every tuple of the bare vertex, images included, the
    /// diagonal pairs `(a, a)` of the exchange part included
    /// (`docs/theory/kanamori-third-order.md`).
    pub fn scattered(bare: &BareVertex) -> PairBasis {
        let mut pairs = Vec::new();
        for t in bare.tuples() {
            insert(&mut pairs, Channel::ParticleHole, (t.a, t.d));
            insert(&mut pairs, Channel::ParticleHole, (t.c, t.b));
        }
        PairBasis {
            channel: Channel::ParticleHole,
            pairs,
        }
    }

    /// The channel.
    pub fn channel(&self) -> Channel {
        self.channel
    }

    /// The pairs.
    pub fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }

    /// The number of pairs, the block size of the channel.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// The position of the pair `(x, y)` and the sign of its ordering:
    /// the unordered pair with `+1` for `x < y` and `-1` for `x > y` in
    /// the particle-particle channel (`None` for `x == y`), the ordered
    /// pair with `+1` in the particle-hole channel.
    pub fn position(&self, x: usize, y: usize) -> Option<(usize, f64)> {
        match self.channel {
            Channel::ParticleParticle => {
                if x == y {
                    return None;
                }
                let (lo, hi) = if x < y { (x, y) } else { (y, x) };
                self.pairs
                    .iter()
                    .position(|&p| p == (lo, hi))
                    .map(|k| (k, if x < y { 1.0 } else { -1.0 }))
            }
            Channel::ParticleHole => self
                .pairs
                .iter()
                .position(|&p| p == (x, y))
                .map(|k| (k, 1.0)),
        }
    }
}

/// The contraction lists of a pair basis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct PairLists {
    /// The bubble: the direct product `G_{a c} G_{b d}` of the
    /// particle-particle channel, or the particle-hole bubble, with the
    /// weight `-1`.
    pub bubble: Vec<Pair>,

    /// The exchange product `G_{a d} G_{b c}` of the particle-particle
    /// bubble, with the weight `+1`; empty in the particle-hole channel.
    pub exchange: Vec<Pair>,

    /// The self-energy contractions with the weight `+1`.
    pub plus: Vec<Pair>,

    /// The self-energy contractions with the weight `-1`, the pairs of odd
    /// parity of the particle-particle channel; empty in the
    /// particle-hole channel.
    pub minus: Vec<Pair>,

    /// The pairs of the basis in their order, `(a, b)` of spin-orbitals:
    /// the labels of the indices of a block of the basis.
    pub pairs: Vec<(usize, usize)>,
}

impl PairLists {
    /// The lists of the basis of `d` spin-orbitals: the bubble on every
    /// pair of pairs and the self-energy on every contraction of the
    /// `d` spin-orbitals.
    pub fn new(basis: &PairBasis, d: usize) -> PairLists {
        let (mut bubble, mut exchange, mut plus, mut minus) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        match basis.channel() {
            Channel::ParticleParticle => {
                for (i, &(a, b)) in basis.pairs().iter().enumerate() {
                    for (j, &(c, e)) in basis.pairs().iter().enumerate() {
                        bubble.push(Pair {
                            c1: i,
                            c2: j,
                            a1: a,
                            a2: c,
                            b1: b,
                            b2: e,
                        });
                        exchange.push(Pair {
                            c1: i,
                            c2: j,
                            a1: a,
                            a2: e,
                            b1: b,
                            b2: c,
                        });
                    }
                }
                for p in 0..d {
                    for b in 0..d {
                        for q in 0..d {
                            for h in 0..d {
                                let (Some((ipb, spb)), Some((iqh, sqh))) =
                                    (basis.position(p, b), basis.position(q, h))
                                else {
                                    continue;
                                };
                                let pair = Pair {
                                    c1: p,
                                    c2: q,
                                    a1: ipb,
                                    a2: iqh,
                                    b1: b,
                                    b2: h,
                                };
                                if spb * sqh > 0.0 {
                                    plus.push(pair);
                                } else {
                                    minus.push(pair);
                                }
                            }
                        }
                    }
                }
            }
            Channel::ParticleHole => {
                for (i, &(p, r)) in basis.pairs().iter().enumerate() {
                    for (j, &(q, s)) in basis.pairs().iter().enumerate() {
                        bubble.push(Pair {
                            c1: i,
                            c2: j,
                            a1: p,
                            a2: q,
                            b1: r,
                            b2: s,
                        });
                        plus.push(Pair {
                            c1: p,
                            c2: q,
                            a1: i,
                            a2: j,
                            b1: r,
                            b2: s,
                        });
                    }
                }
            }
        }
        PairLists {
            bubble,
            exchange,
            plus,
            minus,
            pairs: basis.pairs().to_vec(),
        }
    }

    /// The basis of the indices of a block of the lists: the labels of
    /// the pairs (V6e of the v4 plan).
    pub fn aux_basis(&self) -> AuxBasis {
        AuxBasis::Pairs(
            self.pairs
                .iter()
                .map(|&(a, b)| format!("({a},{b})"))
                .collect(),
        )
    }
}

/// Inserts a pair into the list, in the order of the channel, once.
fn insert(pairs: &mut Vec<(usize, usize)>, channel: Channel, (x, y): (usize, usize)) {
    let pair = match channel {
        Channel::ParticleParticle => {
            if x == y {
                return;
            }
            (x.min(y), x.max(y))
        }
        Channel::ParticleHole => (x, y),
    };
    if !pairs.contains(&pair) {
        pairs.push(pair);
    }
}

/// The diagonal rung of the pairs from the vertex matrices `blocks` (the
/// steps `0..=nt`, then the Matsubara slot): the entry `V_{a b}` of every
/// pair.
pub fn rung_diagonal(blocks: &[DenseMat], basis: &PairBasis) -> Vec<DenseMat> {
    blocks
        .iter()
        .map(|vb| {
            let mut r = DenseMat::zeros(basis.len());
            for (k, &(a, b)) in basis.pairs().iter().enumerate() {
                r.set(k, k, vb.get(a, b));
            }
            r
        })
        .collect()
}

/// The density matrix of the bare vertex per step (the steps `0..=nt`,
/// then the Matsubara slot), `W_{a b} = \bar v_{a b, a b}`: the density
/// part of the Kanamori vertex (`docs/theory/kanamori.md`, section 6),
/// zero on the diagonal.
pub fn density_vertex(bare: &BareVertex) -> Vec<DenseMat> {
    let mut blocks = vec![DenseMat::zeros(bare.size()); bare.values().len()];
    for (k, t) in bare.tuples().iter().enumerate() {
        // the density tuples carry their own indices: c = a and d = b
        if t.a != t.c || t.b != t.d {
            continue;
        }
        for (b, values) in blocks.iter_mut().zip(bare.values()) {
            b.set(t.a, t.b, b.get(t.a, t.b) + Complex::new(values[k], 0.0));
        }
    }
    blocks
}

/// The particle-particle rung of the bare vertex per step,
/// `v_{[a b], [c d]} = \bar v_{a b, c d}`: a symmetric matrix over the
/// pairs of the basis, from the tuples in the order of their pairs
/// (`a < b` and `c < d`), the antisymmetric images being the same
/// operator.
pub fn rung_pp(bare: &BareVertex, basis: &PairBasis) -> Vec<DenseMat> {
    let mut blocks = vec![DenseMat::zeros(basis.len()); bare.values().len()];
    for (k, t) in bare.tuples().iter().enumerate() {
        if t.a > t.b || t.c > t.d {
            continue;
        }
        let (Some((i, _)), Some((j, _))) = (basis.position(t.a, t.b), basis.position(t.c, t.d))
        else {
            continue;
        };
        for (b, values) in blocks.iter_mut().zip(bare.values()) {
            b.set(i, j, b.get(i, j) + Complex::new(values[k], 0.0));
        }
    }
    blocks
}

/// The particle-hole rung of the bare vertex per step: the diagonal of the
/// density part, `v_{(p r), (q s)} = W_{p r} delta_{p q} delta_{r s}`.
pub fn rung_ph(bare: &BareVertex, basis: &PairBasis) -> Vec<DenseMat> {
    rung_diagonal(&density_vertex(bare), basis)
}

/// The full particle-hole rung of the bare vertex per step,
/// `v_{(p r), (q s)} = \bar v_{p s, q r}` from every tuple and its images:
/// the antisymmetrized kernel of the particle-hole ladder
/// (`docs/theory/kanamori-third-order.md`), the diagonal density rung of
/// a density-density vertex on the pairs `p != r`.
pub fn rung_ph_full(bare: &BareVertex, basis: &PairBasis) -> Vec<DenseMat> {
    let mut blocks = vec![DenseMat::zeros(basis.len()); bare.values().len()];
    for (k, t) in bare.tuples().iter().enumerate() {
        let (Some((i, _)), Some((j, _))) = (basis.position(t.a, t.d), basis.position(t.c, t.b))
        else {
            continue;
        };
        for (b, values) in blocks.iter_mut().zip(bare.values()) {
            b.set(i, j, b.get(i, j) + Complex::new(values[k], 0.0));
        }
    }
    blocks
}

/// The bubble of the channel on the step, `Phi` of `docs/theory/vertex.md`,
/// section 5, from `g` into the cleared step of `phi`.
pub fn bubble(
    tstp: i64,
    channel: Channel,
    lists: &PairLists,
    g: &ContourGreen,
    phi: &mut ContourGreen,
) {
    clear_step(tstp, phi);
    let (plus, minus) = (Complex::ONE, Complex::new(-1.0, 0.0));
    match channel {
        Channel::ParticleParticle => {
            bubble2_lines_step(tstp, phi, g, g, g, g, &lists.bubble, minus);
            bubble2_lines_step(tstp, phi, g, g, g, g, &lists.exchange, plus);
        }
        Channel::ParticleHole => {
            bubble1_step(tstp, phi, g, g, g, g, &lists.bubble, minus);
        }
    }
}

/// The self-energy of the channel on the step from the screened `w`,
/// `Sigma` of `docs/theory/vertex.md`, section 5, into the cleared step.
pub fn self_energy(
    tstp: i64,
    channel: Channel,
    lists: &PairLists,
    g: &ContourGreen,
    w: &ContourGreen,
    sigma: &mut ContourGreen,
) {
    clear_step(tstp, sigma);
    let (plus, minus) = (Complex::ONE, Complex::new(-1.0, 0.0));
    match channel {
        Channel::ParticleParticle => {
            bubble1_step(tstp, sigma, w, w, g, g, &lists.plus, plus);
            bubble1_step(tstp, sigma, w, w, g, g, &lists.minus, minus);
        }
        Channel::ParticleHole => {
            bubble2_lines_step(tstp, sigma, w, w, g, g, &lists.plus, plus);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::{Coupling, Vertex};

    /// One site with two orbitals, `U = 2`, `U' = 1.2` and the Kanamori
    /// `J = j`, `mu = 1.5`, no hopping.
    fn atom(j: f64) -> Cluster {
        Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(2.0); 2],
            vec![],
            Coupling::constant(1.5),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(j); 2],
            vec![Coupling::constant(1.2); 2],
        )
        .unwrap()
    }

    /// The density-density image of the atom at `J = 0`: the bond between
    /// the two orbitals carries `U'`.
    fn bonded_atom() -> Cluster {
        Cluster::new(
            1,
            2,
            vec![Coupling::constant(0.0); 2],
            vec![],
            vec![Coupling::constant(2.0); 2],
            vec![(0, 1, Coupling::constant(1.2))],
            Coupling::constant(1.5),
        )
        .unwrap()
    }

    /// A dimer with hopping `t = 1`, the on-site `U = 1.3` and the bond
    /// `V = 0.4`.
    fn dimer() -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(1.3); 2],
            vec![(0, 1, Coupling::constant(0.4))],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// The spin-orbitals of the atom: `0 = (0 up)`, `1 = (0 down)`,
    /// `2 = (1 up)`, `3 = (1 down)`.
    #[test]
    fn bonded_pairs_and_their_rungs() {
        let cluster = dimer();
        let vertex = Vertex::new(&cluster, 3, 0.25);
        for (channel, count) in [(Channel::ParticleParticle, 6), (Channel::ParticleHole, 12)] {
            let basis = PairBasis::bonded(&cluster, channel);
            assert_eq!(basis.len(), count);
            let rung = rung_diagonal(vertex.blocks(), &basis);
            assert_eq!(rung.len(), vertex.blocks().len());
            for (r, vb) in rung.iter().zip(vertex.blocks()) {
                for (k, &(a, b)) in basis.pairs().iter().enumerate() {
                    assert_eq!(r.get(k, k), vb.get(a, b), "{channel:?} pair {a} {b}");
                }
                for i in 0..basis.len() {
                    for l in 0..basis.len() {
                        if i != l {
                            assert_eq!(r.get(i, l), Complex::ZERO);
                        }
                    }
                }
            }
        }
        // the on-site pairs come first, then the pairs of the bond
        let pp = PairBasis::bonded(&cluster, Channel::ParticleParticle);
        assert_eq!(
            pp.pairs(),
            &[(0, 1), (2, 3), (0, 2), (0, 3), (1, 2), (1, 3)]
        );
        let ph = PairBasis::bonded(&cluster, Channel::ParticleHole);
        assert_eq!(
            ph.pairs(),
            &[
                (0, 1),
                (1, 0),
                (2, 3),
                (3, 2),
                (0, 2),
                (2, 0),
                (0, 3),
                (3, 0),
                (1, 2),
                (2, 1),
                (1, 3),
                (3, 1)
            ]
        );
        // the position and the parity of a pair
        assert_eq!(pp.position(1, 0), Some((0, -1.0)));
        assert_eq!(pp.position(0, 1), Some((0, 1.0)));
        assert_eq!(pp.position(1, 1), None);
        assert_eq!(ph.position(1, 0), Some((1, 1.0)));
        // the contraction lists: every pair of pairs in the bubble, every
        // contraction of the four spin-orbitals in the self-energy
        let lists = PairLists::new(&pp, 4);
        assert_eq!(lists.bubble.len(), 36);
        assert_eq!(lists.exchange.len(), 36);
        assert_eq!(lists.plus.len() + lists.minus.len(), 144);
        assert!(lists.plus.contains(&Pair {
            c1: 0,
            c2: 2,
            a1: 0,
            a2: 1,
            b1: 1,
            b2: 3
        }));
        let lists = PairLists::new(&ph, 4);
        assert_eq!(lists.bubble.len(), 144);
        assert_eq!(lists.plus.len(), 144);
        assert!(lists.exchange.is_empty() && lists.minus.is_empty());
    }

    /// Whether a complex number is the real `x`, up to the rounding of
    /// the weighted sums of the couplings.
    fn close(z: Complex, x: f64) -> bool {
        (z - Complex::new(x, 0.0)).abs() < 1e-14
    }

    /// The largest absolute difference of two lists of matrices.
    fn difference(a: &[DenseMat], b: &[DenseMat]) -> f64 {
        a.iter()
            .zip(b)
            .flat_map(|(x, y)| x.raw().iter().zip(y.raw()))
            .map(|(p, q)| (*p - *q).abs())
            .fold(0.0, f64::max)
    }

    /// The rungs of the Kanamori vertex: the density matrix in both spin
    /// directions, the particle-particle rung symmetric with the spin
    /// flip `-J` and the pair hopping `J`, the particle-hole rung the
    /// diagonal of the density part, and the rungs diagonal at `J = 0`.
    #[test]
    fn kanamori_rungs_follow_the_vertex() {
        let (u, up, j) = (2.0, 1.2, 0.3);
        let bare = BareVertex::new(&atom(j), 2, 0.25);
        let density = density_vertex(&bare);
        assert_eq!(density.len(), 4);
        for w in &density {
            for (a, b, x) in [
                (0, 1, u),
                (1, 0, u),
                (2, 3, u),
                (3, 2, u),
                (0, 2, up - j),
                (2, 0, up - j),
                (1, 3, up - j),
                (3, 1, up - j),
                (0, 3, up),
                (3, 0, up),
                (1, 2, up),
                (2, 1, up),
            ] {
                assert!(close(w.get(a, b), x), "W({a},{b}): {} vs {x}", w.get(a, b));
            }
            for a in 0..4 {
                assert_eq!(w.get(a, a), Complex::ZERO);
            }
        }
        let pp = PairBasis::connected(&bare, Channel::ParticleParticle);
        assert_eq!(
            pp.pairs(),
            &[(0, 1), (2, 3), (0, 2), (0, 3), (1, 3), (1, 2)]
        );
        let rung = rung_pp(&bare, &pp);
        assert_eq!(rung.len(), 4);
        let index = |x: usize, y: usize| pp.position(x, y).unwrap().0;
        let off_diagonal = [
            (index(0, 3), index(1, 2)),
            (index(1, 2), index(0, 3)),
            (index(0, 1), index(2, 3)),
            (index(2, 3), index(0, 1)),
        ];
        for (r, w) in rung.iter().zip(&density) {
            for i in 0..6 {
                for l in 0..6 {
                    assert_eq!(r.get(i, l), r.get(l, i), "({i},{l}) not symmetric");
                }
            }
            for (k, &(a, b)) in pp.pairs().iter().enumerate() {
                assert!(
                    close(r.get(k, k) - w.get(a, b), 0.0),
                    "the density part ({a},{b})"
                );
            }
            assert!(close(r.get(off_diagonal[0].0, off_diagonal[0].1), -j));
            assert!(close(r.get(off_diagonal[2].0, off_diagonal[2].1), j));
            for i in 0..6 {
                for l in 0..6 {
                    if i != l && !off_diagonal.contains(&(i, l)) {
                        assert_eq!(r.get(i, l), Complex::ZERO, "({i},{l})");
                    }
                }
            }
        }
        // the particle-hole rung is the diagonal of the density part
        let ph = PairBasis::connected(&bare, Channel::ParticleHole);
        assert_eq!(ph.len(), 12);
        assert_eq!(ph.pairs()[..4], [(0, 1), (1, 0), (2, 3), (3, 2)]);
        for (r, w) in rung_ph(&bare, &ph).iter().zip(&density) {
            for (k, &(a, b)) in ph.pairs().iter().enumerate() {
                assert!(close(r.get(k, k) - w.get(a, b), 0.0), "({a},{b})");
            }
        }
        // J = 0: both rungs are the diagonal density rung, the one of the
        // density-density vertex with U' as the bond
        let bare = BareVertex::new(&atom(0.0), 2, 0.25);
        let vertex = Vertex::new(&bonded_atom(), 2, 0.25);
        let d = difference(&rung_pp(&bare, &pp), &rung_diagonal(vertex.blocks(), &pp));
        assert!(d < 1e-14, "the particle-particle rung at J = 0: {d:.3e}");
        let d = difference(&rung_ph(&bare, &ph), &rung_diagonal(vertex.blocks(), &ph));
        assert!(d < 1e-14, "the particle-hole rung at J = 0: {d:.3e}");
    }

    /// The element of the full rung at the pair `(p, r)` and the pair
    /// `(q, s)` of the scattered basis.
    fn full_at(
        r: &DenseMat,
        basis: &PairBasis,
        (p, rr): (usize, usize),
        (q, s): (usize, usize),
    ) -> Complex {
        let (Some((i, _)), Some((l, _))) = (basis.position(p, rr), basis.position(q, s)) else {
            panic!("the pair ({p},{rr}) or ({q},{s}) is missing");
        };
        r.get(i, l)
    }

    /// The full particle-hole rung `v_{(p r), (q s)} = \bar v_{p s, q r}`
    /// over every pair a tuple scatters, the diagonal pairs included: the
    /// density part is diagonal on the pairs `p != r`, the spin flip and
    /// the pair hopping connect the particle-hole pairs, the diagonal
    /// pairs carry the exchange elements `- W_{p q}`, and on a cluster of
    /// single-orbital sites the block of the pairs `p != r` is the
    /// density rung.
    #[test]
    fn full_rung_follows_the_vertex() {
        let j = 0.3;
        let bare = BareVertex::new(&atom(j), 2, 0.25);
        let density = density_vertex(&bare);
        let basis = PairBasis::scattered(&bare);
        // the twelve particle-hole pairs and the four diagonal ones
        assert_eq!(basis.len(), 16);
        for a in 0..4 {
            assert!(
                basis.position(a, a).is_some(),
                "the diagonal pair ({a},{a})"
            );
        }
        let rung = rung_ph_full(&bare, &basis);
        assert_eq!(rung.len(), 4);
        let first = rung[0].clone();
        for (r, values) in rung.iter().zip(bare.values()) {
            for i in 0..16 {
                for l in 0..16 {
                    assert_eq!(r.get(i, l), r.get(l, i), "({i},{l}) not symmetric");
                }
            }
            // every element is the vertex `\bar v_{p s, q r}`
            for &(p, rr) in basis.pairs() {
                for &(q, s) in basis.pairs() {
                    let x = bare
                        .tuples()
                        .iter()
                        .zip(values)
                        .filter(|(t, _)| t.a == p && t.b == s && t.c == q && t.d == rr)
                        .map(|(_, x)| *x)
                        .sum::<f64>();
                    let got = full_at(r, &basis, (p, rr), (q, s));
                    assert!(
                        (got - Complex::new(x, 0.0)).abs() < 1e-14,
                        "({p},{rr})-({q},{s}): {got} vs {x}"
                    );
                }
            }
        }
        // the spin flip and the pair hopping between the particle-hole pairs
        assert!(close(full_at(&first, &basis, (0, 2), (1, 3)), -j));
        assert!(close(full_at(&first, &basis, (0, 3), (2, 1)), j));
        // the density part is diagonal on the pairs `p != r`
        for &(a, b) in &[(0, 1), (2, 0), (3, 1)] {
            assert!(
                close(
                    full_at(&first, &basis, (a, b), (a, b)) - density[0].get(a, b),
                    0.0
                ),
                "the density part ({a},{b})"
            );
        }
        // the diagonal pairs carry the exchange elements `- W_{p q}`
        for (p, q) in [(0, 1), (2, 0), (1, 3), (2, 3)] {
            assert!(
                close(
                    full_at(&first, &basis, (p, p), (q, q)) + density[0].get(p, q),
                    0.0
                ),
                "the exchange element ({p},{p})-({q},{q})"
            );
        }

        // a cluster of single-orbital sites: the block of the pairs
        // `p != r` is the density rung, the diagonal pairs carry `- U`
        let cluster = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(1.3); 2],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(0.0); 2],
            vec![Coupling::constant(0.0); 2],
        )
        .unwrap();
        let bare = BareVertex::new(&cluster, 2, 0.25);
        let full = PairBasis::scattered(&bare);
        let ph = PairBasis::connected(&bare, Channel::ParticleHole);
        assert_eq!(full.len(), 8);
        assert_eq!(ph.len(), 4);
        for (x, y) in rung_ph_full(&bare, &full).iter().zip(rung_ph(&bare, &ph)) {
            for (i, &(a, b)) in ph.pairs().iter().enumerate() {
                for (l, &(c, d)) in ph.pairs().iter().enumerate() {
                    assert_eq!(
                        full_at(x, &full, (a, b), (c, d)),
                        y.get(i, l),
                        "({a},{b})-({c},{d})"
                    );
                }
            }
            assert!(close(full_at(x, &full, (0, 0), (1, 1)), -1.3));
            assert!(close(full_at(x, &full, (3, 3), (2, 2)), -1.3));
        }
    }
}
