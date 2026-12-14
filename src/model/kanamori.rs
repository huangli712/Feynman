//
// Project : QuYuan (曲院)
// File    : src/model/kanamori.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the antisymmetrized bare vertex of the Kanamori interaction
//

//!
//! The antisymmetrized bare vertex of a cluster
//! (`docs/theory/kanamori.md`, section 2): the interaction
//!
//! ```math
//! H_int = \frac{1}{4} \sum_{a b c d} \bar v_{a b, c d}\,
//!     c^dag_a c^dag_b c_d c_c
//! ```
//!
//! as the list of its non-zero tuples `(a, b, c, d)`: the on-site `U`, the
//! Kanamori `U'` and `J` between two orbitals of a site and the `V_ij`
//! bonds, every tuple with its three antisymmetric images. The vertex is
//! recorded per time step, the Matsubara slot carrying the values of the
//! initial state, and provides the Hartree-Fock block of section 3 of the
//! theory document.
//!
//! *Remarks* : *Couplings of a pair*
//!
//! A pair of orbitals of a site takes the averages of the `U'` and `J` of
//! the two orbitals: a tuple carries links to its couplings with weights,
//! and its value at a step is the weighted sum. A listed pair of the
//! cluster (`Cluster::with_kanamori_pairs`) takes its own couplings
//! instead, constant in time.
//!
//! *Remarks* : *Index*
//!
//! The spin-orbital `a = (m, sigma)` sits at `2 m + sigma`, `m` the
//! site-orbital, as everywhere in the dense block of a cluster.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use crate::model::Cluster;
use crate::model::cluster::ClusterError;
use crate::model::lattice::Lattice;

use crate::greens::SPIN;

use crate::model::index;

/// One non-zero tuple of the antisymmetrized vertex: the indices of
/// `c^dag_a c^dag_b c_d c_c`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tuple {
    /// The first creation.
    pub a: usize,

    /// The second creation.
    pub b: usize,

    /// The annihilation at the right, `c_c`.
    pub c: usize,

    /// The annihilation next to the creations, `c_d`.
    pub d: usize,
}

/// A coupling a tuple multiplies: the entry `i` of the lists `u`, `up`,
/// `j` and `jp` of the cluster, or the bond `k` of `v`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Link {
    /// The on-site `U_i`.
    U(usize),

    /// The Kanamori `U'_i`.
    Up(usize),

    /// The Kanamori `J_i`.
    J(usize),

    /// The Kanamori pair-hopping `J'_i`.
    Jp(usize),

    /// The `k`-th `V_ij` bond.
    V(usize),

    /// A fixed value: the weight is the value (the couplings of a listed
    /// pair of orbitals, which do not depend on time).
    Fixed,
}

/// The antisymmetrized bare vertex of a cluster: the tuples and, per
/// library step `0..=nt`, then the Matsubara slot, their values.
#[derive(Clone, Debug, PartialEq)]
pub struct BareVertex {
    /// The tuples, in the order the vertex is built.
    tuples: Vec<Tuple>,

    /// For every tuple, the couplings it multiplies with their weights.
    links: Vec<Vec<(Link, f64)>>,

    /// `values[step][k]`: the value of the tuple `k`, the last step the
    /// initial values.
    values: Vec<Vec<f64>>,

    /// The size `d` of the dense block.
    size: usize,
}

impl BareVertex {
    /// The vertex of `cluster` on a grid with `nt` real-time steps of
    /// `hstep`; the Matsubara slot takes the couplings of the initial
    /// state, every drive at its initial value.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> BareVertex {
        assert!(nt >= 1, "BareVertex: at least one real-time step, got {nt}");
        let (tuples, links) = build(cluster);
        let mut values = Vec::with_capacity(nt as usize + 2);
        for tstp in 0..=nt {
            let t = tstp as f64 * hstep;
            values.push(
                links
                    .iter()
                    .map(|l| value(l, &|link| coupling(cluster, link, t)))
                    .collect(),
            );
        }
        values.push(
            links
                .iter()
                .map(|l| value(l, &|link| coupling_initial(cluster, link)))
                .collect(),
        );
        BareVertex {
            tuples,
            links,
            values,
            size: cluster.n_spin_orbitals(),
        }
    }

    /// The tuples, in the order the vertex is built.
    pub fn tuples(&self) -> &[Tuple] {
        &self.tuples
    }

    /// The size `d` of the dense block.
    pub fn size(&self) -> usize {
        self.size
    }

    /// The values of the tuples at the library step `tstp` (`MATSUBARA`
    /// for the initial values); an index out of range panics (library
    /// API).
    pub fn at(&self, tstp: i64) -> &[f64] {
        &self.values[index(tstp, self.values.len())]
    }

    /// The values at the steps `0..=nt`, then the initial values, the
    /// order the kernels read.
    pub fn values(&self) -> &[Vec<f64>] {
        &self.values
    }

    /// The vertex element `v_{a b, c d}(tstp)`, the sum of the tuples
    /// with these indices.
    pub fn v(&self, tstp: i64, a: usize, b: usize, c: usize, d: usize) -> f64 {
        self.at(tstp)
            .iter()
            .zip(self.tuples.iter())
            .filter(|(_, t)| t.a == a && t.b == b && t.c == c && t.d == d)
            .map(|(x, _)| *x)
            .sum()
    }

    /// The Hartree-Fock block of the vertex at the step `tstp` and the
    /// density matrix `rho_ab = < c^dag_b c_a >`, eq. (3) of
    /// `docs/theory/kanamori.md`: `sum_{r s} v_{p r, q s} rho_{s r}`,
    /// built from the hermitian part of `rho` as the density-density
    /// `hartree_fock` does (the start-up iterates are not exactly
    /// hermitian, and the block handed to the solvers must be).
    pub fn hartree_fock(&self, tstp: i64, rho: &DenseMat) -> DenseMat {
        let d = self.size;
        assert_eq!(
            (rho.nrows(), rho.ncols()),
            (d, d),
            "BareVertex::hartree_fock: rho must be {d} x {d}, got {} x {}",
            rho.nrows(),
            rho.ncols()
        );
        let hermitian = |a: usize, b: usize| (rho.get(a, b) + rho.get(b, a).conj()) * 0.5;
        let values = self.at(tstp);
        let mut out = DenseMat::zeros(d);
        for (t, &x) in self.tuples.iter().zip(values) {
            if x != 0.0 {
                out.set(
                    t.a,
                    t.c,
                    out.get(t.a, t.c) + Complex::new(x, 0.0) * hermitian(t.d, t.b),
                );
            }
        }
        out
    }
}

/// The vertex of one cell of `lattice` on a grid with `nt` real-time
/// steps of `hstep`: the bare vertex of the cluster of the cell
/// (`Lattice::cell`), the same at every k point in the cell-periodic
/// gauge (`docs/theory/kpoint-kanamori.md`, section 1).
pub fn lattice_vertex(lattice: &Lattice, nt: i64, hstep: f64) -> Result<BareVertex, ClusterError> {
    Ok(BareVertex::new(&lattice.cell()?, nt, hstep))
}

/// The tuples of the vertex of `cluster` and the couplings they multiply:
/// the tuple and its three antisymmetric images `(b, a, c, d)`,
/// `(a, b, d, c)` with the opposite sign and `(b, a, d, c)` with the same.
fn build(cluster: &Cluster) -> (Vec<Tuple>, Vec<Vec<(Link, f64)>>) {
    let n_orb = cluster.n_orb();
    let n = cluster.n_site_orbitals();
    let mut tuples = Vec::new();
    let mut links = Vec::new();
    let mut add = |a: usize, b: usize, c: usize, d: usize, l: Vec<(Link, f64)>| {
        for (t, sign) in [
            (Tuple { a, b, c, d }, 1.0),
            (Tuple { a: b, b: a, c, d }, -1.0),
            (Tuple { a, b, c: d, d: c }, -1.0),
            (
                Tuple {
                    a: b,
                    b: a,
                    c: d,
                    d: c,
                },
                1.0,
            ),
        ] {
            tuples.push(t);
            links.push(l.iter().map(|(k, w)| (*k, sign * w)).collect());
        }
    };
    // the on-site U between the two spins of a site-orbital
    for m in 0..n {
        add(2 * m, 2 * m + 1, 2 * m, 2 * m + 1, vec![(Link::U(m), 1.0)]);
    }
    // the Kanamori terms between two orbitals of a site
    for site in 0..cluster.n_sites() {
        for o in 0..n_orb {
            for o2 in o + 1..n_orb {
                let (m, m2) = (site * n_orb + o, site * n_orb + o2);
                // a listed pair takes its couplings, any other pair the
                // averages of the two orbitals
                let up = || match cluster.up_pair(m, m2) {
                    Some(x) => vec![(Link::Fixed, x)],
                    None => vec![(Link::Up(m), 0.5), (Link::Up(m2), 0.5)],
                };
                let j = |sign: f64| match cluster.j_pair(m, m2) {
                    Some(x) => vec![(Link::Fixed, sign * x)],
                    None => vec![(Link::J(m), 0.5 * sign), (Link::J(m2), 0.5 * sign)],
                };
                // the pair hopping takes `J'`: the listed value of the
                // pair, else the averages of the two orbitals
                let jp = |sign: f64| match cluster.jp_pair(m, m2) {
                    Some(x) => vec![(Link::Fixed, sign * x)],
                    None => vec![(Link::Jp(m), 0.5 * sign), (Link::Jp(m2), 0.5 * sign)],
                };
                for s in 0..SPIN {
                    // parallel spins: U' - J
                    let mut l = up();
                    l.extend(j(-1.0));
                    add(2 * m + s, 2 * m2 + s, 2 * m + s, 2 * m2 + s, l);
                    // antiparallel spins: U'
                    let s2 = SPIN - 1 - s;
                    add(2 * m + s, 2 * m2 + s2, 2 * m + s, 2 * m2 + s2, up());
                }
                // the spin flip -J (S^+_m S^-_{m'} + S^-_m S^+_{m'})
                add(2 * m, 2 * m2 + 1, 2 * m + 1, 2 * m2, j(-1.0));
                add(2 * m + 1, 2 * m2, 2 * m, 2 * m2 + 1, j(-1.0));
                // the pair hopping J' (P^dag_{m m'} + P_{m m'})
                add(2 * m, 2 * m + 1, 2 * m2, 2 * m2 + 1, jp(1.0));
                add(2 * m2, 2 * m2 + 1, 2 * m, 2 * m + 1, jp(1.0));
            }
        }
    }
    // the V_ij bonds between every spin pair of two site-orbitals
    for (k, (i, j, _)) in cluster.v_bonds().iter().enumerate() {
        for s in 0..SPIN {
            for s2 in 0..SPIN {
                add(
                    2 * i + s,
                    2 * j + s2,
                    2 * i + s,
                    2 * j + s2,
                    vec![(Link::V(k), 1.0)],
                );
            }
        }
    }
    (tuples, links)
}

/// The value of a tuple: the weighted sum of its couplings at `at`.
fn value(links: &[(Link, f64)], at: &impl Fn(Link) -> f64) -> f64 {
    links.iter().map(|(l, w)| w * at(*l)).sum()
}

/// The coupling of `link` of `cluster` at time `t`.
fn coupling(cluster: &Cluster, link: Link, t: f64) -> f64 {
    match link {
        Link::U(i) => cluster.u_at(i, t),
        Link::Up(i) => cluster.up_at(i, t),
        Link::J(i) => cluster.j_at(i, t),
        Link::Jp(i) => cluster.jp_at(i, t),
        Link::V(k) => cluster.v_bonds()[k].2.value(t),
        Link::Fixed => 1.0,
    }
}

/// The coupling of `link` of `cluster` in the initial state (`t <= 0`).
fn coupling_initial(cluster: &Cluster, link: Link) -> f64 {
    match link {
        Link::U(i) => cluster.u_initial(i),
        Link::Up(i) => cluster.up_initial(i),
        Link::J(i) => cluster.j_initial(i),
        Link::Jp(i) => cluster.jp_initial(i),
        Link::V(k) => cluster.v_bonds()[k].2.initial(),
        Link::Fixed => 1.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::MATSUBARA;

    use crate::model::{ClusterError, Coupling, Drive, Vertex};

    use crate::model::{from_interaction, hartree_fock};

    /// The vertex of `docs/theory/kanamori.md`, section 2, on paper: the
    /// couplings per site-orbital and the bonds.
    #[derive(Clone, Debug)]
    struct Paper {
        /// Orbitals per site.
        orbitals: usize,

        /// The on-site `U_i`.
        u: Vec<f64>,

        /// The Kanamori `U'_i`.
        up: Vec<f64>,

        /// The Kanamori `J_i`.
        j: Vec<f64>,

        /// The `V_ij` bonds.
        bonds: Vec<(usize, usize, f64)>,
    }

    impl Paper {
        /// `W_{a b}` of the density part, `a` and `b` spin-orbitals.
        fn w(&self, a: usize, b: usize) -> f64 {
            let (m, s) = (a / 2, a % 2);
            let (m2, s2) = (b / 2, b % 2);
            let mut w = if m == m2 {
                if s != s2 { self.u[m] } else { 0.0 }
            } else if m / self.orbitals == m2 / self.orbitals {
                let up = 0.5 * (self.up[m] + self.up[m2]);
                if s == s2 {
                    up - 0.5 * (self.j[m] + self.j[m2])
                } else {
                    up
                }
            } else {
                0.0
            };
            for &(i, j, v) in &self.bonds {
                if m != m2 && (i, j) == (m.min(m2), m.max(m2)) {
                    w += v;
                }
            }
            w
        }

        /// `v_{a b, c d}`: the density part and the spin-flip and
        /// pair-hopping tuples with their antisymmetric images.
        fn v(&self, t: [usize; 4]) -> f64 {
            let [a, b, c, d] = t;
            let density =
                self.w(a, b) * ((a == c && b == d) as i32 - (a == d && b == c) as i32) as f64;
            let j = pair(t, self.orbitals).map_or(0.0, |(lo, hi)| 0.5 * (self.j[lo] + self.j[hi]));
            density + base(j, t, self.orbitals)
                - base(j, [b, a, c, d], self.orbitals)
                - base(j, [a, b, d, c], self.orbitals)
                + base(j, [b, a, d, c], self.orbitals)
        }
    }

    /// The orbitals of the pair a tuple acts on: `Some((m, m'))` with
    /// `m < m'` when the tuple spans exactly two orbitals of one site (the
    /// spin-flip and pair-hopping tuples), `None` otherwise.
    fn pair([a, b, c, d]: [usize; 4], orbitals: usize) -> Option<(usize, usize)> {
        let orbits = [a / 2, b / 2, c / 2, d / 2];
        let lo = orbits.iter().min()?;
        let hi = orbits.iter().max()?;
        (lo < hi && lo / orbitals == hi / orbitals).then_some((*lo, *hi))
    }

    /// The spin-flip and pair-hopping tuples before their images, on the
    /// pair of orbitals of the tuple.
    fn base(j: f64, [a, b, c, d]: [usize; 4], orbitals: usize) -> f64 {
        let Some((lo, hi)) = pair([a, b, c, d], orbitals) else {
            return 0.0;
        };
        let spin_flip = (a == 2 * lo && b == 2 * hi + 1 && c == 2 * lo + 1 && d == 2 * hi)
            || (a == 2 * lo + 1 && b == 2 * hi && c == 2 * lo && d == 2 * hi + 1);
        let pair_hopping = (a == 2 * lo && b == 2 * lo + 1 && c == 2 * hi && d == 2 * hi + 1)
            || (a == 2 * hi && b == 2 * hi + 1 && c == 2 * lo && d == 2 * lo + 1);
        if spin_flip {
            -j
        } else if pair_hopping {
            j
        } else {
            0.0
        }
    }

    /// A cluster of `sites` sites with `orbitals` orbitals, `U = 2` on
    /// every site-orbital, no hopping, `mu = 0`.
    fn cluster(sites: usize, orbitals: usize) -> Cluster {
        let n = sites * orbitals;
        Cluster::new(
            sites,
            orbitals,
            vec![Coupling::constant(0.0); n],
            vec![],
            vec![Coupling::constant(2.0); n],
            vec![],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// Every tuple `(a, b, c, d)` of `d` spin-orbitals.
    fn all_tuples(d: usize) -> Vec<[usize; 4]> {
        let mut out = Vec::new();
        for a in 0..d {
            for b in 0..d {
                for c in 0..d {
                    for e in 0..d {
                        out.push([a, b, c, e]);
                    }
                }
            }
        }
        out
    }

    /// A pseudo-random hermitian `d x d` matrix.
    fn random_hermitian(d: usize, state: &mut u64) -> DenseMat {
        let mut next = || {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((*state >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 2.0
        };
        let mut m = DenseMat::zeros(d);
        for a in 0..d {
            for b in a..d {
                let z = if a == b {
                    Complex::new(next(), 0.0)
                } else {
                    Complex::new(next(), next())
                };
                m.set(a, b, z);
                m.set(b, a, z.conj());
            }
        }
        m
    }

    /// The largest absolute difference of two `d x d` matrices.
    fn difference(a: &DenseMat, b: &DenseMat) -> f64 {
        let d = a.nrows();
        (0..d)
            .flat_map(|i| (0..d).map(move |j| (i, j)))
            .map(|(i, j)| (a.get(i, j) - b.get(i, j)).abs())
            .fold(0.0f64, f64::max)
    }

    /// Whether two values agree to the rounding of the averages.
    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-14
    }

    /// Case U1: a single orbital holds the Hubbard tuples only: the four
    /// images of `(0, 1, 0, 1)` with `U`, and nothing else.
    #[test]
    fn single_orbital_is_the_hubbard_vertex() {
        let c = cluster(1, 1);
        let vertex = BareVertex::new(&c, 2, 0.25);
        assert_eq!(vertex.size(), 2);
        assert_eq!(vertex.tuples().len(), 4);
        let paper = Paper {
            orbitals: 1,
            u: vec![2.0],
            up: vec![0.0],
            j: vec![0.0],
            bonds: vec![],
        };
        for t in all_tuples(2) {
            let [a, b, c_, d] = t;
            assert!(close(vertex.v(MATSUBARA, a, b, c_, d), paper.v(t)), "{t:?}");
        }
        assert_eq!(vertex.v(0, 0, 1, 0, 1), 2.0);
        assert_eq!(vertex.v(0, 1, 0, 0, 1), -2.0);
        assert_eq!(vertex.v(1, 0, 1, 1, 0), -2.0);
        assert_eq!(vertex.v(1, 1, 0, 1, 0), 2.0);
    }

    /// Case U1: one site with two orbitals and uniform `U`, `U'`, `J`:
    /// every element equals the formulas of the theory document at the
    /// Matsubara slot and at the real-time steps; the list holds the
    /// eight `U` tuples, sixteen density, eight spin-flip and eight
    /// pair-hopping tuples.
    #[test]
    fn two_orbitals_follow_the_formulas() {
        let c = cluster(1, 2)
            .with_kanamori(
                vec![Coupling::constant(0.3); 2],
                vec![Coupling::constant(1.2); 2],
            )
            .unwrap();
        assert!(c.has_kanamori());
        let vertex = BareVertex::new(&c, 3, 0.1);
        assert_eq!(vertex.tuples().len(), 40);
        let paper = Paper {
            orbitals: 2,
            u: vec![2.0, 2.0],
            up: vec![1.2, 1.2],
            j: vec![0.3, 0.3],
            bonds: vec![],
        };
        for tstp in [MATSUBARA, 0, 2] {
            for t in all_tuples(4) {
                let [a, b, c_, d] = t;
                assert!(close(vertex.v(tstp, a, b, c_, d), paper.v(t)), "{t:?}");
            }
        }
        // the spin flip carries -J, the pair hopping J
        assert_eq!(vertex.v(0, 0, 3, 1, 2), -0.3);
        assert_eq!(vertex.v(0, 1, 2, 0, 3), -0.3);
        assert_eq!(vertex.v(0, 0, 1, 2, 3), 0.3);
        assert_eq!(vertex.v(0, 2, 3, 0, 1), 0.3);
    }

    /// Case U1: a pair of orbitals takes the averages of `U'` and `J`, a
    /// driven coupling sits at its initial value in the Matsubara slot
    /// and at its driven value on the real-time steps.
    #[test]
    fn pair_averages_and_drives() {
        let c = cluster(1, 2)
            .with_kanamori(
                vec![Coupling::constant(0.2), Coupling::constant(0.4)],
                vec![
                    Coupling::driven(1.0, 2.0, Drive::step(0.0)),
                    Coupling::constant(1.4),
                ],
            )
            .unwrap();
        let vertex = BareVertex::new(&c, 2, 0.25);
        assert_eq!(vertex.values().len(), 4);
        // the spin flip: -J with J the average, at every step
        for tstp in [MATSUBARA, 0, 1, 2] {
            assert!(close(vertex.v(tstp, 0, 3, 1, 2), -0.3));
        }
        // the Matsubara slot: U' = (1.0 + 1.4) / 2, parallel U' - J
        assert!(close(vertex.v(MATSUBARA, 0, 3, 0, 3), 1.2));
        assert!(close(vertex.v(MATSUBARA, 0, 2, 0, 2), 0.9));
        // the real-time steps: U' = (2.0 + 1.4) / 2
        for tstp in 0..=2 {
            assert!(close(vertex.v(tstp, 0, 3, 0, 3), 1.7));
            assert!(close(vertex.v(tstp, 0, 2, 0, 2), 1.4));
        }
        let before = Paper {
            orbitals: 2,
            u: vec![2.0, 2.0],
            up: vec![1.0, 1.4],
            j: vec![0.2, 0.4],
            bonds: vec![],
        };
        let after = Paper {
            up: vec![2.0, 1.4],
            ..before.clone()
        };
        for t in all_tuples(4) {
            let [a, b, c_, d] = t;
            let x = vertex.v(MATSUBARA, a, b, c_, d);
            assert!(close(x, before.v(t)), "{t:?}: {x}");
            let x = vertex.v(1, a, b, c_, d);
            assert!(close(x, after.v(t)), "{t:?}: {x}");
        }
    }

    /// Case U1: a `V_ij` bond adds the density tuples between every spin
    /// pair of the two site-orbitals; the Kanamori terms stay between the
    /// orbitals of one site.
    #[test]
    fn bonds_follow_the_formulas() {
        let c = Cluster::new(
            2,
            2,
            vec![Coupling::constant(0.0); 4],
            vec![],
            vec![Coupling::constant(2.0); 4],
            vec![(0, 2, Coupling::constant(0.5))],
            Coupling::constant(0.0),
        )
        .unwrap()
        .with_kanamori(
            vec![Coupling::constant(0.1); 4],
            vec![Coupling::constant(0.7); 4],
        )
        .unwrap();
        let vertex = BareVertex::new(&c, 2, 0.25);
        assert_eq!(vertex.tuples().len(), 96);
        let paper = Paper {
            orbitals: 2,
            u: vec![2.0; 4],
            up: vec![0.7; 4],
            j: vec![0.1; 4],
            bonds: vec![(0, 2, 0.5)],
        };
        for tstp in [MATSUBARA, 1] {
            for t in all_tuples(8) {
                let [a, b, c_, d] = t;
                let x = vertex.v(tstp, a, b, c_, d);
                assert!(close(x, paper.v(t)), "{t:?}: {x}");
            }
        }
    }

    /// Case U1: the Hartree-Fock block of the vertex reduces to
    /// `hartree_fock` of the density-density vertex matrix: on the
    /// Hubbard dimer with a `V_ij` bond, and on a site with two orbitals
    /// and `U'` at `J = 0`.
    #[test]
    fn hartree_fock_reduces_to_the_density_vertex() {
        let mut state = 0x9e3779b97f4a7c15u64;
        let dimer = Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![Coupling::constant(1.3); 2],
            vec![(0, 1, Coupling::constant(0.4))],
            Coupling::constant(0.0),
        )
        .unwrap();
        let bare = BareVertex::new(&dimer, 2, 0.25);
        let vertex = Vertex::new(&dimer, 2, 0.25);
        let rho = random_hermitian(4, &mut state);
        for tstp in [MATSUBARA, 0, 2] {
            let diff = difference(
                &bare.hartree_fock(tstp, &rho),
                &hartree_fock(vertex.at(tstp), &rho),
            );
            assert!(diff < 1e-14, "dimer, tstp = {tstp}: {diff:.3e}");
        }
        let two_orbitals = cluster(1, 2)
            .with_kanamori(
                vec![Coupling::constant(0.0); 2],
                vec![Coupling::constant(0.6); 2],
            )
            .unwrap();
        let bare = BareVertex::new(&two_orbitals, 2, 0.25);
        let mut w = DenseMat::zeros(2);
        for (i, j, x) in [(0, 0, 2.0), (1, 1, 2.0), (0, 1, 0.6), (1, 0, 0.6)] {
            w.set(i, j, Complex::new(x, 0.0));
        }
        let vertex = from_interaction(&w);
        let rho = random_hermitian(4, &mut state);
        for tstp in [MATSUBARA, 1] {
            let diff = difference(&bare.hartree_fock(tstp, &rho), &hartree_fock(&vertex, &rho));
            assert!(diff < 1e-14, "two orbitals, tstp = {tstp}: {diff:.3e}");
        }
    }

    /// Case U1 (V8 of the v4 plan): a listed pair of orbitals takes its
    /// own couplings and every other pair the averages of the two
    /// orbitals, at every step; a listed pair equal to the averages leaves
    /// the vertex unchanged, to the rounding; a pair that is not two
    /// site-orbitals `a < b` of one site, or listed twice, is rejected.
    #[test]
    fn listed_pairs_take_their_couplings() {
        let (c, k) = (Coupling::constant, 0.25);
        // three orbitals, the pair (0, 1) listed
        let listed = cluster(1, 3)
            .with_kanamori(vec![c(0.2), c(0.4), c(0.3)], vec![c(1.0), c(1.4), c(0.8)])
            .unwrap()
            .with_kanamori_pairs(vec![(0, 1, 0.7)], vec![(0, 1, 0.25)])
            .unwrap();
        assert!(listed.has_kanamori());
        assert_eq!(listed.up_pair(0, 1), Some(0.7));
        assert_eq!(listed.j_pair(0, 1), Some(0.25));
        assert_eq!(listed.up_pair(1, 0), None);
        assert_eq!(listed.j_pair(0, 2), None);
        // the per-orbital lists whose averages give the couplings of the
        // three pairs: (0.7, 0.25), (0.9, 0.25) and (1.1, 0.35)
        let averaged = cluster(1, 3)
            .with_kanamori(
                vec![c(0.15), c(0.35), c(0.35)],
                vec![c(0.5), c(0.9), c(1.3)],
            )
            .unwrap();
        let (a, b) = (
            BareVertex::new(&listed, 2, k),
            BareVertex::new(&averaged, 2, k),
        );
        assert_eq!(a.tuples(), b.tuples());
        for tstp in [MATSUBARA, 0, 2] {
            for t in all_tuples(6) {
                let [p, q, r, s] = t;
                let x = a.v(tstp, p, q, r, s);
                assert!(close(x, b.v(tstp, p, q, r, s)), "{t:?} at {tstp}: {x}");
            }
        }
        // a listed pair equal to the averages: unchanged, to the rounding
        let uniform = cluster(1, 2)
            .with_kanamori(vec![c(0.3); 2], vec![c(1.2); 2])
            .unwrap();
        let same = uniform
            .clone()
            .with_kanamori_pairs(vec![(0, 1, 1.2)], vec![(0, 1, 0.3)])
            .unwrap();
        let (a, b) = (
            BareVertex::new(&same, 2, k),
            BareVertex::new(&uniform, 2, k),
        );
        for tstp in [MATSUBARA, 0, 2] {
            for t in all_tuples(4) {
                let [p, q, r, s] = t;
                assert!(
                    close(a.v(tstp, p, q, r, s), b.v(tstp, p, q, r, s)),
                    "{t:?} at {tstp}"
                );
            }
        }
        // the errors
        let two = cluster(1, 2)
            .with_kanamori(vec![c(0.0); 2], vec![c(0.0); 2])
            .unwrap();
        assert_eq!(
            two.clone().with_kanamori_pairs(vec![(1, 0, 1.0)], vec![]),
            Err(ClusterError::Pair {
                name: "up_pair",
                a: 1,
                b: 0,
                twice: false
            })
        );
        assert_eq!(
            two.clone().with_kanamori_pairs(vec![], vec![(0, 2, 1.0)]),
            Err(ClusterError::Pair {
                name: "j_pair",
                a: 0,
                b: 2,
                twice: false
            })
        );
        assert_eq!(
            two.with_kanamori_pairs(vec![(0, 1, 1.0), (0, 1, 2.0)], vec![]),
            Err(ClusterError::Pair {
                name: "up_pair",
                a: 0,
                b: 1,
                twice: true
            })
        );
    }

    /// Case U1: the Hartree-Fock block of a spin-block-diagonal `rho`
    /// with equal-spin coherences between the two orbitals carries the
    /// Hund coupling of the spin-flip and pair-hopping terms: next to the
    /// Fock term `-(U' - J) rho_{(m sigma)(m' sigma)}` the `J` terms add
    /// `J (rho_{(m' -sigma)(m -sigma)} + rho_{(m -sigma)(m' -sigma)})` to
    /// `Sigma^{HF}_{(m sigma)(m' sigma)}` (`docs/theory/kanamori.md`,
    /// section 3); the opposite-spin elements vanish.
    #[test]
    fn hartree_fock_carries_the_hund_coupling() {
        let (u, up, j) = (2.0, 1.2, 0.3);
        let c = cluster(1, 2)
            .with_kanamori(
                vec![Coupling::constant(j); 2],
                vec![Coupling::constant(up); 2],
            )
            .unwrap();
        let bare = BareVertex::new(&c, 2, 0.25);
        // the spin-orbitals: 0 = (0 up), 1 = (0 down), 2 = (1 up), 3 = (1 down)
        let density = [0.31, 0.42, 0.53, 0.64];
        let mut rho = DenseMat::zeros(4);
        for (a, &n) in density.iter().enumerate() {
            rho.set(a, a, Complex::new(n, 0.0));
        }
        // equal-spin coherences between the orbitals, hermitian
        let up_c = Complex::new(0.12, 0.05);
        let down_c = Complex::new(-0.07, 0.02);
        rho.set(0, 2, up_c);
        rho.set(2, 0, up_c.conj());
        rho.set(1, 3, down_c);
        rho.set(3, 1, down_c.conj());
        for tstp in [MATSUBARA, 1] {
            let s = bare.hartree_fock(tstp, &rho);
            // the diagonal: the Hartree term
            for (a, other) in [(0, [2, 3]), (1, [3, 2]), (2, [0, 1]), (3, [1, 0])] {
                let want =
                    u * density[a ^ 1] + (up - j) * density[other[0]] + up * density[other[1]];
                let got = s.get(a, a);
                assert!(
                    close(got.re, want) && got.im.abs() < 1e-14,
                    "({a},{a}) at {tstp}: {got} vs {want}"
                );
            }
            // the equal-spin coherences: the Fock term and the Hund coupling
            let hund_up = j * (down_c + down_c.conj());
            let hund_down = j * (up_c + up_c.conj());
            for (a, b, fock, hund) in [
                (0, 2, up_c, hund_up),
                (2, 0, up_c.conj(), hund_up),
                (1, 3, down_c, hund_down),
                (3, 1, down_c.conj(), hund_down),
            ] {
                let want = -(up - j) * fock + hund;
                let got = s.get(a, b);
                assert!(
                    (got - want).abs() < 1e-14,
                    "({a},{b}) at {tstp}: {got} vs {want}"
                );
            }
            // the opposite-spin elements vanish
            for (a, b) in [(0, 1), (1, 0), (0, 3), (3, 0), (1, 2), (2, 1)] {
                let got = s.get(a, b);
                assert!(got.abs() < 1e-14, "({a},{b}) at {tstp}: {got}");
            }
        }
    }
}
