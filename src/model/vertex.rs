//
// Project : QuYuan (曲院)
// File    : src/model/vertex.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the density-density vertex matrix of a cluster
//

//! The density-density vertex matrix of a real-space cluster on its
//! spin-orbitals (`docs/theory/vertex.md`): the on-site `U` and the
//! non-local `V_ij` as one matrix
//!
//! ```math
//! V_{(i \sigma)(j \sigma')}(t) = W_{i j}(t)\,
//!     (1 - \delta_{i j} \delta_{\sigma \sigma'}),
//! ```
//!
//! with `W` the interaction matrix of `cluster::Cluster` (`U_i` on the
//! diagonal, `V_ij` off it): `U_i` between the two spins of a
//! site-orbital, zero on the diagonal and between equal spins of a
//! site-orbital, `V_ij` between every spin pair of two bonded
//! site-orbitals. The matrix is real, symmetric and multiplies at the two
//! time arguments of a two-time function. The Hartree-Fock block of the
//! vertex is the instantaneous self-energy of every approximation.
//!
//! *Remarks* : *Index*
//!
//! The spin-orbital `a = (i, sigma)` is at `2 i + sigma`, `i` the
//! site-orbital; the matrices have the size `d = 2 n` of the dense block.

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use kadanoffbaym::types::MATSUBARA;

use crate::model::Cluster;

use crate::greens::SPIN;

/// The density-density vertex matrix of a cluster: the matrices of the
/// library steps `0..=nt`, then the Matsubara slot (the values of the
/// initial state).
#[derive(Clone, Debug, PartialEq)]
pub struct Vertex {
    /// The matrices, the last entry the initial values.
    blocks: Vec<DenseMat>,
}

impl Vertex {
    /// The vertex of `cluster` on a grid with `nt` real-time steps of
    /// `hstep`; the Matsubara slot takes the couplings of the initial
    /// state, every drive at its initial value.
    pub fn new(cluster: &Cluster, nt: i64, hstep: f64) -> Vertex {
        assert!(nt >= 1, "Vertex: at least one real-time step, got {nt}");
        let mut blocks = Vec::with_capacity(nt as usize + 2);
        for tstp in 0..=nt {
            let t = tstp as f64 * hstep;
            blocks.push(from_interaction(&cluster.interaction(t)));
        }
        blocks.push(from_interaction(&cluster.interaction_initial()));
        Vertex { blocks }
    }

    /// The on-site part of the vertex of `cluster`, `U` alone and no
    /// bond (`docs/theory/channels.md`, section 3), on the steps and the
    /// Matsubara slot of [`Vertex::new`].
    pub fn onsite(cluster: &Cluster, nt: i64, hstep: f64) -> Vertex {
        assert!(nt >= 1, "Vertex: at least one real-time step, got {nt}");
        let mut blocks = Vec::with_capacity(nt as usize + 2);
        for tstp in 0..=nt {
            blocks.push(from_interaction(
                &cluster.onsite_interaction(tstp as f64 * hstep),
            ));
        }
        blocks.push(from_interaction(&cluster.onsite_interaction_initial()));
        Vertex { blocks }
    }

    /// The matrix at the library step `tstp` (`MATSUBARA` for the initial
    /// values); an index out of range panics (library API).
    pub fn at(&self, tstp: i64) -> &DenseMat {
        &self.blocks[index(tstp, self.blocks.len())]
    }

    /// The matrices of the library steps `0..=nt`, then the initial
    /// values, the order the kernels of the sigma module read.
    pub fn blocks(&self) -> &[DenseMat] {
        &self.blocks
    }

    /// The size `d` of the matrices.
    pub fn size(&self) -> usize {
        self.blocks[0].nrows()
    }
}

/// The position of the step `tstp` in a per-step record whose last entry
/// is the Matsubara slot; an index out of range panics (library API).
pub fn index(tstp: i64, len: usize) -> usize {
    if tstp == MATSUBARA {
        len - 1
    } else {
        assert!(
            (0..len - 1).contains(&(tstp as usize)),
            "step {tstp} out of range"
        );
        tstp as usize
    }
}

/// The vertex matrix `V_{(i sigma)(j sigma')} = W_{i j} (1 - delta_{i j}
/// delta_{sigma sigma'})` from the interaction matrix `w` of the
/// site-orbitals.
pub fn from_interaction(w: &DenseMat) -> DenseMat {
    let n = w.nrows();
    assert_eq!(
        w.ncols(),
        n,
        "from_interaction: the interaction matrix must be square, got {n} x {}",
        w.ncols()
    );
    let mut v = DenseMat::zeros(SPIN * n);
    for i in 0..n {
        for j in 0..n {
            let x = w.get(i, j);
            for s in 0..SPIN {
                for s2 in 0..SPIN {
                    if i != j || s != s2 {
                        v.set(SPIN * i + s, SPIN * j + s2, x);
                    }
                }
            }
        }
    }
    v
}

/// The Hartree-Fock block of the vertex matrix `v` and the density matrix
/// `rho_ab = < c^dag_b c_a >`, eq. (HF) of `docs/theory/vertex.md`: the
/// Hartree term `sum_c V_{a c} Re rho_{c c}` on the diagonal and the
/// Fock term `- V_{a b} rho_{a b}`, both built from the hermitian part
/// `(rho + rho^dagger) / 2` of `rho`: the iterates of the start-up and of
/// a correction carry an equal-time lesser that is not exactly hermitian
/// and purely imaginary, the block handed to the solvers must be
/// hermitian, and the hermitian part equals `rho` at the fixed point.
pub fn hartree_fock(v: &DenseMat, rho: &DenseMat) -> DenseMat {
    let d = rho.nrows();
    assert_eq!(
        rho.ncols(),
        d,
        "hartree_fock: rho must be square, got {d} x {}",
        rho.ncols()
    );
    assert_eq!(
        (v.nrows(), v.ncols()),
        (d, d),
        "hartree_fock: the vertex must be {d} x {d}, got {} x {}",
        v.nrows(),
        v.ncols()
    );
    let hermitian = |a: usize, b: usize| (rho.get(a, b) + rho.get(b, a).conj()) * 0.5;
    let mut out = DenseMat::zeros(d);
    for a in 0..d {
        for b in 0..d {
            let fock = v.get(a, b) * hermitian(a, b);
            let value = if a == b {
                let hartree: f64 = (0..d).map(|c| (v.get(a, c) * hermitian(c, c)).re).sum();
                Complex::new(hartree, 0.0) - fock
            } else {
                -fock
            };
            out.set(a, b, value);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::drive::DriveShape;
    use crate::model::{Coupling, Drive};

    use crate::greens::cluster_index;

    /// A dimer with one orbital, `U = 1.3` on both sites and `V = 0.4`
    /// between them; `U_0` steps from 0 to 1.3 at `t = 0` and `V` ramps
    /// linearly from 0 to 0.5 over `0 <= t <= 0.5` (the step `hstep = 0.25`
    /// puts the ramp at `0.25` on the step 1 and complete on the step 2).
    fn dimer() -> Cluster {
        Cluster::new(
            2,
            1,
            vec![Coupling::constant(0.0); 2],
            vec![(0, 1, Coupling::constant(1.0))],
            vec![
                Coupling::driven(0.0, 1.3, Drive::step(0.0)),
                Coupling::constant(1.3),
            ],
            vec![(
                0,
                1,
                Coupling::driven(0.0, 0.5, Drive::ramp(DriveShape::Linear, 0.0, 0.5)),
            )],
            Coupling::constant(0.0),
        )
        .unwrap()
    }

    /// Case U1: the vertex carries `U_i` between opposite spins of a
    /// site-orbital, `V_ij` between every spin pair of the two sites and
    /// zeros elsewhere; the Matsubara slot takes the initial couplings, the
    /// real-time steps the driven ones; `U_0` steps at `t = 0` and `V`
    /// ramps.
    #[test]
    fn vertex_matrix_entries() {
        let cluster = dimer();
        let vertex = Vertex::new(&cluster, 4, 0.25);
        assert_eq!(vertex.size(), 4);
        assert_eq!(vertex.blocks().len(), 6);
        let site = |a: usize| a / SPIN;
        let spin = |a: usize| a % SPIN;
        let initial = vertex.at(MATSUBARA);
        let at0 = vertex.at(0);
        let at1 = vertex.at(1);
        let at2 = vertex.at(2);
        for a in 0..4 {
            for b in 0..4 {
                let onsite = site(a) == site(b);
                let want = |u: f64, x: f64| {
                    if onsite {
                        if spin(a) == spin(b) {
                            Complex::ZERO
                        } else {
                            Complex::new(u, 0.0)
                        }
                    } else {
                        Complex::new(x, 0.0)
                    }
                };
                assert_eq!(
                    initial.get(a, b),
                    want(if site(a) == 0 { 0.0 } else { 1.3 }, 0.0)
                );
                assert_eq!(at0.get(a, b), want(1.3, 0.0));
                assert_eq!(at1.get(a, b), want(1.3, 0.25));
                assert_eq!(at2.get(a, b), want(1.3, 0.5));
            }
        }
        assert_eq!(at0.get(0, 1), Complex::new(1.3, 0.0));
        assert_eq!(at0.get(0, 0), Complex::ZERO);
        assert_eq!(at0.get(0, 2), Complex::new(0.0, 0.0));
        assert_eq!(at1.get(0, 2), Complex::new(0.25, 0.0));
        assert_eq!(at2.get(3, 1), Complex::new(0.5, 0.0));
        assert_eq!(at2.get(2, 3), Complex::new(1.3, 0.0));
        assert_eq!(cluster_index(1, 0, 1, 1), 3);
    }

    /// Case U1: the step out of range panics.
    #[test]
    #[should_panic(expected = "step 5 out of range")]
    fn vertex_step_out_of_range_panics() {
        let vertex = Vertex::new(&dimer(), 4, 0.25);
        let _ = vertex.at(5);
    }

    /// Case U2: the Hartree-Fock block is the Hartree term
    /// `U n_{i, -sigma} + V n_j` on the diagonal and the Fock term
    /// `- V rho_{a b}` off it, with a spin-block-diagonal `rho`; the
    /// potential energy `1/2 Re Tr[Sigma rho]` equals the Hartree-Fock
    /// energy `1/2 sum_{pq} W_{pq} (n_p n_q - sum_sigma rho_{p q} rho_{q p})`
    /// of the dimer.
    #[test]
    fn hartree_fock_block_and_energy() {
        let cluster = dimer();
        let vertex = Vertex::new(&cluster, 4, 0.25);
        let v = vertex.at(0);
        let (u, x) = (1.3, 0.0);
        let mut rho = DenseMat::zeros(4);
        for (a, n) in [0.3, 0.6, 0.5, 0.4].iter().enumerate() {
            rho.set(a, a, Complex::new(*n, 0.0));
        }
        let off = Complex::new(0.1, 0.07);
        rho.set(0, 2, off);
        rho.set(2, 0, off.conj());
        rho.set(1, 3, Complex::new(0.05, -0.02));
        rho.set(3, 1, Complex::new(0.05, 0.02));
        let s = hartree_fock(v, &rho);
        let n = |i: usize| (rho.get(2 * i, 2 * i) + rho.get(2 * i + 1, 2 * i + 1)).re;
        for i in 0..2 {
            for sp in 0..2 {
                let a = 2 * i + sp;
                let want =
                    Complex::new(u, 0.0) * rho.get(a ^ 1, a ^ 1) + Complex::new(x * n(1 - i), 0.0);
                assert!((s.get(a, a) - want).abs() < 1e-14, "({a},{a})");
            }
        }
        for (a, b) in [(0, 2), (2, 0), (1, 3), (3, 1)] {
            assert!((s.get(a, b) + Complex::new(x, 0.0) * rho.get(a, b)).abs() < 1e-14);
        }
        assert_eq!(s.get(0, 1), Complex::ZERO);
        // with a finite V the Fock term is active off the diagonal
        let s2 = hartree_fock(vertex.at(1), &rho);
        for (a, b) in [(0, 2), (2, 0)] {
            assert!((s2.get(a, b) + Complex::new(0.25, 0.0) * rho.get(a, b)).abs() < 1e-14);
        }
        // the Hartree-Fock energy: 1/2 Tr[Sigma rho] against the Wick form
        let w = cluster.interaction(0.25);
        let tr: Complex = (0..4)
            .map(|a| (0..4).map(|b| s2.get(a, b) * rho.get(b, a)).sum())
            .sum();
        let site_density = |p: usize| n(p);
        let mut e = 0.0;
        for p in 0..2 {
            for q in 0..2 {
                let exchange: f64 = (0..SPIN)
                    .map(|sp| {
                        (rho.get(2 * p + sp, 2 * q + sp) * rho.get(2 * q + sp, 2 * p + sp)).re
                    })
                    .sum();
                e += 0.5 * w.get(p, q).re * (site_density(p) * site_density(q) - exchange);
            }
        }
        assert!((0.5 * tr.re - e).abs() < 1e-14, "{} vs {e}", 0.5 * tr.re);
    }

    /// `from_interaction` refuses a non-square matrix.
    #[test]
    #[should_panic(expected = "must be square, got 1 x 2")]
    fn from_interaction_requires_a_square_matrix() {
        let bad = DenseMat::from_slice(1, 2, &[Complex::ONE, Complex::ZERO]);
        let _ = from_interaction(&bad);
    }
}
