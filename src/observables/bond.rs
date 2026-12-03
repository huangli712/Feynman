//
// Project : QuYuan (曲院)
// File    : src/observables/bond.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the bond current of a cluster
//

//!
//! The bond current of a real-space cluster (`docs/theory/spectrum.md`,
//! section 5): the particle number per time that flows along a hopping
//! term, `J_{i -> j} = 2 Im [ h_ij (t) rho_ij (t) ]` per spin with the
//! density matrix `rho` of the library (`rho_ij = < c^dag_j c_i >`) and
//! the physical one-particle Hamiltonian `h (t)` of the cluster (without
//! the chemical-potential shift). The continuity equation
//! `d n_i / d t = - sum_j J_{i -> j}` is checked in the integrated form
//! by `model::gregory_integral`.
//!
//! *Remarks* : *Index*
//!
//! The dense block of a cluster carries the spin-orbital
//! `(site, orb, spin)` at `greens::cluster_index (site, orb, n_orb, spin)`;
//! `bond_current_site` sums the two spins of a pair of site-orbitals.
//!

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::TimeFunction;

use kadanoffbaym::observables::density_matrix;

use crate::greens::{GreenSet, KPointIdx};

use crate::greens::SPIN;

use crate::greens::cluster_index;

/// The bond current from the spin-orbital `a` into the spin-orbital `b`
/// of the same spin: `J = 2 Im [ h_ab rho_ab ]` with the blocks `rho`
/// (the density matrix of the library, `rho_ab = < c^dag_b c_a >`) and
/// `h` of the step (`docs/theory/spectrum.md`, section 5).
pub fn bond_current(rho: &DenseMat, h: &DenseMat, a: usize, b: usize) -> f64 {
    2.0 * (h.get(a, b) * rho.get(a, b)).im
}

/// The bond current from the site-orbital `i` into the site-orbital `j`,
/// summed over the spins; `rho` and `h` are the dense blocks of the step
/// and `n_orb` the orbitals per site.
pub fn bond_current_site(rho: &DenseMat, h: &DenseMat, i: usize, j: usize, n_orb: usize) -> f64 {
    (0..SPIN)
        .map(|s| {
            bond_current(
                rho,
                h,
                cluster_index(i / n_orb, i % n_orb, n_orb, s),
                cluster_index(j / n_orb, j % n_orb, n_orb, s),
            )
        })
        .sum()
}

/// The bond currents of a cluster at the step `tstp`: `(i, j, J_{i -> j})`
/// for every pair of site-orbitals `i < j` with a non-zero hopping at the
/// step, in the order of the pairs. `g` is the Green's function of the
/// cluster (one block), `h` its physical one-particle Hamiltonian,
/// `n_sites` the sites and `n_orb` the orbitals per site.
pub fn bond_currents(
    g: &GreenSet,
    h: &TimeFunction,
    n_sites: usize,
    n_orb: usize,
    tstp: i64,
) -> Vec<(usize, usize, f64)> {
    let rho = density_matrix(g.get(KPointIdx(0), 0), tstp);
    let d = SPIN * n_sites * n_orb;
    let hb = DenseMat::from_slice(d, d, h.block(tstp));
    let n = n_sites * n_orb;
    let mut out = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            // a hopping of either spin between the two site-orbitals
            let pair = |s: usize| {
                (
                    cluster_index(i / n_orb, i % n_orb, n_orb, s),
                    cluster_index(j / n_orb, j % n_orb, n_orb, s),
                )
            };
            let hops = (0..SPIN).any(|s| hb.get(pair(s).0, pair(s).1) != Complex::ZERO);
            if hops {
                out.push((i, j, bond_current_site(&rho, &hb, i, j, n_orb)));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A dense block with the real hopping `t` between the sites `0` and
    /// `1` of each spin (the spin-orbitals `s` and `2 + s`) and the density
    /// matrix with the off-diagonal element `rho` between them.
    fn blocks(t: f64, rho: Complex) -> (DenseMat, DenseMat) {
        let mut h = DenseMat::zeros(4);
        let mut r = DenseMat::zeros(4);
        for s in 0..SPIN {
            let (a, b) = (s, 2 + s);
            h.set(a, b, Complex::new(t, 0.0));
            h.set(b, a, Complex::new(t, 0.0));
            r.set(a, b, rho);
            r.set(b, a, Complex::new(rho.re, -rho.im));
        }
        (r, h)
    }

    /// Case B1: the current is antisymmetric and `2 Im [ t rho ]` per
    /// spin; a real density matrix or a zero hopping carries none.
    #[test]
    fn b1_bond_current_is_the_antisymmetric_imaginary_part() {
        let (r, h) = blocks(-1.0, Complex::new(0.3, 0.2));
        let one = bond_current(&r, &h, 0, 2);
        assert!((one - 2.0 * (-0.2)).abs() <= 1e-15, "{one:.3e}");
        assert!((bond_current(&r, &h, 2, 0) + one).abs() <= 1e-15);
        let site = bond_current_site(&r, &h, 0, 1, 1);
        assert!((site - 2.0 * one).abs() <= 1e-15, "{site:.3e}");
        assert_eq!(bond_current(&r, &h, 0, 0), 0.0);
        let (r2, h2) = blocks(1.0, Complex::new(0.3, 0.0));
        assert_eq!(bond_current_site(&r2, &h2, 0, 1, 1), 0.0);
        let (r3, h3) = blocks(0.0, Complex::new(0.3, 0.2));
        assert_eq!(bond_current_site(&r3, &h3, 0, 1, 1), 0.0);
    }
}
