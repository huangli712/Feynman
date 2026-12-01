//
// Project : QuYuan (曲院)
// File    : src/observables/density.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the density observables
//

//! The density observables derived from the density matrix
//! `rho = -i G^<(t, t)` (`density_matrix` of `kadanoffbaym::observables`):
//! the spin-resolved densities, the particle number and the double
//! occupancy (`docs/theory/hf.md`, section 5). The dense layout of a
//! cluster is assumed: the spin-orbital `(i, sigma)` sits at
//! `2 * i + sigma`, with `i` the site-orbital.

use kadanoffbaym::linalg::DenseMat;

use crate::greens::SPIN;

/// The spin-resolved density of the spin-orbital `a`: the real part of
/// `rho_aa`.
pub fn spin_density(rho: &DenseMat, a: usize) -> f64 {
    rho.get(a, a).re
}

/// The particle number `Tr rho`.
pub fn particle_number(rho: &DenseMat) -> f64 {
    rho.trace().re
}

/// The double occupancy of the site-orbital `i`: the determinant of the
/// `2 x 2` spin block of `rho`, `rho_uu rho_dd - rho_ud rho_du`, which is
/// `n_up n_down` for a density matrix block diagonal in spin (the
/// Hartree-Fock value).
pub fn double_occupancy(rho: &DenseMat, i: usize) -> f64 {
    let (u, d) = (SPIN * i, SPIN * i + 1);
    (rho.get(u, u) * rho.get(d, d) - rho.get(u, d) * rho.get(d, u)).re
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::types::{Contour, ContourGreen, Sign};

    use kadanoffbaym::types::MATSUBARA;

    use kadanoffbaym::equilibrium::from_ham;
    use kadanoffbaym::observables::density_matrix;

    /// A `4 x 4` density matrix (two site-orbitals, two spins) with known
    /// entries: the spin-resolved densities read the diagonal, the
    /// particle number the trace.
    #[test]
    fn spin_resolved_densities_and_particle_number() {
        let mut rho = DenseMat::zeros(4);
        let vals = [
            Complex::new(0.3, 0.0),
            Complex::new(0.1, 0.0),
            Complex::new(0.5, 0.0),
            Complex::new(0.2, 0.0),
        ];
        for (a, v) in vals.iter().enumerate() {
            rho.set(a, a, *v);
        }
        rho.set(0, 2, Complex::new(0.0, 0.05));
        assert_eq!(spin_density(&rho, 0), 0.3);
        assert_eq!(spin_density(&rho, 3), 0.2);
        assert!((particle_number(&rho) - 1.1).abs() < 1e-15);
    }

    /// Case J: the double occupancy is the determinant of the spin block;
    /// for a block-diagonal `rho` it equals `n_up n_down`, and a general
    /// block follows the expansion.
    #[test]
    fn double_occupancy_is_the_spin_block_determinant() {
        let mut rho = DenseMat::zeros(4);
        rho.set(0, 0, Complex::new(0.3, 0.0));
        rho.set(1, 1, Complex::new(0.6, 0.0));
        rho.set(2, 2, Complex::new(0.5, 0.0));
        rho.set(3, 3, Complex::new(0.5, 0.0));
        assert!((double_occupancy(&rho, 0) - 0.18).abs() < 1e-15);
        assert!((double_occupancy(&rho, 1) - 0.25).abs() < 1e-15);
        rho.set(0, 1, Complex::new(0.1, 0.2));
        rho.set(1, 0, Complex::new(0.1, -0.2));
        let want = 0.3 * 0.6 - (0.1 * 0.1 + 0.2 * 0.2);
        assert!((double_occupancy(&rho, 0) - want).abs() < 1e-15);
    }

    /// The density of a free gas is the Fermi function on the Matsubara
    /// axis and stays constant in real time; the wrapper returns the
    /// library's matrix.
    #[test]
    fn free_density_matches_fermi() {
        let beta = 2.0;
        let contour = Contour::new(4, 20, 2, 2, 1.0, beta);
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        let mut h0 = DenseMat::zeros(2);
        h0.set(0, 0, Complex::new(-0.4, 0.0));
        h0.set(1, 1, Complex::new(0.6, 0.0));
        from_ham(&mut g, 0.0, &h0, beta, 0.25);
        let f1 = 1.0 / (1.0 + (-0.4 * beta).exp());
        let f2 = 1.0 / (1.0 + (0.6 * beta).exp());
        let rho = density_matrix(&g, MATSUBARA);
        assert!((spin_density(&rho, 0) - f1).abs() < 1e-12);
        assert!((particle_number(&rho) - (f1 + f2)).abs() < 1e-12);
        let rho_t = density_matrix(&g, 3);
        assert!((particle_number(&rho_t) - (f1 + f2)).abs() < 1e-12);
    }
}
