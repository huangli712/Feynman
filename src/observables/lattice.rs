//
// Project : QuYuan (曲院)
// File    : src/observables/lattice.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the observables of the momentum-space run
//

//!
//! The observables of the momentum-space run (`docs/theory/lattice.md`,
//! section 7): the density matrices per k point, the occupation of a k
//! point, the cell particle number, the kinetic energy, the potential
//! energy (the Hartree-Fock part from the recorded `Sigma^HF` blocks
//! plus the correlation energy of the library, summed over the k points)
//! and the total current along the first Cartesian axis in its two
//! estimators, the band velocity at `A = 0` (`plain`, a diagnostic of
//! the occupation) and at `k - A(t)` (`peierls`, the physical current
//! `- d<H> / dA`).
//!
//! *Remarks* : *Convention*
//!
//! Every sum over k points carries the grid weight `1 / N`; the energies
//! are per cell and without `- mu N`, as in `energy.rs`. The step `tstp`
//! is a library step, `MATSUBARA` for the Matsubara slot, where the
//! couplings take their initial values and the vector potential is zero.
//!

use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::types::MATSUBARA;

use kadanoffbaym::observables::{correlation_energy, density_matrix};

use crate::greens::{GreenSet, KPointIdx};
use crate::model::{Coupling, Lattice, Potential};

use crate::greens::SPIN;

use crate::observables::{hf_potential_energy, kinetic_energy};

/// The density matrices `rho_{k sigma}` of the step, per `(k, spin)`:
/// the index `k * SPIN + spin`.
pub fn momentum_density_matrices(tstp: i64, g: &GreenSet, nk: usize) -> Vec<DenseMat> {
    (0..nk)
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| density_matrix(g.get(KPointIdx(k), spin), tstp))
        .collect()
}

/// The occupation of the k point `k` and the spin `spin`,
/// `Re Tr rho_{k sigma}`.
pub fn occupation(tstp: i64, g: &GreenSet, k: usize, spin: usize) -> f64 {
    let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
    (0..rho.nrows()).map(|a| rho.get(a, a).re).sum()
}

/// The cell particle number `N = sum_{k sigma} w_k Tr rho_{k sigma}`.
pub fn cell_particle_number(tstp: i64, lattice: &Lattice, g: &GreenSet) -> f64 {
    (0..lattice.nk())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| occupation(tstp, g, k, spin))
        .sum::<f64>()
        * lattice.weight()
}

/// The total spin per cell of a lattice, `S^z = (N_up - N_down) / 2`
/// with `N_sigma = sum_k w_k Tr rho_{k sigma}` (`docs/theory/lattice.md`,
/// section 10).
pub fn cell_spin(tstp: i64, lattice: &Lattice, g: &GreenSet) -> f64 {
    (0..lattice.nk())
        .map(|k| occupation(tstp, g, k, 0) - occupation(tstp, g, k, 1))
        .sum::<f64>()
        * lattice.weight()
        / 2.0
}

/// The real-space density matrix of the spin `spin` of a cell,
/// `rho^loc_sigma = sum_k w_k rho_{k sigma}`, an `n_so x n_so` block.
pub fn local_density_matrix(tstp: i64, lattice: &Lattice, g: &GreenSet, spin: usize) -> DenseMat {
    let first = density_matrix(g.get(KPointIdx(0), spin), tstp);
    let n = first.nrows();
    let mut out = DenseMat::zeros(n);
    for k in 0..lattice.nk() {
        let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
        for a in 0..n {
            for b in 0..n {
                let v = out.get(a, b) + rho.get(a, b).scale(lattice.weight());
                out.set(a, b, v);
            }
        }
    }
    out
}

/// The double occupancy of a cell in the local Wick approximation,
/// `d = sum_a (rho^loc_up)_aa (rho^loc_down)_aa` with the real-space
/// density matrices of [`local_density_matrix`]: exact for a free
/// trajectory, the Hartree-Fock value of a correlated one.
pub fn cell_double_occupancy(tstp: i64, lattice: &Lattice, g: &GreenSet) -> f64 {
    let up = local_density_matrix(tstp, lattice, g, 0);
    let down = local_density_matrix(tstp, lattice, g, 1);
    (0..up.nrows())
        .map(|a| (up.get(a, a) * down.get(a, a)).re)
        .sum()
}

/// The one-particle Hamiltonian `h_{k sigma}(t)` of the k point and the
/// spin channel `spin` at the step with the vector potential `a` (the
/// Peierls phase `k - a`; no chemical-potential shift; the initial values,
/// `a = 0`, in the Matsubara slot), a `n_so x n_so` block.
pub fn one_particle_block(
    lattice: &Lattice,
    k: usize,
    spin: usize,
    tstp: i64,
    h: f64,
    a: f64,
) -> DenseMat {
    let kv = lattice.k_point(KPointIdx(k));
    if tstp == MATSUBARA {
        lattice.block(&kv, spin, 0.0, 0.0, Coupling::initial)
    } else {
        let t = tstp as f64 * h;
        lattice.block(&kv, spin, a, 0.0, |c| c.value(t))
    }
}

/// The kinetic energy `E_kin = sum_{k sigma} w_k Re Tr[h_k(t) rho_{k sigma}(t)]`
/// with the one-particle Hamiltonian of the step under the Peierls phase
/// (the vector potential `a_field` on the KB steps, the Matsubara slot
/// first), the one-particle part of `<H>`; without a pulse the phase is
/// zero.
pub fn total_kinetic_energy(
    tstp: i64,
    lattice: &Lattice,
    g: &GreenSet,
    a_field: &[f64],
    h: f64,
) -> f64 {
    let a = if tstp == MATSUBARA {
        0.0
    } else {
        a_field[tstp as usize + 1]
    };
    (0..lattice.nk())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| {
            let hb = one_particle_block(lattice, k, spin, tstp, h, a);
            let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
            kinetic_energy(hb.raw(), &rho)
        })
        .sum::<f64>()
        * lattice.weight()
}

/// The kinetic energy per k point of the step, `e_kin (k) = w_k sum_sigma
/// Re Tr[h_k(t) rho_{k sigma}(t)]` with the one-particle Hamiltonian of
/// [`total_kinetic_energy`]; the grid weight `w_k` is carried, so the sum
/// over the k points is the kinetic energy of the cell (`kinetic_k.txt`).
pub fn kinetic_energy_k(
    tstp: i64,
    lattice: &Lattice,
    g: &GreenSet,
    a_field: &[f64],
    h: f64,
) -> Vec<f64> {
    let a = if tstp == MATSUBARA {
        0.0
    } else {
        a_field[tstp as usize + 1]
    };
    (0..lattice.nk())
        .map(|k| {
            (0..SPIN)
                .map(|spin| {
                    let hb = one_particle_block(lattice, k, spin, tstp, h, a);
                    let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
                    kinetic_energy(hb.raw(), &rho)
                })
                .sum::<f64>()
                * lattice.weight()
        })
        .collect()
}

/// The Hartree-Fock part of the potential energy of the step,
/// `e_h = sum_{k sigma} w_k 1/2 Re Tr[Sigma^HF_{k sigma} rho_{k sigma}]`
/// from the recorded instantaneous self-energy blocks `sigma_h` per
/// `(k, spin)`; the correlation energy is the remainder of
/// [`potential_energy`] (`energy_split.txt`).
pub fn hf_potential_energy_k(
    tstp: i64,
    lattice: &Lattice,
    g: &GreenSet,
    sigma_h: &[DenseMat],
) -> f64 {
    (0..lattice.nk())
        .flat_map(|k| (0..SPIN).map(move |spin| (k, spin)))
        .map(|(k, spin)| {
            let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
            hf_potential_energy(&sigma_h[k * SPIN + spin], &rho)
        })
        .sum::<f64>()
        * lattice.weight()
}

/// The potential energy of the step,
/// `E_pot = sum_{k sigma} w_k ( 1/2 Re Tr[Sigma^HF_{k sigma} rho_{k sigma}] + correlation_energy(G_{k sigma}, Sigma_{k sigma}) )`;
/// `sigma_h` holds the recorded `Sigma^HF` blocks per `(k, spin)`.
#[allow(clippy::too_many_arguments)]
pub fn potential_energy(
    tstp: i64,
    lattice: &Lattice,
    g: &GreenSet,
    sigma: &GreenSet,
    sigma_h: &[DenseMat],
    integ: &Integrator,
    beta: f64,
    dt: f64,
) -> f64 {
    let mut e = 0.0;
    for k in 0..lattice.nk() {
        for spin in 0..SPIN {
            let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
            e += hf_potential_energy(&sigma_h[k * SPIN + spin], &rho);
            e += correlation_energy(
                tstp,
                g.get(KPointIdx(k), spin),
                sigma.get(KPointIdx(k), spin),
                integ,
                beta,
                dt,
            );
        }
    }
    e * lattice.weight()
}

/// The total current along the first Cartesian axis,
/// `j = sum_{k sigma} w_k Re Tr[v_k rho_{k sigma}]`, with the velocity
/// block at the vector potential `a` and the hopping of the step.
pub fn current(tstp: i64, lattice: &Lattice, g: &GreenSet, a: f64, h: f64) -> f64 {
    current_along(tstp, lattice, g, Potential::field(a), h)
}

/// [`current`] under the potential `potential`, along its axis: the
/// velocity block at `k - a e_alpha - b e_x` with the hopping of the
/// step, the current of a probe solve of the conserving response
/// (`docs/theory/optical.md`, section 12.3).
pub fn current_along(
    tstp: i64,
    lattice: &Lattice,
    g: &GreenSet,
    potential: Potential,
    h: f64,
) -> f64 {
    let mut j = 0.0;
    for k in 0..lattice.nk() {
        let kv = lattice.k_point(KPointIdx(k));
        let v = if tstp == MATSUBARA {
            lattice.velocity_in(&kv, potential, Coupling::initial)
        } else {
            let t = tstp as f64 * h;
            lattice.velocity_in(&kv, potential, |c| c.value(t))
        };
        for spin in 0..SPIN {
            let rho = density_matrix(g.get(KPointIdx(k), spin), tstp);
            j += kinetic_energy(v.raw(), &rho);
        }
    }
    j * lattice.weight()
}

/// The plain estimator of the current: the velocity at `A = 0`.
pub fn current_plain(tstp: i64, lattice: &Lattice, g: &GreenSet, h: f64) -> f64 {
    current(tstp, lattice, g, 0.0, h)
}

/// The Peierls estimator of the current: the velocity at `k - A(t)`,
/// `a_field` on the KB steps (see `Lattice::vector_potential`).
pub fn current_peierls(tstp: i64, lattice: &Lattice, g: &GreenSet, a_field: &[f64], h: f64) -> f64 {
    let a = if tstp == MATSUBARA {
        0.0
    } else {
        a_field[tstp as usize + 1]
    };
    current(tstp, lattice, g, a, h)
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::types::Contour;

    use crate::greens::SpinLayout;
    use crate::model::{Lattice as L, Term};
    use kadanoffbaym::equilibrium::from_ham;

    /// The free ring of `n` sites with hopping `2 t cos k`: `n_k sigma =
    /// f(2 t cos k - mu)` and `E_kin = sum_k w_k 2 f(2 t cos k - mu) 2 t cos k`.
    #[test]
    fn free_ring_occupation_and_kinetic_energy() {
        let (n, t, mu, beta) = (4, -1.0, 0.5, 5.0);
        let lattice = L::new(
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
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(mu),
        )
        .unwrap();
        let contour = Contour::new(2, 64, 4, 4, 0.1, beta);
        let layout = SpinLayout::Diagonal { n_orb: 1 };
        let mut g = GreenSet::zeros(&contour, layout, lattice.nk());
        for k in 0..lattice.nk() {
            let hb = one_particle_block(&lattice, k, 0, MATSUBARA, 0.05, 0.0);
            for spin in 0..SPIN {
                from_ham(g.get_mut(KPointIdx(k), spin), mu, &hb, beta, 0.05);
            }
        }
        let f = |eps: f64| 1.0 / (1.0 + (beta * eps).exp());
        let mut want_n = 0.0;
        let mut want_e = 0.0;
        for k in 0..lattice.nk() {
            let kv = lattice.k_point(KPointIdx(k));
            let eps = 2.0 * t * kv[0].cos() - mu;
            want_n += 2.0 * f(eps);
            want_e += 2.0 * f(eps) * 2.0 * t * kv[0].cos();
        }
        want_n /= n as f64;
        want_e /= n as f64;
        assert!((cell_particle_number(MATSUBARA, &lattice, &g) - want_n).abs() < 1e-12);
        assert!(
            (total_kinetic_energy(MATSUBARA, &lattice, &g, &[0.0; 4], 0.05) - want_e).abs() < 1e-12
        );
        for k in 0..lattice.nk() {
            let kv = lattice.k_point(KPointIdx(k));
            let eps = 2.0 * t * kv[0].cos() - mu;
            assert!((occupation(MATSUBARA, &g, k, 0) - f(eps)).abs() < 1e-12);
        }
        let _ = lattice.one_particle(KPointIdx(0), 0, &contour);
    }

    /// The current of the inversion-symmetric equilibrium state vanishes;
    /// with a vector potential the two estimators differ.
    #[test]
    fn free_ring_current() {
        let (n, t, mu, beta) = (4, -1.0, 0.5, 5.0);
        let lattice = L::new(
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
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(mu),
        )
        .unwrap();
        let contour = Contour::new(2, 64, 4, 4, 0.1, beta);
        let layout = SpinLayout::Diagonal { n_orb: 1 };
        let mut g = GreenSet::zeros(&contour, layout, lattice.nk());
        for k in 0..lattice.nk() {
            let hb = one_particle_block(&lattice, k, 0, MATSUBARA, 0.05, 0.0);
            for spin in 0..SPIN {
                from_ham(g.get_mut(KPointIdx(k), spin), mu, &hb, beta, 0.05);
            }
        }
        assert!(current_plain(MATSUBARA, &lattice, &g, 0.05).abs() < 1e-14);
        // the Peierls estimator at A != 0 on a real-time step: the band
        // velocity at k - A, nonzero for the symmetric occupation
        let a_field = vec![0.0; 4];
        let jp = current_peierls(1, &lattice, &g, &a_field, 0.05);
        assert!(jp.abs() < 1e-14);
        let a_field = vec![0.0, 0.0, 0.3, 0.0];
        let jp = current_peierls(1, &lattice, &g, &a_field, 0.05);
        let j_plain = current_plain(1, &lattice, &g, 0.05);
        assert!(jp.abs() > 1e-3);
        assert!(j_plain.abs() < 1e-14);
    }

    /// `momentum_density_matrices` orders the blocks by `(k, spin)`.
    #[test]
    fn density_matrices_order() {
        let lattice = L::new(
            vec![2],
            vec![vec![1.0]],
            vec![vec![0.0]],
            1,
            vec![Coupling::constant(0.0)],
            vec![Term {
                a: 0,
                b: 0,
                r: vec![1],
                c: Coupling::constant(-1.0),
            }],
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(0.5),
        )
        .unwrap();
        let contour = Contour::new(2, 32, 4, 4, 0.1, 5.0);
        let layout = SpinLayout::Diagonal { n_orb: 1 };
        let mut g = GreenSet::zeros(&contour, layout, lattice.nk());
        for k in 0..lattice.nk() {
            let hb = one_particle_block(&lattice, k, 0, MATSUBARA, 0.05, 0.0);
            for spin in 0..SPIN {
                from_ham(g.get_mut(KPointIdx(k), spin), 0.5, &hb, 5.0, 0.05);
            }
        }
        let blocks = momentum_density_matrices(MATSUBARA, &g, lattice.nk());
        assert_eq!(blocks.len(), 2 * SPIN);
        assert_eq!(blocks[0].get(0, 0), blocks[1].get(0, 0));
        assert_ne!(blocks[0].get(0, 0), blocks[2].get(0, 0));
    }

    /// The local density matrix of the free ring is the k average of the
    /// occupations, and the cell double occupancy is the Wick product of
    /// the cell densities, not the average of the k-wise products.
    #[test]
    fn local_density_and_wick_double_occupancy() {
        let (n, t, mu, beta) = (4, -1.0, 0.5, 5.0);
        let lattice = L::new(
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
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(mu),
        )
        .unwrap();
        let contour = Contour::new(2, 64, 4, 4, 0.1, beta);
        let layout = SpinLayout::Diagonal { n_orb: 1 };
        let mut g = GreenSet::zeros(&contour, layout, lattice.nk());
        for k in 0..lattice.nk() {
            let hb = one_particle_block(&lattice, k, 0, MATSUBARA, 0.05, 0.0);
            for spin in 0..SPIN {
                from_ham(g.get_mut(KPointIdx(k), spin), mu, &hb, beta, 0.05);
            }
        }
        let f = |eps: f64| 1.0 / (1.0 + (beta * eps).exp());
        let occupation_of = |k: usize| {
            let eps = 2.0 * t * lattice.k_point(KPointIdx(k))[0].cos() - mu;
            f(eps)
        };
        let n_cell: f64 = (0..lattice.nk()).map(occupation_of).sum::<f64>() / n as f64;
        let naive: f64 = (0..lattice.nk())
            .map(|k| occupation_of(k).powi(2))
            .sum::<f64>()
            / n as f64;
        for spin in 0..SPIN {
            let local = local_density_matrix(MATSUBARA, &lattice, &g, spin);
            assert!((local.get(0, 0).re - n_cell).abs() < 1e-12);
        }
        let d = cell_double_occupancy(MATSUBARA, &lattice, &g);
        assert!((d - n_cell * n_cell).abs() < 1e-12);
        assert!((d - naive).abs() > 1e-4, "{d} vs {naive}");
    }

    /// The kinetic energy per k point of the free ring carries the grid
    /// weight: `e_kin (k) = 2 f (eps_k) eps_k / N`, their sum is
    /// [`total_kinetic_energy`]; the Hartree-Fock part of the potential
    /// energy vanishes for a zero self-energy and is `c N / 2` for the
    /// blocks `c I` (`1/2 Tr[c rho]` summed over the k points and spins).
    #[test]
    fn kinetic_energy_per_k_and_the_hartree_part() {
        let (n, t, mu, beta) = (4, -1.0, 0.5, 5.0);
        let lattice = L::new(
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
            vec![Coupling::constant(0.0)],
            vec![],
            Coupling::constant(mu),
        )
        .unwrap();
        let contour = Contour::new(2, 64, 4, 4, 0.1, beta);
        let layout = SpinLayout::Diagonal { n_orb: 1 };
        let mut g = GreenSet::zeros(&contour, layout, lattice.nk());
        for k in 0..lattice.nk() {
            let hb = one_particle_block(&lattice, k, 0, MATSUBARA, 0.05, 0.0);
            for spin in 0..SPIN {
                from_ham(g.get_mut(KPointIdx(k), spin), mu, &hb, beta, 0.05);
            }
        }
        let f = |eps: f64| 1.0 / (1.0 + (beta * eps).exp());
        let per_k = kinetic_energy_k(MATSUBARA, &lattice, &g, &[0.0; 4], 0.05);
        assert_eq!(per_k.len(), n);
        let mut worst = 0.0f64;
        for (k, &e) in per_k.iter().enumerate() {
            let eps = 2.0 * t * lattice.k_point(KPointIdx(k))[0].cos();
            worst = worst.max((e - 2.0 * f(eps - mu) * eps / n as f64).abs());
        }
        assert!(worst < 1e-12, "{worst:.3e}");
        let total: f64 = per_k.iter().sum();
        let reference = total_kinetic_energy(MATSUBARA, &lattice, &g, &[0.0; 4], 0.05);
        assert!((total - reference).abs() < 1e-12);
        let zero = vec![DenseMat::zeros(1); 2 * n];
        assert_eq!(hf_potential_energy_k(MATSUBARA, &lattice, &g, &zero), 0.0);
        let c = 1.7;
        let blocks = vec![
            {
                let mut m = DenseMat::zeros(1);
                m.set(0, 0, Complex::new(c, 0.0));
                m
            };
            2 * n
        ];
        let e_h = hf_potential_energy_k(MATSUBARA, &lattice, &g, &blocks);
        let number = cell_particle_number(MATSUBARA, &lattice, &g);
        assert!((e_h - 0.5 * c * number).abs() < 1e-12);
    }
}
