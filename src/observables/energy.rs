//
// Project : QuYuan (曲院)
// File    : src/observables/energy.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the energy observables and the conservation diagnostics
//

//! The energy observables (`docs/theory/hf.md`, section 5): the kinetic
//! energy `Tr[h rho]`, the potential energy of an instantaneous
//! self-energy `1/2 Tr[Sigma_HF rho]`, the correlation energy of a
//! two-time self-energy (the library's `correlation_energy`, zero at
//! Hartree-Fock), and the drift of a time series used for the
//! conservation diagnostics.
//!
//! *Remarks* : *Convention*
//!
//! All energies are expectation values of the physical Hamiltonian,
//! without `- mu N`: `h` is the one-particle Hamiltonian before the
//! chemical-potential shift. `Tr[A rho] = sum_ab A_ab rho_ba` with
//! `rho_ab = < c^dag_b c_a >`.

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;
use kadanoffbaym::weights::Integrator;

use kadanoffbaym::observables::correlation_energy;

/// The kinetic energy `Re Tr[h rho]`; `h` is one block of the
/// one-particle Hamiltonian (row-major, `d x d`) and `rho` the density
/// matrix of the same step.
pub fn kinetic_energy(h: &[Complex], rho: &DenseMat) -> f64 {
    let d = rho.nrows();
    assert_eq!(rho.ncols(), d, "kinetic_energy: rho must be square");
    assert_eq!(h.len(), d * d, "kinetic_energy: h must be a d x d block");
    let mut e = 0.0;
    for a in 0..d {
        for b in 0..d {
            e += (h[a * d + b] * rho.get(b, a)).re;
        }
    }
    e
}

/// The potential energy of an instantaneous self-energy,
/// `1/2 Re Tr[Sigma rho]`.
pub fn hf_potential_energy(sigma: &DenseMat, rho: &DenseMat) -> f64 {
    let d = rho.nrows();
    let mut e = 0.0;
    for a in 0..d {
        for b in 0..d {
            e += (sigma.get(a, b) * rho.get(b, a)).re;
        }
    }
    0.5 * e
}

/// The kinetic energy per site of a cluster, `e_kin (i)` of
/// `kinetic_site.txt`: the terms `h_ab rho_ba` whose first index `a`
/// lies on the site `i` (`per` spin-orbitals per site, in the order
/// `a = i per + o spin + sigma`); the two directions of a bond belong to
/// its two ends, one each, so a bond is split between them and the sum
/// over the sites is [`kinetic_energy`].
pub fn kinetic_energy_site(h: &[Complex], rho: &DenseMat, sites: usize, per: usize) -> Vec<f64> {
    let d = rho.nrows();
    assert_eq!(
        d,
        sites * per,
        "kinetic_energy_site: the block must hold {sites} sites of {per} spin-orbitals"
    );
    assert_eq!(
        h.len(),
        d * d,
        "kinetic_energy_site: h must be a d x d block"
    );
    let mut out = vec![0.0; sites];
    for a in 0..d {
        for b in 0..d {
            out[a / per] += (h[a * d + b] * rho.get(b, a)).re;
        }
    }
    out
}

/// The correlation energy `1/2 Re Tr[(Sigma * G)^<](t, t)` of the
/// two-time self-energy `sigma`: the library's `correlation_energy`,
/// re-exported by the module root.
///
/// The energies `(E_kin, E_pot, E_tot)` of one step: the kinetic energy,
/// the instantaneous plus the correlation potential energy.
#[allow(clippy::too_many_arguments)]
pub fn energy(
    tstp: i64,
    g: &ContourGreen,
    sigma_dyn: &ContourGreen,
    sigma_hf: &DenseMat,
    h: &[Complex],
    rho: &DenseMat,
    integ: &Integrator,
    beta: f64,
    dt: f64,
) -> (f64, f64, f64) {
    let ekin = kinetic_energy(h, rho);
    let epot = hf_potential_energy(sigma_hf, rho)
        + correlation_energy(tstp, g, sigma_dyn, integ, beta, dt);
    (ekin, epot, ekin + epot)
}

/// The largest absolute drift of a time series `v[0..=nt]` away from its
/// value at the base point `base`, per particle `norm > 0`:
/// `max_{t >= base} |v[t] - v[base]| / norm`.
pub fn drift(v: &[f64], base: usize, norm: f64) -> f64 {
    assert!(base < v.len(), "drift: base {base} out of range");
    assert!(norm > 0.0, "drift: the normalization must be positive");
    v[base..]
        .iter()
        .map(|x| (x - v[base]).abs())
        .fold(0.0, f64::max)
        / norm
}

/// The largest absolute drift of a time series `v[0..=nt]` away from the
/// reference `reference`: `max_t |v[t] - reference| / reference` when
/// `reference > 0`, the absolute value otherwise (PLAN.md 6.1).
pub fn drift_from(v: &[f64], reference: f64) -> f64 {
    let worst = v.iter().map(|x| (x - reference).abs()).fold(0.0, f64::max);
    if reference > 0.0 {
        worst / reference
    } else {
        worst
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The kinetic energy is `sum_ab h_ab rho_ba`, real part.
    #[test]
    fn kinetic_energy_is_the_trace() {
        let mut h = DenseMat::zeros(2);
        h.set(0, 0, Complex::new(1.0, 0.0));
        h.set(0, 1, Complex::new(0.0, 0.5));
        h.set(1, 0, Complex::new(0.0, -0.5));
        let mut rho = DenseMat::zeros(2);
        rho.set(0, 0, Complex::new(0.3, 0.0));
        rho.set(1, 1, Complex::new(0.7, 0.0));
        rho.set(0, 1, Complex::new(0.1, 0.2));
        rho.set(1, 0, Complex::new(0.1, -0.2));
        let want = 1.0 * 0.3
            + (Complex::new(0.0, 0.5) * Complex::new(0.1, -0.2)
                + Complex::new(0.0, -0.5) * Complex::new(0.1, 0.2))
            .re;
        assert!((kinetic_energy(h.raw(), &rho) - want).abs() < 1e-15);
    }

    /// Case L: for a cluster with `U` and `V`, `1/2 Tr[Sigma_HF rho]`
    /// equals the Wick expansion of the Hartree-Fock interaction energy
    /// when `Sigma_HF` is built from (HF) of `docs/theory/hf.md`, whose
    /// Fock term is `-W_ab rho_ab` in the same index order.
    #[test]
    fn gm_energy_equals_hf_expectation() {
        // two site-orbitals, two spins: d = 4, spin-orbital a = 2 i + sigma
        let d = 4;
        let (uu, v01) = (1.3, 0.4);
        let w = |i: usize, j: usize| if i == j { uu } else { v01 };
        // a Hermitian, spin-block-diagonal density matrix: per spin `s`,
        // `n[s][i]` on the diagonal and the same off-diagonal `r[i][j]`
        let n = [
            [Complex::new(0.3, 0.0), Complex::new(0.5, 0.0)],
            [Complex::new(0.6, 0.0), Complex::new(0.4, 0.0)],
        ];
        let r = [
            [Complex::new(0.0, 0.0), Complex::new(0.1, 0.07)],
            [Complex::new(0.1, -0.07), Complex::new(0.0, 0.0)],
        ];
        let mut rho = DenseMat::zeros(d);
        for (s, ns) in n.iter().enumerate() {
            for (i, &ni) in ns.iter().enumerate() {
                for (j, &rij) in r[i].iter().enumerate() {
                    rho.set(
                        2 * i + s,
                        2 * j + s,
                        if i == j { ni } else { Complex::ZERO } + rij,
                    );
                }
            }
        }
        let ntot = |l: usize| (rho.get(2 * l, 2 * l) + rho.get(2 * l + 1, 2 * l + 1)).re;
        // Sigma_HF from (HF): delta_ij sum_l W_il n_l - W_ij rho_(i sigma)(j sigma)
        let mut sigma = DenseMat::zeros(d);
        for s in 0..2 {
            for i in 0..2 {
                for j in 0..2 {
                    let hartree = if i == j {
                        Complex::new((0..2).map(|l| w(i, l) * ntot(l)).sum(), 0.0)
                    } else {
                        Complex::ZERO
                    };
                    let fock = Complex::new(-w(i, j), 0.0) * rho.get(2 * i + s, 2 * j + s);
                    sigma.set(2 * i + s, 2 * j + s, hartree + fock);
                }
            }
        }
        // Wick: sum_i U_i n_up n_down + 1/2 sum_{i != j} V_ij (n_i n_j - sum_sigma |rho_ij sigma|^2)
        let mut want = 0.0;
        for (nup, ndn) in n[0].iter().zip(&n[1]) {
            want += uu * nup.re * ndn.re;
        }
        for i in 0..2 {
            for j in 0..2 {
                if i != j {
                    let exch: f64 = (0..2)
                        .map(|s| rho.get(2 * i + s, 2 * j + s).abs_sqr())
                        .sum();
                    want += 0.5 * v01 * (ntot(i) * ntot(j) - exch);
                }
            }
        }
        assert!((hf_potential_energy(&sigma, &rho) - want).abs() < 1e-12);
    }

    /// The drift is the largest deviation from the base point, per
    /// particle, over the tail of the series.
    #[test]
    fn drift_measures_the_tail() {
        let v = [1.0, 1.0, 1.0 + 1e-3, 1.0 - 2e-3, 1.0];
        assert!((drift(&v, 1, 2.0) - 1e-3).abs() < 1e-15);
        assert!((drift(&v, 3, 1.0) - 2e-3).abs() < 1e-15);
        assert_eq!(drift(&v, 4, 1.0), 0.0);
    }

    /// The drift from a reference counts every step: a series with a
    /// constant offset from the reference has the offset as its drift,
    /// and a reference that is not positive is not a normalization.
    #[test]
    fn drift_from_a_reference() {
        let offset = [1.01, 1.01, 1.01];
        assert!((drift_from(&offset, 1.0) - 0.01).abs() < 1e-15);
        let v = [2.0 + 3e-3, 2.0 - 1e-3, 2.0, 2.0 + 2e-3];
        assert!((drift_from(&v, 2.0) - 1.5e-3).abs() < 1e-15);
        assert!((drift_from(&v, 0.0) - 2.003).abs() < 1e-15);
        assert!((drift_from(&v, -2.0) - 4.003).abs() < 1e-12);
    }

    /// The kinetic energy per site: the on-site terms of the site and
    /// the direction of its bonds that starts on it; the sum over the
    /// sites is the kinetic energy.
    #[test]
    fn kinetic_energy_per_site_splits_the_bonds() {
        // two sites, one orbital, two spins: d = 4, spin-orbital a = 2 i + sigma
        let (d, per) = (4, 2);
        let (e0, e1, t) = (1.0, 2.0, 0.5);
        let mut h = DenseMat::zeros(d);
        for a in [0, 1] {
            h.set(a, a, Complex::new(e0, 0.0));
            h.set(2 + a, 2 + a, Complex::new(e1, 0.0));
            h.set(a, 2 + a, Complex::new(t, 0.0));
            h.set(2 + a, a, Complex::new(t, 0.0));
        }
        let mut rho = DenseMat::zeros(d);
        for (a, n) in [0.3, 0.4, 0.6, 0.5].iter().enumerate() {
            rho.set(a, a, Complex::new(*n, 0.0));
        }
        rho.set(2, 0, Complex::new(0.1, 0.0));
        rho.set(0, 2, Complex::new(0.1, 0.0));
        rho.set(3, 1, Complex::new(0.2, 0.0));
        rho.set(1, 3, Complex::new(0.2, 0.0));
        let sites = kinetic_energy_site(h.raw(), &rho, 2, per);
        assert_eq!(sites.len(), 2);
        assert!((sites[0] - (e0 * 0.7 + t * (0.1 + 0.2))).abs() < 1e-15);
        assert!((sites[1] - (e1 * 1.1 + t * (0.1 + 0.2))).abs() < 1e-15);
        let total: f64 = sites.iter().sum();
        assert!((total - kinetic_energy(h.raw(), &rho)).abs() < 1e-14);
    }
}
