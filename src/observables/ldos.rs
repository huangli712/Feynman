//
// Project : QuYuan (曲院)
// File    : src/observables/ldos.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the local and the total spectral function of a probe step
//

//! The rows of `ldos.txt` and the trace of the spectra of `dos_t.txt`
//! (`docs/acceptance/v2-contracts.md`, section 4.2): the spin-summed
//! diagonal elements of the spectral function of a probe step (the local
//! spectral function) and its trace (the density of states), on the
//! frequency grid of the spectrum within the optional cutoff `omega_max`.
//! A cluster is one dense block with the spin-orbital `2 i + sigma`; a
//! lattice-type model contributes the k average `sum_k w_k` of its spin
//! blocks. The finite-window spectrum is not positive point by point;
//! the gates are the integrated weights and the peak positions
//! (section 10 of the contract).

use crate::greens::SPIN;

use crate::observables::Spectrum;

/// Whether the frequency lies within the cutoff (the full grid when
/// `omega_max` is `None`).
pub fn within(omega: f64, omega_max: Option<f64>) -> bool {
    omega_max.is_none_or(|x| omega.abs() <= x)
}

/// The rows of `ldos.txt` for a cluster: `[ omega, site, orb, A ]`, the
/// spin sum `A_aa + A_(a+1)(a+1)` of the dense block at the site-orbital
/// `i = site * orb + orb` (`a = 2 i`), within the cutoff.
pub fn ldos_rows_cluster(
    s: &Spectrum,
    sites: usize,
    orb: usize,
    omega_max: Option<f64>,
) -> Vec<Vec<f64>> {
    let mut rows = Vec::new();
    for (omega, mat) in s.omega.iter().zip(&s.a) {
        if within(*omega, omega_max) {
            for site in 0..sites {
                for o in 0..orb {
                    let a = SPIN * (site * orb + o);
                    let value = (0..SPIN)
                        .map(|sigma| mat.get(a + sigma, a + sigma).re)
                        .sum();
                    rows.push(vec![*omega, site as f64, o as f64, value]);
                }
            }
        }
    }
    rows
}

/// The rows of `ldos.txt` for a lattice: `[ omega, orb, A ]`, the k
/// average of the spin-summed diagonal elements of the spin blocks
/// `spectra` (in the order `(k, spin)`, `2 nk` blocks of `n_orb x n_orb`),
/// with the weight `w = 1 / N`.
pub fn ldos_rows_lattice(
    spectra: &[Spectrum],
    weight: f64,
    omega_max: Option<f64>,
) -> Vec<Vec<f64>> {
    let n_orb = spectra[0].a[0].nrows();
    let nk = spectra.len() / SPIN;
    let mut rows = Vec::new();
    for (p, omega) in spectra[0].omega.iter().enumerate() {
        if within(*omega, omega_max) {
            for o in 0..n_orb {
                let value: f64 = (0..nk)
                    .map(|k| {
                        (0..SPIN)
                            .map(|spin| spectra[k * SPIN + spin].a[p].get(o, o).re)
                            .sum::<f64>()
                    })
                    .sum::<f64>()
                    * weight;
                rows.push(vec![*omega, o as f64, value]);
            }
        }
    }
    rows
}

/// The trace of the spectra, `[ omega, A ]`, the rows of `dos_t.txt`
/// summed with the weight (one spectrum of weight `1` for a cluster).
pub fn dos_rows(spectra: &[Spectrum], weight: f64, omega_max: Option<f64>) -> Vec<Vec<f64>> {
    spectra[0]
        .omega
        .iter()
        .enumerate()
        .filter(|(_, omega)| within(**omega, omega_max))
        .map(|(p, omega)| {
            let value: f64 = spectra
                .iter()
                .map(|s| {
                    (0..s.a[p].nrows())
                        .map(|a| s.a[p].get(a, a).re)
                        .sum::<f64>()
                })
                .sum::<f64>()
                * weight;
            vec![*omega, value]
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::linalg::DenseMat;

    use kadanoffbaym::complex::Complex;

    /// A dense matrix with the diagonal `diag` and zeros elsewhere.
    fn diagonal(diag: &[f64]) -> DenseMat {
        let mut mat = DenseMat::zeros(diag.len());
        for (a, &x) in diag.iter().enumerate() {
            mat.set(a, a, Complex::new(x, 0.0));
        }
        mat
    }

    /// A spectrum on the frequencies `-1, 0, 1` with the diagonal
    /// `diag` at every frequency, of the size of `diag`.
    fn spectrum(diag: &[f64]) -> Spectrum {
        Spectrum {
            t_avg: 0,
            omega: vec![-1.0, 0.0, 1.0],
            domega: 1.0,
            a: vec![diagonal(diag); 3],
        }
    }

    /// The cutoff keeps the full grid when absent and the frequencies
    /// within `omega_max` otherwise.
    #[test]
    fn within_is_the_cutoff() {
        assert!(within(3.0, None));
        assert!(within(-2.0, Some(2.0)));
        assert!(!within(2.5, Some(2.0)));
    }

    /// The cluster rows carry the spin sum per site-orbital and the
    /// cutoff drops the outer frequencies: two site-orbitals, one
    /// orbital per site, the dense block `2 2 4 4` on the diagonal.
    #[test]
    fn cluster_rows_sum_the_spins_per_site_orbital() {
        let s = spectrum(&[2.0, 2.0, 4.0, 4.0]);
        let rows = ldos_rows_cluster(&s, 2, 1, Some(0.5));
        assert_eq!(
            rows,
            vec![vec![0.0, 0.0, 0.0, 4.0], vec![0.0, 1.0, 0.0, 8.0]]
        );
        // one site of two orbitals: the site-orbital index runs over
        // the orbitals
        let rows = ldos_rows_cluster(&s, 1, 2, Some(0.5));
        assert_eq!(
            rows,
            vec![vec![0.0, 0.0, 0.0, 4.0], vec![0.0, 0.0, 1.0, 8.0]]
        );
        // the full grid without the cutoff: three frequencies
        assert_eq!(ldos_rows_cluster(&s, 2, 1, None).len(), 6);
    }

    /// The lattice rows are the k average of the spin blocks and the
    /// rows of the trace the weighted sum.
    #[test]
    fn lattice_rows_average_over_k_and_sum_the_spin() {
        let spectra = [
            spectrum(&[1.0]),
            spectrum(&[3.0]),
            spectrum(&[5.0]),
            spectrum(&[7.0]),
        ];
        let rows = ldos_rows_lattice(&spectra, 0.5, Some(1.0));
        assert_eq!(rows[1], vec![0.0, 0.0, 0.5 * (1.0 + 3.0 + 5.0 + 7.0)]);
        // the cutoff 1 keeps the three frequencies -1, 0, 1
        assert_eq!(rows.len(), 3);
        let rows = dos_rows(&spectra, 0.5, Some(1.0));
        assert_eq!(rows[1], vec![0.0, 8.0]);
        let rows = dos_rows(&[spectrum(&[1.0, 2.0])], 1.0, None);
        assert_eq!(rows[0], vec![-1.0, 3.0]);
        assert_eq!(rows.len(), 3);
    }
}
