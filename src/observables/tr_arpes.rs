//
// Project : QuYuan (曲院)
// File    : src/observables/tr_arpes.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the time-resolved spectral function of the selected k points
//

//! The rows of `tr_arpes.txt` (`docs/acceptance/v2-contracts.md`,
//! section 6): the retarded spectral function `A (k, omega, t)` of the
//! v2 plan at the probe steps, the spin sum of the diagonal element of
//! `spectral_function` of the spin blocks of a k point of a lattice
//! with a single orbital (a free pole sits at `eps_k - mu`). This is not
//! a photoemission intensity: the lesser component and the detector
//! envelope are outside the v2 plan. In the Peierls drive the spectrum
//! is the one of the current gauge.
//!
//! The rows of `dos_t.txt` are the k sum of the same spectra at every
//! probe step, the time-resolved density of states.

use crate::greens::SPIN;
use crate::observables::Spectrum;

use crate::observables::{dos_rows, within};

/// The rows `[ t, k, omega, A ]` of the probe step `t` (in the units of
/// the time) for the k points `ks` (every k point when empty): `spectra`
/// are the spectra of the spin blocks of the model in the order
/// `(k, spin)`, one row per frequency within the cutoff `omega_max` (the
/// full grid when absent).
pub fn tr_arpes_rows(
    spectra: &[Spectrum],
    ks: &[usize],
    t: f64,
    omega_max: Option<f64>,
) -> Vec<Vec<f64>> {
    let nk = spectra.len() / SPIN;
    let selected: Vec<usize> = if ks.is_empty() {
        (0..nk).collect()
    } else {
        ks.to_vec()
    };
    let mut rows = Vec::new();
    for &k in &selected {
        assert!(
            k < nk,
            "tr_arpes_rows: the k point {k} is outside the {nk} k points of the model"
        );
        let first = &spectra[SPIN * k];
        for (p, &omega) in first.omega.iter().enumerate() {
            if within(omega, omega_max) {
                let a: f64 = (0..SPIN)
                    .map(|s| spectra[SPIN * k + s].a[p].get(0, 0).re)
                    .sum();
                rows.push(vec![t, k as f64, omega, a]);
            }
        }
    }
    rows
}

/// The rows `[ t, omega, A ]` of the probe step `t` (in the units of
/// the time) of `dos_t.txt`: the k-summed spectrum
/// `sum_k w_k sum_sigma A_(k sigma)` of the spin blocks `spectra` in
/// the order `(k, spin)`, weighted by `weight`, one row per frequency
/// within the cutoff `omega_max` (the full grid when absent); the
/// values of [`dos_rows`] of the step, without an intermediate
/// `A (k, omega, t)` file.
pub fn dos_t_rows(
    spectra: &[Spectrum],
    weight: f64,
    t: f64,
    omega_max: Option<f64>,
) -> Vec<Vec<f64>> {
    dos_rows(spectra, weight, omega_max)
        .into_iter()
        .map(|row| vec![t, row[0], row[1]])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::linalg::DenseMat;

    /// A dense matrix with the diagonal `diag` and zeros elsewhere.
    fn diagonal(diag: &[f64]) -> DenseMat {
        let mut mat = DenseMat::zeros(diag.len());
        for (a, &x) in diag.iter().enumerate() {
            mat.set(a, a, Complex::new(x, 0.0));
        }
        mat
    }

    /// Synthetic spectra of two k points and two spins on the frequencies
    /// `-1, 0, 1`: the diagonal element of the block `(k, spin)` at the
    /// frequency index `p` is `k + 10 spin + p`.
    fn spectra() -> Vec<Spectrum> {
        (0..2)
            .flat_map(|k| (0..SPIN).map(move |s| (k, s)))
            .map(|(k, s)| Spectrum {
                t_avg: 0,
                omega: vec![-1.0, 0.0, 1.0],
                domega: 1.0,
                a: (0..3)
                    .map(|p| diagonal(&[(k + 10 * s + p) as f64]))
                    .collect(),
            })
            .collect()
    }

    /// Every k point is written in the order of the frequencies, with the
    /// spin sum of the block and the probe time.
    #[test]
    fn rows_carry_every_k_point_and_the_spin_sum() {
        let rows = tr_arpes_rows(&spectra(), &[], 2.5, None);
        assert_eq!(
            rows,
            [
                [2.5, 0.0, -1.0, 10.0],
                [2.5, 0.0, 0.0, 12.0],
                [2.5, 0.0, 1.0, 14.0],
                [2.5, 1.0, -1.0, 12.0],
                [2.5, 1.0, 0.0, 14.0],
                [2.5, 1.0, 1.0, 16.0],
            ]
        );
    }

    /// A selected k point and the cutoff keep their rows only.
    #[test]
    fn selected_k_point_and_cutoff_keep_their_rows() {
        let rows = tr_arpes_rows(&spectra(), &[1], 0.0, Some(0.5));
        assert_eq!(rows, [[0.0, 1.0, 0.0, 14.0]]);
    }

    /// A k point outside the model is an error.
    #[test]
    #[should_panic(expected = "tr_arpes_rows: the k point 2 is outside the 2 k points")]
    fn k_point_outside_the_model_is_an_error() {
        let _ = tr_arpes_rows(&spectra(), &[2], 0.0, None);
    }

    /// The rows of `dos_t.txt` carry the probe time and the k sum with
    /// the weight: the two blocks of a k point and the two k points add
    /// up to `11 + 2 p` at the frequency index `p` for the weight `0.5`;
    /// the cutoff keeps the frequencies inside it.
    #[test]
    fn dos_t_rows_carry_the_time_and_the_k_sum() {
        let rows = dos_t_rows(&spectra(), 0.5, 1.5, None);
        assert_eq!(
            rows,
            [[1.5, -1.0, 11.0], [1.5, 0.0, 13.0], [1.5, 1.0, 15.0]]
        );
        let rows = dos_t_rows(&spectra(), 1.0, 0.0, Some(0.5));
        assert_eq!(rows, [[0.0, 0.0, 26.0]]);
    }
}
