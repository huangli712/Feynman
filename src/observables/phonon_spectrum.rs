//
// Project : QuYuan (曲院)
// File    : src/observables/phonon_spectrum.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the phonon spectral function of the modes
//

//! The phonon spectral function of the modes of a Holstein run
//! (`docs/theory/spectrum.md`, section 4; `docs/acceptance/v2-contracts.md`,
//! section 7.2): the table rows `t q omega A` of the `1 x 1` block of
//! every mode at the probe step, and the occupation of a mode from its spectral function, the
//! consistency relation between the spectrum and the occupation
//! `n_ph (q)` of `phonon.rs` in equilibrium.
//!
//! *Remarks* : *The zero frequency*
//!
//! The factor `n_B (omega) + 1 / 2` diverges at the zero frequency, where
//! the spectral function of a boson vanishes; the integrand there is the
//! continuous extension `A' (0) / beta`, with the derivative from the two
//! neighbours of the frequency grid.

use crate::observables::Spectrum;

use crate::observables::within;

/// The table rows of the phonon spectra of the modes at the probe step
/// `t` (in the units of the time): `t`, `q`, `omega` and `A`, every mode
/// in the order of the modes, on the frequencies within `omega_max` (the
/// full grid when absent).
pub fn phonon_spectrum_rows(spectra: &[Spectrum], t: f64, omega_max: Option<f64>) -> Vec<Vec<f64>> {
    let mut rows = Vec::new();
    for (q, s) in spectra.iter().enumerate() {
        for (omega, mat) in s.omega.iter().zip(&s.a) {
            if within(*omega, omega_max) {
                rows.push(vec![t, q as f64, *omega, mat.get(0, 0).re]);
            }
        }
    }
    rows
}

/// The phonon number of the mode of the frequency `omega` from its
/// spectral function in equilibrium:
/// `n_ph = 1 / 4 [ int ( 1 + w^2 / omega^2 ) A (w) ( n_B (w) + 1 / 2 ) d w - 2 ]`,
/// the integral over the frequencies within `omega_max`; the integrand at
/// the zero frequency is the continuous extension `A' (0) / beta`.
pub fn spectrum_occupation(s: &Spectrum, omega: f64, beta: f64, omega_max: Option<f64>) -> f64 {
    assert!(
        omega > 0.0,
        "spectrum_occupation: the frequency of the mode is positive, got {omega}"
    );
    let zero = s
        .omega
        .iter()
        .position(|&w| w == 0.0)
        .expect("spectrum_occupation: the zero frequency is on the grid");
    assert!(
        zero > 0 && zero + 1 < s.omega.len(),
        "spectrum_occupation: the zero frequency has its two neighbours on the grid"
    );
    let derivative = (s.a[zero + 1].get(0, 0).re - s.a[zero - 1].get(0, 0).re) / (2.0 * s.domega);
    let mut sum = 0.0;
    for (k, (w, mat)) in s.omega.iter().zip(&s.a).enumerate() {
        if !within(*w, omega_max) {
            continue;
        }
        let value = if k == zero {
            derivative / beta
        } else {
            let a = mat.get(0, 0).re;
            a * (1.0 + w * w / (omega * omega)) * (bose(*w, beta) + 0.5)
        };
        sum += value * s.domega;
    }
    (sum - 2.0) / 4.0
}

/// The Bose factor `n_B (omega) = 1 / ( exp ( beta omega ) - 1 )`.
fn bose(omega: f64, beta: f64) -> f64 {
    1.0 / (beta * omega).exp_m1()
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::f64::consts::PI;

    use kadanoffbaym::complex::Complex;
    use kadanoffbaym::linalg::DenseMat;

    use crate::observables::frequencies;

    /// A spectrum of one mode on the padded length `nfft` with the step
    /// `h`, the value `a (omega)` of the block at every frequency.
    fn spectrum(nfft: usize, h: f64, a: impl Fn(f64) -> f64) -> Spectrum {
        let omega = frequencies(nfft, h);
        let blocks = omega
            .iter()
            .map(|&w| {
                let mut mat = DenseMat::zeros(1);
                mat.set(0, 0, Complex::new(a(w), 0.0));
                mat
            })
            .collect();
        Spectrum {
            t_avg: 0,
            omega,
            domega: PI / (nfft as f64 * h),
            a: blocks,
        }
    }

    /// Case U1: two deltas of the weight `+ 1` and `- 1` on the grid
    /// points `3 d` and `- 3 d`, the free mode: the spectral occupation is
    /// `n_B (3 d)`, the zeroth moment vanishes and the first moment is
    /// `6 d`.
    #[test]
    fn deltas_give_the_bose_occupation() {
        let (nfft, h) = (16usize, 0.1);
        let d = PI / (nfft as f64 * h);
        let s = spectrum(nfft, h, |w| {
            if (w - 3.0 * d).abs() < 1e-12 {
                1.0 / d
            } else if (w + 3.0 * d).abs() < 1e-12 {
                -1.0 / d
            } else {
                0.0
            }
        });
        let beta = 5.0;
        let nb = 1.0 / (beta * 3.0 * d).exp_m1();
        let n = spectrum_occupation(&s, 3.0 * d, beta, None);
        eprintln!("U1: occupation {n:.15} against n_B {nb:.15}");
        assert!((n - nb).abs() < 1e-12, "{n} {nb}");
        assert!(s.moment(0, 0, -1.0).abs() < 1e-12);
        assert!((s.first_moment(0, 0, -1.0) - 6.0 * d).abs() < 1e-12);
    }

    /// Case U2: an odd spectrum linear through the zero frequency, whose
    /// value on the grid is not a number: the integrand at the zero
    /// frequency is the continuous extension `A' (0) / beta`, read from
    /// the two neighbours, and the occupation equals the direct sum.
    #[test]
    fn the_zero_frequency_takes_the_continuous_extension() {
        let (nfft, h, c, omega) = (16usize, 0.1, 0.7, 1.3);
        let mut s = spectrum(nfft, h, |w| c * w);
        let zero = s.omega.iter().position(|&w| w == 0.0).unwrap();
        s.a[zero].set(0, 0, Complex::new(f64::NAN, 0.0));
        let beta = 5.0;
        let found = spectrum_occupation(&s, omega, beta, Some(2.0 * s.domega));
        let mut expected = c / beta * s.domega;
        for (k, w) in s.omega.iter().enumerate() {
            if k != zero && w.abs() <= 2.0 * s.domega {
                expected +=
                    c * w * (1.0 + w * w / (omega * omega)) * (bose(*w, beta) + 0.5) * s.domega;
            }
        }
        expected = (expected - 2.0) / 4.0;
        eprintln!("U2: occupation {found:.15} against the direct sum {expected:.15}");
        assert!(found.is_finite());
        assert!((found - expected).abs() < 1e-15, "{found} {expected}");
        // the cutoff that keeps the zero frequency alone
        let alone = spectrum_occupation(&s, omega, beta, Some(0.5 * s.domega));
        let expected = (c / beta * s.domega - 2.0) / 4.0;
        assert!((alone - expected).abs() < 1e-15, "{alone} {expected}");
    }

    /// Case U3: the frequency of the mode must be positive: the weight
    /// `w^2 / omega^2` needs it.
    #[test]
    #[should_panic(expected = "spectrum_occupation: the frequency of the mode is positive")]
    fn the_frequency_of_the_mode_must_be_positive() {
        let s = spectrum(16, 0.1, |_| 0.0);
        let _ = spectrum_occupation(&s, 0.0, 5.0, None);
    }

    /// The rows carry `t`, `q`, `omega` and `A` of every mode in the
    /// order of the modes, within the cutoff.
    #[test]
    fn rows_carry_every_mode_in_order() {
        let (nfft, h, t) = (8usize, 0.1, 2.5);
        let first = spectrum(nfft, h, |w| w);
        let second = spectrum(nfft, h, |_| 2.0);
        let spectra = [first, second];
        let rows = phonon_spectrum_rows(&spectra, t, Some(PI / (nfft as f64 * h)));
        assert_eq!(rows.len(), 6);
        assert_eq!(rows[0].len(), 4);
        assert_eq!(rows[0][1], 0.0);
        assert_eq!(rows[3][1], 1.0);
        assert_eq!(rows[1], vec![t, 0.0, 0.0, 0.0]);
        assert!((rows[3][3] - 2.0).abs() < 1e-15);
        assert!(rows.iter().all(|row| row[0] == t));
        assert_eq!(phonon_spectrum_rows(&spectra, t, None).len(), 16);
    }
}
