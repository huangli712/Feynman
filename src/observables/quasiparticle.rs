//
// Project : QuYuan (曲院)
// File    : src/observables/quasiparticle.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the quasiparticle weight and the self-energy at the spectral peak
//

//! The row of `quasiparticle.txt`
//! (`docs/acceptance/v2-contracts.md`, section 4.2): at the spectral
//! peak `omega_*` of the diagonal element `a` of a block (the largest
//! diagonal element of the spectrum within the cutoff), the quasiparticle
//! weight `Z = [ 1 - Re ( d Sigma^R / d omega )_(omega_*) ]^{-1}` from
//! the centered difference of the Wigner transform of `Sigma^R` on the
//! frequency grid, and the real and the imaginary parts of `Sigma^R` at
//! the peak. The difference is one-sided at the ends of the grid. On a
//! cluster the file is per site-orbital
//! ([`quasiparticle_cluster`]): the peak and the height of the spin sum
//! of the pair `2 i`, `2 i + 1` of the dense block, and the spin average
//! of the self-energy there.

use kadanoffbaym::complex::Complex;
use kadanoffbaym::linalg::DenseMat;

use crate::observables::Spectrum;

use crate::greens::SPIN;

/// `( omega_*, Z, Re Sigma^R, Im Sigma^R )` of the diagonal element `a`:
/// the peak of the spectrum `s` within the cutoff and the self-energy
/// `sigma` (the Wigner transform of `Sigma^R`, one matrix per frequency
/// of the spectrum) at the peak. A cutoff without a frequency of the
/// grid gives four `NaN`.
pub fn quasiparticle(
    s: &Spectrum,
    sigma: &[DenseMat],
    a: usize,
    omega_max: Option<f64>,
) -> (f64, f64, f64, f64) {
    let cutoff = omega_max.unwrap_or(-1.0);
    let omega_star = s.peak(a, cutoff);
    let Some(k) = s.omega.iter().position(|&omega| omega == omega_star) else {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    };
    let (z, re, im) = at_peak(s, k, |p| sigma[p].get(a, a));
    (omega_star, z, re, im)
}

/// `( omega_*, height, Z, Re Sigma^R, Im Sigma^R )` of the site-orbital
/// `i` of a cluster (`quasiparticle.txt` of a cluster,
/// `docs/acceptance/v2-contracts.md`, section 4.2): the peak `omega_*`
/// and its height are those of the spin sum `A_aa + A_(a+1)(a+1)` of
/// the dense block (`a = 2 i`) within the cutoff; `Z`, `Re Sigma^R` and
/// `Im Sigma^R` are those of [`quasiparticle`] for the spin average of
/// the diagonal element of the self-energy `sigma`. A cutoff without a
/// frequency of the grid gives five `NaN`.
pub fn quasiparticle_cluster(
    s: &Spectrum,
    sigma: &[DenseMat],
    i: usize,
    omega_max: Option<f64>,
) -> (f64, f64, f64, f64, f64) {
    let a = SPIN * i;
    let cutoff = omega_max.unwrap_or(-1.0);
    let (mut index, mut height) = (None, f64::NEG_INFINITY);
    for (k, (omega, mat)) in s.omega.iter().zip(&s.a).enumerate() {
        let value = mat.get(a, a).re + mat.get(a + 1, a + 1).re;
        if (cutoff < 0.0 || omega.abs() <= cutoff) && value > height {
            index = Some(k);
            height = value;
        }
    }
    let Some(k) = index else {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    };
    let (z, re, im) = at_peak(s, k, |p| {
        Complex::new(0.5, 0.0) * (sigma[p].get(a, a) + sigma[p].get(a + 1, a + 1))
    });
    (s.omega[k], height, z, re, im)
}

/// `(Z, Re Sigma^R, Im Sigma^R)` at the frequency index `k` of the
/// peak: `Z` from the centered difference of the real part of `value`
/// on the frequency grid (one-sided at the ends of the grid), and
/// `value` at the peak.
fn at_peak(s: &Spectrum, k: usize, value: impl Fn(usize) -> Complex) -> (f64, f64, f64) {
    let (lo, hi) = (k.saturating_sub(1), (k + 1).min(s.omega.len() - 1));
    let derivative = if hi > lo {
        (value(hi).re - value(lo).re) / (s.omega[hi] - s.omega[lo])
    } else {
        0.0
    };
    let v = value(k);
    (1.0 / (1.0 - derivative), v.re, v.im)
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::observables::Spectrum;

    /// A dense matrix with the diagonal `diag` and zeros elsewhere.
    fn diagonal(diag: &[f64]) -> DenseMat {
        let mut mat = DenseMat::zeros(diag.len());
        for (a, &x) in diag.iter().enumerate() {
            mat.set(a, a, Complex::new(x, 0.0));
        }
        mat
    }

    /// A spectrum of one element on the frequencies `-1, 0, 1, 2` with
    /// the peak at `omega = 1`.
    fn peaked() -> Spectrum {
        Spectrum {
            t_avg: 0,
            omega: vec![-1.0, 0.0, 1.0, 2.0],
            domega: 1.0,
            a: vec![
                diagonal(&[0.1]),
                diagonal(&[0.2]),
                diagonal(&[3.0]),
                diagonal(&[0.4]),
            ],
        }
    }

    /// A zero self-energy: `Z = 1` and a vanishing self-energy at the
    /// peak; the self-energy is read at the peak and nowhere else.
    #[test]
    fn zero_self_energy_is_free() {
        let s = peaked();
        let sigma = vec![DenseMat::zeros(1); 4];
        assert_eq!(quasiparticle(&s, &sigma, 0, None), (1.0, 1.0, 0.0, 0.0));
        // a self-energy off the peak does not enter
        let mut sigma = vec![DenseMat::zeros(1); 4];
        sigma[0].set(0, 0, Complex::new(5.0, -2.0));
        assert_eq!(quasiparticle(&s, &sigma, 0, None), (1.0, 1.0, 0.0, 0.0));
    }

    /// A linear real part `Re Sigma = c omega` gives the centered
    /// derivative `c` and `Z = 1 / ( 1 - c )`; the imaginary part is
    /// read at the peak; the difference is one-sided at the end of the
    /// grid.
    #[test]
    fn linear_self_energy_sets_the_weight() {
        let s = peaked();
        let sigma: Vec<DenseMat> = s
            .omega
            .iter()
            .map(|&omega| {
                let mut m = DenseMat::zeros(1);
                m.set(0, 0, Complex::new(0.25 * omega, -0.1 * omega.abs()));
                m
            })
            .collect();
        let (star, z, re, im) = quasiparticle(&s, &sigma, 0, None);
        assert_eq!((star, z, re, im), (1.0, 1.0 / 0.75, 0.25, -0.1));
        // the cutoff moves the peak to `omega = 0`, an interior point
        let (star, z, _, _) = quasiparticle(&s, &sigma, 0, Some(0.5));
        assert_eq!(star, 0.0);
        assert_eq!(z, 1.0 / 0.75);
    }

    /// A cutoff that keeps one frequency of the grid puts the peak
    /// there (the grid always carries the zero) and the difference is
    /// one-sided.
    #[test]
    fn narrow_cutoff_keeps_the_peak_inside() {
        let s = peaked();
        let sigma = vec![DenseMat::zeros(1); 4];
        let (star, z, re, im) = quasiparticle(&s, &sigma, 0, Some(0.3));
        assert_eq!((star, z, re, im), (0.0, 1.0, 0.0, 0.0));
    }

    /// The cluster row of the site-orbital `0`: the peak and the height
    /// of the spin sum `A_00 + A_11` (the element `1` alone would peak
    /// at `omega = 1` too, the element `0` at `omega = 0`; the sum peaks
    /// at `omega = 1` with the height `3.2`), and the spin average of
    /// the self-energy: `Re Sigma = (0.2 + 0.4) omega / 2`, so
    /// `Z = 1 / (1 - 0.3)`; the cutoff moves the peak to `omega = 0`.
    #[test]
    fn cluster_row_takes_the_spin_sum_and_the_spin_average() {
        let s = Spectrum {
            t_avg: 0,
            omega: vec![-1.0, 0.0, 1.0, 2.0],
            domega: 1.0,
            a: vec![
                diagonal(&[0.1, 0.5]),
                diagonal(&[2.0, 0.4]),
                diagonal(&[0.2, 3.0]),
                diagonal(&[0.3, 0.6]),
            ],
        };
        let sigma: Vec<DenseMat> = s
            .omega
            .iter()
            .map(|&omega| {
                let mut m = DenseMat::zeros(2);
                m.set(0, 0, Complex::new(0.2 * omega, -0.1 * omega.abs()));
                m.set(1, 1, Complex::new(0.4 * omega, -0.3 * omega.abs()));
                m
            })
            .collect();
        let (eps, height, z, re, im) = quasiparticle_cluster(&s, &sigma, 0, None);
        assert!((eps, height) == (1.0, 3.2), "{eps} {height}");
        assert!((z - 1.0 / 0.7).abs() < 1e-15, "{z}");
        assert!(
            (re - 0.3).abs() < 1e-15 && (im + 0.2).abs() < 1e-15,
            "{re} {im}"
        );
        let (eps, height, z, _, _) = quasiparticle_cluster(&s, &sigma, 0, Some(0.5));
        assert!((eps, height) == (0.0, 2.4), "{eps} {height}");
        assert!((z - 1.0 / 0.7).abs() < 1e-15, "{z}");
    }

    /// A cutoff that keeps no frequency of the grid (a grid without the
    /// zero) gives five `NaN`.
    #[test]
    fn cluster_row_without_a_frequency_is_nan() {
        let s = Spectrum {
            t_avg: 0,
            omega: vec![-1.5, -0.5, 0.5, 1.5],
            domega: 1.0,
            a: vec![DenseMat::zeros(2); 4],
        };
        let sigma = vec![DenseMat::zeros(2); 4];
        let (a, b, c, d, e) = quasiparticle_cluster(&s, &sigma, 0, Some(0.4));
        assert!(a.is_nan() && b.is_nan() && c.is_nan() && d.is_nan() && e.is_nan());
    }
}
