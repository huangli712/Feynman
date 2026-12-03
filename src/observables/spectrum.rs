//
// Project : QuYuan (曲院)
// File    : src/observables/spectrum.rs
// Author  : Li Huang (email: huangli at caep.cn)
// Purpose : the time-resolved spectral function
//

//!
//! The time-resolved spectral function of the retarded component of a
//! two-time function (`docs/theory/spectrum.md`): the Wigner transform
//! on the two-time grid, the one-sided Hann window, the half weight at
//! the relative time zero and the padded Fourier transform of the
//! library. The fermionic Green's function of a block and the bosonic
//! phonon propagator of a mode share the module.
//!
//! *Remarks* : *Conventions*
//!
//! The average time is the library step `t_avg`; the relative time runs
//! over the even multiples of the step, `tau_s = 2 s hstep`, so that
//! the two arguments `t_avg +- s` are grid points. The weights are
//! `2 hstep w_s` with the one-sided Hann window `w_s` and the half
//! weight at `tau = 0`. The sequence is padded with zeros to the even
//! length `nfft` and transformed by `fft` in the backward direction;
//! the frequencies are `pi k / (nfft hstep)`,
//! `k = -nfft / 2 + 1, ..., nfft / 2`, in ascending order. The spectral
//! function is `i ( G~ - G~^dag ) / (2 pi)`.
//!
//! *Remarks* : *Sum rule*
//!
//! The sum over the full frequency grid picks the relative time zero,
//! so `sum_k A_aa (omega_k) domega = - Im [ hstep G^R_aa (t, t) ] / hstep`:
//! `1` for the diagonal element of a Green's function, whatever the
//! window.
//!

use std::f64::consts::PI;

use kadanoffbaym::complex::Complex;
use kadanoffbaym::fourier::FftDirection;
use kadanoffbaym::linalg::DenseMat;
use kadanoffbaym::types::ContourGreen;

use kadanoffbaym::fourier::fft;

/// The spectral function of one block on the frequency grid.
#[derive(Clone, Debug)]
pub struct Spectrum {
    /// The average step `T`.
    pub t_avg: i64,

    /// The frequencies `omega_k`, symmetric about zero, in ascending
    /// order.
    pub omega: Vec<f64>,

    /// The frequency spacing `pi / (nfft hstep)`.
    pub domega: f64,

    /// The spectral matrices `A (omega_k)` in the order of `omega`,
    /// Hermitian, of the size of the block.
    pub a: Vec<DenseMat>,
}

impl Spectrum {
    /// The integral of the element `(a, b)` over the frequencies with
    /// `abs (omega) <= cutoff` (the full grid when `cutoff` is negative).
    pub fn moment(&self, a: usize, b: usize, cutoff: f64) -> f64 {
        self.weighted(a, b, cutoff, 0)
    }

    /// The first frequency moment of the element `(a, b)` within the
    /// cutoff: `int omega A_ab d omega`.
    pub fn first_moment(&self, a: usize, b: usize, cutoff: f64) -> f64 {
        self.weighted(a, b, cutoff, 1)
    }

    /// The integral of `omega^power A_ab` within the cutoff: the zeroth
    /// moment (`power` 0) and the first moment (`power` 1).
    fn weighted(&self, a: usize, b: usize, cutoff: f64, power: i32) -> f64 {
        let mut sum = 0.0;
        for (omega, mat) in self.omega.iter().zip(&self.a) {
            if cutoff < 0.0 || omega.abs() <= cutoff {
                sum += omega.powi(power) * mat.get(a, b).re * self.domega;
            }
        }
        sum
    }

    /// The frequency of the largest diagonal element `a` within the
    /// cutoff.
    pub fn peak(&self, a: usize, cutoff: f64) -> f64 {
        let (mut best, mut value) = (f64::NAN, f64::NEG_INFINITY);
        for (omega, mat) in self.omega.iter().zip(&self.a) {
            if (cutoff < 0.0 || omega.abs() <= cutoff) && mat.get(a, a).re > value {
                best = *omega;
                value = mat.get(a, a).re;
            }
        }
        best
    }

    /// The table rows of the diagonal elements: `omega` and `A_aa` for
    /// every `a`.
    pub fn rows(&self) -> Vec<Vec<f64>> {
        let d = self.a[0].nrows();
        self.omega
            .iter()
            .zip(&self.a)
            .map(|(omega, mat)| {
                let mut row = vec![*omega];
                row.extend((0..d).map(|a| mat.get(a, a).re));
                row
            })
            .collect()
    }
}

/// The frequencies of the padded transform,
/// `omega_k = pi k / (nfft hstep)` with `k = -nfft / 2 + 1 ... nfft / 2`,
/// in ascending order; `nfft` is even.
pub fn frequencies(nfft: usize, hstep: f64) -> Vec<f64> {
    assert!(
        nfft >= 2 && nfft.is_multiple_of(2),
        "frequencies: an even nfft >= 2, got {nfft}"
    );
    let half = nfft as i64 / 2;
    ((-half + 1)..=half)
        .map(|k| PI * k as f64 / (nfft as f64 * hstep))
        .collect()
}

/// The spectral function of the retarded component of `g` at the
/// average step `t_avg`: the Wigner transform `G^R (t_avg + s, t_avg - s)`
/// on the relative times `tau_s = 2 s hstep`, `s = 0..=window`, with the
/// one-sided Hann window and the half weight at `tau = 0`, padded to the
/// even length `nfft >= 2 (window + 1)` (`docs/theory/spectrum.md`).
/// The window needs `window <= t_avg <= nt - window`.
pub fn spectral_function(
    g: &ContourGreen,
    t_avg: i64,
    window: usize,
    nfft: usize,
    hstep: f64,
) -> Spectrum {
    let nt = g.nt as i64;
    assert!(
        window >= 1,
        "spectral_function: the window is at least one step"
    );
    assert!(
        nfft >= 2 * (window + 1) && nfft.is_multiple_of(2),
        "spectral_function: an even nfft >= 2 (window + 1), got {nfft}"
    );
    assert!(
        window as i64 <= t_avg && t_avg <= nt - window as i64,
        "spectral_function: the window needs {window} <= t_avg <= {nt} - {window}, got {t_avg}"
    );
    let d = g.size1;
    assert_eq!(d, g.size2, "spectral_function: a square block");
    let half = nfft as i64 / 2;
    // the frequency of the index `k` of the transform: `k - nfft` for the
    // negative frequencies
    let omega_of = |k: usize| {
        let k = k as i64;
        PI * if k <= half { k } else { k - nfft as i64 } as f64 / (nfft as f64 * hstep)
    };
    // the weights of the relative times: the half weight at the zero
    let weights: Vec<f64> = (0..=window)
        .map(|s| {
            let w = 0.5 * (1.0 + (PI * s as f64 / window as f64).cos());
            hstep * if s == 0 { 1.0 } else { 2.0 * w }
        })
        .collect();
    // the transformed retarded function, `gt[k][(a, b)]`
    let mut gt = vec![vec![Complex::ZERO; d * d]; nfft];
    let mut x = vec![Complex::ZERO; nfft];
    for a in 0..d {
        for b in 0..d {
            x.iter_mut().for_each(|z| *z = Complex::ZERO);
            for s in 0..=window {
                let block = g.ret.block(g.ret.idx(t_avg + s as i64, t_avg - s as i64));
                x[s] = block[a * d + b].scale(weights[s]);
            }
            for (value, slot) in fft(&x, FftDirection::Backward).into_iter().zip(&mut gt) {
                slot[a * d + b] = value;
            }
        }
    }
    // the indices of the transform in the order of the frequencies
    let mut order: Vec<usize> = (0..nfft).collect();
    order.sort_by(|&p, &q| omega_of(p).total_cmp(&omega_of(q)));
    let scale = 1.0 / (2.0 * PI);
    Spectrum {
        t_avg,
        omega: order.iter().map(|&k| omega_of(k)).collect(),
        domega: PI / (nfft as f64 * hstep),
        a: order
            .iter()
            .map(|&k| {
                let mut mat = DenseMat::zeros(d);
                for a in 0..d {
                    for b in 0..d {
                        // i (G~_ab - G~_ba^*) / (2 pi), a real number on
                        // the diagonal
                        let p = gt[k][a * d + b];
                        let q = gt[k][b * d + a];
                        let value = Complex::new(p.re - q.re, p.im + q.im);
                        mat.set(a, b, Complex::new(-value.im, value.re).scale(scale));
                    }
                }
                mat
            })
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use kadanoffbaym::types::{Contour, Sign};

    const H: f64 = 0.05;

    /// A Green's function of a block of size `d` whose retarded
    /// component is the closed form of the non-interacting propagator
    /// of the eigenmodes `eps` with the eigenvectors `u` (the column `nu`
    /// the mode `nu`):
    /// `G^R_ab (t, t') = - i sum_nu U_a_nu e^{- i eps_nu (t - t')} U_b_nu`.
    fn filled(nt: i64, d: usize, eps: &[f64], u: &[f64]) -> ContourGreen {
        let contour = Contour::new(nt, 8, d as i64, d as i64, H, 5.0);
        let mut g = ContourGreen::new(&contour, Sign::Fermi, Complex::ZERO);
        for t in 0..=nt {
            for m in 0..=t {
                let block = g.ret.block_mut(g.ret.idx(t, m));
                for a in 0..d {
                    for b in 0..d {
                        let mut z = Complex::ZERO;
                        for (nu, e) in eps.iter().enumerate() {
                            z += Complex::new(0.0, -e * (t - m) as f64 * H)
                                .exp()
                                .scale(u[a * d + nu] * u[b * d + nu]);
                        }
                        // - i z
                        block[a * d + b] = Complex::new(z.im, -z.re);
                    }
                }
            }
        }
        g
    }

    /// Case U1: one eigenmode `eps = 1.3`: the peak lies at `eps` within
    /// one frequency spacing and the sum rule holds.
    #[test]
    fn u1_eigenmode_peak_and_sum_rule() {
        let (nt, t_avg, window, nfft) = (100i64, 50i64, 40usize, 256usize);
        let g = filled(nt, 1, &[1.3], &[1.0]);
        let s = spectral_function(&g, t_avg, window, nfft, H);
        let peak = s.peak(0, -1.0);
        let sum = s.moment(0, 0, -1.0);
        eprintln!(
            "U1: peak {peak:.4} (eps 1.3, the spacing {:.4}), sum rule {sum:.3e}",
            s.domega
        );
        assert!((peak - 1.3).abs() <= 0.5 * s.domega, "{peak:.4}");
        assert!((sum - 1.0).abs() <= 1e-6, "{sum:.3e}");
    }

    /// Case U2: the dimer `t = 1` (`eps = +-1`, the eigenvectors
    /// `(1, +-1) / sqrt 2`): the spectrum in the eigenbasis has one peak
    /// per eigenvalue with the weight 1; the local spectrum carries both
    /// peaks with the weight `1 / 2`; the off-diagonal element is half
    /// the difference of the eigenbasis spectra.
    #[test]
    fn u2_dimer_eigenvalues_and_weights() {
        let (nt, t_avg, window, nfft) = (200i64, 100i64, 90usize, 512usize);
        let q = std::f64::consts::FRAC_1_SQRT_2;
        let g = filled(nt, 2, &[-1.0, 1.0], &[q, q, -q, q]);
        let s = spectral_function(&g, t_avg, window, nfft, H);
        // the eigenbasis spectra A_nu = (A_00 + A_11 +- 2 A_01) / 2; the
        // weight of each eigenvalue in the local spectrum is integrated
        // over the half of the grid around it
        let (mut peak, mut best) = ([f64::NAN; 2], [f64::NEG_INFINITY; 2]);
        let (mut sum, mut local, mut offdiag): ([f64; 2], [f64; 2], f64) =
            ([0.0; 2], [0.0; 2], 0.0);
        for (omega, mat) in s.omega.iter().zip(&s.a) {
            let (a00, a11, a01) = (mat.get(0, 0).re, mat.get(1, 1).re, mat.get(0, 1).re);
            let plus = 0.5 * (a00 + a11 + 2.0 * a01);
            let minus = 0.5 * (a00 + a11 - 2.0 * a01);
            for (i, value) in [minus, plus].into_iter().enumerate() {
                sum[i] += value * s.domega;
                local[i] += a00 * s.domega * (omega * (2.0 * i as f64 - 1.0) >= 0.0) as i64 as f64;
                if value > best[i] {
                    best[i] = value;
                    peak[i] = *omega;
                }
            }
            offdiag = offdiag.max((a01 - 0.5 * (plus - minus)).abs());
        }
        eprintln!(
            "U2: peaks {} / {} (eps -1 / +1), weights {} / {}, local weights {} / {}, off-diagonal consistency {offdiag:.3e}",
            peak[0], peak[1], sum[0], sum[1], local[0], local[1]
        );
        assert!((peak[1] - 1.0).abs() <= 0.5 * s.domega, "{}", peak[1]);
        assert!((peak[0] + 1.0).abs() <= 0.5 * s.domega, "{}", peak[0]);
        assert!((sum[0] - 1.0).abs() <= 1e-6 && (sum[1] - 1.0).abs() <= 1e-6);
        assert!(offdiag <= 1e-12, "{offdiag:.3e}");
        assert!(
            (local[0] - 0.5).abs() <= 1e-2 && (local[1] - 0.5).abs() <= 1e-2,
            "{} / {}",
            local[0],
            local[1]
        );
    }

    /// Case U3: the free phonon `Omega = 1`,
    /// `D0^R (tau) = - 2 sin (Omega tau)`: the zeroth moment vanishes
    /// and the first moment is `2 Omega`.
    #[test]
    fn u3_free_phonon_moments() {
        let (nt, t_avg, window, nfft, omega0) = (100i64, 50i64, 40usize, 256usize, 1.0);
        let contour = Contour::new(nt, 8, 1, 1, H, 5.0);
        let mut g = ContourGreen::new(&contour, Sign::Bose, Complex::ZERO);
        for t in 0..=nt {
            for m in 0..=t {
                let tau = (t - m) as f64 * H;
                g.ret.block_mut(g.ret.idx(t, m))[0] =
                    Complex::new(-2.0 * (omega0 * tau).sin(), 0.0);
            }
        }
        let s = spectral_function(&g, t_avg, window, nfft, H);
        let (m0, m1) = (s.moment(0, 0, -1.0), s.first_moment(0, 0, -1.0));
        eprintln!("U3: M0 {m0:.3e}, M1 {m1:.6} (2 Omega = {})", 2.0 * omega0);
        assert!(m0.abs() <= 1e-12, "{m0:.3e}");
        // measured: 1.163e-16 and an error of 8e-6 of the first moment
        assert!((m1 - 2.0 * omega0).abs() <= 1e-4, "{m1:.6}");
    }
}
